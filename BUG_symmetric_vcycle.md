# Heap corruption in the symmetric V-cycle on Linux (fixed)

**Status: fixed in `08adf32` (December 2026).** Every version of TGMG before
that commit is affected. This note records what went wrong, who could have
been affected, and why the fault was so hard to pin down. The investigation
that led here, including several wrong turns, is in this file's git history.

## Symptom

Multithreaded programs using a symmetric V-cycle, typically as the
preconditioner for conjugate gradient, failed on Linux and never on macOS.
Most often a run finished and then aborted at exit with glibc's

    double free or corruption (out)

but depending on the machine, thread count and problem it could also
segfault partway through, hang, or finish normally with the heap silently
damaged. It was found in `potts_rmt/x_gel`, which uses TGMG through
`x_solve` (`V=vec`, `M=mat`).

## Cause

Each coarse grid level is a `tgmg_level`, which acts as its own setup class:
its base `tgmg_base` holds a reference `q` to the level itself. The level's
Gauss--Seidel mode was declared as

```cpp
tgmg_level(...) : tgmg_base<...>(*this, ...), ..., gs_mode(q.gs_mode) {}
```

Since `q` is `*this`, the member was initialized from itself, so it held
whatever the heap chunk happened to contain. The base constructor, which
runs first, read the same byte to decide how many OpenMP locks to allocate.

On Linux the coarse levels are routinely carved out of memory that was
freed earlier in the run. In an `x_gel` run on a 384x384 grid, the third to
sixth of its eight levels read 46, 99, 97 and 32 -- ASCII `.`, `c`, `a` and space, left over
from string handling -- while the top level, whose mode comes from the
user's setup class, read 0 as intended. Any value of 2 or more selects the
strip-based smoother on that level. That smoother sized its lock array for
the forward sweep only, while its reverse sweep, `gauss_seidel_reverse()`,
which only a symmetric V-cycle calls, used a second bank of locks at
indices `num_l` to `num_l+nthr_smooth-2`, all past the end of the array.
With libgomp a lock is a 4-byte word, so each `omp_set_lock` and
`omp_unset_lock` there wrote a 1 or a 0 into whatever followed.

The fix (`08adf32`) makes `gs_mode` a member of `tgmg_base` set through its
constructor: the top level takes it from the setup class and every coarse
level takes its parent's.

## Why the conditions looked the way they did

Each condition that the earlier investigation measured follows from the
cause.

* **Symmetric V-cycle only.** Only the reverse sweep indexes past the lock
  array.
* **Enough hierarchy levels.** Only coarse levels have the uninitialized
  mode, and in a given run only some of them land on recycled memory: in
  the run above, the first coarse level and the last two read 0 and the
  four between did not. Deeper hierarchies give more chances.
* **Three or more threads, and banded in thread count.** The overrun is
  `nthr_smooth-1` locks long, and glibc rounds every allocation up, so a
  short overrun stays inside the rounding and harms nothing. Whether a
  longer one is caught depends on what lies beyond: the next chunk's header,
  which glibc checks when that chunk is freed, or another allocation's
  data, which it never checks. So the outcome is banded in thread count
  rather than monotonic: on zosma, runs exited normally at 2-4 threads,
  aborted at 5-7, and exited normally again at 8.
* **Linux, not macOS.** On macOS the levels landed in fresh, zeroed memory
  and read mode 0, so the strip smoother never ran. Even if it had, the
  macOS allocator keeps its metadata out of line and would not have
  noticed.
* **The compiler and runtime.** GCC and Clang builds leave different bytes
  behind, so different levels end up in strip mode. libomp treats the lock
  word as a handle into its own lock tables, which is the likely reason the
  Clang builds segfaulted where GCC builds aborted.
* **Hangs.** `omp_set_lock` on a word that is not 0 waits for it to become
  0, which a heap word may never do.
* **Sensitivity to layout.** Anything that changed the allocation pattern
  changed which bytes the coarse levels inherited. This is why padding
  arrays or adding a member to a class seemed to cure the fault, and why
  AddressSanitizer and valgrind, which replace the allocator, never saw it.

## Evidence

The decisive test does not depend on whether glibc happens to notice. The
lock routines were instrumented to count calls whose index is at or past
the end of the lock array, and each level's mode was printed at
construction; no data members were added, so the layout was unchanged.
`x_gel` on `bench384.cfg` (walled) and `bench384p.cfg` (periodic), two
repetitions per point. A run that exits 0 despite the overrun has either
written only into the allocator's rounding space or damaged something
nothing later checked.

| machine, build | threads | coarse-level modes | out-of-range lock calls | exits |
|---|---|---|---|---|
| zosma, GCC, before | 2-4 | 46, 99, 97, 32 | 3,496-10,488 | all 0 despite the overrun |
| zosma, GCC, before | 5-7 | 46, 99, 97, 32 | 5,244-808,980 | all abort |
| zosma, GCC, before | 8 | 46, 99, 109, 116 | 6,118 | all 0 despite the overrun |
| zosma, GCC, after | 2-8 | all 0 | 0 | all 0 |
| meili, GCC, periodic, before | 2-3 | 46, 99, 32, 32 | 6,118-10,488 | all 0 despite the overrun |
| meili, GCC, periodic, before | 4 | 46, 99, 32, 32 | 11,362 | all abort |
| meili, GCC, periodic, before | 5-6 | 46, 99, 32, 32 | -- | all hang (killed at 300 s) |
| meili, GCC, periodic, before | 7 | 46, 99, 32, 108 | 8,740 | all 0 despite the overrun |
| meili, GCC, periodic, before | 8 | 46, 99, 32, 108 | -- | all segfault within 3 s |
| meili, GCC, periodic, after | 2-8 | all 0 | 0 | all 0 |
| elbrus, GCC, before | 2, 4, 8 | 46, 99, 97, 32 | 1,748-7,866 | all 0 despite the overrun |
| elbrus, GCC, before | 16 | 46, 99, 32, 32 | -- | segfault |
| elbrus, GCC, after | 2-16 | all 0 | 0 | all 0 |
| elbrus, Clang, before | 2-16 | -72, -104, 120, ... | 0 | all 0 |
| elbrus, Clang, after | 2-16 | all 0 | 0 | all 0 |

In the Clang runs one level was in strip mode (120) but was small enough to
be smoothed by one thread, which takes no locks; it escaped by chance.

## Who could have been affected

* **Symmetric V-cycles** (`solve_sym_v_cycle`, `v_cycle(...,true)`, or MPCG
  built on them), **multithreaded, on Linux**: heap corruption as above.
  In most runs it damaged allocator bookkeeping or unused rounding space,
  but it could in principle overwrite another allocation's data. The
  lock-array fix in `d0b023d`, made before the cause was understood, stops
  the overrun, so builds between `d0b023d` and `08adf32` did not corrupt
  the heap.
* **Every other user, on Linux**: some coarse levels may have run the
  strip-based smoother instead of the red-black one, chosen by leftover
  memory. Both are valid smoothers and the converged answer is the same, but
  iterates and iteration counts could differ from run to run and between
  thread counts.

## What earlier versions of this note got wrong

* The controlling variable was described as "Linux and its libgomp". It is
  Linux's allocator reusing memory; Clang with libomp was also affected.
* The lock-array fix (`d0b023d`) was described as only moving the heap
  layout, on the grounds that it is inert when `gs_mode` is 0. The coarse
  levels were not in mode 0, so the fix genuinely stopped the overrun.
* Strip mode (`gs_mode=2`) was taken to be clean on Linux. Once the mode
  is propagated to every level, strip mode with the lock code as it was
  before `d0b023d` aborts as well (meru, periodic, 4 threads).

## Related changes made at the same time

* `d0b023d`: the reverse strip sweep's locks are allocated. Superseded by
  `6b09ad1`, which removes the second lock bank altogether.
* `6ac6110`, `887cbf4`: `tune_threads` zeroes the arrays it times on rather
  than timing on uninitialized memory.
* `3ae181b`: SOR was broken on grids periodic in y with an odd number of
  rows: it relaxed the even rows twice and never touched the odd ones, so
  it did not converge.
* `6b09ad1`: the locks are used as the OpenMP standard requires, each set
  and unset by one thread within one parallel region. The previous code
  passed locks between threads and across regions; libgomp tolerated that,
  but libomp with `KMP_CONSISTENCY_CHECK=all` rejects it. Results are
  bit-for-bit unchanged.

## Diagnostic switches

`x_solve` in `potts_rmt` (commit `198e2d9`) has switches that were useful
here and may be again:

* `TGMG_FIX_THREADS=n`: pin every level's thread count and disable the
  timing-based retuning, which otherwise makes the threading of a run
  depend on how fast the machine happened to be;
* `TGMG_VERBOSE=n`: print the hierarchy and the thread counts in use;
* `TGMG_NO_PRECOND`, `TGMG_NO_HIERARCHY`, `TGMG_NO_SYM`, `TGMG_MIN_GRID=n`:
  identity preconditioner, top level only, asymmetric V-cycle, and a
  truncated hierarchy.

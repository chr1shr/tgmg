# Heap corruption in the symmetric V-cycle, periodic, multithreaded, GCC

Found 21–22 November 2026 while running a collagen gel simulation
(`potts_rmt/x_gel`) that uses TGMG through `x_solve`, a vector-valued
(`V=vec`, `M=mat`) problem on a doubly periodic grid.

## Symptom

The program runs to completion, writes every output frame, and then aborts
during teardown with glibc's

    double free or corruption (out)

i.e. heap metadata is damaged somewhere during the run and the damage is
only detected when the allocator walks the chunks at exit. On macOS the
same build does not abort; only glibc notices.

**No computed results are affected.** The density fields are bit-identical
across 1, 2, 4 and 8 threads, and bit-identical between the GCC and Clang
builds (max relative difference exactly 0). The fault damages allocator
bookkeeping, not data.

## Conditions

**The conditions below hold on meili, an 8-thread Xeon E3-1275 v6. They do
not generalise: see "A second machine behaves differently" at the end.**

All five are necessary on that machine. Removing any one gives zero
failures; with all five the failure is deterministic, not intermittent.

| condition | removed → |
|---|---|
| GCC with libgomp | Clang with libomp: 0/3 failures |
| three or more OpenMP threads | 1 or 2 threads: 0/5 |
| periodicity | `periodic none`: 0/5 |
| three or more hierarchy levels | 1 or 2 levels: 0/2 |
| symmetric V-cycle | `v_cycle(...,false)`: 0/3 |

Measured frequencies, 480×480 doubly periodic, 4 threads, MPCG:

    periodic xy  mpcg       1 thread  : 0 of 5
    periodic xy  mpcg       2 threads : 0 of 5
    periodic xy  mpcg       4 threads : 5 of 5
    periodic xy  mpcg       8 threads : 5 of 5
    periodic none mpcg      4 threads : 0 of 5
    periodic xy  V-cycles   4 threads : 0 of 5

GCC fails at every optimisation level including `-O0`, so it is not an
optimiser artefact.

## Where it is not

* Not the Krylov iteration or the matrix–vector product. Replacing the
  preconditioner with the identity, leaving plain CG, is clean.
* Not the top-level smoother. Collapsing the hierarchy so the V-cycle does
  Gauss–Seidel on the top level only is clean.
* Not the odd-`n` periodic branch of `gauss_seidel_reverse`. That branch
  acquires `lock(0)` in one loop iteration and releases it in another, which
  is undefined if they land on different threads and looked like a strong
  candidate — but grids of 512 and 1024 coarsen 512→256→…→2 with no odd
  level at all and still fail 3/3.
* Not the coarse-grid size. A 120×120 coarsest level is clean at two levels
  (grid 480) and fails at three (grid 960), so it is the depth that matters.

## Where it is

`symmetric=true` does exactly one thing: it makes `up_gs_iterations` call
`gauss_seidel_reverse()` rather than `gauss_seidel()`, in `v_cycle` on the
top level and in `v_cycle_internal` on the bottom and intermediate levels.
Three levels is the first depth at which an *intermediate* level is
smoothed — at two levels the guarded `mg[i]->down_gs_iterations(cyc_down)`
(`i>level`) never runs and no intermediate `up_gs_iterations(cyc_up,
symmetric)` is called.

The even-`n` path of `gauss_seidel_reverse` looks correct on inspection:
rows 0,2,4,… then 1,3,5,…, a red–black ordering in which same-coloured rows
are never adjacent, including across the periodic wrap when `n` is even.
I could not identify the defect by reading it.

## Reproducing

About 60 seconds, in `potts_rmt`, with a GCC build:

    sed -e 's/^duration.*/duration 0.05/' -e 's/^frames.*/frames 1/' \
        -e 's/^grid_points.*/grid_points 480 480/' \
        -e 's|^output.*|output rho|' tri_b16_h09.cfg > /tmp/r.cfg
    TGMG_FIX_THREADS=4 OMP_NUM_THREADS=4 ./x_gel /tmp/r.cfg

`x_solve` provides switches for bisecting this (committed in potts_rmt as
`198e2d9`):

* `TGMG_FIX_THREADS=n` — pin every level's thread count, disable retuning
* `TGMG_VERBOSE=n` — print the hierarchy and the counts in use
* `TGMG_NO_PRECOND` — identity preconditioner, plain CG
* `TGMG_NO_HIERARCHY` — no child grids, top-level smoothing only
* `TGMG_NO_SYM` — asymmetric preconditioner V-cycle
* `TGMG_MIN_GRID=n` — truncate the hierarchy at a coarsest level of n rows

`TGMG_FIX_THREADS` is what made this tractable. The automatic tuning picks
thread counts by timing trial sweeps, so the configuration depends on how
fast the machine happened to be — which means a run is not reproducible in
its threading, and a fault that depends on the configuration cannot be
chased with any tool that perturbs timing, because the tool changes the
configuration too.

## Why the sanitisers did not help

* **AddressSanitizer**: clean, even with threads pinned. It replaces the
  allocator, and whatever is overwritten lands harmlessly in its layout.
* **ThreadSanitizer with GCC**: 2724 warnings, essentially all false
  positives from uninstrumented libgomp.
* **ThreadSanitizer with Clang and Archer**: zero races — because the Clang
  build does not exhibit the bug at all. The tool that could see it needs
  the runtime whose absence is the fix.

## A second machine behaves differently

Elbrus, a 128-thread machine, is worse, and the characterisation above does
not describe it.

| build | threads | periodic | grid | result |
|---|---|---|---|---|
| Clang | 1 | yes | 480 | clean |
| Clang | 2, 4, 8, 16, 32 | yes | 480 | segfault |
| GCC | 8, 16 | **no** | 480 | clean |
| GCC | 1 | no | 960 | clean |
| GCC | 4, 16 | **no** | 960 | segfault |

So on elbrus the fault needs neither GCC nor periodicity, and Clang, which
is clean on meili at four threads, fails there at two. The Clang version is
the same on both, 21.1.8. The failure is also a segfault during the run
rather than an abort at teardown, so it loses the run rather than only the
summary line.

That means the list of conditions above is a description of one machine,
not of the bug. Something more general is wrong, and the meili conditions
are the circumstances under which that machine happens to survive it.

## Workaround

On meili, build with Clang: verified bit-identical output to GCC. On
elbrus no workaround was found at useful speed; GCC with the multigrid
smoother pinned to two threads survives but runs an order of magnitude too
slowly to be worth it. Production work was moved to the Macs, where neither
compiler shows the fault.

An asymmetric preconditioner is *not* a usable workaround anywhere: a
non-symmetric preconditioner violates what conjugate gradient assumes.

## Seven machines, December 2026: the controlling variable is the OS

The conditions above were measured on meili and elbrus and did not agree
with each other. A matched sweep over seven machines settles which variable
actually tracks the fault. Identical source throughout (`x_solve.cc`
`274a0fd9`), same 384x384 problem, 20 timesteps, thread counts 1 upward,
each point run twice, every run's exit status recorded.

| machine | CPU | OS | compiler | threads 1..16 |
|---|---|---|---|---|
| spica | Apple M4 Pro | macOS | GCC 15.3 | `..............` |
| wezen | Apple M6 | macOS | GCC 15.3 | `............` |
| scafell | Xeon E5-1680 v2 | macOS | GCC 15.3 | `................` |
| fuji | Core i7-8700B | macOS | GCC 15.3 | `............` |
| hongkong | Xeon Gold 6248R | Ubuntu 22.04 | GCC 11.4 | `....AAA....AAAAS` |
| zosma | Xeon E3-1275 v6 | Ubuntu 25 | GCC 15.2 | `....AAA.` |
| meili | Xeon E3-1275 v6 | Ubuntu 25 | GCC 15.2 | `...ATT.S` |

`.` ok, `A` abort, `T` hang, `S` segfault. zosma is walled, meili periodic,
and both fail, so periodicity is not required here either.

Three things follow.

**It is not x86.** scafell is a Xeon with SMT running the identical walled
configuration at every count to 16 without a single failure, and fuji is
clean over 48 runs. 112 clean runs on Intel Macs.

**It is not the compiler version.** hongkong fails with GCC 11.4, four
major versions below the GCC 15.2 of zosma and meili, and all four clean
Macs are on GCC 15.3. The earlier note that this is "GCC with libgomp"
should be read as *Linux* libgomp: the MacPorts GCC on macOS is clean.

**macOS being clean is not evidence of correctness.** glibc validates chunk
headers on free and aborts; the macOS allocator does not appear to notice.
The Mac runs should be treated as unproven rather than sound.

The failure is also banded rather than monotonic in thread count — hongkong
is fine at 1-4, broken at 5-7, fine again at 8-11, broken at 12-15 — which
is what one expects if the damage lands in a neighbouring heap chunk whose
identity depends on allocation layout.

## Localising by hierarchy depth

`TGMG_MIN_GRID` truncates the hierarchy. On zosma at 5 threads, walled,
grid 384, whose levels are 385, 193, 97, 49, 25, 13, 7, 4 rows, three reps
each:

| coarsest level kept | levels | result |
|---|---|---|
| 7 rows | 6 | abort 3/3 |
| 13 rows | 5 | abort 3/3 |
| 25 rows | 4 | ok, ok, abort |
| 49 rows | 3 | ok 3/3 |
| 97 rows | 2 | ok 3/3 |
| 193 rows | 1 | ok 3/3 |
| none, top level only | 0 | ok 3/3 |

Note that truncating raises the coarsest size *and* reduces the depth
together, so this does not separate the two; it is consistent with the
earlier finding that depth matters. What it adds is a sharp boundary on one
problem: four levels is marginal and five is certain.

`TGMG_NO_SYM` removes the abort here too, confirming the symmetric
requirement. It then times out instead, which is the weaker preconditioner
needing more MPCG iterations rather than a hang: with the hierarchy also
truncated the same run completes in 163 s.

## Further things ruled out

* **Not an overrun of a level's own arrays.** Padding `s` by 64 entries,
  and separately padding `z` and `b` by 64 each, leaves the abort
  deterministic at 3/3. Bounds guards on every `z[ij]` write in all three
  smoothing routines never fire.
* **Not reproducible under valgrind** (hongkong, 5 threads): exits 0 with
  no invalid read or write. Together with the clean AddressSanitizer runs,
  no memory tool available on these machines reproduces it, consistent with
  the timing-perturbation argument above.

## A separate defect found along the way

Valgrind reports 565 uninitialised-value errors in 11 contexts, all
`gauss_seidel()` called from `thread_speed_test` via `tune_threads`. The
tuner benchmarks the smoothers on arrays that have not been initialised.
That is harmless for the data, since the results are discarded, but the
timings it produces are taken on whatever happens to be in memory, and
denormals or NaNs there would be slow in a way that has nothing to do with
the thread count being tested. It may be worth zeroing the scratch arrays
before timing on them.

Separately, `gauss_seidel_reverse` in the strip-based path (`gs_mode >= 2`)
indexes `ol[num_l + t]` for `t` in `0..nthr_smooth-1`, while `ol` is
allocated with exactly `num_l` elements and only those are passed to
`omp_init_lock`. Every index the reverse sweep uses is therefore past the
end of the array and never initialised. This is *not* the bug documented
here, because `x_solve` sets `gs_mode = 0` and never takes that path, but
it will bite anyone who does use strip mode with a symmetric V-cycle.

## The December fixes do not fix this, and they hide it

Two defects were fixed in `d0b023d` and `6ac6110` (the lock array, and
`tune_threads` timing on uninitialised arrays). On zosma the failure then
stopped reproducing, which looked like a cure. It is not one. Controlled
build variants, grid 384 walled, 5 and 6 threads:

| variant | `tgmg.hh` | `tune_threads` | result |
|---|---|---|---|
| A | `num_l_alloc` added | `temp_b` + zeroing | ok 2/2 |
| B | `num_l_alloc` added | `temp_b`, no zeroing | ok 3/3 |
| C | `num_l_alloc` added | **original** | ok 3/3 |
| D | **pristine** | **original** | **abort 6/6** |

C differs from D only by the `int num_l_alloc` member, and for `gs_mode=0`
that member is inert: `num_l` is 0, so `num_l_alloc` is 0, `ol` is NULL,
and not one instruction of the lock code runs. Its only effect is four more
bytes in `tgmg_base`, which changes the object's size and so the heap
layout. The corruption still happens; it merely lands somewhere glibc does
not check.

**This is worse than the abort.** The abort was the only indication that
anything was wrong. A build that corrupts the heap quietly is harder to
catch than one that dies, and anyone pulling the current TGMG and finding
the crash gone on Linux will reasonably but wrongly conclude it is fixed.

Both fixes should stay: the lock overflow is real for `gs_mode >= 2`, and
timing on indeterminate values is real. Neither addresses this bug, and the
commit messages should not be read as claiming otherwise.

The same caution applies to every "the symptom went away" result in this
file, including the earlier lock-array padding experiment, which also moved
the layout and also looked like a cure for one run in nine.

## Strip mode, and what it does not yet prove

With `x_solve` built `-DX_SOLVE_GS_MODE=2`, so that TGMG uses the
strip-based smoother instead of the red-black one, zosma is clean at every
thread count from 1 to 8, three reps each, 24 of 24.

That is consistent with the fault living in the `gs_mode < 2` path, which
would be a useful narrowing. But it is not yet established, because strip
mode also perturbs the layout: `num_l` becomes `nthr_max-1` rather than 0,
so an `omp_lock_t` array is allocated where previously `ol` was NULL. By
the argument above, that alone could be the whole effect.

The experiment that would separate them: build `gs_mode = 0` with a dummy
allocation the same size as strip mode's lock array and nothing else
changed. If that is also clean, the layout explains it and strip mode tells
us nothing about the code path. If it still aborts, the red-black path is
genuinely implicated.

A layout-independent detector would be worth more than any of this. A
canary region allocated around each level's arrays, checked after every
V-cycle, would say *when* the corruption happens rather than whether this
particular binary happens to survive it.

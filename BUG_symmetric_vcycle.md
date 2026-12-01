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

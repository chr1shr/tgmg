#ifndef TGMGPP_CONFIG_HH
#define TGMGPP_CONFIG_HH

/** The maximum number of grid levels to allocate storage space for. */
const int tgmg_max_levels=32;

const int jacobi_per_loop=100;
const int max_jacobi_loops=400;

const int gs_per_loop=20;
const int max_gs_loops=2000;

const int sor_per_loop=20;
const int max_sor_loops=1000;

const int v_cycle_per_loop=4;
const int max_v_cycle_loops=1000;

const int fmg_per_loop=2;
const int max_fmg_loops=1000;

/** The number of grid points at which to stop introducing coarser grids. */
const int tgmg_grid_min=10;

/** The default for the maximum number of grid points to solve exactly, if the
 * direct solver is used. */
const int tgmg_direct_points=300;

/** If a grid direction does not divide evenly then the end cell on the coarser
 * grid is narrower than the others. When its width relative to the other cells
 * would be below this threshold, it is merged into the neighboring cell. */
const double tgmg_merge_threshold=0.3;

/** The default initial number of V-cycles to use when solving the multigrid
 * problem. */
const int tgmg_predict_init=8;

/** A default multiplier to apply to the internal counter for tracking the
 * number of V-cycles required. After each solve, the counter is decreased by
 * one (plus an additional multiplicative decay factor). The smaller the
 * multiplier, the more aggressive the solver is at trying to reduce the
 * required number of V-cycles. */
const int tgmg_predict_mult=16;

/** A default decay factor to try and lower the number of multigrid cycles
 * performed at each time. */
const int tgmg_predict_decay=32;

/** The default maximum number of V-cycles to perform before bailing out with
 * an error. */
const int tgmg_predict_max_iters=2048;

/** The default number of V-cycles to perform after reaching the tolerance, to
 * achieve further accuracy. */
const int tgmg_predict_extra_iters=1;

#ifdef _OPENMP
#include "omp.h"
/** The minimum duration in seconds of each group of timing trials in the thread
 * tuning. This is a fixed time rather than a multiple of omp_get_wtick(), since
 * that is 1 us on macOS but 1 ns on Linux, where a multiple of it gives trials
 * that are too short to be meaningful. */
const double tgmg_time_group=1e-3;
/** The minimum total duration in seconds over which to time each choice of
 * thread number. */
const double tgmg_time_max=3.2e-3;
const double tgmg_f_bail_factor=3;
/** The number of grid points per thread for which multithreading is likely to be
 * worthwhile, used to make an initial guess before the threads are tuned. The
 * GCC OpenMP library can start a parallel region much more quickly on Linux. */
#ifdef __linux__
const int tgmg_points_per_thread=512;
#else
const int tgmg_points_per_thread=4096;
#endif
#endif

const double tgmg_retune_interval=3600.;
/** The default penalty for using more threads. When tuning, the time taken with
 * k threads is multiplied by one plus k times this value. A small penalty
 * avoids using threads where the benefit is too small to measure reliably, but
 * a large one makes the V-cycles slower. */
const double tgmg_default_resource_factor=0.03;

/** A status value to return if a fatal error is encountered. */
#define TGMGPP_ERROR 1

#endif

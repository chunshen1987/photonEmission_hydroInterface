# OpenMP fluid-cell loops

This note covers item 5 of the
[emission performance review](2026-12-04-emission-performance-review.md).
Both standalone cell loops now run on several threads. The results match
the serial code at the printed precision.

## Design

- **What runs in parallel.** The boost-invariant driver
  (`calPhotonemission`) runs the transverse-plane cells of each time
  frame in parallel. The 3D driver (`calPhotonemission_3d`) splits the
  cell list into runs of equal proper-time index and runs each run in
  parallel. The progress output is unchanged. Both loops use
  `schedule(static, 1)`, which hands neighboring cells to different
  threads. Hot central cells and cold edge cells are spread over all
  threads, and the assignment depends only on the thread count.
  [Loops](../src/PhotonEmission.cpp)
- **Per-thread scratch.** The shared buffers for local-rest-frame
  energies, shear and bulk inputs, dilepton energies, and rates are
  replaced by one `CellWorkspace` per thread. Each workspace is sized
  for the spacetime-rapidity nodes of the path that uses it. The
  momentum grids are built once in the constructor and then only read.
- **Per-thread accumulators.** Each `ThermalPhoton` holds one `Tally`
  per thread: the spectrum moments, the per-cell scratch, and the
  differential T–τ and x–τ diagnostics. Each `ThermalDilepton` holds
  one moment array per thread. Threads pick their slot with
  `omp_get_thread_num()`. `mergeThreadResults()` adds slots 1, 2, … into
  slot 0 in that order. It runs at the end of each driver and again in
  `outputPhotonSpvn()`, so the streaming `addMusicCell` API also merges
  before writing. The raw moments are summed before normalization.
- **Shared state made safe.**
  - `Hydroinfo_MUSIC::getHydroValues` built its lookup index on first
    use. The boost-invariant driver now builds it first with the new
    `prepareInterpolation()`.
  - The NLO dilepton rate set the process-global GSL error handler on
    every Fermi–Dirac evaluation. The constructor now sets it once. It
    remains process-global, as before. It is now installed when the
    channel is constructed rather than at the first rate evaluation.
  - The out-of-range temperature warning flag is now `std::atomic`,
    so the warning still prints once.
  - The HDF5 reader, the rate tables, and the rate functions are
    read-only during the loop, by inspection.
- **Build.** CMake option `use_openmp`, ON by default, links
  `OpenMP::OpenMP_CXX` when it is found. For Apple Clang, CMake uses
  Homebrew's `libomp` if `brew --prefix libomp` exists. Without
  OpenMP the build is serial and `ThreadSupport.h` reports one thread.
  The thread count is fixed when `PhotonEmission` is constructed
  (`omp_get_max_threads()`), and the loops request exactly that many.

## Memory

Each thread adds one workspace and one set of moments per channel. The
workspace holds five buffers of
`eta_nodes × n_y × n_p × n_phi` (photon) or `× n_M × 4` (dilepton)
doubles, plus three rate buffers. At the defaults with 20 mirrored
spacetime-rapidity nodes in the boost-invariant path, this is about
8 MB per thread. In 3D it is far smaller. When `differential_flag` is
on, each thread also stores its own diagnostic histograms: about 2 MB
per photon channel per thread at the default 50 × 50 bins and `np=12`.

## Checks

Built in Release mode with Apple Clang 21, Homebrew libomp, GSL 2.8, and
HDF5 2.1.1 on a 10-core arm64 Mac. The baseline was commit `2c35d3c`.
Synthetic MUSIC fixtures used the 17-float header and 19-float records
with baryon, shear, and bulk fields. Temperatures ranged over
0.12–0.36 GeV, with nonzero flow, `muB`, and stresses. The generator
script and fixtures were temporary and are not in the repository.

| Case | Grid (x, y, η, τ) | Options | Files |
| --- | --- | --- | ---: |
| 3D | 12 × 12 × 3 × 3 | `differential_flag=10` | 575 |
| boost-invariant | 14 × 14 × 1 × 4 | `neta=6` (12 mirrored nodes) | 119 |
| 3D, larger | 20 × 20 × 5 × 4 | defaults | 119 |

- Every output file was **byte-identical** to the baseline for the
  serial build (`-Duse_openmp=OFF`) and for the OpenMP build at 1, 2,
  4, 8, and 10 threads. The changed summation order is below the
  printed six digits on these fixtures. Larger runs may still differ in
  the last printed digit across thread counts. A fixed thread count is
  reproducible because the schedule and merge order are fixed.
- A ThreadSanitizer build reported no races for the 3D case (with
  diagnostics) or the boost-invariant case at 4 threads.
- Wall time for the larger 3D fixture, including table loading and
  output:

| Threads | 1 | 2 | 4 | 8 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Time (s) | 4.04 | 2.14 | 1.22 | 0.96 | 0.84 |

The baseline took 4.16 s. On the boost-invariant fixture, the time fell
from 4.40 s to 0.96 s at 10 threads. Gains above 4 threads are smaller
on this machine. Its cores are not all the same speed, and table loading
and output still run on one thread.

## Not covered

- No HDF5 (`hydro_flag=0`) fixture was run. That path shares the
  parallel loop body with the boost-invariant MUSIC path. It differs only
  in the reader call, which reads arrays the file loaded in full up front.
- The in-memory MUSIC caller has not been run against this version.
  The 3D driver calls `addMusicCell` from inside its parallel region,
  which exercises the concurrent API. Callers must not call the drivers
  themselves from inside a parallel region. With nested parallelism off,
  every caller thread would be thread 0 and share one slot.
- Timings come from small synthetic fixtures. Measure production events
  before choosing a thread count for batch jobs.

# Emission performance review

QGP dilepton rate evaluation is the main runtime target on the measured
MUSIC inputs. HDF5 buffer allocation is a separate memory target. The
hadron-gas path spends most of its cell-loop time in photon accumulation.

## Findings in priority order

1. **Optimize the leading-order dilepton kernel first for QGP workloads.**
   The general `rho_LO` branch calls 12 GSL Fermi–Dirac functions per
   momentum point. Each wrapper also sets the process-global GSL error
   handler. At the default grid, one accepted QGP cell can evaluate 35,200
   dilepton points per channel in 3D or 704,000 on the standalone
   boost-invariant path with 20 mirrored spacetime-rapidity nodes. Benchmark
   a stable `log1p`/`exp` implementation for the order-zero function,
   reuse the four common arguments, and hoist cell- or mass-invariant work
   such as `muB/(3T)` and temperature factors. Profile the order-one and
   order-two functions individually before considering changes to their
   evaluation. Resolve the global handler as a library integration decision
   before attempting cell parallelism. Check small spatial momentum, both
   signs of `muB`, both lepton species, the pair threshold, and the
   large-argument tails.
   [LO wrappers and kernel](../src/DileptonQGPLO.cpp#L41) ·
   [Dilepton rate loop](../src/ThermalDilepton.cpp#L107).

2. **Reuse NLO interpolation along the axes that are constant across points.**
   The interpolator searches four axes and reads 16 corners for every
   tabulated point. `alpha_s` is fixed per run, `|muB|/T` per cell, and
   `M/T` per cell and invariant-mass bin. Precompute the relevant brackets
   and weights at those scopes. Benchmark reducing the first three axes
   into a short transverse/longitudinal row over `k/T` when a mass bin
   uses the tabulated branch. Keep the current clamping, small-`k/T`
   polarization treatment, and LO, OPE, and AMY branches. Check table
   edges and extrapolation separately. A polarization-paired contiguous
   layout can be evaluated in the same kernel benchmark.
   [NLO interpolation](../src/DileptonQGPNLO.cpp#L156) ·
   [NLO extrapolation](../src/DileptonQGPNLO.cpp#L274).

3. **Right-size HDF5 allocations.** The reader allocates all 17 fields
   for `HydroinfoBuffersize` frames even when the file contains fewer
   frames and viscosity is disabled. A six-frame, 72 × 72 input reached
   406.6–406.7 MiB at the default capacity of 500 and 21.7 MiB at a
   capacity of six. The emitted files were byte-identical. Use the actual
   frame count for the existing eager reader and allocate viscous fields
   only when they are read. A two-frame cache is a further option for the
   monotonic driver, after checking interpolation, final-frame clamping,
   and other readers that may query frames out of order.
   [Allocation](../src/Hydroinfo_h5.cpp#L300) ·
   [Dataset reads](../src/Hydroinfo_h5.cpp#L437) ·
   [Interpolation](../src/Hydroinfo_h5.cpp#L671).

4. **Skip unused kinematics and reduce photon memory passes.** Both drivers
   build dilepton energies before checking whether the QGP fraction is
   positive. Compute the phase weights once up front and skip those energies
   in pure hadron-gas cells. For QGP cells, cache transverse mass by `(M,pT)`
   and hoist the fixed rapidity factors. Preserve the signed spacetime
   rapidity nodes and the in-memory API's caller-supplied rapidity shift.
   The drivers also fill full arrays with cell-constant bulk inputs and
   perform shear work in the inviscid path. Pass bulk as a scalar and skip
   the corresponding rate evaluations and contraction when corrections are
   disabled. Photon rate buffers are cleared and then written by rate
   routines. Use overwrite-only scratch where the routines guarantee a
   full write. Benchmark reusing the energy brackets for equilibrium, shear,
   and bulk interpolation when the table grids match. On the measured
   hadron-gas case, photon accumulation outside the rate routines took
   about 0.36 s of the 0.54 s cell loop, so profile the Fourier projection
   and the rate-buffer traversal before investing in table lookup changes.
   [Boost-invariant loop](../src/PhotonEmission.cpp#L399) ·
   [3D and in-memory cell kernel](../src/PhotonEmission.cpp#L585) ·
   [Channel dispatch](../src/PhotonEmission.cpp#L726) ·
   [Photon rate buffers](../src/ThermalPhoton.cpp#L354).

5. **Parallelize cells with private accumulators after isolating shared
   state.** Both standalone loops are serial. One `PhotonEmission` owns
   writable scratch and output moments, and the MUSIC reader lazily
   initializes its interpolation index. Use private scratch and moments,
   share immutable rate tables, prepare shared indexes before workers run,
   and merge raw moments in a defined order before normalizing. Include a
   memory budget for per-worker differential diagnostics and measure scaling
   alongside other event stages. The local iEBE-MUSIC script sets
   `OMP_NUM_THREADS` for the photon process, and the current CMake build and
   driver supply no OpenMP cell loop. The local MUSIC in-memory caller
   serially calls `addMusicCell` for every sample and, in boost-invariant
   mode, again for each rapidity node. It could benefit from a batch API
   that keeps one cell's thermodynamic setup across the nodes.
   [Driver scratch](../src/PhotonEmission.h#L41) ·
   [MUSIC index and lookup](../src/Hydroinfo_MUSIC.cpp#L196) ·
   [Build configuration](../CMakeLists.txt).

## Measurement and scope

Reviewed revision `6bb0c716fbd69f220799bbabd330595a9463f921`. Built
with AppleClang 21, GSL 2.8, and HDF5 2.1.1 on arm64 macOS using CMake
Release (`-O3`). The wall-clock breakdown uses scoped C++ timers in a
temporary source copy and excludes startup and file output from the
cell-loop time. Timed regions are inclusive. Values are rounded and
best used to compare where each run spent time.

| Standalone MUSIC fixture | Cells | Cell loop | LO rates | NLO rates | Photon accumulation, including rates |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3D QGP | 900 | 22.72 s | 16.80 s | 5.06 s | 0.22 s |
| 3D mixed | 1,296 | 17.75 s | 13.24 s | 3.92 s | 0.15 s |
| 3D hadron gas | 3,840 | 0.54 s | — | — | 0.44 s |
| Boost-invariant mixed | 300 | 77.44 s | 58.23 s | 17.51 s | 0.27 s |

The synthetic MUSIC files use the current 17-float header and 19-float
viscous and baryon cell records. The grids were 10 × 10 × 3 × 3,
12 × 12 × 3 × 3, 16 × 16 × 3 × 5, and 10 × 10 × 1 × 3 in
`(x,y,eta,tau)` order. Proper time starts at 0.5 fm/c with a spacing of
0.125 fm/c. Transverse spacing is 0.25 fm and the 3D spatial-rapidity
spacing is 0.2. For zero-based cell indices `ix`, `iy`, `it`, and `ieta`,
the temperature linearly spans each fixture's range with the fraction
`((37*ix + 19*iy + 11*it + 7*ieta) % 103) / 102.0`. The temperature
ranges were 0.20–0.36, 0.12–0.36, 0.12–0.17, and 0.12–0.36 GeV.
The runs used the repository rate tables and momentum defaults
(`np=20`, `nphi=40`, `nMInv=11`, `norder=10`, `neta=10`), the sharp
transition at 0.18 GeV, and active viscous and baryon corrections.
The instrumented and standard builds produced 124 byte-identical output
files on each of two smaller mixed fixtures, one 3D and one boost-invariant.

The HDF5 test used six frames with spacing 0.125 fm/c, transverse
spacing 0.25 fm, temperature 0.09 GeV, and viscosity disabled. All
cells were below the emission cut to isolate reader allocation. Peak
resident memory was measured with `wait4` in fresh processes using
`HydroinfoBuffersize=6` and `HydroinfoBuffersize=500`, twice each.

These measurements cover synthetic standalone workloads. The relative
costs on production events and the in-memory MUSIC path remain to be
measured.

## LO kernel and HDF5 buffer changes

The LO kernel evaluates the three Fermi integrals at each distinct
argument together and reuses the result at zero baryon chemical
potential. It computes the order-zero integral with a stable `log1p`
expression. For the other two integrals at `|x| >= 4`, it uses the
convergent nine-term fugacity series and the inversion identities for
negative `x`. For `z = -exp(-|x|)`, the first omitted term bounds the
relative truncation error by about `2.4e-18` for order two and less for
order three. The central interval still uses GSL for those two integrals.
For `k/T < 0.1`, the cancellation-sensitive general branch uses the
original three GSL evaluations for `|x| < 40`. The existing analytic
small-momentum branch, lepton mass factor, and rate normalization are
preserved. The LO kernel no longer changes the process-global GSL error
handler. [LO implementation](../src/DileptonQGPLO.cpp).

The eager HDF5 reader allocates the frame count in the file. It allocates
shear and bulk fields when both the file and reader enable viscosity.
`HydroinfoBuffersize` remains the maximum permitted frame count. Direct
on-lattice and interpolated queries return zero viscous fields when
viscous storage is disabled. [HDF5 implementation](../src/Hydroinfo_h5.cpp).

The CMake Release build used the same toolchain and rate tables as the
review baseline. The following checks passed.

- Compared the Fermi integrals with GSL over 20,001 evenly spaced
  arguments from −50 to 50 plus branch-boundary and large-argument cases.
  The maximum relative error for normal values was `1.53e-14`.
  Compared the LO spectral function at 25,000 fixed-seed points and
  checked the analytic small-momentum limit. The largest difference
  normalized by the trace was `2.23e-10`.
- Compared 676 output files per MUSIC run for mixed 3D and
  boost-invariant fixtures with diagnostics, signed momentum rapidity,
  both lepton species, and baryon and viscous corrections. Also exercised
  zero baryon chemical potential and a dedicated small-momentum run.
  The first three comparisons were byte-identical. Six LO files in
  the small-momentum run differed within the output tolerance. The
  comparisons used `3e-6` relative tolerance at the printed precision,
  `2e-12` absolute for harmonics near zero, and `1e-35` absolute for
  yields near zero. Photon and NLO files were byte-identical. A separate
  muon check gave zero yield below threshold and positive yield above it.
- Compared all 124 output files for each combination of stored and
  requested HDF5 viscosity flags, with emission sampled at both frame
  boundaries and halfway between frames. They were byte-identical.
  Direct reader checks covered the final on-lattice frame, reloading
  with different viscosity flags, and rejection of an undersized cap
  and a frame index one past the end.
- On the six-frame 72 × 72 inviscid HDF5 fixture above, peak RSS at a
  frame cap of 500 fell from 406.6 MiB to 18.7 MiB. At a frame cap of six,
  peak RSS fell from 21.7 MiB to 18.7 MiB. The 124 outputs in each run
  were byte-identical.

With the default momentum grid and synthetic QGP temperatures of
0.20–0.36 GeV, the median end-to-end CPU time over three runs was:

| Standalone MUSIC fixture | Hydro cells | Previous | Optimized | CPU time saved |
| --- | ---: | ---: | ---: | ---: |
| 3D with baryon correction | 441 | 6.526 s | 5.490 s | 16% |
| 3D with `turn_on_muB=0` | 441 | 3.850 s | 2.357 s | 39% |
| Boost-invariant with baryon correction | 32 | 4.991 s | 4.326 s | 13% |

The timings include rate-table startup and output. For each row the
124 output files passed the same numerical comparison. Three LO files
per row differed at the printed precision. These are synthetic fixture
measurements.

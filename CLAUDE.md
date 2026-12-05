# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

C++11 code that computes thermal photon (and dilepton) emission from a relativistic heavy-ion hydrodynamic medium (typically MUSIC output). It convolves tabulated/analytic emission rates over the space-time fluid cells and outputs spectra and anisotropic flow coefficients v_n.

## Build

Dependencies: GSL and HDF5 (both found via CMake `find_package`).

```bash
./compile.sh [ncores]   # runs formatCode.sh, then cmake + make + install in a temporary build/ dir
```

- Installs `hydro_photonEmission.e` into the repo root and `libhydro_photonEmission` into `lib/`.
- OpenMP is optional (`use_openmp`, default ON). On macOS, CMake falls back to Homebrew's `libomp` for Apple Clang; without OpenMP the build is serial. `OMP_NUM_THREADS` sets the thread count.
- `compile.sh` runs `formatCode.sh` first, which applies `clang-format -i -style=file` (repo `.clang-format`) to everything in `src/` — expect formatting diffs if you edited by hand.
- Source lists live in `src/CMakeLists.txt`; add new `.cpp` files there. The `GNUmakefile`s (h5c++ based) are legacy and their source lists are out of date — don't rely on them.
- There is no test suite. A `unittest` CMake option toggles doctest macros but no tests exist.

## Running

Run from the repo root (all paths are relative to the working directory):

```bash
./hydro_photonEmission.e                       # reads photonParameters.input
./hydro_photonEmission.e hydro_flag=2 neta=20   # override any parameter as key=value
```

- Parameters: `photonParameters.input`, overridable via command-line `key=value`. `ParameterReader` lowercases names, so lookups are case-insensitive.
- Hydro inputs are `results/evolution_all_xyeta.dat` for `hydro_flag=2` or `results/JetData.h5` for `hydro_flag=0`. Generate the MUSIC file with `output_evolution_data=2`.
- Emission rate tables are read from `ph_rates/` (a library caller can set another directory with `ParameterReader::setRatePath` before constructing `PhotonEmission`; `rate_<channel>_{eqrate,viscous,bulkvis}.dat`; alternative table sets are zipped in `ph_rates/backups/`).
- Azimuth-integrated spectra and harmonics are written to `results/`, including
  `<channel>_{eq_,}{Spvn,Spvn_inte}.dat`. `delta_y_max > 0` skips the
  rates of (momentum rapidity, cell) pairs with |y − Y_cell| above it, where
  Y_cell is the cell's longitudinal flow rapidity (default 3; `<= 0` evaluates every pair). The `nphi` parameter sets the number
  of uniform (trapezoidal) azimuthal nodes over [0, 2π) and must be at least
  `2*norder - 1`; `np` sets Gauss–Legendre nodes in ln pT over
  [`photon_q_i`, `photon_q_f`] (linear in pT if `photon_q_i <= 0`). Harmonics
  n = 0 … `norder`-1 are written. See `docs/2026-12-04-momentum-quadrature.md`.
- `utilities/make_plots.py <results_dir>` plots results; `utilities/generate_jobs.py` builds cluster batch jobs.

## Architecture

Flow in `src/main.cpp`: read parameters → build eta Gauss quadrature → construct `PhotonEmission` → load hydro medium according to `hydro_flag` → `calPhotonemission` (boost-invariant, integrates over eta grid) or `calPhotonemission_3d` (full 3D, chosen when a `hydro_flag=2` medium is not boost-invariant) → sum channels and compute spectra/v_n → write output.

- **Hydro readers** use the shared `HydroReadMode` values in `data_struct.h`. Mode 0 selects `HydroinfoH5`. Mode 2 selects `Hydroinfo_MUSIC` and accepts the 16- and 17-field headers for MUSIC's sparse evolution file.
- **`PhotonEmission`** (`PhotonEmission.*`): driver that owns all emission channels (as `unique_ptr`s), loops over fluid cells, boosts photon momenta into the local rest frame (`tensor_trans.*`), applies temperature cuts / QGP–HG switching (sharp at `T_sw_low` by default; optional linear blend up to `T_sw_high`; enforced 0.140 ≤ `T_sw_low` ≤ `T_sw_high` ≤ 0.180 GeV), and accumulates per-channel spectra. Channels are instantiated in `InitializePhotonEmissionRateTables()`.
- **Rate channels**: base class `ThermalPhoton` (photons) and `ThermalDilepton` (dileptons) provide table loading (`Table2D`), interpolation, and virtual hooks `analyticRates`, `NetBaryonCorrection`, `analyticRatesShearVis`, `analyticRatesBulkVis`. Subclasses implement specific processes: `QGP2to2Total`, `QGPAMYCollinear`, `HadronGasRhoSpectralFunction`, `HadronGasPipiBremsstrahlung`, `HadronGasPiRhoOmega`, `DileptonQGPLO`, `DileptonQGPNLO`. A plain `ThermalPhoton` with a channel name reads that channel purely from `ph_rates/` tables (e.g. `HG_2to2_meson_total`, and the individual HG channels enabled by `calHGIdFlag=1`). Only one QGP dilepton channel is built: `turn_on_dilepton` (default 1) switches dileptons on or off, and `dilepton_rate_order` picks `DileptonQGPLO` (0) or `DileptonQGPNLO` (1, default). The photon QGP channels and the dileptons share `alpha_s` (g_s = sqrt(4 pi alpha_s)).
- Adding a channel means: subclass (or table-only `ThermalPhoton`), add a member + construction in `PhotonEmission`, include it in the cell loop accumulation and output sections (both `calPhotonemission` and `calPhotonemission_3d`), and add the `.cpp` to `src/CMakeLists.txt`.
- **Rapidity pairs**: each cell emits into a `RapidityPairs` list of (momentum rapidity bin, spacetime rapidity node, four-volume) pairs; the rate buffers hold one `[phi][pT]` block per photon pair and one `[M][phi][pT]` block per dilepton pair. Photon pairs are grouped by rapidity bin, dilepton pairs ordered by eta node, which reproduces the earlier summation order. `calPhotonemission_3d` passes zero `rapidity_shift`: MUSIC's `output_evolution_data=2` file holds the Cartesian lab-frame u^z (not τu^η) and the rest-frame stresses, so the cells are already in the lab frame (see `docs/2026-12-05-rapidity-cut.md`).
- **Threading**: both cell loops are OpenMP `parallel for` with `schedule(static, 1)`. Each thread has its own `CellWorkspace` (scratch buffers) in `PhotonEmission` and its own accumulator slot in every channel (`ThermalPhoton::Tally`, `ThermalDilepton::spectra_`), indexed by `omp_get_thread_num()`. `mergeThreadResults()` sums the slots in thread order at the end of each loop and in `outputPhotonSpvn()`. Channels and readers must stay read-only during the loop: no member writes in rate functions, and `Hydroinfo_MUSIC::prepareInterpolation()` builds its lazy index first.
- Viscous corrections: each channel tracks equilibrium, shear (`vis`), bulk (`bulkvis`) and total contributions separately; `differential_flag` enables extra outputs differential in T/tau or x/tau.
- `src/old_src/` contains unused legacy code (not built).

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
- `compile.sh` runs `formatCode.sh` first, which applies `clang-format -i -style=file` (repo `.clang-format`) to everything in `src/` — expect formatting diffs if you edited by hand.
- Source lists live in `src/CMakeLists.txt`; add new `.cpp` files there. The `GNUmakefile`s (h5c++ based) are legacy and their source lists are out of date — don't rely on them.
- There is no test suite. A `unittest` CMake option toggles doctest macros but no tests exist.

## Running

Run from the repo root (all paths are relative to the working directory):

```bash
./hydro_photonEmission.e                       # reads parameters.dat
./hydro_photonEmission.e hydro_flag=2 neta=20   # override any parameter as key=value
```

- Parameters: `parameters.dat`, overridable via command-line `key=value`. `ParameterReader` lowercases names, so lookups are case-insensitive.
- Input hydro data is read from `results/` (e.g. `results/evolution_all_xyeta.dat`, `results/evolution_xyeta.dat`, `results/music_input`, or `results/JetData.h5` for `hydro_flag=0`).
- Emission rate tables are read from `ph_rates/` (`rate_<channel>_{eqrate,viscous,bulkvis}.dat`; alternative table sets are zipped in `ph_rates/backups/`).
- Output is written to `results/` as `<channel>_{eq_,}{SpMatrix,Spvn,Spvn_inte}.dat`.
- `utilities/make_plots.py <results_dir>` plots results; `utilities/generate_jobs.py` builds cluster batch jobs.

## Architecture

Flow in `src/main.cpp`: read parameters → build eta Gauss quadrature → construct `PhotonEmission` → load hydro medium according to `hydro_flag` → `calPhotonemission` (boost-invariant, integrates over eta grid) or `calPhotonemission_3d` (full 3D, chosen when a `hydro_flag=2` medium is not boost-invariant) → sum channels and compute spectra/v_n → write output.

- **Hydro readers**: `HydroinfoH5` (`Hydroinfo_h5.*`, HDF5) and `Hydroinfo_MUSIC` (`Hydroinfo_MUSIC.*`, MUSIC binary). `hydro_flag` 1/3/2 map to internal MUSIC `hydroWhichHydro` modes 8/9/12; mode-specific branches inside `Hydroinfo_MUSIC.cpp` handle the different file formats and cell interpolation. `fluidCell` structs are in `data_struct.h`.
- **`PhotonEmission`** (`PhotonEmission.*`): driver that owns all emission channels (as `unique_ptr`s), loops over fluid cells, boosts photon momenta into the local rest frame (`tensor_trans.*`), applies temperature cuts / QGP–HG switching (sharp at `T_sw_low` by default; optional linear blend up to `T_sw_high`; enforced 0.140 ≤ `T_sw_low` ≤ `T_sw_high` ≤ 0.180 GeV), and accumulates per-channel spectra. Channels are instantiated in `InitializePhotonEmissionRateTables()`.
- **Rate channels**: base class `ThermalPhoton` (photons) and `ThermalDilepton` (dileptons) provide table loading (`Table2D`), interpolation, and virtual hooks `analyticRates`, `NetBaryonCorrection`, `analyticRatesShearVis`, `analyticRatesBulkVis`. Subclasses implement specific processes: `QGP2to2Total`, `QGPAMYCollinear`, `HadronGasRhoSpectralFunction`, `HadronGasPipiBremsstrahlung`, `HadronGasPiRhoOmega`, `DileptonQGPLO`, `DileptonQGPNLO`. A plain `ThermalPhoton` with a channel name reads that channel purely from `ph_rates/` tables (e.g. `HG_2to2_meson_total`, and the individual HG channels enabled by `calHGIdFlag=1`).
- Adding a channel means: subclass (or table-only `ThermalPhoton`), add a member + construction in `PhotonEmission`, include it in the cell loop accumulation and output sections (both `calPhotonemission` and `calPhotonemission_3d`), and add the `.cpp` to `src/CMakeLists.txt`.
- Viscous corrections: each channel tracks equilibrium, shear (`vis`), bulk (`bulkvis`) and total contributions separately; `differential_flag` enables extra outputs differential in T/tau or x/tau.
- `src/old_src/` contains unused legacy code (not built).

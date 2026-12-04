# AGENTS.md

## Scope

This C++11 project integrates thermal photon and dilepton emission rates over
relativistic heavy-ion hydrodynamic evolution to compute spectra and
anisotropic flow coefficients `v_n`. MUSIC binary output and HDF5 hydro data
are supported. Keep code maintenance, numerical changes, and changes to the
physics model independently reviewable.

## Build and run

- CMake is the maintained build system. It requires GSL and HDF5. Add new
  compiled sources to `src/CMakeLists.txt`. The `GNUmakefile` source lists are
  legacy. The code in `src/old_src/` is outside the CMake build.
- Build without modifying source files using the commands below. Format edited
  C++ files with the repository's `.clang-format` and keep formatting changes
  scoped to the task. The convenience script `./compile.sh [ncores]` runs
  `formatCode.sh` across `src/`, recreates `build/`, and installs the executable
  at the repository root and the shared library in `lib/`.

```sh
cmake -S . -B build
cmake --build build --parallel 4
```

- Run from a directory containing `parameters.dat`, `ph_rates/`, and
  `results/` with the required hydro files. All three paths resolve from
  the working directory. From the repository root with inputs staged, for
  example, run `./build/src/hydro_photonEmission.e hydro_flag=2 neta=20`.
  Command-line `key=value` entries override `parameters.dat`. Parameter
  names are case-insensitive.
- `results/` holds both hydro inputs and generated spectra and harmonics.
  Use separate run directories for baseline and modified runs so that
  results remain available for comparison. `utilities/make_plots.py`
  reads a results directory. `utilities/generate_jobs.py` prepares batch jobs.

## Code map

- `src/main.cpp` reads parameters, sets up the spacetime rapidity quadrature,
  selects the hydro reader, and dispatches the emission calculation.
  `hydro_flag=0` uses `Hydroinfo_h5` with `results/JetData.h5`.
  Flags 1, 2, and 3 map to MUSIC modes 8, 12, and 9, respectively, in
  `Hydroinfo_MUSIC`. Mode 12 reads `results/evolution_all_xyeta.dat` and
  can dispatch to either integration path based on the hydro metadata.
- `PhotonEmission` owns the channels, applies temperature cuts and QGP
  (quark–gluon plasma) and hadron-gas switching, integrates over fluid cells,
  and writes observables. For changes shared by both geometries, inspect
  `calPhotonemission` and `calPhotonemission_3d` together.
- `ThermalPhoton` and `ThermalDilepton` handle the rate and spectrum
  calculations for their channels. Rate implementations use analytic
  formulas, tables in `ph_rates/`, or both. When adding a channel, check
  registration in `InitializePhotonEmissionRateTables()`, accumulation in
  both applicable paths, inclusion in totals, and output.

## Physics and numerics

- Trace units and coordinate conventions from the hydro reader through the
  local-rest-frame rate to the final observable. Use `PhysConsts::hbarC`
  from `src/data_struct.h` for GeV–fm conversions. Keep momentum rapidity
  `y` distinct from spacetime rapidity `eta`. Check the metric and tensor
  conventions in `tensor_trans.*`, the shear-stress normalization for the
  selected hydro format, and the proper-time Jacobian and quadrature weights.
- Treat defaults, rate tables, interpolation and extrapolation policies,
  viscous regulators, and observable normalizations as part of the physics
  model. When changing one, document the motivation, equation or rate-table
  provenance, applicable range, and expected effect. The existing switch
  is sharp when `T_sw_high` is omitted or equals `T_sw_low`. A wider
  window blends rates linearly within the supported 0.140–0.180 GeV bounds.
- Preserve distinctions between equilibrium, shear, bulk, and total
  contributions. Signed viscous corrections can be physical. Check
  downstream readers before changing output filenames, columns, ordering,
  or units. Preserve the meaning of existing input files and parameters.
- Profile representative cases before optimizing cell or momentum loops.
  Changes to precision, compiler math flags, or reduction order need a
  numerical comparison as well as a timing measurement.

## Validation

There is no configured test suite. The CMake `unittest` option only controls
doctest macros. Choose checks that exercise the behavior changed.

- Build C++ changes with CMake. For numerical changes, compare baseline and
  modified runs with the same hydro input, rate tables, parameters, and
  compiler settings. Record the code revision, input and rate-table
  versions, overrides, and any tolerances used.
- Compare yields and `v_n` separately, using absolute tolerances near zero
  and relative tolerances at meaningful scales. Useful limits include a
  static isotropic medium with vanishing anisotropic harmonics, zero
  viscous fields with equilibrium-only emission, and refinement of an
  affected integration grid. For rate changes, exercise relevant table
  boundaries and both ends of a changed switching window.
- Cover the boost-invariant and full 3D paths when both are affected.
  Report the checks actually run and identify any comparison blocked by
  missing hydro inputs or a reference dataset.

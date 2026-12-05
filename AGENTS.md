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

- Run from a directory containing `photonParameters.input`, `ph_rates/`, and
  `results/` with the required hydro files. All three paths resolve from
  the working directory. From the repository root with inputs staged, for
  example, run `./build/src/hydro_photonEmission.e hydro_flag=2 neta=20`.
  Command-line `key=value` entries override `photonParameters.input`. Parameter
  names are case-insensitive.
- `results/` holds both hydro inputs and generated spectra and harmonics.
  Use separate run directories for baseline and modified runs so that
  results remain available for comparison. `utilities/make_plots.py`
  reads a results directory. `utilities/generate_jobs.py` prepares batch jobs.
- For batch or iEBE-MUSIC integration changes, trace the handoff from the
  generated stage script through the MUSIC output to this executable and
  downstream collection. Check launch arguments, working directories,
  input and output paths, exit statuses, and restart behavior as applicable.

## Code map

- `src/main.cpp` reads parameters, sets up the spacetime rapidity quadrature,
  selects the hydro reader, and dispatches the emission calculation.
  `hydro_flag=0` uses `Hydroinfo_h5` with `results/JetData.h5`.
  `hydro_flag=2` uses `Hydroinfo_MUSIC`, which reads
  `results/evolution_all_xyeta.dat` from MUSIC `output_evolution_data=2`.
  It accepts both the current 17-field header and the earlier 16-field
  header for that format, and dispatches by the hydro geometry.
- `PhotonEmission` owns the channels, applies temperature cuts and QGP
  (quark–gluon plasma) and hadron-gas switching, integrates over fluid cells,
  and writes observables. For changes shared by both geometries, inspect
  `calPhotonemission` and `calPhotonemission_3d` together.
- `ThermalPhoton` and `ThermalDilepton` handle the rate and spectrum
  calculations for their channels. Rate implementations use analytic
  formulas, tables in `ph_rates/`, or both. When adding a channel, check
  registration in `InitializePhotonEmissionRateTables()`, accumulation in
  both applicable paths, inclusion in totals, and output.

## Scientific correctness and reproducibility

- Trace quantities across executable and file boundaries, from the hydro
  producer through the local-rest-frame rate to the final observable. Verify
  units, headers, array ordering, coordinate systems, proper-time and grid
  conventions, and tensor components against both the producer and consumer.
  Distinguish momentum rapidity `y`, pseudorapidity, and spacetime rapidity
  `eta_s` (called `eta` in the integration code). Use `PhysConsts::hbarC`
  from `src/data_struct.h` for GeV–fm conversions. Check the metric and
  tensor conventions in `tensor_trans.*`, shear-stress normalization,
  the proper-time Jacobian, and quadrature weights.
- Treat defaults, rate tables, interpolation and extrapolation policies,
  viscous regulators, and observable normalizations as part of the physics
  model. When changing one, document the motivation, equation or rate-table
  provenance, applicable range, and expected effect. The existing switch
  is sharp when `T_sw_high` is omitted or equals `T_sw_low`. A wider
  window blends rates linearly within the supported 0.140–0.180 GeV bounds.
- Preserve distinctions between equilibrium, shear, bulk, and total
  contributions. Signed viscous corrections can be physical. Check
  downstream readers before changing output filenames, columns, ordering,
  or units. Preserve physical defaults, parameter mappings, HDF5 schemas,
  and observable definitions unless the task calls for a change. Document
  intended changes in units, normalization, precision, or compatibility.
- Keep event IDs, seeds, initial conditions, hydro results, and any associated
  surfaces or particle samples linked across parallel jobs, retries, and
  checkpoint restores. When changing stochastic workflows, record the
  seed strategy and distinguish independent hydro events from oversamples
  of the same event.
- For collider-data comparisons, record the collision system and
  `sqrt(s_NN)`, experiment and data reference, centrality definition,
  kinematic cuts, event and particle weights, observable method, and
  uncertainty treatment as applicable. Match acceptance and observable
  definitions before interpreting discrepancies.
- Record the repository and relevant external revisions, parameter files
  and overrides, hydro and rate-table identifiers, seed or event range
  when applicable, and compiler or runtime settings that affect the result.
- Profile representative cases before optimizing cell or momentum loops.
  Changes to precision, compiler math flags, or reduction order need a
  numerical comparison as well as a timing measurement.

## Validation

There is no configured test suite. The CMake `unittest` option only controls
doctest macros.

- Start with the smallest check that exercises the changed behavior. Use
  temporary run directories, synthetic hydro or HDF5 fixtures, and stub
  executables for file handoffs and failure paths as appropriate. Use a
  small fixed-seed run for stochastic workflow integration and an ensemble
  with stated tolerances and uncertainties for stochastic physics results.
- Build C++ changes with CMake. For numerical changes, compare baseline and
  modified runs with the same hydro input, rate tables, parameters, and
  compiler settings. Check relevant conservation laws, symmetries, limits,
  or grid and timestep convergence against a suitable reference. State the
  tolerance and why it is appropriate when reporting agreement.
- Compare yields and `v_n` separately, using absolute tolerances near zero
  and relative tolerances at meaningful scales. Useful limits include a
  static isotropic medium with vanishing anisotropic harmonics, zero
  viscous fields with equilibrium-only emission, and refinement of an
  affected integration grid. For rate changes, exercise relevant table
  boundaries and both ends of a changed switching window.
- Cover the boost-invariant and full 3D paths when both are affected. For
  workflow changes, exercise the normal generated entry point when available.
  Check exit status propagation, output contents, and restart behavior.
  Test missing or partial artifacts when changing recovery or packaging.
- Follow the existing Python style. Use the applicable YAPF configuration
  when editing Python in the iEBE-MUSIC integration. Limit formatting to
  affected files. Report which checks ran and which require external
  packages, datasets, or cluster resources.

## Investigation reports

- Save a Markdown summary of every investigation under `docs/` before
  closing the task. Use a descriptive filename such as
  `docs/YYYY-MM-DD-short-topic.md`. Update the existing report when
  continuing the same investigation.
- Create `docs/README.md` when adding the first report. Update it whenever
  a Markdown note under `docs/` is added, materially revised, renamed, or
  removed. Keep one short summary and relative link per note.
- Include the scope, main findings, source paths or references, checks
  performed, and remaining uncertainties. Include reproduction details
  and scientific provenance when relevant. Distinguish demonstrated
  results from code-reading inferences and proposed changes.
- Link the report in the final response. Keep large event outputs and
  temporary fixtures out of the repository.

## Git commits

- Give each commit a concise subject and a brief summary of the main
  changes in the message body.
- For AI-written commits, put the agent name on the final line of the
  message body after the summary, for example `AI agent: OpenAI Codex`.

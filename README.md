photonEmission_hydroInterface
=============================

The interface between hydrodynamic evolution and thermal photon emission

## Multithreading

The fluid-cell loops run in parallel with OpenMP when CMake finds it (on
macOS with Apple Clang, install Homebrew's `libomp`). Set the thread count
with `OMP_NUM_THREADS`. Configure with `-Duse_openmp=OFF` for a serial
build. For a fixed thread count the results are reproducible from run to
run.

## Streaming hydro cells from C++

Link against the CMake `hydro_photonEmission` library and construct one
`PhotonEmission` per event with a `ParameterReader` loaded from
`photonParameters.input`. Use `hydro_flag = 2` for MUSIC-format thermodynamic
and flow fields. Create `results/` in the working directory. The rate
tables are read from `ph_rates/` in the working directory, or from the
directory set with `paraRdr->setRatePath(path)` (ending with `/`) before
the `PhotonEmission` is constructed.

Call `addMusicCell(cell, tau, x, volume)` for each sample. The caller
selects the time and spatial region and supplies the quadrature weight
in fm⁴, including the Milne factor `tau` in `tau dTau dx dy dEta`.
The cell uses the `fluidCell_3D_new` convention. Temperature and
baryon chemical potential are in GeV, enthalpy is in GeV/fm³, and the
shear and bulk stresses are normalized by enthalpy. The three velocity
components are Cartesian spatial four-velocity components. Provide
the shear components in the fluid rest frame, or pass the Cartesian
`pi^{mu nu}` (tt, tx, ty, tz, xx, xy, xz, yy, yz, zz, upper indices) as
the second argument, `addMusicCell(cell, pi, tau, x, volume)`, which
skips the boost from the rest frame. The tensor must be transverse to
the flow and traceless. For a cell expressed in
a frame boosted along the beam relative to the lab, pass its frame
rapidity as the fifth argument so the rate uses `y - rapidity_shift`.
With `delta_y_max > 0`, the cell only emits at momentum rapidities within
`delta_y_max` of its longitudinal flow rapidity
`rapidity_shift + asinh(u^z / sqrt(1 + u_x^2 + u_y^2))`.

The integrator applies the configured temperature cuts. A caller can
also check `acceptsMusicTemperature(T)` before preparing the full cell.
Cells can be submitted serially, or concurrently from the threads of one
OpenMP parallel region with at most as many threads as
`omp_get_max_threads()` returned when the `PhotonEmission` was
constructed. Each thread accumulates separately. Call `outputPhotonSpvn()`
after the final cell; it sums the threads' moments and writes the photon
and dilepton observables.

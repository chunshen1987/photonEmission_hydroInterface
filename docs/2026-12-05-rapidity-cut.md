# Rapidity cut

The thermal rate at photon momentum rapidity `y` from a cell with
longitudinal flow rapidity `Y` falls off roughly as
`exp(-q cosh(y - Y) / T)`. The new parameter `delta_y_max` skips the
pairs with `|y - Y| > delta_y_max`. Their rates are never computed.

## 3D driver frame (correction)

Commit `bbe3447` made `calPhotonemission_3d` pass each cell's `eta_s` as
`rapidity_shift`, on the assumption that MUSIC's
`output_evolution_data=2` file stores `tau u^eta` and Milne-basis
stresses. It does not. Mode 2 is written by
`Cell_info::OutputEvolutionDataXYEta_chun` in MUSIC's `grid_info.cpp`,
which stores the Cartesian lab-frame
`u^z = u^tau sinh(eta_s) + tau u^eta cosh(eta_s)`, and the shear stress
in the rest frame reached from that lab frame
(`get_LRF_shear_stress_tensor`). MUSIC's `public_stable` branch does
the same. The `ueta = arena.u_[3]` line is in the mode-1 writer. With
the shift, every cell in a real MUSIC file was boosted by `eta_s` twice.
MUSIC's emission integration test, which compares its in-memory
emission with this driver on the evolution file of the same run, failed
by 60% in the 3D photon yields. With the shift removed again, it agrees
within 1.6e-7. `bbe3447` is therefore reverted, and the driver evaluates
each cell in the lab frame with zero shift.

The synthetic check in `bbe3447` wrote a boost-invariant medium as 61
identical planes with `u^z = 0` over `eta_s` in [−3, 3]. In the lab
frame that is a medium at rest along the beam, not Bjorken flow, so its
3D yields exceeded the 2D driver's. A boost-invariant medium in this
format has `u^z = sinh(eta_s) * sqrt(1 + u_x^2 + u_y^2)` in each plane.
Read with zero shift, that file is the same medium the shifted planes
described, so the accuracy and timing figures below apply to it
unchanged.

## The cut

- `delta_y_max` in `photonParameters.input`. It was added with a default of 0
  (off), which kept the existing results. The default is now 3, also in
  the code for parameter files that omit it. Per the accuracy table
  below, 3 changes photon yields by at most about 3e-4 at q ≥ 0.2 GeV.
  Set `delta_y_max = 0` to evaluate every pair.
- `Y_cell = rapidity_shift + asinh(u^z / sqrt(1 + u_x^2 + u_y^2))`.
  This is the longitudinal flow rapidity in the frame of the momentum
  rapidities. It equals the η node in the 2D driver and
  `asinh(u^z / u_perp)` with the lab-frame `u^z` in the 3D driver. It is
  also correct for in-memory callers that pass lab-frame cells with zero
  shift. Using the flow rapidity rather than the frame shift keeps the cut
  valid for all three.
- Implementation: each cell builds a `RapidityPairs` list of
  (momentum-rapidity bin, η node, four-volume) entries that pass the cut.
  The rate buffers hold only those pairs. `ThermalPhoton` and
  `ThermalDilepton::accumulateCell` take the list in place of the
  per-node volumes. A cell with no surviving pair is skipped. Photon
  pairs are ordered by rapidity bin and then η node. Dilepton pairs are
  ordered by η node and then rapidity bin. This matches the previous
  summation order, and with the cut off the 2D outputs are byte-identical
  to commit `b5d149e`. This was checked for 119 files with
  `nrapidity=1` and 119 files with `nrapidity=3`.

## Accuracy and cost

The relative change of the yields, against the same run without the cut,
is in the table below. It uses the boost-invariant medium above (written
then as shifted `u^z = 0` planes for the 3D driver)
(η_s ∈ [−3, 3]) with photon y ∈ {−1, 0, 1}, run on 10 threads. Times
include about 0.4 s of table loading.

| `delta_y_max` | photon dN/dy, y=0 | QGP 2→2 at y=±1 | dilepton dN/dM | 3D time (s) |
| ---: | ---: | ---: | ---: | ---: |
| off | 0 | 0 | 0 | 1.83 |
| 1 | 2.7e-1 | 3.8e-1 | 3.1e-2 | 0.75 |
| 1.5 | 1.0e-1 | 1.7e-1 | 9.0e-4 | 1.02 |
| 2 | 2.5e-2 | 5.2e-2 | 4.2e-6 | 1.32 |
| 3 | 1.0e-4 | 3.3e-4 | 0 | 1.70 |

On a wider medium (η_s ∈ [−6, 6], y = 0), the run time fell from 1.76 s
without the cut to 0.98 s with `delta_y_max = 3` and 0.69 s with 2. With
3, the largest error was 2.9e-4, at q = 0.21 GeV. The error falls with q:
4e-6 at 0.37 GeV and 0 at 0.52 GeV and above. With 2, the error was
2.9e-2 at 0.21 GeV and 2.5e-3 at 0.52 GeV.

The error grows as `q / T` falls, because the suppression is
`exp(-q (cosh Δy − 1) / T)`. Choose the cut from the lowest `photon_q_i`
and the highest temperature that matter. Dileptons with M ≥ 1 GeV
tolerate a much tighter cut than photons. The single parameter applies to
both, so set it for the photons. The anisotropic coefficients were zero
in these azimuthally symmetric tests, so this check does not constrain
the cut's effect on v_n.

## Checks

- Built with Apple Clang 21, Homebrew libomp, GSL 2.8, and HDF5 2.1.1.
  Ran the 2D and 3D synthetic MUSIC fixtures at 10 threads.
- ThreadSanitizer, 4 threads, cut on: no reports on the 3D path, which
  has per-thread pair lists. The 2D path drew reports on the per-frame
  pair list, which the main thread writes between parallel regions and
  the workers only read. A 15-line standalone program with the same
  pattern draws the same reports with Homebrew's `libomp` on every run.
  That `libomp` is not instrumented for TSan, so TSan misses the barrier
  at the end of each parallel region. These are false positives. The
  earlier OpenMP check did not trigger them only by chance.
- Not covered: HDF5 input, and running the in-memory MUSIC caller
  against this version.

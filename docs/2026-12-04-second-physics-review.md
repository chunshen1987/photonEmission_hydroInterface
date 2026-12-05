# Second physics review

Reviewed revision `dc4b9c661c477249729ef9ac820ac945e1b548ab` on 2026-12-04.
The review followed hydrodynamic inputs, local photon and dilepton rates,
and spectra and harmonics after the previous fixes. The checks used a CMake
build with Apple Clang 21, GSL 2.8, HDF5 2.1.1, and the rate tables at that
revision. The NLO dilepton table SHA-256 was
`bb24a139e70cd3532b5bd1fb02df75a6acd942df128158182fec94a43186b861`.

## Reproduced findings

### High — The boost-invariant shortcut can generate spurious photon directed flow

At exactly `y=0`, the code doubles the positive-spacetime-rapidity quadrature.
This assumes that the complete integrand is even. The shear contraction
contains terms such as `2 p_x p_z pi_xz` that change sign across the two
halves. The mode-12 reader keeps the mixed shear components, and the shortcut
counts the odd part twice on the sampled side instead of cancelling it.
[Eta quadrature](../src/PhotonEmission.cpp#L285-L306),
[shear contraction](../src/PhotonEmission.cpp#L423-L458),
[mode-12 shear tensor](../src/Hydroinfo_MUSIC.cpp#L1218-L1225).

A boost-invariant cell at rest with only normalized `pi_xz=0.06`, `eta_f=1`,
and `1<pT<2 GeV` produced cosine `v_1=-0.174` in the first QGP 2-to-2
shear-inclusive bin. Setting `photon_y_i=1e-10` activated the signed quadrature
and brought the same coefficient to `-1.13e-9`, the scale of the azimuthal
quadrature residual. The rapidity integral should vary continuously through
`y=0`.

### High — Low-mass NLO dileptons can return nonfinite rates

For `M/T<0.25`, the NLO fallback mixes in the real-photon AMY rate. That
expression divides by `k/T`, raises it to a negative power, and takes its
logarithm. At `k=0` the transverse and total results become `NaN`.
Multiplying by a zero lepton-threshold factor still propagates the `NaN`.
The AMY fit states its accuracy for `k/T >= 0.2`. This branch is distinct
from the small-momentum Born expansion.
[AMY implementation](../src/DileptonQGPNLO.cpp#L126-L138),
[low-mass fallback](../src/DileptonQGPNLO.cpp#L301-L317),
[threshold and final rate](../src/DileptonQGPNLO.cpp#L333-L364),
[Arnold, Moore and Yaffe, Eq. (1.10)](https://arxiv.org/pdf/hep-ph/0111107).

Direct calls with `T=0.25 GeV`, `M=0.05 GeV`, `alpha_s=0.2`, and
`muB=0` returned `NaN` for the transverse and total rates at `k=0` for
both electrons and below-threshold muons. The electron total fell from
`1.236` at `k=1e-5 GeV` to `0.02536` at `k=0.0125 GeV`.
There is a separate polarization limit issue in the main table. At
`M=1 GeV` and `k=0`, the code returned `rateT=3.2574e-7` and
`rateL=3.1011e-7` per polarization. Rotational symmetry requires
equality at rest, but the table clamps both components at the first
nonzero node, `k/T=0.05`. See also
[Churchill et al. on polarization](https://arxiv.org/abs/2311.06675).

### High — HDF5 pressure is written and read under different keys

The writer creates `p`. Both readers open `P`. When the open or read fails,
the loader copies an uninitialized stack buffer into the pressure grid.
Pressure enters the enthalpy denominator used to normalize photon shear. [HDF5 writer](../src/Hydroinfo_h5.cpp#L228-L234),
[buffered reader](../src/Hydroinfo_h5.cpp#L435-L453),
[single-frame reader](../src/Hydroinfo_h5.cpp#L481-L489),
[dataset loader](../src/Hydroinfo_h5.cpp#L512-L524),
[enthalpy normalization](../src/PhotonEmission.cpp#L391-L419).

Two synthetic HDF5 files differed only in pressure-key case. The lowercase
file emitted HDF5 errors and completed with a first-bin shear correction
about 4% larger than the uppercase file. This percentage is specific to
the run because the failed read leaves the buffer undefined. The HDF5
interpolator also rejects requests at the final stored time and the upper x
and y grid nodes. A single-frame file with a valid uppercase pressure key
and hot cells returned zero equilibrium photons in all bins. A direct
lattice query at a valid endpoint should return the stored state.
[HDF5 domain check](../src/Hydroinfo_h5.cpp#L563-L585).

### High — Legacy MUSIC can place stored frames at the wrong proper times

Mode 8 overwrites MUSIC's write cadence with `hydro_nskip_tau` before
setting the time step. Mode 9 includes the write cadence in the time step,
then discards frames according to the reader stride without adjusting that
step. The correct stored-frame spacing includes both factors when the
reader decimates. Time drives the evaluation of the evolving rates and
the proper-time Jacobian.
[configuration](../src/Hydroinfo_MUSIC.cpp#L69-L90),
[mode 8](../src/Hydroinfo_MUSIC.cpp#L282-L298),
[mode 9](../src/Hydroinfo_MUSIC.cpp#L449-L467),
[mode-9 decimation](../src/Hydroinfo_MUSIC.cpp#L564-L575).

With five stored frames, `tau0=0.5 fm/c`, a solver step of `0.125 fm/c`,
and an output cadence of three steps, the last stored time should be
`2.0 fm/c`. Mode 8 reported `1.0 fm/c` at both reader strides 1 and 2.
Mode 9 reported `2.0 fm/c` at stride 1 and `1.25 fm/c` at stride 2.
The latter override exposes a mismatch between the reader's behavior and
the documented restriction of `hydro_nskip_tau` to `hydro_flag=1`.

### Medium — Unrestricted viscous totals can be negative, and the MUSIC path ignores the viscosity flag

The code computes a restricted shear and bulk correction, but saves the
unrestricted sum in the default total channel and aggregate photon spectrum.
This permits negative rates and spectra once the first-order correction
exceeds the equilibrium rate. Retaining such a diagnostic can be useful,
but those bins are outside the regime of a physical linearized spectrum.
Also, `HydroinfoVisflag` is read only for HDF5. Its description in
`photonParameters.input` leaves that scope implicit. [restricted and unrestricted accumulators](../src/ThermalPhoton.cpp#L533-L561),
[total spectrum](../src/PhotonEmission.cpp#L1151-L1158),
[reader dispatch](../src/main.cpp#L50-L89),
[parameter description](../photonParameters.input#L59-L60).

A 3D cell at rest with normalized `pi_xx=pi_yy=-0.12` and inferred
`pi_zz=0.24` yielded a negative total in all three `2<pT<4 GeV` bins.
The first-bin spectrum was `-2.307546e-9 GeV^-2`. Repeating with
`HydroinfoVisflag=0` returned identical results.

### Medium — An explicitly symmetric eta interval is counted twice

The boost-invariant code mirrors whatever interval is supplied through
`eta_i` and `eta_f`. The parameter descriptions present them as interval
bounds and omit the nonnegative half-domain restriction. With a cell at rest,
`[-3,3]` at 80 nodes produced twice the yield of `[0,3]` at 40 nodes
within a relative difference of `1e-5`. Those intervals represent the same requested
physical coverage if the second interval is mirrored.
[Parameter bounds](../photonParameters.input#L18-L20) ·
[eta grid construction](../src/main.cpp#L40-L46) ·
[mirroring](../src/PhotonEmission.cpp#L285-L303).

## Suspected physics-model mismatches

- **Mode-12 bulk normalization needs table provenance.** The upstream MUSIC
  writer stores `Pi/(e+P)`. The reader forwards that number directly,
  and the photon code multiplies both phase-specific bulk tables by it.
  Legacy readers apply an extra QGP factor involving `1/3-c_s^2` and
  keep dimensional `Pi` in the hadronic phase. In the mode-12 fixture,
  changing `c_s^2` from 0.30 to 0.32 at fixed `Pi/(e+P)=-0.02` made
  no difference to the QGP bulk correction. This is inconsistent with
  the legacy convention and the factorization in Paquet et al., Eqs.
  (19)–(21), if the bundled tables follow that factorization. The table
  generator or a reference spectrum is needed to settle the sign and
  overall normalization, including any factors already absorbed in
  the tables. [Upstream writer](https://github.com/MUSIC-fluid/MUSIC/blob/main/src/grid_info.cpp#L495-L522),
  [mode 12](../src/Hydroinfo_MUSIC.cpp#L779-L814),
  [legacy factors](../src/Hydroinfo_MUSIC.cpp#L433-L439),
  [bulk multiplication](../src/ThermalPhoton.cpp#L503-L506),
  [Paquet et al.](https://arxiv.org/abs/1509.06738).
- **The optional Polyakov fit suppresses the hottest cells more than
  intermediate-temperature cells.** Evaluating the implemented polynomial
  gives factors of 0.389 at `T=0.50 GeV` and 0.059 at `T=0.80 GeV`.
  The flag is disabled by default. The turnover is a reason to check
  the fit's original calibration range and high-temperature matching
  before interpreting photon slopes or harmonics with it enabled.
  [Implementation](../src/ThermalPhoton.cpp#L1605-L1615) ·
  [Semi-QGP rate calculation](https://arxiv.org/abs/1504.01770).

## Reproduction and limits

- The executable fixtures used `np=3 nphi=24 nMInv=2 norder=3 Xmin=0
  Ymin=0 tau_start=0.5 tau_end=0.6` unless a finding gives a different
  setting. The mode-12 fixtures used a single hot cell with `T=0.25 GeV`,
  zero flow and baryon density, `tau0=0.5 fm/c`,
  `dTau=0.1 fm/c`, and `dx=dy=0.3 fm`. The 3D fixture used
  `deta=0.2` at index 1 with three rapidity planes specified in the header.
  The boost-invariant fixture specified one rapidity plane.
- The HDF5 checks used `/Event/Frame_0000` and, where applicable,
  `Frame_0001` on a `3x3` grid, with `e=1`, `P=0.3`,
  `T=0.25 GeV`, zero flow, and diagonal shear
  `(-0.02,-0.02,+0.04)`. The legacy binary checks used one or two eta
  slices as expected by each reader and five stored frames with the time
  settings above.
- The earlier synthetic regression suite and an independent angular
  integration check of the Born dilepton limit were rerun. Numerical
  comparisons here use the precision written by the current executable,
  and the signed-eta shear check uses the observed azimuthal quadrature
  residual as its numerical floor.
- The checks quantify synthetic examples. Production-event impacts,
  detector acceptance effects, and absolute agreement with reference
  spectra require datasets or rate-generation inputs outside this checkout.

## Follow-up fixes

- The boost-invariant integrator evaluates both signs of spacetime rapidity
  explicitly for the historical nonnegative input interval. A negative
  lower bound selects an explicit interval. The pure `pi_xz` fixture gave
  `|v_1| < 2e-8`, a tolerance set by azimuthal quadrature error. The
  explicit and mirrored interval tests agreed within `1e-5` relative.
  [Emission integrator](../src/PhotonEmission.cpp).
- NLO pair production exits at the lepton threshold before evaluating a
  rate. Below the mass table, the small-`k` continuation uses the time-like
  Born rate and blends into the real-photon approximation between
  `k/T=0.2` and `0.4`. The width of this matching interval is a modeling
  choice. Below the first momentum node, the table continuation preserves
  `2 rho_T + rho_L` and makes the splitting vanish quadratically. Direct
  tests found finite and equal rates per polarization at rest, zero
  below the muon threshold, and continuous rates across the matching
  boundaries. [Rate implementation](../src/DileptonQGPNLO.cpp).
- HDF5 accepts the writer's `p` key and the older `P` key, checks the
  dataset shape and read status, and includes valid grid endpoints. The
  fixture spectra agreed exactly for both keys, a missing pressure dataset
  returned an error, and the last time and upper transverse corner returned
  the stored state. Legacy MUSIC now multiplies the writer cadence by the
  reader stride. Both legacy branches placed the last fixture frame at
  `2.0 fm/c` for strides 1 and 2.
  [HDF5 reader](../src/Hydroinfo_h5.cpp) · [MUSIC reader](../src/Hydroinfo_MUSIC.cpp).
- The total photon rate in spectra and differential bins limits the sum of
  the viscous corrections to the equilibrium magnitude at each cell and
  momentum. The individual raw shear and bulk spectra remain available.
  Within each channel their unrestricted total can be reconstructed as
  `vis + bulkvis - eq`. `HydroinfoVisflag=0` now gives equilibrium-only
  photon emission in both MUSIC geometries. The strong-shear fixtures
  produced nonnegative totals and retained the signed raw shear outputs.
  [Rate accumulation](../src/ThermalPhoton.cpp).
- The QGP bulk-table introduction in `3a454ea` paired the table with the
  legacy QGP prefactor. Commit `b191127` specifies dimensional bulk pressure
  in `fm^-4` for the hadronic rates. Mode 12 now converts its stored
  `Pi/(e+P)` to those inputs independently for each phase, including in
  the switching window. Changing `c_s^2` from 0.30 to 0.32 scaled the
  QGP bulk correction by 2.5, and doubling enthalpy doubled the hadronic
  correction in both geometries. Ratios agreed within 0.5% to allow
  for cancellation when subtracting text-formatted spectra.
  [Phase-specific inputs](../src/PhotonEmission.cpp).
- The optional Polyakov fit now holds its value at the polynomial's
  turnover. This continuation removes the renewed suppression at high
  temperature. An independently calibrated high-temperature matching
  prescription remains a physics-model question.
  [Polyakov factor](../src/ThermalPhoton.cpp).

The CMake build and synthetic checks passed. Production-event validation
still requires reference hydro events and spectra.

# Momentum and azimuthal quadrature

The photon and dilepton spectra are evaluated on a transverse-momentum grid
(`np` nodes over [`photon_q_i`, `photon_q_f`]) times an azimuthal grid
(`nphi` nodes over the full circle). Every fluid cell evaluates the rates at all
`np * nphi` points (times rapidity and mass nodes), so the grid size sets most
of the runtime. This note records how the rules and defaults were chosen.

## Changes

| | Before | After |
| --- | --- | --- |
| pT rule | Gauss–Legendre in pT | Gauss–Legendre in ln pT (weights include dp = p du); Gauss–Legendre in pT if `photon_q_i <= 0` |
| φ rule | Gauss–Legendre on [0, 2π] | uniform (trapezoidal) nodes 2πj/`nphi`, weight 2π/`nphi` |
| `np` default | 20 | 12 |
| `nphi` default | 40 | 24 |
| `norder` default | 10 (v1–v9) | 5 (v1–v4) |
| Rate-evaluation points per cell and eta node | 800 | 288 |

- `nphi < 2*norder - 1` is now rejected, because below that the uniform
  rule aliases the requested harmonics onto each other. The executable
  prints the message and exits with status 1 for this and other
  `invalid_argument` errors raised while the channels are built.
- With `norder=5` the output files keep their layout and stop after the v4
  columns or rows. `utilities/make_plots.py` and the iEBE-MUSIC photon and
  dilepton analysis scripts read only v2 columns and use pT pointwise, so the
  log-spaced nodes need no reader changes. iEBE-MUSIC's
  `config/parameters_dict_master.py` still sets `EM_np=20`, `EM_nphi=40`, and
  `EM_norder=10`, which override these defaults in that workflow. `nphi=40`
  remains valid with the uniform rule.

Code: [quadrature rules](../src/SpectrumMoments.h) ·
[photon grid](../src/ThermalPhoton.cpp) · [dilepton grid](../src/ThermalDilepton.cpp) ·
[error handling](../src/main.cpp).

## Why these rules

- **φ.** The spectrum is periodic in φ. The uniform rule integrates every
  Fourier mode |k| < `nphi` exactly, so the computed harmonic n picks up only the
  spectrum's harmonics k·`nphi` ± n. For smooth spectra those fall off
  exponentially. Gauss–Legendre treats 0 and 2π as boundaries and needs about
  twice as many nodes for the same accuracy. The aliasing involves the
  cell-summed spectrum, because the accumulation is linear. Only the per-cell
  δf regulator in the `tot` and `*_deltaf_restricted` components is nonlinear.
- **pT.** Spectra fall roughly exponentially, which is much smoother as a
  function of ln pT. The log map also puts more nodes at low pT, where the
  yield is concentrated, while still covering the high-pT end. An exponential
  (Laguerre-like) map was also tested and converged poorly.

## Evidence

### Toy model (Python, analytic rates)

Smooth AMY-like rate `T^2 exp(-E/T) ln(1 + 2.912 E / (g^2 T))` integrated
over a lumpy, flowing boost-invariant event (40 hot spots, 20 η nodes). A
stress version had smaller hot spots and stronger flow (u_T up to 1.44).
Reference: 256 uniform φ nodes and 64 Gauss–Legendre pT nodes.

- **φ, maximum |Δv_n| (n ≤ 4), 0.2–5 GeV.**
  - Normal event: uniform 16 gave 2e-7 and uniform 24 gave 3e-10;
    Gauss–Legendre 32 gave 3e-9 and Gauss–Legendre 40 gave 2e-11.
  - Stress event: uniform 20 gave 1.4e-6 and uniform 24 gave 2e-7.
- **pT-integrated over 0.2–4 GeV (stress event).**

  | Rule | np | Yield relative error | Max abs v_n error |
  | --- | ---: | ---: | ---: |
  | Gauss–Legendre in pT | 20 | 1e-10 | 1e-11 |
  | Gauss–Legendre in pT | 12 | 2e-6 | 2e-7 |
  | Gauss–Legendre in ln pT | 12 | 5e-10 | 1e-10 |

  In the normal event, 15 log nodes match 20 linear nodes.

### Full code on a synthetic MUSIC event

The fixture is a boost-invariant `output_evolution_data=2` file with 11,377
cells. It uses the same lumpy profile on a 41 × 41 grid (dx = 0.6 fm) with
τ from 0.4 to 10 fm/c in steps of 0.3, shear and bulk stress, and
μB = 0.05 GeV. Run settings: `nMInv=2`, `neta=10` (mirrored), the repository
rate tables, and a Release build (AppleClang 21, arm64 macOS). Absolute
v_n differences are given at fixed pT nodes (12 log nodes); the reference has
128 uniform φ nodes.

| File | Uniform 24 (new) | Gauss–Legendre 40 (old φ rule) |
| --- | --- | --- |
| `photon_total_Spvn` | yield 7e-6, v_n 1e-5 | yield 1e-5, v_n 2e-5 |
| `photon_total_eq_Spvn` | v_n 3e-8 | v_n 4e-8 |
| `QGP_2to2_total_Spvn_tot` | v_n 2e-5 | v_n 2e-5 |
| `HG_2to2_meson_total_Spvn_eq` | v_n 3e-6 | v_n 2e-6 |
| `HG_2to2_meson_total_Spvn_tot` | yield 5e-4, v_n 3e-4 | yield 1e-4, v_n 2e-4 |

- **Where the largest errors occur.** These appear above about 2.5 GeV, in
  the `tot` components, where the per-cell regulator puts kinks in φ. There,
  both rules converge only algebraically. The HG `tot` v2 is about 0.5 at
  those momenta, so 3e-4 is a relative error below 0.1%.
- **Smooth components.** For the equilibrium and smooth components the
  error is at the six-digit output precision.
- **pT-integrated (`*_inte.dat`).** Measured against np = 40 and nphi = 64.
  The new defaults give photon-total yield 2e-6 and v_n 1e-6. The old
  defaults gave 7e-7 and 3e-7. np = 15 was no better than np = 12, since
  both are at the floor set by rate-table interpolation and the regulator.
  The largest single-channel deviation was HG `tot` at 7e-5 (old: 5e-6).
  Dilepton mass spectra agreed to 2e-7 (yield) and 5e-8 (v_n).
- **Runtime (serial, same fixture).**

  | Settings | Wall time |
  | --- | ---: |
  | old defaults (`np=20 nphi=40 norder=10`) | 131 s |
  | old grid with `norder=5` | 132 s |
  | new defaults | 48 s |

  That is a 2.7× speedup. It comes from the point count; `norder` barely
  matters here because rate evaluation (mostly dileptons) dominates.
- **Other checks.** `photon_q_i=0` uses the linear fallback and runs.
  `nphi=8` with `norder=5` exits with status 1 and a message.

## Remaining uncertainties

- The fixture is synthetic. Production events with sharper structure or a
  higher `photon_q_f` put more power into high harmonics. Raise `nphi` (32 or
  40) for high-pT differential v_n, or when the restricted `tot` components
  are needed to better than about 1e-3 relative at high pT.
- The full 3D path and the in-memory MUSIC API use the same quadrature
  objects but were not rerun here.
- `differential_flag` diagnostics sum fewer cells per bin, so their spectra
  carry more harmonic content than the totals. They were not compared.

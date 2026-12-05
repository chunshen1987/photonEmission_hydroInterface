# Azimuth-integrated spectra

The photon and dilepton base classes now accumulate the azimuthal yield
and the cosine and sine Fourier numerators while the driver processes each
fluid cell. Higher-order coefficients are normalized by the corresponding
yield after the cell sum. Total photon moments are summed across channels
before normalization. The photon temperature, position, and proper-time
diagnostics reuse the cell moments from the same rate evaluation.
[Shared moment storage](../src/SpectrumMoments.h) ·
[Photon accumulation](../src/ThermalPhoton.cpp) ·
[Dilepton accumulation](../src/ThermalDilepton.cpp) ·
[Driver](../src/PhotonEmission.cpp).

At the time of this note, `nphi` set the Gauss–Legendre quadrature resolution (now a uniform rule; see [momentum quadrature](2026-12-04-momentum-quadrature.md)). The limits are
fixed at 0 and 2π, and legacy `photon_phi_q_i` and `photon_phi_q_f` entries
have no effect. The retired files are `photon_total_SpMatrix.dat` and
`photon_total_eq_SpMatrix.dat`. The phi-integrated `Spvn` families and
diagnostic files keep their existing formats. The local iEBE-MUSIC driver
collects photon results with `*_Spvn*.dat` in
`../iEBE-MUSIC/codes/hydro_plus_UrQMD_driver.py`.

## Validation

- Built with CMake using AppleClang 21, GSL 2.8, and HDF5 2.1.1. Compared
  against revision `57f789784f29f7d3e1ff2a1a98e1474212944d14` with the same
  rate tables and the old quadrature set to the full interval.
- Compared all retained files for synthetic boost-invariant and full 3D
  MUSIC inputs with mixed phases, viscous fields, anisotropic flow, and
  signed momentum-rapidity windows. Exercised `differential_flag` values
  `0`, `1`, `2`, `10`, and `11`, the HDF5 input path, and all eight optional
  individual hadronic channels. The files agreed within a relative tolerance
  of `3e-6`, consistent with the output precision and the changed summation
  order, with an absolute tolerance of `5e-12` near zero and tighter absolute
  checks for yields. Legacy azimuth-window overrides produced identical files.
- Checked the basis with 48 quadrature nodes using isotropic and known
  second-order cosine and third-order sine inputs. The recovered moments
  agreed to `1e-12`.
- On the synthetic 3D case with both differential diagnostics enabled, peak
  resident memory measured about 227 MiB before the change and 11 MiB after
  it. These measurements are specific to this fixture. The comparison did
  not include production hydro events.

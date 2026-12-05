# Dilepton emission switches

Previously every run computed QGP dileptons with both the LO and the NLO
rates. Two parameters now control this, and at most one dilepton channel
is built.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `turn_on_dilepton` | 1 | 1 computes QGP dilepton emission; 0 skips it |
| `dilepton_rate_order` | 1 | 0 uses the LO rate (`Dilepton_QGPLO`); 1 uses the NLO rate (`Dilepton_QGPNLO`) |

- **Defaults when absent.** Missing parameters take the defaults, so older
  parameter files run unchanged and compute NLO dileptons only.
  `dilepton_rate_order` values other than 0 or 1 are rejected at startup
  with exit status 1.
- **Disabled dileptons.** The code builds no dilepton channel, skips the
  dilepton kinematics in the cell loops, and writes no `Dilepton_*` files.
  The NLO table `ph_rates/rate_Dilepton_QGPNLO_eqrate.dat` is read only for
  the NLO rate.
- **Output files.** The output files of the chosen channel are unchanged.
  The iEBE-MUSIC analysis (`analysisKit/fetch_Qnch_from_hdf5.py`) reads the
  `Dilepton_QGPNLO_*` files, which the default still produces.
- **Code.** [driver](../src/PhotonEmission.cpp) ·
  [declarations](../src/PhotonEmission.h).

## Checks

The checks used the synthetic MUSIC fixture from
[momentum quadrature](2026-12-04-momentum-quadrature.md) with `tau_end = 4`
and `nMInv = 2`. They compared against revision `c935047`, which computes
both rates.

- **Default run.** It wrote 118 files, all byte-identical to the previous
  revision; only the `Dilepton_QGPLO_*` files were absent. A parameter file
  without the two new keys gave the same result.
- **`dilepton_rate_order=0`.** It wrote 118 files, all byte-identical; only
  the `Dilepton_QGPNLO_*` files were absent.
- **`turn_on_dilepton=0`.** It wrote the 112 photon files, all
  byte-identical, and no dilepton files.
- **Serial wall time on this fixture.**

  | Setting | Wall time |
  | --- | ---: |
  | Previous revision (both rates) | 26.8 s |
  | NLO only | 8.1 s |
  | LO only | 19.6 s |
  | Dileptons off | 0.6 s |

  The LO rate is the more expensive one, because it evaluates Fermi
  integrals at every point. The NLO rate mostly interpolates its table.

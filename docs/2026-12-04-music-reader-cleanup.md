# MUSIC evolution reader cleanup

This change compares photon-interface revision `ddfb71ff3a000e27dbd50c925d080ce8aeed9cbb`
with the local MUSIC checkout `c263bda2415e3c6207a4ee96dba714ade5d17224`.
The iEBE-MUSIC photon stage already sets `hydro_flag=2` and stages
`results/evolution_all_xyeta.dat`. See
`../iEBE-MUSIC/config/parameters_dict_master.py` and
`../iEBE-MUSIC/codes/hydro_plus_UrQMD_driver.py`.

## Supported inputs

| `hydro_flag` | Input | Producer setting |
| --- | --- | --- |
| 0 | `results/JetData.h5` | HDF5 input |
| 2 | `results/evolution_all_xyeta.dat` | MUSIC `output_evolution_data=2` |

The executable and reader use the same `HydroReadMode` values. Retired
CLI flags 1 and 3 and internal MUSIC IDs 6, 8, 9, 10, 11, and 12 have
no dispatch path. The old `hydro_nskip_tau` parameter is obsolete.
Use MUSIC's output strides when writing new evolution data. Mode 2 is
self-contained and the photon reader does not need `results/music_input`.
[CLI dispatch](../src/main.cpp#L36-L75) ·
[MUSIC reader](../src/Hydroinfo_MUSIC.cpp#L58-L183).

The current producer writes 17 floats in the header. Its extra field
indicates whether the cell records end with four charge and strangeness
values. The reader also accepts the earlier 16-float header for the same
format. The rate models continue to consume the baryon chemical potential
and the existing viscous fields. MUSIC output modes 3 and 4 use different
records. In particular, mode 3 does not carry the grid coordinates and
thermodynamic fields currently needed for differential emission and
phase-specific bulk inputs. See `../MUSIC/src/evolve.cpp` and
`../MUSIC/src/grid_info.cpp`, especially
`OutputEvolutionDataXYEta_chun()` and `OutputEvolutionDataXYEta_photon()`.

The reader preserves signed grid origins and accounts for the extra
point that MUSIC can write when a grid dimension is not divisible by
its output stride. A single plane at zero spacetime rapidity selects
the boost-invariant calculation. Sparse interpolation treats missing
cells as empty. The 3D emission path iterates over stored records
without allocating a dense lookup grid.

## Validation

- Built this repository and the supplied MUSIC checkout with CMake and
  Apple Clang 21. The photon build used GSL 2.8 and HDF5 2.1.1.
- Generated boost-invariant and 3D evolution files with MUSIC's
  `tests/Gubser_flow/music_input_Gubser`, setting
  `output_evolution_data=2`, `Include_QS_Yes_1_No_0=1`,
  transverse output strides of 3 and 4, and a 0.04 fm/c evolution.
  Both files produced nonzero photon spectra. Re-encoding those same
  6,361 and 19,083 cells with the original 16-float header produced
  byte-identical written equilibrium photon spectra.
- Verified with synthetic fixtures that equivalent 16- and 17-float
  files with baryon, shear, bulk, and diffusion fields produce identical
  photon and NLO dilepton spectra. Signed-origin and subsampled endpoint
  queries agreed with the input temperature within `1e-7 GeV`, suitable
  for the binary float precision. A single nonzero eta plane retained
  3D geometry.
- Verified malformed header and record failures, rejection of obsolete
  IDs, support for an empty evolution with a complete header, and a
  nonzero HDF5 mode-0 spectrum. The previous synthetic emission
  regressions also passed for the retained formats.

The checks cover the local writer and synthetic inputs. Production-event
validation was outside the available data.

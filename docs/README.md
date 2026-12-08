# Investigation reports

- [NLO dilepton table lookup](2026-12-08-nlo-dilepton-table-lookup.md) does
  the table searches that depend only on alpha_s, the cell or the mass once
  and skips zero-weight interpolation corners. A follow-up adds a k/T
  search hint, picks the extrapolation branch per mass and accumulates by
  bin: 4.2x faster QGP dilepton cells with bit-identical results. The
  NLO Bose factor then comes from factorized exponentials (4.9x in all,
  differences at round-off level).

- [Rapidity cut](2026-12-05-rapidity-cut.md) adds `delta_y_max` to skip
  pairs far from a cell's flow rapidity and records accuracy and timing. It
  also explains why the 3D driver evaluates cells in the lab frame: MUSIC
  writes the Cartesian `u^z` (the eta_s shift of `bbe3447` is reverted).

- [OpenMP fluid-cell loops](2026-12-05-openmp-cell-loops.md) runs both cell
  loops on several threads with per-thread scratch and accumulators, and
  records output identity and thread scaling.

- [Dilepton emission switches](2026-12-04-dilepton-switches.md) adds
  `turn_on_dilepton` and `dilepton_rate_order` (NLO by default) so at most one
  dilepton rate is computed, with regression and timing checks.

- [Strong coupling in the QGP photon rates](2026-12-04-qgp-photon-coupling.md)
  makes the QGP photon channels use the `alpha_s` parameter, rescales the
  `g_s = 2` tables with the leading-log structure, and records the checks.

- [Momentum and azimuthal quadrature](2026-12-04-momentum-quadrature.md)
  switches to log-pT Gauss–Legendre and uniform azimuthal nodes, lowers the
  defaults to `np=12`, `nphi=24`, `norder=5`, and records the accuracy and
  timing checks.

- [Emission performance review](2026-12-04-emission-performance-review.md)
  profiles the emission paths and records the LO kernel and HDF5 buffer
  optimizations with follow-up benchmarks.
- [In-memory MUSIC cell API](2026-12-04-in-memory-cell-api.md) records the
  standalone regression and direct checks of volume weights and frame rapidity.
- [Azimuth-integrated spectra](2026-12-04-azimuth-integrated-spectra.md)
  describes cell-wise Fourier accumulation and the numerical comparison with
  the previous output workflow.
- [MUSIC evolution reader cleanup](2026-12-04-music-reader-cleanup.md)
  records supported modes, binary header compatibility, and writer-to-reader checks.
- [Second physics review](2026-12-04-second-physics-review.md) documents reproduced
  issues in photon shear integration, NLO dilepton rates, viscous output, and
  the MUSIC and HDF5 input paths, along with the fixes and regression checks.

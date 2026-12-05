# Strong coupling in the QGP photon rates

The QGP photon channels used a hard-coded `g_s = 2` (`alpha_s = 1/pi ≈ 0.318`),
while the dilepton rates read `alpha_s` from the parameters (default 0.2).
Both now use the `alpha_s` parameter, with `g_s = sqrt(4 pi alpha_s)`. This
is the convention of the dilepton code: `rhoV_AMY` uses
`m_inf^2 = 4 pi alpha_s (C_F/4) T^2`.

## Coupling dependence

- **QGP 2→2 (`QGP_2to2_total`, tabulated).** The equilibrium, shear and bulk
  tables in `ph_rates/` were computed with `g_s = 2`. At leading order the
  2→2 rate is `g^2 [A(E,T) ln(1/g) + C(E,T)]`. `A` is the universal
  soft-exchange (leading-log) coefficient,
  `A = 4/(3 (2 pi)^3) alpha_EM T^2 n_F(E/T)` in the table units. The same
  `A` appears in the code's analytic parametrization (Kapusta et al.,
  Baier et al., AMY JHEP 0112:009). The table fixes `C`, so the rate at
  coupling `g` is

  `Gamma(g) = (g/2)^2 [Gamma_table + 4 A ln(2/g)]`.

  This factor is applied to each equilibrium table entry when the table is
  loaded. A plain `(g/2)^2` factor would be wrong, because the logarithm
  also depends on the coupling. The equilibrium table differs from the
  analytic parametrization by factors of about 1.3–9 in `E/T`, so the
  analytic form cannot replace the table.
- **Viscous 2→2 corrections.** The shear and bulk tables are stored as ratios
  to the equilibrium table, so they inherit the same factor. In other words,
  `delta Gamma / Gamma_eq` is taken to be independent of the coupling. That
  holds for the leading-log term, where `delta f` modifies the hard quark
  distribution that multiplies `A`. It is an approximation for the constant
  term, which the tables do not separate. **Assumption**, not derived from
  the original viscous calculation.
- **AMY collinear (`QGP_AMYcollinear`, analytic).** At leading order the
  coupling enters only through `m_inf^2 ∝ g^2 T^2` in the prefactor. The
  fit functions depend on `E/T` only, so the rate scales as `g^2`.
- **Analytic 2→2 parametrization.** It is used without tables and in
  `checkAnalyticRates`. It now uses the same `g_s`.
- **Unchanged.** The Polyakov suppression and net-baryon factors are
  multiplicative and independent of `g_s`. Hadron-gas channels are unaffected.

`alpha_s <= 0` is rejected at startup.

Code: [helper](../src/ThermalPhoton.h) (`strong_coupling_from_alpha_s`,
`tabulatedRateScale`) · [table loading](../src/ThermalPhoton.cpp) ·
[2→2 rescaling](../src/QGP2to2Total.cpp) · [collinear](../src/QGPAMYCollinear.cpp).

## Effect of the default

With the default `alpha_s = 0.2` (`g_s = 1.585`), the 2→2 rates fall to
0.70–0.82 of the `g_s = 2` values across the table. The collinear rate falls
to 0.628. On the synthetic MUSIC fixture from
[momentum quadrature](2026-12-04-momentum-quadrature.md), truncated at
`tau_end = 4` fm/c and therefore QGP-dominated:

| Output | Yield ratio, 0.2 vs `g_s = 2` |
| --- | ---: |
| `QGP_2to2_total` eq / tot | 0.791 |
| `QGP_AMYcollinear` | 0.628 |
| `photon_total` | 0.702 |

Over the same comparison the integrated photon-total v2 rose from 6.06e-3
to 6.67e-3, because the hadronic share grew. To reproduce the previous
photon results, set `alpha_s = 0.3183098861837907`. That also changes the
dilepton rates. iEBE-MUSIC's `parameters_dict_master.py` sets
`alpha_s = 0.2` and describes it as the NLO dilepton coupling. It now
also sets the QGP photon coupling.

For context, the factor `[Gamma_table + 4 A ln(2/g)] / Gamma_table` stays
positive over the whole table for `alpha_s` from 0.1 to 0.6. The overall
rescaling then ranges from 0.40–0.55 at `alpha_s = 0.1` to 1.10–1.61 at 0.6.
Negative values are clamped to zero.

## Checks

- At `alpha_s = 1/pi`, all 124 output files of the fixture run (tau_end = 4)
  were byte-identical to the previous revision, `30755f3`.
- A standalone C++ driver compared the rates at table nodes for three
  temperatures and four photon energies against `alpha_s = 1/pi`. Equilibrium
  2→2 matched the formula above to 2e-15. Shear/equilibrium ratios were
  unchanged to 2e-16. The collinear ratio equaled `g^2/4` to 3e-16.
- At `alpha_s = 0.2`, the dilepton files were byte-identical to the previous
  revision.

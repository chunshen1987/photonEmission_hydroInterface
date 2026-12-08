# Faster NLO dilepton table lookup

The NLO QGP dilepton rate (`DileptonQGPNLO`) took about 96% of the emission
time when MUSIC computed emission online with the default grids. This
change makes the rate 2.3× faster per QGP cell, and 4.2× with the
follow-up below. The rates and spectra are bit-identical to the previous code.

## Where the time went

At T = 0.3 GeV with the default parameters, a QGP cell evaluates 12,672
rest-frame points: 4 dilepton rapidities (fixed in `ThermalDilepton`)
× `nMInv` 11 × `nphi` 24 × `np` 12. For each point, `getRateFromTable`
called `approx_rho`, which called `interp`. `interp` ran four binary
searches, one for each of α_s, μ_B/T, M/T and k/T. It then summed all 16
corners of the 11 × 7 × 42 × 39 table through `double****` indexing. A
`sample` profile on one thread put 67% of the time in `interp`.

Three of the four table coordinates do not depend on the point:

* α_s is fixed for the run;
* μ_B/T is fixed for the cell;
* M/T is fixed for each mass block of `np × nphi` points.

In addition, α_s = 0.2 is a table node and μ_B = 0 without net baryon
density. Those two axes then contribute one corner each, so 12 of the 16
weights are exactly zero.

## Changes

* **Block hook.** `ThermalDilepton::getRatesFromTable` is a new virtual
  method that fills the rates for all points of a cell. The default calls
  `getRateFromTable` for each point, as `getEmissionRate` did before.
  `ThermalDilepton` also gains protected read-only accessors for the mass
  grid, the points per mass, α_s and the lepton mass squared.
  [ThermalDilepton](../src/ThermalDilepton.h)
* **NLO override.** `DileptonQGPNLO::getRatesFromTable` locates the α_s
  and |μ_B|/T axes once per cell. For each mass it computes the M/T axis,
  `mllFactor` and the M² denominator once. Only the k/T axis, `nB(E/T)`
  and the extrapolation branches remain per point.
  [DileptonQGPNLO](../src/DileptonQGPNLO.cpp)
* **One copy of the extrapolation logic.** The old `approx_rho` body is
  now `approxRho`. It receives the precomputed corners. `approx_rho`,
  `getRateFromTable` and `interp` keep their signatures and build the same
  corners for a single point:
  * the LO blend below the α_s grid;
  * the OPE above the M/T grid;
  * the Born and AMY blend below the M/T grid.

  `alphaNode` and `massNode` give the abscissae at which `approx_rho`
  interpolates in each branch.
* **Corner rows.** `makeCornerRows` lists the table rows along k/T at the
  nonzero (α_s, μ_B/T, M/T) corners in the order of the full sum, together
  with the product of their three weight factors. `interpCorners` then
  adds the two k/T corners of each row. It skips any corner whose factor
  is exactly zero: a fraction of 0 or 1 on any axis.
* **Branch-free node search.** `getIdx` (now `const`) finds the same lower
  node, clamped to [0, size − 2], without data-dependent branches. It
  agreed with the old binary search on 10⁷ inputs. The inputs covered all
  four table axes, every node and its floating-point neighbors, values
  outside the table, ±∞ and NaN.

### Why the results are bit-identical

* Each weight is still `|((f_α f_μ) f_M) f_k|`, with the factors evaluated
  as before. Only the first product is computed earlier.
* The nonzero terms are added in the same order.
* A skipped corner contributes exactly ±0 for a finite table entry.
* The prefactor, `nB`, the kinematics and the branch conditions keep
  their expressions and statement grouping, so FMA contraction is
  unchanged.

## Checks

Release build, Apple Clang 21, Apple M4. The baseline is `d5800d5`, built
in its own directory.

* **Rates, bit for bit.** A driver called `getEmissionRate` and the
  per-point `getRateFromTable` on a `DileptonQGPNLO` and wrote the raw
  doubles. The test grid covered:
  * α_s 0.2 (node), 0.27 (between nodes), 0.03 (below the grid), 0.55 (top
    node) and 0.6 (above the grid);
  * μ_B 0, ±0.3 and 0.8 GeV, which takes μ_B/T beyond the table at
    T = 0.12;
  * T 0.12, 0.16, 0.25, 0.4 and 0.7 GeV;
  * 12 masses from 0.02 to 4 GeV, which reach M/T below 0.25 (soft blend)
    and above 30 (OPE);
  * energies below threshold, at threshold and above it;
  * electrons and muons.

  All 1,481,400 values (1,419,900 of them nonzero) match the baseline
  byte for byte.
* **Standalone run.** The input was a MUSIC `output_evolution_data 2` file
  from a boost-invariant IP-Glasma event, τ = 0.6 to 3.6 fm/c, written
  every 8 cells and every 20 steps. The run used `hydro_flag=2 neta=10`.
  All 119 files in `results/` are identical to the baseline.

## Timing

| Case | Before | After | Speedup |
| --- | ---: | ---: | ---: |
| `addMusicCell`, T = 0.3 GeV, photons + NLO dileptons, 1 thread | 618 µs | 264 µs | 2.3× |
| `addMusicCell`, T = 0.3 GeV, photons only, 1 thread | 9.8 µs | 9.7 µs | — |
| Standalone run above, 4 threads | 78.8 s | 33.5–36.3 s (two runs) | 2.2–2.4× |
| Same run with `turn_on_dilepton=0` | 1.82 s | 1.81 s | — |

After the change, a QGP point costs about 21 ns. Most of that is the k/T
interpolation, the branch logic in `approxRho`, the `exp` in `nB` and the
Fourier accumulation.

## Follow-up: k/T search, branch choice and accumulation

A second profile split the remaining 262 µs of a QGP cell with
dileptons (one thread, T = 0.3 GeV) as follows. Each part was measured by
removing it from a scratch build.

| Part | Time |
| --- | ---: |
| k/T interpolation (node search, fraction, corner sum) | about 167 µs |
| Per-point branch logic, calls and prefactors | about 43 µs |
| `exp` in the Bose factor `nB` | about 13 µs |
| Outside the rate fill: dilepton accumulation (about 14 µs), photons (about 10 µs), rest-frame energies | about 39 µs |

The following changes are all exact:

* **Search hint for k/T.** Consecutive points of a mass block have nearby
  k/T nodes. `makeAxisNear` walks from the previous node to the interval
  with t[i] ≤ x < t[i + 1], clamped to [0, size − 2]. That is the node
  `getIdx` returns, also at the table ends and for ±∞. NaN takes the
  full search. The single-point entry points pass no hint and search the
  whole table. Saves about 40 µs.
* **Branch chosen per mass.** Whether `approx_rho` extrapolates depends
  only on α_s and M/T. `interpolatesDirectly` evaluates the same
  conditions once per mass. In the interior case the block loop calls
  `interpCorners` directly, without the per-point `approxRho` call and its
  setup. Saves about 40 µs.
* **Accumulation by bin.** `AzimuthalQuadrature::addNodes` adds all
  azimuthal nodes of one (mass, pT) bin while the bin's moments stay in a
  local copy. `ThermalDilepton::accumulateCell` loops over pT outside φ.
  Each moment still receives its terms in increasing φ order, the same
  order as before. Saves about 4 µs.

Result: 264 → 148 µs per QGP cell with dileptons. Against `d5800d5` that
is 618 → 148 µs (4.2×). The standalone run above takes 21.8 s instead of
78.8 s (3.6×).

Checks against `d5800d5`, built separately:

* the 1,481,400 rate values above are byte-identical;
* all 119 standalone outputs are identical;
* the raw spectrum sums after 300 random cells (a test driver reads the
  private sums) are byte-identical, 33,120 doubles in total. The cells
  cover LO and NLO dileptons, α_s 0.2 and 0.27, the QGP–hadron-gas blend
  window, μ_B ≠ 0, viscous inputs and ηₛ shifts.

What is left is mostly per-point arithmetic: four divisions (E/T, k/T, the
interpolation fraction and the prefactor denominator), the `exp` and the
division in `nB`, the square root of the momentum, and the corner
products. Exact changes cannot remove them.

## Bose factor from factorized exponentials

This change is not bit-identical. In the 148 µs version, `nB(E/T)` (an
`exp` and a division per point) costs about 33 µs per QGP cell.

* **Factorization.** The rest-frame energy is E = u_μ p^μ. It splits into
  a longitudinal part, u₀ m_T cosh(y − ηₛ) + u₃ m_T sinh(y − ηₛ), which
  depends on (pair, mass, pT), and a transverse part,
  u₁ pT cos φ + u₂ pT sin φ, which depends on (φ, pT). exp(−E/T) is then
  the product of two factors.
  `PhotonEmission::fillDileptonBoltzmann` builds the factors with
  `nphi × np + pairs × nMInv × np` exponentials: 288 + 528 = 816 for the
  defaults, instead of 12,672. It writes the products to
  `CellWorkspace::dilepton_boltzmann`.
* **Fallback.** If the longitudinal factor falls below 1e-290 or the
  transverse factor exceeds 1e290, the point uses exp(−E/T) directly.
  Such points have very large flow or very small T.
* **Interface.**
  * A channel asks for the factors with
    `ThermalDilepton::usesBoltzmannFactors()`. Only `DileptonQGPNLO`
    does, so LO dileptons compute none.
  * The factors reach the rate through new optional `boltzmann` arguments
    of `accumulateCell`, `getEmissionRate` and `getRatesFromTable`.
  * The NLO block loop uses e/(1 − e) with e from the factor.
  * Without factors, for example through the per-point entry points, the
    rates stay bit-identical to before.
  * The energies passed to the table lookup are unchanged.
* **Both drivers.** The boost-invariant driver and `addMusicCell` record
  the cell's flow and the ηₛ of each pair's node in the workspace before
  the shared `accumulateCell` builds the factors. The 3D driver goes
  through `addMusicCell`.

### Accuracy

* **Raw spectrum sums** after the 300 random cells above:
  * photons and LO dileptons are unchanged bit for bit;
  * NLO dilepton moments differ from `d5800d5` by at most 9.3e-16 of the
    yield of the same (mass, pT) bin and polarization.
* **Large flow.** With uˣ, uʸ in [−20, 20] and uᶻ in [−15, 15] at
  T = 0.165–0.185 GeV, the difference is at most 8.3e-14 of the bin
  yield. That is the conditioning of E itself: E sums terms of
  opposite sign that are much larger than E, so the direct exp(−E/T)
  already carries a rounding error of order ε (|E_∥| + |E_⊥|)/T.
* **Fallback range.** With uˣ, uʸ in [−75, 75], where the transverse
  factor alone would overflow, the results are finite and within 3.5e-14
  of the bin yield.
* **Standalone run.** All 119 output files are still identical to
  `d5800d5` at their printed precision.

### Timing

| Case | Before | After |
| --- | ---: | ---: |
| `addMusicCell`, T = 0.3 GeV, photons + NLO dileptons, 1 thread | 148 µs | 125 µs |
| Standalone run above, 4 threads | 21.8 s | 19.3 s |

Against `d5800d5` a QGP cell with dileptons is now 4.9× faster (618 →
125 µs), and the standalone run 4.1× (78.8 → 19.3 s).

### Not done

* **Reciprocals for E/T, k/T and the denominator.** These would change
  the last bit and save a few percent.
* **Folding the division in e/(1 − e) into the prefactor.** This would
  save one division per point but change the rounding again.

## Options not taken

* **A flat table instead of `double****`.** It made no measurable
  difference before the corner skip. It would change no bits, but it is
  not needed.
* **A table pre-sliced at the run's α_s.** This would be exact only when
  α_s is a node, and the corner skip already gives that case its full
  benefit.
* **Caching E/T and k/T per point across channels.** Only one dilepton
  channel is built, so there is nothing to share.

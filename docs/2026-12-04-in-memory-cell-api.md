# In-memory MUSIC cell API

`PhotonEmission::addMusicCell` exposes the existing 3D MUSIC emission
integrator to a C++ caller. The standalone 3D loop calls the same method,
and `acceptsMusicTemperature` lets callers apply the existing temperature
cuts before computing the remaining cell fields. The API accepts one cell
with an explicit Milne four-volume and an optional longitudinal frame
rapidity. The caller selects the spacetime domain and quadrature. See the
[streaming usage and units](../README.md#streaming-hydro-cells-from-c).

## Validation

The baseline was photon package commit
`d712d9838475dc8cf1d6e2ed8ebc035d3c58408b`, with its bundled rate tables
and parameters. The modified and baseline executables were built in
Release mode with Apple Clang 21, GSL 2.8, and HDF5 2.1.1. The MUSIC
integration fixture came from MUSIC commit `69c0806`. It uses a deterministic
Gaussian profile 9 event, a nominal 200 GeV collision energy, hotQCD
EoS 9, an $11\times11\times5$ grid in 3D, $\Delta\tau=0.02$ fm/$c$,
$\eta/s=0.12$, bulk viscosity, and freeze-out disabled. The
boost-invariant fixture uses one hydro rapidity plane.

From the MUSIC repository root with its emission-enabled executable
at `build/emission/src/MUSIChydro`, run:

```bash
cmake -S ../photonEmission_hydroInterface -B build/photon_upstream_api -DCMAKE_BUILD_TYPE=Release
cmake --build build/photon_upstream_api --parallel 2
run_dir=$(mktemp -d)
HYDROPROGRAMPATH="$PWD" python3 tests/integration/music_integration_tests.py \
    --music build/emission/src/MUSIChydro --threads 4 --workdir "$run_dir" \
    --photon-source ../photonEmission_hydroInterface \
    --photon-exe build/photon_upstream_api/src/hydro_photonEmission.e emission
```

The 3D full-resolution, 3D coarse-resolution, and boost-invariant cases
all passed. Running the baseline executable on the same inputs yielded
124 byte-identical spectrum and harmonic files per case. The largest
scaled difference between MUSIC's online output and the updated
standalone references was $2.32\times10^{-7}$, against a $3\times10^{-5}$
tolerance for binary input and text-output rounding.

A direct C++ caller linked to the updated shared library used one cell
at $\tau=0.65$ fm/$c$ and $x=0.25$ fm. It used $T=0.205$ GeV,
$\mu_B=0.03$ GeV, $e+p=0.6$ GeV/fm³, $c_s^2=0.25$, and normalized
stresses $(\pi_{11},\pi_{12},\pi_{13},\pi_{22},\pi_{23},\Pi)/(e+p)$
of $(0.003,0.0002,0.0004,-0.001,0,0.001)$. With the cell at rest in
its supplied frame and a frame rapidity of 0.625, the photon total and
NLO dilepton yields for a single 0.25 fm⁴ weight equaled those from two
half-weight calls at output precision. The corresponding harmonic
differences were below $3\times10^{-17}$ in absolute value. Encoding
the same longitudinal boost as $u^z=\sinh(0.625)$ and passing zero
frame shift agreed within $1.3\times10^{-10}$ of the peak reference
yield and $1.1\times10^{-11}$ in absolute harmonic coefficients. The
comparison allowed $2\times10^{-6}$ of the peak yield and
$2\times10^{-7}$ in absolute harmonics for float cell fields and
seven-digit text output.

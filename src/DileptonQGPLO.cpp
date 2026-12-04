#include "DileptonQGPLO.h"

#include <gsl/gsl_sf_fermi_dirac.h>

#include <cmath>

#include "data_struct.h"

using PhysConsts::alphaEM;
using PhysConsts::hbarC;

namespace {

struct FermiIntegrals {
    double l1;
    double l2;
    double l3;
};

// Li_s(-exp(-x)) for s = 2 and 3. For |x| >= 4 the ninth-order
// sum has a relative truncation error below double precision.
FermiIntegrals evaluateFermiIntegrals(
    double x, bool cancellation_sensitive = false) {
    const double abs_x = std::abs(x);
    const double fugacity = std::exp(-abs_x);
    // Preserve the same Fermi integrals as before when the spectral function
    // subtracts nearby values and amplifies their rounding errors.
    const bool use_gsl_l1 = cancellation_sensitive && abs_x < 40.;
    const double l1 = use_gsl_l1 ? gsl_sf_fermi_dirac_0(-x)
                                 : std::log1p(fugacity) + (x < 0. ? -x : 0.);
    if (abs_x < 4. || use_gsl_l1) {
        // The bounded arguments keep the GSL integrals in range without
        // changing the process-global error handler.
        gsl_sf_result fd1, fd2;
        gsl_sf_fermi_dirac_1_e(-x, &fd1);
        gsl_sf_fermi_dirac_2_e(-x, &fd2);
        return {l1, -fd1.val, -fd2.val};
    }

    const double z = -fugacity;
    constexpr double inverse_squares[] = {1.,       1. / 4.,  1. / 9.,
                                          1. / 16., 1. / 25., 1. / 36.,
                                          1. / 49., 1. / 64., 1. / 81.};
    constexpr double inverse_cubes[] = {1.,        1. / 8.,   1. / 27.,
                                        1. / 64.,  1. / 125., 1. / 216.,
                                        1. / 343., 1. / 512., 1. / 729.};
    double l2 = inverse_squares[8];
    double l3 = inverse_cubes[8];
    for (int i = 7; i >= 0; --i) {
        l2 = inverse_squares[i] + z * l2;
        l3 = inverse_cubes[i] + z * l3;
    }
    l2 *= z;
    l3 *= z;
    if (x < 0.) {
        // Inversion identities continue the sums to fugacity > 1.
        l2 = -(x * x / 2. + M_PI * M_PI / 6.) - l2;
        l3 += x * (x * x + M_PI * M_PI) / 6.;
    }
    return {l1, l2, l3};
}

const double rate_prefactor =
    (2. / 3.) * std::pow(hbarC, -4.) * std::pow(alphaEM, 2.);
const double rate_denominator = 3. * std::pow(M_PI, 3.);

}  // namespace

DileptonQGPLO::DileptonQGPLO(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess)
    : ThermalDilepton {paraRdr_in, emissionProcess} {}

double DileptonQGPLO::nB(double x) {
    const double e = std::exp(-x);
    return e / (1. - e);
}

double DileptonQGPLO::mllFactor(double x) {
    if (4. * x > 1.) return 0.;
    return (1. + 2. * x) * std::sqrt(1. - 4. * x);
}

double DileptonQGPLO::l1f(double x) {
    return std::log1p(std::exp(-std::abs(x))) + (x < 0. ? -x : 0.);
}

double DileptonQGPLO::l2f(double x) { return evaluateFermiIntegrals(x).l2; }
double DileptonQGPLO::l3f(double x) { return evaluateFermiIntegrals(x).l3; }

void DileptonQGPLO::rho_LO(
    double o, double k, double mu, double &rT, double &rL) {
    if (rho_LO_small_k(o, k, mu, rT, rL)) return;
    // Leading-order result from Eq. (2.4) of arXiv:1910.09567.
    const double K2 = o * o - k * k;
    const double kp = .5 * (o + k);
    const double km = .5 * std::abs(o - k);
    const double somk = o < k ? -1. : 1.;

    const bool cancellation_sensitive = k < 0.1;
    const auto kp_plus =
        evaluateFermiIntegrals(kp + mu, cancellation_sensitive);
    const auto km_plus =
        evaluateFermiIntegrals(km + mu, cancellation_sensitive);
    const auto kp_minus =
        mu == 0. ? kp_plus
                 : evaluateFermiIntegrals(kp - mu, cancellation_sensitive);
    const auto km_minus =
        mu == 0. ? km_plus
                 : evaluateFermiIntegrals(km - mu, cancellation_sensitive);

    double rV = kp_plus.l1 + kp_minus.l1 - km_plus.l1 - km_minus.l1;
    rV = rV / k + .5 * (somk + 1.);
    rV *= K2 * 3. * OOFP;

    double r00 = kp_plus.l3 + kp_minus.l3 - km_plus.l3 - km_minus.l3;
    r00 = r00 * 2. / k + kp_plus.l2 + kp_minus.l2
          + somk * (km_plus.l2 + km_minus.l2);
    r00 = r00 * 6. + .5 * k * k * (somk + 1.);
    r00 *= -OOFP;

    rL = -K2 * r00 / (k * k);
    rT = .5 * (rV - rL);
}

// PRC. 93, 044902, 2016
void DileptonQGPLO::analyticRates(
    const double E, const double k, const double muB, const double T,
    const double m_l, double &rateTot, double &rateT, double &rateL) {
    const double M2 = E * E - k * k;
    const double E_over_T = E / T;
    const double prefactor = mllFactor(m_l * m_l / M2) * rate_prefactor;

    double rhoT_app, rhoL_app;
    // rho_LO takes the quark chemical potential mu_q/T = muB/(3T).
    rho_LO(E_over_T, k / T, muB / T / 3., rhoT_app, rhoL_app);

    const double prefac =
        prefactor * nB(E_over_T) * (T * T) / (rate_denominator * M2);
    rateT = prefac * rhoT_app;
    rateL = prefac * rhoL_app;
    rateTot = 2. * rateT + rateL;
}

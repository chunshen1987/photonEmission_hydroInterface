
#include "QGPAMYCollinear.h"

#include <cmath>

#include "data_struct.h"

using PhysConsts::hbarC;

QGPAMYCollinear::QGPAMYCollinear(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess)
    : ThermalPhoton {paraRdr_in, emissionProcess} {
    gs_ = strong_coupling_from_alpha_s(paraRdr_in->getVal("alpha_s"));
}

void QGPAMYCollinear::analyticRates(
    double T, std::vector<double> &Eq, std::vector<double> &eqrate_ptr) {
    const double T2 = T * T;
    const double aem = 1. / 137.;
    // At leading order the coupling enters through m_inf^2 ~ g^2 T^2 in the
    // prefactor; the AMY fit functions depend only on E/T.
    const double gs = gs_;

    const double prefac = (4. / 3.) * aem * gs * gs * T2 / pow(hbarC, 4);
    const double pifac = 1. / pow(2. * M_PI, 3);

    for (unsigned int i = 0; i < Eq.size(); i++) {
        double x = Eq[i] / T;
        double kak = prefac * 1. / (exp(x) + 1.);
        double cba = sqrt(6.) / 2.
                     * (0.548 * log(12.28 + 1. / x) / pow(x, 1.5)
                        + 0.133 * x / sqrt(1. + x / 16.27));
        double kamy = pifac * kak * cba;
        eqrate_ptr[i] = kamy;
    }
}

void QGPAMYCollinear::NetBaryonCorrection(
    double T, double muB, std::vector<double> &Eq,
    std::vector<double> &eqrate_ptr) {
    muB = std::abs(muB);
    if (muB == 0.) return;

    // set the upper limit to 0.4 GeV for this parameterization
    muB = std::min(0.4, muB);

    double muB_over_T = muB / T;

    for (unsigned int i = 0; i < Eq.size(); i++) {
        double x = Eq[i] / T;
        const double quadratic_denominator =
            1. - 0.001394126856568418 * x + 0.20423253055206605 * x * x;
        const double fit_at_zero =
            1. + 0.24476805976626895 / quadratic_denominator;
        const double linear_term =
            (-0.008673644436239206 + 0.0009992379594915468 * x) * muB_over_T
            / (1. - 0.05587549314290918 * x + 0.20423253055206605 * x * x);
        const double quadratic_term = 0.04706777450080506 * x * muB_over_T
                                      * muB_over_T / quadratic_denominator;
        // Apply the fit relative to its zero-density value. The underlying
        // AMY rate already supplies the normalization at zero density.
        eqrate_ptr[i] *= 1. + (linear_term + quadratic_term) / fit_at_zero;
    }
}

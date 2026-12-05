
#include "QGP2to2Total.h"

#include <algorithm>
#include <cmath>

#include "data_struct.h"

using PhysConsts::hbarC;

namespace {
const double aem = 1. / 137.;
}  // namespace

QGP2to2Total::QGP2to2Total(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess)
    : ThermalPhoton {paraRdr_in, emissionProcess} {
    gs_ = strong_coupling_from_alpha_s(paraRdr_in->getVal("alpha_s"));
}

double QGP2to2Total::leadingLogCoefficient(double T, double E) {
    return 4. / (3. * pow(2 * M_PI, 3)) * aem * T * T / pow(hbarC, 4)
           / (exp(E / T) + 1.);
}

// At leading order the 2->2 rate has the form
//   g^2 [A(E,T) ln(1/g) + C(E,T)],
// where A is the universal soft-exchange (leading-log) coefficient,
// A = 4/(3 (2 pi)^3) alpha_EM T^2 n_F(E/T) in the units of the tables
// (Kapusta et al., Baier et al.; AMY JHEP 0112:009). The constant C is
// fixed by the table computed at g0 = table_gs, so
//   Gamma(g) = (g/g0)^2 [Gamma_table + g0^2 A ln(g0/g)].
double QGP2to2Total::tabulatedRateScale(
    double T, double E, double tabulated_rate) const {
    if (tabulated_rate <= 0.) return (gs_ * gs_) / (table_gs * table_gs);
    const double g0sq = table_gs * table_gs;
    const double rate =
        gs_ * gs_ / g0sq
        * (tabulated_rate
           + g0sq * leadingLogCoefficient(T, E) * log(table_gs / gs_));
    return std::max(0., rate / tabulated_rate);
}

void QGP2to2Total::analyticRates(
    double T, std::vector<double> &Eq, std::vector<double> &eqrate_ptr) {
    const double T2 = T * T;
    const double gs = gs_;

    const double prefac =
        4. / (3. * pow(2 * M_PI, 3)) * aem * gs * gs * T2 / pow(hbarC, 4);
    const double logfac = log(sqrt(3.) / gs);

    for (unsigned int i = 0; i < Eq.size(); i++) {
        double x = Eq[i] / T;
        double c2 = 0.041 / x - 0.3615 + 1.01 * exp(-1.35 * x);
        double kkT =
            prefac * (1. / (exp(x) + 1.)) * (logfac + log(2. * x) / 2. + c2);
        eqrate_ptr[i] = kkT;
    }
}

void QGP2to2Total::NetBaryonCorrection(
    double T, double muB, std::vector<double> &Eq,
    std::vector<double> &eqrate_ptr) {
    muB = std::abs(muB);
    if (muB < 1e-8) return;

    // set the upper limit to 0.4 GeV for this parameterization
    muB = std::min(0.4, muB);

    const double muB_over_T = muB / T;
    const double kmuB = 1. + 1. / (M_PI * M_PI) * muB_over_T * muB_over_T;

    for (unsigned int i = 0; i < Eq.size(); i++) {
        eqrate_ptr[i] *= kmuB;
    }
}

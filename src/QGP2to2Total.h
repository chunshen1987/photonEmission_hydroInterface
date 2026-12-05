#ifndef SRC_QGP2TO2TOTAL
#define SRC_QGP2TO2TOTAL

#include <memory>
#include <vector>

#include "ParameterReader.h"
#include "ThermalPhoton.h"

class QGP2to2Total : public ThermalPhoton {
  public:
    QGP2to2Total(
        std::shared_ptr<ParameterReader> paraRdr_in,
        std::string emissionProcess);
    ~QGP2to2Total() {}
    void analyticRates(
        double T, std::vector<double> &Eq,
        std::vector<double> &eqrate_ptr) override;
    double tabulatedRateScale(
        double T, double E, double tabulated_rate) const override;
    void NetBaryonCorrection(
        double T, double muB, std::vector<double> &Eq,
        std::vector<double> &eqrate_ptr) override;

    // The tabulated rates were computed with this coupling.
    static constexpr double table_gs = 2.;

  private:
    double gs_;  // strong coupling, g_s = sqrt(4 pi alpha_s)

    // Coefficient of ln(1/g_s) in the rate at fixed g_s^2 (soft-exchange
    // leading log), per unit g_s^2.
    static double leadingLogCoefficient(double T, double E);
};

#endif

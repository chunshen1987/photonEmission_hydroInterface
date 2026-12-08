#ifndef SRC_DILEPTONQGPNLO_H
#define SRC_DILEPTONQGPNLO_H

#include <memory>
#include <string>
#include <vector>

#include "ParameterReader.h"
#include "ThermalDilepton.h"

class DileptonQGPNLO : public ThermalDilepton {
  public:
    DileptonQGPNLO(
        std::shared_ptr<ParameterReader> paraRdr_in,
        std::string emissionProcess);
    ~DileptonQGPNLO();

    double nF(double x);
    double nB(double x);

    double l1f(double x);
    double l2f(double x);
    double l3f(double x);

    void rho_LO(double o, double k, double mu, double &rT, double &rL);
    double rhoV_AMY(double alpha, double mu, double k);
    void rho_OPE(
        double o, double k, double alpha, double mu, double &rT, double &rL);

    int getIdx(double xval, const std::vector<double> &xTable) const;
    void interp(
        const double alpha, const double muBOverT, const double MOverT,
        const double kOverT, double &resRhoT, double &resRhoL);
    int approx_rho(double *input, double &rT, double &rL);
    double mllFactor(double x);

    void readInEmissionTables(std::string emissionProcess);
    void getRateFromTable(
        const double E, const double k, const double MInv, const double alpha_s,
        const double muB, const double T, const double m_l, double &rateTot,
        double &rateT, double &rateL) override;

  protected:
    void getRatesFromTable(
        const std::vector<double> &Eq, const std::vector<double> *boltzmann,
        const double T, const double muB, std::vector<double> &eqrate_ptr,
        std::vector<double> &eqrateT_ptr,
        std::vector<double> &eqrateL_ptr) override;

  public:
    bool usesBoltzmannFactors() const override { return true; }

  protected:
  private:
    // Linear interpolation along one table axis: the lower node, and the
    // corner factors (1 - n) - fraction for n = 0, 1. Corners in [first, last)
    // have a nonzero factor; the others add exactly zero and are skipped.
    struct InterpAxis {
        int node;
        double factor[2];
        int first, last;
    };
    InterpAxis makeAxis(double x, const std::vector<double> &table) const;
    // makeAxis with the node search started from hint, the node of a
    // nearby earlier point; hint < 0 searches the whole table. The node is
    // the one getIdx returns. On return hint holds it.
    InterpAxis makeAxisNear(
        double x, const std::vector<double> &table, int &hint) const;
    // The table abscissae approx_rho interpolates at for given alpha_s and M/T.
    double alphaNode(double alphaS) const;
    double massNode(double alphaS, double MoverT) const;
    // The table rows along k/T at the nonzero (alpha_s, muB/T, M/T) corners,
    // in the order of the full sum, with the product of their three factors.
    struct CornerRows {
        int count;
        double factor[8];
        const double *rowT[8];
        const double *rowL[8];
    };
    CornerRows makeCornerRows(
        const InterpAxis &alpha, const InterpAxis &mu,
        const InterpAxis &mass) const;
    void interpCorners(
        const CornerRows &rows, const double kOverT, double &resRhoT,
        double &resRhoL, int &kHint) const;
    // approx_rho with the corner rows made by the caller from alphaNode,
    // |muB/T| and massNode.
    int approxRho(
        double EoverT, double koverT, double MoverT, double alphaS,
        double muBoverT, const CornerRows &rows, double &rT, double &rL,
        int &kHint);
    // Whether approx_rho interpolates the table directly (no extrapolation)
    // for this alpha_s and M/T.
    bool interpolatesDirectly(double alphaS, double MoverT) const;

    const double OOFP = 0.0795774715459476678844418816863;  // 1/(4*pi)
    const int Nc = 3;

    double prefac1_;  // (2. / 3.) * pow(hbarC, -4.) * pow(alphaEM, 2.)
    double prefac2_;  // 3. * pow(M_PI, 3.)

    std::string ratePath_;

    double ****rateRhoT;
    double ****rateRhoL;

    std::vector<double> alphaS_list;
    std::vector<double> muoverT_list;
    std::vector<double> MoverT_list;
    std::vector<double> koverT_list;
};

#endif  // SRC_DILEPTONQGPNLO_H

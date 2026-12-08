#ifndef SRC_THERMALDILEPTON_H_
#define SRC_THERMALDILEPTON_H_

#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "Arsenal.h"
#include "ParameterReader.h"
#include "SpectrumMoments.h"
#include "Table2D.h"

class ThermalDilepton {
  private:
    std::shared_ptr<ParameterReader> paraRdr;

    int np, nphi, nrapidity, nMInv_;
    int norder_;
    std::string rate_path_;

    int dileptonType_;
    double ml_;
    double mlsq_;

    double dy, dMInv_;

    bool bRateTable_;
    bool bShearVisCorr_;
    bool bBulkVisCorr_;

    double alphaS_;

    enum Polarization {
        Unpolarized,
        Transverse,
        Longitudinal,
        PolarizationCount
    };

    std::string emissionProcess_name;
    std::vector<double> p, p_weight, y, theta, MInv_;
    AzimuthalQuadrature azimuth;
    // One accumulator per thread. Slot 0 receives the merged sums.
    std::vector<SpectrumMoments<PolarizationCount>> spectra_;
    void outputSpectrum(
        const std::string &path, const std::string &label,
        Polarization polarization) const;

  protected:
    static bool rho_LO_small_k(
        double o, double k, double mu, double &rT, double &rL);

    // Rates from the table for the points of one cell. Eq holds blocks of
    // [mass][phi][pT] points, so the mass of point i is
    // MInv_[(i / (np * nphi)) % nMInv_]. The default calls getRateFromTable
    // for each point. A channel can override it to do the work that depends
    // only on the cell or on the mass once.
    // boltzmann, if given, holds exp(-Eq[i]/T) for every point.
    virtual void getRatesFromTable(
        const std::vector<double> &Eq, const std::vector<double> *boltzmann,
        const double T, const double muB, std::vector<double> &eqrate_ptr,
        std::vector<double> &eqrateT_ptr, std::vector<double> &eqrateL_ptr);

    const std::vector<double> &getMassGrid() const { return MInv_; }
    int getPointsPerMass() const { return np * nphi; }
    double getAlphaS() const { return alphaS_; }
    double getLeptonMassSquared() const { return mlsq_; }

  public:
    ThermalDilepton(
        std::shared_ptr<ParameterReader> paraRdr_in,
        std::string emissionProcess);

    virtual ~ThermalDilepton();

    void setRateTableFlag(bool bRateTable) { bRateTable_ = bRateTable; }
    bool getRateTableFlag() const { return (bRateTable_); }
    double get_dy() const { return (dy); }
    double get_dMInv() const { return (dMInv_); }
    int get_nRapidity() const { return (nrapidity); }

    double getPhotonp(int i) { return (p[i]); }
    double getPhoton_pweight(int i) { return (p_weight[i]); }
    double getPhotonphi(int i) { return azimuth.angle(i); }
    double getPhoton_phiweight(int i) { return azimuth.weight(i); }
    double getPhotontheta(int i) { return (theta[i]); }
    double getDileptonRapidity(int i) { return (y[i]); }

    double getDileptonMinv(int i) { return (MInv_[i]); }

    virtual void analyticRates(
        const double E, const double k, const double muB, const double T,
        const double m_l, double &rateTot, double &rateT, double &rateL) {
        rateTot = 0.0;
        rateT = 0.0;
        rateL = 0.0;
    };

    virtual void NetBaryonCorrection(
        double T, double muB, std::vector<double> &Eq,
        std::vector<double> &eqrate_ptr) {}

    virtual void getRateFromTable(
        const double E, const double k, const double MInv, const double alpha_s,
        const double muB, const double T, const double m_l, double &rateTot,
        double &rateT, double &rateL) {
        rateTot = 0.0;
        rateT = 0.0;
        rateL = 0.0;
    };

    // void checkAnalyticRates();

    // Whether the rates use exp(-E/T) supplied by the caller (the boltzmann
    // argument below) when it is given.
    virtual bool usesBoltzmannFactors() const { return false; }

    // boltzmann, if not null, holds exp(-Eq[i]/T) for every point.
    void getEmissionRate(
        std::vector<double> &Eq, const double T, const double muB,
        std::vector<double> &eqrate_ptr, std::vector<double> &eqrateT_ptr,
        std::vector<double> &eqrateL_ptr,
        const std::vector<double> *boltzmann = nullptr);
    void accumulateCell(
        std::vector<double> &energy, double temperature, double muB,
        const RapidityPairs &pairs, double fraction, CellRateBuffer &rates,
        int slot = 0, const std::vector<double> *boltzmann = nullptr);
    // Give each of n threads its own accumulator. Call before accumulating.
    void setThreadCount(int n);
    // Add slots 1, 2, ... into slot 0 in that order and clear them.
    void mergeThreadSpectra();
    void outputPhoton_SpvnpT_shell(const std::string &path) const;
};

#endif  // SRC_THERMALDILEPTON_H

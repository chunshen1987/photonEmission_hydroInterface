#ifndef SRC_THERMALPHOTON_H_
#define SRC_THERMALPHOTON_H_

#include <atomic>
#include <cmath>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "Arsenal.h"
#include "ParameterReader.h"
#include "SpectrumMoments.h"
#include "Table2D.h"

// Strong coupling g_s from alpha_s = g_s^2 / (4 pi), the convention of the
// dilepton rates, so both use the same alpha_s parameter.
inline double strong_coupling_from_alpha_s(double alpha_s) {
    if (!(alpha_s > 0.)) {
        throw std::invalid_argument("alpha_s must be positive.");
    }
    return std::sqrt(4. * M_PI * alpha_s);
}

class ThermalPhoton {
  public:
    enum Component {
        Equilibrium,
        Shear,
        Bulk,
        Total,
        RestrictedShear,
        RestrictedBulk,
        ComponentCount
    };
    using Moments = SpectrumMoments<ComponentCount>;

  private:
    std::shared_ptr<ParameterReader> paraRdr;

    int np, nphi, nrapidity;
    int norder;
    std::string rate_path_;

    double dy;

    bool bRateTable_;
    bool bShearVisCorr_;
    bool bBulkVisCorr_;
    bool bPolyakovSuppression_;
    std::atomic<bool> bWarnedTOutOfRange_;

    // photon emission rate
    std::unique_ptr<Table2D> Photonemission_eqrateTable_ptr;
    std::unique_ptr<Table2D> Photonemission_viscous_rateTable_ptr;
    std::unique_ptr<Table2D> Photonemission_bulkvis_rateTable_ptr;

    double **Emission_eqrateTb_ptr;
    double **Emission_viscous_rateTb_ptr;
    double **Emission_bulkvis_rateTb_ptr;
    std::vector<double> EmissionrateTb_Yidxptr;
    double EmissionrateTb_Xmin;
    double EmissionrateTb_Ymin;
    int EmissionrateTb_sizeX;
    int EmissionrateTb_sizeY;
    double EmissionrateTb_dX;
    double EmissionrateTb_dY;

    std::string emissionProcess_name;
    std::vector<double> p, p_weight, y, midrapidity_weights, theta;
    AzimuthalQuadrature azimuth;

    // The differential diagnostics use the first four photon components.
    struct DifferentialSpectra {
        int count = 0;
        int tau_count = 0;
        double low = 0., high = 0., tau_low = 0., tau_high = 0.;
        double step = 0., tau_step = 0.;
        SpectrumMoments<4> moments;
        std::vector<std::array<double, 4>> pt_yields;

        void configure(
            int bins, int tau_bins, double lower, double upper,
            double tau_lower, double tau_upper, int orders, int pt_bins = 0);
        int bin(double coordinate, double tau) const;
        void clear();
        void add(const DifferentialSpectra &other);
    };

    // Everything one thread accumulates. Slot 0 receives the merged sums
    // and is the one written out.
    struct Tally {
        Moments spectra;
        Moments cell_spectra;  // scratch for one cell with diagnostics on
        DifferentialSpectra temperature_tau, x_tau;
    };
    std::vector<Tally> tallies_;

    void accumulateDifferentialSpectra(
        Tally &tally, int temperature_bin, int x_bin);
    void outputDifferentialSpectra(
        const std::string &path, const std::string &suffix,
        const DifferentialSpectra &spectra) const;
    void outputSpectrum(
        const std::string &prefix, const std::string &label,
        const Moments &source, Component component, bool total_output) const;

  public:
    ThermalPhoton(
        std::shared_ptr<ParameterReader> paraRdr_in,
        std::string emissionProcess, bool differential = true);

    virtual ~ThermalPhoton();

    void setupEmissionrateFromFile(
        double Xmin, double dX, double Ymin, double dY, bool bShearVisCorr,
        bool bBulkVisCorr);
    void readEmissionrate(std::string);

    void setupEmissionrateFromParametrization(
        double Xmin, double dX, int nX, double Ymin, double dY, int nY);

    double get_dy() { return (dy); }
    double get_midrapidity_weight(int i) const {
        return midrapidity_weights[i];
    }

    double getPhotonp(int i) { return (p[i]); }
    double getPhoton_pweight(int i) { return (p_weight[i]); }
    double getPhotonphi(int i) const { return azimuth.angle(i); }
    double getPhoton_phiweight(int i) const { return azimuth.weight(i); }
    double getPhotontheta(int i) { return theta[i]; }
    double getPhotonrapidity(int i) { return y[i]; }
    // The merged spectrum; call mergeThreadSpectra() first after
    // accumulating from several threads.
    const Moments &getSpectrum() const { return tallies_[0].spectra; }

    // Give each of n threads its own accumulator. Call before accumulating.
    void setThreadCount(int n);
    // Add the moments of slots 1, 2, ... into slot 0 in that order and
    // clear them.
    void mergeThreadSpectra();

    virtual void analyticRates(
        double T, std::vector<double> &Eq, std::vector<double> &eqrate_ptr);
    // Factor applied to a tabulated equilibrium rate at (T, E) when the
    // table is loaded, e.g. to change the coupling it was computed with.
    // Tabulated viscous corrections are stored relative to the equilibrium
    // rate, so they follow the same factor.
    virtual double tabulatedRateScale(
        double T, double E, double tabulated_rate) const {
        return 1.;
    }
    virtual void NetBaryonCorrection(
        double T, double muB, std::vector<double> &Eq,
        std::vector<double> &eqrate_ptr) {}

    virtual void analyticRatesShearVis(
        double T, std::vector<double> &Eq, std::vector<double> &eqrate_ptr);
    virtual void analyticRatesBulkVis(
        double T, std::vector<double> &Eq, std::vector<double> &eqrate_ptr);

    void checkAnalyticRates();

    void getPhotonemissionRate(
        std::vector<double> &Eq, std::vector<double> &pi_zz,
        std::vector<double> &bulkPi, const double T, const double muB,
        std::vector<double> &eqrate_ptr, std::vector<double> &visrate_ptr,
        std::vector<double> &bulkvis_ptr);
    void accumulateCell(
        std::vector<double> &energy, std::vector<double> &shear,
        std::vector<double> &bulk, double temperature, double muB,
        const std::vector<double> &volume, double fraction, double tau,
        double x, CellRateBuffer &rates, int slot = 0);
    void outputPhoton_SpvnpT_shell(const std::string &path) const;
    void outputTotalSpectrum(
        const std::string &path, const Moments &total) const;
    void interpolation2D_bilinear(
        double varX, std::vector<double> &varY, double **Table2D_ptr,
        std::vector<double> &results);

    void update_rates_with_polyakov_suppression();
    double get_polyakov_suppression_factor(double T_in_GeV);
};
#endif  // SRC_THERMALPHOTON_H_

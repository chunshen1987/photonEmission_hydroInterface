/////////////////////////////////////////////////////////////////////////
//  To do in the future:
//      change the integration routines into gaussian integration
/////////////////////////////////////////////////////////////////////////

#include "ThermalPhoton.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Arsenal.h"
#include "ParameterReader.h"
#include "Table2D.h"
#include "gauss_quadrature.h"

using namespace std;
using ARSENAL::createA2DMatrix;
using ARSENAL::deleteA2DMatrix;

namespace {
double restricted_total_rate(double eq, double shear, double bulk) {
    const double correction = shear + bulk;
    return eq + std::max(-eq, std::min(eq, correction));
}
}  // namespace

ThermalPhoton::ThermalPhoton(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess,
    bool differential) {
    paraRdr = paraRdr_in;
    emissionProcess_name = emissionProcess;

    np = paraRdr->getVal("np");
    nphi = paraRdr->getVal("nphi");
    nrapidity = paraRdr->getVal("nrapidity");
    norder = paraRdr->getVal("norder");
    rate_path_ = paraRdr->getRatePath();

    bRateTable_ = false;
    bShearVisCorr_ = false;
    bBulkVisCorr_ = false;
    bPolyakovSuppression_ = false;
    bWarnedTOutOfRange_ = false;

    // initial variables for photon spectra
    double p_i = paraRdr->getVal("photon_q_i");
    double p_f = paraRdr->getVal("photon_q_f");
    double y_i = paraRdr->getVal("photon_y_i");
    double y_f = paraRdr->getVal("photon_y_f");
    if (nrapidity > 1) {
        dy = (y_f - y_i) / (nrapidity - 1 + 1e-100);
    } else {
        dy = 1.0;
    }

    transverse_momentum_quadrature(np, p_i, p_f, p, p_weight);
    azimuth.reset(nphi, norder);

    y.resize(nrapidity, 0);
    theta.resize(nrapidity, 0);
    for (int i = 0; i < nrapidity; i++) {
        y[i] = y_i + i * dy;
        theta[i] = acos(tanh(y[i]));  // rapidity's corresponding polar angle
    }

    midrapidity_weights.resize(nrapidity, 0.);
    if (!midrapidity_weights.empty() && (nrapidity == 1 || dy == 0.)) {
        // A single rapidity represents a point spectrum per unit rapidity.
        midrapidity_weights[0] = std::abs(y_i) <= 0.5 ? 1. : 0.;
    } else {
        // Integrate the linear interpolant over the part of each grid
        // interval inside the midrapidity window.
        for (int i = 0; i + 1 < nrapidity; i++) {
            const double left = std::max(-0.5, std::min(y[i], y[i + 1]));
            const double right = std::min(0.5, std::max(y[i], y[i + 1]));
            if (right <= left) continue;
            const double width = right - left;
            const double fraction = (0.5 * (left + right) - y[i]) / dy;
            midrapidity_weights[i] += width * (1. - fraction);
            midrapidity_weights[i + 1] += width * fraction;
        }
    }

    const auto bins = static_cast<std::size_t>(np) * nrapidity;
    tallies_.resize(1);
    Tally &tally = tallies_[0];
    tally.spectra.resize(bins, norder);

    const int flag = differential ? paraRdr->getVal("differential_flag") : 0;
    if (flag == 1 || flag >= 10) {
        tally.temperature_tau.configure(
            paraRdr->getVal("nTcut"), paraRdr->getVal("nTaucut"),
            paraRdr->getVal("T_cutlow"), paraRdr->getVal("T_cuthigh"),
            paraRdr->getVal("tau_start"), paraRdr->getVal("tau_end"), norder,
            np);
    }
    if (flag == 2 || flag >= 10) {
        tally.x_tau.configure(
            paraRdr->getVal("n_xperp_cut"), paraRdr->getVal("nTaucut"),
            paraRdr->getVal("xperp_cutlow"), paraRdr->getVal("xperp_cuthigh"),
            paraRdr->getVal("tau_start"), paraRdr->getVal("tau_end"), norder);
    }
    if (tally.temperature_tau.count > 0 || tally.x_tau.count > 0) {
        tally.cell_spectra.resize(bins, norder);
    }
}

void ThermalPhoton::setThreadCount(int n) {
    if (n < 1) {
        throw std::invalid_argument("The thread count must be positive.");
    }
    // New slots copy the layout of slot 0 with zeroed sums.
    Tally empty = tallies_[0];
    empty.spectra.clear();
    empty.cell_spectra.clear();
    empty.temperature_tau.clear();
    empty.x_tau.clear();
    tallies_.resize(n, empty);
}

void ThermalPhoton::mergeThreadSpectra() {
    Tally &merged = tallies_[0];
    for (std::size_t slot = 1; slot < tallies_.size(); ++slot) {
        Tally &tally = tallies_[slot];
        merged.spectra.add(tally.spectra);
        merged.temperature_tau.add(tally.temperature_tau);
        merged.x_tau.add(tally.x_tau);
        tally.spectra.clear();
        tally.temperature_tau.clear();
        tally.x_tau.clear();
    }
}

ThermalPhoton::~ThermalPhoton() {
    if (bRateTable_) {
        int TbsizeX = EmissionrateTb_sizeX;
        deleteA2DMatrix(Emission_eqrateTb_ptr, TbsizeX);
        if (bShearVisCorr_) {
            deleteA2DMatrix(Emission_viscous_rateTb_ptr, TbsizeX);
        }
        if (bBulkVisCorr_) {
            deleteA2DMatrix(Emission_bulkvis_rateTb_ptr, TbsizeX);
        }
    }
}

void ThermalPhoton::setupEmissionrateFromFile(
    double Xmin, double dX, double Ymin, double dY, bool bShearVisCorr,
    bool bBulkVisCorr) {
    bRateTable_ = true;
    bShearVisCorr_ = bShearVisCorr;
    bBulkVisCorr_ = bBulkVisCorr;
    EmissionrateTb_Xmin = Xmin;
    EmissionrateTb_Ymin = Ymin;
    EmissionrateTb_dX = dX;
    EmissionrateTb_dY = dY;
    readEmissionrate(emissionProcess_name);
}

void ThermalPhoton::setupEmissionrateFromParametrization(
    double Xmin, double dX, int nX, double Ymin, double dY, int nY) {
    bRateTable_ = true;
    EmissionrateTb_Xmin = Xmin;
    EmissionrateTb_Ymin = Ymin;
    EmissionrateTb_dX = dX;
    EmissionrateTb_dY = dY;
    EmissionrateTb_sizeX = nX;
    EmissionrateTb_sizeY = nY;

    Emission_eqrateTb_ptr =
        createA2DMatrix(EmissionrateTb_sizeX, EmissionrateTb_sizeY, 0);
    EmissionrateTb_Yidxptr.resize(nY, 0);
    for (int i = 0; i < nY; i++) {
        EmissionrateTb_Yidxptr[i] = Ymin + i * dY;
    }

    std::vector<double> eqRates(nY, 0.);
    for (int i = 0; i < nX; i++) {
        double T = Xmin + i * dX;
        analyticRates(T, EmissionrateTb_Yidxptr, eqRates);
        for (int j = 0; j < nY; j++) {
            // guard against zero/negative/NaN values from the
            // parametrization outside its range of validity
            const double rate = eqRates[j] > 0. ? eqRates[j] : 0.;
            Emission_eqrateTb_ptr[i][j] = log(rate + 1e-30);
        }
    }
}

void ThermalPhoton::readEmissionrate(string emissionProcess) {
    ostringstream eqrate_filename_stream;
    eqrate_filename_stream << rate_path_ << "rate_" << emissionProcess
                           << "_eqrate.dat";
    Photonemission_eqrateTable_ptr = std::unique_ptr<Table2D>(
        new Table2D(eqrate_filename_stream.str().c_str()));
    EmissionrateTb_sizeX = Photonemission_eqrateTable_ptr->getTbsizeX();
    EmissionrateTb_sizeY = Photonemission_eqrateTable_ptr->getTbsizeY();
    Emission_eqrateTb_ptr =
        createA2DMatrix(EmissionrateTb_sizeX, EmissionrateTb_sizeY, 0);

    if (bShearVisCorr_) {
        ostringstream visrate_filename_stream;
        visrate_filename_stream << rate_path_ << "rate_" << emissionProcess
                                << "_viscous.dat";
        Photonemission_viscous_rateTable_ptr = std::unique_ptr<Table2D>(
            new Table2D(visrate_filename_stream.str().c_str()));
        Emission_viscous_rateTb_ptr =
            createA2DMatrix(EmissionrateTb_sizeX, EmissionrateTb_sizeY, 0);
    }
    if (bBulkVisCorr_) {
        ostringstream bulkvisrate_filename_stream;
        bulkvisrate_filename_stream << rate_path_ << "rate_" << emissionProcess
                                    << "_bulkvis.dat";
        Photonemission_bulkvis_rateTable_ptr = std::unique_ptr<Table2D>(
            new Table2D(bulkvisrate_filename_stream.str().c_str()));
        Emission_bulkvis_rateTb_ptr =
            createA2DMatrix(EmissionrateTb_sizeX, EmissionrateTb_sizeY, 0);
    }

    EmissionrateTb_Yidxptr.resize(EmissionrateTb_sizeY, 0);
    for (int i = 0; i < EmissionrateTb_sizeY; i++)
        EmissionrateTb_Yidxptr[i] = EmissionrateTb_Ymin + i * EmissionrateTb_dY;

    // take log for the equilibrium emission rates for better
    // interpolation precisions;
    // take ratio of viscous rates w.r.t eq. rates for faster performance
    for (int i = 0; i < EmissionrateTb_sizeX; i++) {
        const double T = EmissionrateTb_Xmin + i * EmissionrateTb_dX;
        for (int j = 0; j < EmissionrateTb_sizeY; j++) {
            const double rate = Photonemission_eqrateTable_ptr->getTbdata(i, j);
            const double scaled_rate =
                rate * tabulatedRateScale(T, EmissionrateTb_Yidxptr[j], rate);
            Emission_eqrateTb_ptr[i][j] = log(scaled_rate + 1e-30);
            if (bShearVisCorr_) {
                Emission_viscous_rateTb_ptr[i][j] =
                    (Photonemission_viscous_rateTable_ptr->getTbdata(i, j)
                     / (Photonemission_eqrateTable_ptr->getTbdata(i, j)
                        + 1e-30));
            }
            if (bBulkVisCorr_) {
                Emission_bulkvis_rateTb_ptr[i][j] =
                    (Photonemission_bulkvis_rateTable_ptr->getTbdata(i, j)
                     / (Photonemission_eqrateTable_ptr->getTbdata(i, j)
                        + 1e-30));
            }
        }
    }
}

void ThermalPhoton::analyticRates(
    double T, vector<double> &Eq, std::vector<double> &eqrate_ptr) {
    for (unsigned int i = 0; i < Eq.size(); i++) {
        eqrate_ptr[i] = 1e-16;
    }
}

void ThermalPhoton::analyticRatesShearVis(
    double T, vector<double> &Eq, std::vector<double> &visrate_ptr) {
    for (unsigned int i = 0; i < visrate_ptr.size(); i++) {
        visrate_ptr[i] = 0.;
    }
}

void ThermalPhoton::analyticRatesBulkVis(
    double T, vector<double> &Eq, std::vector<double> &bulkvis_ptr) {
    for (unsigned int i = 0; i < bulkvis_ptr.size(); i++) {
        bulkvis_ptr[i] = 0.;
    }
}

void ThermalPhoton::checkAnalyticRates() {
    ofstream checkRates("checkPhotonRates.dat");
    double Emin = 0.05;
    double Tmin = 0.1;
    double dE = 0.05;
    double dT = 0.002;
    int nE = 80;
    int nT = 351;
    vector<double> Eq(nE, 0);
    for (int iE = 0; iE < nE; iE++) {
        Eq[iE] = Emin + iE * dE;
    }
    vector<double> eqrate(nE, 0);
    for (int iT = 0; iT < nT; iT++) {
        double T_local = Tmin + iT * dT;
        analyticRates(T_local, Eq, eqrate);
        for (const auto rate_i : eqrate) {
            checkRates << std::scientific << std::setprecision(6)
                       << std::setw(10) << rate_i << "  ";
        }
        checkRates << std::endl;
    }
    checkRates.close();
}

void ThermalPhoton::getPhotonemissionRate(
    vector<double> &Eq, vector<double> &pi_zz, vector<double> &bulkPi,
    const double T, const double muB, vector<double> &eqrate_ptr,
    vector<double> &visrate_ptr, vector<double> &bulkvis_ptr) {
    if (bRateTable_) {
        // interpolate equilibrium rate
        interpolation2D_bilinear(T, Eq, Emission_eqrateTb_ptr, eqrate_ptr);
        for (unsigned int i = 0; i < eqrate_ptr.size(); i++)
            eqrate_ptr[i] = exp(eqrate_ptr[i]);
    } else {
        analyticRates(T, Eq, eqrate_ptr);
        if (bPolyakovSuppression_) {
            // rate tables have the suppression folded in already
            const double suppression_factor =
                get_polyakov_suppression_factor(T);
            for (unsigned int i = 0; i < eqrate_ptr.size(); i++)
                eqrate_ptr[i] *= suppression_factor;
        }
    }
    NetBaryonCorrection(T, muB, Eq, eqrate_ptr);

    // viscous corrections: tabulated ratios if available, otherwise the
    // channel's analytic form (zero unless overridden)
    if (bRateTable_ && bShearVisCorr_) {
        interpolation2D_bilinear(
            T, Eq, Emission_viscous_rateTb_ptr, visrate_ptr);
    } else {
        analyticRatesShearVis(T, Eq, visrate_ptr);
    }
    if (bRateTable_ && bBulkVisCorr_) {
        interpolation2D_bilinear(
            T, Eq, Emission_bulkvis_rateTb_ptr, bulkvis_ptr);
    } else {
        analyticRatesBulkVis(T, Eq, bulkvis_ptr);
    }

    for (unsigned int i = 0; i < eqrate_ptr.size(); i++) {
        visrate_ptr[i] = pi_zz[i] * visrate_ptr[i] * eqrate_ptr[i];
        bulkvis_ptr[i] = bulkPi[i] * bulkvis_ptr[i] * eqrate_ptr[i];
    }
}

void ThermalPhoton::DifferentialSpectra::configure(
    int bins, int tau_bins, double lower, double upper, double tau_lower,
    double tau_upper, int orders, int pt_bins) {
    if (bins < 1 || tau_bins < 1 || upper <= lower || tau_upper <= tau_lower) {
        throw std::invalid_argument(
            "Differential photon spectra require increasing bin ranges "
            "and a positive bin count.");
    }
    count = bins;
    tau_count = tau_bins;
    low = lower;
    high = upper;
    tau_low = tau_lower;
    tau_high = tau_upper;
    step = (high - low) / std::max(1, count - 1);
    tau_step = (tau_high - tau_low) / std::max(1, tau_count - 1);
    const auto size = static_cast<std::size_t>(count) * tau_count;
    moments.resize(size, orders);
    pt_yields.resize(size * pt_bins);
}

void ThermalPhoton::DifferentialSpectra::clear() {
    moments.clear();
    std::fill(pt_yields.begin(), pt_yields.end(), std::array<double, 4> {});
}

void ThermalPhoton::DifferentialSpectra::add(const DifferentialSpectra &other) {
    moments.add(other.moments);
    for (std::size_t i = 0; i < pt_yields.size(); ++i) {
        for (std::size_t component = 0; component < 4; ++component) {
            pt_yields[i][component] += other.pt_yields[i][component];
        }
    }
}

int ThermalPhoton::DifferentialSpectra::bin(
    double coordinate, double tau) const {
    constexpr double tolerance = 1e-8;
    if (count == 0 || coordinate < low - tolerance
        || coordinate > high + tolerance || tau < tau_low - tolerance
        || tau > tau_high + tolerance) {
        return -1;
    }
    const int i = std::max(
        0, std::min(
               count - 1, static_cast<int>((coordinate - low) / step + 1e-15)));
    const int j = std::max(
        0, std::min(
               tau_count - 1,
               static_cast<int>((tau - tau_low) / tau_step + 1e-15)));
    return i * tau_count + j;
}

void ThermalPhoton::accumulateCell(
    vector<double> &energy, vector<double> &shear, vector<double> &bulk,
    double temperature, double muB, const RapidityPairs &pairs, double fraction,
    double tau, double x, CellRateBuffer &rates, int slot) {
    const auto block = static_cast<std::size_t>(nphi) * np;
    if (energy.size() != pairs.size() * block) {
        throw std::invalid_argument(
            "Photon rate grid and cell volumes disagree.");
    }

    auto &equilibrium_rate = rates[0];
    auto &shear_rate = rates[1];
    auto &bulk_rate = rates[2];
    equilibrium_rate.assign(energy.size(), 0.);
    shear_rate.assign(energy.size(), 0.);
    bulk_rate.assign(energy.size(), 0.);
    getPhotonemissionRate(
        energy, shear, bulk, temperature, muB, equilibrium_rate, shear_rate,
        bulk_rate);

    Tally &tally = tallies_[slot];
    const int temperature_bin = tally.temperature_tau.bin(temperature, tau);
    const int x_bin = tally.x_tau.bin(x, tau);
    const bool use_diagnostics = temperature_bin >= 0 || x_bin >= 0;
    Moments &destination = use_diagnostics ? tally.cell_spectra : tally.spectra;
    if (use_diagnostics) tally.cell_spectra.clear();

    // Sum each run of pairs in the same momentum rapidity bin before the
    // Fourier projection.
    std::size_t first = 0;
    while (first < pairs.size()) {
        const int iy = pairs.bin[first];
        std::size_t last = first + 1;
        while (last < pairs.size() && pairs.bin[last] == iy) ++last;
        for (int j = 0; j < nphi; ++j) {
            for (int ip = 0; ip < np; ++ip) {
                std::array<double, ComponentCount> yields {};
                for (std::size_t s = first; s < last; ++s) {
                    const std::size_t point = s * block + j * np + ip;
                    const double weight = fraction * pairs.weight[s];
                    const double eq = equilibrium_rate[point];
                    const double vis = shear_rate[point];
                    const double bulk_vis = bulk_rate[point];
                    const double ratio =
                        std::abs(vis + bulk_vis) / (eq + 1e-20);
                    const double scale = 1. / std::max(1., ratio);
                    yields[Equilibrium] += weight * eq;
                    yields[Shear] += weight * (eq + vis);
                    yields[Bulk] += weight * (eq + bulk_vis);
                    yields[Total] +=
                        weight * restricted_total_rate(eq, vis, bulk_vis);
                    yields[RestrictedShear] += weight * (eq + scale * vis);
                    yields[RestrictedBulk] += weight * (eq + scale * bulk_vis);
                }
                azimuth.add(destination, iy * np + ip, j, yields);
            }
        }
        first = last;
    }

    if (use_diagnostics) {
        tally.spectra.add(tally.cell_spectra);
        accumulateDifferentialSpectra(tally, temperature_bin, x_bin);
    }
}

void ThermalPhoton::accumulateDifferentialSpectra(
    Tally &tally, int temperature_bin, int x_bin) {
    const Moments &cell = tally.cell_spectra;
    DifferentialSpectra &temperature_tau = tally.temperature_tau;
    DifferentialSpectra &x_tau = tally.x_tau;
    for (int iy = 0; iy < nrapidity; ++iy) {
        const double y_weight = midrapidity_weights[iy];
        if (y_weight == 0.) continue;
        for (int ip = 0; ip < np; ++ip) {
            const auto point = iy * np + ip;
            const double integrated_weight = y_weight * p[ip] * p_weight[ip];
            if (temperature_bin >= 0) {
                auto &yields =
                    temperature_tau.pt_yields[temperature_bin * np + ip];
                for (std::size_t component = 0; component < yields.size();
                     ++component) {
                    yields[component] +=
                        y_weight * cell.at(point, 0)[component].cosine;
                }
            }
            for (int n = 0; n < norder; ++n) {
                const auto &moment = cell.at(point, n);
                for (std::size_t component = 0; component < 4; ++component) {
                    if (temperature_bin >= 0) {
                        temperature_tau.moments
                            .at(temperature_bin, n)[component]
                            .add(moment[component], integrated_weight);
                    }
                    if (x_bin >= 0) {
                        x_tau.moments.at(x_bin, n)[component].add(
                            moment[component], integrated_weight);
                    }
                }
            }
        }
    }
}

namespace {
const std::array<const char *, ThermalPhoton::ComponentCount> photon_labels {{
    "eq",
    "vis",
    "bulkvis",
    "tot",
    "vis_deltaf_restricted",
    "bulkvis_deltaf_restricted",
}};
}  // namespace

void ThermalPhoton::outputSpectrum(
    const string &prefix, const string &label, const Moments &source,
    Component component, bool total_output) const {
    ofstream spectrum(prefix + label + ".dat");
    ofstream integrated(prefix + label + "_inte.dat");
    spectrum << scientific << setprecision(6);
    integrated << scientific << setprecision(6);

    // Individual channels also report phi-integrated results at each
    // momentum rapidity. The total file retains its midrapidity convention.
    constexpr double epsilon = 1e-15;
    if (!total_output) {
        ofstream differential(prefix + label + "_ypTdiff.dat");
        differential << scientific << setprecision(6);
        for (int iy = 0; iy < nrapidity; ++iy) {
            for (int ip = 0; ip < np; ++ip) {
                const auto bin = iy * np + ip;
                const double yield = source.at(bin, 0)[component].cosine;
                differential << setw(16) << y[iy] << "  " << p[ip] << "  "
                             << yield;
                for (int n = 1; n < norder; ++n) {
                    const auto vn = source.at(bin, n)[component].normalized(
                        yield + epsilon);
                    differential << "  " << vn.cosine << "  " << vn.sine;
                }
                differential << '\n';
            }
        }
    }

    const double offset = total_output ? 0. : epsilon;
    std::vector<FourierMoment> pt_moments(norder);
    std::vector<FourierMoment> integrated_moments(norder);
    for (int ip = 0; ip < np; ++ip) {
        std::fill(pt_moments.begin(), pt_moments.end(), FourierMoment {});
        for (int iy = 0; iy < nrapidity; ++iy) {
            const double weight = midrapidity_weights[iy];
            if (weight == 0.) continue;
            for (int n = 0; n < norder; ++n) {
                pt_moments[n].add(
                    source.at(iy * np + ip, n)[component], weight);
            }
        }
        for (int n = 0; n < norder; ++n) {
            integrated_moments[n].add(pt_moments[n], p[ip] * p_weight[ip]);
        }
        spectrum << setw(16) << p[ip] << "  "
                 << pt_moments[0].cosine / (2. * M_PI);
        for (int n = 1; n < norder; ++n) {
            const auto vn =
                pt_moments[n].normalized(pt_moments[0].cosine + offset);
            spectrum << "  " << vn.cosine << "  " << vn.sine;
            if (total_output)
                spectrum << "  " << std::hypot(vn.cosine, vn.sine);
        }
        spectrum << '\n';
    }

    for (int n = 0; n < norder; ++n) {
        const auto moment = n == 0 ? integrated_moments[0]
                                   : integrated_moments[n].normalized(
                                         integrated_moments[0].cosine + offset);
        integrated << setw(16) << n << "  " << moment.cosine << "  "
                   << moment.sine;
        if (total_output)
            integrated << "  " << std::hypot(moment.cosine, moment.sine);
        integrated << '\n';
    }
}

void ThermalPhoton::outputDifferentialSpectra(
    const string &path, const string &suffix,
    const DifferentialSpectra &data) const {
    const string prefix = path + emissionProcess_name;
    const double bin_width = data.step * data.tau_step;
    for (std::size_t component = 0; component < 4; ++component) {
        const string label = photon_labels[component];
        ofstream yield(prefix + "_dNdy" + suffix + "_" + label + ".dat");
        for (int i = 0; i < data.count; ++i) {
            for (int j = 0; j < data.tau_count; ++j) {
                const auto bin = i * data.tau_count + j;
                yield << data.moments.at(bin, 0)[component].cosine / bin_width
                      << "    ";
            }
            yield << '\n';
        }

        for (int n = 1; n < norder; ++n) {
            const string harmonic = prefix + "_v_" + std::to_string(n);
            ofstream cosine(harmonic + "_cos_" + suffix + "_" + label + ".dat");
            ofstream sine(harmonic + "_sin_" + suffix + "_" + label + ".dat");
            for (int i = 0; i < data.count; ++i) {
                for (int j = 0; j < data.tau_count; ++j) {
                    const auto bin = i * data.tau_count + j;
                    const auto vn =
                        data.moments.at(bin, n)[component].normalized(
                            data.moments.at(bin, 0)[component].cosine + 1e-15);
                    // Retain the historical bin-width factors in these files.
                    cosine << vn.cosine / bin_width << "    ";
                    sine << vn.sine / bin_width << "    ";
                }
                cosine << '\n';
                sine << '\n';
            }
        }

        if (!data.pt_yields.empty()) {
            ofstream pt(prefix + "_Sp" + suffix + "_" + label + ".dat");
            pt << scientific << setprecision(8);
            for (int i = 0; i < data.count; ++i) {
                for (int j = 0; j < data.tau_count; ++j) {
                    pt << setw(18) << data.low + i * data.step << "   "
                       << data.tau_low + j * data.tau_step;
                    const auto bin = i * data.tau_count + j;
                    for (int ip = 0; ip < np; ++ip) {
                        pt << "   " << data.pt_yields[bin * np + ip][component];
                    }
                    pt << '\n';
                }
            }
        }
    }
}

void ThermalPhoton::outputPhoton_SpvnpT_shell(const string &path) const {
    const string prefix = path + emissionProcess_name + "_Spvn_";
    for (int component = 0; component < ComponentCount; ++component) {
        outputSpectrum(
            prefix, photon_labels[component], tallies_[0].spectra,
            static_cast<Component>(component), false);
    }
    const Tally &merged = tallies_[0];
    if (merged.temperature_tau.count > 0) {
        outputDifferentialSpectra(path, "dTdtau", merged.temperature_tau);
    }
    if (merged.x_tau.count > 0) {
        outputDifferentialSpectra(path, "dxperpdtau", merged.x_tau);
    }
}

void ThermalPhoton::outputTotalSpectrum(
    const string &path, const Moments &total) const {
    outputSpectrum(path + "photon_total_", "eq_Spvn", total, Equilibrium, true);
    outputSpectrum(path + "photon_total_", "Spvn", total, Total, true);
}

void ThermalPhoton::interpolation2D_bilinear(
    double varX, vector<double> &varY, double **Table2D_ptr,
    vector<double> &results) {
    const int Y_length = varY.size();
    double varX_min = EmissionrateTb_Xmin;
    double varY_min = EmissionrateTb_Ymin;
    double dX = EmissionrateTb_dX;
    double dY = EmissionrateTb_dY;
    int tb_sizeX = EmissionrateTb_sizeX;
    int tb_sizeY = EmissionrateTb_sizeY;

    double dXdYinverse = 1 / (dX * dY);
    double dYinverse = 1 / dY;

    int idx_Y;
    double f00, f10, f01, f11;
    double ddy;
    double dYhigh;

    int idx_X;
    double ddx;
    double dXhigh;
    idx_X = static_cast<int>(std::floor((varX - varX_min) / dX));
    if (idx_X < 0 || idx_X > tb_sizeX - 2) {
        // outside the table in T: keep the index in range and linearly
        // extrapolate from the edge interval
        if (!bWarnedTOutOfRange_.exchange(true)) {
            cout << "[ThermalPhoton::interpolation2D_bilinear] Warning: "
                 << emissionProcess_name << ": T = " << varX
                 << " GeV is outside the rate table range [" << varX_min << ", "
                 << varX_min + (tb_sizeX - 1) * dX
                 << "] GeV; extrapolating. (Further warnings suppressed.)"
                 << endl;
        }
        idx_X = std::max(0, std::min(idx_X, tb_sizeX - 2));
    }
    ddx = (varX - (varX_min + idx_X * dX));
    dXhigh = (dX - ddx) * dXdYinverse;
    ddx = ddx * dXdYinverse;

    for (int ii = 0; ii < Y_length; ii++) {
        idx_Y = static_cast<int>((varY[ii] - varY_min) * dYinverse);

        // if it is out the table, doing linear extrapolation
        // if (idx_X<0 || idx_X>=tb_sizeX-1) {
        //     if (Iwarning == 1) {
        //         cout << "interpolation2D_bilinear: varX out of bounds!"
        //              << endl;
        //         cout << "varX= " << varX << "idx_X= " << idx_X <<endl;
        //     }
        //     if (idx_X < 0)
        //         idx_X = 0;
        //     if (idx_X >= tb_sizeX-1)
        //         idx_X = tb_sizeX - 1;
        // }

        // if (Iwarning == 1) {
        //     cout << "interpolation2D_bilinear: varY out of bounds!" << endl;
        //     cout << "varY= " << varY << "idx_Y= "<< idx_Y << endl;
        // }
        if (idx_Y < 0) idx_Y = 0;
        if (idx_Y >= tb_sizeY - 1) idx_Y = tb_sizeY - 2;

        ddy = varY[ii] - EmissionrateTb_Yidxptr[idx_Y];
        dYhigh = dY - ddy;

        f00 = Table2D_ptr[idx_X][idx_Y];
        f10 = Table2D_ptr[idx_X + 1][idx_Y];
        f01 = Table2D_ptr[idx_X][idx_Y + 1];
        f11 = Table2D_ptr[idx_X + 1][idx_Y + 1];

        results[ii] =
            (((f00 * dYhigh + f01 * ddy) * dXhigh
              + (f10 * dYhigh + f11 * ddy) * ddx));
    }
}

void ThermalPhoton::update_rates_with_polyakov_suppression() {
    // for analytic rates, the suppression is applied when the rates are
    // evaluated (see getPhotonemissionRate)
    bPolyakovSuppression_ = true;
    if (bRateTable_) {
        for (int i = 0; i < EmissionrateTb_sizeX; i++) {
            double T_local = EmissionrateTb_Xmin + i * EmissionrateTb_dX;
            const double log_suppression =
                log(get_polyakov_suppression_factor(T_local) + 1e-30);
            for (int j = 0; j < EmissionrateTb_sizeY; j++) {
                Emission_eqrateTb_ptr[i][j] += log_suppression;
            }
        }
    }
}

double ThermalPhoton::get_polyakov_suppression_factor(double T_in_GeV) {
    const double a = 1.49201e-9;
    const double b = -7.48088e-7;
    const double c = -0.000480142;
    const double d = 0.420208;
    // Continue at the fit's plateau once the color shift reaches its minimum.
    // Extending the polynomial beyond that point reverses the physical trend.
    static const double turnover_MeV =
        (-b + std::sqrt(b * b - 3. * a * c)) / (3. * a);
    const double T_in_MeV = std::min(T_in_GeV * 1e3, turnover_MeV);
    double Qratio =
        a * pow(T_in_MeV, 3) + b * T_in_MeV * T_in_MeV + c * T_in_MeV + d;
    double f_suppression = 10. / 3. * Qratio * Qratio - 4 * Qratio + 1;
    // the fit turns negative below T ~ 119 MeV, outside its validity
    return (std::max(0., f_suppression));
}

/////////////////////////////////////////////////////////////////////////
//  To do in the future:
//      change the integration routines into gaussian integration
/////////////////////////////////////////////////////////////////////////

#include "ThermalDilepton.h"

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
#include "data_struct.h"
#include "gauss_quadrature.h"

using namespace std;

using PhysConsts::MElectron;
using PhysConsts::MMuon;

ThermalDilepton::ThermalDilepton(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess) {
    paraRdr = paraRdr_in;
    emissionProcess_name = emissionProcess;

    dileptonType_ = paraRdr->getVal("dileptonType", 0);
    ml_ = MElectron;
    if (dileptonType_ == 1) {
        ml_ = MMuon;
    }
    mlsq_ = ml_ * ml_;

    np = paraRdr->getVal("np");
    nphi = paraRdr->getVal("nphi");
    nrapidity = 4;
    nMInv_ = paraRdr->getVal("nMInv");
    norder_ = paraRdr->getVal("norder");
    rate_path_ = paraRdr->getRatePath();

    alphaS_ = paraRdr->getVal("alpha_s");

    bRateTable_ = false;
    bShearVisCorr_ = false;
    bBulkVisCorr_ = false;

    // initial variables for photon spectra
    double p_i = paraRdr->getVal("photon_q_i");
    double p_f = paraRdr->getVal("photon_q_f");
    double y_i = paraRdr->getVal("dilepton_y_i");
    double y_f = paraRdr->getVal("dilepton_y_f");
    dy = (y_f - y_i) / nrapidity;
    double m_i = paraRdr->getVal("dilepton_mass_i");
    double m_f = paraRdr->getVal("dilepton_mass_f");

    transverse_momentum_quadrature(np, p_i, p_f, p, p_weight);
    azimuth.reset(nphi, norder_);

    y.resize(nrapidity, 0);
    theta.resize(nrapidity, 0);
    for (int i = 0; i < nrapidity; i++) {
        y[i] = y_i + (i + 0.5) * dy;
        theta[i] = acos(tanh(y[i]));  // rapidity's corresponding polar angle
    }

    if (nMInv_ > 1) {
        dMInv_ = (m_f - m_i) / (nMInv_ - 1 + 1e-100);
    } else {
        dMInv_ = 1.0;
    }
    MInv_.resize(nMInv_, 0);
    for (int i = 0; i < nMInv_; i++) {
        MInv_[i] = m_i + i * dMInv_;
    }

    spectra_.resize(1);
    spectra_[0].resize(static_cast<std::size_t>(nMInv_) * np, norder_);
}

ThermalDilepton::~ThermalDilepton() = default;

void ThermalDilepton::setThreadCount(int n) {
    if (n < 1) {
        throw std::invalid_argument("The thread count must be positive.");
    }
    auto empty = spectra_[0];
    empty.clear();
    spectra_.resize(n, empty);
}

void ThermalDilepton::mergeThreadSpectra() {
    for (std::size_t slot = 1; slot < spectra_.size(); ++slot) {
        spectra_[0].add(spectra_[slot]);
        spectra_[slot].clear();
    }
}

bool ThermalDilepton::rho_LO_small_k(
    double o, double k, double mu, double &rT, double &rL) {
    if (k > 1e-2 || o <= k) return false;

    // The arguments are in units of T. Expand the time-like Born result
    // through (k/T)^2 to avoid subtracting nearly equal Fermi integrals.
    const double f_plus = 1. / (1. + std::exp(0.5 * o + mu));
    const double f_minus = 1. / (1. + std::exp(0.5 * o - mu));
    const double blocking = 1. - f_plus - f_minus;
    const double curvature = f_plus * (1. - f_plus) * (1. - 2. * f_plus)
                             + f_minus * (1. - f_minus) * (1. - 2. * f_minus);
    const double correction = k * k * curvature;
    const double prefactor = (o - k) * (o + k) / (4. * M_PI);
    rT = prefactor * (blocking - correction / 20.);
    rL = prefactor * (blocking - correction / 40.);
    return true;
}

void ThermalDilepton::getEmissionRate(
    vector<double> &Eq, const double T, const double muB,
    vector<double> &eqrate_ptr, vector<double> &eqrateT_ptr,
    vector<double> &eqrateL_ptr, const vector<double> *boltzmann) {
    // Each rapidity pair holds a block of [mass][phi][pT] points.
    int npoints = np * nphi;
    if (!bRateTable_) {
        for (unsigned int i = 0; i < Eq.size(); i++) {
            int iM = static_cast<int>(i / npoints) % nMInv_;
            double MInv = MInv_[iM];
            double k = sqrt(std::max(0., (Eq[i] - MInv) * (Eq[i] + MInv)));
            double rateTot, rateT, rateL;
            analyticRates(Eq[i], k, muB, T, ml_, rateTot, rateT, rateL);
            eqrate_ptr[i] = rateTot;
            eqrateT_ptr[i] = rateT;
            eqrateL_ptr[i] = rateL;
        }
        NetBaryonCorrection(T, muB, Eq, eqrate_ptr);
    } else {
        getRatesFromTable(
            Eq, boltzmann, T, muB, eqrate_ptr, eqrateT_ptr, eqrateL_ptr);
    }
}

void ThermalDilepton::getRatesFromTable(
    const vector<double> &Eq, const vector<double> * /*boltzmann*/,
    const double T, const double muB, vector<double> &eqrate_ptr,
    vector<double> &eqrateT_ptr, vector<double> &eqrateL_ptr) {
    const int npoints = np * nphi;
    for (unsigned int i = 0; i < Eq.size(); i++) {
        int iM = static_cast<int>(i / npoints) % nMInv_;
        double MInv = MInv_[iM];
        double k = sqrt(std::max(0., (Eq[i] - MInv) * (Eq[i] + MInv)));
        double rateTot, rateT, rateL;
        getRateFromTable(
            Eq[i], k, MInv, alphaS_, muB, T, mlsq_, rateTot, rateT, rateL);
        eqrate_ptr[i] = rateTot;
        eqrateT_ptr[i] = rateT;
        eqrateL_ptr[i] = rateL;
    }
}

void ThermalDilepton::accumulateCell(
    vector<double> &energy, double temperature, double muB,
    const RapidityPairs &pairs, double fraction, CellRateBuffer &rates,
    int slot, const vector<double> *boltzmann) {
    const auto mass_stride = static_cast<std::size_t>(nphi) * np;
    const auto block = mass_stride * nMInv_;
    if (energy.size() != pairs.size() * block) {
        throw std::invalid_argument(
            "Dilepton rate grid and cell volumes disagree.");
    }

    auto &total_rate = rates[Unpolarized];
    auto &transverse_rate = rates[Transverse];
    auto &longitudinal_rate = rates[Longitudinal];
    total_rate.resize(energy.size());
    transverse_rate.resize(energy.size());
    longitudinal_rate.resize(energy.size());
    getEmissionRate(
        energy, temperature, muB, total_rate, transverse_rate,
        longitudinal_rate, boltzmann);

    // The rapidity bins are integrated, so every pair adds to the same bin.
    // The azimuthal nodes of each (mass, pT) bin are added together.
    std::vector<std::array<double, PolarizationCount>> yields(nphi);
    for (int im = 0; im < nMInv_; ++im) {
        for (int ip = 0; ip < np; ++ip) {
            for (int j = 0; j < nphi; ++j) {
                yields[j] = {};
                const std::size_t point = im * mass_stride + j * np + ip;
                for (std::size_t s = 0; s < pairs.size(); ++s) {
                    const double weight = fraction * pairs.weight[s] * dy;
                    const auto index = point + s * block;
                    yields[j][Unpolarized] += weight * total_rate[index];
                    yields[j][Transverse] += weight * transverse_rate[index];
                    yields[j][Longitudinal] +=
                        weight * longitudinal_rate[index];
                }
            }
            azimuth.addNodes(spectra_[slot], im * np + ip, yields.data());
        }
    }
}

void ThermalDilepton::outputSpectrum(
    const string &path, const string &label, Polarization polarization) const {
    const string prefix = path + emissionProcess_name + "_Spvn_" + label;
    ofstream differential(prefix + "_MInvpTdiff.dat");
    ofstream integrated(prefix + "_MInv.dat");
    differential << scientific << setprecision(6);
    integrated << scientific << setprecision(6);
    constexpr double epsilon = 1e-15;
    const auto &spectra = spectra_[0];

    std::vector<FourierMoment> mass_moments(norder_);
    for (int im = 0; im < nMInv_; ++im) {
        std::fill(mass_moments.begin(), mass_moments.end(), FourierMoment {});
        for (int ip = 0; ip < np; ++ip) {
            const auto bin = im * np + ip;
            const double yield = spectra.at(bin, 0)[polarization].cosine;
            differential << setw(16) << MInv_[im] << "  " << p[ip] << "  "
                         << yield / (2. * M_PI);
            const double weight = p[ip] * p_weight[ip];
            for (int n = 0; n < norder_; ++n) {
                const auto &moment = spectra.at(bin, n)[polarization];
                mass_moments[n].add(moment, weight);
                if (n > 0) {
                    const auto vn = moment.normalized(yield + epsilon);
                    differential << "  " << vn.cosine << "  " << vn.sine;
                }
            }
            differential << '\n';
        }
        integrated << setw(16) << MInv_[im] << "  " << mass_moments[0].cosine;
        for (int n = 1; n < norder_; ++n) {
            const auto vn =
                mass_moments[n].normalized(mass_moments[0].cosine + epsilon);
            integrated << "  " << vn.cosine << "  " << vn.sine;
        }
        integrated << '\n';
    }
}

void ThermalDilepton::outputPhoton_SpvnpT_shell(const string &path) const {
    outputSpectrum(path, "eq", Unpolarized);
    outputSpectrum(path, "eqT", Transverse);
    outputSpectrum(path, "eqL", Longitudinal);
}

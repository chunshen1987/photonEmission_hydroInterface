// Copyright 2016 Chun Shen
#include "PhotonEmission.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Arsenal.h"
#include "DileptonQGPLO.h"
#include "DileptonQGPNLO.h"
#include "HadronGasPiRhoOmega.h"
#include "HadronGasPipiBremsstrahlung.h"
#include "HadronGasRhoSpectralFunction.h"
#include "Hydroinfo_h5.h"
#include "ParameterReader.h"
#include "QGP2to2Total.h"
#include "QGPAMYCollinear.h"
#include "ThermalPhoton.h"
#include "ThreadSupport.h"
#include "tensor_trans.h"

using namespace std;
using TENSORTRANSFORM::getTransverseflow_u_mu_low;

namespace {
double mode12_qgp_bulk_input(double bulk_over_enthalpy, double cs2) {
    if (bulk_over_enthalpy == 0.) return 0.;
    const double conformality = 1. / 3. - cs2;
    // The QGP normalization is singular at c_s^2 = 1/3. Such a cell gets no
    // bulk viscous correction.
    if (std::abs(conformality) <= std::numeric_limits<float>::epsilon()) {
        return 0.;
    }
    // Follow the sign convention of the bundled QGP table and legacy reader.
    return bulk_over_enthalpy / (15. * conformality);
}

double mode12_hadronic_bulk_input(double bulk_over_enthalpy, double enthalpy) {
    // MUSIC supplies e + P in GeV/fm^3. The hadronic tables use Pi in fm^-4.
    return bulk_over_enthalpy * enthalpy / PhysConsts::hbarC;
}
}  // namespace

PhotonEmission::PhotonEmission(std::shared_ptr<ParameterReader> paraRdr_in) {
    paraRdr = paraRdr_in;
    output_path = "results/";

    hydro_mode = static_cast<HydroReadMode>(
        static_cast<int>(paraRdr->getVal("hydro_flag")));
    include_viscosity = paraRdr->getVal("HydroinfoVisflag", 1) == 1;
    turn_off_transverse_flow = paraRdr->getVal("turn_off_transverse_flow");
    turn_on_muB_ = static_cast<int>(paraRdr->getVal("turn_on_muB", 1));

    neta = paraRdr->getVal("neta");
    np = paraRdr->getVal("np");
    nphi = paraRdr->getVal("nphi");
    nrapidity = paraRdr->getVal("nrapidity");
    nMInv_ = paraRdr->getVal("nMInv");
    dilepton_enabled_ = paraRdr->getVal("turn_on_dilepton", 1) == 1;
    dilepton_rate_order_ =
        static_cast<int>(paraRdr->getVal("dilepton_rate_order", 1));
    if (dilepton_rate_order_ != 0 && dilepton_rate_order_ != 1) {
        throw std::invalid_argument(
            "dilepton_rate_order must be 0 (LO) or 1 (NLO).");
    }
    delta_y_max_ = paraRdr->getVal("delta_y_max", 3.);

    set_hydroGridinfo();
    print_hydroGridinfo();

    // read the photon emission rate tables
    InitializePhotonEmissionRateTables();

    dilepton_nRapidity_ = dilepton_ ? dilepton_->get_nRapidity() : 0;
    if (!dilepton_) nMInv_ = 0;

    // Each thread of the cell loops gets its own scratch and accumulators.
    thread_count_ = std::max(1, ThreadSupport::maxThreads());
    workspaces_.assign(thread_count_, CellWorkspace {});
    for (auto *channel : qgp_channels) channel->setThreadCount(thread_count_);
    for (auto *channel : hadron_channels) {
        channel->setThreadCount(thread_count_);
    }
    for (auto *channel : individual_hadrons) {
        channel->setThreadCount(thread_count_);
    }
    if (dilepton_) dilepton_->setThreadCount(thread_count_);
    prepareMusicCells();
    cout << "Threads for the fluid-cell loops: " << thread_count_ << endl;
}

void PhotonEmission::resizeWorkspace(
    CellWorkspace &workspace, std::size_t photon_pairs,
    std::size_t dilepton_pairs) const {
    // The rate routines work on whole buffers, so size them exactly. The
    // capacity is kept between cells.
    const auto photon_length = photon_pairs * np * nphi;
    const auto dilepton_length = dilepton_pairs * np * nphi * nMInv_;
    workspace.energy.resize(photon_length);
    workspace.shear.resize(photon_length);
    workspace.hadron_bulk.resize(photon_length);
    workspace.qgp_bulk.resize(photon_length);
    workspace.dilepton_energy.resize(dilepton_length);
    workspace.dilepton_boltzmann.resize(dilepton_length);
    workspace.boltzmann_longitudinal.resize(np);
    workspace.boltzmann_transverse.resize(static_cast<std::size_t>(nphi) * np);
}

void PhotonEmission::fillDileptonBoltzmann(
    CellWorkspace &workspace, const RapidityPairs &dilepton_pairs,
    double temperature) const {
    // The rest-frame energy E = u_mu p^mu splits into a longitudinal part
    // that depends on the pair, mass and pT and a transverse part that
    // depends on phi and pT, so exp(-E/T) is a product of two factors.
    // That takes nphi np + pairs nMInv np exponentials instead of one per
    // point. The product differs from exp(-E/T) in the last few bits. When
    // a factor could leave the normal range, the direct form is used.
    const double *u = workspace.flow_u_mu_low;
    std::vector<double> &transverse = workspace.boltzmann_transverse;
    std::vector<double> &longitudinal = workspace.boltzmann_longitudinal;
    for (int m = 0; m < nphi; m++) {
        for (int l = 0; l < np; l++) {
            const double energy = u[1] * music_pt[l] * music_cos_phi[m]
                                  + u[2] * music_pt[l] * music_sin_phi[m];
            transverse[m * np + l] = std::exp(-energy / temperature);
        }
    }
    constexpr double smallest = 1e-290;
    constexpr double largest = 1e290;
    const std::vector<double> &energies = workspace.dilepton_energy;
    std::vector<double> &boltzmann = workspace.dilepton_boltzmann;
    std::size_t index = 0;
    for (std::size_t s = 0; s < dilepton_pairs.size(); s++) {
        const double y = music_dilepton_y[dilepton_pairs.bin[s]]
                         - workspace.eta_nodes[dilepton_pairs.node[s]];
        const double cosh_y = std::cosh(y);
        const double sinh_y = std::sinh(y);
        for (int im = 0; im < nMInv_; im++) {
            for (int l = 0; l < np; l++) {
                const double mT = std::sqrt(
                    music_pt[l] * music_pt[l]
                    + music_mass[im] * music_mass[im]);
                const double energy = u[0] * mT * cosh_y + u[3] * mT * sinh_y;
                longitudinal[l] = std::exp(-energy / temperature);
            }
            for (int m = 0; m < nphi; m++) {
                for (int l = 0; l < np; l++, index++) {
                    const double a = longitudinal[l];
                    const double b = transverse[m * np + l];
                    boltzmann[index] =
                        (a >= smallest && b <= largest)
                            ? a * b
                            : std::exp(-energies[index] / temperature);
                }
            }
        }
    }
}

int PhotonEmission::threadSlot() const {
    const int slot = ThreadSupport::threadId();
    if (slot >= thread_count_) {
        throw std::out_of_range(
            "PhotonEmission: more threads add cells than were available "
            "when it was constructed.");
    }
    return slot;
}

void PhotonEmission::mergeThreadResults() {
    for (auto *channel : qgp_channels) channel->mergeThreadSpectra();
    for (auto *channel : hadron_channels) channel->mergeThreadSpectra();
    for (auto *channel : individual_hadrons) channel->mergeThreadSpectra();
    if (dilepton_) dilepton_->mergeThreadSpectra();
}

void PhotonEmission::set_hydroGridinfo() {
    gridX0 = paraRdr->getVal("Xmin");
    gridY0 = paraRdr->getVal("Ymin");
    gridDx = paraRdr->getVal("dx");
    gridDy = paraRdr->getVal("dy");
    gridTau0 = paraRdr->getVal("tau_start");
    gridTauf = paraRdr->getVal("tau_end");
    gridDtau = paraRdr->getVal("dTau");

    gridNx = 2 * fabs(gridX0) / gridDx + 1;
    gridNy = 2 * fabs(gridY0) / gridDy + 1;

    T_dec = paraRdr->getVal("T_dec");
    T_sw_low = paraRdr->getVal("T_sw_low");
    // by default, switch sharply from QGP to HG rates at T_sw_low
    T_sw_high = T_sw_low;
    if (paraRdr->exist("T_sw_high")) {
        T_sw_high = paraRdr->getVal("T_sw_high");
    }
    // the hadronic rates are only reliable below T_sw_high_max, and the QGP
    // rates (incl. the Polyakov suppression) only above T_sw_low_min
    const double T_sw_low_min = 0.140;   // GeV
    const double T_sw_high_max = 0.180;  // GeV
    if (T_sw_low < T_sw_low_min || T_sw_high > T_sw_high_max
        || T_sw_low > T_sw_high) {
        cout << "PhotonEmission: invalid switching temperatures T_sw_low = "
             << T_sw_low << " GeV, T_sw_high = " << T_sw_high << " GeV. "
             << "Require " << T_sw_low_min
             << " <= T_sw_low <= T_sw_high <= " << T_sw_high_max << " GeV."
             << endl;
        exit(1);
    }
    T_cuthigh = paraRdr->getVal("T_cuthigh");
    T_cutlow = paraRdr->getVal("T_cutlow");
    calHGIdFlag = paraRdr->getVal("CalHGIdFlag");
}

void PhotonEmission::print_hydroGridinfo() {
    cout << "----------------------------------------" << endl;
    cout << "-- Parameters list for photon emission:" << endl;
    cout << "----------------------------------------" << endl;
    cout << "tau_start =" << paraRdr->getVal("tau_start") << " fm/c." << endl;
    cout << "tau_end =" << paraRdr->getVal("tau_end") << " fm/c." << endl;
    cout << "dTau = " << gridDtau << " fm/c" << endl;
    cout << "X_min = " << gridX0 << " fm/c" << endl;
    cout << "dx = " << gridDx << " fm/c" << endl;
    cout << "Y_min = " << gridY0 << " fm/c" << endl;
    cout << "dy = " << gridDy << " fm/c" << endl;
    cout << endl;

    cout << "T_dec = " << T_dec << " GeV." << endl;
    cout << "T_sw = " << T_sw_low << " to " << T_sw_high << " GeV." << endl;
    cout << endl;

    cout << "Photon momentum: " << paraRdr->getVal("photon_q_i") << " to "
         << paraRdr->getVal("photon_q_f") << " GeV, "
         << "n_q =" << np
         << (paraRdr->getVal("photon_q_i") > 0. ? " (Gauss-Legendre in ln q)"
                                                : " (Gauss-Legendre in q)")
         << endl;
    cout << "Photon momentum azimuth: [0, 2 pi), n_phi=" << nphi
         << " (uniform nodes), harmonics n < " << paraRdr->getVal("norder")
         << endl;
    cout << "Photon momentum rapidity: " << paraRdr->getVal("photon_y_i")
         << " to " << paraRdr->getVal("photon_y_f") << ", n_y =" << nrapidity
         << endl;
    cout << "QGP photon and dilepton rates: alpha_s = "
         << paraRdr->getVal("alpha_s")
         << " (tabulated QGP 2->2 photon rates rescaled from g_s = 2)" << endl;
    cout << "Dilepton emission: ";
    if (dilepton_enabled_) {
        cout << (dilepton_rate_order_ == 0 ? "LO" : "NLO") << " QGP rate, "
             << "n_M = " << nMInv_ << endl;
    } else {
        cout << "off" << endl;
    }
    cout << "Rapidity cut |y - Y_cell|: ";
    if (delta_y_max_ > 0.) {
        cout << "<= " << delta_y_max_ << endl;
    } else {
        cout << "off" << endl;
    }
    cout << "Calculate individual channels in Hadron Resonance Gas phase: ";
    if (calHGIdFlag == 0) {
        cout << " No! " << endl;
    } else {
        cout << " Yes!" << endl;
    }

    cout << "******************************************" << endl;
}

void PhotonEmission::InitializePhotonEmissionRateTables() {
    double photonrate_tb_Emin = paraRdr->getVal("PhotonemRatetableInfo_Emin");
    double photonrate_tb_Tmin = paraRdr->getVal("PhotonemRatetableInfo_Tmin");
    double photonrate_tb_dE = paraRdr->getVal("PhotonemRatetableInfo_dE");
    double photonrate_tb_dT = paraRdr->getVal("PhotonemRatetableInfo_dT");

    photon_QGP_2_to_2 = std::unique_ptr<ThermalPhoton>(
        new QGP2to2Total(paraRdr, "QGP_2to2_total"));
    photon_QGP_2_to_2->setupEmissionrateFromFile(
        photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
        photonrate_tb_dE, true, true);
    photon_QGP_collinear = std::unique_ptr<ThermalPhoton>(
        new QGPAMYCollinear(paraRdr, "QGP_AMYcollinear"));
    if (paraRdr->getVal("enable_polyakov_suppression") == 1) {
        photon_QGP_2_to_2->update_rates_with_polyakov_suppression();
        photon_QGP_collinear->update_rates_with_polyakov_suppression();
    }

    if (dilepton_enabled_ && dilepton_rate_order_ == 0) {
        dilepton_ = std::unique_ptr<ThermalDilepton>(
            new DileptonQGPLO(paraRdr, "Dilepton_QGPLO"));
    } else if (dilepton_enabled_) {
        dilepton_ = std::unique_ptr<ThermalDilepton>(
            new DileptonQGPNLO(paraRdr, "Dilepton_QGPNLO"));
    }

    photon_HG_meson = std::unique_ptr<ThermalPhoton>(
        new ThermalPhoton(paraRdr, "HG_2to2_meson_total"));
    photon_HG_meson->setupEmissionrateFromFile(
        photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
        photonrate_tb_dE, true, true);
    photon_HG_rho_spectralfun = std::unique_ptr<ThermalPhoton>(
        new HadronGasRhoSpectralFunction(paraRdr, "HG_rho_spectralfun"));
    photon_HG_pipiBremsstrahlung = std::unique_ptr<ThermalPhoton>(
        new HadronGasPipiBremsstrahlung(paraRdr, "HG_pipi_bremsstrahlung"));
    photon_HG_omega = std::unique_ptr<ThermalPhoton>(
        new HadronGasPiRhoOmega(paraRdr, "HG_omega"));
    photon_HG_omega->setupEmissionrateFromParametrization(
        photonrate_tb_Tmin, photonrate_tb_dT, 76, photonrate_tb_Emin,
        photonrate_tb_dE, 81);

    if (calHGIdFlag == 1) {
        photon_pirho = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_rho_to_pion_gamma", false));
        photon_pirho->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_KstarK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "K_Kstar_to_pion_gamma", false));
        photon_KstarK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_piK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_K_to_Kstar_gamma", false));
        photon_piK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_piKstar = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_Kstar_to_K_gamma", false));
        photon_piKstar->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_pipi = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_pion_to_rho_gamma", false));
        photon_pipi->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_rhoK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "rho_K_to_K_gamma", false));
        photon_rhoK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_rho = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "rho_to_pion_pion_gamma", false));
        photon_rho->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_pirho_omegat = std::unique_ptr<ThermalPhoton>(new ThermalPhoton(
            paraRdr, "pion_rho_to_omega_to_pion_gamma", false));
        photon_pirho_omegat->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
    }

    qgp_channels = {photon_QGP_2_to_2.get(), photon_QGP_collinear.get()};
    hadron_channels = {
        photon_HG_meson.get(), photon_HG_omega.get(),
        photon_HG_rho_spectralfun.get(), photon_HG_pipiBremsstrahlung.get()};
    individual_hadrons.clear();
    if (calHGIdFlag == 1) {
        individual_hadrons = {photon_pirho.get(), photon_KstarK.get(),
                              photon_piK.get(),   photon_piKstar.get(),
                              photon_pipi.get(),  photon_rhoK.get(),
                              photon_rho.get(),   photon_pirho_omegat.get()};
    }
}

void PhotonEmission::calPhotonemission(
    void *hydroinfo_ptr_in, double *eta_ptr, double *etaweight_ptr) {
    // compute thermal EM emission from a boost-invariant 2+1D medium
    HydroinfoH5 *hydroinfo_h5_ptr = nullptr;
    Hydroinfo_MUSIC *hydroinfo_MUSIC_ptr = nullptr;
    if (hydro_mode == HydroReadMode::Hdf5) {
        hydroinfo_h5_ptr = reinterpret_cast<HydroinfoH5 *>(hydroinfo_ptr_in);
    } else if (hydro_mode == HydroReadMode::Music) {
        hydroinfo_MUSIC_ptr =
            reinterpret_cast<Hydroinfo_MUSIC *>(hydroinfo_ptr_in);
        // Build the lookup index before the threads query the medium.
        hydroinfo_MUSIC_ptr->prepareInterpolation();
    }

    // photon momentum in the lab frame
    const std::vector<double> &p_q = music_pt;
    const std::vector<double> &y_q = music_y;
    const std::vector<double> &dilepton_y = music_dilepton_y;
    const std::vector<double> &sin_phiq = music_sin_phi;
    const std::vector<double> &cos_phiq = music_cos_phi;
    const std::vector<double> &MInv = music_mass;

    // Keep the historical mirrored half-range for nonnegative eta_i.
    // A signed interval is integrated as supplied. Evaluate both halves
    // explicitly because shear terms odd in y - eta need to cancel.
    std::vector<double> eta(eta_ptr, eta_ptr + neta);
    std::vector<double> eta_weight(etaweight_ptr, etaweight_ptr + neta);
    if (paraRdr->getVal("eta_i") >= 0.) {
        for (int k = 0; k < neta; k++) {
            eta.push_back(-eta_ptr[k]);
            eta_weight.push_back(etaweight_ptr[k]);
        }
    }
    const int eta_count = static_cast<int>(eta.size());

    double tau_local = 1.;
    // The flow has no longitudinal component in the frame of each node, so
    // the flow rapidity of a cell is its spacetime rapidity eta. The pairs
    // are the same for all cells of a frame. Photon pairs are ordered by
    // momentum rapidity and dilepton pairs by eta, as the sums expect.
    RapidityPairs photon_pairs, dilepton_pairs;

    // main loop begins ...
    // loop over time frame
    const double hydro_tau_min = hydro_mode == HydroReadMode::Hdf5
                                     ? hydroinfo_h5_ptr->getHydrogridTau0()
                                     : hydroinfo_MUSIC_ptr->get_hydro_tau0();
    const double hydro_tau_max = hydro_mode == HydroReadMode::Hdf5
                                     ? hydroinfo_h5_ptr->getHydrogridTaumax()
                                     : hydroinfo_MUSIC_ptr->get_hydro_tau_max();
    // Preserve the sampling grid and allow for rounding in the hydro header.
    const double tau_tol = 1e-6;
    const int first_frame = std::max(
        0, static_cast<int>(
               std::ceil((hydro_tau_min - gridTau0 - tau_tol) / gridDtau)));
    const int last_frame = static_cast<int>(std::floor(
        (std::min(gridTauf, hydro_tau_max) - gridTau0 + tau_tol) / gridDtau));
    const int transverse_cells = gridNx * gridNy;
    for (int frameId = first_frame; frameId <= last_frame; frameId++) {
        tau_local = std::min(
            hydro_tau_max,
            std::max(hydro_tau_min, gridTau0 + frameId * gridDtau));

        // volume element: tau*dtau*dx*dy*deta
        // (the eta weights include the symmetry factor where applicable)
        const double volume_base = tau_local * gridDx * gridDy * gridDtau;
        photon_pairs.clear();
        for (int k = 0; k < nrapidity; k++) {
            for (int jj = 0; jj < eta_count; jj++) {
                if (keepsRapidityPair(y_q[k], eta[jj])) {
                    photon_pairs.add(k, jj, volume_base * eta_weight[jj]);
                }
            }
        }
        dilepton_pairs.clear();
        for (int jj = 0; jj < eta_count; jj++) {
            for (int k = 0; k < dilepton_nRapidity_; k++) {
                if (keepsRapidityPair(dilepton_y[k], eta[jj])) {
                    dilepton_pairs.add(k, jj, volume_base * eta_weight[jj]);
                }
            }
        }
        const bool frame_emits =
            photon_pairs.size() > 0 || dilepton_pairs.size() > 0;

        // Loop over the transverse plane. Each thread uses its own scratch
        // and accumulators; neighboring cells go to different threads to
        // balance the hot center against the cold edge.
#pragma omp parallel for schedule(static, 1) num_threads(thread_count_)
        for (int cell_id = 0; cell_id < transverse_cells; cell_id++) {
            const int i = cell_id / gridNy;
            const int j = cell_id % gridNy;
            const double x_local = gridX0 + i * gridDx;
            const double y_local = gridY0 + j * gridDy;

            fluidCell cell {};
            if (hydro_mode == HydroReadMode::Hdf5) {
                hydroinfo_h5_ptr->getHydroinfo(
                    tau_local, x_local, y_local, &cell);
            } else if (hydro_mode == HydroReadMode::Music) {
                // for boost-invariant calculations
                // only get medium at eta = 0
                hydroinfo_MUSIC_ptr->getHydroValues(
                    x_local, y_local, 0.0, tau_local, &cell);
            }
            const double temp_local = cell.temperature;

            if (!frame_emits || temp_local < T_dec || temp_local > T_cuthigh
                || temp_local < T_cutlow) {
                // fluid cell is out of interest
                continue;
            }

            const int slot = threadSlot();
            CellWorkspace &workspace = workspaces_[slot];
            resizeWorkspace(
                workspace, photon_pairs.size(), dilepton_pairs.size());

            const double e_local = cell.ed;
            const double p_local = cell.pressure;
            const double muB_local = turn_on_muB_ * cell.muB;

            double vx_local = 0.0;
            double vy_local = 0.0;
            const double vz_local = 0.0;  // boost-invariant medium
            if (turn_off_transverse_flow != 1) {
                vx_local = cell.vx;
                vy_local = cell.vy;
                // vz_local = cell.vz;  // IP-Glasma 2D has a nonzero vz
            }

            double pi_tensor_lab[4][4];
            for (int mu = 0; mu < 4; mu++) {
                for (int nu = 0; nu < 4; nu++) {
                    pi_tensor_lab[mu][nu] =
                        include_viscosity ? cell.pi[mu][nu] : 0.;
                }
            }
            const double bulk_input = include_viscosity ? cell.bulkPi : 0.;
            double hg_bulk = bulk_input;
            double qgp_bulk = bulk_input;
            if (hydro_mode == HydroReadMode::Music) {
                if (temp_local > T_sw_low) {
                    qgp_bulk = mode12_qgp_bulk_input(bulk_input, cell.cs2);
                }
                if (temp_local <= T_sw_high) {
                    hg_bulk = mode12_hadronic_bulk_input(
                        bulk_input, cell.bulkEnthalpy);
                }
            }
            std::fill(
                workspace.hadron_bulk.begin(), workspace.hadron_bulk.end(),
                hg_bulk);
            std::fill(
                workspace.qgp_bulk.begin(), workspace.qgp_bulk.end(), qgp_bulk);

            double flow_u_mu_low[4];
            getTransverseflow_u_mu_low(
                flow_u_mu_low, vx_local, vy_local, vz_local);
            std::copy(
                flow_u_mu_low, flow_u_mu_low + 4, workspace.flow_u_mu_low);
            workspace.eta_nodes = eta.data();

            double p_lab_local[4], p_lab_lowmu[4];
            int idx_Tb = 0;
            int idx_Tb_dilepton = 0;
            double prefactor_pimunu = 1. / (2. * (e_local + p_local));
            // photon momentum loops
            for (std::size_t s = 0; s < photon_pairs.size(); s++) {
                const int k = photon_pairs.bin[s];
                const double eta_local = eta[photon_pairs.node[s]];
                double cosh_y = cosh(y_q[k] - eta_local);
                double sinh_y = sinh(y_q[k] - eta_local);
                for (int m = 0; m < nphi; m++) {
                    for (int l = 0; l < np; l++) {
                        p_lab_local[0] = p_q[l] * cosh_y;
                        p_lab_local[1] = p_q[l] * cos_phiq[m];
                        p_lab_local[2] = p_q[l] * sin_phiq[m];
                        p_lab_local[3] = p_q[l] * sinh_y;
                        p_lab_lowmu[0] = p_lab_local[0];

                        for (int local_i = 1; local_i < 4; local_i++)
                            p_lab_lowmu[local_i] = -p_lab_local[local_i];

                        double Eq_localrest_temp = 0.0e0;
                        double pi_photon = 0.0e0;
                        for (int local_i = 0; local_i < 4; local_i++)
                            Eq_localrest_temp +=
                                (flow_u_mu_low[local_i] * p_lab_local[local_i]);

                        for (int local_i = 0; local_i < 4; local_i++) {
                            for (int local_j = 0; local_j < 4; local_j++) {
                                pi_photon +=
                                    (pi_tensor_lab[local_i][local_j]
                                     * p_lab_lowmu[local_i]
                                     * p_lab_lowmu[local_j]);
                            }
                        }

                        workspace.energy[idx_Tb] = Eq_localrest_temp;
                        workspace.shear[idx_Tb] = pi_photon * prefactor_pimunu;
                        idx_Tb++;
                    }
                }
            }

            // dilepton momentum loops
            for (std::size_t s = 0; s < dilepton_pairs.size(); s++) {
                const int k = dilepton_pairs.bin[s];
                const double eta_local = eta[dilepton_pairs.node[s]];
                for (int im = 0; im < nMInv_; im++) {
                    double cosh_y = cosh(dilepton_y[k] - eta_local);
                    double sinh_y = sinh(dilepton_y[k] - eta_local);
                    for (int m = 0; m < nphi; m++) {
                        for (int l = 0; l < np; l++) {
                            double mT =
                                sqrt(p_q[l] * p_q[l] + MInv[im] * MInv[im]);
                            p_lab_local[0] = mT * cosh_y;
                            p_lab_local[1] = p_q[l] * cos_phiq[m];
                            p_lab_local[2] = p_q[l] * sin_phiq[m];
                            p_lab_local[3] = mT * sinh_y;

                            double Eq_localrest_temp = 0.0e0;
                            for (int local_i = 0; local_i < 4; local_i++) {
                                Eq_localrest_temp +=
                                    (flow_u_mu_low[local_i]
                                     * p_lab_local[local_i]);
                            }

                            workspace.dilepton_energy[idx_Tb_dilepton] =
                                Eq_localrest_temp;
                            idx_Tb_dilepton++;
                        }
                    }
                }
            }

            accumulateCell(
                temp_local, muB_local, tau_local, x_local, photon_pairs,
                dilepton_pairs, workspace, slot);
        }
        cout << "frame " << frameId << " : ";
        cout << " tau = " << setw(4) << setprecision(3) << tau_local
             << " fm/c done!" << endl;
    }
    mergeThreadResults();
}

void PhotonEmission::calPhotonemission_3d(void *hydroinfo_ptr_in) {
    Hydroinfo_MUSIC *hydroinfo_MUSIC_ptr;
    hydroinfo_MUSIC_ptr = reinterpret_cast<Hydroinfo_MUSIC *>(hydroinfo_ptr_in);

    // get hydro grid information
    double tau0 = hydroinfo_MUSIC_ptr->get_hydro_tau0();
    double dtau = hydroinfo_MUSIC_ptr->get_hydro_dtau();
    double dx = hydroinfo_MUSIC_ptr->get_hydro_dx();
    double dy = hydroinfo_MUSIC_ptr->get_hydro_dy();
    double deta = hydroinfo_MUSIC_ptr->get_hydro_deta();
    const double x_min = hydroinfo_MUSIC_ptr->get_hydro_x_min();
    // Mode 12 stores the spacings of the output grid after subsampling.
    const double volume_base = dtau * dx * dy * deta;

    double tau_now = 0.0;

    // main loop begins ...
    // loop over all fluid cells, one run of equal proper time at a time
    const std::size_t number_of_cells =
        (hydroinfo_MUSIC_ptr->get_number_of_fluid_cells_3d());
    cout << "number of cells:" << number_of_cells << endl;
    std::size_t first = 0;
    fluidCell_3D_new cell;
    while (first < number_of_cells) {
        hydroinfo_MUSIC_ptr->get_hydro_cell_info_3d(first, cell);
        const int itau = cell.itau;
        std::size_t last = first + 1;
        while (last < number_of_cells) {
            hydroinfo_MUSIC_ptr->get_hydro_cell_info_3d(last, cell);
            if (cell.itau != itau) break;
            last++;
        }

        const double tau_local = tau0 + itau * dtau;
        if (fabs(tau_now - tau_local) > 1e-10) {
            tau_now = tau_local;
            cout << "Calculating tau = " << setw(4) << setprecision(3)
                 << tau_now << " fm/c..." << endl;
        }

        // only include cells within the emission time window
        if (tau_local >= gridTau0 - 1e-6 && tau_local <= gridTauf + 1e-6) {
            // Neighboring cells go to different threads for load balance.
            const long long begin = static_cast<long long>(first);
            const long long end = static_cast<long long>(last);
#pragma omp parallel for schedule(static, 1) num_threads(thread_count_)
            for (long long cell_id = begin; cell_id < end; cell_id++) {
                fluidCell_3D_new local_cell;
                hydroinfo_MUSIC_ptr->get_hydro_cell_info_3d(
                    static_cast<std::size_t>(cell_id), local_cell);
                addMusicCell(
                    local_cell, tau_local, x_min + local_cell.ix * dx,
                    tau_local * volume_base);
            }
        }
        first = last;
    }
    mergeThreadResults();
}

void PhotonEmission::prepareMusicCells() {
    // Momentum grids reused for streamed cells.
    music_pt.resize(np);
    music_y.resize(nrapidity);
    music_dilepton_y.resize(dilepton_nRapidity_);
    music_mass.resize(nMInv_);
    music_sin_phi.resize(nphi);
    music_cos_phi.resize(nphi);
    for (int k = 0; k < nrapidity; k++) {
        music_y[k] = photon_QGP_2_to_2->getPhotonrapidity(k);
    }
    for (int k = 0; k < dilepton_nRapidity_; k++) {
        music_dilepton_y[k] = dilepton_->getDileptonRapidity(k);
    }
    for (int l = 0; l < np; l++) {
        music_pt[l] = photon_QGP_2_to_2->getPhotonp(l);
    }
    for (int m = 0; m < nphi; m++) {
        const double phi = photon_QGP_2_to_2->getPhotonphi(m);
        music_sin_phi[m] = sin(phi);
        music_cos_phi[m] = cos(phi);
    }
    for (int j = 0; j < nMInv_; j++) {
        music_mass[j] = dilepton_->getDileptonMinv(j);
    }
}

bool PhotonEmission::acceptsMusicTemperature(double temperature) const {
    return temperature >= T_dec && temperature >= T_cutlow
           && temperature <= T_cuthigh;
}

void PhotonEmission::addMusicCell(
    const fluidCell_3D_new &fluidCellptr, double tau_local, double x_local,
    double volume, double rapidity_shift) {
    if (!acceptsMusicTemperature(fluidCellptr.temperature)) return;
    double ux = fluidCellptr.ux;
    double uy = fluidCellptr.uy;
    double uz = fluidCellptr.uz;
    if (turn_off_transverse_flow == 1) {
        // Remove transverse motion at fixed longitudinal flow rapidity.
        uz /= std::sqrt(1. + ux * ux + uy * uy);
        ux = 0.0;
        uy = 0.0;
    }
    double ut = sqrt(1. + ux * ux + uy * uy + uz * uz);
    double LorentzBoost[4][4] = {
        {ut, ux, uy, uz},
        {ux, 1. + ux * ux / (ut + 1.), ux * uy / (ut + 1.),
         ux * uz / (ut + 1.)},
        {uy, ux * uy / (ut + 1.), 1. + uy * uy / (ut + 1.),
         uy * uz / (ut + 1.)},
        {uz, ux * uz / (ut + 1.), uy * uz / (ut + 1.),
         1. + uz * uz / (ut + 1.)}};

    double pi_LRF[4][4] = {
        {0, 0, 0, 0},
        {0, fluidCellptr.pi11, fluidCellptr.pi12, fluidCellptr.pi13},
        {0, fluidCellptr.pi12, fluidCellptr.pi22, fluidCellptr.pi23},
        {0, fluidCellptr.pi13, fluidCellptr.pi23,
         -fluidCellptr.pi11 - fluidCellptr.pi22}};
    // Reconstruct the shear tensor in the input cell's Cartesian frame.
    double pi_tz[4][4];
    for (int i = 0; i < 4; i++) {
        for (int j = i; j < 4; j++) {
            pi_tz[i][j] = 0.;
            for (int a = 0; a < 4; a++) {
                for (int b = 0; b < 4; b++) {
                    pi_tz[i][j] +=
                        LorentzBoost[a][i] * pi_LRF[a][b] * LorentzBoost[b][j];
                }
            }
            pi_tz[j][i] = pi_tz[i][j];
        }
    }
    accumulateMusicCell(
        fluidCellptr, ux, uy, uz, pi_tz, tau_local, x_local, volume,
        rapidity_shift);
}

void PhotonEmission::addMusicCell(
    const fluidCell_3D_new &fluidCellptr, const std::array<double, 10> &pi,
    double tau_local, double x_local, double volume, double rapidity_shift) {
    if (!acceptsMusicTemperature(fluidCellptr.temperature)) return;
    if (turn_off_transverse_flow == 1) {
        // The flow changes, so go through the rest frame of the input flow.
        const double ux = fluidCellptr.ux;
        const double uy = fluidCellptr.uy;
        const double uz = fluidCellptr.uz;
        const double ut = sqrt(1. + ux * ux + uy * uy + uz * uz);
        const double toRest[4][4] = {
            {ut, -ux, -uy, -uz},
            {-ux, 1. + ux * ux / (ut + 1.), ux * uy / (ut + 1.),
             ux * uz / (ut + 1.)},
            {-uy, ux * uy / (ut + 1.), 1. + uy * uy / (ut + 1.),
             uy * uz / (ut + 1.)},
            {-uz, ux * uz / (ut + 1.), uy * uz / (ut + 1.),
             1. + uz * uz / (ut + 1.)}};
        const double pi_tz[4][4] = {
            {pi[0], pi[1], pi[2], pi[3]},
            {pi[1], pi[4], pi[5], pi[6]},
            {pi[2], pi[5], pi[7], pi[8]},
            {pi[3], pi[6], pi[8], pi[9]}};
        double pi_LRF[4][4];
        for (int i = 1; i < 4; i++) {
            for (int j = i; j < 4; j++) {
                pi_LRF[i][j] = 0.;
                for (int a = 0; a < 4; a++) {
                    for (int b = 0; b < 4; b++) {
                        pi_LRF[i][j] +=
                            toRest[i][a] * pi_tz[a][b] * toRest[b][j];
                    }
                }
            }
        }
        fluidCell_3D_new restCell = fluidCellptr;
        restCell.pi11 = pi_LRF[1][1];
        restCell.pi12 = pi_LRF[1][2];
        restCell.pi13 = pi_LRF[1][3];
        restCell.pi22 = pi_LRF[2][2];
        restCell.pi23 = pi_LRF[2][3];
        addMusicCell(restCell, tau_local, x_local, volume, rapidity_shift);
        return;
    }
    const double pi_tz[4][4] = {
        {pi[0], pi[1], pi[2], pi[3]},
        {pi[1], pi[4], pi[5], pi[6]},
        {pi[2], pi[5], pi[7], pi[8]},
        {pi[3], pi[6], pi[8], pi[9]}};
    accumulateMusicCell(
        fluidCellptr, fluidCellptr.ux, fluidCellptr.uy, fluidCellptr.uz, pi_tz,
        tau_local, x_local, volume, rapidity_shift);
}

void PhotonEmission::accumulateMusicCell(
    const fluidCell_3D_new &fluidCellptr, double ux, double uy, double uz,
    const double (&pi_tz)[4][4], double tau_local, double x_local,
    double volume, double rapidity_shift) {
    const double temp_local = fluidCellptr.temperature;
    const int slot = threadSlot();
    CellWorkspace &workspace = workspaces_[slot];

    // Longitudinal flow rapidity of the cell in the frame of the momentum
    // rapidities.
    const double cell_rapidity =
        rapidity_shift + std::asinh(uz / std::sqrt(1. + ux * ux + uy * uy));
    RapidityPairs &photon_pairs = workspace.photon_pairs;
    RapidityPairs &dilepton_pairs = workspace.dilepton_pairs;
    photon_pairs.clear();
    for (int k = 0; k < nrapidity; k++) {
        if (keepsRapidityPair(music_y[k], cell_rapidity)) {
            photon_pairs.add(k, 0, volume);
        }
    }
    dilepton_pairs.clear();
    for (int k = 0; k < dilepton_nRapidity_; k++) {
        if (keepsRapidityPair(music_dilepton_y[k], cell_rapidity)) {
            dilepton_pairs.add(k, 0, volume);
        }
    }
    if (photon_pairs.size() == 0 && dilepton_pairs.size() == 0) return;
    resizeWorkspace(workspace, photon_pairs.size(), dilepton_pairs.size());

    const double muB_local = turn_on_muB_ * fluidCellptr.muB;
    double p_lab_local[4];
    double flow_u_mu_low[4];
    const double ut = sqrt(1. + ux * ux + uy * uy + uz * uz);

    const double bulk_input = include_viscosity ? fluidCellptr.bulkPi : 0.;
    if (temp_local > T_sw_low) {
        const double qgp_bulk =
            mode12_qgp_bulk_input(bulk_input, fluidCellptr.cs2);
        std::fill(
            workspace.qgp_bulk.begin(), workspace.qgp_bulk.end(), qgp_bulk);
    }
    if (temp_local <= T_sw_high) {
        const double hg_bulk =
            mode12_hadronic_bulk_input(bulk_input, fluidCellptr.enthalpy);
        std::fill(
            workspace.hadron_bulk.begin(), workspace.hadron_bulk.end(),
            hg_bulk);
    }

    flow_u_mu_low[0] = ut;
    flow_u_mu_low[1] = -ux;
    flow_u_mu_low[2] = -uy;
    flow_u_mu_low[3] = -uz;
    std::copy(flow_u_mu_low, flow_u_mu_low + 4, workspace.flow_u_mu_low);
    // every pair of a streamed cell uses eta node 0 at rapidity_shift
    workspace.eta_nodes = &rapidity_shift;

    double prefactor_pimunu = 1. / 2.;

    // photon momentum loops
    int idx_Tb = 0;
    for (std::size_t s = 0; s < photon_pairs.size(); s++) {
        const int k = photon_pairs.bin[s];
        double cosh_y = cosh(music_y[k] - rapidity_shift);
        double sinh_y = sinh(music_y[k] - rapidity_shift);
        for (int m = 0; m < nphi; m++) {
            for (int l = 0; l < np; l++) {
                p_lab_local[0] = music_pt[l] * cosh_y;
                p_lab_local[1] = music_pt[l] * music_cos_phi[m];
                p_lab_local[2] = music_pt[l] * music_sin_phi[m];
                p_lab_local[3] = music_pt[l] * sinh_y;

                double Eq_localrest_temp = 0.0e0;
                for (int local_i = 0; local_i < 4; local_i++) {
                    Eq_localrest_temp +=
                        (flow_u_mu_low[local_i] * p_lab_local[local_i]);
                }

                double pi_photon =
                    (p_lab_local[0] * p_lab_local[0] * pi_tz[0][0]
                     - 2. * p_lab_local[0] * p_lab_local[1] * pi_tz[0][1]
                     - 2. * p_lab_local[0] * p_lab_local[2] * pi_tz[0][2]
                     - 2. * p_lab_local[0] * p_lab_local[3] * pi_tz[0][3]
                     + p_lab_local[1] * p_lab_local[1] * pi_tz[1][1]
                     + 2. * p_lab_local[1] * p_lab_local[2] * pi_tz[1][2]
                     + 2. * p_lab_local[1] * p_lab_local[3] * pi_tz[1][3]
                     + p_lab_local[2] * p_lab_local[2] * pi_tz[2][2]
                     + 2. * p_lab_local[2] * p_lab_local[3] * pi_tz[2][3]
                     + p_lab_local[3] * p_lab_local[3] * pi_tz[3][3]);

                workspace.energy[idx_Tb] = Eq_localrest_temp;
                workspace.shear[idx_Tb] =
                    include_viscosity ? pi_photon * prefactor_pimunu : 0.;
                idx_Tb++;
            }
        }
    }

    // Dilepton momentum loops
    int idx_Tb_dilepton = 0;
    for (std::size_t s = 0; s < dilepton_pairs.size(); s++) {
        const int k = dilepton_pairs.bin[s];
        for (int im = 0; im < nMInv_; im++) {
            double cosh_y = cosh(music_dilepton_y[k] - rapidity_shift);
            double sinh_y = sinh(music_dilepton_y[k] - rapidity_shift);
            for (int m = 0; m < nphi; m++) {
                for (int l = 0; l < np; l++) {
                    double mT = sqrt(
                        music_pt[l] * music_pt[l]
                        + music_mass[im] * music_mass[im]);
                    p_lab_local[0] = mT * cosh_y;
                    p_lab_local[1] = music_pt[l] * music_cos_phi[m];
                    p_lab_local[2] = music_pt[l] * music_sin_phi[m];
                    p_lab_local[3] = mT * sinh_y;

                    double Eq_localrest_temp = 0.0e0;
                    for (int local_i = 0; local_i < 4; local_i++) {
                        Eq_localrest_temp +=
                            (flow_u_mu_low[local_i] * p_lab_local[local_i]);
                    }

                    workspace.dilepton_energy[idx_Tb_dilepton] =
                        Eq_localrest_temp;
                    idx_Tb_dilepton++;
                }
            }
        }
    }

    accumulateCell(
        temp_local, muB_local, tau_local, x_local, photon_pairs, dilepton_pairs,
        workspace, slot);
}

void PhotonEmission::accumulateCell(
    double temperature, double muB, double tau, double x,
    const RapidityPairs &photon_pairs, const RapidityPairs &dilepton_pairs,
    CellWorkspace &workspace, int slot) {
    double qgp_fraction = 0.;
    if (temperature > T_sw_high) {
        qgp_fraction = 1.;
    } else if (temperature > T_sw_low) {
        qgp_fraction = (temperature - T_sw_low) / (T_sw_high - T_sw_low);
    }
    const bool photons = photon_pairs.size() > 0;
    if (qgp_fraction > 0.) {
        for (auto *channel : qgp_channels) {
            if (!photons) break;
            channel->accumulateCell(
                workspace.energy, workspace.shear, workspace.qgp_bulk,
                temperature, muB, photon_pairs, qgp_fraction, tau, x,
                workspace.rates, slot);
        }
        if (dilepton_ && dilepton_pairs.size() > 0) {
            const std::vector<double> *boltzmann = nullptr;
            if (dilepton_->usesBoltzmannFactors()) {
                fillDileptonBoltzmann(workspace, dilepton_pairs, temperature);
                boltzmann = &workspace.dilepton_boltzmann;
            }
            dilepton_->accumulateCell(
                workspace.dilepton_energy, temperature, muB, dilepton_pairs,
                qgp_fraction, workspace.rates, slot, boltzmann);
        }
    }
    const double hadron_fraction = 1. - qgp_fraction;
    if (hadron_fraction > 0. && photons) {
        for (auto *channel : hadron_channels) {
            channel->accumulateCell(
                workspace.energy, workspace.shear, workspace.hadron_bulk,
                temperature, muB, photon_pairs, hadron_fraction, tau, x,
                workspace.rates, slot);
        }
        for (auto *channel : individual_hadrons) {
            channel->accumulateCell(
                workspace.energy, workspace.shear, workspace.hadron_bulk,
                temperature, muB, photon_pairs, hadron_fraction, tau, x,
                workspace.rates, slot);
        }
    }
}

void PhotonEmission::outputPhotonSpvn() {
    mergeThreadResults();
    auto total = photon_QGP_2_to_2->getSpectrum();
    total.clear();
    for (const auto *channel : qgp_channels) {
        channel->outputPhoton_SpvnpT_shell(output_path);
        total.add(channel->getSpectrum());
    }
    for (const auto *channel : hadron_channels) {
        channel->outputPhoton_SpvnpT_shell(output_path);
        total.add(channel->getSpectrum());
    }
    for (const auto *channel : individual_hadrons) {
        channel->outputPhoton_SpvnpT_shell(output_path);
    }
    if (dilepton_) dilepton_->outputPhoton_SpvnpT_shell(output_path);
    photon_QGP_2_to_2->outputTotalSpectrum(output_path, total);
}

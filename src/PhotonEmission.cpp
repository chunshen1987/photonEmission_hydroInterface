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
#include "tensor_trans.h"

using namespace std;
using ARSENAL::createA2DMatrix;
using ARSENAL::createA3DMatrix;
using ARSENAL::createA5DMatrix;
using ARSENAL::deleteA2DMatrix;
using ARSENAL::deleteA3DMatrix;
using ARSENAL::deleteA5DMatrix;
using TENSORTRANSFORM::getTransverseflow_u_mu_low;

namespace {
double normalize_harmonic(double moment, double yield) {
    return yield == 0. ? 0. : moment / yield;
}

double mode12_qgp_bulk_input(double bulk_over_enthalpy, double cs2) {
    if (bulk_over_enthalpy == 0.) return 0.;
    const double conformality = 1. / 3. - cs2;
    if (std::abs(conformality) <= std::numeric_limits<float>::epsilon()) {
        std::cerr << "Nonzero MUSIC bulk pressure with conformal sound speed "
                     "cannot be normalized for the QGP photon table."
                  << std::endl;
        std::exit(EXIT_FAILURE);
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
    differential_flag = paraRdr->getVal("differential_flag");
    turn_off_transverse_flow = paraRdr->getVal("turn_off_transverse_flow");
    turn_on_muB_ = static_cast<int>(paraRdr->getVal("turn_on_muB", 1));

    neta = paraRdr->getVal("neta");
    np = paraRdr->getVal("np");
    nphi = paraRdr->getVal("nphi");
    nrapidity = paraRdr->getVal("nrapidity");
    norder = paraRdr->getVal("norder");
    nMInv_ = paraRdr->getVal("nMInv");

    set_hydroGridinfo();
    print_hydroGridinfo();

    // read the photon emission rate tables
    InitializePhotonEmissionRateTables();

    dilepton_nRapidity_ = dilepton_QGPNLO->get_nRapidity();

    dNd2pTdphidy_eq = createA3DMatrix(np, nphi, nrapidity, 0.);
    dNd2pTdphidy = createA3DMatrix(np, nphi, nrapidity, 0.);
    dNd2pT_eq.resize(np, 0);
    dNd2pT.resize(np, 0);

    vnpT_cos_eq = createA2DMatrix(norder, np, 0.);
    vnpT_sin_eq = createA2DMatrix(norder, np, 0.);
    vnpT_cos = createA2DMatrix(norder, np, 0.);
    vnpT_sin = createA2DMatrix(norder, np, 0.);

    dNdy_eq = 0.0;
    dNdy_tot = 0.0;
    vn_cos_eq.resize(norder, 0.);
    vn_sin_eq.resize(norder, 0.);
    vn_cos_tot.resize(norder, 0.);
    vn_sin_tot.resize(norder, 0.);
}

PhotonEmission::~PhotonEmission() {
    deleteA3DMatrix(dNd2pTdphidy_eq, np, nphi);
    deleteA3DMatrix(dNd2pTdphidy, np, nphi);

    deleteA2DMatrix(vnpT_cos_eq, norder);
    deleteA2DMatrix(vnpT_sin_eq, norder);
    deleteA2DMatrix(vnpT_cos, norder);
    deleteA2DMatrix(vnpT_sin, norder);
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
         << "n_q =" << np << endl;
    cout << "Photon momentum angles: " << paraRdr->getVal("photon_phi_q_i")
         << " to " << paraRdr->getVal("photon_phi_q_f") << ", n_phi=" << nphi
         << endl;
    cout << "Photon momentum rapidity: " << paraRdr->getVal("photon_y_i")
         << " to " << paraRdr->getVal("photon_y_f") << ", n_y =" << nrapidity
         << endl;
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

    dilepton_QGPLO = std::unique_ptr<ThermalDilepton>(
        new DileptonQGPLO(paraRdr, "Dilepton_QGPLO"));
    dilepton_QGPNLO = std::unique_ptr<ThermalDilepton>(
        new DileptonQGPNLO(paraRdr, "Dilepton_QGPNLO"));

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
            new ThermalPhoton(paraRdr, "pion_rho_to_pion_gamma"));
        photon_pirho->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_KstarK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "K_Kstar_to_pion_gamma"));
        photon_KstarK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_piK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_K_to_Kstar_gamma"));
        photon_piK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_piKstar = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_Kstar_to_K_gamma"));
        photon_piKstar->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_pipi = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_pion_to_rho_gamma"));
        photon_pipi->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_rhoK = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "rho_K_to_K_gamma"));
        photon_rhoK->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_rho = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "rho_to_pion_pion_gamma"));
        photon_rho->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
        photon_pirho_omegat = std::unique_ptr<ThermalPhoton>(
            new ThermalPhoton(paraRdr, "pion_rho_to_omega_to_pion_gamma"));
        photon_pirho_omegat->setupEmissionrateFromFile(
            photonrate_tb_Tmin, photonrate_tb_dT, photonrate_tb_Emin,
            photonrate_tb_dE, true, true);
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
    }

    // photon momentum in the lab frame
    double p_q[np], phi_q[nphi], y_q[nrapidity];
    double sin_phiq[nphi], cos_phiq[nphi];
    double p_lab_local[4], p_lab_lowmu[4];
    double flow_u_mu_low[4];
    for (int k = 0; k < nrapidity; k++) {
        y_q[k] = photon_QGP_2_to_2->getPhotonrapidity(k);
    }
    double dilepton_y[dilepton_nRapidity_];
    for (int k = 0; k < dilepton_nRapidity_; k++) {
        dilepton_y[k] = dilepton_QGPNLO->getDileptonRapidity(k);
    }
    for (int l = 0; l < np; l++) {
        p_q[l] = photon_QGP_2_to_2->getPhotonp(l);
    }
    for (int m = 0; m < nphi; m++) {
        phi_q[m] = photon_QGP_2_to_2->getPhotonphi(m);
        sin_phiq[m] = sin(phi_q[m]);
        cos_phiq[m] = cos(phi_q[m]);
    }

    double MInv[nMInv_];
    for (int j = 0; j < nMInv_; j++) {
        MInv[j] = dilepton_QGPLO->getDileptonMinv(j);
    }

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

    double e_local, p_local, temp_local, vx_local, vy_local;
    double vz_local = 0.;
    double tau_local = 1.;
    std::vector<double> volume(eta_count, 0);
    double **pi_tensor_lab = createA2DMatrix(4, 4, 0.);

    fluidCell *fluidCellptr = new fluidCell;

    const int Eqtb_length = eta_count * nrapidity * np * nphi;
    Eq_localrest_Tb.resize(Eqtb_length, 0);
    pi_photon_Tb.resize(Eqtb_length, 0);
    bulkPi_Tb.resize(Eqtb_length, 0);
    bulkPi_qgp_Tb.resize(Eqtb_length, 0);

    const int dileptonEqtb_length =
        eta_count * dilepton_nRapidity_ * np * nphi * nMInv_;
    dilepton_Eq_localrest_Tb.resize(dileptonEqtb_length, 0);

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
    for (int frameId = first_frame; frameId <= last_frame; frameId++) {
        tau_local = std::min(
            hydro_tau_max,
            std::max(hydro_tau_min, gridTau0 + frameId * gridDtau));

        // volume element: tau*dtau*dx*dy*deta
        // (the eta weights include the symmetry factor where applicable)
        const double volume_base = tau_local * gridDx * gridDy * gridDtau;
        for (int k = 0; k < eta_count; k++) {
            volume[k] = volume_base * eta_weight[k];
        }

        // loops over the transverse plane
        for (int i = 0; i < gridNx; i++) {
            double x_local = gridX0 + i * gridDx;
            for (int j = 0; j < gridNy; j++) {
                double y_local = gridY0 + j * gridDy;

                if (hydro_mode == HydroReadMode::Hdf5) {
                    hydroinfo_h5_ptr->getHydroinfo(
                        tau_local, x_local, y_local, fluidCellptr);
                } else if (hydro_mode == HydroReadMode::Music) {
                    // for boost-invariant calculations
                    // only get medium at eta = 0
                    hydroinfo_MUSIC_ptr->getHydroValues(
                        x_local, y_local, 0.0, tau_local, fluidCellptr);
                }
                temp_local = fluidCellptr->temperature;

                if (temp_local < T_dec || temp_local > T_cuthigh
                    || temp_local < T_cutlow) {
                    // fluid cell is out of interest
                    continue;
                }

                e_local = fluidCellptr->ed;
                p_local = fluidCellptr->pressure;
                const double muB_local = turn_on_muB_ * fluidCellptr->muB;

                if (turn_off_transverse_flow == 1) {
                    vx_local = 0.0;
                    vy_local = 0.0;
                    vz_local = 0.0;
                } else {
                    vx_local = fluidCellptr->vx;
                    vy_local = fluidCellptr->vy;
                    vz_local = 0.0;  // boost-invariant medium
                    // vz_local = fluidCellptr->vz;  // IP-Glasma 2D has a
                    // nonzero vz
                }

                for (int mu = 0; mu < 4; mu++) {
                    for (int nu = 0; nu < 4; nu++) {
                        pi_tensor_lab[mu][nu] =
                            include_viscosity ? fluidCellptr->pi[mu][nu] : 0.;
                    }
                }
                const double bulk_input =
                    include_viscosity ? fluidCellptr->bulkPi : 0.;
                double hg_bulk = bulk_input;
                double qgp_bulk = bulk_input;
                if (hydro_mode == HydroReadMode::Music) {
                    if (temp_local > T_sw_low) {
                        qgp_bulk = mode12_qgp_bulk_input(
                            bulk_input, fluidCellptr->cs2);
                    }
                    if (temp_local <= T_sw_high) {
                        hg_bulk = mode12_hadronic_bulk_input(
                            bulk_input, fluidCellptr->bulkEnthalpy);
                    }
                }
                std::fill(bulkPi_Tb.begin(), bulkPi_Tb.end(), hg_bulk);
                std::fill(bulkPi_qgp_Tb.begin(), bulkPi_qgp_Tb.end(), qgp_bulk);

                getTransverseflow_u_mu_low(
                    flow_u_mu_low, vx_local, vy_local, vz_local);

                int idx_Tb = 0;
                int idx_Tb_dilepton = 0;
                double prefactor_pimunu = 1. / (2. * (e_local + p_local));
                for (int jj = 0; jj < eta_count; jj++) {
                    double eta_local = eta[jj];

                    // photon momentum loops
                    for (int k = 0; k < nrapidity; k++) {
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
                                    p_lab_lowmu[local_i] =
                                        -p_lab_local[local_i];

                                double Eq_localrest_temp = 0.0e0;
                                double pi_photon = 0.0e0;
                                for (int local_i = 0; local_i < 4; local_i++)
                                    Eq_localrest_temp +=
                                        (flow_u_mu_low[local_i]
                                         * p_lab_local[local_i]);

                                for (int local_i = 0; local_i < 4; local_i++) {
                                    for (int local_j = 0; local_j < 4;
                                         local_j++) {
                                        pi_photon +=
                                            (pi_tensor_lab[local_i][local_j]
                                             * p_lab_lowmu[local_i]
                                             * p_lab_lowmu[local_j]);
                                    }
                                }

                                Eq_localrest_Tb[idx_Tb] = Eq_localrest_temp;
                                pi_photon_Tb[idx_Tb] =
                                    pi_photon * prefactor_pimunu;
                                idx_Tb++;
                            }
                        }
                    }
                }

                for (int jj = 0; jj < eta_count; jj++) {
                    double eta_local = eta[jj];

                    // dilepton momentum loops
                    for (int im = 0; im < nMInv_; im++) {
                        for (int k = 0; k < dilepton_nRapidity_; k++) {
                            double cosh_y = cosh(dilepton_y[k] - eta_local);
                            double sinh_y = sinh(dilepton_y[k] - eta_local);
                            for (int m = 0; m < nphi; m++) {
                                for (int l = 0; l < np; l++) {
                                    double mT = sqrt(
                                        p_q[l] * p_q[l] + MInv[im] * MInv[im]);
                                    p_lab_local[0] = mT * cosh_y;
                                    p_lab_local[1] = p_q[l] * cos_phiq[m];
                                    p_lab_local[2] = p_q[l] * sin_phiq[m];
                                    p_lab_local[3] = mT * sinh_y;

                                    double Eq_localrest_temp = 0.0e0;
                                    for (int local_i = 0; local_i < 4;
                                         local_i++) {
                                        Eq_localrest_temp +=
                                            (flow_u_mu_low[local_i]
                                             * p_lab_local[local_i]);
                                    }

                                    dilepton_Eq_localrest_Tb[idx_Tb_dilepton] =
                                        Eq_localrest_temp;
                                    idx_Tb_dilepton++;
                                }
                            }
                        }
                    }
                }

                // begin to calculate thermal photon emission
                if (temp_local > T_sw_high) {  // QGP emission
                    double QGP_fraction = 1.0;
                    photon_QGP_2_to_2->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, idx_Tb,
                        temp_local, volume, QGP_fraction, muB_local);
                    photon_QGP_collinear->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, idx_Tb,
                        temp_local, volume, QGP_fraction, muB_local);
                    dilepton_QGPLO->calThermalDileptonemission(
                        dilepton_Eq_localrest_Tb, idx_Tb_dilepton, temp_local,
                        volume, QGP_fraction, muB_local);
                    dilepton_QGPNLO->calThermalDileptonemission(
                        dilepton_Eq_localrest_Tb, idx_Tb_dilepton, temp_local,
                        volume, QGP_fraction, muB_local);
                    if (differential_flag == 1 || differential_flag >= 10) {
                        photon_QGP_2_to_2->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, tau_local, volume, QGP_fraction,
                            muB_local);
                        photon_QGP_collinear->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, tau_local, volume, QGP_fraction,
                            muB_local);
                    }
                    if (differential_flag == 2 || differential_flag >= 10) {
                        photon_QGP_2_to_2->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, x_local, tau_local, volume,
                            QGP_fraction, muB_local);
                        photon_QGP_collinear
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                QGP_fraction, muB_local);
                    }
                } else if (temp_local > T_sw_low) {  // QGP and HG emission
                    double QGP_fraction =
                        ((temp_local - T_sw_low) / (T_sw_high - T_sw_low));
                    double HG_fraction = 1. - QGP_fraction;
                    photon_QGP_2_to_2->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, idx_Tb,
                        temp_local, volume, QGP_fraction, muB_local);
                    photon_QGP_collinear->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, idx_Tb,
                        temp_local, volume, QGP_fraction, muB_local);
                    dilepton_QGPLO->calThermalDileptonemission(
                        dilepton_Eq_localrest_Tb, idx_Tb_dilepton, temp_local,
                        volume, QGP_fraction, muB_local);
                    dilepton_QGPNLO->calThermalDileptonemission(
                        dilepton_Eq_localrest_Tb, idx_Tb_dilepton, temp_local,
                        volume, QGP_fraction, muB_local);
                    photon_HG_meson->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_omega->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_rho_spectralfun->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_pipiBremsstrahlung->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    if (differential_flag == 1 || differential_flag >= 10) {
                        photon_QGP_2_to_2->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, tau_local, volume, QGP_fraction,
                            muB_local);
                        photon_QGP_collinear->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, tau_local, volume, QGP_fraction,
                            muB_local);
                        photon_HG_meson->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_omega->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_rho_spectralfun
                            ->calThermalPhotonemissiondTdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, tau_local, volume,
                                HG_fraction, muB_local);
                        photon_HG_pipiBremsstrahlung
                            ->calThermalPhotonemissiondTdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, tau_local, volume,
                                HG_fraction, muB_local);
                    }
                    if (differential_flag == 2 || differential_flag >= 10) {
                        photon_QGP_2_to_2->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                            idx_Tb, temp_local, x_local, tau_local, volume,
                            QGP_fraction, muB_local);
                        photon_QGP_collinear
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                QGP_fraction, muB_local);
                        photon_HG_meson->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, x_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_omega->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, x_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_rho_spectralfun
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                HG_fraction, muB_local);
                        photon_HG_pipiBremsstrahlung
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                HG_fraction, muB_local);
                    }
                    if (calHGIdFlag == 1) {
                        photon_pirho->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_KstarK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_piK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_piKstar->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_pipi->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_rhoK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_rho->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_pirho_omegat->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                    }
                } else {  // hadronic emission
                    double HG_fraction = 1.0;
                    photon_HG_meson->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_omega->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_rho_spectralfun->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    photon_HG_pipiBremsstrahlung->calThermalPhotonemission(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                        temp_local, volume, HG_fraction, muB_local);
                    if (differential_flag == 1 || differential_flag >= 10) {
                        photon_HG_meson->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_omega->calThermalPhotonemissiondTdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_rho_spectralfun
                            ->calThermalPhotonemissiondTdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, tau_local, volume,
                                HG_fraction, muB_local);
                        photon_HG_pipiBremsstrahlung
                            ->calThermalPhotonemissiondTdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, tau_local, volume,
                                HG_fraction, muB_local);
                    }
                    if (differential_flag == 2 || differential_flag >= 10) {
                        photon_HG_meson->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, x_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_omega->calThermalPhotonemissiondxperpdtau(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, x_local, tau_local, volume, HG_fraction,
                            muB_local);
                        photon_HG_rho_spectralfun
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                HG_fraction, muB_local);
                        photon_HG_pipiBremsstrahlung
                            ->calThermalPhotonemissiondxperpdtau(
                                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb,
                                idx_Tb, temp_local, x_local, tau_local, volume,
                                HG_fraction, muB_local);
                    }
                    if (calHGIdFlag == 1) {
                        photon_pirho->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_KstarK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_piK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_piKstar->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_pipi->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_rhoK->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_rho->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                        photon_pirho_omegat->calThermalPhotonemission(
                            Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, idx_Tb,
                            temp_local, volume, HG_fraction, muB_local);
                    }
                }
            }
        }
        cout << "frame " << frameId << " : ";
        cout << " tau = " << setw(4) << setprecision(3) << tau_local
             << " fm/c done!" << endl;
    }

    delete fluidCellptr;
    deleteA2DMatrix(pi_tensor_lab, 4);
}

void PhotonEmission::calPhotonemission_3d(void *hydroinfo_ptr_in) {
    Hydroinfo_MUSIC *hydroinfo_MUSIC_ptr;
    hydroinfo_MUSIC_ptr = reinterpret_cast<Hydroinfo_MUSIC *>(hydroinfo_ptr_in);

    // photon momentum in the lab frame
    double p_q[np], phi_q[nphi], y_q[nrapidity], MInv[nMInv_];
    double sin_phiq[nphi], cos_phiq[nphi];
    double p_lab_local[4];
    for (int k = 0; k < nrapidity; k++) {
        y_q[k] = photon_QGP_2_to_2->getPhotonrapidity(k);
    }
    double dilepton_y[dilepton_nRapidity_];
    for (int k = 0; k < dilepton_nRapidity_; k++) {
        dilepton_y[k] = dilepton_QGPNLO->getDileptonRapidity(k);
    }
    for (int l = 0; l < np; l++) {
        p_q[l] = photon_QGP_2_to_2->getPhotonp(l);
    }
    for (int m = 0; m < nphi; m++) {
        phi_q[m] = photon_QGP_2_to_2->getPhotonphi(m);
        sin_phiq[m] = sin(phi_q[m]);
        cos_phiq[m] = cos(phi_q[m]);
    }
    for (int j = 0; j < nMInv_; j++) {
        MInv[j] = dilepton_QGPLO->getDileptonMinv(j);
    }

    // get hydro grid information
    double tau0 = hydroinfo_MUSIC_ptr->get_hydro_tau0();
    double dtau = hydroinfo_MUSIC_ptr->get_hydro_dtau();
    double dx = hydroinfo_MUSIC_ptr->get_hydro_dx();
    double dy = hydroinfo_MUSIC_ptr->get_hydro_dy();
    double deta = hydroinfo_MUSIC_ptr->get_hydro_deta();
    const double x_min = hydroinfo_MUSIC_ptr->get_hydro_x_min();
    // Mode 12 stores the spacings of the output grid after subsampling.
    const double volume_base = dtau * dx * dy * deta;

    const int Eqtb_length = nrapidity * np * nphi;
    Eq_localrest_Tb.resize(Eqtb_length, 0);
    pi_photon_Tb.resize(Eqtb_length, 0);
    bulkPi_Tb.resize(Eqtb_length, 0);
    bulkPi_qgp_Tb.resize(Eqtb_length, 0);

    const int dileptonEqtb_length = dilepton_nRapidity_ * np * nphi * nMInv_;
    dilepton_Eq_localrest_Tb.resize(dileptonEqtb_length, 0);

    double tau_now = 0.0;
    double flow_u_mu_low[4];
    fluidCell_3D_new fluidCellptr;

    // main loop begins ...
    // loop over all fluid cells
    const std::size_t number_of_cells =
        (hydroinfo_MUSIC_ptr->get_number_of_fluid_cells_3d());
    cout << "number of cells:" << number_of_cells << endl;
    for (std::size_t cell_id = 0; cell_id < number_of_cells; cell_id++) {
        hydroinfo_MUSIC_ptr->get_hydro_cell_info_3d(cell_id, fluidCellptr);

        double tau_local = tau0 + fluidCellptr.itau * dtau;
        if (fabs(tau_now - tau_local) > 1e-10) {
            tau_now = tau_local;
            cout << "Calculating tau = " << setw(4) << setprecision(3)
                 << tau_now << " fm/c..." << endl;
        }

        // only include cells within the emission time window
        if (tau_local < gridTau0 - 1e-6 || tau_local > gridTauf + 1e-6) {
            continue;
        }

        // volume element: tau*dtau*dx*dy*deta,
        double volume = tau_local * volume_base;

        const double temp_local = fluidCellptr.temperature;
        const double muB_local = turn_on_muB_ * fluidCellptr.muB;

        if (temp_local < T_dec || temp_local > T_cuthigh
            || temp_local < T_cutlow) {
            // fluid cell is out of interest
            continue;
        }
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
        // reconstruct shear stress tensor in the lab frame
        double pi_tz[4][4];
        for (int i = 0; i < 4; i++) {
            for (int j = i; j < 4; j++) {
                pi_tz[i][j] = 0.;
                for (int a = 0; a < 4; a++) {
                    for (int b = 0; b < 4; b++) {
                        pi_tz[i][j] += LorentzBoost[a][i] * pi_LRF[a][b]
                                       * LorentzBoost[b][j];
                    }
                }
                pi_tz[j][i] = pi_tz[i][j];
            }
        }

        const double bulk_input = include_viscosity ? fluidCellptr.bulkPi : 0.;
        if (temp_local > T_sw_low) {
            const double qgp_bulk =
                mode12_qgp_bulk_input(bulk_input, fluidCellptr.cs2);
            std::fill(bulkPi_qgp_Tb.begin(), bulkPi_qgp_Tb.end(), qgp_bulk);
        }
        if (temp_local <= T_sw_high) {
            const double hg_bulk =
                mode12_hadronic_bulk_input(bulk_input, fluidCellptr.enthalpy);
            std::fill(bulkPi_Tb.begin(), bulkPi_Tb.end(), hg_bulk);
        }

        flow_u_mu_low[0] = ut;
        flow_u_mu_low[1] = -ux;
        flow_u_mu_low[2] = -uy;
        flow_u_mu_low[3] = -uz;

        double prefactor_pimunu = 1. / 2.;
        const double x_local = x_min + fluidCellptr.ix * dx;

        // photon momentum loops
        int idx_Tb = 0;
        for (int k = 0; k < nrapidity; k++) {
            double cosh_y = cosh(y_q[k]);
            double sinh_y = sinh(y_q[k]);
            for (int m = 0; m < nphi; m++) {
                for (int l = 0; l < np; l++) {
                    p_lab_local[0] = p_q[l] * cosh_y;
                    p_lab_local[1] = p_q[l] * cos_phiq[m];
                    p_lab_local[2] = p_q[l] * sin_phiq[m];
                    p_lab_local[3] = p_q[l] * sinh_y;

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

                    Eq_localrest_Tb[idx_Tb] = Eq_localrest_temp;
                    pi_photon_Tb[idx_Tb] =
                        include_viscosity ? pi_photon * prefactor_pimunu : 0.;
                    idx_Tb++;
                }
            }
        }

        // Dilepton momentum loops
        int idx_Tb_dilepton = 0;
        for (int im = 0; im < nMInv_; im++) {
            for (int k = 0; k < dilepton_nRapidity_; k++) {
                double cosh_y = cosh(dilepton_y[k]);
                double sinh_y = sinh(dilepton_y[k]);
                for (int m = 0; m < nphi; m++) {
                    for (int l = 0; l < np; l++) {
                        double mT = sqrt(p_q[l] * p_q[l] + MInv[im] * MInv[im]);
                        p_lab_local[0] = mT * cosh_y;
                        p_lab_local[1] = p_q[l] * cos_phiq[m];
                        p_lab_local[2] = p_q[l] * sin_phiq[m];
                        p_lab_local[3] = mT * sinh_y;

                        double Eq_localrest_temp = 0.0e0;
                        for (int local_i = 0; local_i < 4; local_i++) {
                            Eq_localrest_temp +=
                                (flow_u_mu_low[local_i] * p_lab_local[local_i]);
                        }

                        dilepton_Eq_localrest_Tb[idx_Tb_dilepton] =
                            Eq_localrest_temp;
                        idx_Tb_dilepton++;
                    }
                }
            }
        }

        // begin to calculate thermal photon emission
        if (temp_local > T_sw_high) {  // QGP emission
            double QGP_fraction = 1.0;
            photon_QGP_2_to_2->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                muB_local, volume, QGP_fraction);
            photon_QGP_collinear->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                muB_local, volume, QGP_fraction);
            dilepton_QGPLO->calThermalDileptonemission_3d(
                dilepton_Eq_localrest_Tb, temp_local, muB_local, volume,
                QGP_fraction);
            dilepton_QGPNLO->calThermalDileptonemission_3d(
                dilepton_Eq_localrest_Tb, temp_local, muB_local, volume,
                QGP_fraction);
            if (differential_flag == 1 || differential_flag >= 10) {
                photon_QGP_2_to_2->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, tau_local, volume, QGP_fraction);
                photon_QGP_collinear->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, tau_local, volume, QGP_fraction);
            }
            if (differential_flag == 2 || differential_flag >= 10) {
                photon_QGP_2_to_2->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, QGP_fraction);
                photon_QGP_collinear->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, QGP_fraction);
            }
        } else if (temp_local > T_sw_low) {  // QGP and HG emission
            double QGP_fraction =
                ((temp_local - T_sw_low) / (T_sw_high - T_sw_low));
            double HG_fraction = 1. - QGP_fraction;
            photon_QGP_2_to_2->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                muB_local, volume, QGP_fraction);
            photon_QGP_collinear->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                muB_local, volume, QGP_fraction);
            dilepton_QGPLO->calThermalDileptonemission_3d(
                dilepton_Eq_localrest_Tb, temp_local, muB_local, volume,
                QGP_fraction);
            dilepton_QGPNLO->calThermalDileptonemission_3d(
                dilepton_Eq_localrest_Tb, temp_local, muB_local, volume,
                QGP_fraction);
            photon_HG_meson->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_omega->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_rho_spectralfun->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_pipiBremsstrahlung->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            if (differential_flag == 1 || differential_flag >= 10) {
                photon_QGP_2_to_2->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, tau_local, volume, QGP_fraction);
                photon_QGP_collinear->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, tau_local, volume, QGP_fraction);
                photon_HG_meson->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_omega->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_rho_spectralfun->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_pipiBremsstrahlung->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
            }
            if (differential_flag == 2 || differential_flag >= 10) {
                photon_QGP_2_to_2->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, QGP_fraction);
                photon_QGP_collinear->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_qgp_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, QGP_fraction);
                photon_HG_meson->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_omega->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_rho_spectralfun
                    ->calThermalPhotonemissiondxperpdtau_3d(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                        muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_pipiBremsstrahlung
                    ->calThermalPhotonemissiondxperpdtau_3d(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                        muB_local, x_local, tau_local, volume, HG_fraction);
            }
            if (calHGIdFlag == 1) {
                photon_pirho->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_KstarK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_piK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_piKstar->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_pipi->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_rhoK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_rho->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_pirho_omegat->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
            }
        } else {  // hadronic emission
            double HG_fraction = 1.0;
            photon_HG_meson->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_omega->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_rho_spectralfun->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            photon_HG_pipiBremsstrahlung->calThermalPhotonemission_3d(
                Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local, muB_local,
                volume, HG_fraction);
            if (differential_flag == 1 || differential_flag >= 10) {
                photon_HG_meson->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_omega->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_rho_spectralfun->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
                photon_HG_pipiBremsstrahlung->calThermalPhotonemissiondTdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, tau_local, volume, HG_fraction);
            }
            if (differential_flag == 2 || differential_flag >= 10) {
                photon_HG_meson->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_omega->calThermalPhotonemissiondxperpdtau_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_rho_spectralfun
                    ->calThermalPhotonemissiondxperpdtau_3d(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                        muB_local, x_local, tau_local, volume, HG_fraction);
                photon_HG_pipiBremsstrahlung
                    ->calThermalPhotonemissiondxperpdtau_3d(
                        Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                        muB_local, x_local, tau_local, volume, HG_fraction);
            }
            if (calHGIdFlag == 1) {
                photon_pirho->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_KstarK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_piK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_piKstar->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_pipi->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_rhoK->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_rho->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
                photon_pirho_omegat->calThermalPhotonemission_3d(
                    Eq_localrest_Tb, pi_photon_Tb, bulkPi_Tb, temp_local,
                    muB_local, volume, HG_fraction);
            }
        }
    }
}

void PhotonEmission::calPhoton_total_SpMatrix() {
    for (int k = 0; k < nrapidity; k++) {
        for (int l = 0; l < np; l++) {
            for (int m = 0; m < nphi; m++) {
                dNd2pTdphidy_eq[l][m][k] =
                    (photon_QGP_2_to_2->getPhotonSpMatrix_eq(l, m, k)
                     + photon_QGP_collinear->getPhotonSpMatrix_eq(l, m, k)
                     + photon_HG_meson->getPhotonSpMatrix_eq(l, m, k)
                     + photon_HG_omega->getPhotonSpMatrix_eq(l, m, k)
                     + photon_HG_rho_spectralfun->getPhotonSpMatrix_eq(l, m, k)
                     + photon_HG_pipiBremsstrahlung->getPhotonSpMatrix_eq(
                         l, m, k));

                dNd2pTdphidy[l][m][k] =
                    (photon_QGP_2_to_2->getPhotonSpMatrix_tot(l, m, k)
                     + photon_QGP_collinear->getPhotonSpMatrix_tot(l, m, k)
                     + photon_HG_meson->getPhotonSpMatrix_tot(l, m, k)
                     + photon_HG_omega->getPhotonSpMatrix_tot(l, m, k)
                     + photon_HG_rho_spectralfun->getPhotonSpMatrix_tot(l, m, k)
                     + photon_HG_pipiBremsstrahlung->getPhotonSpMatrix_tot(
                         l, m, k));
            }
        }
    }
}

void PhotonEmission::calPhoton_SpvnpT_individualchannel() {
    photon_QGP_2_to_2->calPhoton_SpvnpT_shell();
    photon_QGP_collinear->calPhoton_SpvnpT_shell();
    dilepton_QGPLO->calPhoton_SpvnpT_shell();
    dilepton_QGPNLO->calPhoton_SpvnpT_shell();
    photon_HG_meson->calPhoton_SpvnpT_shell();
    photon_HG_omega->calPhoton_SpvnpT_shell();
    photon_HG_rho_spectralfun->calPhoton_SpvnpT_shell();
    photon_HG_pipiBremsstrahlung->calPhoton_SpvnpT_shell();
    if (differential_flag == 1 || differential_flag >= 10) {
        photon_QGP_2_to_2->calPhoton_SpvnpT_dTdtau();
        photon_QGP_collinear->calPhoton_SpvnpT_dTdtau();
        photon_HG_meson->calPhoton_SpvnpT_dTdtau();
        photon_HG_omega->calPhoton_SpvnpT_dTdtau();
        photon_HG_rho_spectralfun->calPhoton_SpvnpT_dTdtau();
        photon_HG_pipiBremsstrahlung->calPhoton_SpvnpT_dTdtau();
    }
    if (differential_flag == 2 || differential_flag >= 10) {
        photon_QGP_2_to_2->calPhoton_SpvnpT_dxperpdtau();
        photon_QGP_collinear->calPhoton_SpvnpT_dxperpdtau();
        photon_HG_meson->calPhoton_SpvnpT_dxperpdtau();
        photon_HG_omega->calPhoton_SpvnpT_dxperpdtau();
        photon_HG_rho_spectralfun->calPhoton_SpvnpT_dxperpdtau();
        photon_HG_pipiBremsstrahlung->calPhoton_SpvnpT_dxperpdtau();
    }
    if (calHGIdFlag == 1) {
        photon_pirho->calPhoton_SpvnpT_shell();
        photon_KstarK->calPhoton_SpvnpT_shell();
        photon_piK->calPhoton_SpvnpT_shell();
        photon_piKstar->calPhoton_SpvnpT_shell();
        photon_pipi->calPhoton_SpvnpT_shell();
        photon_rhoK->calPhoton_SpvnpT_shell();
        photon_rho->calPhoton_SpvnpT_shell();
        photon_pirho_omegat->calPhoton_SpvnpT_shell();
    }
}

void PhotonEmission::outputPhotonSpvn() {
    photon_QGP_2_to_2->outputPhoton_SpvnpT_shell(output_path);
    photon_QGP_collinear->outputPhoton_SpvnpT_shell(output_path);
    dilepton_QGPLO->outputPhoton_SpvnpT_shell(output_path);
    dilepton_QGPNLO->outputPhoton_SpvnpT_shell(output_path);
    photon_HG_meson->outputPhoton_SpvnpT_shell(output_path);
    photon_HG_omega->outputPhoton_SpvnpT_shell(output_path);
    photon_HG_rho_spectralfun->outputPhoton_SpvnpT_shell(output_path);
    photon_HG_pipiBremsstrahlung->outputPhoton_SpvnpT_shell(output_path);
    if (differential_flag == 1 || differential_flag >= 10) {
        photon_QGP_2_to_2->outputPhoton_SpvnpTdTdtau(output_path);
        photon_QGP_collinear->outputPhoton_SpvnpTdTdtau(output_path);
        photon_QGP_2_to_2->output_photon_spectra_dTdtau(output_path);
        photon_QGP_collinear->output_photon_spectra_dTdtau(output_path);
        photon_HG_meson->outputPhoton_SpvnpTdTdtau(output_path);
        photon_HG_meson->output_photon_spectra_dTdtau(output_path);
        photon_HG_omega->outputPhoton_SpvnpTdTdtau(output_path);
        photon_HG_omega->output_photon_spectra_dTdtau(output_path);
        photon_HG_rho_spectralfun->outputPhoton_SpvnpTdTdtau(output_path);
        photon_HG_rho_spectralfun->output_photon_spectra_dTdtau(output_path);
        photon_HG_pipiBremsstrahlung->outputPhoton_SpvnpTdTdtau(output_path);
        photon_HG_pipiBremsstrahlung->output_photon_spectra_dTdtau(output_path);
    }
    if (differential_flag == 2 || differential_flag >= 10) {
        photon_QGP_2_to_2->outputPhoton_SpvnpTdxperpdtau(output_path);
        photon_QGP_collinear->outputPhoton_SpvnpTdxperpdtau(output_path);
        photon_HG_meson->outputPhoton_SpvnpTdxperpdtau(output_path);
        photon_HG_omega->outputPhoton_SpvnpTdxperpdtau(output_path);
        photon_HG_rho_spectralfun->outputPhoton_SpvnpTdxperpdtau(output_path);
        photon_HG_pipiBremsstrahlung->outputPhoton_SpvnpTdxperpdtau(
            output_path);
    }
    if (calHGIdFlag == 1) {
        photon_pirho->outputPhoton_SpvnpT_shell(output_path);
        photon_KstarK->outputPhoton_SpvnpT_shell(output_path);
        photon_piK->outputPhoton_SpvnpT_shell(output_path);
        photon_piKstar->outputPhoton_SpvnpT_shell(output_path);
        photon_pipi->outputPhoton_SpvnpT_shell(output_path);
        photon_rhoK->outputPhoton_SpvnpT_shell(output_path);
        photon_rho->outputPhoton_SpvnpT_shell(output_path);
        photon_pirho_omegat->outputPhoton_SpvnpT_shell(output_path);
    }

    outputPhoton_total_SpvnpT("photon_total");
}

void PhotonEmission::calPhoton_total_Spvn() {
    for (int i = 0; i < np; i++) {
        double p = photon_QGP_2_to_2->getPhotonp(i);
        double pweight = photon_QGP_2_to_2->getPhoton_pweight(i);
        for (int j = 0; j < nphi; j++) {
            double phi = photon_QGP_2_to_2->getPhotonphi(j);
            double phiweight = photon_QGP_2_to_2->getPhoton_phiweight(j);
            for (int k = 0; k < nrapidity; k++) {
                const double weight =
                    phiweight * photon_QGP_2_to_2->get_midrapidity_weight(k);
                if (weight == 0.) continue;
                dNd2pT_eq[i] += dNd2pTdphidy_eq[i][j][k] * weight;
                dNd2pT[i] += dNd2pTdphidy[i][j][k] * weight;
                for (int order = 0; order < norder; order++) {
                    vnpT_cos_eq[order][i] +=
                        (dNd2pTdphidy_eq[i][j][k] * cos(order * phi) * weight);
                    vnpT_cos[order][i] +=
                        (dNd2pTdphidy[i][j][k] * cos(order * phi) * weight);
                    vnpT_sin_eq[order][i] +=
                        (dNd2pTdphidy_eq[i][j][k] * sin(order * phi) * weight);
                    vnpT_sin[order][i] +=
                        (dNd2pTdphidy[i][j][k] * sin(order * phi) * weight);
                }
            }
        }
        dNdy_eq += dNd2pT_eq[i] * p * pweight;
        dNdy_tot += dNd2pT[i] * p * pweight;

        for (int order = 0; order < norder; order++) {
            vn_cos_eq[order] += vnpT_cos_eq[order][i] * p * pweight;
            vn_sin_eq[order] += vnpT_sin_eq[order][i] * p * pweight;
            vn_cos_tot[order] += vnpT_cos[order][i] * p * pweight;
            vn_sin_tot[order] += vnpT_sin[order][i] * p * pweight;

            vnpT_cos_eq[order][i] =
                normalize_harmonic(vnpT_cos_eq[order][i], dNd2pT_eq[i]);
            vnpT_cos[order][i] =
                normalize_harmonic(vnpT_cos[order][i], dNd2pT[i]);
            vnpT_sin_eq[order][i] =
                normalize_harmonic(vnpT_sin_eq[order][i], dNd2pT_eq[i]);
            vnpT_sin[order][i] =
                normalize_harmonic(vnpT_sin[order][i], dNd2pT[i]);
        }
        dNd2pT_eq[i] = dNd2pT_eq[i] / (2 * M_PI);
        dNd2pT[i] = dNd2pT[i] / (2 * M_PI);
    }
    for (int order = 1; order < norder; order++) {
        vn_cos_eq[order] = normalize_harmonic(vn_cos_eq[order], dNdy_eq);
        vn_sin_eq[order] = normalize_harmonic(vn_sin_eq[order], dNdy_eq);
        vn_cos_tot[order] = normalize_harmonic(vn_cos_tot[order], dNdy_tot);
        vn_sin_tot[order] = normalize_harmonic(vn_sin_tot[order], dNdy_tot);
    }
}

void PhotonEmission::outputPhoton_total_SpvnpT(string filename) {
    ostringstream filename_stream_eq_SpMatrix;
    ostringstream filename_stream_eq_Spvn;
    ostringstream filename_stream_SpMatrix;
    ostringstream filename_stream_Spvn;
    ostringstream filename_stream_inte_eq_Spvn;
    ostringstream filename_stream_inte_Spvn;

    filename_stream_eq_SpMatrix << output_path << filename
                                << "_eq_SpMatrix.dat";
    filename_stream_eq_Spvn << output_path << filename << "_eq_Spvn.dat";
    filename_stream_SpMatrix << output_path << filename << "_SpMatrix.dat";
    filename_stream_Spvn << output_path << filename << "_Spvn.dat";
    filename_stream_inte_eq_Spvn << output_path << filename
                                 << "_eq_Spvn_inte.dat";
    filename_stream_inte_Spvn << output_path << filename << "_Spvn_inte.dat";

    ofstream fphoton_eq_SpMatrix(filename_stream_eq_SpMatrix.str().c_str());
    ofstream fphoton_eq_Spvn(filename_stream_eq_Spvn.str().c_str());
    ofstream fphotonSpMatrix(filename_stream_SpMatrix.str().c_str());
    ofstream fphotonSpvn(filename_stream_Spvn.str().c_str());
    ofstream fphotoninte_eq_Spvn(filename_stream_inte_eq_Spvn.str().c_str());
    ofstream fphotoninteSpvn(filename_stream_inte_Spvn.str().c_str());

    for (int i = 0; i < nphi; i++) {
        double phi = photon_QGP_2_to_2->getPhotonphi(i);
        fphoton_eq_SpMatrix << phi << "  ";
        fphotonSpMatrix << phi << "  ";
        for (int j = 0; j < np; j++) {
            double temp_eq = 0.0;
            double temp_tot = 0.0;
            for (int k = 0; k < nrapidity; k++) {
                const double weight =
                    photon_QGP_2_to_2->get_midrapidity_weight(k);
                if (weight == 0.) continue;
                temp_eq += dNd2pTdphidy_eq[j][i][k] * weight;
                temp_tot += dNd2pTdphidy[j][i][k] * weight;
            }
            fphoton_eq_SpMatrix << scientific << setprecision(6) << setw(16)
                                << temp_eq << "  ";
            fphotonSpMatrix << scientific << setprecision(6) << setw(16)
                            << temp_tot << "  ";
        }
        fphoton_eq_SpMatrix << endl;
        fphotonSpMatrix << endl;
    }
    for (int i = 0; i < np; i++) {
        double pT = photon_QGP_2_to_2->getPhotonp(i);
        fphoton_eq_Spvn << scientific << setprecision(6) << setw(16) << pT
                        << "  " << dNd2pT_eq[i] << "  ";
        fphotonSpvn << scientific << setprecision(6) << setw(16) << pT << "  "
                    << dNd2pT[i] << "  ";
        for (int order = 1; order < norder; order++) {
            fphoton_eq_Spvn << scientific << setprecision(6) << setw(16)
                            << vnpT_cos_eq[order][i] << "  "
                            << vnpT_sin_eq[order][i] << "  "
                            << sqrt(
                                   pow(vnpT_cos_eq[order][i], 2)
                                   + pow(vnpT_sin_eq[order][i], 2))
                            << "  ";
            fphotonSpvn
                << scientific << setprecision(6) << setw(16)
                << vnpT_cos[order][i] << "  " << vnpT_sin[order][i] << "  "
                << sqrt(pow(vnpT_cos[order][i], 2) + pow(vnpT_sin[order][i], 2))
                << "  ";
        }
        fphoton_eq_Spvn << endl;
        fphotonSpvn << endl;
    }

    for (int order = 0; order < norder; order++) {
        fphotoninte_eq_Spvn
            << scientific << setprecision(6) << setw(16) << order << "   "
            << vn_cos_eq[order] << "   " << vn_sin_eq[order] << "   "
            << sqrt(pow(vn_cos_eq[order], 2) + pow(vn_sin_eq[order], 2))
            << endl;
        fphotoninteSpvn
            << scientific << setprecision(6) << setw(16) << order << "   "
            << vn_cos_tot[order] << "   " << vn_sin_tot[order] << "   "
            << sqrt(pow(vn_cos_tot[order], 2) + pow(vn_sin_tot[order], 2))
            << endl;
    }
}

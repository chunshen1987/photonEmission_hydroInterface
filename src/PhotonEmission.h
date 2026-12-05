#ifndef SRC_PHOTONEMISSION_H_
#define SRC_PHOTONEMISSION_H_

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "Hydroinfo_MUSIC.h"
#include "Hydroinfo_h5.h"
#include "ParameterReader.h"
#include "ThermalDilepton.h"
#include "ThermalPhoton.h"

class PhotonEmission {
  private:
    std::shared_ptr<ParameterReader> paraRdr;
    std::string output_path;

    int neta;
    int np, nphi, nrapidity;
    int dilepton_nRapidity_, nMInv_;

    double gridDx, gridDy, gridDtau;
    double gridX0, gridY0, gridTau0, gridTauf;
    int gridNx, gridNy;

    double T_dec, T_sw_high, T_sw_low;
    double T_cuthigh, T_cutlow;

    HydroReadMode hydro_mode;
    bool include_viscosity;
    int turn_off_transverse_flow;
    int turn_on_muB_;
    int calHGIdFlag;
    bool dilepton_enabled_;
    int dilepton_rate_order_;  // 0: LO, 1: NLO

    std::vector<double> Eq_localrest_Tb;
    std::vector<double> pi_photon_Tb;
    std::vector<double> bulkPi_Tb;
    std::vector<double> bulkPi_qgp_Tb;

    std::vector<double> dilepton_Eq_localrest_Tb;
    CellRateBuffer cell_rates;

    std::vector<ThermalPhoton *> qgp_channels, hadron_channels,
        individual_hadrons;
    void accumulateCell(
        double temperature, double muB, double tau, double x,
        const std::vector<double> &volume);

    // Momentum grids and work space for the MUSIC cell integrator.
    std::vector<double> music_pt, music_y, music_dilepton_y, music_mass;
    std::vector<double> music_sin_phi, music_cos_phi, music_volume;
    void prepareMusicCells();

    // photon production processes
    std::unique_ptr<ThermalPhoton> photon_QGP_2_to_2;
    std::unique_ptr<ThermalPhoton> photon_QGP_collinear;
    std::unique_ptr<ThermalPhoton> photon_HG_meson;
    std::unique_ptr<ThermalPhoton> photon_HG_omega;
    std::unique_ptr<ThermalPhoton> photon_HG_rho_spectralfun;
    std::unique_ptr<ThermalPhoton> photon_HG_pipiBremsstrahlung;

    std::unique_ptr<ThermalPhoton> photon_pirho;
    std::unique_ptr<ThermalPhoton> photon_KstarK;
    std::unique_ptr<ThermalPhoton> photon_piK;
    std::unique_ptr<ThermalPhoton> photon_piKstar;
    std::unique_ptr<ThermalPhoton> photon_pipi;
    std::unique_ptr<ThermalPhoton> photon_rhoK;
    std::unique_ptr<ThermalPhoton> photon_rho;
    std::unique_ptr<ThermalPhoton> photon_pirho_omegat;

    // QGP dilepton channel: LO or NLO rate, or none if dileptons are off.
    std::unique_ptr<ThermalDilepton> dilepton_;

    // Fill the per-momentum tables of one cell with flow (ux, uy, uz) and
    // the Cartesian shear stress pi_tz, then accumulate its emission.
    void accumulateMusicCell(
        const fluidCell_3D_new &cell, double ux, double uy, double uz,
        const double (&pi_tz)[4][4], double tau_local, double x_local,
        double volume, double rapidity_shift);

  public:
    PhotonEmission(std::shared_ptr<ParameterReader> paraRdr_in);

    void set_hydroGridinfo();
    void print_hydroGridinfo();
    void InitializePhotonEmissionRateTables();
    void calPhotonemission(
        void *hydroinfo_ptr_in, double *eta_ptr, double *etaweight_ptr);
    void calPhotonemission_3d(void *hydroinfo_ptr_in);
    // Screen a cell's temperature in GeV before preparing its other fields.
    bool acceptsMusicTemperature(double temperature) const;
    // Accumulate one cell at tau (fm/c) and x (fm). The caller selects the
    // emission region and supplies the four-volume in fm^4, including the
    // Milne tau factor and any spacetime rapidity quadrature weight.
    // Momentum rapidities are evaluated in the Cartesian frame of the cell
    // as y - rapidity_shift. Supply zero when the cell is in the lab frame.
    // The cell's pi11 ... pi23 give the shear stress in the fluid rest frame.
    void addMusicCell(
        const fluidCell_3D_new &cell, double tau, double x, double volume,
        double rapidity_shift = 0.);
    // The same, with the shear stress pi^{mu nu}/(e + P) given in the cell's
    // Cartesian frame, upper indices, in the order tt, tx, ty, tz, xx, xy,
    // xz, yy, yz, zz. It must be transverse to the flow and traceless. This
    // skips the boost from the rest frame. The cell's pi11 ... pi23 are not
    // used.
    void addMusicCell(
        const fluidCell_3D_new &cell, const std::array<double, 10> &pi,
        double tau, double x, double volume, double rapidity_shift = 0.);
    void outputPhotonSpvn();
};

#endif  // SRC_PHOTONEMISSION_H_

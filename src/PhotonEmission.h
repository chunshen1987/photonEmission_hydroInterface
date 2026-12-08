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

    // Largest |y - Y| evaluated between a photon or dilepton momentum
    // rapidity y and the longitudinal flow rapidity Y of a cell; the rates
    // fall off exponentially in it. Nonpositive values evaluate every pair.
    double delta_y_max_;
    bool keepsRapidityPair(double y, double cell_rapidity) const {
        return delta_y_max_ <= 0.
               || std::abs(y - cell_rapidity) <= delta_y_max_;
    }

    // Scratch for one cell: the rapidity pairs it emits into, the
    // local-rest-frame energies and shear and bulk inputs on the momentum
    // grid of each pair, and the rates.
    struct CellWorkspace {
        RapidityPairs photon_pairs;
        RapidityPairs dilepton_pairs;
        std::vector<double> energy;
        std::vector<double> shear;
        std::vector<double> hadron_bulk;
        std::vector<double> qgp_bulk;
        std::vector<double> dilepton_energy;
        // exp(-E/T) for the dilepton grid, for channels that use it, and
        // what fillDileptonBoltzmann needs to build it: the cell's flow
        // u_mu and the spacetime rapidity of each pair's eta node.
        std::vector<double> dilepton_boltzmann;
        std::vector<double> boltzmann_longitudinal, boltzmann_transverse;
        double flow_u_mu_low[4];
        const double *eta_nodes;
        CellRateBuffer rates;
    };
    // One workspace per OpenMP thread. Each thread also accumulates into
    // its own slot of every channel; mergeThreadResults() sums the slots.
    int thread_count_;
    std::vector<CellWorkspace> workspaces_;
    // Size the per-pair buffers for the given numbers of pairs.
    void resizeWorkspace(
        CellWorkspace &workspace, std::size_t photon_pairs,
        std::size_t dilepton_pairs) const;
    int threadSlot() const;
    void mergeThreadResults();
    // Fill workspace.dilepton_boltzmann for the energies in
    // workspace.dilepton_energy at the given temperature.
    void fillDileptonBoltzmann(
        CellWorkspace &workspace, const RapidityPairs &dilepton_pairs,
        double temperature) const;

    std::vector<ThermalPhoton *> qgp_channels, hadron_channels,
        individual_hadrons;
    void accumulateCell(
        double temperature, double muB, double tau, double x,
        const RapidityPairs &photon_pairs, const RapidityPairs &dilepton_pairs,
        CellWorkspace &workspace, int slot);

    // Momentum grids for the MUSIC cell integrator, shared by all threads.
    std::vector<double> music_pt, music_y, music_dilepton_y, music_mass;
    std::vector<double> music_sin_phi, music_cos_phi;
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
    // With delta_y_max > 0, only momentum rapidities within delta_y_max of
    // the cell's flow rapidity rapidity_shift + asinh(u^z / u_perp) are
    // evaluated, where u_perp = sqrt(1 + u_x^2 + u_y^2).
    // The cell's pi11 ... pi23 give the shear stress in the fluid rest frame.
    // Cells may be added concurrently from the threads of one OpenMP
    // parallel region of at most as many threads as omp_get_max_threads()
    // returned when this object was constructed.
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
    // Merges the per-thread moments, then writes the observables.
    void outputPhotonSpvn();
};

#endif  // SRC_PHOTONEMISSION_H_

// Hydroinfo_MUSIC.h is a part of the MARTINI event generator.
// Copyright (C) 2009 Bjoern Schenke.
// MARTINI is licenced under the GNU GPL version 2, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// This file contains routines to read in hydro data from files and functions
// that return interpolated data at a given space-time point

#ifndef SRC_HYDROINFO_MUSIC_H_
#define SRC_HYDROINFO_MUSIC_H_

#include <cstddef>
#include <string>
#include <vector>

#include "data_struct.h"

class Hydroinfo_MUSIC {
  private:
    double tau0_ = 0.;
    double tau_max_ = 0.;
    double dtau_ = 0.;
    double x_min_ = 0.;
    double y_min_ = 0.;
    double eta_min_ = 0.;
    double dx_ = 0.;
    double dy_ = 0.;
    double deta_ = 0.;
    int nx_ = 0;
    int ny_ = 0;
    int neta_ = 0;
    int nt_ = 0;
    bool boost_invariant_ = false;

    std::vector<fluidCell_3D_new> cells_;
    // An entry of zero marks an unrecorded cell. Other entries are one-based.
    std::vector<std::size_t> cell_indices_;

    std::size_t grid_index(int itau, int ix, int iy, int ieta) const;
    void build_index();
    void read_evolution_file();

  public:
    double get_hydro_tau_max() const { return tau_max_; }
    double get_hydro_tau0() const { return tau0_; }
    double get_hydro_dtau() const { return dtau_; }
    double get_hydro_dx() const { return dx_; }
    double get_hydro_dy() const { return dy_; }
    double get_hydro_deta() const { return deta_; }
    double get_hydro_x_min() const { return x_min_; }
    double get_hydro_eta_min() const { return eta_min_; }
    std::size_t get_number_of_fluid_cells_3d() const { return cells_.size(); }

    bool isBoostInvariant() const { return boost_invariant_; }

    void readHydroData(HydroReadMode read_mode);
    void getHydroValues(
        double x, double y, double z, double t, fluidCell *info);
    // getHydroValues builds its lookup index on first use. Call this before
    // querying from several threads.
    void prepareInterpolation();
    void get_hydro_cell_info_3d(
        std::size_t cell_id, fluidCell_3D_new &info) const;
    void output_temperature_evolution(std::string filename_base);
};

#endif  // SRC_HYDROINFO_MUSIC_H_

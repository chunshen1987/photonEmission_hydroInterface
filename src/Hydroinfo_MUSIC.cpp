// Hydroinfo_MUSIC.cpp is a part of the MARTINI event generator.
// Copyright (C) 2009-2010 Bjoern Schenke.
// MARTINI is licenced under the GNU GPL version 2, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// This file contains routines to read in hydro data from files and functions
// that return interpolated data at a given space-time point

#include "Hydroinfo_MUSIC.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {
const char evolution_file[] = "results/evolution_all_xyeta.dat";

int grid_integer(float value, const char *field) {
    if (!std::isfinite(value) || value < 0. || std::floor(value) != value
        || static_cast<double>(value) >= std::numeric_limits<int>::max()) {
        throw std::runtime_error(std::string("Invalid MUSIC ") + field);
    }
    return static_cast<int>(value);
}

int binary_flag(float value, const char *field) {
    if (value != 0. && value != 1.) {
        throw std::runtime_error(std::string("Invalid MUSIC ") + field);
    }
    return static_cast<int>(value);
}

struct GridInterval {
    int lower;
    int upper;
    double fraction;
};

GridInterval interval(double position, int count) {
    const double bounded =
        std::max(0., std::min(position, static_cast<double>(count - 1)));
    const int lower = static_cast<int>(bounded);
    return {lower, std::min(lower + 1, count - 1), bounded - lower};
}

bool inside_grid(double position, int count) {
    // Allow for rounding of the coordinates and spacings in the float header.
    constexpr double tolerance = 1e-5;
    return position >= -tolerance && position <= count - 1 + tolerance;
}
}  // namespace

void Hydroinfo_MUSIC::readHydroData(HydroReadMode read_mode) {
    if (read_mode != HydroReadMode::Music) {
        throw std::invalid_argument("MUSIC requires hydro_flag=2.");
    }
    Hydroinfo_MUSIC loaded;
    loaded.read_evolution_file();
    *this = std::move(loaded);
}

void Hydroinfo_MUSIC::read_evolution_file() {
    std::ifstream input(evolution_file, std::ios::binary | std::ios::ate);
    if (!input) {
        throw std::runtime_error(std::string("Cannot open ") + evolution_file);
    }
    const std::streamoff bytes = input.tellg();
    input.seekg(0);
    // The current format appends the Q/S flag after the original 16 fields.
    std::array<float, 16> header;
    const auto header_bytes =
        static_cast<std::streamoff>(header.size() * sizeof(float));
    if (!input.read(reinterpret_cast<char *>(header.data()), header_bytes)) {
        throw std::runtime_error("Incomplete MUSIC evolution header.");
    }

    const int header_nx = grid_integer(header[2], "x dimension");
    const int header_ny = grid_integer(header[5], "y dimension");
    const int header_neta = grid_integer(header[8], "eta dimension");
    const int baryon = binary_flag(header[11], "baryon flag");
    const int shear = binary_flag(header[12], "shear flag");
    const int bulk = binary_flag(header[13], "bulk flag");
    const int diffusion = binary_flag(header[14], "diffusion flag");
    const int fields = grid_integer(header[15], "record length");
    const int base_fields = 11 + 2 * baryon + 5 * shear + bulk + 3 * diffusion;
    if (fields != base_fields && fields != base_fields + 4) {
        throw std::runtime_error("Invalid MUSIC evolution record length.");
    }
    const auto float_bytes = static_cast<std::streamoff>(sizeof(float));
    const auto record_bytes = fields * float_bytes;
    auto data_bytes = bytes - header_bytes;

    // For a valid record width the two possible header sizes have different
    // remainders, even for files with no cells above the producer's cutoff.
    if (data_bytes >= float_bytes
        && (data_bytes - float_bytes) % record_bytes == 0) {
        float qs_flag;
        if (!input.read(reinterpret_cast<char *>(&qs_flag), sizeof(qs_flag))
            || fields != base_fields + 4 * binary_flag(qs_flag, "Q/S flag")) {
            throw std::runtime_error("Invalid MUSIC charge fields in header.");
        }
        data_bytes -= float_bytes;
    } else if (fields != base_fields || data_bytes % record_bytes != 0) {
        throw std::runtime_error(
            "Invalid MUSIC evolution layout. Expected "
            "output_evolution_data=2.");
    }

    tau0_ = header[0];
    dtau_ = header[1];
    dx_ = header[3];
    x_min_ = header[4];
    dy_ = header[6];
    y_min_ = header[7];
    deta_ = header[9];
    eta_min_ = header[10];
    if (!std::isfinite(tau0_) || tau0_ < 0. || !std::isfinite(dtau_)
        || dtau_ <= 0. || !std::isfinite(dx_) || dx_ <= 0.
        || !std::isfinite(dy_) || dy_ <= 0. || !std::isfinite(deta_)
        || deta_ < 0. || !std::isfinite(x_min_) || !std::isfinite(y_min_)
        || !std::isfinite(eta_min_)) {
        throw std::runtime_error("Invalid MUSIC evolution grid coordinates.");
    }

    nx_ = std::max(1, header_nx);
    ny_ = std::max(1, header_ny);
    neta_ = std::max(1, header_neta);
    nt_ = 1;
    cells_.reserve(static_cast<std::size_t>(data_bytes / record_bytes));
    std::vector<float> row(fields);
    for (std::streamoff offset = 0; offset < data_bytes;
         offset += record_bytes) {
        if (!input.read(reinterpret_cast<char *>(row.data()), record_bytes)) {
            throw std::runtime_error("Incomplete MUSIC evolution cell record.");
        }
        fluidCell_3D_new cell;
        cell.itau = grid_integer(row[0], "proper-time index");
        cell.ix = grid_integer(row[1], "x index");
        cell.iy = grid_integer(row[2], "y index");
        cell.ieta = grid_integer(row[3], "eta index");
        if (cell.ix > header_nx || cell.iy > header_ny
            || cell.ieta > header_neta) {
            throw std::runtime_error(
                "MUSIC cell index exceeds the output grid.");
        }

        // The writer divides grid sizes by the stride, then visits every
        // stride-th point. The final point can have index equal to that count.
        nx_ = std::max(nx_, cell.ix + 1);
        ny_ = std::max(ny_, cell.iy + 1);
        neta_ = std::max(neta_, cell.ieta + 1);
        nt_ = std::max(nt_, cell.itau + 1);
        cell.enthalpy = row[4] + row[5];
        cell.temperature = row[6];
        cell.cs2 = row[7];
        cell.ux = row[8];
        cell.uy = row[9];
        cell.uz = row[10];

        if (baryon) cell.muB = row[12];
        const int shear_start = 11 + 2 * baryon;
        if (shear) {
            cell.pi11 = row[shear_start];
            cell.pi12 = row[shear_start + 1];
            cell.pi13 = row[shear_start + 2];
            cell.pi22 = row[shear_start + 3];
            cell.pi23 = row[shear_start + 4];
        }
        if (bulk) cell.bulkPi = row[shear_start + 5 * shear];
        // Diffusion and Q/S fields follow bulk pressure. The emission rates
        // currently use the baryon chemical potential from this record.
        cells_.push_back(cell);
    }

    // MUSIC writes boost-invariant output at eta = 0. A single sampled plane
    // away from zero still represents a finite 3D cell.
    boost_invariant_ = neta_ == 1 && eta_min_ == 0.;
    if (!boost_invariant_ && deta_ <= 0.) {
        throw std::runtime_error("Nonpositive eta spacing in 3D MUSIC output.");
    }
    tau_max_ = tau0_ + dtau_ * (nt_ - 1);
}

std::size_t Hydroinfo_MUSIC::grid_index(
    int itau, int ix, int iy, int ieta) const {
    return ((static_cast<std::size_t>(itau) * neta_ + ieta) * ny_ + iy) * nx_
           + ix;
}

void Hydroinfo_MUSIC::build_index() {
    std::size_t size = 1;
    for (const int count : {nt_, nx_, ny_, neta_}) {
        if (size > cell_indices_.max_size() / count) {
            throw std::runtime_error("MUSIC interpolation grid is too large.");
        }
        size *= count;
    }
    cell_indices_.assign(size, 0);
    for (std::size_t i = 0; i < cells_.size(); ++i) {
        const auto &cell = cells_[i];
        cell_indices_[grid_index(cell.itau, cell.ix, cell.iy, cell.ieta)] =
            i + 1;
    }
}

void Hydroinfo_MUSIC::prepareInterpolation() {
    if (!cells_.empty() && cell_indices_.empty()) build_index();
}

void Hydroinfo_MUSIC::getHydroValues(
    double x, double y, double z, double t, fluidCell *info) {
    *info = fluidCell {};
    if (cells_.empty() || t <= std::abs(z)) return;

    const double tau = std::sqrt((t - z) * (t + z));
    const double eta = 0.5 * std::log((t + z) / (t - z));
    const double gx = (x - x_min_) / dx_;
    const double gy = (y - y_min_) / dy_;
    const double gt = (tau - tau0_) / dtau_;
    const double ge = boost_invariant_ ? 0. : (eta - eta_min_) / deta_;
    if (!inside_grid(gx, nx_) || !inside_grid(gy, ny_) || !inside_grid(gt, nt_)
        || !inside_grid(ge, neta_)) {
        return;
    }
    if (cell_indices_.empty()) build_index();

    const auto ix = interval(gx, nx_);
    const auto iy = interval(gy, ny_);
    const auto it = interval(gt, nt_);
    const auto ie = interval(ge, neta_);
    const int x_indices[] = {ix.lower, ix.upper};
    const int y_indices[] = {iy.lower, iy.upper};
    const int t_indices[] = {it.lower, it.upper};
    const int eta_indices[] = {ie.lower, ie.upper};
    const double x_weights[] = {1. - ix.fraction, ix.fraction};
    const double y_weights[] = {1. - iy.fraction, iy.fraction};
    const double t_weights[] = {1. - it.fraction, it.fraction};
    const double eta_weights[] = {1. - ie.fraction, ie.fraction};

    fluidCell_3D_new sample;
    for (int jt = 0; jt < 2; ++jt) {
        for (int je = 0; je < 2; ++je) {
            for (int jy = 0; jy < 2; ++jy) {
                for (int jx = 0; jx < 2; ++jx) {
                    const double weight = t_weights[jt] * eta_weights[je]
                                          * y_weights[jy] * x_weights[jx];
                    if (weight == 0.) continue;
                    const auto index = cell_indices_[grid_index(
                        t_indices[jt], x_indices[jx], y_indices[jy],
                        eta_indices[je])];
                    if (index != 0)
                        sample = sample + cells_[index - 1] * weight;
                }
            }
        }
    }

    const double ux = sample.ux;
    const double uy = sample.uy;
    const double uz = sample.uz;
    const double ut = std::sqrt(1. + ux * ux + uy * uy + uz * uz);
    info->vx = ux / ut;
    info->vy = uy / ut;
    info->vz = uz / ut;
    info->temperature = sample.temperature;
    info->muB = sample.muB;
    info->bulkEnthalpy = sample.enthalpy;
    info->cs2 = sample.cs2;
    info->ed = 1.;  // MUSIC shear in this file is already normalized by e + P.
    info->bulkPi = sample.bulkPi;

    const double boost[4][4] = {
        {ut, ux, uy, uz},
        {ux, 1. + ux * ux / (ut + 1.), ux * uy / (ut + 1.),
         ux * uz / (ut + 1.)},
        {uy, ux * uy / (ut + 1.), 1. + uy * uy / (ut + 1.),
         uy * uz / (ut + 1.)},
        {uz, ux * uz / (ut + 1.), uy * uz / (ut + 1.),
         1. + uz * uz / (ut + 1.)}};
    const double shear[3][3] = {
        {sample.pi11, sample.pi12, sample.pi13},
        {sample.pi12, sample.pi22, sample.pi23},
        {sample.pi13, sample.pi23, -sample.pi11 - sample.pi22}};
    for (int mu = 0; mu < 4; ++mu) {
        for (int nu = mu; nu < 4; ++nu) {
            double component = 0.;
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    component +=
                        boost[mu][a + 1] * shear[a][b] * boost[nu][b + 1];
                }
            }
            info->pi[mu][nu] = info->pi[nu][mu] = component;
        }
    }
}

void Hydroinfo_MUSIC::get_hydro_cell_info_3d(
    std::size_t cell_id, fluidCell_3D_new &info) const {
    info = cells_.at(cell_id);
}

void Hydroinfo_MUSIC::output_temperature_evolution(std::string filename_base) {
    for (int i = 0; i + 1 < nt_; ++i) {
        const double tau = tau0_ + i * dtau_;
        std::ostringstream filename;
        filename << filename_base << "_tau_" << tau << ".dat";
        std::ofstream output(filename.str());
        for (int ix = 0; ix < nx_; ++ix) {
            for (int iy = 0; iy < ny_; ++iy) {
                fluidCell info;
                getHydroValues(
                    x_min_ + ix * dx_, y_min_ + iy * dy_, 0., tau, &info);
                output << std::scientific << std::setw(16)
                       << std::setprecision(8) << info.temperature << "   ";
            }
            output << '\n';
        }
    }
}

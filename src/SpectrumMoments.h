#ifndef SRC_SPECTRUMMOMENTS_H_
#define SRC_SPECTRUMMOMENTS_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "gauss_quadrature.h"

// The driver reuses these buffers across channels for one cell's rate grid.
using CellRateBuffer = std::array<std::vector<double>, 3>;

struct FourierMoment {
    double cosine = 0.;
    double sine = 0.;

    void add(const FourierMoment &other, double weight = 1.) {
        cosine += weight * other.cosine;
        sine += weight * other.sine;
    }

    FourierMoment normalized(double yield) const {
        FourierMoment result;
        if (yield != 0.) {
            result.cosine = cosine / yield;
            result.sine = sine / yield;
        }
        return result;
    }
};

// Order zero stores the azimuthal integral in its cosine component. Higher
// orders store the unnormalized Fourier numerators for the same bin.
template <std::size_t Components>
class SpectrumMoments {
  public:
    using Moments = std::array<FourierMoment, Components>;

    void resize(std::size_t bins, int orders) {
        orders_ = orders;
        data_.assign(bins * orders, Moments {});
    }

    void clear() { std::fill(data_.begin(), data_.end(), Moments {}); }
    int orders() const { return orders_; }

    Moments &at(std::size_t bin, int order) {
        return data_[bin * orders_ + order];
    }

    const Moments &at(std::size_t bin, int order) const {
        return data_[bin * orders_ + order];
    }

    void add(const SpectrumMoments &other) {
        for (std::size_t i = 0; i < data_.size(); ++i) {
            for (std::size_t channel = 0; channel < Components; ++channel) {
                data_[i][channel].add(other.data_[i][channel]);
            }
        }
    }

  private:
    int orders_ = 0;
    std::vector<Moments> data_;
};

class AzimuthalQuadrature {
  public:
    void reset(int nodes, int orders) {
        if (nodes < 1 || orders < 1) {
            throw std::invalid_argument("nphi and norder must be positive.");
        }
        angles_.resize(nodes);
        weights_.resize(nodes);
        gauss_quadrature(
            nodes, 1, 0., 0., 0., 2. * M_PI, angles_.data(), weights_.data());
        moments_.resize(static_cast<std::size_t>(nodes) * orders);
        for (int j = 0; j < nodes; ++j) {
            for (int n = 0; n < orders; ++n) {
                auto &entry = moments_[j * orders + n];
                entry.cosine = weights_[j] * std::cos(n * angles_[j]);
                entry.sine = weights_[j] * std::sin(n * angles_[j]);
            }
        }
    }

    double angle(int node) const { return angles_[node]; }
    double weight(int node) const { return weights_[node]; }

    template <std::size_t Components>
    void add(
        SpectrumMoments<Components> &spectrum, std::size_t bin, int node,
        const std::array<double, Components> &yield) const {
        const int orders = spectrum.orders();
        for (int n = 0; n < orders; ++n) {
            const auto &basis = moments_[node * orders + n];
            auto &moment = spectrum.at(bin, n);
            for (std::size_t channel = 0; channel < Components; ++channel) {
                moment[channel].add(basis, yield[channel]);
            }
        }
    }

  private:
    std::vector<double> angles_;
    std::vector<double> weights_;
    std::vector<FourierMoment> moments_;
};

#endif  // SRC_SPECTRUMMOMENTS_H_

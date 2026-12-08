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

// The (momentum rapidity, spacetime rapidity) pairs that one cell emits
// into. Pair s fills block s of the cell's rate grid and adds weight[s]
// times its rates to momentum rapidity bin bin[s]. node[s] is the index of
// the spacetime rapidity node. Pairs that the rapidity cut removes are left
// out, so their rates are never computed.
struct RapidityPairs {
    std::vector<int> bin;
    std::vector<int> node;
    std::vector<double> weight;

    void clear() {
        bin.clear();
        node.clear();
        weight.clear();
    }
    void add(int rapidity_bin, int eta_node, double volume) {
        bin.push_back(rapidity_bin);
        node.push_back(eta_node);
        weight.push_back(volume);
    }
    std::size_t size() const { return bin.size(); }
};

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

// Transverse-momentum nodes and weights for integrals over [p_i, p_f].
// For p_i > 0 the rule is Gauss-Legendre in u = ln(p), so the weights
// include the Jacobian dp = p du. Spectra fall roughly exponentially in p,
// which is much smoother in ln(p). For smooth spectra about 15 log nodes
// match 20 linear Gauss-Legendre nodes; see
// docs/2026-12-04-momentum-quadrature.md for the accuracy of the defaults.
// A nonpositive lower limit falls back to Gauss-Legendre in p.
inline void transverse_momentum_quadrature(
    int nodes, double p_i, double p_f, std::vector<double> &p,
    std::vector<double> &weight) {
    if (nodes < 1 || p_f <= p_i) {
        throw std::invalid_argument(
            "np must be positive and photon_q_f must exceed photon_q_i.");
    }
    p.resize(nodes);
    weight.resize(nodes);
    if (p_i <= 0.) {
        gauss_quadrature(nodes, 1, 0., 0., p_i, p_f, p.data(), weight.data());
        return;
    }
    gauss_quadrature(
        nodes, 1, 0., 0., std::log(p_i), std::log(p_f), p.data(),
        weight.data());
    for (int i = 0; i < nodes; ++i) {
        p[i] = std::exp(p[i]);
        weight[i] *= p[i];
    }
}

// Uniform (trapezoidal) rule on the periodic interval [0, 2 pi). It
// integrates every Fourier mode with |k| < nodes exactly, so the computed
// harmonic n is contaminated only by harmonics k*nodes +- n of the spectrum,
// which decay exponentially in k for smooth spectra. Gauss-Legendre nodes
// treat the endpoints as a boundary and need about twice as many points for
// the same accuracy. Integrands with kinks in phi (the per-cell delta-f
// regulator in the restricted totals) converge algebraically for both rules.
// Requiring nodes > 2 (orders - 1) keeps the computed orders from aliasing onto
// one another.
class AzimuthalQuadrature {
  public:
    void reset(int nodes, int orders) {
        if (nodes < 1 || orders < 1) {
            throw std::invalid_argument("nphi and norder must be positive.");
        }
        if (nodes < 2 * orders - 1) {
            throw std::invalid_argument(
                "nphi must be at least 2*norder - 1 to resolve the requested "
                "harmonics.");
        }
        angles_.resize(nodes);
        weights_.assign(nodes, 2. * M_PI / nodes);
        for (int j = 0; j < nodes; ++j) {
            angles_[j] = 2. * M_PI * j / nodes;
        }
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

    // add() for nodes 0, 1, ..., nodes - 1 of one bin, with yields[j] for
    // node j. Each moment receives its terms in the same order as from
    // successive add() calls, so the sums are identical, but it stays in a
    // local copy while the nodes are added.
    template <std::size_t Components>
    void addNodes(
        SpectrumMoments<Components> &spectrum, std::size_t bin,
        const std::array<double, Components> *yields) const {
        const int orders = spectrum.orders();
        const int nodes = static_cast<int>(angles_.size());
        for (int n = 0; n < orders; ++n) {
            auto moment = spectrum.at(bin, n);
            for (int j = 0; j < nodes; ++j) {
                const auto &basis = moments_[j * orders + n];
                for (std::size_t channel = 0; channel < Components; ++channel) {
                    moment[channel].add(basis, yields[j][channel]);
                }
            }
            spectrum.at(bin, n) = moment;
        }
    }

  private:
    std::vector<double> angles_;
    std::vector<double> weights_;
    std::vector<FourierMoment> moments_;
};

#endif  // SRC_SPECTRUMMOMENTS_H_

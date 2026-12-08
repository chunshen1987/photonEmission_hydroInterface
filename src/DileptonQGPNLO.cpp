#include "DileptonQGPNLO.h"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_fermi_dirac.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Arsenal.h"
#include "data_struct.h"

using namespace std;
using PhysConsts::alphaEM;
using PhysConsts::hbarC;

using ARSENAL::createA4DMatrix;
using ARSENAL::deleteA4DMatrix;

void error_handler_nlo(
    const char *reason, const char *file, int line, int gsl_errno) {
    // fprintf(stderr, "GSL ERROR: %s:%d: %s (error code: %d)\n", file, line,
    // reason, gsl_errno);
}
DileptonQGPNLO::DileptonQGPNLO(
    std::shared_ptr<ParameterReader> paraRdr_in, std::string emissionProcess)
    : ThermalDilepton {paraRdr_in, emissionProcess} {
    ratePath_ = paraRdr_in->getRatePath();
    readInEmissionTables(emissionProcess);
    // The GSL error handler is process-global. Install it here, before any
    // rate is evaluated, so the threads of the cell loop do not write it.
    gsl_set_error_handler(&error_handler_nlo);
    prefac1_ = (2. / 3.) * pow(hbarC, -4.) * pow(alphaEM, 2.);
    prefac2_ = 3. * pow(M_PI, 3.);
}

DileptonQGPNLO::~DileptonQGPNLO() {
    if (getRateTableFlag()) {
        deleteA4DMatrix(
            rateRhoT, alphaS_list.size(), muoverT_list.size(),
            MoverT_list.size());
        deleteA4DMatrix(
            rateRhoL, alphaS_list.size(), muoverT_list.size(),
            MoverT_list.size());
    }
}

/*--------------------------------------------------------------------*/
// some pQCD results

double DileptonQGPNLO::nF(double x) {
    double e = exp(-x);
    return e / (1. + e);
}

double DileptonQGPNLO::nB(double x) {
    double e = exp(-x);
    return e / (1. - e);
};

// double DileptonQGPNLO::l1f(double x) { return +gsl_sf_fermi_dirac_0(-x); }

// double DileptonQGPNLO::l2f(double x) { return -gsl_sf_fermi_dirac_1(-x); }

// double DileptonQGPNLO::l3f(double x) { return -gsl_sf_fermi_dirac_2(-x); }

double DileptonQGPNLO::l1f(double x) {
    gsl_sf_result result;
    int status = gsl_sf_fermi_dirac_0_e(-x, &result);

    if (status != GSL_SUCCESS) {
        // printf("An error occurred: %f\n", result.val);
        // not printf, set result.val=0.0
    }
    return result.val;
}
double DileptonQGPNLO::l2f(double x) {
    gsl_sf_result result;
    int status = gsl_sf_fermi_dirac_1_e(-x, &result);

    if (status != GSL_SUCCESS) {
        // printf("An error occurred: %f\n", result.val);
        // not printf, set result.val=0.0
    }
    return -result.val;
}
double DileptonQGPNLO::l3f(double x) {
    gsl_sf_result result;
    int status = gsl_sf_fermi_dirac_2_e(-x, &result);
    if (status != GSL_SUCCESS) {
        // printf("An error occurred: %f\n", result.val);
        // not printf, set result.val=0.0
    }

    return -result.val;
}

void DileptonQGPNLO::rho_LO(
    double o, double k, double mu, double &rT, double &rL) {
    if (rho_LO_small_k(o, k, mu, rT, rL)) return;
    // leading order result, see (2.4) of 1910.09567
    // (mu dependence not actually published yet...)
    double rV, r00;
    double K2 = o * o - k * k;  // note: omega, k are in units of T!
    double kp = .5 * (o + k), km = .5 * std::abs(o - k);
    double somk = 1;
    if ((o - k) < 0) somk = -1;

    rV = l1f(kp + mu) + l1f(kp - mu) - l1f(km + mu) - l1f(km - mu);
    rV = rV / k + .5 * (somk + 1.);
    rV *= K2 * 3. * OOFP;

    r00 = l3f(kp + mu) + l3f(kp - mu) - l3f(km + mu) - l3f(km - mu);
    r00 = r00 * 2. / k + l2f(kp + mu) + l2f(kp - mu)
          + somk * (l2f(km + mu) + l2f(km - mu));
    r00 = r00 * 6. + .5 * k * k * (somk + 1.);
    r00 *= -OOFP;

    rL = -K2 * r00 / (k * k);
    rT = .5 * (rV - rL);
}

double DileptonQGPNLO::rhoV_AMY(
    double alpha, double mu, double k) {  // (1.9) and (1.10) of hep-ph/0111107
    double nf = 3.;
    double Cf = (Nc * Nc - 1) / (2. * Nc);
    double minf2, fcol, f2t2;
    minf2 = 4. * M_PI * alpha * (Cf / 4.) * (1. + 1. * mu * mu / (M_PI * M_PI));
    f2t2 = .041 / k - .3615 + 1.01 * exp(-1.35 * k);
    fcol = sqrt(1. + nf / 6.)
           * (.548 * log(12.28 + 1. / k) * pow(k, -1.5)
              + .133 * k / sqrt(1. + k / 16.27));

    return .5 * (Nc / M_PI) * minf2 * (1. - nF(k - mu) - nF(k + mu))
           * (-.5 * log(minf2) + .5 * log(2. * k) + f2t2 + fcol);
}

void DileptonQGPNLO::rho_OPE(
    double o, double k, double alpha, double mu, double &rT, double &rL) {
    // operator product expansion, see appendix D of 1910.07552
    // (mu dependence not actually published yet...)
    double K2 = o * o - k * k;  // note: omega, k are in units of T!
    double coeff = 1. + 96. * mu * mu * OOFP * OOFP + 768. * pow(mu * OOFP, 4);
    // = T^4 + (6/pi^2).T^2.mu^2 + (3/pi^4).mu^4 )
    rT = OOFP * K2;
    rL = OOFP * K2;
    rT += alpha * (4. * OOFP * OOFP * K2 + coeff / (OOFP * OOFP * 27. * K2));
    rL += alpha
          * (4. * OOFP * OOFP * K2
             + coeff * (o * o + k * k) / (OOFP * OOFP * 27. * K2 * K2));
}

int DileptonQGPNLO::getIdx(
    double xval, const std::vector<double> &xTable) const {
    // The lower node of the interval holding xval in the increasing table,
    // clamped to [0, size - 2]: one less than the number of nodes <= xval.
    // The search has no data-dependent branches.
    const double *first = xTable.data();
    std::size_t len = xTable.size();
    while (len > 1) {
        const std::size_t half = len / 2;
        first = first[half - 1] <= xval ? first + half : first;
        len -= half;
    }
    const int below =
        static_cast<int>(first - xTable.data()) + (*first <= xval ? 1 : 0);
    const int last = static_cast<int>(xTable.size()) - 2;
    if (below < 1) return 0;
    return below - 1 > last ? last : below - 1;
}

DileptonQGPNLO::InterpAxis DileptonQGPNLO::makeAxis(
    double x, const std::vector<double> &table) const {
    int hint = -1;
    return makeAxisNear(x, table, hint);
}

DileptonQGPNLO::InterpAxis DileptonQGPNLO::makeAxisNear(
    double x, const std::vector<double> &table, int &hint) const {
    InterpAxis axis;
    const int last = static_cast<int>(table.size()) - 2;
    int i;
    if (hint < 0 || !(x == x)) {
        i = getIdx(x, table);
    } else {
        // Walk to the interval with table[i] <= x < table[i + 1], clamped to
        // [0, last] as in getIdx. NaN takes the full search above.
        i = hint;
        while (i < last && x >= table[i + 1]) i++;
        while (i > 0 && x < table[i]) i--;
    }
    hint = i;
    double fraction = (x - table[i]) / (table[i + 1] - table[i]);
    // avoid overflows
    fraction = std::max(0., std::min(1., fraction));
    axis.node = i;
    axis.factor[0] = 1. - fraction;
    axis.factor[1] = 0. - fraction;
    axis.first = fraction == 1. ? 1 : 0;
    axis.last = fraction == 0. ? 1 : 2;
    return axis;
}

double DileptonQGPNLO::alphaNode(double alphaS) const {
    // approx_rho blends with the LO rate below the alpha_s grid and then
    // interpolates at its lowest node
    const double al_min = alphaS_list[0];
    return alphaS < al_min - 1e-5 ? al_min : alphaS;
}

double DileptonQGPNLO::massNode(double alphaS, double MoverT) const {
    // below the alpha_s grid approx_rho interpolates at M/T itself; otherwise
    // it uses the lowest node below the M/T grid (and the OPE above it)
    const double al_min = alphaS_list[0];
    const double M_min = MoverT_list[0];
    if (alphaS < al_min - 1e-5) return MoverT;
    return MoverT < M_min ? M_min : MoverT;
}

DileptonQGPNLO::CornerRows DileptonQGPNLO::makeCornerRows(
    const InterpAxis &alpha, const InterpAxis &mu,
    const InterpAxis &mass) const {
    CornerRows rows;
    rows.count = 0;
    for (int ialpha = alpha.first; ialpha < alpha.last; ialpha++) {
        for (int imu = mu.first; imu < mu.last; imu++) {
            for (int im = mass.first; im < mass.last; im++) {
                const int i = alpha.node + ialpha;
                const int j = mu.node + imu;
                const int l = mass.node + im;
                rows.factor[rows.count] =
                    alpha.factor[ialpha] * mu.factor[imu] * mass.factor[im];
                rows.rowT[rows.count] = rateRhoT[i][j][l];
                rows.rowL[rows.count] = rateRhoL[i][j][l];
                rows.count++;
            }
        }
    }
    return rows;
}

void DileptonQGPNLO::interpCorners(
    const CornerRows &rows, const double kOverT, double &resRhoT,
    double &resRhoL, int &kHint) const {
    const InterpAxis k = makeAxisNear(kOverT, koverT_list, kHint);
    // The weights and the order of the nonzero terms are those of the full
    // 16-corner sum, so skipping the zero-weight corners changes no bits.
    resRhoT = 0;
    resRhoL = 0;
    for (int corner = 0; corner < rows.count; corner++) {
        for (int ik = k.first; ik < k.last; ik++) {
            double weight = std::abs(rows.factor[corner] * k.factor[ik]);
            resRhoT += weight * rows.rowT[corner][k.node + ik];
            resRhoL += weight * rows.rowL[corner][k.node + ik];
        }
    }
    if (kOverT < koverT_list.front()) {
        // Preserve the tabulated trace and let the polarization splitting
        // vanish quadratically at zero spatial momentum.
        const double isotropic = (2. * resRhoT + resRhoL) / 3.;
        const double ratio = kOverT / koverT_list.front();
        resRhoT = isotropic + ratio * ratio * (resRhoT - isotropic);
        resRhoL = isotropic + ratio * ratio * (resRhoL - isotropic);
    }
}

void DileptonQGPNLO::interp(
    const double alpha, const double muBOverT, const double MOverT,
    const double kOverT, double &resRhoT, double &resRhoL) {
    // The electromagnetic spectral function is even in muB.
    int kHint = -1;
    interpCorners(
        makeCornerRows(
            makeAxis(alpha, alphaS_list),
            makeAxis(std::abs(muBOverT), muoverT_list),
            makeAxis(MOverT, MoverT_list)),
        kOverT, resRhoT, resRhoL, kHint);
}

void DileptonQGPNLO::readInEmissionTables(std::string emissionProcess) {
    std::ostringstream eqrate_filename_stream;
    eqrate_filename_stream << ratePath_ << "rate_" << emissionProcess
                           << "_eqrate.dat";
    std::cout << "reading in file: [" << eqrate_filename_stream.str() << "]"
              << std::endl;

    std::ifstream fin;
    fin.open(eqrate_filename_stream.str().c_str());
    if (fin.is_open() == false) {
        std::cout << "DileptonQGPNLO::readInEmissionTables error: "
                  << "the data file cannot be opened." << std::endl;
        exit(-1);
    }

    const int nAlphaS = 11;
    const int nMuB = 7;
    const int nM = 42;
    const int nK = 39;
    setRateTableFlag(true);
    rateRhoT = createA4DMatrix(nAlphaS, nMuB, nM, nK, 0.);
    rateRhoL = createA4DMatrix(nAlphaS, nMuB, nM, nK, 0.);

    fin.ignore(256, '\n');

    double alpha, muB, M, k;
    for (int ialpha = 0; ialpha < nAlphaS; ialpha++) {
        for (int imuB = 0; imuB < nMuB; imuB++) {
            for (int im = 0; im < nM; im++) {
                for (int ik = 0; ik < nK; ik++) {
                    fin >> alpha >> muB >> M >> k
                        >> rateRhoT[ialpha][imuB][im][ik]
                        >> rateRhoL[ialpha][imuB][im][ik];
                    if (ialpha == 0 && imuB == 0 && im == 0)
                        koverT_list.push_back(k);
                    if (ialpha == 0 && imuB == 0 && ik == 0)
                        MoverT_list.push_back(M);
                    if (ialpha == 0 && im == 0 && ik == 0)
                        muoverT_list.push_back(muB);
                    if (imuB == 0 && im == 0 && ik == 0)
                        alphaS_list.push_back(alpha);
                }
            }
        }
    }
    std::cout << " ... done!" << std::endl;
}

/*--------------------------------------------------------------------*/
// interpolation & extrapolation
bool DileptonQGPNLO::interpolatesDirectly(double alphaS, double MoverT) const {
    // the conditions under which approxRho reaches its final interpolation
    const double al_min = alphaS_list[0];
    const double M_min = MoverT_list[0];
    const double M_max = MoverT_list[MoverT_list.size() - 1];
    return !(alphaS < al_min - 1e-5) && !(MoverT > M_max + 1e-5)
           && !(MoverT < M_min);
}

int DileptonQGPNLO::approx_rho(double *input, double &rT, double &rL) {
    // int function returns: -1 if below LC (not needed for dileptons)
    //                       0 if interpolated (i.e. input values fall within
    //                       grid) 1 if extrapolated (*)
    //
    // (*) extrapolation will NOT work properly for large alpha_s, large muB, or
    // if k falls outside the grid! In these cases, just the boundary value is
    // used.

    double EoverT = input[0];
    double koverT = input[1];
    double MoverT = input[2];
    double alphaS = input[3];
    double muBoverT = input[4];
    int kHint = -1;
    // The electromagnetic spectral function is even in muB.
    return approxRho(
        EoverT, koverT, MoverT, alphaS, muBoverT,
        makeCornerRows(
            makeAxis(alphaNode(alphaS), alphaS_list),
            makeAxis(std::abs(muBoverT), muoverT_list),
            makeAxis(massNode(alphaS, MoverT), MoverT_list)),
        rT, rL, kHint);
}

int DileptonQGPNLO::approxRho(
    double EoverT, double koverT, double MoverT, double alphaS, double muBoverT,
    const CornerRows &rows, double &rT, double &rL, int &kHint) {
    // the rate table is tabulated in muB/T, while the analytic formulas
    // (rho_LO, rho_OPE, rhoV_AMY) take the quark chemical potential
    // mu_q/T = muB/(3T)
    double muoverT = muBoverT / 3.;

    double al_min = alphaS_list[0];
    double M_min = MoverT_list[0];
    double M_max = MoverT_list[MoverT_list.size() - 1];

    if (alphaS < al_min - 1e-5) {
        // use LO result to extrapolate if alpha < alpha_min
        double LO_rT, LO_rL;
        rho_LO(EoverT, koverT, muoverT, LO_rT, LO_rL);
        double min_rT, min_rL;
        interpCorners(rows, koverT, min_rT, min_rL, kHint);

        double weight = alphaS / al_min;
        rT = weight * min_rT + (1. - weight) * LO_rT;
        rL = weight * min_rL + (1. - weight) * LO_rL;
        return 1;
    }
    if (MoverT > M_max + 1e-5) {
        // use OPE expansion to extrapolate if M > M_max
        double OPE_rT, OPE_rL;
        rho_OPE(EoverT, koverT, alphaS, muoverT, OPE_rT, OPE_rL);
        rT = OPE_rT;
        rL = OPE_rL;
        return 1;
    } else if (MoverT < M_min) {
        double min_rT, min_rL;
        interpCorners(rows, koverT, min_rT, min_rL, kHint);

        // AMY Eq. (1.10) is fitted from k/T = 0.2. Below the table's
        // mass range, use the time-like Born rate at small k and blend
        // into the real-photon approximation over 0.2 <= k/T <= 0.4.
        constexpr double amy_min_k = 0.2;
        constexpr double amy_full_k = 0.4;
        const double blend = std::max(
            0., std::min(1., (koverT - amy_min_k) / (amy_full_k - amy_min_k)));
        double soft_rT = 0.;
        double soft_rL = 0.;
        if (blend < 1.) {
            rho_LO(EoverT, koverT, muoverT, soft_rT, soft_rL);
        }
        if (blend > 0.) {
            soft_rT = (1. - blend) * soft_rT
                      + blend * rhoV_AMY(alphaS, muoverT, koverT) / 2.;
            soft_rL *= 1. - blend;
        }
        const double weight = MoverT / M_min;
        rT = weight * min_rT + (1. - weight) * soft_rT;
        rL = weight * min_rL + (1. - weight) * soft_rL;
        return 1;
    }

    interpCorners(rows, koverT, rT, rL, kHint);
    return 0;
}

double DileptonQGPNLO::mllFactor(double x) {
    // lepton pair kinematic factor
    double component = 1. - 4. * x;
    if (component < 0.)
        return 0.;
    else
        return (1. + 2. * x) * sqrt(component);
}

void DileptonQGPNLO::getRateFromTable(
    const double E, const double k, const double MInv, const double alpha_s,
    const double muB, const double T, const double mlsq, double &rateTot,
    double &rateT, double &rateL) {
    // NB: quantities are defined in the local rest frame, i.e. u_\mu=(1,0,0,0)

    const double M2 = MInv * MInv;
    if (E < k || M2 == 0. || M2 <= 4. * mlsq) {
        // Space-like and below-threshold pairs do not contribute.
        rateT = 0.;
        rateL = 0.;
        rateTot = 0.;
        return;
    }

    // double prefactor = mllFactor(mlsq / M2) * (2. / 3.) * pow(hbarC, -4.)
    //                    * pow(alphaEM, 2.);
    //  units: GeV^-4.fm^-4
    double prefactor = mllFactor(mlsq / M2) * prefac1_;

    // m_l, T, muB, o and k must all be given in units of GeV!
    double in[5] = {E / T, k / T, MInv / T, alpha_s, muB / T};
    double rhoT_app, rhoL_app;
    approx_rho(in, rhoT_app, rhoL_app);

    double prefac = prefactor * nB(E / T) * T * T / (prefac2_ * M2);

    rateT = prefac * rhoT_app;
    rateL = prefac * rhoL_app;

    rateTot = 2. * rateT + rateL;
}

void DileptonQGPNLO::getRatesFromTable(
    const vector<double> &Eq, const vector<double> *boltzmann, const double T,
    const double muB, vector<double> &eqrate_ptr, vector<double> &eqrateT_ptr,
    vector<double> &eqrateL_ptr) {
    // getRateFromTable for every point, with the table searches and factors
    // that depend only on alpha_s, the cell or the mass done once
    const vector<double> &masses = getMassGrid();
    const std::size_t npoints = getPointsPerMass();
    const double alpha_s = getAlphaS();
    const double mlsq = getLeptonMassSquared();
    const double muBoverT = muB / T;
    const InterpAxis alphaAxis = makeAxis(alphaNode(alpha_s), alphaS_list);
    // The electromagnetic spectral function is even in muB.
    const InterpAxis muAxis = makeAxis(std::abs(muBoverT), muoverT_list);
    for (std::size_t first = 0; first < Eq.size(); first += npoints) {
        const std::size_t last = std::min(Eq.size(), first + npoints);
        const double MInv = masses[(first / npoints) % masses.size()];
        const double M2 = MInv * MInv;
        if (M2 == 0. || M2 <= 4. * mlsq) {
            // Below-threshold pairs do not contribute.
            for (std::size_t i = first; i < last; i++) {
                eqrate_ptr[i] = 0.;
                eqrateT_ptr[i] = 0.;
                eqrateL_ptr[i] = 0.;
            }
            continue;
        }
        const double prefactor = mllFactor(mlsq / M2) * prefac1_;
        const double denominator = prefac2_ * M2;
        const double MoverT = MInv / T;
        const CornerRows rows = makeCornerRows(
            alphaAxis, muAxis,
            makeAxis(massNode(alpha_s, MoverT), MoverT_list));
        const bool direct = interpolatesDirectly(alpha_s, MoverT);
        // neighboring points have nearby k/T nodes
        int kHint = -1;
        for (std::size_t i = first; i < last; i++) {
            const double E = Eq[i];
            const double k = sqrt(std::max(0., (E - MInv) * (E + MInv)));
            if (E < k) {
                // Space-like pairs do not contribute.
                eqrate_ptr[i] = 0.;
                eqrateT_ptr[i] = 0.;
                eqrateL_ptr[i] = 0.;
                continue;
            }
            double rhoT_app, rhoL_app;
            if (direct) {
                interpCorners(rows, k / T, rhoT_app, rhoL_app, kHint);
            } else {
                approxRho(
                    E / T, k / T, MoverT, alpha_s, muBoverT, rows, rhoT_app,
                    rhoL_app, kHint);
            }
            // Bose factor nB(E/T) = e / (1 - e) with e = exp(-E/T)
            double bose;
            if (boltzmann) {
                const double e = (*boltzmann)[i];
                bose = e / (1. - e);
            } else {
                bose = nB(E / T);
            }
            double prefac = prefactor * bose * T * T / denominator;
            const double rateT = prefac * rhoT_app;
            const double rateL = prefac * rhoL_app;
            eqrate_ptr[i] = 2. * rateT + rateL;
            eqrateT_ptr[i] = rateT;
            eqrateL_ptr[i] = rateL;
        }
    }
}

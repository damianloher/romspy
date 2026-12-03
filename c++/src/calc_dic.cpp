// calc_dic.cpp -- C++ port of calc_dic1.F (see calc_dic.hpp)
#include "calc_dic.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <nanobind/ndarray.h>
#include "roms_clim_utils.h"

namespace nb = nanobind;
using Array1D = nb::ndarray<nb::numpy, const double,
                            nb::ndim<1>, nb::c_contig>;

//namespace calcdic {

namespace {
constexpr int    kMaxIter = 30;      // iter.h: maxiter
constexpr double kTol     = 1.0e-5;  // iter.h: tol
constexpr double kUF      = 1.0e6;   // unit factor (umol/kg)
}  // namespace

// ===========================================================================
// Chemistry functions
// ===========================================================================
namespace chem {

double solco2kg(double tc, double s) {
    constexpr double a1 = -60.2409, a2 = 93.4517, a3 = 23.3585;
    constexpr double b1 = 0.023517, b2 = -0.023656, b3 = 0.0047036;
    const double h = (tc + 2.7315e2) / 1.0e2;
    return std::exp(a1 + a2 / h + a3 * std::log(h) + s * (b1 + (b2 + b3 * h) * h));
}

double k1_mb(double tc, double s) {
    const double tk     = 2.7315e2 + tc;
    const double invtk  = 1.0 / tk;
    const double dlogtk = std::log(tk);
    return std::pow(10.0, -1.0 * (3670.7 * invtk - 62.008 + 9.7944 * dlogtk -
                                   0.0118 * s + 0.000116 * s * s));
}

double k2_mb(double tc, double s) {
    const double tk     = 2.7315e2 + tc;
    const double invtk  = 1.0 / tk;
    return std::pow(10.0, -1.0 * (1394.7 * invtk + 4.777 -
                                   0.0184 * s + 0.000118 * s * s));
}

double kb_dicks(double tc, double s) {
    const double tk = 273.15 + tc;

    // dissociation constant for artificial seawater (without fluoride)
    double kb = std::exp(
        (-8966.90 - 2890.53 * std::sqrt(s) - 77.942 * s +
         1.728 * std::pow(s, 1.5) - 0.0996 * s * s) / tk +
        148.0248 + 137.1942 * std::sqrt(s) + 1.62142 * s -
        (24.4344 + 25.085 * std::sqrt(s) + 0.2474 * s) * std::log(tk) +
        0.053105 * std::sqrt(s) * tk);

    // correction to the SWS pH scale
    const double mTSO4     = 8.069e-4 * s / (1.0 - 1.005e-3 * s);
    const double mTF       = 2.0e-6 * s / (1.0 - 1.005e-3 * s);
    const double mINatural = 1.99273e-2 * s / (1.0 - 1.005e-3 * s);
    const double mIArtific = (19.919 * s) / (1000.0 - 1.00198 * s);
    const double mTSO4IM   = (2.927e-2 / 0.7225) * mIArtific;

    const double BHSO4 = std::pow(
        10.0, 647.59 / tk - 6.3451 + 1.9085e-2 * tk - 5.208e-1 * std::sqrt(mINatural));
    const double BHF = std::exp(-1590.2 / tk + 12.641 - 1.525 * std::sqrt(mINatural));

    kb = kb * (1 + BHSO4 * mTSO4 + BHF * mTF) / (1 + BHSO4 * mTSO4IM);
    return kb;
}

double kw_mill(double tc, double s) {
    const double tk     = 273.15 + tc;
    const double invtk  = 1.0 / tk;
    const double dlogtk = std::log(tk);
    return std::exp(-13847.26 * invtk + 148.9802 - 23.6521 * dlogtk +
                    (118.67 * invtk - 5.977 + 1.0495 * dlogtk) * std::sqrt(s) -
                    0.01615 * s);
}

double k1si_ym95(double tc, double s) {
    constexpr double a = 117.40, b = -8.9042e3, c = -19.334, d = 3.5913,
                     e = -458.79, f = -1.5998, g = 188.74, h = 0.07871, i = -12.1652;
    const double tk = 273.15 + tc;
    const double ionicstrength = 1.0 / (1.0 - 1.005e-3 * s) * 1.99273e-2 * s;
    return (1.0 - 1.005e-3 * s) *
           std::exp(a + b / tk + c * std::log(tk) +
                    (d + e / tk) * std::sqrt(ionicstrength) +
                    (f + g / tk) * ionicstrength +
                    (h + i / tk) * (ionicstrength * ionicstrength));
}

double kp2_ym95(double tc, double s) {
    constexpr double a = 172.1033, b = -8814.715, c = -27.927, d = 1.3566,
                     e = -160.340, f = -0.05778, g = 0.37335;
    const double tk = 273.15 + tc;
    return std::exp(a + b / tk + c * std::log(tk) + (d + e / tk) * std::sqrt(s) +
                    (f + g / tk) * s);
}

double kp3_ym95(double tc, double s) {
    constexpr double a = -18.126, b = -3070.75, d = 2.81197, e = 17.27039,
                     f = -0.09984, g = -44.99486;
    const double tk = 273.15 + tc;
    return std::exp(a + b / tk + (d + e / tk) * std::sqrt(s) + (f + g / tk) * s);
}

double tb_uppst(double s) { return 1.188e-5 * s; }

// First guess for TCO2 assuming TAlk ~ carbonate alkalinity.
// alkCdAlk: estimated ratio carbonate-alk / total alk (about 0.95).
double tco2smpl(double alk, double co2, double k2divk1, double alkCdAlk) {
    const double alkC  = alkCdAlk * alk;
    const double hlp   = co2 / (8.0 * k2divk1);
    const double diskr = hlp * (alkC + hlp);
    const double co3   = alkC / 2.0 + hlp - std::sqrt(diskr);
    return alkC - co3 + co2;
}

}  // namespace chem

// ===========================================================================
// gettco2: Newton-Raphson solver for TCO2 (DIC).
// Original Fortran based on the Turbo Pascal Numerical Methods Toolbox
// (C) 1986 Borland International, heavily modified (R. Fink).
//
// Units: concentrations in mol/kg (eq/kg for TAlk) with UF = 1, or e.g. umol/kg
// with UF = 1e6. kH has the unit of the dissociation constants.
// ===========================================================================
Tco2Result gettco2(double Guess, double Tol, int MaxIter,
                   double K1, double K2, double Kb, double Ksi,
                   double Kp2, double Kp3, double Kw,
                   double CO2, double TB, double TSi, double TP,
                   double TAlk, double UF, bool verbose) {
    constexpr double NearZero = 1.0e-15;

    const double K_ = std::sqrt(K1 / K2);
    const double S_ = std::sqrt(K1 * K2);

    double kH = 0.0;

    // Evaluates the alkalinity residual (Y) and its derivative w.r.t. TCO2.
    // The Fortran code contains this block twice (old/new); it is shared here.
    // Also updates kH (as the Fortran does).
    auto evaluate = [&](double tco2, double& Y, double& deriv) {
        const double X = -K_ / 2.0 + std::sqrt((K_ * K_ / 4.0) + tco2 / CO2 - 1.0);
        kH = S_ / X;
        const double h2 = 1.0 + kH / Kp2 + Kp3 / kH;
        const double h3 = 1.0 + kH / Kp3 + (kH * kH) / (Kp2 * Kp3);

        // alkalinity contributions
        const double Ac  = (K_ + 2.0 * X) * X * CO2;
        const double Ab  = TB * Kb / (kH + Kb);
        const double Asi = TSi * Ksi / (kH + Ksi);
        const double Ap  = TP * (1.0 / h2 + 2.0 / h3);
        const double Aw  = (Kw / kH - kH) * UF;

        // partial derivatives
        const double AcX   = (K_ + 4.0 * X) * CO2;
        const double XTCO2 = 1.0 / (CO2 * (2.0 * X + K_));
        const double AbkH  = -Ab / (kH + Kb);
        const double AsikH = -Asi / (kH + Ksi);
        const double h2kH  = 1.0 / Kp2 - Kp3 / (kH * kH);
        const double h3kH  = (1.0 + 2.0 * kH / Kp2) / Kp3;
        const double ApkH  = -TP * (h2kH / (h2 * h2) + 2.0 * h3kH / (h3 * h3));
        const double AwkH  = (-Kw / (kH * kH) - 1.0) * UF;
        const double kHX   = -kH / X;

        Y     = Ac + Ab + Asi + Ap + Aw - TAlk;
        deriv = (AcX + kHX * (AbkH + AsikH + ApkH + AwkH)) * XTCO2;
    };

    bool found = false;
    int  iter  = 0;
    int  error = 0;

    double tco2Old = Guess;
    double OldY, OldDeriv;
    evaluate(tco2Old, OldY, OldDeriv);

    if (std::fabs(OldDeriv) <= NearZero) error = 2;
    if (Tol <= 0.0) error = 3;
    if (MaxIter <= 0) error = 4;

    for (iter = 1; iter <= MaxIter; ++iter) {
        const double tco2New = tco2Old - OldY / OldDeriv;
        double NewY, NewDeriv;
        evaluate(tco2New, NewY, NewDeriv);

        found = std::fabs(tco2New - tco2Old) <= std::fabs(tco2Old * Tol);

        if (verbose) {
            std::cout << " Iter = " << iter << "\n OldY = " << OldY
                      << "\n NewY = " << NewY << "\n tco2Old = " << tco2Old
                      << "\n tco2New = " << tco2New << "\n\n\n";
        }

        tco2Old  = tco2New;
        OldY     = NewY;
        OldDeriv = NewDeriv;

        if (found || error != 0 || iter >= MaxIter) break;

        if (std::fabs(OldDeriv) <= NearZero) error = 2;
    }

    // NOTE: In the Fortran source the test "Iter > MaxIter" for error 1 could
    // never be true (the loop exits at Iter == MaxIter), so non-convergence
    // was never reported. Here it is reported as intended; the returned root
    // is unaffected.
    if (!found && error == 0) error = 1;

    return Tco2Result{tco2Old, kH, iter, error};
}

// ===========================================================================
// calc_dic
// ===========================================================================
double calc_dic(double talk, double pco2, double temp, double sal,
                double tp, double tsi, bool verbose) {
    // dissociation constants
    const double k1   = chem::k1_mb(temp, sal);
    const double k2   = chem::k2_mb(temp, sal);
    const double kb   = chem::kb_dicks(temp, sal);
    const double kw   = chem::kw_mill(temp, sal);
    const double k1si = chem::k1si_ym95(temp, sal);
    const double kp2  = chem::kp2_ym95(temp, sal);
    const double kp3  = chem::kp3_ym95(temp, sal);

    // total borate, mol/kg -> umol/kg
    const double tb = chem::tb_uppst(sal) * 1.0e6;

    // CO2 in equilibrium with pCO2 (pCO2 in uatm -> CO2 in umol/kg)
    const double co2 = chem::solco2kg(temp, sal) * pco2;
    if (verbose) std::cout << " co2: " << co2 << '\n';

    const double k2divk1 = k2 / k1;

    // first guess of TCO2
    const double tco2_guess = chem::tco2smpl(talk, co2, k2divk1, 0.95);
    if (verbose) std::cout << " tco2_guess = " << tco2_guess << '\n';

    const Tco2Result r = gettco2(tco2_guess, kTol, kMaxIter,
                                 k1, k2, kb, k1si, kp2, kp3, kw,
                                 co2, tb, tsi, tp, talk, kUF, verbose);
    if (verbose) {
        std::cout << " tco2_iter, kH, Iter, Error: " << r.root << ' ' << r.kH
                  << ' ' << r.iter << ' ' << r.error << '\n';
    }
    return r.root;
}

// void calc_dic_loop(std::size_t n, const double* talk, const double* pco2,
//                    const double* temp, const double* sal, const double* tp,
//                    const double* tsi, double* dic) {
//     for (std::size_t i = 0; i < n; ++i)
//         dic[i] = calc_dic(talk[i], pco2[i], temp[i], sal[i], tp[i], tsi[i]);
// }

// Routine to be called from outside
// Arguments:
//   - talk [umol/kg]
//   - temp [C]
//   - salt [PSU]
//   - tp (total phosphate) [umol/kg]
//   - tsi (total silicate) [umol/kg]
// Return value:
//   - dic: umol/kg
OutputArray1D ROMS_clim::calc_dic_loop(Array1D talk,
            Array1D pco2, Array1D temp, Array1D salt,
            Array1D tp, Array1D tsi) 
{
    const std::size_t n = talk.shape(0);
    if (pco2.shape(0) != n || temp.shape(0) != n || salt.shape(0) != n ||
        tp.shape(0) != n || tsi.shape(0) != n)
        throw std::invalid_argument("calc_dic_loop: input size mismatch");
    // Allocate memory for DIC data, which will then be returned to Python, so we need
    // an nb::array in the end:
    double* dic_data = new double[n];
    // Create capsule to manage memory
    nb::capsule owner(dic_data, [](void* p) noexcept {
        delete[] static_cast<double*>(p);
    });
    // Create NumPy array based oh the previously allocated memory:
    OutputArray1D dic(dic_data, {n}, owner);

    for (std::size_t i = 0; i < n; ++i)
         dic.data()[i] = calc_dic(talk.data()[i], pco2.data()[i], temp.data()[i],
                            salt.data()[i], tp.data()[i], tsi.data()[i]);
    return dic;
}

//}  // namespace calcdic
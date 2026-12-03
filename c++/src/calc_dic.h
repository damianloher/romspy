// calc_dic.hpp
//
// C++ port of calc_dic1.F (Fortran/MEX): calculates total dissolved inorganic
// carbon (DIC = TCO2) from total alkalinity and pCO2.
//
// History of the original code:
//   1.0  12.07.96 ng  first implementation
//   2.0  18.07.96 ng  included updated routines from Roger Fink
//   3.0  01.07.02 hf  modified from calc_talk to calculate TIC instead of TAlk
//
// The MEX gateway (mexFunction) has been removed. Only the routines that the
// original calc_dic actually calls are ported (see chem namespace below).
#pragma once

#include <cstddef>
#include <vector>

//namespace calcdic {

// Result of the Newton-Raphson solver gettco2().
struct Tco2Result {
    double root;   // TCO2 solution                       (same unit as TAlk/CO2)
    double kH;     // total hydrogen ion conc. (SWS)      (unit of the K's)
    int    iter;   // number of iterations used
    int    error;  // 0: ok, 1: no convergence within maxIter,
                   // 2: derivative ~ 0, 3: tol <= 0, 4: maxIter <= 0
};

// ---------------------------------------------------------------------------
// Main entry point (Fortran: subroutine calc_dic)
//
//   talk : total alkalinity   [umol/kg]
//   pco2 : pCO2               [uatm]
//   temp : temperature        [deg C]
//   sal  : salinity           [psu]
//   tp   : total phosphate    [umol/kg]
//   tsi  : total silicate     [umol/kg]
//   returns DIC               [umol/kg]
//
// verbose = true reproduces the (very chatty) debug output of the Fortran code.
// ---------------------------------------------------------------------------
double calc_dic(double talk, double pco2, double temp, double sal,
                double tp, double tsi, bool verbose = false);

// Fortran: subroutine calc_dic_loop (raw-array version, all arrays length n)
void calc_dic_loop(std::size_t n, const double* talk, const double* pco2,
                   const double* temp, const double* sal, const double* tp,
                   const double* tsi, double* dic);

// Convenience overload; all input vectors must have the same size.
// Throws std::invalid_argument on size mismatch.
std::vector<double> calc_dic_loop(const std::vector<double>& talk,
                                  const std::vector<double>& pco2,
                                  const std::vector<double>& temp,
                                  const std::vector<double>& sal,
                                  const std::vector<double>& tp,
                                  const std::vector<double>& tsi);

// Fortran: subroutine gettco2 (Newton-Raphson for TCO2; see calc_dic.cpp)
Tco2Result gettco2(double guess, double tol, int maxIter,
                   double K1, double K2, double Kb, double Ksi,
                   double Kp2, double Kp3, double Kw,
                   double CO2, double TB, double TSi, double TP,
                   double TAlk, double UF, bool verbose = false);

// Chemistry functions (R. Fink, 1996). tc = temperature [deg C], s = salinity.
namespace chem {
double solco2kg(double tc, double s);    // CO2 solubility, Weiss, mol/(kg*atm)
double k1_mb(double tc, double s);       // K1, Millero 95 / Mehrbach
double k2_mb(double tc, double s);       // K2, Millero 95 / Mehrbach
double kb_dicks(double tc, double s);    // boric acid, Dickson 90 (SWS)
double kw_mill(double tc, double s);     // water, Millero 95 (SWS)
double k1si_ym95(double tc, double s);   // silicic acid, Yao & Millero 95
double kp2_ym95(double tc, double s);    // phosphoric acid, 2nd
double kp3_ym95(double tc, double s);    // phosphoric acid, 3rd
double tb_uppst(double s);               // total borate [mol/kg], Uppstroem 74
double tco2smpl(double alk, double co2, double k2divk1, double alkCdAlk);
}  // namespace chem

//}  // namespace calcdic

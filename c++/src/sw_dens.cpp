#include <cmath>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>
#include "roms_clim_utils.h"

// Helper function for computing the density of sea
// water according to the UNESCO 1983 (EOS-80) seawater
// density routines. Created by Copilot from sw_dens.py
// which in turn was created by some AI (ChatGPT?) from
// /home/koehne/roms/roms_tools_ethz/seawater/sw_dens.m
 
std::vector<double> ROMS_clim::sw_dens(
    std::span<const double> S,
    std::span<const double> T,
    std::span<const double> P)
{
    const std::size_t n = S.size();
 
    if (T.size() != n || P.size() != n)
    {
        throw std::runtime_error("sw_dens: size mismatch");
    }
 
    std::vector<double> rho(n);
 
    #pragma omp parallel for
    for (std::int64_t i = 0;
         i < static_cast<std::int64_t>(n);
         ++i)
    {
        const double s = S[i];
        const double t = T[i];
        const double p = P[i];
 
        const double sr = std::sqrt(s);
 
        //------------------------------------------------------------------
        // sw_smow(T)
        //------------------------------------------------------------------
 
        const double rho_w =
            999.842594
            + 6.793952e-2 * t
            - 9.095290e-3 * t*t
            + 1.001685e-4 * t*t*t
            - 1.120083e-6 * t*t*t*t
            + 6.536332e-9 * t*t*t*t*t;
 
        //------------------------------------------------------------------
        // sw_dens0(S,T)
        //------------------------------------------------------------------
 
        const double A =
            8.24493e-1
            - 4.0899e-3 * t
            + 7.6438e-5 * t*t
            - 8.2467e-7 * t*t*t
            + 5.3875e-9 * t*t*t*t;
 
        const double B =
            -5.72466e-3
            + 1.0227e-4 * t
            - 1.6546e-6 * t*t;
 
        const double C =
            4.8314e-4;
 
        const double rho0 =
            rho_w
            + A * s
            + B * s * sr
            + C * s * s;
 
        //------------------------------------------------------------------
        // pressure conversion
        //------------------------------------------------------------------
 
        const double patm = p / 10.0;
 
        //------------------------------------------------------------------
        // AW(T)
        //------------------------------------------------------------------
 
        const double AW =
            3.239908
            + 1.43713e-3 * t
            + 1.16092e-4 * t*t
            - 5.77905e-7 * t*t*t;
 
        //------------------------------------------------------------------
        // BW(T)
        //------------------------------------------------------------------
 
        const double BW =
            8.50935e-5
            - 6.12293e-6 * t
            + 5.2787e-8 * t*t;
 
        //------------------------------------------------------------------
        // KW(T)
        //------------------------------------------------------------------
 
        const double KW =
            19652.21
            + 148.4206 * t
            - 2.327105 * t*t
            + 1.360477e-2 * t*t*t
            - 5.155288e-5 * t*t*t*t;
 
        //------------------------------------------------------------------
        // A(S,T)
        //------------------------------------------------------------------
 
        const double A_st =
            AW
            + (
                2.2838e-3
                - 1.0981e-5 * t
                - 1.6078e-6 * t*t
                + 1.91075e-4 * sr
              ) * s;
 
        //------------------------------------------------------------------
        // B(S,T)
        //------------------------------------------------------------------
 
        const double B_st =
            BW
            + (
                -9.9348e-7
                + 2.0816e-8 * t
                + 9.1697e-10 * t*t
              ) * s;
 
        //------------------------------------------------------------------
        // K0(S,T)
        //------------------------------------------------------------------
 
        const double K0 =
            KW
            + (
                54.6746
                - 0.603459 * t
                + 1.09987e-2 * t*t
                - 6.1670e-5 * t*t*t
                + (
                    7.944e-2
                    + 1.6483e-2 * t
                    - 5.3009e-4 * t*t
                  ) * sr
              ) * s;
 
        //------------------------------------------------------------------
        // Secant bulk modulus
        //------------------------------------------------------------------
 
        const double K =
            K0
            + (A_st + B_st * patm) * patm;
 
        //------------------------------------------------------------------
        // Density at pressure P
        //------------------------------------------------------------------
 
        rho[i] =
            rho0 /
            (1.0 - patm / K);
    }
 
    return rho;
}

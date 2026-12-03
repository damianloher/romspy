#include <vector>
#include <cmath>
#include <stdexcept>
#include <cstddef>
#include "roms_clim_utils.h"

// Compute surface alkalinity according to:
// Lee et al.: Global relationships of total alkalinity with salinity and temperature
// in surface waters of the world's oceans, GRL, VOL. 33, L19605, doi:10.1029/2006GL027207, 2006)
//
// Ported by ChatGPT from:
//    /home/koehne/roms/roms_tools_ethz/Preprocessing_tools/lee_sfc_alk.m to lee_sfc_alk.m
//
// NOTE: in the Matlab version, the smoothing in the North Atlantic and North Pacific
// used the same values:
//
//  elseif lat(i,j)>=0 && sst(i,j)>=T1 && sst(i,j) <= T2 && basin(i,j) == 2 % Northern Hemisphere Pacific
//      alk(i,j) = alk4(i,j)*dTi*(T2-sst(i,j))+alk1(i,j)*dTi*(sst(i,j)-T1);
//  elseif lat(i,j)>=0 && sst(i,j)>=T1 && sst(i,j) <= T2 && (basin(i,j) == 1 || basin(i,j) == 4) % Northern Hemisphere Atlantic
//      alk(i,j) = alk4(i,j)*dTi*(T2-sst(i,j))+alk1(i,j)*dTi*(sst(i,j)-T1);
//
// This was changed in the following C++ version.
//
// Units: Alk is computed in muMol/kg.
std::vector<double> ROMS_clim::lee_sfc_alk(
    const std::vector<double>& sst,  // Celsius
    const std::vector<double>& sss,
    const std::vector<double>& lon,
    const std::vector<double>& lat,
    const std::vector<float>& basin,
    std::size_t NX, std::size_t NY)
{
    const std::size_t N = NX * NY;

    // Check array dimensions
    if (sst.size() != N || sss.size() != N ||
        lon.size() != N || lat.size() != N ||
        basin.size() != N)
    {
        throw std::invalid_argument(
            "All input arrays must have NX*NY elements");
    }

    // Normalize longitude as in MATLAB mod(lon,360)
    const auto lon360 = [](double x) -> double
    {
        double result = std::fmod(x, 360.0);
        if (result < 0.0)
            result += 360.0;
        return result;
    };

    // Zone 1: (Sub)tropics
    const auto alk1 = [](double T, double S) -> double
    {
        const double dS = S - 35.0;
        const double dT = T - 20.0;

        return 2305.0
             + 58.66 * dS
             + 2.32 * dS * dS
             - 1.41 * dT
             + 0.040 * dT * dT;
    };

    // Zone 2: Equatorial Upwelling Pacific
    const auto alk2 = [](double T, double S) -> double
    {
        const double dS = S - 35.0;
        const double dT29 = T - 29.0;

        return 2294.0
             + 64.88 * dS
             + 0.39 * dS * dS
             - 4.52 * dT29
             - 0.232 * dT29 * dT29;
    };

    // Zone 3: North Atlantic
    const auto alk3 = [](double T, double S) -> double
    {
        const double dS = S - 35.0;
        const double dT = T - 20.0;

        return 2305.0
             + 53.97 * dS
             + 2.74 * dS * dS
             - 1.16 * dT
             - 0.040 * dT * dT;
    };

    // Zone 4: North Pacific
    const auto alk4 = [](double T, double S, double L) -> double
    {
        const double dS = S - 35.0;
        const double dT = T - 20.0;

        return 2305.0
             + 53.23 * dS
             + 1.85 * dS * dS
             - 14.72 * dT
             - 0.158 * dT * dT
             + 0.062 * dT * L;
    };

    // Zone 5: Southern Ocean (default)
    const auto alk5 = [](double T, double S) -> double
    {
        const double dS = S - 35.0;
        const double dT = T - 20.0;

        return 2305.0
             + 52.48 * dS
             + 2.85 * dS * dS
             - 0.49 * dT
             + 0.086 * dT * dT;
    };

    // Equatorial Pacific mask
    const auto is_eqpac = [&](std::size_t k, double L) -> bool
    {
        return
            (std::abs(lat[k]) < 20.0 ||
             (std::abs(lat[k]) <
                  10.0 + (L - 220.0) / 3.0 &&
              L < 250.0))
            &&
            L >= 220.0 &&
            sst[k] <= 29.0 &&
            basin[k] == 2;
    };

    // Only dynamically allocated output array
    std::vector<double> alk(N);

    // -------------------------------------------------
    // Geographical zone assignment
    // -------------------------------------------------

    for (std::size_t k = 0; k < N; ++k)
    {
        const double T = sst[k];
        const double S = sss[k];
        const double L = lon360(lon[k]);
        const double latitude = lat[k];

        // Zone 5: Default
        alk[k] = alk5(T, S);

        // Subtropics
        if (T >= 20.0)
        {
            alk[k] = alk1(T, S);
        }

        // North Pacific
        if (latitude > 0.0 && T <= 20.0 && basin[k] == 2)
        {
            alk[k] = alk4(T, S, L);
        }

        // North Atlantic / Mediterranean
        if (latitude > 0.0 && T <= 20.0 &&
            (basin[k] == 1 || basin[k] == 4))
        {
            alk[k] = alk3(T, S);
        }

        // Equatorial Pacific
        if (is_eqpac(k, L))
        {
            alk[k] = alk2(T, S);
        }
    }

    // -------------------------------------------------
    // Temperature smoothing
    // -------------------------------------------------

    const double Tsmooth = 1.0;

    if (Tsmooth > 0.0)
    {
        const double T1 = 20.0 - Tsmooth;
        const double T2 = 20.0 + Tsmooth;
        const double T3 = 29.0 - Tsmooth;
        const double T4 = 29.0 + Tsmooth;

        const double dTi = 1.0 / (2.0 * Tsmooth);

        for (std::size_t k = 0; k < N; ++k)
        {
            const double T = sst[k];
            const double S = sss[k];
            const double latitude = lat[k];
            const double L = lon360(lon[k]);

            const bool eqpac = is_eqpac(k, L);

            if (eqpac)
            {
                if (T > T3 && T < T4)
                {
                    alk[k] =
                        alk1(T, S) * dTi * (T - T3)
                      + alk2(T, S) * dTi * (T4 - T);
                }
            }
            else if (latitude <= 0.0 &&
                     T >= T1 && T <= T2)
            {
                // Southern Hemisphere
                alk[k] =
                    alk5(T, S) * dTi * (T2 - T)
                  + alk1(T, S) * dTi * (T - T1);
            }
            else if (latitude >= 0.0 &&
                     T >= T1 && T <= T2 &&
                     basin[k] == 2)
            {
                // Northern Hemisphere Pacific
                alk[k] =
                    alk4(T, S, L) * dTi * (T2 - T)
                  + alk1(T, S) * dTi * (T - T1);
            }
            else if (latitude >= 0.0 &&
                     T >= T1 && T <= T2 &&
                     (basin[k] == 1 || basin[k] == 4))
            {
                // Northern Hemisphere Atlantic: note that the Matlab
                // version used alk4 here instead of alk3.
                alk[k] =
                    alk3(T, S) * dTi * (T2 - T)
                  + alk1(T, S) * dTi * (T - T1);
            }
        }
    }

    // -------------------------------------------------
    // Latitudinal smoothing of Equatorial Pacific boundary
    // -------------------------------------------------

    const double latsmooth = 2.0;

    if (latsmooth > 0.0)
    {
        bool hasPacificPoints = false;

        for (std::size_t k = 0; k < N; ++k)
        {
            if (basin[k] == 2 &&
                std::abs(lat[k]) < 20.0 + latsmooth)
            {
                hasPacificPoints = true;
                break;
            }
        }

        if (hasPacificPoints)
        {
            for (std::size_t k = 0; k < N; ++k)
            {
                if (basin[k] != 2)
                    continue;

                const double latitude = std::abs(lat[k]);
                const double L = lon360(lon[k]);

                if (latitude < 20.0 + latsmooth && L > 220.0)
                {
                    double latbry;

                    if (L > 250.0)
                    {
                        latbry = 20.0;
                    }
                    else
                    {
                        latbry = 10.0 + (L - 220.0) / 3.0;
                    }

                    const double dlat =
                        0.5 * (latitude - (latbry - latsmooth))
                        / latsmooth;

                    if (dlat <= 1.0 && dlat > 0.0)
                    {
                        alk[k] =
                            alk1(sst[k], sss[k]) * dlat
                          + alk2(sst[k], sss[k]) * (1.0 - dlat);
                    }
                }
            }
        }
    }

    return alk;
}

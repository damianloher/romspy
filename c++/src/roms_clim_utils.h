#include <netcdf>
#include <vector>
#include <nanobind/ndarray.h>

namespace nb = nanobind;
using Array1D = nb::ndarray<nb::numpy, const double,
                            nb::ndim<1>, nb::c_contig>;
using OutputArray1D = nb::ndarray<nb::numpy, double,
                                  nb::ndim<1>, nb::c_contig>;

#pragma once

using namespace netCDF;

class ROMS_clim {
public:
    ROMS_clim(std::string,std::string,std::string,bool);
    void add_Alk(std::string clm_file, std::string basindx_file,
        std::string var_temp, std::string var_salt);
    std::vector<double> lee_sfc_alk(
        const std::vector<double>& sst,
        const std::vector<double>& sss,
        const std::vector<double>& lon,
        const std::vector<double>& lat,
        const std::vector<float>& basin,
        std::size_t NX, std::size_t NY);
    std::vector<double> sw_dens(
        std::span<const double> S,
        std::span<const double> T,
        std::span<const double> P);
    OutputArray1D calc_dic_loop(Array1D talk,
        Array1D pco2,
        Array1D temp,
        Array1D sal,
        Array1D tp,
        Array1D tsi);
private:
    std::string ROMS_setup;
    std::string ROMS_gridfile;
    std::string output_dir;
    bool verbose = true;
};
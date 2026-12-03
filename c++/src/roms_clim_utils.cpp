#include <chrono>
#include <print>
#include <boost/multi_array.hpp>
#include "roms_clim_utils.h"

ROMS_clim::ROMS_clim(std::string ROMS_setup, std::string ROMS_gridfile, 
        std::string outdir, bool verbose)
{
    //std::println("ROMS_clim class constructor: ROMS_gridfile = {}", ROMS_gridfile);
    this->ROMS_setup = ROMS_setup;
    this->ROMS_gridfile = ROMS_gridfile;
    this->output_dir = outdir;
    this->verbose = verbose;
    std::cout.flush();
}

void ROMS_clim::add_Alk(std::string file, std::string basin_file,
        std::string var_temp, std::string var_salt)
{
    std::println("\n------- ROMS_clim::add Alk -------");
    std::println("   z clm file: {}", file);
    std::cout << std::flush;
    std::multimap<std::string,NcDim> ncdims;
    std::multimap<std::string,NcVar> ncvars;
    int ndims, nvars;
    NcVar v_alk, v_basin;
    NcVar v_lon, v_lat;
    // Open file for writing:
    NcFile nc_clm(file, NcFile::FileMode::write);
    // Get variable names:
    //ncvars = nc_clm.getVars();
    //nvars = nc_clm.getVarCount();
    // Dimension sizes: note that the names of the dimensions
    // are those in
    // /net/sea/work/datasets/gridded/ocean/3d/observation/glodap/v2/TAlk_landfill.nc
    NcVar v_tmp = nc_clm.getVar(var_temp);
    std::vector<NcDim> var_dims = v_tmp.getDims();
    std::string time_name = var_dims[0].getName();
    if (time_name != "time") {
        throw std::runtime_error("the first dimension in the z clm file must be 'time'");
    }
    // Assume depth dimension is second dim:
    std::string depth_name = var_dims[1].getName();
    std::string lat_name = var_dims[2].getName();
    std::string lon_name = var_dims[3].getName();
    size_t nt = nc_clm.getDim(time_name).getSize();
    size_t nx = nc_clm.getDim(lon_name).getSize();
    size_t ny = nc_clm.getDim(lat_name).getSize();
    size_t nz = nc_clm.getDim(depth_name).getSize();
    size_t nxy = nx*ny;
    size_t nxyz = nxy*nz;
    // Get longitudes and latitudes:
    std::println("   read lon and lat");
    std::cout << std::flush;
    std::vector<double> lon(nxy);
    std::vector<double> lat(nxy);
    v_lon = nc_clm.getVar(lon_name);
    v_lon.getVar(lon.data());
    v_lat = nc_clm.getVar(lat_name);
    v_lat.getVar(lat.data());
    // Containers for other clim variables:
    std::vector<double> sst(nxy);
    std::vector<double> sss(nxy);
    // Read basin indices:
    std::println("   basin file: {}", basin_file);
    std::cout << std::flush;
    NcFile nc_basin(basin_file, NcFile::read);
    v_basin = nc_basin.getVar("basindx");
    if (v_basin.isNull()) throw std::runtime_error("variable 'basindx' not found");
    std::vector<float> basindx(nxy);
    v_basin.getVar(basindx.data());
    // Check if Alk variable exists already:
    bool alk_present;
    try {
        // Attempt to retrieve the Alk variable:
        NcVar var = nc_clm.getVar("Alk");
        // isNull() returns true if the variable does not exist:
        alk_present = !var.isNull();
    } catch (exceptions::NcException& e) {
        alk_present = false;
    }
    if (!alk_present) {
        // Create Alk:
        std::println("   create Alk");
        std::cout << std::flush;
        const char *attval;
        std::vector<std::string> dims_alk = {time_name,depth_name,lat_name,lon_name};
        v_alk  = nc_clm.addVar("Alk", "float", dims_alk);
        attval = "Alkalinity";
        v_alk.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
        attval = "mMol/m^3";
        v_alk.putAtt("units", NcType::nc_CHAR, strlen(attval), attval);
        attval = "Alk, scalar, series";
        v_alk.putAtt("fields", NcType::nc_CHAR, strlen(attval), attval);
    }
    // Add alkalinity: first we compute it at the surface using the
    // Lee et al algorithm: note that alk is written in [umol/kg] since
    // it will be used for computing surface DIC. Conversion to mmol/m^3
    // will be done after surface DIC has been added.
    NcVar v_sst = nc_clm.getVar(var_temp);
    NcVar v_sss = nc_clm.getVar(var_salt);
    std::vector<size_t> start, count;
    std::vector<double> alk(nxy);
    count = {1,1,ny,nx};
    std::println("   compute surface Alk using Lee at al method");
    std::cout << std::flush;
    nc_clm.enddef();
    for (size_t t=0; t<nt; ++t) {
        start = {t,0,0,0};  // k=0: surface
        // Get surface temp and salinity:
        v_sst.getVar(start, count, sst.data());
        v_sss.getVar(start, count, sss.data());
        alk = ROMS_clim::lee_sfc_alk(sst, sss, lon, lat, basindx, nx, ny);
        // Write surface alk [umol/kg]:
        v_alk.putVar(start, count, alk.data());
    }

    std::println("------- END of ROMS_clim::add_Alk -------\n");
    std::cout << std::flush;
}


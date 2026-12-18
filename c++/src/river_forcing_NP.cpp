#include <filesystem>
#include <format>
#include <netcdf>
#include <print>
#include <stdexcept>
#include <vector>
#include <chrono>
// Defining BOOST_DISABLE_ASSERTS disables range checking for
// variables of type boost::multi_array:
//#define BOOST_DISABLE_ASSERTS
#include <boost/multi_array.hpp>
//#include <boost/math/interpolators/makima.hpp>
#include "roms_forcing_utils.h"

namespace fs = std::filesystem;
//using boost::math::interpolators::makima;

// Structure representing a point on earth:
struct Point {
    double x, y;
};

// Check if a give point is within a given polygon
bool pointInPolygon(const std::vector<Point>& poly, Point p);

// Create Netcdf file for river N and P input and write data
void ROMS_forcing::save_river_NPinput(std::string out_file, std::string tfreq,
    boost::multi_array<float,3> &N_data, boost::multi_array<float,3> &P_data,
    std::string N_csv_file, std::string P_csv_file, std::string river_swflux_file)
{
    float cycle_length = 365.25;
    float days_per_yr = 365.25;
    std::vector<float> dates;
    if (tfreq.empty()) {
        throw "argument \"tfreq\" must not be empty";
    }
    if (tfreq == "monthly") {
        for (int d=15; d<=360; d+=30) dates.push_back(d*days_per_yr/360.0);
    } else if (tfreq == "daily") {
        for (float d=0.5; d<=days_per_yr; d+=1.0) dates.push_back(d);
    } else if (tfreq.back() == 'h') {
        // Remove last character from tfreq and (try to) convert the remaining string
        // to an integer:
        tfreq.erase(tfreq.length()-1);
        int time_freq_hours = std::stoi(tfreq);
        if (time_freq_hours <= 0) throw(std::format("invalid time frequency: {}h", tfreq));
        float dt = time_freq_hours/24.0;
        for (float d=dt/2; d<=days_per_yr; d+=dt) dates.push_back(d);
    } else {
        throw(std::format("invalid time frequency: {}", tfreq));
    }
    // Read dimension sizes from ROMS grid file:
    NcFile nc_grd;
    std::map<std::string,int> dim_size;
    std::multimap<std::string,NcDim> ncdims;
    nc_grd.open(ROMS_gridfile, NcFile::read);
    // Store sizes of all dimensions in map "dim_size":
    ncdims = nc_grd.getDims();
    for (auto it = ncdims.begin(); it != ncdims.end(); it++) {
        dim_size[it->second.getName()] = it->second.getSize();
    }
    size_t nx = dim_size["xi_rho"];
    size_t ny = dim_size["eta_rho"];
    // Create output file: note that it will be overwritten if it exists already
    NcFile nc_out(out_file, NcFile::FileMode::replace, NcFile::FileFormat::nc4);
    nc_out.addDim("din_river_time", dates.size());
    nc_out.addDim("dip_river_time", dates.size());
    nc_out.addDim("eta_rho", ny);
    nc_out.addDim("xi_rho", nx);
    // Create variable "din_river_time":
    const char *attval = new char[128];
    char *attval_buf = new char[128];
    NcVar v_din_time  = nc_out.addVar("din_river_time", "double", "din_river_time");
    attval = "time";
    v_din_time.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    v_din_time.putAtt("cycle_length", NcType::nc_DOUBLE, 365.25);
    //sprintf(attval_buf, "%i_day", days_per_yr);
    attval = "standard";
    v_din_time.putAtt("calendar", NcType::nc_CHAR, strlen(attval), attval_buf);
    attval = "T";
    v_din_time.putAtt("axis", NcType::nc_CHAR, strlen(attval), attval);
    // Create variable "dip_river_time":
    NcVar v_dip_time  = nc_out.addVar("dip_river_time", "double", "dip_river_time");
    attval = "time";
    v_dip_time.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    v_dip_time.putAtt("cycle_length", NcType::nc_DOUBLE, 365.25);
    //sprintf(attval_buf, "%i_day", days_per_yr);
    attval = "standard";
    v_dip_time.putAtt("calendar", NcType::nc_CHAR, strlen(attval), attval_buf);
    attval = "T";
    v_dip_time.putAtt("axis", NcType::nc_CHAR, strlen(attval), attval);
    // Create variable "din_river_flux":
    NcVar v_din  = nc_out.addVar("din_river_flux", "float", {"din_river_time", "eta_rho", "xi_rho"});
    attval = "River load of Nitrogen";
    v_din.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    attval = "kg day-1 m-2";
    v_din.putAtt("units", NcType::nc_CHAR, strlen(attval), attval);
    attval = "Average over 1970-2000";
    v_din.putAtt("description", NcType::nc_CHAR, strlen(attval), attval);
    attval = "lon_rho lat_rho";
    v_din.putAtt("coordinates", NcType::nc_CHAR, strlen(attval), attval);
    attval = N_csv_file.c_str();
    v_din.putAtt("data_source", NcType::nc_CHAR, strlen(attval), attval);
    // Create variable "dip_river_flux":
    NcVar v_dip  = nc_out.addVar("dip_river_flux", "float", {"dip_river_time", "eta_rho", "xi_rho"});
    attval = "River load of Phosphate";
    v_dip.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    attval = "kg day-1 m-2";
    v_dip.putAtt("units", NcType::nc_CHAR, strlen(attval), attval);
    attval = "Average over 1970-2000";
    v_dip.putAtt("description", NcType::nc_CHAR, strlen(attval), attval);
    attval = "lon_rho lat_rho";
    v_dip.putAtt("coordinates", NcType::nc_CHAR, strlen(attval), attval);
    attval = P_csv_file.c_str();
    v_dip.putAtt("data_source", NcType::nc_CHAR, strlen(attval), attval);
    // Global attributes:
    attval = "Niver N and P load, regridded data";
    nc_out.putAtt("title", NcType::nc_CHAR, strlen(attval), attval);
    attval = "ROMS forcing file";
    nc_out.putAtt("type", NcType::nc_CHAR, strlen(attval), attval);
    sprintf(attval_buf, "ROMS grid file: %s", ROMS_gridfile.c_str());
    nc_out.putAtt("grid", NcType::nc_CHAR, strlen(attval_buf), attval_buf);
    auto t_now = std::chrono::system_clock::now();
    std::time_t curTime = std::chrono::system_clock::to_time_t(t_now);
    auto tmp = std::string(std::ctime(&curTime));
    // Unfortunately, tmp may have a newline at the end, so we remove it:
    tmp.erase(tmp.find_last_not_of("\n") + 1);
    sprintf(attval_buf, "Created on: %s", tmp.c_str());
    nc_out.putAtt("date", NcType::nc_CHAR, strlen(attval_buf), attval_buf);
    // Write data:
    v_din_time.putVar(&dates[0]);
    v_dip_time.putVar(&dates[0]);
    v_din.putVar(&N_data[0][0][0]);
    v_dip.putVar(&P_data[0][0][0]);
    // Free pointer(s):
    delete[] attval_buf;
}

// Create river runoff file on the ROMS grid, spread over a specified number of
// ROMS grid cells. The data is created for a leap year.
// Based on make_river_NP_load_clim_MF.m from the ROMStools.
// Arguments:
//   - river_NPinput_file: path to Netcdf file containing lat and lon information
//     of river mounths as well as N and P inputs (in kg/yr)
//   - outdir: folder where output Netcdf file is to be stored
//   - spreading: how to spread river input among neighbouring grid cells ("gaussian", anything
//     else results in linearly decreasing spreading)
//   - N_csv_file: CSV file from which the N river input data (in kg/yr) was taken
//   - P_csv_file: CSV file from which the P river input data (in kg/yr) was taken
std::string ROMS_forcing::make_river_NPinput(std::string river_NPinput_file, 
    std::string outdir, std::string spreading,
    std::string N_csv_file, std::string P_csv_file, std::string river_swflux_file)
{
    std::println("\n------- START of ROMS_forcing::make_river_NPinput -------");
    std::println("river_NPinput_file = {}", river_NPinput_file);
    std::string r_tag = ROMS_setup;
    // Convert r_tag to lowercase:
    transform(r_tag.begin(), r_tag.end(), r_tag.begin(), ::tolower);
    std::println("r_tag = {}", r_tag);
    std::string output_file = std::format("{}/{}_frc_monthly_clim.nc", outdir, r_tag);
    std::println("output file = {}", output_file);
    // // Check if output file exists: assume nothing needs to be done
    // // if this is the case:
    // const fs::path p_out_file{output_file};
    // if (fs::exists(p_out_file)) {
    //     std::println("found river NP ROMS forcing file: {}", output_file);
    //     std::println("make_river_NPinput: nothing to be done, exiting");
    //     std::println("------- END of ROMS_forcing::make_river_NPinput -------\n");
    //     std::cout << std::flush;
    //     return output_file;
    // }
    if (verbose) std::println("compute river N and P input on ROMS grid");
    std::cout.flush();
    // Load observational data:
    std::map<std::string,int> dim_size, dim_size_grd;
    std::multimap<std::string,NcDim> ncdims, ncdims_grd;
    NcFile nc_in, nc_grd;
    NcVar v_in, v_grd;
    nc_in.open(river_NPinput_file, NcFile::read);
    // Store sizes of all dimensions in map "dim_size":
    ncdims = nc_in.getDims();
    for (auto it = ncdims.begin(); it != ncdims.end(); ++it) {
        dim_size[it->second.getName()] = it->second.getSize();
    }
    // Number of rivers in Netcdf file:
    size_t nriv = nc_in.getDim("data").getSize();
    // Size of time dimension in NP river load ROMS forcing file:
    size_t nt_clim = 12;
    std::println("   total number of rivers = {}", nriv);
    std::cout << std::flush;
    // Latitudes and longitudes of river mouths (in degrees):
    float *Lon_dat = new float[nriv];
    float *Lat_dat = new float[nriv];
    // Read annual N and P river load from Netcdf file:
    float *Ndat = new float[nriv]; // kg/yr
    float *Pdat = new float[nriv]; // kg/yr
    v_in = nc_in.getVar("lon");
    v_in.getVar(Lon_dat);
    v_in = nc_in.getVar("lat");
    v_in.getVar(Lat_dat);
    v_in = nc_in.getVar("Ndat");
    v_in.getVar(Ndat);
    v_in = nc_in.getVar("Pdat");
    v_in.getVar(Pdat);
    nc_in.close();
    // Make sure Lon_dat is in [0,360]:
    for (size_t i=0; i<nriv; ++i) {
        if (Lon_dat[i] < 0.0) Lon_dat[i] += 360.0;
    }
    // Factor for converting to radians:
    constexpr double deg2rad = std::numbers::pi/180.0;
    // Load variables related to the ROMS grid:
    nc_grd.open(ROMS_gridfile, NcFile::read);
    // Store sizes of all dimensions in map "dim_size":
    ncdims_grd = nc_grd.getDims();
    for (auto it = ncdims_grd.begin(); it != ncdims_grd.end(); ++it) {
        dim_size_grd[it->second.getName()] = it->second.getSize();
    }
    size_t nx = dim_size_grd["xi_rho"];
    size_t ny = dim_size_grd["eta_rho"];
    size_t nxy = nx*ny;
    double *lon_rho = new double[nxy];
    double *lat_rho = new double[nxy];
    double *mask_rho = new double[nxy];
    double *pm = new double[nxy];
    double *pn = new double[nxy];
    double *area = new double[nxy];
    v_grd = nc_grd.getVar("lon_rho");  // shape ny, nx
    v_grd.getVar(lon_rho);
    v_grd = nc_grd.getVar("lat_rho");
    v_grd.getVar(lat_rho);
    v_grd = nc_grd.getVar("mask_rho");
    v_grd.getVar(mask_rho);
    v_grd = nc_grd.getVar("pm");  // unit: 1/m
    v_grd.getVar(pm);
    v_grd = nc_grd.getVar("pn");  // unit: 1/m
    v_grd.getVar(pn);
    nc_grd.close();
    for (int i=0; i<nxy; ++i) area[i] = 1/(pm[i]*pn[i]);
    // Make sure lon_rho is in [0,360]:
    for (size_t i=0; i<nxy; ++i) {
        if (lon_rho[i] < 0.0) lon_rho[i] += 360.0;
    }
    // Max_dist defines the area of the spread:
    double Max_dist = 0.0;  // unit: m
    for (int i=0; i<nxy; ++i) {
        if (1/pm[i]>Max_dist) Max_dist = 1/pm[i];
        if (1/pn[i]>Max_dist) Max_dist = 1/pn[i];
    }

    // Construct polygon representing the boundary of the
    // ROMS domain:
    std::vector<Point> plist;
    // Maximum latitude (only needed for SO setups):
    double lat_max = -90.0;
    for (int i=0; i<nx; ++i) {
        // indices 0, i: "south" of ROMS domain
        plist.push_back(Point(lon_rho[i],lat_rho[i]));
        if (lat_rho[i]>lat_max) lat_max = lat_rho[i];
    }
    for (int j=1; j<ny; ++j) {
        // indices j, nx-1: "east" of ROMS domain
        plist.push_back(Point(lon_rho[j*nx+nx-1],lat_rho[j*nx+nx-1]));
        if (lat_rho[j*nx+nx-1]>lat_max) lat_max = lat_rho[j*nx+nx-1];
    }
    for (int i=nx-2; i>=0; --i) {
        // indices ny-1, i: "north" of ROMS domain
        plist.push_back(Point(lon_rho[(ny-1)*nx+i],lat_rho[(ny-1)*nx+i]));
        if (lat_rho[(ny-1)*nx+i]>lat_max) lat_max = lat_rho[(ny-1)*nx+i];
    }
    for (int j=ny-2; j>=0; --j) {
        // indices j, 0: "west" of ROMS domain
        plist.push_back(Point(lon_rho[j*nx],lat_rho[j*nx]));
        if (lat_rho[j*nx]>lat_max) lat_max = lat_rho[j*nx];
    }
    std::println("   figure out which rivers are in the ROMS domain");
    std::cout.flush();
    std::vector<int> river_in;
    bool riv_in;
    // Find rivers in ROMS domain and adjust some rivers manually:
    if (r_tag == "pactcs30" || r_tag == "humpac15") {
        // Loop over the rivers and check if their mouth is within the ROMS
        // domain. Additionally, some rivers are turned on or off manually.
        for (int r=0; r<nriv; ++r) {
            if (pointInPolygon(plist, Point(Lon_dat[r],Lat_dat[r]))) {
                riv_in = true;
                // Manually exclude some rivers:
                if (Lat_dat[r]>65.0) {
                    // North Pacific:
                    riv_in = false;
                } else if (Lon_dat[r]>300.0) {
                    riv_in = false;
                } else if (Lon_dat[r]>260.0 && Lon_dat[r]<300.0 &&
                           Lat_dat[r]>17.0 && Lat_dat[r]<30.0) {
                    // Central America
                    riv_in = false;
                } else if (Lon_dat[r]>270.0 && Lon_dat[r]<300.0 && 
                           Lat_dat[r]>14.0 && Lat_dat[r]<30.0) {
                    // Central America
                    riv_in = false;
                } else if (Lon_dat[r]>275.8 && Lon_dat[r]<300.0 && 
                           Lat_dat[r]>9.5 && Lat_dat[r]<30.0) {
                    // Central America
                    riv_in = false;
                } else if (Lon_dat[r]>277.0 && Lon_dat[r]<280.5 && 
                           Lat_dat[r]>8.5 && Lat_dat[r]<9.75) {
                    // Central America
                    riv_in = false;
                } else if (Lon_dat[r]>280.0 && Lon_dat[r]<282.0 && 
                           Lat_dat[r]>9.0 && Lat_dat[r]<11.0) {
                    // Central America
                    riv_in = false;
                }
            } else {
                riv_in = false;
                // Manually include some rivers:
                if (Lon_dat[r]>236.0 && Lon_dat[r]<240.0 && Lat_dat[r]>37.0 && Lat_dat[r]<42.0) {
                    // NW Pacific:
                    riv_in = true;
                } else if (Lon_dat[r]>282.0 && Lon_dat[r]<283.0 && Lat_dat[r]>1.0 && Lat_dat[r]<2.0) {
                    // ETSP Pacific
                    riv_in = true;
                } else if (Lon_dat[r]>281.5 && Lon_dat[r]<282.5 && Lat_dat[r]>-9.5 && Lat_dat[r]<-8.5) {
                    // ETSP Pacific
                    riv_in = true;
                }
            }
            // Add current river to list of included rivers:
            if (riv_in) river_in.push_back(r);
        }
    } else if (r_tag == "pacsg") {
        // Loop over the rivers and check if their mouth is within the ROMS
        // domain. Additionally, manually correct some rivers.
        for (int r=0; r<nriv; ++r) {
            if (pointInPolygon(plist, Point(Lon_dat[r],Lat_dat[r]))) {
                riv_in = true;
                // Manually exclude some rivers:
                if (Lon_dat[r]>260 && Lon_dat[r]<270 && Lat_dat[r]>17 && Lat_dat[r]<30) {
                    // Mexican Gulf
                    riv_in = false;
                } else if (Lon_dat[r]>273 && Lon_dat[r]<276 && Lat_dat[r]>13 && Lat_dat[r]<14) {
                    // Central America
                    riv_in = false;
                } else if (Lon_dat[r]>300 && Lon_dat[r]<310 && Lat_dat[r]>-32 && Lat_dat[r]<-28) {
                    // Central America
                    riv_in = false;
                }
            } else {
                riv_in = false;
                // Manually include some rivers:
                if (Lon_dat[r]>220 && Lon_dat[r]<240 && Lat_dat[r]>30 && Lat_dat[r]<60) {
                    // NW Pacific
                    riv_in = true;
                }
            }
            if (riv_in) river_in.push_back(r);
        }
    } else if (r_tag == "so_d05" || r_tag == "so_d025" || r_tag == "so_d0125") {
        if (verbose) std::println("   maximum ROMS rho latitude = {}", lat_max);
        for (int r=0; r<nriv; r++) {
            // Include rivers whose latitude is at most lat_max:
            if (Lat_dat[r] <= lat_max) river_in.push_back(r);
        }
    } else {
        throw std::runtime_error(std::format("make_river_NPinput: ROMS setup '{}' not implemented!", r_tag));
    }
    if (verbose) std::println("   number of rivers in ROMS domain = {}", river_in.size());

    // Initialize river load field on ROMS grid, with the same time resulution as
    // the river input data:
    typedef boost::multi_array<float, 2> array_2d;
    typedef array_2d::index index2d;
    typedef boost::multi_array<float, 3> array_3d;
    typedef array_3d::index index;
    array_2d N_load(boost::extents[ny][nx]);
    array_2d P_load(boost::extents[ny][nx]);
    std::fill(N_load.data(), N_load.data()+N_load.num_elements(), 0.0);
    std::fill(P_load.data(), P_load.data()+P_load.num_elements(), 0.0);
    // Go through rivers lying within the ROMS domain and find closest grid point:
    std::println("   find grid cells nearest to river mouths on ROMS grid");
    std::cout << std::flush;
    double score, score_min;
    int i_min, j_min;
    double dlon, dlat;
    // Loop over those rivers which were included: note that we assume that Ndat[i]
    // and Pdat[i] refer to the same river, for all i.
    for (auto r : river_in) {
        i_min = -1;
        j_min = -1;
        score_min = 1e23;
        for (int j=0; j<ny; ++j) {
            for (int i=0; i<nx; ++i) {
                if (mask_rho[j*nx+i] == 1) {
                    // Ocean:
                    dlat = deg2rad*(Lat_dat[r]-lat_rho[j*nx+i]);
                    dlon = deg2rad*(Lon_dat[r]-lon_rho[j*nx+i]);
                    score = std::asin(
                        std::sqrt(
                            std::sin(0.5*dlat)*std::sin(0.5*dlat) +
                            std::cos(deg2rad*Lat_dat[r])*std::cos(deg2rad*lat_rho[j*nx+i]) *
                            std::sin(0.5*dlon)*std::sin(0.5*dlon)
                        ));
                    // score = (Lon_dat[r]-lon_rho[j*nx+i])*(Lon_dat[r]-lon_rho[j*nx+i]) +
                    //         (Lat_dat[r]-lat_rho[j*nx+i])*(Lat_dat[r]-lat_rho[j*nx+i]);
                    if (score < score_min) {
                        // Store new minimum along with its index:
                        score_min = score;
                        i_min = i;
                        j_min = j;
                    }
                }
            }
        }
        // Store N and P input at closest location of the ROMS grid:
        if (!std::isnan(Ndat[r])) {
            N_load[j_min][i_min] += Ndat[r];
        }
        if (!std::isnan(Pdat[r])) {
            P_load[j_min][i_min] += Pdat[r];
        }
    }

    // Spread river N and P input on the surface:
    int extraboxes, istart, iend, jstart, jend, idx;
    float *dist, *dist_weighted;
    std::println("   spreading river N and P discharge");
    std::cout << std::flush;
    array_3d Nload_spread(boost::extents[nt_clim][ny][nx]);
    array_3d Pload_spread(boost::extents[nt_clim][ny][nx]);
    int count = 0;
    int countextrab = 0;
    float NaNf = nanf("mynan");
    double dist_total;
    double dist_max = 1e-8;
    double dist_new;
    // Mean earth radius (IUGG):
    double er = 6371.009;
    // Inititalize Nload_spread and Pdat_spread:
    std::fill(Nload_spread.data(), Nload_spread.data()+Nload_spread.num_elements(), 0.0);
    std::fill(Pload_spread.data(), Pload_spread.data()+Pload_spread.num_elements(), 0.0);
    // Check if a swflux file was given:
    bool swflux_present = (river_swflux_file.length()>0);
    std::println("   swflux file given: {}", swflux_present);
    NcFile nc_swflux;
    array_3d river_swflux(boost::extents[12][ny][nx]);
    if (swflux_present) {
        // Read monthly river swflux to scale nutrients with seasonal cycle:
        NcVar v_swflux;
        std::println("   open swflux file: {}", river_swflux_file);
        std::cout << std::flush;
        nc_swflux.open(river_swflux_file, NcFile::read);
        size_t nt_swflux = nc_swflux.getDim("swf_time").getSize();
        std::println("   number of swflux time records: {}", nt_swflux);
        std::cout << std::flush;
        if (nt_swflux != 12) {
            auto msg = std::format(
                "make_river_NPinput: incorrect number of time records found for swflux: {} instead of 12",
                nt_swflux);
            throw std::runtime_error(msg);
        }
        v_swflux = nc_swflux.getVar("swflux");
        v_swflux.getVar(river_swflux.data());
    } else {
        std::println("   no swflux file given: river N and P input will be constant in time");
    }
    // Loop for spreading Ndat_clim and Pdat_clim:
    int min_extraboxes = 6;
    double mean_flow, delta_flow, mdev, coeff;
    // The following 2 variables will only be used if a swflux file was given:
    double riv_swflux_sum = 0.0;
    size_t riv_swflux_count = 0;
    std::println("   spreading river input");
    std::cout << std::flush;
    for (index j=0; j<ny; ++j) {
        for (index i=0; i<nx; ++i) {
            if (N_load[j][i]>0.0 || P_load[j][i]>0.0) {
                // Number of surrounding indices to take: min=3, max=7 depending on
                // absolute water runoff  
                // (the max option was for the case of the "constant radius" spread)
                extraboxes = std::max((double)min_extraboxes,std::trunc(Max_dist*pn[j*nx+i]));
                // Define box indices, on ROMS grid:
                istart = std::max(0,((int)i-extraboxes));
                jstart = std::max(0,((int)j-extraboxes));
                iend = std::min((int)nx-1,((int)i+extraboxes));
                jend = std::min((int)ny-1,((int)j+extraboxes));
                // Allocate arrays of shape jend-jstart+1, iend-istart+1:
                dist = new float[(iend-istart+1)*(jend-jstart+1)];
                dist_weighted = new float[(iend-istart+1)*(jend-jstart+1)];
                for (int k=0; k<(iend-istart+1)*(jend-jstart+1); ++k) dist[k] = NaNf;
                // Compute distances from cell (j,i):
                dist_max = 1e-8;
                for (int jbox=jstart; jbox<=jend; ++jbox)
                    for (int ibox=istart; ibox<=iend; ++ibox)
                        if (mask_rho[jbox*nx+ibox]==1) {
                            dlat = deg2rad*(lat_rho[jbox*nx+ibox] - lat_rho[j*nx+i]);
                            dlon = deg2rad*(lon_rho[jbox*nx+ibox] - lon_rho[j*nx+i]);
                            // Compute distance on earth of cells (j,i) and (jbox,ibox):
                            dist_new = er*2*std::asin(
                                std::sqrt(
                                    std::sin(0.5*dlat)*std::sin(0.5*dlat) +
                                    std::cos(deg2rad*lat_rho[jbox*nx+ibox])*std::cos(deg2rad*lat_rho[j*nx+i]) *
                                    std::sin(0.5*dlon)*std::sin(0.5*dlon)
                                ));
                            dist[(jbox-jstart)*(iend-istart+1)+ibox-istart] = dist_new;
                            if (dist_new > dist_max) dist_max = dist_new;
                        }
                // Construct weighting array:
                if (spreading == "gaussian") {
                    for (int jbox=jstart; jbox<=jend; ++jbox)
                        for (int ibox=istart; ibox<=iend; ++ibox) {
                            idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                            // Weighting with the square of the distance:
                            dist_weighted[idx] = std::exp(-(dist[idx]/(dist_max/2))*(dist[idx]/(dist_max/2)));
                        }
                    }
                else {
                    for (int jbox=jstart; jbox<=jend; ++jbox)
                        for (int ibox=istart; ibox<=iend; ++ibox) {
                            idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                            dist_weighted[idx] = 1-(dist[idx]/dist_max);
                        }
                }
                // Normalize dist_weighted so that it contains weights:
                dist_total = 0.0;
                for (int jbox=jstart; jbox<=jend; ++jbox)
                    for (int ibox=istart; ibox<=iend; ++ibox) {
                        idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                        if (!std::isnan(dist_weighted[idx])) dist_total += dist_weighted[idx];
                    }
                if (dist_total == 0.0) {
                    throw std::runtime_error("dist_total is zero: no normalization of weights possible");
                }
                for (int jbox=jstart; jbox<=jend; ++jbox)
                    for (int ibox=istart; ibox<=iend; ++ibox) {
                        idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                        dist_weighted[idx] = dist_weighted[idx]/dist_total;
                    }
                if (swflux_present) {
                    // Determine mean freshwater runoff:
                    riv_swflux_sum = 0.0;
                    riv_swflux_count = 0;
                    // Compute mean_flow = nanmean(river_swflux(i,j,:))
                    for (int m=0; m<12; ++m) {
                        if (!std::isnan(river_swflux[m][j][i])) {
                            riv_swflux_sum += river_swflux[m][j][i];
                            riv_swflux_count++;
                        }
                    }
                    mean_flow = riv_swflux_sum / riv_swflux_count;
                    // Spread the weighted data across the box:
                    for (int m=0; m<12; ++m) {
                        // Determine freshwater seasonal cycle:
                        delta_flow = river_swflux[m][j][i] - mean_flow;
                        mdev = delta_flow / mean_flow;
                        if (std::isnan(mdev)) mdev = 0.0;
                        coeff = 1 + mdev;
                        for (int jbox=jstart; jbox<=jend; ++jbox)
                            for (int ibox=istart; ibox<=iend; ++ibox)
                                if (mask_rho[jbox*nx+ibox]==1) {
                                    idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                                    Nload_spread[m][jbox][ibox] += N_load[j][i]*dist_weighted[idx]*coeff;
                                    Pload_spread[m][jbox][ibox] += P_load[j][i]*dist_weighted[idx]*coeff;
                                }
                    }
                } else {
                    // No seansonal cycle is imposed on the river nutrient input:
                    for (int m=0; m<12; ++m)
                        for (int jbox=jstart; jbox<=jend; ++jbox)
                            for (int ibox=istart; ibox<=iend; ++ibox)
                                if (mask_rho[jbox*nx+ibox]==1) {
                                    idx = (jbox-jstart)*(iend-istart+1)+ibox-istart;
                                    Nload_spread[m][jbox][ibox] += N_load[j][i]*dist_weighted[idx];
                                    Pload_spread[m][jbox][ibox] += P_load[j][i]*dist_weighted[idx];
                                }
                }
                delete[] dist;
                delete[] dist_weighted;
            }
        }
    }
    if (swflux_present) nc_swflux.close();
    std::println("   spreading done");
    std::cout << std::flush;

    // Check mass conservation of spreading:
    // mean over m of Σ_{j,i} Nload_spread[m][j][i] * area[j,i] * 365.25 
    //   ==   Σ_{r in river_in} Ndat[r]
    std::println("   mass conservation check: N");
    double mass1[12], mass1_sum, mass1_monmean;
    double mass2 = 0.0;
    for (int m=0; m<12; ++m) {
        mass1[m] = 0.0;
        for (index j=0; j<ny; ++j) {
            for (index i=0; i<nx; ++i) {
                mass1[m] += Nload_spread[m][j][i];
            }
        }
    }
    mass1_sum = 0.0;
    for (int m=0; m<12; ++m) mass1_sum += mass1[m];
    mass1_monmean = mass1_sum/12.0;
    for (auto r : river_in) {
        mass2 += Ndat[r];
    }
    std::println("      mass from Nload_spread  = {} kg/yr", mass1_monmean);
    std::println("      mass from Ndat          = {} kg/yr", mass2);
    std::cout << std::flush;
    std::println("   mass conservation check: P");
    mass2 = 0.0;
    for (int m=0; m<12; ++m) {
        mass1[m] = 0.0;
        for (index j=0; j<ny; ++j) {
            for (index i=0; i<nx; ++i) {
                mass1[m] += Pload_spread[m][j][i];
            }
        }
    }
    mass1_sum = 0.0;
    for (int m=0; m<12; ++m) mass1_sum += mass1[m];
    mass1_monmean = mass1_sum/12.0;
    for (auto r : river_in) {
        mass2 += Pdat[r];
    }
    std::println("      mass from Pload_spread  = {} kg/yr", mass1_monmean);
    std::println("      mass from Pdat          = {} kg/yr", mass2);
    std::cout << std::flush;

    // Convert units to what ROMS expects (kg day-1 m-2):
    for (index m=0; m<nt_clim; ++m)
        for (index j=0; j<ny; ++j)
            for (index i=0; i<nx; ++i) {
                // Change units from kg yr-1 to kg day-1:
                Nload_spread[m][j][i] /= 365.25;
                Pload_spread[m][j][i] /= 365.25;
                // Change units from kg day-1 to kg day-1 m-2:
                Nload_spread[m][j][i] /= area[j*nx+i];
                Pload_spread[m][j][i] /= area[j*nx+i];
            }
    // Save monthly data to Netcdf file:
    std::println("   save monthly data to file: {}", output_file);
    // Open output file for appending:
    NcFile nc_out(output_file, NcFile::FileMode::write);
    nc_out.addDim("din_river_time", nt_clim);
    nc_out.addDim("dip_river_time", nt_clim);
    // Create variable "din_river_flux":
    const char *attval;
    NcVar v_din  = nc_out.addVar("din_river_flux", "float", {"din_river_time", "eta_rho", "xi_rho"});
    attval = "River load of Nitrogen";
    v_din.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    attval = "kg day-1 m-2";
    v_din.putAtt("units", NcType::nc_CHAR, strlen(attval), attval);
    attval = "Average over 1970-2000";
    v_din.putAtt("description", NcType::nc_CHAR, strlen(attval), attval);
    attval = "lon_rho lat_rho";
    v_din.putAtt("coordinates", NcType::nc_CHAR, strlen(attval), attval);
    attval = N_csv_file.c_str();
    v_din.putAtt("data_source", NcType::nc_CHAR, strlen(attval), attval);
    // Create variable "dip_river_flux":
    NcVar v_dip  = nc_out.addVar("dip_river_flux", "float", {"dip_river_time", "eta_rho", "xi_rho"});
    attval = "River load of Phosphate";
    v_dip.putAtt("long_name", NcType::nc_CHAR, strlen(attval), attval);
    attval = "kg day-1 m-2";
    v_dip.putAtt("units", NcType::nc_CHAR, strlen(attval), attval);
    attval = "Average over 1970-2000";
    v_dip.putAtt("description", NcType::nc_CHAR, strlen(attval), attval);
    attval = "lon_rho lat_rho";
    v_dip.putAtt("coordinates", NcType::nc_CHAR, strlen(attval), attval);
    attval = P_csv_file.c_str();
    v_dip.putAtt("data_source", NcType::nc_CHAR, strlen(attval), attval);
    // Write data:
    v_din.putVar(&Nload_spread[0][0][0]);
    v_dip.putVar(&Pload_spread[0][0][0]);

    // Free pointers:
    delete[] Lat_dat;
    delete[] Lon_dat;
    delete[] Ndat;
    delete[] Pdat;
    delete[] lon_rho;
    delete[] lat_rho;
    delete[] mask_rho;
    delete[] pm;
    delete[] pn;
    delete[] area;

    std::println("------- END of ROMS_forcing::make_river_NPimput -------\n");
    std::cout.flush();

    return output_file;
}

use_container = False

if use_container:
    UP_data_dir = '/workspace/datasets'
    # era_path_default = UP_data_dir + '/era5'
    # DFS_data_dir = UP_data_dir + '/dfs5.2_factors/'
    # Dai_river_runoff_dir = UP_data_dir + '/river_runoff_dai/'
    # Ocean_3d_input = UP_data_dir + '/romspy_input'
    ROMS_grd = '/workspace/ROMS'
    ROMS_files = '/workspace/ROMS'
    cdo = "/workspace/.pixi/envs/default/bin/cdo"
    ncks = "/workspace/.pixi/envs/default/bin/ncks"
    ncap2 = "/workspace/.pixi/envs/default/bin/ncap2"
    ncrcat = "/workspace/.pixi/envs/default/bin/ncrcat"
    ncpdq = "/workspace/.pixi/envs/default/bin/ncpdq"
    nccopy = "/workspace/.pixi/envs/default/bin/nccopy"
    ncrename = "/workspace/.pixi/envs/default/bin/ncrename"
else:
    UP_data_dir = '/net/sea/work/datasets'
    # Paths to ERA data files, for those variables which are not in
    # /net/sea/work/datasets/gridded/atmosphere/2d/reanalysis/era5/hourly
    era_paths = {'surface_press':  '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/sp/1hr',
                 'Tair_dew': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/d2m/1hr',
                 'uwnd': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/u10/1hr',
                 'vwnd': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/v10/1hr',
                 'Tair': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/2t/1hr',
                 'lwrad_down': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/msdwlwrf/1hr',
                 'rain': '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/CESM_ERA5/mtpr/1hr',}
    ROMS_grd = "/net/sea/work/jahaerri/roms/inputs/humpac15_Ncycle/grd"
    ROMS_files = "/net/sea/work/koehne/roms/inputs/humpac15/hindcast_1979_2019/frc/corr_fields_seaice/365days"
    cdo = "/usr/local/bin/cdo"
    ncks = "/usr/local/bin/ncks"
    ncap2 = "/usr/local/bin/ncap2"
    ncrcat = "/usr/local/bin/ncrcat"
    ncpdq = "/usr/local/bin/ncpdq"
    nccopy = "/usr/bin/nccopy"
    ncrename = "/usr/local/bin/ncrename"
era_path_default = UP_data_dir + '/gridded/atmosphere/2d/reanalysis/era5'
DFS_data_dir = UP_data_dir + '/gridded/atmosphere/2d/reanalysis/drakkar_forcing_set_5.2/dfs5.2_factors/'
Dai_river_runoff_dir = UP_data_dir + '/ungridded/surface/ocean/freshwater/river_runoff_dai/'
# CSV files containing N and P river input (in ky/yr):
river_Ninput_csv = UP_data_dir + "/ungridded/ocean/for_romstools/Nload_ocean.csv"
river_Pinput_csv = UP_data_dir + "/ungridded/ocean/for_romstools/Pload_ocean.csv"
Ocean_3d_input = UP_data_dir + '/gridded/ocean/3d/model/romspy_input'
# File containing basin indices (used for Lee et al method to compute surface Alk):
Ocean_basin_file = UP_data_dir + '/gridded/ocean/2d/generaldata/basin_indx.cdf'
Ocean_basin_grid = 'r360x180'
# Paths to GLODAP Alk and DIC files:
Alk_GLODAP = UP_data_dir + '/gridded/ocean/3d/observation/glodap/v2/TAlk_landfill.nc'
DIC_GLODAP = UP_data_dir + '/gridded/ocean/3d/observation/glodap/v2/DIC_landfill.nc'
# Maximum value for the highest layer without seasonal variations of Alk and DIC
# in z clim file (a temporary file created by the clim adjustment add_Alk_DIC)
# The next layer above has seasonal variations. The closest z-level of the
# z clim file to the given value will be chosen.
max_depth_seas = 350 # m
# Monthly climatologies used for ROMS inital and boundary conditions:
pco2oc_mon_data = UP_data_dir + '/gridded/ocean/2d/observation/pco2/takahashi/2008/dpco2_climatology_T09_rev_landfill.nc'
pco2oc_mon_var = 'pco2_sw'
po4_mon_data = UP_data_dir + '/gridded/ocean/3d/observation/woa/2018/phosphate/all/1.00/woa18_all_p_monthly_landfilled_mmolperm3.nc'
po4_mon_var = 'p_an'
sio3_mon_data = UP_data_dir + '/gridded/ocean/3d/observation/woa/2018/silicate/all/1.00/woa18_all_i_monthly_landfilled_mmolperm3.nc'
sio3_mon_var = 'i_an'
clim_mon = {}
clim_mon['pCO2_oc'] = {'data': pco2oc_mon_data, 'var': pco2oc_mon_var}
clim_mon['PO4'] = {'data': po4_mon_data, 'var': po4_mon_var}
clim_mon['SiO3'] = {'data': sio3_mon_data, 'var': sio3_mon_var}
# Flag indicating whether a N2O spinup data file is to be stored:
n2o_write_spinup_file = False

# Flag which decides whether bulk or flux forcing is to be created:
use_bulk_fluxes = True
# Set the following flag to False in case you want to look at temporary
# frc or clim files created by ROMSpy, e.g. for debugging:
remove_temporary_clim_files = True
remove_temporary_frc_files = True
cdo_omp_nthreads = 32

ini_vars_2d = [
    ["ubar", "vertically integrated u-momentum component", "meter second-1"],
    ["vbar", "vertically integrated v-momentum component", "meter second-1"],
    ["zeta", "free-surface", "meter"],
]
ini_vars_3d = [
    ["u", "u-momentum component", "meter second-1"],
    ["v", "v-momentum component", "meter second-1"],
    ["temp", "potential temperature", "Celsius"],
    ["salt", "salinity", "PSU"],
    ["NO3", "Nitrate", "mmol m-3"],
    ["NH4", "Ammonia", "mmol m-3"],
    ["PO4", "Phosphate", "mmol m-3"],
    ["SiO3", "Silicate", "mmol m-3"],
    ["O2", "Oxygen", "mmol m-3"],
    ["Fe", "Dissolved iron", "mmol Fe m-3"],
    ["DIC", "Dissolved inorganic carbon", "mmol C m-3"],
    ["Alk", "Alkalinity", "mmol m-3"],
    ["DOC", "Dissolved organic carbon", "mmol C m-3"],
    ["DON", "Dissolved organic nitrogen", "mmol N m-3"],
    ["DONR", "Dissolved organic nitrogen", "mmol N m-3"],
    ["DOP", "Dissolved organic phosphate", "mmol P m-3"],
    ["DOPR", "Dissolved organic phosphate", "mmol P m-3"],
    ["DOFE", "Dissolved organic iron", "mmol Fe m-3"],
    ['SPCHL','Small phytoplankton chlorophyll','mg Chla m-3'],
    ['DIATCHL','Diatom chlorophyll','mg Chla m-3'],
    ['DIAZCHL','Diazotroph chlorophyll','mg Chla m-3'],
    ['SPC','Small phytoplankton carbon','mMol C m-3'],
    ['SPFE','Small phytoplankton iron','mmol Fe m-3'],
    ['SPCACO3','Small phytoplankton carbonate','mmol CaCO3 m-3'],
    ['DIATC','Diatom carbon','mMol C m-3'],
    ['DIATSI','Diatom silicate','mmol Si m-3 '],
    ['DIATFE','Diatom iron','mmol Fe m-3'],
    ['DIAZC','Diazotroph carbon','mmol C m-3'],
    ['DIAZFE','Diazotroph iron','mmol Fe m-3'],
    ['ZOOC','Zooplankton carbon','mg C m-3'],
]
ini_vars_all = ini_vars_2d + ini_vars_3d

##################### BIOLOGY #####################################################################
# How to split the total Chl into SP, Diat, and Diaz:
# CHL_SP_RATIO  = 0.9
# CHL_DIAT_RATIO = 0.09
# CHL_DIAZ_RATIO = 0.01
DOFE_value = 0.0001
# Note that the Chl variables (SPCHL, DIATCHL and DIAZCHL) are a
# BEC tracers obtained from scaling another BEC tracer (taken from
# bgc_tracer_list_MF.m):
scalefactor = 1.0  # scale factor to scale down ini CHL,C, and related nutrients (default=1)
BEC_scaled_tracers = [
    ['SPCHL','Small phytoplankton chlorophyll','mg Chla m-3','TOT_CHL',scalefactor*0.9],
    ['DIATCHL','Diatom chlorophyll','mg Chla m-3','SPCHL',0.1],
    ['DIAZCHL','Diazotroph chlorophyll','mg Chla m-3','SPCHL',0.01/0.9],
    ['SPC','Small phytoplankton carbon','mMol C m-3','SPCHL',5.],
    ['SPFE','Small phytoplankton iron','mmol Fe m-3','SPCHL',2.e-5],
    ['SPCACO3','Small phytoplankton carbonate','mmol CaCO3 m-3','SPCHL',0.1],
    ['DIATC','Diatom carbon','mMol C m-3','SPCHL',3*0.1],
    ['DIATSI','Diatom silicate','mmol Si m-3 ','SPCHL',0.1],
    ['DIATFE','Diatom iron','mmol Fe m-3','SPCHL',2.e-5*0.1],
    ['DIAZC','Diazotroph carbon','mmol C m-3','SPCHL',5*0.01/0.9],
    ['DIAZFE','Diazotroph iron','mmol Fe m-3','SPCHL',1.e-4*0.01/0.9],
    ['ZOOC','Zooplankton carbon','mg C m-3','SPCHL',5*0.4],
]
# Minumum Chla concentration:
CHLAmin = 0.01
# File containing DIC annual mean obtained from CESM (hindcast run 1751-2023):
CESM_DIC_ANN_MEANS = f'{Ocean_3d_input}/CESM_DIC_ann_1751-2023_1x1_landfill.nc'
# First and last year for which CESM_DIC_ANN_MEANS conatins data:
CESM_DIC_ANN_FIRST_YR = 1751
CESM_DIC_ANN_LAST_YR = 2023

# Depths giving the maximum values for the highest
# layer without seasonal variations of DIC. The next layer above has
# seasonal variations. The closest z-level of the OA file to the given
# values will be chosen.
max_depth_seas = 350  # m

N2O_URL = "https://gml.noaa.gov/aftp/data/hats/n2o/combined/GML_global_N2O.txt"

#! /usr/bin/env python

# Create 1h wind stress forcing files for Humpac15 setup.

import os
import sys

#sys.path.append('/home/loher/.local/lib/python3.9/site-packages')
sys.path.append('/home/loher/python/romspy')
sys.path.append('/workspace/code/romspy')
sys.path.append('/workspace/code/romspy/romspy')

from romspy import PreProcessorFrc
from romspy import forcing_adjustments, forcing_adjustments_clim
from romspy import forcing_adjustments_pco2
from romspy import PreProcessorClm, clim_adjustments
from romspy import PreProcessorIni, ini_adjustments
from romspy import PreProcessorBry, bry_adjustments
from romspy import clim_adjustments
from romspy import Global_settings

# Name of ROMS setup:
ROMSsetup = 'humpac15'
if Global_settings.use_container:
    # Path to ROMS grid file:
    ROMS_grid = f"{Global_settings.ROMS_grd}/humpac15_grd.nc"
    # Folder where output files will be stored:
    outdir = '/workspace/ROMSpy_output'
    # Path to sea and snow ice files:
    seaice_file = f"{Global_settings.ROMS_files}/humpac15_seaice_frc.nc"
    snowice_file = f"{Global_settings.ROMS_files}/humpac15_snowice_frc.nc"
    # ERA5 land-sea mask file:
    era_lsm_file = f"{Global_settings.era_path_default}/land_seamask.nc"
    # Folder for aux files:
    aux_folder = '/workspace/input/aux_files'
else:
    # Path to ROMS grid file:
    ROMS_grid = "/net/sea/work/jahaerri/roms/inputs/humpac15_Ncycle/grd/humpac15_grd.nc"
    # Folder where output files will be stored:
    outdir = '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/ROMSpy_output/ERA5_bulk'
    # Path to sea and snow ice files:
    seaice_file = "/net/sea/work/koehne/roms/inputs/humpac15/hindcast_1979_2019/frc/'\
        'corr_fields_seaice/365days/humpac15_seaice_frc.nc"
    snowice_file = "/net/sea/work/koehne/roms/inputs/humpac15/hindcast_1979_2019/frc/'\
        corr_fields_seaice/365days/humpac15_snowice_frc.nc"
    # ERA5 land-sea mask file:
    era_lsm_file = "/net/sea/work/datasets/gridded/atmosphere/2d/reanalysis/era5/land_seamask.nc"
    # Folder for aux files:
    aux_folder = '/net/sea/work/loher/ROMSpy_output/auxiliary_files'

era_lsm_var = "var172"
era_lsm_limit = 0.1

# The following list of dictionaries contains the information about what data is to
# be used for which variable.
sources = [
    # COADS data: note that airdens and SSS need to be put into separate items since they
    # use diferent grids.
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Air density: used for computing dQdSST:
            {'out': 'airdens',
                'in': 'airdens',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/airdens_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/airdens_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Surface salinity:
            {'out': 'SSS',
                'in': 'salinity',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sss_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sss_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Surface temp:
            {'out': 'sst',
                'in': 'sst',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sst_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sst_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Wind speed:
            {'out': 'w3',
                'in': 'w3',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/w3_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/w3_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Sea level specific humidity:
            {'out': 'qsea',
                'in': 'qsea',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/qsea_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/qsea_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    {
        'var_group': 'frc_COADS05',
        'ROMS_setup': ROMSsetup,
        'data_source': 'COADS05',
        'variables': [
            # Sea level air temperature:
            {'out': 'sat',
                'in': 'sat',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sat_landfill.cdf'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/observation/'\
                    'for_romstools/sat_landfill.cdf'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    # Dust:
    {
        'var_group': 'frc_dust',
        'ROMS_setup': ROMSsetup,
        'data_source': 'CESM',
        'variables': [
            # Dust deposition:
            {'out': 'dust',
                'in': 'DSTSF',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'dst79gnx_gx3v5.nc_inputCCSM_fill.nc'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'dst79gnx_gx3v5.nc_inputCCSM_fill.nc'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    # N deposition:
    {
        'var_group': 'frc_Ndep',
        'ROMS_setup': ROMSsetup,
        'data_source': 'CESM',
        'variables': [
            # NHx:
            {'out': 'nhy_flux',
                'in': 'NHx_deposition',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'ndep_nhx_1979-2006_gx1v6_c100612_clim_landfilled.nc'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'ndep_nhx_1979-2006_gx1v6_c100612_clim_landfilled.nc'],
            },
            # NOy:
            {'out': 'nox_flux',
                'in': 'NOy_deposition',
                'files': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'ndep_noy_1979-2006_gx1v6_c100612_clim_landfilled.nc'],
                'files_monthly': [Global_settings.UP_data_dir+'/gridded/atmosphere/2d/model/for_romstools/'\
                    'ndep_noy_1979-2006_gx1v6_c100612_clim_landfilled.nc'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    # Atm. pCO2:
    {
        'var_group': 'frc_pco2',
        'ROMS_setup': ROMSsetup,
        'data_source': 'pCO2',
        'variables': [
            # Dust deposition:
            {'out': 'pco2_air',
                'in': 'atm_co2',
                'files': [Global_settings.UP_data_dir+'/gridded/ocean/2d/observation/pco2/mpi_somffn_landschuetzer/'\
                    'for_romstools/atm_pco2_1979-2019_calculated_prepped_for_landfill_landfill.nc'],
            },
        ],
        'start_year_pco2_data': 1979,
        'vertical': False,
        'interpolation_method': 'bil',
    },
    # ERA5 variables: note that this must be the last item in the sources list, so all other data
    # sources need to be inserted before this one.
    {
        'ROMS_setup': ROMSsetup,
        'data_source': 'ERA5',
        'variables': [
            {'out': 'uwnd', 'in': 'u10'},
            {'out': 'vwnd', 'in': 'v10'},
            {'out': 'swrad', 'in': 'ssr'},
            {'out': 'rain', 'in': 'mtpr'},
            {'out': 'SST', 'in': 'sst'},
            {'out': 'Tair', 'in': '2t'},
            {'out': 'Tair_dew', 'in': 'd2m'},
            {'out': 'surface_press', 'in': 'sp'},
            {'out': 'lwrad_down', 'in': 'msdwlwrf'},
        ],
        'base_folder': f'{Global_settings.era_path_default}/',
        'interpolation_method': 'bil',
        'time_resolution': '1h',   # '1d': daily forcing, '4h': 4h resolution
        'start_year_run': 1979,  # defines the start of all forcing time axes
        'end_year_run': 2025,    # last year of ROMS run
        'start_year': 1981,  # frist year for which to create forcing files
        'end_year': 1981,    # last year for which to create forcing files
        'use_cyclic_time_axes': False, # whether the time axes in the forcing are cyclic or not
        # Note: use_cyclic_time_axes has no effect on climatological forcings like dQdSST. It
        # applies only to high frequency (hourly, daily) forcing data.
        'extend_taxes_all_years': True,
        'auxiliary_folder': aux_folder,
        #'riv_NP_swflux_file': "/some/path/to/file",
    },
]

if Global_settings.use_bulk_fluxes:
    print("Create forcing for bulk formula setup")
else:
    msg = "Global_settings.use_bulk_fluxes if false, but must be set to true"
    raise ValueError(msg)
print("Output folder: "+outdir)
# Forcing files:
preproc_frc = PreProcessorFrc(ROMSsetup, outdir, ROMS_grid, sources,
        layers=64, hc=250.0, tcline=250.0, theta_s=10.0, theta_b=4,
        seaice_file=seaice_file, snowice_file=snowice_file,
        fillmiss_after_hor=False, use_ROMS_grdfile=True,
        lsm_file=era_lsm_file, lsm_var=era_lsm_var, lsm_limit=era_lsm_limit,
        do_seaice_correction=False, verbose=1)
preproc_frc.adjustments = forcing_adjustments
preproc_frc.adjustments_clim = forcing_adjustments_clim
preproc_frc.adjustments_pco2 = forcing_adjustments_pco2
preproc_frc.obc = [1, 0, 0, 0] # open at [S, E, N, W]
preproc_frc.make()

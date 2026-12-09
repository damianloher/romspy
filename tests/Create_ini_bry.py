#! /usr/bin/env python

# Run within conda env "romspy".

import sys
#sys.path.append('/home/loher/.local/lib/python3.9/site-packages')
sys.path.append('/home/loher/python/romspy')

from romspy import PreProcessorBioFrc, forcing_adjustments
from romspy import PreProcessorClm, clim_adjustments
from romspy import PreProcessorIni, ini_adjustments
from romspy import PreProcessorBry, bry_adjustments
from romspy import Global_settings

# Name of ROMS setup:
ROMSsetup = 'pactcs30'
# Path to ROMS grid file:
ROMS_grid = "/net/sea/work/loher/ROMSOC/grd/pactcs30_grd.nc"
# Folder where output files will be stored:
#outdir = '/net/sea/work/loher/ROMSpy_output/clm02'
outdir = '/net/sea/work/NO_IAC_BACKUPS_DIR/loher/ROMSpy_output/clim'
# Year of initial conditions: ini file will be created at Jan 1 of that year
ini_year = 1979


sources_clm = [
    # Temp, salt: note that there is a list of files for each variable
    {
        'ROMS_setup': ROMSsetup,
        'variables': [
            {'out': 'temp', 'in': 't_an', 'files': [],
             'files_monthly':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/temperature/decav/0.25/woa18_decav_t_monthly_0m-5500m_landfilled.nc'],
             'vertical': True
            },
            {'out': 'salt', 'in': 's_an', 'files': [],
             'files_monthly':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/salinity/decav/0.25/woa18_decav_s_monthly_0m-5500m_landfilled.nc'],
             'vertical': True
            },
            {'out': 'zeta', 'in': 'msla', 'conv': 0.01, 'files':
             ['/net/sea/work/datasets/gridded/ocean/2d/observation/ssh/aviso_for_romstools/msla_clim_global_merged_h_y1993_2009_landfill.nc'],
             'files_monthly':
             ['/net/sea/work/datasets/gridded/ocean/2d/observation/ssh/aviso_for_romstools/msla_clim_global_merged_h_y1993_2009_landfill.nc'],
             'vertical': False
            },
            # Currents:
            {'out': 'u', 'in': 'u', 'files':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/for_romstools/soda3.4.2.mn_ocean_1980-2017_selvars_landfill_regridded.nc'],
             'files_monthly':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/for_romstools/soda3.4.2.mn_ocean_1980-2017_selvars_landfill_regridded.nc'],
             'vertical': True
            },
            {'out': 'v', 'in': 'v', 'files':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/for_romstools/soda3.4.2.mn_ocean_1980-2017_selvars_landfill_regridded.nc'],
             'files_monthly':
             ['/net/sea/work/datasets/gridded/ocean/3d/observation/for_romstools/soda3.4.2.mn_ocean_1980-2017_selvars_landfill_regridded.nc'],
             'vertical': True
            },
        ],
        'interpolation_method': 'bil',
    },
    # Biology 2d variables:
    {
        'var_group': 'Bio_BEC_2d',
        'variables': [
            # Chl [mg/m^3]:
            {'out': 'TOT_CHL_SURF',
             'in': 'chlorophyll',
             'files': [Global_settings.UP_data_dir+'/gridded/ocean/2d/observation/chl/seawifs_romstools/chla_mon_landfill.cdf'],
             'files_monthly': [Global_settings.UP_data_dir+'/gridded/ocean/2d/observation/chl/seawifs_romstools/chla_mon_landfill.cdf'],
            },
            # Oceanic pCO2:
            {'out': 'pCO2_ocean_SURF',
             'in': 'pco2_sw',
             'files': [Global_settings.UP_data_dir+'/gridded/ocean/2d/observation/pco2/takahashi/2008/dpco2_climatology_T09_rev_landfill.nc'],
             'files_monthly': [Global_settings.UP_data_dir+'/gridded/ocean/2d/observation/pco2/takahashi/2008/dpco2_climatology_T09_rev_landfill.nc'],
            },
        ],
        'vertical': False,
        'interpolation_method': 'bil',
    },
    # Biology 3d variables:
    {
        'var_group': 'Bio_BEC_3d',
        'variables': [
            # {'out': 'Alk_GLODAP',
            #  'in': 'TALK',
            #  'files': [Global_settings.UP_data_dir+'/gridded/ocean/3d/observation/glodap/v2/TAlk_landfill.nc'],
            # },
            # {'out': 'DIC_GLODAP',
            #  'in': 'TCO2',
            #  'files': [Global_settings.UP_data_dir+'/gridded/ocean/3d/observation/glodap/v2/DIC_landfill.nc'],
            # },
            {'out': 'NO3',
             'in': 'n_an',
             'files': [],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/nitrate/all/1.00/woa18_all_n_monthly_landfilled_mmolperm3.nc']
            },
            {'out': 'PO4',
             'in': 'p_an',
             'files':
                 ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/phosphate/all/1.00/woa18_all_p_annual_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/phosphate/all/1.00/woa18_all_p_seasonal_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/phosphate/all/1.00/woa18_all_p_monthly_landfilled_mmolperm3.nc',
                 ],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/phosphate/all/1.00/woa18_all_p_monthly_landfilled_mmolperm3.nc']
            },
            {'out': 'SiO3',
             'in': 'i_an',
             'files':
                 ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/silicate/all/1.00/woa18_all_i_annual_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/silicate/all/1.00/woa18_all_i_seasonal_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/silicate/all/1.00/woa18_all_i_monthly_landfilled_mmolperm3.nc',
                 ],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018/silicate/all/1.00/woa18_all_i_monthly_landfilled_mmolperm3.nc']
            },
            {'out': 'O2',
             'in': 'o_an',
             'files':
                 ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018//oxygen/all/1.00/woa18_all_o_annual_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018//oxygen/all/1.00/woa18_all_o_seasonal_landfilled_mmolperm3.nc',
                  '/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018//oxygen/all/1.00/woa18_all_o_monthly_landfilled_mmolperm3.nc',
                 ],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/observation/woa/2018//oxygen/all/1.00/woa18_all_o_monthly_landfilled_mmolperm3.nc']
            },
            {'out': 'Fe',
             'in': 'Fe',
             'files': ['/net/sea/work/datasets/gridded/ocean/3d/model/ccsm/iron/ETHZ_L1_46.1k_Anth_Mon.pop.h.1981-2000_Femon.nc'],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/model/ccsm/iron/ETHZ_L1_46.1k_Anth_Mon.pop.h.1981-2000_Femon.nc']
            },
            {'out': ['DOC','DON','DONr','DOP','DOPr','NH4'],
             'in': ['DOC','DON','DONr','DOP','DOPr','NH4'],
             'files': ['/net/sea/work/datasets/gridded/ocean/3d/model/ccsm/output/GIAF_T62_gx16_spinup_varco2_try2.pop.h_climatology_landfilled.nc'],
             'files_monthly':
               ['/net/sea/work/datasets/gridded/ocean/3d/model/ccsm/output/GIAF_T62_gx16_spinup_varco2_try2.pop.h_climatology_landfilled.nc']
            },
        ],
        'vertical': True,
        'interpolation_method': 'bil',
    },
]

print("Output folder: "+outdir)

# Create clim file (will be used for initial and boundary conditions):
preproc_clm = PreProcessorClm(ROMSsetup, outdir, ROMS_grid, sources_clm, layers=64, hc=250.0,
                           tcline=250.0, theta_s=10.0, theta_b=4,
                           use_ROMS_grdfile=True,
                           fillmiss_after_hor=False, verbose=1)
preproc_clm.adjustments = clim_adjustments
#preproc_clm.mark_as_vectors('u','v')
preproc_clm.obc = [1, 0, 0, 0] # open at [S, E, N, W]
preproc_clm.make()

# Initial condition:
clm_file = f"{outdir}/{ROMSsetup}_clm.nc"
preproc_ini = PreProcessorIni(ROMSsetup, outdir, ROMS_grid, ini_year, clm_file,
                layers=64)
preproc_ini.adjustments = ini_adjustments
preproc_ini.make()

# Boundary files:
preproc_bry = PreProcessorBry(clm_file, ROMSsetup, ROMS_grid,
                              obc=[1,0,0,0], layers=64, hc=250.0, tcline=250.0,
                              theta_s=10.0, theta_b=4.0, verbose=True)
preproc_bry.adjustments = bry_adjustments
preproc_bry.make()

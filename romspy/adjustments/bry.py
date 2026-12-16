"""
Author: Damian Loher
License: GNU GPL2+
"""

import netCDF4
import os
import subprocess
from romspy import Global_settings

# Corrects DIC based on CESM output given on a 1x1 grid:
def dic_adjustment(file: str, **kwargs):
    # Years for which to compute DIC difference
    # More precisely, DIC[yr] - DIC[dic_clm_year] is computed on the ROMS grid
    # where yr is in the range [bry_first_yr,bry_last_yr].
    # import pdb
    # pdb.set_trace()
    sources = kwargs['sources']
    #group_index = kwargs['group_index']
    zlev_rho = kwargs['z_level_rho']
    outdir = kwargs["outdir"]
    roms_setup = kwargs["ROMS_setup"]
    # ROMS grid file:
    grd_file = kwargs['grd_file']
    # if not 'var_group' in sources[group_index]:
    #     msg = "did not find 'var_group' in sources[group_index]"
    #     raise ValueError(msg)
    # vgrp = sources[group_index]['var_group']
    # if vgrp != "Bio_BEC_3d":
    #     msg = f"unkown 'var_group' found in sources[group_index]: {vgrp}"
    #     raise ValueError(msg)
    # Look for DIC entry and find year of DIC clim used:
    dic_clm_year = kwargs["dic_clm_year"]
    # First and last year for which to produce bry files with extrapolated DIC:
    bry_first_yr = kwargs['bry_first_yr']
    bry_last_yr = kwargs['bry_last_yr']
    if dic_clm_year < Global_settings.CESM_DIC_ANN_FIRST_YR:
        msg = f'year_first must be >= {Global_settings.CESM_DIC_ANN_FIRST_YR}'
        raise ValueError(msg)
    # Regrid DIC file to ROMS grid:
    f_dic = Global_settings.CESM_DIC_ANN_MEANS
    print("   interpolate annual DIC means to ROMS grid")
    f_dic_tmp = f"{outdir}/DIC_annual_tmp.nc"
    cmd = [Global_settings.cdo,f"-remapbil,{grd_file}",
            f_dic,f_dic_tmp]
    subprocess.run(cmd, check=True)
    # Vertical interpolation to ROMS sigma levels:
    f_dic_annual = f"{outdir}/DIC_annual_roms.nc"
    from romspy.interpolation.vertical import vert_interpolate
    import cdo
    cdo = cdo.Cdo()
    cdo_options = '-P 8'
    weight_dir = os.path.join(outdir, "weights")
    vertical_variables = ['DIC']
    outfile = vert_interpolate(cdo, f_dic_tmp, f_dic_annual, weight_dir, vertical_variables,
            zlev_rho, {}, cdo_options, True)
    f_bry = f"{outdir}/{roms_setup}_bry.nc"
    for yr in range(bry_first_yr,bry_last_yr+1):
        if yr > Global_settings.CESM_DIC_ANN_LAST_YR:
            msg = f'year_second must be <= {Global_settings.CESM_DIC_ANN_LAST_YR}'
            raise ValueError(msg)
        print(f"   create bry file for {yr}")
        f_bry_yr = f"{outdir}/{roms_setup}_bry_{yr}.nc"
        # Get difference of DIC annual means, on ROMS grid:
        nc = netCDF4.Dataset(f_dic_annual,'r')
        t1 = dic_clm_year - Global_settings.CESM_DIC_ANN_FIRST_YR
        t2 = yr - Global_settings.CESM_DIC_ANN_FIRST_YR
        # Compute DIC difference (shape zyx):
        delta_dic = (nc.variables['DIC'][t2,:] - nc.variables['DIC'][t1,:])
        nc.close()
        # Create copy of bry file for current year:
        cmd = ["/usr/bin/cp",f_bry,f_bry_yr]
        subprocess.run(cmd, check=True)
        nc = netCDF4.Dataset(f_bry_yr,'a')
        nt = len(nc.dimensions['bry_time'])
        # Look for DIC related variables:
        if 'DIC_south' in nc.variables:
            vobj = nc.variables['DIC_south']
            for t in range(nt):
                vobj[t,:] += delta_dic[:,0,:]
        elif 'DIC_north' in nc.variables:
            vobj = nc.variables['DIC_north']
            for t in range(nt):
                vobj[t,:] += delta_dic[:,-1,:]
        elif 'DIC_west' in nc.variables:
            vobj = nc.variables['DIC_west']
            for t in range(nt):
                vobj[t,:] += delta_dic[:,:,0]
        elif 'DIC_east' in nc.variables:
            vobj = nc.variables['DIC_east']
            for t in range(nt):
                vobj[t,:] += delta_dic[:,:,-1]
        nc.close()

bry_adjustments = [
    {'out_var_names': set(), 'in_var_names': {'DIC'},
     'func': dic_adjustment},
]
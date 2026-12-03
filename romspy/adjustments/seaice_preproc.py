import os
import shutil
import subprocess
from datetime import datetime
from typing import Dict, Any, Optional
import numpy as np
import netCDF4 as nc
import create_era_forcing_file
import romspy.Global_settings as Global_settings


# ==================================================================================
# Main Sea Ice Forcing Pipeline
# Based on: 
# /home/mhague/ROMS/roms_tools_future/Preprocessing_tools/make_seaice_frc_AH_MF_EK.m
# ==================================================================================

def run_seaice_forcing_pipeline(grdfile,roms_setup,indir,seaice_ref_file,outdir):
    print("\nCreate sea and snow-ice files")
    if not os.path.exists(seaice_ref_file):
        msg = f"seaice reference file not found: {seaice_ref_file}"
        raise ValueError(msg)
    # --- Settings & Paths ---
    cdo = f'{Global_settings.cdo} -b F32'
    #refyear = 2003
    #outdir = '/nfs/kryo/work/koehne/roms/inputs/humpac15/hindcast_1979_2016_future/frc/corr_fields_seaice/365days/'
    outfile_seaice = os.path.join(outdir, f'{roms_setup}_seaice_frc.nc')
    outfile_snowice = os.path.join(outdir, f'{roms_setup}_snowice_frc.nc')
    
    mask_land = False
    startyear = '1992'
    endyear = '2004'
    
    # Maybe use data dir: /nfs/sea/work/koehne/roms/inputs/humpac15/hindcast_1979_2016_future/frc/corr_fields_seaice/365days
    # or: /net/sea/work/haumannf/data/seaice/ice_budget/sibudget_1979-2012_c_bt_rm21_drift_rm21_filtered_corr2_sit_rm21_filtered_corr
    # datadir = '/nfs/kryo/work/haumannf/data/seaice/ice_budget/sibudget_1979-2012_c_rm21_drift_rm21_filtered_corr2_sit_rm21_filtered_corr/'
    if not os.path.exists(indir):
        msg = "could not find folder containing sea and snow ice data files (sic.nc, prod.nc, area_seaice.nc)\n"
        msg += f"The following folder was given but not found: {indir}"
        raise ValueError(msg)
    sicfile = f"{indir}/sic.nc"
    sicvar = 'c'
    # sicdir_org = '/nfs/kryo/work/haumannf/data/seaice/ice_concentration/cdr_v2/cdr_v2/cdr_conc/south/daily/'
    # sicdir_org_nh = '/nfs/kryo/work/haumannf/data/seaice/ice_concentration/cdr_v2/cdr_v2/cdr_conc/north/daily/'
    # sicvar_org = 'goddard_merged_seaice_conc'
    sicvar_roms = 'seaice'
    snowfile = f"{indir}/prod.nc"
    areafile = f"{indir}/area_seaice.nc"
    prodvar = 'prod'
    sicth_day = '0.25'
    sicth_clim = '0.1'
    climstep = 'day'
    
    #grdfile = '/nfs/kryo/work/koehne/roms/inputs/humpac15/hindcast_1979_2016_future/humpac15_grd.nc'
    griddesfile = f'{outdir}/{roms_setup}_griddes'
    if not os.path.exists(griddesfile):
        print(f"create grid description file: {griddesfile}")
        # Make sure no header lines created by "cdo griddes" get into the grid description file (otherwise 
        # "cdo remapdist" complains about invalied contents in the girddes file)
        subprocess.run(f'{cdo} -s griddes -selgrid,1 {grdfile} | grep -v "^#" | grep -v "isvar" > {griddesfile}', shell=True, check=True)
    #frcname = f'{outdir}/{roms_setup}_daily_seaice_{refyear}_frc.nc'
    
    # Constants
    rhoice = 925  # kg/m3 eg http://www.sciencedirect.com/science/article/pii/0165232X9500007X
    rhowater = 1000  # kg/m3 density of freshwater
    s_ice = 6 / 1000  # frac of salt in ice...see eg vancoppenolle
    s_seawater = 34.7 / 1000  # kg/m3 salinity of CDW
    Li = 334 * 10**3
    conversion = (rhoice * (1 - (s_ice / s_seawater))) / rhowater

    # Ensure output directory exists
    os.makedirs(outdir, exist_ok=True)
    if not outdir.endswith("/"):
        outdir += "/"

    # --------------------------------------------------------------------------
    # CDO Processing Phase
    # --------------------------------------------------------------------------
    print("Executing CDO operations...")
    
    # Southern Hemisphere Merge & Climatology
    # sicfiles_org = " ".join([f"-selname,{sicvar_org} {os.path.join(sicdir_org, f'seaice_conc_daily_sh_{yy}_landfill.nc')}" for yy in range(int(startyear), int(endyear) + 1)])
    sicfile_org = os.path.join(indir, 'sic_merged.nc')
    # if os.path.exists(sicfile_org): os.remove(sicfile_org)
    # subprocess.run(f"{cdo} -mergetime {sicfiles_org} {sicfile_org}", shell=True, check=True)
    
    sic_clim = os.path.join(outdir, 'sic_clim_landfill.nc')
    if os.path.exists(sic_clim): os.remove(sic_clim)
    subprocess.run(f"{cdo} -s -setmisstoc,0 -masklonlatbox,0,360,-90,-53.5 -fillmiss2 -setrtoc,-1,{sicth_clim},0 -y{climstep}mean -setrtoc,-1,{sicth_day},0 {sicfile_org} {sic_clim}", shell=True, check=True)

    # Northern Hemisphere Merge & Climatology
    # sicfiles_org_nh = " ".join([f"-selname,{sicvar_org} {os.path.join(sicdir_org_nh, f'seaice_conc_daily_nh_{yy}_landfill.nc')}" for yy in range(int(startyear), int(endyear) + 1)])
    sicfile_org_nh = os.path.join(indir, 'sic_nh_merged.nc')
    # if os.path.exists(sicfile_org_nh): os.remove(sicfile_org_nh)
    # subprocess.run(f"{cdo} -s -mergetime {sicfiles_org_nh} {sicfile_org_nh}", shell=True, check=True)
    
    sic_nh_clim = os.path.join(outdir, 'sic_nh_clim_landfill.nc')
    if os.path.exists(sic_nh_clim): os.remove(sic_nh_clim)
    subprocess.run(f"{cdo} -s -y{climstep}mean -setrtoc,-1,{sicth_day},0 {sicfile_org_nh} {outdir}tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -fillmiss2 -setrtoc,-1,{sicth_clim},0 {outdir}tmp1.nc {outdir}tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setmisstoc,0 -masklonlatbox,0,360,90,45.5 {outdir}tmp2.nc {sic_nh_clim}", shell=True, check=True)
    for f in [f"{outdir}tmp1.nc", f"{outdir}tmp2.nc"]: os.remove(f)

    # Concentration Masks
    sicmask_day = os.path.join(outdir, 'sicmask_day.nc')
    if os.path.exists(sicmask_day): os.remove(sicmask_day)
    subprocess.run(f"{cdo} -s -selname,{sicvar} {sicfile} {outdir}sicmask_day_tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -seldate,{startyear}-01-01,{endyear}-12-31 {outdir}sicmask_day_tmp1.nc {outdir}sicmask_day_tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setrtoc,-1,{sicth_day},0 {outdir}sicmask_day_tmp2.nc {outdir}sicmask_day_tmp3.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setrtoc,{sicth_day},1,1 {outdir}sicmask_day_tmp3.nc {sicmask_day}", shell=True, check=True)
    for i in range(1, 4): os.remove(f"{outdir}sicmask_day_tmp{i}.nc")

    sicmask_clim = os.path.join(outdir, 'sicmask_clim.nc')
    if os.path.exists(sicmask_clim): os.remove(sicmask_clim)
    subprocess.run(f"{cdo} -s -y{climstep}mean {sicmask_day} {outdir}sicmask_clim_tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setrtoc,{sicth_clim},1,1 {outdir}sicmask_clim_tmp1.nc {outdir}sicmask_clim_tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setrtoc,-1,{sicth_clim},0 {outdir}sicmask_clim_tmp2.nc {sicmask_clim}", shell=True, check=True)
    for i in range(1, 3): os.remove(f"{outdir}sicmask_clim_tmp{i}.nc")

    # Production, Snow Production, Melt, and Freezing Fields
    prodfile = os.path.join(outdir, 'prod_day.nc')
    subprocess.run(f"{cdo} -s -selname,{prodvar} {snowfile} {outdir}prod_day_tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -runmean,11 {outdir}prod_day_tmp1.nc {outdir}prod_day_tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -seldate,{startyear}-01-01,{endyear}-12-31 {outdir}prod_day_tmp2.nc {outdir}prod_day_tmp3.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -div {outdir}prod_day_tmp3.nc {areafile} {outdir}prod_day_tmp4.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -mul {outdir}prod_day_tmp4.nc {sicmask_day} {prodfile}", shell=True, check=True)
    for i in range(1, 5): os.remove(f"{outdir}prod_day_tmp{i}.nc")

    sprodfile = os.path.join(outdir, 'sprod_day.nc')
    subprocess.run(f"{cdo} -s -selname,{prodvar} {snowfile} {outdir}sprod_day_tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -runmean,11 {outdir}sprod_day_tmp1.nc {outdir}sprod_day_tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -seldate,{startyear}-01-01,{endyear}-12-31 {outdir}sprod_day_tmp2.nc {outdir}sprod_day_tmp3.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -div {outdir}sprod_day_tmp3.nc {areafile} {outdir}sprod_day_tmp4.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -mul {outdir}sprod_day_tmp4.nc {sicmask_day} {sprodfile}", shell=True, check=True)
    for i in range(1, 5): os.remove(f"{outdir}sprod_day_tmp{i}.nc")

    meltfile = os.path.join(outdir, 'melt_day.nc')
    subprocess.run(f"{cdo} -s -setrtoc,0,10000,0 {prodfile} {meltfile}", shell=True, check=True)
    smeltfile = os.path.join(outdir, 'smelt_day.nc')
    subprocess.run(f"{cdo} -s -setrtoc,0,10000,0 {sprodfile} {smeltfile}", shell=True, check=True)
    freezefile = os.path.join(outdir, 'freeze_day.nc')
    subprocess.run(f"{cdo} -s -setrtoc,-10000,0,0 {prodfile} {freezefile}", shell=True, check=True)
    sfreezefile = os.path.join(outdir, 'sfreeze_day.nc')
    subprocess.run(f"{cdo} -s -setrtoc,-10000,0,0 {sprodfile} {sfreezefile}", shell=True, check=True)

    # Climatologies of Melt & Freezing with Landfill
    files_to_process = [('melt', meltfile), ('smelt', smeltfile), ('freeze', freezefile), ('sfreeze', sfreezefile)]
    clim_lf_files = {}
    
    for prefix, fpath in files_to_process:
        clim_file = os.path.join(outdir, f"{prefix}_clim.nc")
        lf_file = os.path.join(outdir, f"{prefix}_clim_landfill.nc")
        subprocess.run(f"{cdo} -s -y{climstep}mean {fpath} {outdir}tmp1.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -setmisstoc,0 {outdir}tmp1.nc {outdir}tmp2.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -ifthenelse {sicmask_clim} {outdir}tmp2.nc {sicmask_clim} {clim_file}", shell=True, check=True)
        subprocess.run(f"{cdo} -s -fillmiss2 {clim_file} {outdir}tmp1.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -masklonlatbox,0,360,-90,-53.5 {outdir}tmp1.nc {outdir}tmp2.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -setmisstoc,0 {outdir}tmp2.nc {lf_file}", shell=True, check=True)
        clim_lf_files[prefix] = lf_file
    for f in [f"{outdir}tmp1.nc", f"{outdir}tmp2.nc"]: os.remove(f)

    prodfile_netclim_lf = os.path.join(outdir, 'prod_netclim_landfill.nc')
    subprocess.run(f"{cdo} -s -add {os.path.join(outdir, 'melt_clim.nc')} {os.path.join(outdir, 'freeze_clim.nc')} {outdir}tmp1.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -fillmiss2 {outdir}tmp1.nc {outdir}tmp2.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -masklonlatbox,0,360,-90,-53.5 {outdir}tmp2.nc {outdir}tmp3.nc", shell=True, check=True)
    subprocess.run(f"{cdo} -s -setmisstoc,0 {outdir}tmp2.nc {prodfile_netclim_lf}", shell=True, check=True)
    for f in [f"{outdir}tmp1.nc", f"{outdir}tmp2.nc", f"{outdir}tmp3.nc"]: os.remove(f)

    # Remap everything to the ROMS grid via CDO
    print("Remapping fields to ROMS Grid...")
    remap_targets = [
        ('melt', clim_lf_files['melt'], 'melt_roms.nc', -90, -53.5),
        ('smelt', clim_lf_files['smelt'], 'smelt_roms.nc', -90, -53.5),
        ('freeze', clim_lf_files['freeze'], 'freeze_roms.nc', -90, -53.5),
        ('sfreeze', clim_lf_files['sfreeze'], 'sfreeze_roms.nc', -90, -53.5),
        ('prod', prodfile_netclim_lf, 'prod_roms.nc', -90, -53.5),
        (sicvar_roms, sic_clim, 'sic_roms.nc', -90, -53.5),
        (sicvar_roms, sic_nh_clim, 'sic_nh_roms.nc', 90, 45.5)
    ]
    
    roms_files = {}
    for name, src, dest, latmin, latmax in remap_targets:
        dest_path = os.path.join(outdir, dest)
        subprocess.run(f"{cdo} -s -P 8 -remapdis,{griddesfile} {src} {outdir}tmp1.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -masklonlatbox,0,360,{latmin},{latmax} {outdir}tmp1.nc {outdir}tmp2.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -setmisstoc,0 {outdir}tmp2.nc {outdir}tmp3.nc", shell=True, check=True)
        subprocess.run(f"{cdo} -s -setname,{name} {outdir}tmp3.nc {dest_path}", shell=True, check=True)
        roms_files[dest] = dest_path
    for f in [f"{outdir}tmp1.nc", f"{outdir}tmp2.nc", f"{outdir}tmp3.nc"]: os.remove(f)

    # --------------------------------------------------------------------------
    # Matrix Analysis & Scaling Phase (Python/NumPy)
    # --------------------------------------------------------------------------
    print("Loading data layers into RAM for scaling...")
    
    with nc.Dataset(grdfile, 'r') as f_grd:
        mask_rho = f_grd.variables['mask_rho'][:]
        pm = f_grd.variables['pm'][:].astype(np.float64)
        pn = f_grd.variables['pn'][:].astype(np.float64)
        lat_rho = f_grd.variables['lat_rho'][:].astype(np.float64)
        
    gridarea = (1. / pm) * (1. / pn)
    
    def read_nc_var(fpath, varname):
        with nc.Dataset(fpath, 'r') as f:
            return f.variables[varname][:].astype(np.float64)

    sic = read_nc_var(roms_files['sic_roms.nc'], sicvar_roms)
    sic_nh = read_nc_var(roms_files['sic_nh_roms.nc'], sicvar_roms)
    gridarea_org = read_nc_var(areafile, 'cell_area')
    
    freeze_org = read_nc_var(os.path.join(outdir, 'freeze_clim.nc'), prodvar)
    melt_org = read_nc_var(os.path.join(outdir, 'melt_clim.nc'), prodvar)
    prod_org = freeze_org + melt_org
    
    freeze = read_nc_var(roms_files['freeze_roms.nc'], "freeze")
    melt = read_nc_var(roms_files['melt_roms.nc'], "melt")
    prod = read_nc_var(roms_files['prod_roms.nc'], "prod")
    sfreeze = read_nc_var(roms_files['sfreeze_roms.nc'], "sfreeze")
    smelt = read_nc_var(roms_files['smelt_roms.nc'], "smelt")

    # Replace NaNs with 0
    for arr in [prod, freeze, melt, sfreeze, smelt]:
        np.nan_to_num(arr, copy=False, nan=0.0)

    # Land masking via broadcasting
    for arr in [prod, freeze, melt, sfreeze, smelt, sic, sic_nh]:
        arr[:, mask_rho == 0] = np.nan

    print("Filtering out February 29th...")
    # Index 59 in Python corresponds to index 60 in Matlab
    prod = np.delete(prod, 59, axis=0)
    freeze = np.delete(freeze, 59, axis=0)
    melt = np.delete(melt, 59, axis=0)
    sfreeze = np.delete(sfreeze, 59, axis=0)
    smelt = np.delete(smelt, 59, axis=0)
    prod_org = np.delete(prod_org, 59, axis=0)
    freeze_org = np.delete(freeze_org, 59, axis=0)
    melt_org = np.delete(melt_org, 59, axis=0)
    sic = np.delete(sic, 59, axis=0)
    sic_nh = np.delete(sic_nh, 59, axis=0)

    print("Computing area-integrated total volume fluxes...")
    prod *= gridarea
    freeze *= gridarea
    melt *= gridarea
    sfreeze *= gridarea
    smelt *= gridarea
    prod_org *= gridarea_org
    freeze_org *= gridarea_org
    melt_org *= gridarea_org

    freeze_sum = np.nansum(freeze, axis=0)
    melt_sum = np.nansum(melt, axis=0)

    print("Executing seasonal cycle scaling laws...")
    prod_out_scaled = np.where(prod < 0, 0, prod)
    prod_in_scaled = np.where(prod > 0, 0, prod)
    
    # Scale to match global sum conservation rules
    prod_out_scaled = (prod_out_scaled / np.abs(np.nansum(prod_out_scaled, axis=0))) * np.abs(freeze_sum)
    prod_in_scaled = (prod_in_scaled / np.abs(np.nansum(prod_in_scaled, axis=0))) * np.abs(melt_sum)
    
    np.nan_to_num(prod_out_scaled, copy=False, nan=0.0)
    np.nan_to_num(prod_in_scaled, copy=False, nan=0.0)
    prod_scaled = prod_in_scaled + prod_out_scaled

    # --- Snow Layer Analysis ---
    print("Evaluating snow accumulation and melt parameters...")
    sfreeze_sum = np.nansum(sfreeze, axis=0)
    smelt_sum = np.nansum(smelt, axis=0)
    sprod_sum = sfreeze_sum + smelt_sum
    
    export_fraction = np.zeros_like(sprod_sum)
    export_fraction[sprod_sum > 0] = sprod_sum[sprod_sum > 0] / np.abs(sfreeze_sum[sprod_sum > 0])
    export_fraction[sprod_sum < 0] = sprod_sum[sprod_sum < 0] / np.abs(smelt_sum[sprod_sum < 0])
    
    export_fraction[np.abs(export_fraction) > 10] = 0
    export_fraction[export_fraction > 1] = 1
    export_fraction[export_fraction < -1] = -1
    export_fraction[lat_rho > 0] = 0  # 0 out Northern hemisphere export rules

    # --- Leap Year Variable Length Forcing Remapping Loop ---
    with nc.Dataset(seaice_ref_file, 'r') as f_frc:
        dates = f_frc.variables['swf_time'][:]
        cycle_length = f_frc.variables['swf_time'].cycle_length

    # Ensure regular 365 scaling loop if conditions from Matlab apply
    if 0 < cycle_length < 365:
        print("Scaling dataset timelines to custom cycle length rules...")
        molen_in = np.array([30, 30, 30, 30, 31, 30, 31, 31, 30, 31, 30, 31])
        moend_in = np.cumsum(molen_in)
        mostart_in = moend_in - molen_in
        
        molen_out = cycle_length / 12
        moend_out = np.arange(molen_out, cycle_length + molen_out, molen_out).astype(int)
        mostart_out = moend_out - int(molen_out)
        
        sic_new = np.zeros((cycle_length, *sic.shape[1:]))
        sic_nh_new = np.zeros((cycle_length, *sic_nh.shape[1:]))
        prod_scaled_new = np.zeros((cycle_length, *prod_scaled.shape[1:]))
        
        freeze_old = np.where(prod_scaled < 0, 0, prod_scaled)
        melt_old = np.where(prod_scaled > 0, 0, prod_scaled)
        freeze_new = np.zeros_like(prod_scaled_new)
        melt_new = np.zeros_like(prod_scaled_new)
        
        for mm in range(12):
            s_out, e_out = mostart_out[mm], moend_out[mm]
            s_in, e_in = mostart_in[mm], moend_in[mm]
            
            if molen_in[mm] == molen_out:
                sic_new[s_out:e_out] = sic[s_in:e_in]
                sic_nh_new[s_out:e_out] = sic_nh[s_in:e_in]
                prod_scaled_new[s_out:e_out] = prod_scaled[s_in:e_in]
            else:
                difflen = int(molen_in[mm] - molen_out)
                sic_new[s_out:e_out] = sic[s_in:(e_in - difflen)]
                sic_nh_new[s_out:e_out] = sic_nh[s_in:(e_in - difflen)]
                
                freeze_new[s_out:e_out] = freeze_old[s_in:(e_in - difflen)]
                freeze_sum_old = np.nansum(freeze_old[s_in:e_in])
                freeze_sum_new = np.nansum(freeze_new[s_out:e_out])
                freeze_new[s_out:e_out] = (freeze_new[s_out:e_out] / freeze_sum_new) * freeze_sum_old
                
                melt_new[s_out:e_out] = melt_old[s_in:(e_in - difflen)]
                melt_sum_old = np.nansum(melt_old[s_in:e_in])
                melt_sum_new = np.nansum(melt_new[s_out:e_out])
                melt_new[s_out:e_out] = (melt_new[s_out:e_out] / melt_sum_new) * melt_sum_old
                
                prod_scaled_new[s_out:e_out] = freeze_new[s_out:e_out] + melt_new[s_out:e_out]
                
        sic, sic_nh, prod_scaled = sic_new, sic_nh_new, prod_scaled_new

    # Convert back from volume to flux density per unit area
    prod_scaled = prod_scaled / gridarea
    for arr in [prod_scaled, sic, sic_nh]:
        np.nan_to_num(arr, copy=False, nan=0.0)

    # --------------------------------------------------------------------------
    # Output Calculations & NetCDF Generation: seaice file
    # --------------------------------------------------------------------------
    print("Writing out final forcing profiles to NetCDF: FILE 1...")
    seaice = sic + sic_nh
    swf = prod_scaled * conversion * 100  # cm/day
    swf = np.nan_to_num(swf, nan=0.0)
    if mask_land: swf[:, mask_rho == 0] = np.nan

    shf = swf / (24 * 60 * 60) / 100 * rhowater * Li  # W/m2
    seaice = np.nan_to_num(seaice, nan=0.0)
    if mask_land: seaice[:, mask_rho == 0] = np.nan

    flags = {'swf': 1, 'shf': 1, 'add_seaice': 1, 'ice': 1, 'ref_file': seaice_ref_file}
    grd_info = {'Lp': mask_rho.shape[1], 'Mp': mask_rho.shape[0], 'file': grdfile, 'title': f"Sea ice forcing file for ROMS grid file: {grdfile}"}
    
    create_era_forcing_file.create_era_frc(outfile_seaice, grd_info, flags, len(dates), -1)
    
    with nc.Dataset(outfile_seaice, 'a') as dst:
        num_dates = len(dates)
        dst.variables['swflux'][:] = swf
        dst.variables['swflux'].Source = 'Data from Haumann et al. 2015'
        dst.variables['swf_time'][:] = dates
        dst.variables['swf_time'].cycle_length = num_dates
        dst.variables['swf_time'].calendar = f"{num_dates}_day"
        
        dst.variables['shflux'][:] = shf
        dst.variables['shflux'].Source = 'Data from Haumann et al. 2015'
        dst.variables['shf_time'][:] = dates
        dst.variables['shf_time'].cycle_length = num_dates
        dst.variables['shf_time'].calendar = f"{num_dates}_day"
        
        dst.variables['seaice'][:] = seaice
        dst.variables['seaice'].Source = 'Data from Haumann et al. 2015'
        dst.variables['ice_time'][:] = dates
        dst.variables['ice_time'].cycle_length = num_dates
        dst.variables['ice_time'].calendar = f"{num_dates}_day"

    swf_ice = swf.copy()

    # --------------------------------------------------------------------------
    # Snow Layer Calculation Phase (From Part 2)
    # --------------------------------------------------------------------------
    print("Commencing Part 2: Snow layer calculations...")
    seaice = sic + sic_nh
    seaice[seaice < 0.1] = 0
    
    with nc.Dataset(seaice_ref_file, 'r') as f_frc:
        precip = f_frc.variables['precip'][:].astype(np.float64)
        shflux = f_frc.variables['shflux'][:].astype(np.float64)
        
    precip[seaice == 0] = 0
    precip = (precip / 100.) * gridarea  # to m3/day
    icemelt = (swf_ice / 100.) * gridarea  # to m3/day
    
    export_fraction[np.nanmean(seaice, axis=0) < 0.05] = 0
    exports = np.where(export_fraction < 0, 0, export_fraction)
    imports = np.where(export_fraction > 0, 0, -export_fraction)
    
    snowprod = precip * seaice
    snowacc = np.nansum(-snowprod, axis=0)
    
    # Distribute snow layers via spatial transport matching imports/exports
    snowlayer = (snowacc * (1 - exports)) + (imports / np.nansum(imports)) * np.nansum(snowacc * exports)
    
    shfmelt = shflux * gridarea
    shfmelt[seaice == 0] = 0
    shfmelt[shfmelt < 0] = 0
    atmmelt = (shfmelt * (24 * 60 * 60)) / rhowater / Li  # Potential melt rate [m3/day]
    
    snowlayer1 = np.nansum(atmmelt, axis=0)
    snowlayer1 = np.where(snowlayer1 > snowlayer, snowlayer, snowlayer1)
    
    snowmelt = (atmmelt / np.nansum(atmmelt, axis=0)) * snowlayer1
    snowlayer2 = snowlayer - np.nansum(snowmelt, axis=0)
    
    icemelt[seaice == 0] = 0
    icemelt = np.abs(np.where(icemelt > 0, 0, icemelt))
    
    tmp = (icemelt / np.nansum(icemelt, axis=0)) * snowlayer2
    tmp = np.nan_to_num(tmp, nan=0.0)
    snowmelt += tmp

    snowlayer3 = snowlayer - np.nansum(snowmelt, axis=0)
    snowlayer3[snowlayer3 < 0] = 0
    
    icemask = np.where(seaice > 0, 1, 0)
    icemask_diff = np.diff(icemask, n=1, axis=0)
    icemask = np.concatenate([icemask[[0], :, :], icemask_diff], axis=0)
    icemask[icemask > 0] = 0
    icemask = np.abs(icemask)
    
    icemask_sum = np.nansum(icemask, axis=0)
    icemask_sum[icemask_sum == 0] = np.nan
    
    icemask2 = icemask / icemask_sum
    for arr in [icemask2, snowmelt]:
        np.nan_to_num(arr, copy=False, nan=0.0)
    icemask2[icemask2 < 0] = 0
    
    snowmelt += (icemask2 * snowlayer3)
    snowlayer4 = snowlayer - np.nansum(snowmelt, axis=0)
    snowmelt += (snowlayer4 / snowmelt.shape[0])

    # Final Snow fluxes conversion to units
    swf = -(snowmelt + snowprod) / gridarea * 100
    swf = np.nan_to_num(swf, nan=0.0)
    if mask_land: swf[:, mask_rho == 0] = np.nan

    shf = -snowmelt / gridarea / (24 * 60 * 60) * rhowater * Li
    shf = np.nan_to_num(shf, nan=0.0)
    if mask_land: shf[:, mask_rho == 0] = np.nan

    seaice = sic + sic_nh
    seaice = np.nan_to_num(seaice, nan=0.0)
    if mask_land: seaice[:, mask_rho == 0] = np.nan

    # --------------------------------------------------------------------------
    # NetCDF Generation: snowice file
    # --------------------------------------------------------------------------
    print("Writing out final forcing profiles to NetCDF: FILE 2...")
    grd_info['title'] = f"Snow layer on sea ice forcing file for ROMS grid file: {grdfile}"
    create_era_forcing_file.create_era_frc(outfile_snowice, grd_info, flags, len(dates), -1)
    
    with nc.Dataset(outfile_snowice, 'a') as dst:
        num_dates = len(dates)
        dst.variables['swflux'][:] = swf
        dst.variables['swflux'].Source = 'Data from Haumann et al. 2015'
        dst.variables['swf_time'][:] = dates
        dst.variables['swf_time'].cycle_length = num_dates
        dst.variables['swf_time'].calendar = f"{num_dates}_day"
        
        dst.variables['shflux'][:] = shf
        dst.variables['shflux'].Source = 'Data from Haumann et al. 2015'
        dst.variables['shf_time'][:] = dates
        dst.variables['shf_time'].cycle_length = num_dates
        dst.variables['shf_time'].calendar = f"{num_dates}_day"
        
        dst.variables['seaice'][:] = seaice
        dst.variables['seaice'].Source = 'Data from Haumann et al. 2015'
        dst.variables['ice_time'][:] = dates
        dst.variables['ice_time'].cycle_length = num_dates
        dst.variables['ice_time'].calendar = f"{num_dates}_day"

    print("Seaice forcing datasets created")
    # Return names of sea and snow ice files:
    return [outfile_seaice,outfile_snowice]
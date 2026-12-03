from romspy.interpolation.vertical.levels import z_levels, sigma_stretch_cs, sigma_stretch_sc
from romspy.interpolation.shift_grid import shift
from romspy.adjustments import chl_to_depth
import romspy.Global_settings as Global_settings
import netCDF4
import numpy as np
import sys
import subprocess
import uuid
import time

"""
Author: Nicolas Munnich
License: GNU GPL2+
"""


def uv_bar_adjustment(file: str, target_grid, verbose, h, layers, theta_s, theta_b, sigma_type, hc,
                      zeta, obc, **kwargs):
    if verbose:
        print("Getting ubar and vbar")
    h = h
    sc = sigma_stretch_sc(layers, False)
    cs = sigma_stretch_cs(theta_s, theta_b, sc, sigma_type)
    hc = hc
    zeta = zeta                 
    delta_z_levs_u = z_levels(shift(h, 1), sc, cs, hc, shift(zeta, 1), sigma_type=3, verbose=verbose)
    delta_z_levs_u = delta_z_levs_u[1:] - delta_z_levs_u[:-1]
    delta_z_levs_u_inv = 1 / sum(delta_z_levs_u)
    delta_z_levs_v = z_levels(shift(h, 2), sc, cs, hc, shift(zeta, 2), sigma_type=3, verbose=verbose)
    delta_z_levs_v = delta_z_levs_v[1:] - delta_z_levs_v[:-1]
    delta_z_levs_v_inv = 1 / sum(delta_z_levs_v)
    clm_file: netCDF4.Dataset
    with netCDF4.Dataset(file, mode='r+') as clm_file:
        if "ubar" in clm_file.variables:
            print("   ubar already present in clm file -> return")
            return
        if "vbar" in clm_file.variables:
            print("   vbar already present in clm file -> return")
            return
        time_len = len(clm_file.dimensions["time"])
        u: netCDF4.Variable = clm_file.variables["u"]
        v: netCDF4.Variable = clm_file.variables["v"]
        ubar_dims = (u.dimensions[0], u.dimensions[2], u.dimensions[3])
        vbar_dims = (v.dimensions[0], v.dimensions[2], v.dimensions[3])
        ubar: netCDF4.Variable = clm_file.createVariable('ubar', 'f', ubar_dims)
        vbar: netCDF4.Variable = clm_file.createVariable('vbar', 'f', vbar_dims)
        u.setncattr('long_name', "u-velocity component")
        v.setncattr('long_name', "v-velocity component")
        ubar_attrs = {x: u.getncattr(x) for x in u.ncattrs() if x != "_FillValue"}
        ubar_attrs['long_name'] = "vertically integrated u-velocity component"
        vbar_attrs = {x: v.getncattr(x) for x in v.ncattrs() if x != "_FillValue"}
        vbar_attrs['long_name'] = "vertically integrated v-velocity component"
        ubar.setncatts(ubar_attrs)
        vbar.setncatts(vbar_attrs)

        with netCDF4.Dataset(target_grid) as grd:
            rmask = grd.variables['mask_rho'][:]
            pn = grd.variables['pn'][:]
            pm = grd.variables['pm'][:]
        for t in range(time_len):
            ubar_vals = np.sum(np.multiply(u[t], delta_z_levs_u), 0)
            vbar_vals = np.sum(np.multiply(v[t], delta_z_levs_v), 0)
            ubar_vals, vbar_vals = get_obcvolcons(ubar_vals, vbar_vals, pm, pn, rmask, obc, verbose)
            ubar_vals *= delta_z_levs_u_inv
            vbar_vals *= delta_z_levs_v_inv
            ubar[t] = np.where(u[t,0] > -9.9e32, ubar_vals, u[t,0])
            vbar[t] = np.where(v[t,0] > -9.9e32, vbar_vals, v[t,0])


def get_obcvolcons(ubar, vbar, pm, pn, rmask, obc, verbose):
    """
    Enforce integral flux conservation around the domain (called by uv_bar_adjustment)
    :param ubar: u averaged over depth
    :param vbar: v averaged over depth
    :param pm: curvilinear coordinate metric in xi
    :param pn: curvilinear coordinate metric in eta
    :param rmask: rho-grid mask
    :param obc: open boundary conditions, (1=open 0=closed, [S E N W])
    :param verbose: whether to print runtime information
    :return: 
    """
    umask = 2 * shift(rmask, 1)
    vmask = 2 * shift(rmask, 2)
    dy_u = 2 * umask / (2 * shift(pn, 1))
    dx_v = 2 * vmask / (2 * shift(pm, 2))
    udy = ubar * dy_u
    vdx = vbar * dx_v
    flux = obc[0] * np.nansum(vdx[1:, 0]) - obc[1] * np.nansum(udy[-1, 1:]) - obc[2] * np.nansum(vdx[1:, -1]) + \
           obc[3] * np.nansum(udy[0, 1:])
    cross = obc[0] * np.nansum(dx_v[1:, 0]) + obc[1] * np.nansum(dy_u[-1, 1:]) + obc[2] * np.nansum(dx_v[1:, -1]) + \
            obc[3] * np.nansum(dy_u[0, 1:])
    if abs(flux) < 1e-12:
        vcorr = 0.0
    elif abs(cross) < 1e-12:
        msg = 'inconsistent flux found: flux = {}, cross = {}'.format(flux,cross)
        raise ValueError(msg)
    else:
        vcorr = flux / cross
    if verbose:
        print("Flux correction: " + str(vcorr))
    vbar[:, 0] = obc[0] * (vbar[:, 0] - vcorr)
    ubar[-1, :] = obc[1] * (ubar[-1, :] + vcorr)
    vbar[:, -1] = obc[2] * (vbar[:, -1] + vcorr)
    ubar[0, :] = obc[3] * (ubar[0, :] - vcorr)

    ubar = ubar * umask
    vbar = vbar * vmask
    return ubar, vbar

def vnames_adjustment(file: str, **kwargs):
    #print("   in rain_adj")
    # with netCDF4.Dataset(file,'r') as nc:
    #     if not "mtpr" in nc.variables:
    #         return
    verbose = kwargs['verbose']
    out_dir = kwargs['outdir']
    if verbose:
        print('   adjusting variable names and attributes')
        sys.stdout.flush()
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    #ncap2_cmd  = "rain=0.1f*86400.0f*mtpr; rain@long_name=\"Precipitation rate (rain fall)\"; rain@units=\"cm day-1\""
    #cmd1 = "-v t_an,temp -v s_an,salt -v mskla,zeta -v chlorophyll,TOT_CHL_SURF "
    #cmd1 += "-v AT_NNGv2,Alk -v TCO2_NNGv2LDEO,DIC -v n_an,NO3 -v p_an,PO4 -v i_an,SiO3 -v o_an,O2"
    cmd = [Global_settings.ncrename,"-v",".t_an,temp","-v",".s_an,salt","-v",".msla,zeta","-v",".chlorophyll,TOT_CHL_SURF",
           "-v",".n_an,NO3","-v",".p_an,PO4","-v",".i_an,SiO3","-v",".o_an,O2",
           "-v",".u,u_orig","-v",".v,v_orig",
           file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)
    # Change variable attributes:
    ncap2_cmd  = "rain@long_name=\"Precipitation rate (rain fall)\"; rain@units=\"cm day-1\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

def rotate_velocities(file, cdo, options, verbose, **kwargs):
    print('   rotate winds to ROMS grid')
    # Read variable "angle" from ROMS grid file:
    roms_grdfile = kwargs['target_grid']
    with netCDF4.Dataset(roms_grdfile, mode='r') as target:
        angle = target.variables["angle"]
        if angle.units == "degrees":
            angle = np.deg2rad(angle[:])
        else:
            angle = angle[:]
    cosa = np.cos(angle)
    sina = np.sin(angle)
    u_dims = ["time","s_rho","eta_rho","xi_u"]
    v_dims = ["time","s_rho","eta_v","xi_rho"]
    with netCDF4.Dataset(file, mode='a') as _in:
        if "u" in _in.variables:
            print('   u already present in clm file -> return')
            return
        if "v" in _in.variables:
            print('   v already present in clm file -> return')
            return
        if not "xi_u" in _in.dimensions:
            nx_u = len(_in.dimensions["xi_rho"]) - 1
            _in.createDimension("xi_u",nx_u)
        if not "eta_v" in _in.dimensions:
            ny_v = len(_in.dimensions["eta_rho"]) - 1
            _in.createDimension("eta_v",ny_v)
        u_obj, v_obj = _in.variables["u_orig"], _in.variables["v_orig"]
        u_fillval = u_obj._FillValue
        v_fillval = v_obj._FillValue
        new_u: netCDF4.Variable = _in.createVariable("u", 'f', tuple(u_dims),
                                    fill_value=u_fillval)
        new_v: netCDF4.Variable = _in.createVariable("v", 'f', tuple(v_dims),
                                    fill_value=v_fillval)
        new_atts = {}
        for x in u_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = u_obj.getncattr(x)
        new_atts['remark'] = 'rotated to ROMS grid'
        new_u.setncatts(new_atts)
        new_atts = {}
        for x in v_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = v_obj.getncattr(x)
        new_atts['remark'] = 'rotated to ROMS grid'
        new_v.setncatts(new_atts)
        nt = len(_in.dimensions['time'])
        for t in range(nt):
            u_contents, v_contents = u_obj[t], v_obj[t]
            # Rotate u and v components on rho grid:
            u_turned = u_contents * cosa + v_contents * sina
            v_turned = v_contents * cosa - u_contents * sina
            u_contents2 = 0.5 * (u_turned[:, :, 1:] + u_turned[:, :, :-1])
            v_contents2 = 0.5 * (v_turned[:, 1:, :] + v_turned[:, :-1, :])
            #import pdb
            #pdb.set_trace()
            new_u[t,:] = u_contents2
            new_v[t,:] = v_contents2

def chl_adjustment(file: str, **kwargs):
    CHLAmin = Global_settings.CHLAmin
    num_layers = kwargs['layers']
    theta_s = kwargs['theta_s']
    theta_b = kwargs['theta_b']
    zroms = kwargs["z_level_rho"]
    hc = kwargs['hc']
    sigma_type = kwargs['sigma_type']
    h = kwargs['h']
    verbose = kwargs['verbose']
    if verbose:
        print("   create TOT_CHL in file: "+file)
    clm_file: netCDF4.Dataset
    with netCDF4.Dataset(file, mode='r+') as clm_file:
        # Find name of time dimension:
        if "time" in clm_file.dimensions:
            tdim = "time"
        elif "T" in clm_file.dimensions:
            tdim = "T"
        else:
            msg = f"no time dimension found in file: {file}"
            raise ValueError(msg)
        time_len = len(clm_file.dimensions[tdim])
        # Make sure output file contains depth dimension:
        if not "depth" in clm_file.dimensions:
            clm_file.createDimension("depth", num_layers)
        tot_chl_surf: netCDF4.Variable = clm_file.variables["TOT_CHL_SURF"]  # shape: tyx
        # Create variable total chl:
        chl: netCDF4.Variable = clm_file.createVariable('TOT_CHL', 'f4', (tdim,'s_rho','eta_rho','xi_rho'),
                                                        fill_value=tot_chl_surf._FillValue)
        chl.setncattr('long_name', "Total chlorophyll")
        chl.setncattr('units', "mg Chl-a m-3")
        chl.setncattr('missing_value', tot_chl_surf._FillValue)
        # if 'SPCHL' in clm_file.variables:
        #     spchl = clm_file.variables['SPCHL']
        # else:
        #     spchl: netCDF4.Variable = clm_file.createVariable('SPCHL', 'f4', (tdim,'s_rho','eta_rho','xi_rho'),
        #                                                  fill_value=tot_chl_surf._FillValue)
        # if 'DIATCHL' in clm_file.variables:
        #     diatchl = clm_file.variables['DIATCHL']
        # else:
        #     diatchl: netCDF4.Variable = clm_file.createVariable('DIATCHL', 'f4', (tdim,'s_rho','eta_rho','xi_rho'),
        #                                                 fill_value=tot_chl_surf._FillValue)
        # if 'DIAZCHL' in clm_file.variables:
        #     diazchl = clm_file.variables['DIAZCHL']
        # else:
        #     diazchl: netCDF4.Variable = clm_file.createVariable('DIAZCHL', 'f4', (tdim,'s_rho','eta_rho','xi_rho'),
        #                                                    fill_value=tot_chl_surf._FillValue)
        # spchl.setncattr('long_name', "Small phytoplankton chlorophyll")
        # spchl.setncattr('units', "mg Chl-a m-3")
        # spchl.setncattr('missing_value', tot_chl_surf._FillValue)
        # diatchl.setncattr('long_name', "Diatom chlorophyll")
        # diatchl.setncattr('units', "mg Chl-a m-3")
        # diatchl.setncattr('missing_value', tot_chl_surf._FillValue)
        # diazchl.setncattr('long_name', "Diazotroph chlorophyll")
        # diazchl.setncattr('units', "mg Chl-a m-3")
        # diazchl.setncattr('missing_value', tot_chl_surf._FillValue)
        # Extrapolate total Chl to depth:
        for t in range(time_len):
            if t == 0:
                mstr = f"   t = {t+1}/{time_len}"
            else:
                mstr = '\b'*mstr_len + f"   t = {t+1}/{time_len}"
            print(mstr, end='')
            sys.stdout.flush()
            mstr_len = len(mstr)
            tot_chl = chl_to_depth.run(tot_chl_surf[t,...].data,zroms.data)
            tot_chl[tot_chl<CHLAmin] = CHLAmin
            chl[t,:] = tot_chl
            # # Write data to clm file:
            # spchl[t,...] = Global_settings.CHL_SP_RATIO * tot_chl
            # diatchl[t,...] = Global_settings.CHL_DIAT_RATIO * tot_chl
            # diazchl[t,...] = Global_settings.CHL_DIAZ_RATIO * tot_chl
        print('')

# Add Alk (using Lee algorithm at surface) and DIC
# Below Global_settings.max_depth_seas, GLODAP data
# is used.
def add_Alk_DIC(clm_file: str, **kwargs):
    outdir = kwargs["outdir"]
    roms_setup = kwargs["ROMS_setup"]
    # ROMS grid file:
    grd_file = kwargs['target_grid']
    sources = kwargs['sources']
    verbose = kwargs['verbose']
    zlev_rho = kwargs['z_level_rho']
    # Name of temporary file (with z levels):
    zclim = f"{outdir}/z_clm.nc"
    zclim_old = f"{outdir}/z_clm_old.nc"
    # Look for temp and salt related monthly files:
    temp_mon_found = False
    salt_mon_found = False
    for x in sources[0]['variables']:
        if x['out'] == 'temp':
            if len(x['files_monthly']) > 0:
                f_temp = x['files_monthly'][0]
                var_temp = x['in']
                temp_mon_found = True
        if x['out'] == 'salt':
            if len(x['files_monthly']) > 0:
                f_salt = x['files_monthly'][0]
                var_salt = x['in']
                salt_mon_found = True
    if not temp_mon_found or not salt_mon_found:
        msg = f"could not find monthly clim files for temp and/or salt"
        raise ValueError(msg)
    # Regrid temp and salt monthly data to grid used by
    # basidx variable:
    f_temp_z = f"{outdir}/z_clm_temp.nc"
    cmd = [Global_settings.cdo,f"remapbil,{Global_settings.Ocean_basin_grid}",f_temp,f_temp_z]
    subprocess.run(cmd, check=True)
    f_salt_z = f"{outdir}/z_clm_salt.nc"
    cmd = [Global_settings.cdo,f"remapbil,{Global_settings.Ocean_basin_grid}",f_salt,f_salt_z]
    subprocess.run(cmd, check=True)
    cmd = [Global_settings.cdo,"merge",f_temp_z,f_salt_z,zclim]
    subprocess.run(cmd, check=True)
    import os, sys
    sys.path.append(os.path.dirname(__file__)+"/../../c++/build")
    import romspy_utils
    roms_clim = romspy_utils.clim.ROMS_clim(roms_setup, grd_file, outdir, True)
    # Add surface Alk:
    t1 = time.time()
    roms_clim.add_Alk(zclim, Global_settings.Ocean_basin_file, var_temp, var_salt)
    t2 = time.time()
    print(f"   time for ROMS_clim::add_Alk: {t2-t1:.2f} s")
    nc = netCDF4.Dataset(zclim,"a")
    if not "DIC" in nc.variables:
        v_dic = nc.createVariable("DIC", "f4", ("time","depth","lat","lon"))
        v_dic.long_name = "DIC"
        v_dic.units = "mmol/m^3"
        v_dic.fields = "DIC, scalar, series"
    # if not "pCO2_surf" in nc.variables:
    #     v_pco2 = nc.createVariable("PCO2_surf", "f4", ("time","lat","lon"))
    #     v_pco2.long_name = "surface ocean PCO2"
    #     v_pco2.units = "mmol/m^3"
    #     v_pco2.fields = "PO4_surf, scalar, series"
    # if not "PO4_surf" in nc.variables:
    #     v_po4 = nc.createVariable("PO4_surf", "f4", ("time","lat","lon"))
    #     v_po4.long_name = "surface PO4"
    #     v_po4.units = "mmol/m^3"
    #     v_po4.fields = "PO4_surf, scalar, series"
    # if not "SiO3_surf" in nc.variables:
    #     v_sio3 = nc.createVariable("SiO3_surf", "f4", ("time","lat","lon"))
    #     v_sio3.long_name = "surface SiO3"
    #     v_sio3.units = "mmol/m^3"
    #     v_sio3.fields = "SiO3_surf, scalar, series"
    nc.close()
    # Interpolate oceanic pCO2 data to rid of z_clm.nc:
    f = Global_settings.pco2oc_mon_data
    f_tmp1 = f"{outdir}/z_clm_pco2oc_surf.nc"
    cmd = [Global_settings.cdo,f"selvar,{Global_settings.pco2oc_mon_var}",
           f"-remapbil,{Global_settings.Ocean_basin_grid}",f,f_tmp1]
    subprocess.run(cmd, check=True)
    # Interpolate PO4 data to rid of z_clm.nc:
    f = Global_settings.po4_mon_data
    f_tmp2 = f"{outdir}/z_clm_po4_surf.nc"
    cmd = [Global_settings.cdo,f"selvar,{Global_settings.po4_mon_var}",
           f"-sellevel,0",f"-remapbil,{Global_settings.Ocean_basin_grid}",f,f_tmp2]
    subprocess.run(cmd, check=True)
    # Interpolate SiO3 data to rid of z_clm.nc:
    f = Global_settings.sio3_mon_data
    f_tmp3 = f"{outdir}/z_clm_sio3_surf.nc"
    cmd = [Global_settings.cdo,f"selvar,{Global_settings.sio3_mon_var}",
           f"-sellevel,0",f"-remapbil,{Global_settings.Ocean_basin_grid}",f,f_tmp3]
    subprocess.run(cmd, check=True)
    # Merge files and create new z clim file:
    cmd = ["/usr/bin/mv",zclim,zclim_old]
    subprocess.run(cmd, check=True)
    cmd = [Global_settings.cdo,"merge",f_tmp1,f_tmp2,f_tmp3,zclim_old,zclim]
    subprocess.run(cmd, check=True)
    # Interpolate GLODAP Alk and DIC data to grid of z_clm.nc:
    print("   add GLODAP Alk")
    talk_glodap = f"{outdir}/z_clm_TAlk_GLODAP.nc"
    zclm_tmp = f"{outdir}/z_clm_tmp.nc"
    with netCDF4.Dataset(zclim) as ds:
        depths = ds.variables["depth_2"][:]
        #level_string = ",".join(map(str, depths))
        level_string = ",".join(f"{z:g}" for z in depths)
        subprocess.run(
            [
                Global_settings.cdo,
                f"remapbil,{zclim}",
                f"-intlevel,{level_string}",
                Global_settings.Alk_GLODAP,
                talk_glodap,
            ],
            check=True,
        )
    with netCDF4.Dataset(talk_glodap) as ds:
        if "DEPTH" in ds.dimensions:
            # Rename DEPTH dimension to "depth":
            cmd = ["/usr/bin/mv",talk_glodap,zclm_tmp]
            subprocess.run(cmd, check=True)
            cmd = [Global_settings.ncrename,"-d","DEPTH,depth","-v","TALK,Alk_GLODAP",
                   zclm_tmp,talk_glodap]
            subprocess.run(cmd, check=True)
            cmd = ["/usr/bin/rm",zclm_tmp]
            subprocess.run(cmd, check=True)
    cmd = ["/usr/bin/mv",zclim,zclim_old]
    subprocess.run(cmd, check=True)
    cmd = [Global_settings.cdo,"merge",zclim_old,
        talk_glodap,zclim]
    subprocess.run(cmd, check=True)
    print("   add GLODAP DIC (umol/kg)")
    dic_glodap = f"{outdir}/z_clm_DIC_GLODAP.nc"
    with netCDF4.Dataset(zclim) as ds:
        #depths = ds.variables["depth"][:]
        #level_string = ",".join(map(str, depths))
        subprocess.run(
            [
                Global_settings.cdo,
                f"remapbil,{zclim}",
                f"-intlevel,{level_string}",
                Global_settings.DIC_GLODAP,
                dic_glodap,
            ],
            check=True,
        )
    with netCDF4.Dataset(dic_glodap) as ds:
        if "DEPTH" in ds.dimensions:
            # Rename DEPTH dimension to "depth":
            cmd = ["/usr/bin/mv",dic_glodap,zclm_tmp]
            subprocess.run(cmd, check=True)
            cmd = [Global_settings.ncrename,"-d","DEPTH,depth","-v","TCO2,DIC_GLODAP",
                   zclm_tmp,dic_glodap]
            subprocess.run(cmd, check=True)
            cmd = ["/usr/bin/rm",zclm_tmp]
            subprocess.run(cmd, check=True)
    cmd = ["/usr/bin/mv",zclim,zclim_old]
    subprocess.run(cmd, check=True)
    cmd = [Global_settings.cdo,"merge",zclim_old,
        dic_glodap,zclim]
    subprocess.run(cmd, check=True)

    # Compute surface DIC:
    sys.path.append(os.path.dirname(__file__))
    import sw_dens
    with netCDF4.Dataset(zclim, 'r+') as nc:
        nt = len(nc.dimensions["time"])
        print("   compute surface DIC")
        v_dic = nc.variables['DIC']
        for tt in range(nt):
            # Surface: k = 0
            tmp_2d = nc.variables[var_salt][tt, 0, :, :]  # PSU
            salt = np.array(tmp_2d, dtype=np.float64, order="C").ravel()
            salt.setflags(write=False)
            tmp_2d = nc.variables[var_temp][tt, 0, :, :]  # Celsius
            temp = np.array(tmp_2d, dtype=np.float64, order="C").ravel()
            temp.setflags(write=False)
            tmp_2d = nc.variables["Alk"][tt, 0, :, :]  # umol/kg
            talk = np.array(tmp_2d, dtype=np.float64, order="C").ravel()
            talk.setflags(write=False)
            tmp_2d = nc.variables["pco2_sw"][tt, :, :]  # uatm
            pco2 = np.array(tmp_2d, dtype=np.float64, order="C").ravel()
            pco2.setflags(write=False)
            # Note: PO4 and SiO3 are in mmol/m^3, but need to be passed to
            # calc_dic in umol/kg.
            # Compute density of sea water at surface:
            rho = sw_dens.sw_dens0(salt,temp)  # kg/m^3
            rho_inv = 1.0/rho
            tmp_2d = 1000 * rho_inv * nc.variables["p_an"][tt, 0, :, :].ravel()
            po4 = np.array(tmp_2d, dtype=np.float64, order="C")
            po4.setflags(write=False)
            tmp_2d = 1000 * rho_inv * nc.variables["i_an"][tt, 0, :, :].ravel()
            sio3 = np.array(tmp_2d, dtype=np.float64, order="C")
            sio3.setflags(write=False)
            # Compute surface DIC [umol/kg]:
            dic_srf = roms_clim.calc_dic_loop(talk, pco2, temp,
                    salt, po4, sio3)
            v_dic[tt,0,:,:] = dic_srf

    # Compute DIC and determine depth profile of Alk (as in dic_alk_profile.m):
    print("   compute Alk and DIC at depth")
    salt0 = 35.0
    salt0i = 1.0 / salt0
    with netCDF4.Dataset(zclim, 'r+') as nc:
        v_alk = nc.variables['Alk']
        v_dic = nc.variables['DIC']
        nt = len(nc.dimensions["time"])
        #mask = Dataset(grdfile).variables["mask_rho"][:].astype(bool)
        depth = nc.variables["depth_2"][:]
        k_ann = np.where(depth >= Global_settings.max_depth_seas)[0][0]
        if verbose:
            print(
                f"   Shallowest non-seasonal depth: {depth[k_ann]:.2f} m"
            )
        nz = len(depth)
        ny = len(nc.dimensions['lat'])
        nx = len(nc.dimensions['lon'])
        # --------------------------------------------------
        # Read annual data
        # --------------------------------------------------
        DIC = nc.variables["DIC_GLODAP"][:]
        TA = nc.variables["Alk_GLODAP"][:]
        # Create depth array of shape (depth, lat, lon)
        pressure = np.broadcast_to(depth.reshape(-1,1,1), (nz,ny,nx))
        # --------------------------------------------------
        # Loop over months
        # --------------------------------------------------
        for tt in range(nt):
            if verbose:
                print(f"      processing month {tt+1}/{nt}")
            salt = nc.variables[var_salt][tt, :, :, :]
            temp = nc.variables[var_temp][tt, :, :, :]
            # Note: temp and salt may have missing values near/at the bottom
            # of the ocean.
            lmask = temp.mask
            rho = sw_dens.sw_dens(
                salt,
                temp,
                pressure,
            )
            # Mask values in rho which correspond to missing values
            # in temp and salt:
            rho[lmask] = np.nan
            # ----------------------------------------------
            # alpha
            # ----------------------------------------------
            drho = (
                rho[:k_ann]
                - rho[k_ann:k_ann + 1]
            )
            denom = drho[0:1]
            alpha = np.divide(
                drho,
                denom,
                out=np.zeros_like(drho),
                where=np.abs(denom) > 1.0e-12,
            )
            # =====================================================
            # DIC
            # Linear interpolation along monthly density variations
            # currently in umol/kg, will be written in mmol/m^3
            # =====================================================
            dic_srf = v_dic[tt, 0, :, :]
            delta = dic_srf - DIC[k_ann]
            dic_upper = (
                DIC[k_ann:k_ann + 1]
                + alpha * delta[None, :, :]
            )
            dic_out = np.empty_like(DIC)
            dic_out[:k_ann] = dic_upper
            dic_out[k_ann:] = DIC[k_ann:]
            # Convert from umol/kg to mmol m-3:
            dic_out *= 0.001 * rho
            #import pdb
            #pdb.set_trace()
            v_dic[tt, :, :, :] = dic_out
            # =================================================
            # Alkalinity:
            # Do the linear interpolation using NTA in order
            # to take alk salinity dependence into account
            # currently in umol/kg, will be written in mmol/m^3
            # =================================================
            nta_srf = v_alk[tt, 0, :, :]
            nta_below = (
                TA[k_ann]
                * salt0
                / salt[k_ann]
            )
            delta = nta_srf - nta_below
            nta_upper = (
                nta_below[None, :, :]
                + alpha * delta[None, :, :]
            )
            ta_upper = (
                nta_upper
                * salt0i
                * salt[:k_ann]
            )
            alk_out = np.empty_like(TA)
            alk_out[:k_ann] = ta_upper
            alk_out[k_ann:] = TA[k_ann:]
            # Convert from umol/kg to mmol m-3:
            alk_out *= 0.001 * rho
            v_alk[tt, :, :, :] = alk_out
    # Regrid z_clm file to ROMS grid:
    print("   interpolate Alk and DIC to ROMS grid")
    f_tmp_roms1 = f"{outdir}/z_clm_roms1.nc"
    cmd = [Global_settings.cdo,"selvar,Alk,DIC",f"-remapbil,{grd_file}",
            zclim,f_tmp_roms1]
    subprocess.run(cmd, check=True)
    # Vertical interpolation to ROMS sigma levels:
    print("   interpolate Alk and DIC to ROMS grid")
    fout = f"{outdir}/{roms_setup}_clm_Alk_DIC.nc"
    from romspy.interpolation.vertical import vert_interpolate
    from romspy.interpolation.vertical import gen_vert_bil, interp_bil
    from romspy.interpolation.vertical.load_c_libs import bil_weight_extra_len
    import cdo
    cdo = cdo.Cdo()
    cdo_options = '-P 8'
    shifts = False
    weight_dir = os.path.join(outdir, "weights")
    vertical_variables = ['Alk','DIC']
    outfile = vert_interpolate(cdo, gen_vert_bil, interp_bil, bil_weight_extra_len, f_tmp_roms1,
            fout, weight_dir, vertical_variables,
            zlev_rho, {}, cdo_options, True)
    # Merge Alk and DIC into clm file:
    print("   merge Alk and DIC to ROMS clim file")
    cmd = [Global_settings.ncks,"-A","-v","Alk,DIC",outfile,clm_file]
    subprocess.run(cmd, check=True)
    # clim_old = clm_file + "_old"
    # cmd = ["/usr/bin/mv",clm_file,clim_old]
    # subprocess.run(cmd, check=True)
    # cmd = [Global_settings.cdo,"merge",clim_old,outfile,clm_file]
    # subprocess.run(cmd, check=True)
    # Remove temporary files:
    cmd = ["/usr/bin/rm",outfile]
    subprocess.run(cmd, check=True)

def add_DOFE(file: str, **kwargs):
    with netCDF4.Dataset(file, mode='r+') as clm_file:
        if 'DOFE' in clm_file.variables:
            print("   found variable 'DOFE' --> return")
            return
        # Find name of time dimension:
        if "time" in clm_file.dimensions:
            tdim = "time"
        elif "Time" in clm_file.dimensions:
            tdim = "Time"
        elif "T" in clm_file.dimensions:
            tdim = "T"
        else:
            msg = f"no time dimension found in file: {file}"
            raise ValueError(msg)
        time_len = len(clm_file.dimensions[tdim])
        dofe: netCDF4.Variable = clm_file.createVariable('DOFE', 'f4', (tdim,'s_rho','eta_rho','xi_rho'),
                                                         fill_value=np.nan)
        dofe.setncattr('long_name', "Dissolved organic iron")
        dofe.setncattr('units', "mMol Fe m-3")
        dofe.setncattr('fields', "DOFE, scalar, series")
        dofe.setncattr('missing_value', np.nan)
        dofe[:] = Global_settings.DOFE_value
        print("   DOFE added")

def add_scaled_bec_tracers(file: str, **kwargs):
    with netCDF4.Dataset(file, mode='r+') as clm_file:
        # Find name of time dimension:
        if "time" in clm_file.dimensions:
            tdim = "time"
        elif "Time" in clm_file.dimensions:
            tdim = "Time"
        elif "T" in clm_file.dimensions:
            tdim = "T"
        else:
            msg = f"no time dimension found in file: {file}"
            raise ValueError(msg)
        # Loop over tracers:
        for x in Global_settings.BEC_scaled_tracers:
            if not x[0] in clm_file.variables:
                newvar: netCDF4.Variable = clm_file.createVariable(x[0], 'f4', 
                        (tdim,'s_rho','eta_rho','xi_rho'),
                        fill_value=np.nan)
                newvar.setncattr('long_name', x[1])
                newvar.setncattr('units', x[2])
            else:
                newvar = clm_file.variables[x[0]]
            # Read variable data and scale them:
            newvar[:] = x[4] * clm_file.variables[x[3]][:]
            print(f"   added {x[0]} = {x[4]} * {x[3]}")

# Collect all adjustments needed for clim files:
clim_adjustments = [
    {'out_var_names': set(), 'in_var_names': set(),
     'func': vnames_adjustment},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': rotate_velocities},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': uv_bar_adjustment},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': add_Alk_DIC},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': chl_adjustment},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': add_DOFE},
    {'out_var_names': set(), 'in_var_names': set(),
     'func': add_scaled_bec_tracers},
]

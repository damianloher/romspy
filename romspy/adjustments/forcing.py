"""
Author: Nicolas Munnich
License: GNU GPL2+
"""

import calendar
import datetime
import netCDF4
import numpy as np
from romspy import Global_settings
import sys
import os
import subprocess
import romspy.Global_settings as Global_settings
import uuid

# Contains the ROMSpy git commit, used by era5_time_axes_adjustment:
_GIT_COMMIT_CACHE = None

def get_git_commit(cwd):
    global _GIT_COMMIT_CACHE
    if _GIT_COMMIT_CACHE is None:
        try:
            result = subprocess.run(
                ["git", "rev-list", "--max-count=1", "HEAD"],
                cwd=cwd,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
                check=True,
            )
            _GIT_COMMIT_CACHE = result.stdout.strip().decode("utf-8")
        except Exception:
            _GIT_COMMIT_CACHE = "unknown"
    return _GIT_COMMIT_CACHE

def add_data_source(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    ncap2_cmd = ''
    with netCDF4.Dataset(file,'r') as nc:
        for var in data_source_files:
            if var in nc.variables:
                if var in data_source_files:
                    ncap2_cmd += f"{var}@data_source_files=\"{data_source_files[var]}\";"
                elif var == "Qair":
                    era_html = "https://confluence.ecmwf.int/spaces/CKB/pages/76414402/"\
                    "ERA5+data+documentation#ERA5:datadocumentation-TheIFSanddataassimilation"
                    ncap2_cmd += f"{var}@data_source_files=\"Computed according to {era_html}\";"
    if len(ncap2_cmd) > 0:
        out_dir = kwargs['outdir']
        f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
        subprocess.run([Global_settings.ncap2,"-s",ncap2_cmd,file,f_tmp], check=True)
        subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

# def str_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
#     """
#     Add attributes to sustr and svstr and correct unit (if necessary)
#     :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
#     :param file: file which contains all necessary parameters to calculate dQdSST
#     :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
#     :param flags: any extra info necessary
#     :return:
#     """
#     with netCDF4.Dataset(file,'r') as nc:
#         if not "ewss" in nc.variables or not "nsss" in nc.variables:
#             return
#     if verbose:
#         print('Adjusting for surface stress')
#     # Conversion factor N/m^2 s --> N/m^2:
#     scale = kwargs['wind_stress_scale']
#     out_dir = kwargs['outdir']
#     # temp = cdo.setattribute(
#     #     "sustr@long_name='surface u-momentum stress',svstr@long_name='surface v-momentum stress',"
#     #     "sustr@units='Newton meter-2',svstr@units='Newton meter-2',sustr@files='"
#     #     + data_source_files.replace(',',' ') + "',svstr@files='" + data_source_files.replace(',',' ') + "'",
#     #     input=f"-aexpr,'sustr={scale}*ewss;svstr={scale}*nsss;' {file}", options=options)
#     # cdo.copy(input=temp, output=file, options=options)
#     f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
#     ncap2_cmd  = f"sustr={scale}f*ewss; sustr@units=\"Newton meter-2\";"
#     ncap2_cmd += f"svstr={scale}f*nsss; svstr@units=\"Newton meter-2\";"
#     ncap2_cmd +=  "sustr@long_name=\"surface u-momentum stress\";"
#     ncap2_cmd +=  "svstr@long_name=\"surface v-momentum stress\""
#     cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
#     subprocess.run(cmd, check=True)
#     subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

#     if verbose:
#         print('surface stress has been adjusted')


def dust_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Calculate iron
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file which contains dust
    :param data_source_files: list of all files used for dust
    :param flags: any extra info necessary
    :return:
    """
    # Figure out the name of the dust variable in the input file:
    dust_names = ["DSTSF","dust"]
    vin_found = False
    with netCDF4.Dataset(file,'r') as nc:
        for vin in dust_names:
            if vin in nc.variables:
                vin_found = True
                break
    if not vin_found:
        print("   skipped: no variable specification found in current group for dust")
        return
    if verbose:
        print('   add iron')
    iron_factor = 62668.0
    temp = cdo.setattribute(
        "iron@long_name='Iron_flux',iron@units='nmol/cm2/s',iron@files='" + data_source_files['dust'] + "'"\
            "dust@long_name='Dust flux',dust@units='kg/m2/s'",
        input="-aexpr,'iron=" + str(iron_factor) + f" * {vin}' " + file,
        options=options)
    cdo.copy(input=temp, output=file, options=options)


def swrad_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Scale solar flux (to convert from J/m^2 to W/m^2, which is expected by ROMS)
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file which contains all necessary parameters to calculate dQdSST
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param flags: any extra info necessary
    :return:
    """
    with netCDF4.Dataset(file,'r') as nc:
        if not "ssr" in nc.variables:
            return
    if verbose:
        print("   compute swrad from ssr")
    scale = kwargs['swrad_scale']
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    #temp = cdo.aexpr(f"swrad={scale}*ssr", input="-setattribute,swrad@units='Watt meter-2' "+file, options=options)
    #cdo.copy(input=temp, output=file, options=options)
    ncap2_cmd  = f"swrad={scale}f*ssr; swrad@units=\"Watt meter-2\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

def swflux_adjustment_bulk(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Calculate surface fresh water flux
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file which contains all necessary parameters to calculate dQdSST
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param flags: any extra info necessary
    :return:
    """
    with netCDF4.Dataset(file,'r') as nc:
        if not ("e" in nc.variables and "tp" in nc.variables):
            print("   skipped: e and/or tp not found")
            return
    # Get conversion factor [m]/"Integration time" --> cm/day (as a string):
    scale = kwargs['swflux_scale']
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    ncap2_cmd  = f"swflux={scale}f*(tp+e); swflux@long_name=\"surface fresh water flux\"; swflux@units=\"cm day-1\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)
    # Compute monthly swflux data if the current month is a December. Note that monthly
    # swflux values are needed to add an annual cycle to the rinver N and P input.
    month = kwargs["month"]
    year = kwargs["year"]
    roms_setup = kwargs["ROMS_setup"]
    fout = f"{out_dir}/swflux_monthly_{year}.nc"
    if not os.path.exists(fout):
        flist_mon = []
        if month == 12:
            sys.stdout.flush()
            for m in range(1,13):
                print(f"   swflux: compute monthly mean of month {m:2}/12")
                fname = f"{out_dir}/{roms_setup}_{year}_m{m:02}.nc"
                fout_mon = f"{out_dir}/swflux_mon_{year}_m{m:02}.nc"
                cmd = [Global_settings.cdo,"-s","-timmean","-selvar,swflux",fname,fout_mon]
                subprocess.run(cmd, check=True)
                flist_mon.append(fout_mon)
            # Join the monthly means:
            print(f"   swflux: join monthly {year} means")
            sys.stdout.flush()
            cmd = [Global_settings.ncrcat] + flist_mon + [fout]
            subprocess.run(cmd, check=True)
            # Remove temporary files:
            cmd = ["/usr/bin/rm","-f"] + flist_mon
            subprocess.run(cmd, check=True)
    else:
        print(f"   found output file: {fout}")
        sys.stdout.flush()

def swflux_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Calculate surface fresh water flux
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file which contains all necessary parameters to calculate dQdSST
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param flags: any extra info necessary
    :return:
    """
    if verbose:
        print("Adjusting for surface fresh water flux (swflux)")
        sys.stdout.flush()
    # Get conversion factor [m]/"Integration time" --> cm/day (as a string):
    scale = kwargs['swflux_scale']
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    # temp = cdo.setattribute(
    #     "swflux@long_name='surface fresh water flux',swflux@units='cm day-1',swflux@files='" + group_files.replace(',',' ') + "'",
    #     #input="-delname,evap" + (
    #     #    # 'flags["include_precip"]' instead of 'flags.get("include_precip", False)' makes precip flag mandatory
    #     #    ",precip" if not include_precip else "") + " -aexpr,'swflux=" + scale + "*(precip+evap)' " + file,
    #     input=" -aexpr,'swflux=" + scale + "*(tp+e)' " + file,
    #     options=options)
    # cdo.copy(input=temp, output=file, options=options)
    ncap2_cmd  = f"swflux={scale}f*(tp+e); swflux@long_name=\"surface fresh water flux\"; swflux@units=\"cm day-1\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

    if verbose:
        print("swflux has been added")
        sys.stdout.flush()


def shflux_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Compute the surface net heat flux
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file which contains all necessary parameters to calculate dQdSST
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param flags: any extra info necessary
    :return:
    """
    with netCDF4.Dataset(file,'r') as nc:
        if not "sshf" in nc.variables:
            return
    if verbose:
        print('Adjusting for surface net heat flux (shflux)')
        sys.stdout.flush()
    scale = kwargs['swrad_scale']
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    # Check for some unnecessary variables in the output file:
    vlist = ['lwrad','sensheat','latheat']
    vlist_present = []
    nc = netCDF4.Dataset(file,'r')
    for v in vlist:
        if v in nc.variables:
            vlist_present.append(v)
    nc.close()
    if len(vlist_present) > 0:
        #input_str = '-delname,' + ','.join(vlist_present)
        input_str = ','.join(vlist_present)
    else:
        input_str = ''
    # aexpr to produce the new variable
    # delname removes unnecessary variables
    # setattribute sets the necessary attributes of new variable
    # temp = cdo.setattribute(
    #     "shflux@long_name='surface net heat flux',shflux@units='Watt meter-2',shflux@files='"
    #     + group_files.replace(',',' ') + "'",
    #     input=input_str + f"-aexpr,'shflux=swrad+{scale}*(sshf+slhf+str)' " + file,
    #     options=options)
    # cdo.copy(input=temp, output=file, options=options)
    ncap2_cmd  = f"shflux=swrad+{scale}f*(sshf+slhf+str); shflux@long_name=\"surface net heat flux\"; shflux@units=\"Watt meter-2\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    if len(input_str) > 0:
        subprocess.run([Global_settings.ncks,"-O","-x","-v",input_str,f_tmp,file], check=True)
        subprocess.run(["/usr/bin/rm",f_tmp], check=True)
    else:
        subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

    if verbose:
        print('shflux has been modified')
        sys.stdout.flush()

def rain_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    print("   in rain_adj")
    with netCDF4.Dataset(file,'r') as nc:
        if not "mtpr" in nc.variables:
            return
    if verbose:
        print('Adjusting rain')
        sys.stdout.flush()
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    # Convert kg m**-2 s**-1 (which is equivalent to mm s-1) to cm/day:
    ncap2_cmd  = "rain=0.1f*86400.0f*mtpr; rain@long_name=\"Precipitation rate (rain fall)\"; rain@units=\"cm day-1\""
    cmd = [Global_settings.ncap2,"-O","-s",ncap2_cmd,file,f_tmp]
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)
            
def dqdsst_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
        Compute the kinematic surface net heat flux sensitivity to the sea surface temperature: dQdSST
        Q_model ~ Q + dQdSST * (T_model - sst)
        dQdSST = - 4 * eps * stef * T^3 - airdens * Cp * CH * U - airdens * CE * L * U * 2353 * ln(10 * q_s / T^2)
        SST: sea surface temperature (Celsius)
        t2m: sea level air temperature (Celsius)
        airdens: sea level air density (kg/m^3)
        Qair: sea level specific humidity (g/kg)
        dQdSST: kinematic surface net heat flux sensitivity to the sea surface temperature (Watts meter-2 Celsius-1)
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which contains all necessary parameters to calculate dQdSST
        :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
        :param flags: any extra info necessary
    """

    with netCDF4.Dataset(file,'r') as nc:
        if not "sst" in nc.variables:
            print("   skipped: sst not found")
            return
    if verbose:
        print("   Calculating dQdSST")
        sys.stdout.flush()

    # Specific heat of atmosphere
    Cp = str(1004.8)
    # Sensible heat transfer coefficient (stable condition)
    Ch = str(0.66E-3)
    # Latent heat transfer coefficient (stable condition)
    Ce = str(1.15E-3)
    # Emissivity coefficient
    # eps = str(0.98)
    # Stefan constant
    stef = str(5.6697E-8)
    # SST (Kelvin)
    sstk_formula = "_sst = sst + 273.15;"
    # Latent heat of vaporisation (J.Kg-1)
    l = "(2.5008E6 - 2.3E3 * sat)"
    # Infrared contribution
    q1 = "(-4.0 * " + stef + "* _sst * _sst * _sst)"
    # Sensible heat contribution
    q2 = "(-airdens * " + Cp + " * " + Ch + "* w3)"
    # Latent heat contribution
    # 2.30258509299404590109361379290930926799774169921875 = ln(10)
    # 5417.982723814990094979293644428253173828125 = ln(10) * 2353
    # Factor 0.001 converts humidity g/kg to kg/kg:
    dqsdt = "(5417.9827238149900949792936444282531738281250 * 0.001 * qsea / (_sst * _sst))"
    q3 = "(-airdens * " + Ce + " * " + l + " * w3 * " + dqsdt + " )"

    dqdsst_formula = "'" + sstk_formula + "dQdSST=" + q1 + " + " + q2 + " + " + q3 + "'"

    # Check for some unnecessary variables in the output file:
    #vlist = ['sat','rho_atm','U','airdens','w3']
    vlist = []
    vlist_present = []
    nc = netCDF4.Dataset(file,'r')
    for v in vlist:
        if v in nc.variables:
            vlist_present.append(v)
    nc.close()
    if len(vlist_present) > 0:
        input_str = '-delname,' + ','.join(vlist_present)
    else:
        input_str = ''
    temp = cdo.setattribute(
        "dQdSST@long_name='surface net heat flux sensitivity to SST',"
        "dQdSST@units='Watts meter-2 Celsius-1'",
        input=input_str + " -aexpr," + dqdsst_formula + " " + file,
        options=options)
    cdo.copy(input=temp, output=file, options=options)

    if verbose:
        print("   dQdSST has been added.")
        sys.stdout.flush()


def coads05_time_axes_adjustment(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
        Makes sure the time axes and variables in COADS05 based files are as expected by ROMS
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which contains all necessary parameters to calculate dQdSST
        :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
        :param flags: any extra info necessary
    """
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    data_source = sources[group_index]['data_source']
    if data_source != 'COADS05':
        print('   skipped: data source is not COADS05')
        return
    # Check if the current file looks like a COADS05 ROMS forcing file already:
    rename_hdims = False
    taxes = ['sss_time','T']
    nc = netCDF4.Dataset(file,'r')
    # if not 'SSS' in nc.variables:
    #     msg = 'format of forcing file not recoginzed: neither sustr nor SSS found'
    #     raise ValueError(msg)
    taxis_missing = False
    for taxis in taxes:
        if not taxis in nc.dimensions:
            taxis_missing = True
    if 'x' in nc.dimensions or 'y' in nc.dimensions:
        rename_hdims = True
    if not (taxis_missing or rename_hdims):
        # File is assumed to be in a ROMS compatible format, so nothing
        # to do:
        nc.close()
        return
    # Search for a time dimension in the current file:
    tdims = []
    if 'time' in nc.dimensions:
        tdims.append('time')
    elif 'T' in nc.dimensions:
        tdims.append('T')
    if len(tdims) == 0:
        nc.close()
        msg = 'no time dimension found in file: '+file
        raise ValueError(msg)
    elif len(tdims) > 1:
        nc.close()
        msg = f'multiple time dimensions found in file: {file}\n'
        msg += 'Exactly 1 time dimension must be present.'
        raise ValueError(msg)
    nc.close()
    # Rename current file:
    file_old = file + '_old'
    os.system(f'mv {file} {file_old}')
    if verbose:
        print(f'   rename: {file}  -->  {file_old}')
    nc_old = netCDF4.Dataset(file_old,'r')
    nt = len(nc_old.dimensions[tdims[0]])
    if 'y' in nc_old.dimensions:
        ny = len(nc_old.dimensions['y'])
    elif 'eta_rho' in nc_old.dimensions:
        ny = len(nc_old.dimensions['eta_rho'])
    else:
        msg = 'no y dimension found'
        raise ValueError(msg)
    if 'x' in nc_old.dimensions:
        nx = len(nc_old.dimensions['x'])
    elif 'xi_rho' in nc_old.dimensions:
        nx = len(nc_old.dimensions['xi_rho'])
    else:
        msg = 'no x dimension found'
        raise ValueError(msg)
    # Create new file with the same name as the original one:
    nc = netCDF4.Dataset(file,'w')
    # Create dimensions:
    nc.createDimension('xi_rho', size=nx)
    if 'xi_u' in nc_old.dimensions:
        nc.createDimension('xi_u', size=nx-1)
    nc.createDimension('eta_rho', size=ny)
    if 'eta_v' in nc_old.dimensions:
        nc.createDimension('eta_v', size=ny-1)
    for tax in taxes:
        nc.createDimension(tax, size=nt)
    if 'bnds' in nc_old.dimensions:
        nc.createDimension('bnds', size=len(nc_old.dimensions['bnds']))
    if 'nv4' in nc_old.dimensions:
        nc.createDimension('nv4', size=len(nc_old.dimensions['nv4']))
    # Create time variables:
    for tax in taxes:
        vobj = nc.createVariable(tax, 'f4', (tax,))
        vobj.long_name = tax
        vobj.climatological = "means"
        if nt == 12:
            # Assume monthly climatology:
            vobj.units = "days since 1979-01-01 00:00"
            vobj.cycle_length = 365.25
            vobj[:] = [15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5]
        else:
            msg = f'size of dimension "{tax}" must be 12 (found {nt})'
            raise ValueError(msg)

    # Create forcing variables with correct time dimension:
    t_map = {'SSS': 'sss_time', 'dQdSST': 'sss_time'}
    for var in nc_old.variables:
        if not var in t_map:
            continue
        # SST should be skipped in the COADS files:
        if var == 'SST':
            continue
        print('   var = '+var)
        vobj_old = nc_old.variables[var]
        fill_val = vobj_old.missing_value
        dims_old = nc_old.variables[var].dimensions
        if tdims[0] in dims_old:
            dims = (t_map[var],)
        for d in dims_old[1:]:
            if d == 'x':
                dims += ('xi_rho',)
            elif d == 'y':
                dims += ('eta_rho',)
            else:
                dims += (d,)
        vobj = nc.createVariable(var, 'f4', dims, fill_value=fill_val, zlib=True,
                                 complevel=1)
        v_attrs = {x: vobj_old.getncattr(x) for x in vobj_old.ncattrs() if x != "_FillValue"}
        vobj.setncatts(v_attrs)
        vobj[:] = vobj_old[:]
    # Global attributes:
    now = datetime.datetime.today()
    nc.remark1 = f'Created using ROMSpy on {now.strftime("%d-%b-%Y %H:%M")}'
    result = subprocess.run(['git', 'rev-list', '--max-count=1', 'HEAD', 'HEAD'],
                            cwd=os.path.dirname(__file__), stdout=subprocess.PIPE, check=True)
    git_commit = result.stdout[:-1].decode('utf-8')
    nc.remark2 = 'ROMSpy commit: '+git_commit
    att_dict = dict()
    # Copy global attributes from old file:
    for att in nc_old.ncattrs():
        att_dict[att] = getattr(nc_old,att)
    nc.setncatts(att_dict)
    nc_old.close()
    nc.close()
    # Remove superfluous files:
    os.system(f'rm -f {file_old} *_humidity_*.nc *_rho_air_*.nc *_t_air_*.nc *_u_air_*.nc')
    os.system('rm -f *_SSS_*.nc *_SST_*.nc')
    if verbose:
        print(f'   wrote {file}')
        sys.stdout.flush()


def era5_time_axes_adjustment(file: str, data_source_files: dict, cdo, options, 
                              verbose, **kwargs):
    """
        Makes sure the time axes and variables in ERA5 based files are as expected by ROMS,
        and merges all the monthly forcing data of a year into one file.
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which contains all necessary parameters to calculate dQdSST
        :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
        :param flags: any extra info necessary
    """
    sources = kwargs["sources"]
    group_index = kwargs["group_index"]
    outdir = kwargs["outdir"]
    roms_setup = kwargs["ROMS_setup"]
    src_cfg = sources[group_index]

    if src_cfg.get("data_source") != "ERA5":
        if verbose:
            print("   skipped: data source is not ERA5")
        return

    year = kwargs["year"]
    month = kwargs["month"]
    if month != 12:
        if verbose:
            print("   skipped: current month is not a December")
        return

    # List of monthly files for the whole year:
    flist = []
    for m in range(1,13):
        fname = f"{outdir}/{roms_setup}_{year}_m{m:02}.nc"
        if not os.path.exists(fname):
            msg = f"file not found: {fname}"
            raise ValueError(msg)
        flist.append(fname)

    start_year = src_cfg.get("start_year")
    end_year = src_cfg.get("end_year")
    if not start_year or not end_year:
        raise ValueError("start_year and end_year must be specified")

    start_year_run = src_cfg.get("start_year_run", start_year)
    end_year_run = src_cfg.get("end_year_run", end_year)

    tres_str = src_cfg.get("time_resolution")
    if not tres_str:
        raise ValueError(
            "no specification found for the time resolution of the monthly forcing files"
        )

    if tres_str.startswith("1d"):
        tres = 1.0
        trecs_per_day = 1
    elif tres_str.endswith("h"):
        tres_hours = int(tres_str[:-1])
        trecs_per_day = 24 / tres_hours
        tres = tres_hours / 24.0
    else:
        raise ValueError(f"format of time resolution not recognized: {tres_str}")
    print(f"   time resolution={tres}, time records per day: {trecs_per_day}")

    use_cyclic_time_axes = src_cfg.get("use_cyclic_time_axes", True)
    extend_taxes_all_years = src_cfg.get("extend_taxes_all_years", True)

    # -------------------------------------------------------------------------
    # Open monthly forcing files
    # -------------------------------------------------------------------------
    datasets = [netCDF4.Dataset(f, "r") for f in flist]

    try:
        nc_first = datasets[0]

        # if "sustr" not in nc_first.variables and "uwnd" not in nc_first.variables:
        #     raise ValueError(
        #         "format of forcing file not recognized: neither sustr nor uwnd found"
        #     )

        # Get time dimension:
        tdims = [d for d in ("time", "T") if d in nc_first.dimensions]
        if len(tdims) != 1:
            raise ValueError(
                f"Expected exactly 1 time dimension ('time' or 'T'), found {len(tdims)}"
            )
        tdim_name = tdims[0]

        # Get spatial dimensions:
        if "y" in nc_first.dimensions:
            ny = len(nc_first.dimensions["y"])
        elif "eta_rho" in nc_first.dimensions:
            ny = len(nc_first.dimensions["eta_rho"])
        else:
            raise ValueError("no y dimension found")

        if "x" in nc_first.dimensions:
            nx = len(nc_first.dimensions["x"])
        elif "xi_rho" in nc_first.dimensions:
            nx = len(nc_first.dimensions["xi_rho"])
        else:
            raise ValueError("no x dimension found")
        nx_u = nx-1
        ny_u = ny
        nx_v = nx
        ny_v = ny-1

        # Create aggregated file for current year:
        if Global_settings.use_bulk_fluxes:
            fname = f"{outdir}/{roms_setup}_frc_bulk_{year}.nc"
        else:
            fname = f"{outdir}/{roms_setup}_frc_{year}.nc"
        nc_out = netCDF4.Dataset(fname, "w")

        # Create dimensions:
        nc_out.createDimension("eta_rho", size=ny)
        nc_out.createDimension("xi_rho", size=nx)
        if not Global_settings.use_bulk_fluxes:
            nc_out.createDimension("xi_u", size=nx - 1)
            nc_out.createDimension("xi_v", size=nx)
            nc_out.createDimension("eta_u", size=ny)
            nc_out.createDimension("eta_v", size=ny - 1)

        if "bnds" in nc_first.dimensions:
            nc_out.createDimension("bnds", size=len(nc_first.dimensions["bnds"]))
        if "nv4" in nc_first.dimensions:
            nc_out.createDimension("nv4", size=len(nc_first.dimensions["nv4"]))

        # Lists of hourly (and non-cyclic) time axes:
        if Global_settings.use_bulk_fluxes:
            taxes = ["sst_time", "qair_time", "rain_time", "tair_time", "srf_time", 
                     "lrf_time", "wnd_time"]
        else:
            taxes = ["sms_time", "shf_time", "swf_time", "srf_time", "sst_time"]
        nt = 366 if calendar.isleap(year) else 365

        nt_add = 0
        if not use_cyclic_time_axes:
            if extend_taxes_all_years:
                nt_add = 2
            elif year in (start_year_run, end_year_run):
                nt_add = 1

        total_time_steps = int(nt*trecs_per_day + nt_add)
        # Create time related dimensions:
        for tax in taxes:
            nc_out.createDimension(tax, size=total_time_steps)

        # Write non-cyclic time variables:
        for tax in taxes:
            vobj = nc_out.createVariable(tax, "f8", (tax,))
            vobj.long_name = tax
            vobj.climatological = "means"

            if use_cyclic_time_axes:
                vobj.units = f"days since {year}-01-01 00:00"
                vobj.cycle_length = 366.0 if calendar.isleap(year) else 365.0
            else:
                vobj.units = f"days since {start_year_run}-01-01 00:00"
                vobj.cycle_length = 0.0

            # Make sure times are correct:
            # Loop over monthly files:
            for m, ds in enumerate(datasets):
                vobj_old = ds.variables[tdim_name]
                # Number of time records in this month:
                nt_m = len(ds.dimensions[tdim_name])
                # unit_old = vobj_old.units
                # unit_old_list = unit_old.split(" ")
                # start_y = int(unit_old_list[2][:4])
                # start_m = int(unit_old_list[2][5:7])
                # start_d = int(unit_old_list[2][8:10])

                # if len(unit_old_list) > 3 and int(unit_old_list[3][:2]) > 0:
                #     raise ValueError(
                #         f"time axes must start at hour 0 (found {unit_old_list[3][:2]})"
                #     )

                d1 = (
                    datetime.date(year, 1, 1)
                    if use_cyclic_time_axes
                    else datetime.date(start_year_run, 1, 1)
                )

                # First day of current month and year:
                ld2 = datetime.date(year, m+1, 1)
                # Time of first time record in this month (days since
                # Jan 1 of start_year_run)
                t1_val = (ld2 - d1).days + 0.5 / 24.0
                # Times of all time records of this month:
                cur_times = t1_val + np.arange(nt_m) * tres

                if m == 0:
                    t1 = (
                        1
                        if (
                            not use_cyclic_time_axes
                            and (extend_taxes_all_years or year == start_year_run)
                        )
                        else 0
                    )
                else:
                    t1 = t2 + 1
                t2 = t1 + nt_m - 1

                # Write time values of this month to aggregated file:
                vobj[t1 : t2 + 1] = cur_times

                if not use_cyclic_time_axes:
                    if m == 0 and (
                        extend_taxes_all_years or year == start_year_run
                    ):
                        vobj[0] = vobj[1] - tres
                    elif m == 11 and (
                        extend_taxes_all_years or year == end_year_run
                    ):
                        vobj[-1] = vobj[-2] + tres

        # -------------------------------------------------------------------------
        # Loop over variables
        # -------------------------------------------------------------------------
        t_map = {
            "sustr": "sms_time",
            "svstr": "sms_time",
            "shflux": "shf_time",
            "swflux": "swf_time",
            "swrad": "srf_time",
            "SST": "sst_time",
            "Qair": "qair_time",
            "rain": "rain_time",
            "Tair": "tair_time",
            "lwrad_down": "lrf_time",
            "uwnd": "wnd_time",
            "vwnd": "wnd_time",
        }

        for var in nc_first.variables:
            if Global_settings.use_bulk_fluxes and var=="swflux":
                # swflux is needed only for computing the annual cycle of N
                # and P river load, not as a ROMS forcing, so skip it:
                continue
            if var not in t_map:
                print(f"   WARNING: var '{var}' NOT found in t_map --> SKIPPED")
                continue
            if verbose:
                print(f"   var = {var}")
                sys.stdout.flush()

            vobj_old = nc_first.variables[var]
            fill_val = getattr(vobj_old, "missing_value", None)
            dims_old = vobj_old.dimensions

            dims = (t_map[var],) if tdim_name in dims_old else ()
            for d in dims_old[1:]:
                if d == "x":
                    dims += ("xi_rho",)
                elif d == "y":
                    dims += ("eta_rho",)
                else:
                    dims += (d,)

            # Set chunk sizes: 1 time-slice per chunk
            csize = (1, ny, nx)
            if var == "sustr":
                csize = (1, ny_u, nx_u)
            elif var == "svstr":
                csize = (1, ny_v, nx_v)

            vobj = nc_out.createVariable(
                var,
                "f4",
                dims,
                fill_value=fill_val,
                zlib=True,
                complevel=1,
                chunksizes=csize,
            )

            v_attrs = {
                x: vobj_old.getncattr(x)
                for x in vobj_old.ncattrs()
                if x != "_FillValue"
            }
            if not use_cyclic_time_axes and "cycle_length" in v_attrs:
                del v_attrs["cycle_length"]
            vobj.setncatts(v_attrs)

            # Write data to files (1 file per month):
            t2 = 0
            for m, ds in enumerate(datasets):
                if not var in ds.variables:
                    continue
                tmp = ds.variables[var][:]
                nt_m = tmp.shape[0]

                if m == 0:
                    t1 = (
                        1
                        if (
                            not use_cyclic_time_axes
                            and (extend_taxes_all_years or year == start_year_run)
                        )
                        else 0
                    )
                else:
                    t1 = t2 + 1
                t2 = t1 + nt_m - 1

                vobj[t1 : t2 + 1, :] = tmp

                if not use_cyclic_time_axes:
                    if m == 0:
                        if year == start_year_run:
                            vobj[0, :] = vobj[1, :]
                        elif extend_taxes_all_years:
                            # Construct name of forcing file of previous year:
                            tmp1 = str(int(fname[-7:-3]) - 1)
                            tmp2 = list(fname)
                            tmp2[-7:-3] = tmp1
                            file_prev = "".join(tmp2)
                            if os.path.exists(file_prev):
                                if verbose:
                                    print("     file of prev year: " + file_prev)
                                with netCDF4.Dataset(file_prev, "a") as nc_prev:
                                    vobj_prev = nc_prev.variables[var]
                                    vobj_prev[-1, :] = vobj[1, :]
                                    vobj[0, :] = vobj_prev[-2, :]
                            else:
                                # No file found for previous year: just
                                # duplicate the first time record
                                vobj[0, :] = vobj[1, :]
                    elif m == 11:
                        if year == end_year_run:
                            vobj[-1, :] = vobj[-2, :]
                        elif extend_taxes_all_years and year == end_year:
                            # Construct name of forcing file of next year:
                            tmp1 = str(int(fname[-7:-3]) + 1)
                            tmp2 = list(fname)
                            tmp2[-7:-3] = tmp1
                            file_next = "".join(tmp2)
                            if os.path.exists(file_next):
                                if verbose:
                                    print("     file of next year: " + file_next)
                                with netCDF4.Dataset(file_next, "a") as nc_next:
                                    vobj_next = nc_next.variables[var]
                                    vobj[-1, :] = vobj_next[1, :]
                            else:
                                # No file found for January of next year: we just
                                # repeat the last time record
                                vobj[-1, :] = vobj[-2, :]

        # Global attributes:
        now = datetime.datetime.now()
        nc_out.remark1 = f'Created using ROMSpy on {now.strftime("%d-%b-%Y %H:%M")}'

        # Git commit from cache:
        git_commit = get_git_commit(os.path.dirname(__file__))
        nc_out.remark2 = f"ROMSpy commit: {git_commit}"

        # Set global attributes:
        att_dict = {att: getattr(nc_first, att) for att in nc_first.ncattrs()}
        nc_out.setncatts(att_dict)

        nc_out.close()
        if verbose:
            print(f"wrote {fname}")
            sys.stdout.flush()
        if Global_settings.remove_temporary_frc_files:
            # Remove monthly frc files:
            cmd = ["/usr/bin/rm"] + flist
            subprocess.run(cmd, check=True)

    finally:
        # Close netcdf files:
        for ds in datasets:
            ds.close()


def monthly_time_axes_adjustment(
    file: str, data_source_files: dict, cdo, options, verbose, **kwargs
):
    """
        Makes sure the time axes and variables in climatologcal files are as expected by ROMS,
        and merges all the monthly forcing data of a year into one file.
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which contains all necessary parameters to calculate dQdSST
        :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
        :param flags: any extra info necessary
    """
    sources = kwargs["sources"]
    group_index = kwargs["group_index"]
    outdir = kwargs["outdir"]
    roms_setup = kwargs["ROMS_setup"]
    src_cfg = sources[group_index]

    # Monthly clim frc file:
    fname = f"{outdir}/{roms_setup}_frc_monthly_clim.nc"
    fname_old = f"{outdir}/{roms_setup}_frc_monthly_clim_old.nc"
    # Rename old file:
    cmd = ["/usr/bin/mv",fname,fname_old]
    subprocess.run(cmd, check=True)
    print(f"   create new file: {fname}")
    # Create new monthly frc file:
    nc_out = netCDF4.Dataset(fname,"w")
    nc = netCDF4.Dataset(fname_old,"r")

    try:
        # Get sizes of spatial dimensions:
        if "y" in nc.dimensions:
            ny = len(nc.dimensions["y"])
        elif "eta_rho" in nc.dimensions:
            ny = len(nc.dimensions["eta_rho"])
        else:
            raise ValueError("no y dimension found")

        if "x" in nc.dimensions:
            nx = len(nc.dimensions["x"])
        elif "xi_rho" in nc.dimensions:
            nx = len(nc.dimensions["xi_rho"])
        else:
            raise ValueError("no x dimension found")
        # List of monthly and cyclic time axes:
        taxes_monhtly = ["sss_time","dust_time","iron_time","nox_time","nhy_time",
            "din_river_time","dip_river_time"]
        # Create dimensions in new forcing file:
        nc_out.createDimension("xi_rho", size=nx)
        nc_out.createDimension("eta_rho", size=ny)
        for tax in taxes_monhtly:
            nc_out.createDimension(tax, size=12)
        # Write cyclic time variables:
        for tax in taxes_monhtly:
            vobj = nc_out.createVariable(tax, "f8", (tax,))
            vobj.long_name = tax
            vobj.climatological = "means"
            vobj.cycle_length = 365.25
            vobj[:] = 365.25/365*np.array([15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5])

        # -------------------------------------------------------------------------
        # Loop over variables
        # -------------------------------------------------------------------------
        t_map = {
            "salinity": "sss_time",
            "dQdSST": "sss_time",
            "DSTSF": "dust_time",
            "iron": "iron_time",
            "NOy_deposition": "nox_time",
            "NHx_deposition": "nhy_time",
            "din_river_flux": "din_river_time",
            "dip_river_flux": "dip_river_time",
        }
        v_map = {
            "salinity": "SSS",
            "DSTSF": "dust",
            "NHx_deposition": "nhy_flux",
            "NOy_deposition": "nox_flux",
        }
        longnames_map = {
            "salinity": "Sea surface salinity",
            "DSTSF": "dust flux",
            "NHx_deposition": "NHy surface flux",
            "NOy_deposition": "NOx surface flux",
        }
        units_map = {
            "salinity": "PSU",
            "DSTSF": "kg/m2/s",
            "NHx_deposition": "kg N m-2 s-1",
            "NOy_deposition": "kg N m-2 s-1",
        }
        # List of monthly forcing variables:
        vlist = t_map.keys()
        for var in vlist:
            if verbose:
                print(f"   var = {var}")
                sys.stdout.flush()
            if not var in nc.variables:
                msg = f"could not find variable '{var}' in file {fname_old}"
                raise ValueError(msg)
            vobj_old = nc.variables[var]
            fill_val = getattr(vobj_old, "missing_value", None)
            # List of dimensions of output variable:
            dims = (t_map[var],"eta_rho","xi_rho")

            # Create output variable:
            csize = (1,ny, nx)  # chunk size: 1 time slice
            var_out = v_map.get(var,var)
            vobj = nc_out.createVariable(var_out, "f4", dims,
                fill_value=fill_val, zlib=True,
                complevel=1, chunksizes=csize,
            )
            v_attrs = {
                x: vobj_old.getncattr(x)
                for x in vobj_old.ncattrs()
                if x != "_FillValue"
            }
            if var in longnames_map:
                v_attrs["long_name"] = longnames_map[var]
            if var in units_map:
                v_attrs["units"] = units_map[var]
            if not "cycle_length" in v_attrs:
                v_attrs["cycle_length"] = 365.25
            vobj.setncatts(v_attrs)
            # Write data to output file
            vobj[:] = nc.variables[var][:]

        # Global attributes:
        now = datetime.datetime.now()
        nc_out.remark1 = f'Created using ROMSpy on {now.strftime("%d-%b-%Y %H:%M")}'
        # Git commit from cache:
        git_commit = get_git_commit(os.path.dirname(__file__))
        nc_out.remark2 = f"ROMSpy commit: {git_commit}"
        # Set global attributes:
        att_dict = {att: getattr(nc, att) for att in nc.ncattrs()}
        nc_out.setncatts(att_dict)

        if verbose:
            print(f"wrote {fname}")
            sys.stdout.flush()
        if Global_settings.remove_temporary_frc_files:
            cmd = ["/usr/bin/rm",fname_old]
            subprocess.run(cmd, check=True)

    finally:
        # Close netcdf files:
        nc.close()
        nc_out.close()


def check_sst_unit(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
        Makes sure SST is in Celsius and not K
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which contains all necessary parameters to calculate dQdSST
        :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
        :param flags: any extra info necessary
    """
    nc = netCDF4.Dataset(file,'r')
    if 'sst' in nc.variables:
        nc.close()
        # Rename sst -> SST:
        print('   rename sst -> SST')
        out_dir = kwargs['outdir']
        f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
        subprocess.run([Global_settings.ncrename,"-v","sst,SST",file,f_tmp], check=True)
        subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)
    else:
        print('   variable "sst" not found -> no renaming necessary')
        if not 'SST' in nc.variables:
            print('   variable "SST" not found -> no unit check possible')
            # We can just close the Netcdf file and return:
            nc.close()
            return
    nc = netCDF4.Dataset(file,'a')
    if 'SST' in nc.variables:
        vobj = nc.variables['SST']
        if vobj.units == 'K' or vobj.units == 'Kelvin':
            vobj.units = 'Celsius'
            tmp = vobj[:]
            vobj[:] = tmp - 273.15
            if verbose:
                print(f'   corrected SST unit (K --> Celsius) in {file}')
    nc.close()

def rename_flux_vars(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    out_dir = kwargs['outdir']
    vlist_ROMS = [""]
    vlist = [""]
    nc = netCDF4.Dataset(file,'r')
    vlist1 = []
    vlist2 = []
    for vout, vin in zip(vlist_ROMS,vlist):
        if vin in nc.variables and not vout in nc.variables:
            vlist1.append(vin)
            vlist2.append(vout)
    nc.close()
    if len(vlist1) == 0:
        print("   nothing to do, return")
        return
    cmd = [f"{Global_settings.ncrename}"]
    for v1, v2 in zip(vlist1,vlist2):
        cmd.append("-v")
        cmd.append(f"{v1},{v2}")
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    cmd.append(file)
    cmd.append(f_tmp)
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

def rename_bulk_vars(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    out_dir = kwargs['outdir']
    vlist_ROMS = ["lwrad_down","uwnd","vwnd","Tair","rain","dust","nhy_flux","nox_flux"]
    vlist = ["msdwlwrf","u10","v10","2t","mtpr","DSTSF","NHx_deposition","NOy_deposition"]
    nc = netCDF4.Dataset(file,'r')
    vlist1 = []
    vlist2 = []
    for vout, vin in zip(vlist_ROMS,vlist):
        if vin in nc.variables and not vout in nc.variables:
            vlist1.append(vin)
            vlist2.append(vout)
    nc.close()
    if len(vlist1) == 0:
        print("   nothing to do, return")
        return
    cmd = [f"{Global_settings.ncrename}"]
    for v1, v2 in zip(vlist1,vlist2):
        cmd.append("-v")
        cmd.append(f"{v1},{v2}")
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    cmd.append(file)
    cmd.append(f_tmp)
    subprocess.run(cmd, check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)
    # Convert unit of Tair, if needed:
    nc = netCDF4.Dataset(file,'a')
    if 'Tair' in nc.variables:
        vobj = nc.variables['Tair']
        vobj.long_name = "2m air temperature"
        vobj.units = 'Celsius'
        tmp = vobj[:]
        vobj[:] = tmp - 273.15
        if verbose:
            print(f'   corrected Tair unit (K --> Celsius) in {file}')
    nc.close()

def check_pco2_file(file: str, **kwargs):
    if not 'pCO2' in file:
        print("   filename does not contain 'pCO2' --> return")
        return
    out_dir = kwargs['outdir']
    roms_setup = kwargs["ROMS_setup"]
    f_final = f"{out_dir}/{roms_setup}_frc_pCO2.nc"
    if os.path.exists(f_final):
        print("   found file: "+f_final)
        return
    # List of pCO2 variable names which are recognized:
    vnames = ['pCO2','pco2','atm_co2','atm_pco2','pco2_air']
    # List of time dimension names which are recognized:
    tnames = ['time','pco2_time','pCO2_time']
    with netCDF4.Dataset(file,'r') as nc_in:
        var_found = False
        for var in vnames:
            if var in nc_in.variables:
                var_found = True
                break
        if not var_found:
            msg = f'could not find atm. PCO2 variable in file: {file}'
            raise ValueError(msg)
        vobj_in = nc_in.variables[var]
        tdim_found = False
        for tdim in tnames:
            if tdim in nc_in.dimensions:
                tdim_found = True
                break
        if tdim_found:
            nt = len(nc_in.dimensions[tdim])
        nx = len(nc_in.dimensions["xi_rho"])
        ny = len(nc_in.dimensions["eta_rho"])
        if not tdim_found:
            msg = f'could not find time dimension in file: {file}'
            raise ValueError(msg)
        # Create final pCO2 frc file: this file contains 2 more time records to
        # cover the whole time period
        with netCDF4.Dataset(f_final,'w') as nc:
            nc.createDimension("pco2_time", nt+2)
            nc.createDimension("eta_rho", ny)
            nc.createDimension("xi_rho", nx)
            vobj_time = nc.createVariable("pco2_time", 'f8', ("pco2_time",))
            vobj = nc.createVariable("pco2_air", 'f4', ("pco2_time", "eta_rho", "xi_rho"))
            vobj.long_name = "Atmospheric pCO2 pressure"
            vobj.units = "muatm"
            # Make sure time values and attributes are correct:
            sources = kwargs['sources']
            group_index = kwargs['group_index']
            group = sources[group_index]
            start_year_run = group["start_year_run"]
            start_year_pco2_data = kwargs['start_year_pco2_data']
            if start_year_run != start_year_run:
                msg = f"start_year_run is {start_year_run}, but must be equal to start_year_pco2_data ({start_year_pco2_data})"
                raise ValueError(msg)
            vobj_time.units = f"days since {start_year_pco2_data}-01-01 00:00"
            vobj_time.calendar = "standard"
            tinc = np.cumsum(np.diff([-15.5, 15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5]))
            tinc_leap = 366.0/365.0 * tinc
            vobj_time[0] = -15.5
            i1 = 1
            i2 = i1+11
            yr = start_year_pco2_data
            while i2 <= nt+1:
                if calendar.isleap(yr):
                    vobj_time[i1:i2+1] = vobj_time[i1-1] + tinc_leap
                else:
                    vobj_time[i1:i2+1] = vobj_time[i1-1] + tinc
                yr += 1
                i1 = i2+1
                i2 = i1+11
                # import pdb
                # pdb.set_trace()
            vobj_time[-1] = vobj_time[-2] + 30.5
            # Write pCO2 data:
            vobj[0,:] = vobj_in[0,:]
            for t in range(1,nt+1):
                vobj[t,:] = vobj_in[t-1,:]
            vobj[nt+1,:] = vobj_in[-1,:]
            # Write global attributes:
            nc.type = "ROMS forcing file"
    # Remove original input file:
    cmd = ["/usr/bin/rm",file]
    subprocess.run(cmd, check=True)

def fill_missing(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
        Extrapolate to land for specififed variables
        :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
        :param file: file which we want to process
        :param data_source_files: list of all data files
        :param flags: any extra info necessary
    """
    fillvars = kwargs.get('fill_missing', [])
    if isinstance(fillvars,bool) and fillvars:
        fillvars = ['SST','sst','swrad','shflux','sustr','svstr','swflux','SSS','dQdSST']
    # Reduce fillvars to existing variables:
    nc = netCDF4.Dataset(file,'r')
    tmp = fillvars.copy()
    for v in tmp:
        if not v in nc.variables:
            fillvars.remove(v)
    nc.close()
    if len(fillvars) > 0:
        if verbose:
            print('fill_missing: fill {}'.format(fillvars))
        vlist = ','.join(fillvars)
        vlist_2 = [v+'_2' for v in fillvars]
        input1 = '-selvar,' + vlist
        temp = cdo.fillmiss2(input=input1+' '+file, options=options)
        outfile = cdo.merge(input="{} {}".format(temp,file), options=options)
        # The merge command generated x_2 variables for x in fillvars, so remove them:
        cdo.delname(','.join(vlist_2), input=outfile, output=file, options=options)

def Drakkar_correction_bulk(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Apply Drakkar correction to a single ERA5 based forcing file
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file we want to apply the Drakkar correction to
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param kwargs: any extra info necessary
    """
    roms_setup = kwargs['ROMS_setup']
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    # Check if "file" contains all the variables affected by the Drakkar correction:
    # if this is not the case, then we don't do it
    nc_frc = netCDF4.Dataset(file,'r')
    if not ("swrad" in nc_frc.variables and "lwrad_down" in nc_frc.variables):
        print(f'   skipped: one or both of swrad and lwrad_down not present in {file}')
        nc_frc.close()
        return
    nc_frc.close()
    year = kwargs["year"]
    month = kwargs["month"]
    import os, sys
    # Folder where the Drakkar correction files are stored:
    drakkar_corr_folder = sources[group_index].get('auxiliary_folder',None)
    if not drakkar_corr_folder:
        drakkar_corr_folder = os.path.dirname(file)
    # Check the time resolution of the forcing:
    tres = sources[group_index].get('time_resolution')
    sys.path.append(os.path.dirname(__file__))
    import DFS_correction_ERA5
    if tres == '1d':
        era_path = f'{Global_settings.era_path_default}/daily'
        # Number of time records to average in input files:
        timavg = 1
        # Number of ROMS forcing time records per day:
        ROMS_frc_tstep_day = 1
        # Number of ERA time records per day:
        era_nr_trecs_day = 1
    elif tres == '1d_1h':
        era_path = f'{Global_settings.era_path_default}/hourly'
        timavg = 24
        ROMS_frc_tstep_day = 1
        era_nr_trecs_day = 24
    elif tres[-1] == 'h':
        era_path = f'{Global_settings.era_path_default}/hourly'
        timavg = int(tres[:-1])
        ROMS_frc_tstep_day = int(24/timavg)
        era_nr_trecs_day = 24
    else:
        raise ValueError(f'time resolution not supported: {tres}')
    # Path to ROMS grid file:
    target_grid = kwargs.get('target_grid', None)
    cdo_options = options
    basedir = os.path.dirname(file)
    #weight_file = f'{basedir}/weights/bil_weight_g0.nc'
    outfile = DFS_correction_ERA5.regrid_dfs_to_romsgrid(target_grid,drakkar_corr_folder,
                                                         cdo_options,ROMS_setup=roms_setup,verbose=verbose)
    corr_file = DFS_correction_ERA5.interpolate_clim_dfs_factors_to_daily(drakkar_corr_folder,outfile,
                                                                          ROMS_setup=roms_setup,verbose=verbose)
    DFS_correction_ERA5.make_drakkar_correction_bulk(file,corr_file,month,ROMS_frc_tstep_day,
                                                verbose=verbose)

def Drakkar_correction(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Apply Drakkar correction to a single ERA5 based forcing file
    :param preprocessor: PreProcessor object, contains a lot of necessary adjustments
    :param file: file we want to apply the Drakkar correction to
    :param data_source_files: list of all files which contain necessary parameters to calculate dQdSST
    :param kwargs: any extra info necessary
    """
    roms_setup = kwargs['ROMS_setup']
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    data_source = sources[group_index]['data_source']
    if data_source != 'ERA5':
        print('   skipped: data source is not ERA5')
        return
    # Check if "file" contains all the variables affected by the Drakkar correction:
    # if this is not the case, then we don't do it
    nc_frc = netCDF4.Dataset(file,'r')
    if not ("swrad" in nc_frc.variables and "shflux" in nc_frc.variables):
        print(f'   skipped: one or both of swrad and shflux not present in {file}')
        nc_frc.close()
        return
    nc_frc.close()
    year = kwargs["year"]
    month = kwargs["month"]
    import os, sys
    # Folder where the Drakkar correction files are stored:
    drakkar_corr_folder = sources[group_index].get('auxiliary_folder',None)
    if not drakkar_corr_folder:
        drakkar_corr_folder = os.path.dirname(file)
    # Check the time resolution of the forcing:
    tres = sources[group_index].get('time_resolution')
    sys.path.append(os.path.dirname(__file__))
    import DFS_correction_ERA5
    if tres == '1d':
        era_path = f'{Global_settings.era_path_default}/daily'
        # Number of time records to average in input files:
        timavg = 1
        # Number of ROMS forcing time records per day:
        ROMS_frc_tstep_day = 1
        # Number of ERA time records per day:
        era_nr_trecs_day = 1
    elif tres == '1d_1h':
        era_path = f'{Global_settings.era_path_default}/hourly'
        timavg = 24
        ROMS_frc_tstep_day = 1
        era_nr_trecs_day = 24
    elif tres[-1] == 'h':
        era_path = f'{Global_settings.era_path_default}/hourly'
        timavg = int(tres[:-1])
        ROMS_frc_tstep_day = int(24/timavg)
        era_nr_trecs_day = 24
    else:
        raise ValueError(f'time resolution not supported: {tres}')
    # Path to ROMS grid file:
    target_grid = kwargs.get('target_grid', None)
    cdo_options = options
    basedir = os.path.dirname(file)
    #weight_file = f'{basedir}/weights/bil_weight_g0.nc'
    outfile = DFS_correction_ERA5.regrid_dfs_to_romsgrid(target_grid,drakkar_corr_folder,
                                                         cdo_options,ROMS_setup=roms_setup,verbose=verbose)
    corr_file = DFS_correction_ERA5.interpolate_clim_dfs_factors_to_daily(drakkar_corr_folder,outfile,
                                                                          ROMS_setup=roms_setup,verbose=verbose)
    rad_file = DFS_correction_ERA5.create_era_frc_radiation(target_grid,basedir,
                                year,month,era_nr_trecs_day,timavg,cdo_options,verbose=verbose)
    DFS_correction_ERA5.make_drakkar_correction(file,corr_file,rad_file,month,ROMS_frc_tstep_day,
                                                verbose=verbose)
    os.system('rm -f '+rad_file)

def river_swflux_correction(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Correct freshwater flux due to river input
    """
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    data_source = sources[group_index]['data_source']
    if data_source != 'ERA5':
        print('   skipped: data source is not ERA5')
        return
    grd_file = kwargs.get('target_grid', None)
    outdir = kwargs["outdir"]
    year = kwargs["year"]
    month = kwargs["month"]
    # Time resolution of ROMS forcing: time_res is in hours
    tres = sources[group_index].get('time_resolution')
    if tres.startswith('1d'):
        time_res = 24
    elif tres.endswith('h'):
        time_res = int(tres[:-1])
    else:
        msg = f"invalid forcing time resolution: {tres}"
        raise ValueError(msg)
    print(f"river_swflux_correction: time_res = {time_res}h")
    # Use the folder for auxiliary files to store the daily river inputs:
    out_dir = sources[group_index].get('auxiliary_folder',None)
    if month != 12:
        # It is not a December:
        print('   skipped: current month is not a December')
        return
    if Global_settings.use_bulk_fluxes:
        lsw_var_ROMS = ["rain","mtpr"]
    else:
        lsw_var_ROMS = ["swflux"]
    import os, sys
    sys.path.append(os.path.dirname(__file__)+"/../../c++/build")
    import romspy_utils
    import calendar
    import numpy as np
    import time
    # Read in river data and distribute input of each river over a certain subregion
    # of the ROMS domain:
    roms_setup = sources[group_index]['ROMS_setup']
    river_input_file = Global_settings.Dai_river_runoff_dir + 'Dai2009_river_discharge_monthly_clim.nc'
    roms_frc = romspy_utils.frc.ROMS_frc(roms_setup, grd_file, out_dir, True)
    t1 = time.time()
    river_input_romsgrid = roms_frc.make_river_freshwater(river_input_file, out_dir, time_res, "gaussian")
    t2 = time.time()
    print(f"time for ROMS_forcing::make_river_freshwater: {t2-t1:.2f} s")
    sys.stdout.flush()
    #outfile = romspy.adjustments.river_runoff.make_river_freshwater(grd_file,roms_setup,out_dir, verbose=verbose)
    # Determine all forcing files of the current year:
    flist = []
    for m in range(1,13):
        fname = f"{outdir}/{roms_setup}_{year}_m{m:02}.nc"
        if not os.path.exists(fname):
            msg = f"file not found: {fname}"
            raise ValueError(msg)
        flist.append(fname)
    # Read river freshwater input for a leap year:
    print(f"add river freshwater input to ROMS forcing using {river_input_romsgrid}")
    nc_river = netCDF4.Dataset(river_input_romsgrid,'r')
    river_swflux = nc_river.variables["swflux"]
    #if calendar.isleap(year):
    #    swflux = np.concatenate((swflux[:59,:],[0.5*(swflux[58,:]+swflux[59,:])], swflux[59:,:]))
    #nc.close()
    # Add river freshwater input to forcing files of this year:
    t1 = 0
    t2 = 0
    fidx = 1
    # Number of time records per day:
    trecs_per_day = int(24.0 / time_res)
    for f in flist:
        print(f"   File = {f}")
        sys.stdout.flush()
        nc = netCDF4.Dataset(f,'a')
        #import pdb
        #pdb.set_trace()
        if fidx==3 and not calendar.isleap(year):
            # Skip February 29:
            t1 = t2 + trecs_per_day
        else:
            t1 = t2
        t2 = t1 + len(nc.dimensions['time'])
        # Check which variable we need to modify:
        sw_var_ROMS_present = False
        for var in lsw_var_ROMS:
            if var in nc.variables:
                sw_var_ROMS = var
                sw_var_ROMS_present = True
        if not sw_var_ROMS_present:
            print(f'      skipped: none of {lsw_var_ROMS} present in file {f}')
            nc.close()
            fidx += 1
            continue
        print(f'      modify variable {sw_var_ROMS}')
        vobj = nc.variables[sw_var_ROMS]
        if verbose:
            print(f'   river swflux[{t1}:{t2},:] used')
            sys.stdout.flush()
        tmp = vobj[:]
        vobj[:] = tmp + river_swflux[t1:t2,:]
        nc.close()
        fidx += 1
    nc_river.close()
    if verbose:
        print('river runoff correction done')
        sys.stdout.flush()

def river_npload(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    """
    Add N and P river input variables
    """
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    group = sources[group_index]
    swflux_file = group.get('riv_NP_swflux_file',"")
    #data_source = sources[group_index]['data_source']
    grd_file = kwargs.get('target_grid', None)
    outdir = kwargs["outdir"]
    import sys
    sys.path.append(os.path.dirname(__file__))
    import river_NP_input_preproc
    # Path to Netcdf file containing the data of the 2 csv files:
    river_NPinput_file = f"{outdir}/river_NPload_from_csv.nc"
    if len(swflux_file) == 0:
        # No seasonal cycle will be imposed on the river nutrient
        # input:
        print("   no swflux file provided --> no swflux data will be used for "\
            "seasonal cycle of river N and P input")
        swflux_monthly_file = ""
    else:
        swflux_monthly_file = f"{outdir}/swflux_monthly_{swflux_year}.nc"
        if not os.path.exists(swflux_monthly_file):
            # Compute monthly means of swflux from transient forcing file:
            roms_setup = sources[group_index]['ROMS_setup'].lower()
            infile = river_NPinput_file
            if not os.path.exists(infile):
                print("   skipped: no data found for creating monthly swflux file")
                return
            print("   create monthly swflux file")
            swflux_tmp = f"{outdir}/swflux_tmp.nc"
            cmd = [Global_settings.cdo,"selvar,swflux",infile,swflux_tmp]
            subprocess.run(cmd, check=True)
            cmd = [Global_settings.cdo,"monmean",swflux_tmp,swflux_monthly_file]
            subprocess.run(cmd, check=True)
            subprocess.run(["/usr/bin/rm",swflux_tmp], check=True)
            nc = netCDF4.Dataset(swflux_monthly_file)
            nt_swflux = len(nc.dimensions["swf_time"])
            nc.close()
            if nt_swflux == 14:
                # We (hopefully) have additional time records at the beginning
                # and the end, which do not belong to swflux_year, so we remove
                # them:
                cmd = [Global_settings.ncks,"-d","swf_time,1,12",swflux_monthly_file,
                    swflux_tmp]
                subprocess.run(cmd, check=True)
                cmd = ["/usr/bin/mv",swflux_tmp,swflux_monthly_file]
                subprocess.run(cmd, check=True)
            elif nt_swflux != 12:
                msg = f"found {nt_swflux} time records in file {swflux_monthly_file}"
                raise ValueError(msg)
    if os.path.exists(river_NPinput_file):
        print(f"   found file: {river_NPinput_file}")
    else:
        river_NP_input_preproc.create_NPload_ncfiles(Global_settings.river_Ninput_csv,
                Global_settings.river_Pinput_csv, river_NPinput_file)
    sys.path.append(os.path.dirname(__file__)+"/../../c++/build")
    import romspy_utils
    import calendar
    import numpy as np
    import time
    # Read in river data and distribute input of each river over a certain subregion
    # of the ROMS domain:
    roms_setup = sources[group_index]['ROMS_setup']
    roms_frc = romspy_utils.frc.ROMS_frc(roms_setup, grd_file, outdir, True)
    t1 = time.time()
    _ = roms_frc.make_river_NPinput(river_NPinput_file, outdir, "gaussian",
        Global_settings.river_Ninput_csv, Global_settings.river_Pinput_csv,
        swflux_monthly_file)
    t2 = time.time()
    print(f"time for ROMS_forcing::make_river_NPinput: {t2-t1:.2f} s")
    sys.stdout.flush()

def seaice_correction(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    do_seaice_correction = kwargs['do_seaice_correction']
    if not do_seaice_correction:
        print('   skipped: flag "do_seaice_correction" set to False')
        return
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    seaice_indir = kwargs['seaice_indir']
    data_source = sources[group_index]['data_source']
    if data_source != 'ERA5':
        print('   skipped: data source is not ERA5')
        return
    aux_dir = sources[group_index].get('auxiliary_folder',None)
    grd_file = kwargs.get('target_grid', None)
    out_dir = kwargs['outdir']
    year = kwargs["year"]
    month = kwargs["month"]
    if month != 12:
        # It is not a December:
        print('   skipped: current month is not a December')
        return
    # Time resolution of ROMS forcing: time_res is in hours
    tres = sources[group_index].get('time_resolution')
    if tres.startswith('1d'):
        time_res = 24
    elif tres.endswith('h'):
        time_res = int(tres[:-1])
    else:
        msg = f"invalid forcing time resolution: {tres}"
        raise ValueError(msg)
    sys.stdout.flush()
    # Number of forcing time records per day:
    trecs_per_day = int(24.0 / time_res)
    day_per_trec = time_res / 24.0
    import os
    import numpy as np
    roms_setup = sources[group_index]['ROMS_setup'].lower()
    # Get path to daily sea ice data file:
    seaicefile_default = f'{aux_dir}/{roms_setup}_seaice_frc.nc'
    seaicefile = kwargs.get('seaicefile', seaicefile_default)
    # Get path to daily snow ice data file:
    snowicefile_default = f'{aux_dir}/{roms_setup}_snowice_frc.nc'
    snowicefile = kwargs.get('snowicefile', snowicefile_default)
    if os.path.exists(seaicefile) and os.path.exists(snowicefile):
        print(f"   seaice_correction: sea ice file = {seaicefile}")
        print(f"   seaice_correction: snow ice file = {snowicefile}")
    else:
        print(f'   seaice and/or snowice file not provided --> try to create them')
        # Check if we are supposed to do the seaice correction now:
        seaice_yr = kwargs['seaice_corr_after_year']
        if not seaice_yr is None and year < seaice_yr:
            print(f'   skipped: needs to be done after year {seaice_yr}')
        return
        # Check if seaice reference file exists:
        ref_file = kwargs['seaice_ref_file']
        if not os.path.exists(ref_file):
            msg = f"seaice ref file not found: {ref_file}"
            raise ValueError(msg)
        # Create seaice and snowice files:
        import seaice_preproc
        seaicefile, snowicefile = \
            seaice_preproc.run_seaice_forcing_pipeline(grd_file,roms_setup,ref_file,seaice_indir,aux_dir)
    print(f"   seaice_correction: time_res = {time_res}h")
    # Determine all forcing files of the current year:
    flist = []
    for m in range(1,13):
        fname = f"{out_dir}/{roms_setup}_{year}_m{m:02}.nc"
        if not os.path.exists(fname):
            msg = f"file not found: {fname}"
            raise ValueError(msg)
        flist.append(fname)
    sys.path.append(os.path.dirname(__file__)+"/../../c++/build")
    import romspy_utils
    import time
    roms_frc = romspy_utils.frc.ROMS_frc(roms_setup, grd_file, out_dir, True)
    t1 = time.time()
    roms_frc.make_seaice_correction(flist, year, seaicefile, snowicefile, time_res, True)
    t2 = time.time()
    print(f"time for ROMS_forcing::make_seaice_correction: {t2-t1:.2f} s")

def spec_humidity_IFS(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    print("   in spec_humidity_IFS")
    nc_out = netCDF4.Dataset(file,'a')
    vobj = nc_out.createVariable('Qair', 'f4', ('time','eta_rho','xi_rho'))
    vobj.long_name = "Relative humidity of air at 2m"
    vobj.units = 'fraction'
    # Compute specific humidity:
    # Gas constants for dry air and water vapor (according to IFS Doc. p. 192):
    R_d = 287.0597  # J kg-1 K-1
    R_v = 461.5250  # J kg-1 K-1
    # Constants used in IFS eq. 7.5 (for saturation over water, see IFS Doc. p. 95):
    a1 = 611.21  # Pa
    a3 = 17.502  # has no unit
    a4 = 32.19   # K
    T0 = 273.16  # K
    nt = len(nc_out.dimensions['time'])
    for t in range(nt):
        T = nc_out.variables['d2m'][t,:] # K
        p = nc_out.variables['sp'][t,:]  # Pa
        # Saturation vapor pressure (IFS, eq. 7.5):
        e_sat = a1 * np.exp(a3*(T-T0)/(T-a4))
        # And finally the specific humidity (IFS, eq. 7.4):
        q = R_d/R_v*e_sat/(p-(1-R_d/R_v)*e_sat)
        vobj[t,:] = q
    nc_out.close()

def remove_unneeded_bulk_vars(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
    print('   remove unneeded forcing variables')
    out_dir = kwargs['outdir']
    f_tmp = f"{out_dir}/{str(uuid.uuid4())}"
    not_needed = ['d2m','sp','mtpr','str','ssr','sshf','slhf','u10','v10']
    varf = ','.join(not_needed)
    subprocess.run([Global_settings.ncks,"-x","-v",varf,file,f_tmp], check=True)
    subprocess.run(["/usr/bin/mv",f_tmp,file], check=True)

def rotate_winds(file: str, data_source_files: dict, cdo, options, verbose, **kwargs):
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
    with netCDF4.Dataset(file, mode='a') as _in:
        u10_obj, v10_obj = _in.variables["u10"], _in.variables["v10"]
        dims = list(u10_obj.dimensions)
        u_fillval = u10_obj._FillValue
        v_fillval = v10_obj._FillValue
        new_u: netCDF4.Variable = _in.createVariable("uwnd", 'f', tuple(dims),
                                    fill_value=u_fillval)
        new_v: netCDF4.Variable = _in.createVariable("vwnd", 'f', tuple(dims),
                                    fill_value=v_fillval)
        new_atts = {}
        for x in u10_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = u10_obj.getncattr(x)
        new_atts['remark'] = 'rotated to ROMS grid'
        new_u.setncatts(new_atts)
        new_atts = {}
        for x in v10_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = v10_obj.getncattr(x)
        new_atts['remark'] = 'rotated to ROMS grid'
        new_v.setncatts(new_atts)
        nt = len(_in.dimensions['time'])
        for t in range(nt):
            u_contents, v_contents = u10_obj[t], v10_obj[t]
            # Rotate u and v components on rho grid:
            u_turned = u_contents * cosa + v_contents * sina
            v_turned = v_contents * cosa - u_contents * sina
            new_u[t] = u_turned
            new_v[t] = v_turned

def wstress_adjustment(file, cdo, options, verbose, **kwargs):
    """
    Rotate wind stress to ROMS grid and convert unit N m-2 s --> N m-2
    """
    print('   rotate wind stress to ROMS grid and convert unit to N/m^2')
    # Read variable "angle" from ROMS grid file:
    roms_grdfile = kwargs['target_grid']
    scale = kwargs['wind_stress_scale']
    with netCDF4.Dataset(roms_grdfile, mode='r') as target:
        angle = target.variables["angle"]
        if angle.units == "degrees":
            angle = np.deg2rad(angle[:])
        else:
            angle = angle[:]
    cosa = np.cos(angle)
    sina = np.sin(angle)
    u_dims = ["time","eta_u","xi_u"]
    v_dims = ["time","eta_v","xi_v"]
    with netCDF4.Dataset(file, mode='a') as nc:
        if "sustr" in nc.variables:
            print('   sustr already present -> return')
            return
        if "svstr" in nc.variables:
            print('   svstr already present -> return')
            return
        if not "xi_u" in nc.dimensions:
            nx_u = len(nc.dimensions["xi_rho"]) - 1
            nc.createDimension("xi_u",nx_u)
        if not "xi_v" in nc.dimensions:
            nx_v = len(nc.dimensions["xi_rho"])
            nc.createDimension("xi_v",nx_v)
        if not "eta_u" in nc.dimensions:
            ny_u = len(nc.dimensions["eta_rho"])
            nc.createDimension("eta_u",ny_u)
        if not "eta_v" in nc.dimensions:
            ny_v = len(nc.dimensions["eta_rho"]) - 1
            nc.createDimension("eta_v",ny_v)
        u_obj, v_obj = nc.variables["ewss"], nc.variables["nsss"]
        u_fillval = u_obj._FillValue
        v_fillval = v_obj._FillValue
        new_u: netCDF4.Variable = nc.createVariable("sustr", 'f', tuple(u_dims),
                                    fill_value=u_fillval)
        new_v: netCDF4.Variable = nc.createVariable("svstr", 'f', tuple(v_dims),
                                    fill_value=v_fillval)
        new_atts = {}
        for x in u_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = u_obj.getncattr(x)
        new_atts['long_name'] = 'surface u-momentum stress'
        new_atts['units'] = 'Newton m-2'
        new_atts['remark'] = 'rotated to ROMS grid'
        new_u.setncatts(new_atts)
        new_atts = {}
        for x in v_obj.ncattrs():
            if x == '_FillValue':
                # Fill value needs to be set when the variable is created:
                continue
            new_atts[x] = v_obj.getncattr(x)
        new_atts['long_name'] = 'surface v-momentum stress'
        new_atts['units'] = 'Newton m-2'
        new_atts['remark'] = 'rotated to ROMS grid'
        new_v.setncatts(new_atts)
        nt = len(nc.dimensions['time'])
        for t in range(nt):
            u_contents, v_contents = u_obj[t], v_obj[t]
            # Rotate u and v components on rho grid:
            u_turned = u_contents * cosa + v_contents * sina
            v_turned = v_contents * cosa - u_contents * sina
            u_contents2 = 0.5 * (u_turned[:, 1:] + u_turned[:, :-1])
            v_contents2 = 0.5 * (v_turned[1:, :] + v_turned[:-1, :])
            # Convert unit and write data:
            new_u[t,:] = scale * u_contents2
            new_v[t,:] = scale * v_contents2

def create_n2o(file, cdo, options, verbose, **kwargs):
    import pandas as pd
    import xarray as xr
    import matplotlib.pyplot as plt
    import urllib.request
    sources = kwargs['sources']
    group_index = kwargs['group_index']
    group = sources[group_index]
    year = kwargs["year"]
    n2o_frc_yr2 = group['end_year']
    if year != n2o_frc_yr2:
        print("   skipped: N2O forcing file(s) will be created during the final frc year")
        return
    roms_setup = kwargs["ROMS_setup"]
    roms_grdfile = kwargs['target_grid']
    outdir = kwargs['outdir']
    fn_txt = f"{outdir}/GML_global_N2O.txt"
    fn_csv = f"{outdir}/GML_global_N2O.csv"
    fn_plot = f"{outdir}/N2O_atm_forcing_timeseries.png"
    WRITE_SPINUP = Global_settings.n2o_write_spinup_file
    WRITE_HINDCAST = True
    HINDCAST_YEARS = (1979, n2o_frc_yr2)
    SPINUP_YEARS = (1959, 1978)

    SEASON_WINDOW = ('1978-09', '1979-08') # 12 months whose seasonal cycle is repeated in the spinup
    FIT_WINDOW = ('1978-01', '2023-12')    # quadratic fit of the global mean
    TREND_ORIGIN = '1979-12'               # spinup trend term is A*s**2 + B*s, s = months since this date

    f_n2o_spinup = outdir + f'/{roms_setup}_xN2O_forcing_{SPINUP_YEARS[0]}_{SPINUP_YEARS[1]}.nc'
    f_n2o_hind = outdir + f'/{roms_setup}_xN2O_forcing_{HINDCAST_YEARS[0]}_{HINDCAST_YEARS[1]}.nc'
    if WRITE_SPINUP and os.path.exists(f_n2o_spinup):
        print(f"   found spinup file: "+f_n2o_spinup)
        print(f"   spinup file will NOT be written")
        WRITE_SPINUP = False
    if WRITE_HINDCAST and os.path.exists(f_n2o_hind):
        print(f"   found hindcast file: "+f_n2o_hind)
        print(f"   hindcast file will NOT be written")
        WRITE_HINDCAST = False
    # Return in case no N2O file is to be written:
    if not WRITE_HINDCAST and not WRITE_SPINUP:
        print(f"   no N2O file to be written --> return")
        return
    print(f"   get N2o data from {Global_settings.N2O_URL}")
    urllib.request.urlretrieve(Global_settings.N2O_URL, fn_txt)
    #---- Read NOAA atmospheric N2O txt, save data as csv
    df = pd.read_csv(fn_txt, comment='#', sep=r'\s+', na_values='nan', dtype={'GML_N2O_Programs': str})
    df.index = pd.to_datetime(dict(year=df.GML_N2O_YYYY, month=df.GML_N2O_MM, day=1))
    df.to_csv(fn_csv, sep=';', na_rep='nan', index=False)
    nh = df.GML_NH_N2O
    gl = df.GML_Global_N2O
    print(f'   NOAA record: {df.index[0]:%Y-%m} - {df.index[-1]:%Y-%m}')
    print(f'   last NH value {nh.last_valid_index():%Y-%m}')
    print(f'   last Global value {gl.last_valid_index():%Y-%m}')

    #---- Quadratic fit to atmospheric N2O
    ts = pd.Timestamp
    mi = lambda idx, origin: np.asarray((idx.year - origin.year) * 12 + idx.month - origin.month)   # months since o
    gl_fit = gl[FIT_WINDOW[0]:FIT_WINDOW[1]].dropna()
    A, B, _ = np.polyfit(mi(gl_fit.index, ts(FIT_WINDOW[0])), gl_fit.values, 2)
    print(f'   quadratic fit: A={A:.4e}, B={B:.5f}')

    #---- Monthly axes, including one extra month at each end
    hind_m = pd.date_range(f'{HINDCAST_YEARS[0]-1}-12-01', f'{HINDCAST_YEARS[1]+1}-01-01', freq='MS')
    spin_m = pd.date_range(f'{SPINUP_YEARS[0]-1}-12-01', f'{SPINUP_YEARS[1]+1}-01-01', freq='MS')

    season = gl[SEASON_WINDOW[0]:SEASON_WINDOW[1]]
    assert len(season) == 12 and season.notna().all()
    s = mi(spin_m, ts(TREND_ORIGIN))
    spin = pd.Series(season.set_axis(season.index.month).reindex(spin_m.month).to_numpy() + A * s**2 + B * s, index=spin_m)
    hind = gl.reindex(hind_m)

    #---- Plot timeseries to check the quadratic fit and extrapolation to spinup years
    fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    for ser, kw in [(gl, dict(c='0.6', label='NOAA global')), 
                    (nh, dict(c='k', lw=.8, label='NOAA NH')),
                    (spin, dict(c='tab:red', label='spinup forcing')), 
                    (hind, dict(c='tab:blue', ls='--', label='hindcast forcing'))]:
        ax.plot(ser.index, ser.values, **kw)
        ax.legend()
    ax.set_ylabel(r'atmospheric N$_2$O [ppb]')
    fig.tight_layout()
    print("   save file: "+fn_plot)
    fig.savefig(fn_plot, dpi=200)

    #---- Write spinup and hindcast NetCDF
    mask = xr.where(xr.open_dataset(roms_grdfile).mask_rho == 0, np.nan, 1.0).reset_coords(drop=True).load()

    def write_nc(path, months, values, ref):
        t = months + pd.Timedelta(days=15.5)                          # mid-month
        t = t.where(months.month != 2, t - pd.Timedelta(days=1))      # February one day earlier
        days = np.asarray((t - ts(ref)) / pd.Timedelta(days=1))
        tc = xr.Variable('pn2o_time', days, dict(units=f'days since {ref} 00:00', long_name='N2O time',
                                                 calendar='standard', axis='T'))
        da = xr.DataArray(np.asarray(values), dims='pn2o_time', coords={'pn2o_time': tc}).chunk(pn2o_time=12)
        out = (da * mask).rename('n2o_air')
        out.attrs = dict(units='ppb', long_name='atmospheric N2O concentration')
        out.to_dataset().to_netcdf(path, encoding={v: {'_FillValue': None} for v in ('n2o_air', 'pn2o_time')})

    if WRITE_SPINUP and not os.path.exists(f_n2o_spinup):
        ref = f'{SPINUP_YEARS[0]}-01-01'
        print("   save file: "+f_n2o_spinup)
        write_nc(f_n2o_spinup, spin_m, spin, ref)
    if WRITE_HINDCAST and not os.path.exists(f_n2o_hind):
        ref = f'{HINDCAST_YEARS[0]}-01-01'
        print("   save file: "+f_n2o_hind)
        write_nc(f_n2o_hind, hind_m, hind, ref)



forcing_adjustments = [
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': swrad_adjustment
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': check_sst_unit
    },
    #{
    #    'out_var_names': set(), 'in_var_names': set(), 'func': fill_missing
    #},
    # {
    #     'out_var_names': set(), 'in_var_names': set(), 'func': era5_extrapolate_adjustment
    # },
    # {
    #     'out_var_names': set(), 'in_var_names': set(), 'func': coads05_time_axes_adjustment
    # },
]

if Global_settings.use_bulk_fluxes:
    forcing_adjustments += [
        {
            'out_var_names': set(), 'in_var_names': {'d2m', 'sp'},
            'func': spec_humidity_IFS
        },
        # {
        #     'out_var_names': {'rain'}, 'in_var_names': {'mtpr'},
        #     'func': rain_adjustment
        # },
        {
            'out_var_names': set(), 'in_var_names': set(), 
            'func': swflux_adjustment_bulk
        },
        {
            'out_var_names': set(), 'in_var_names': {'u10', 'v10'},
            'func': rotate_winds
        },
        {
            'out_var_names': set(), 'in_var_names': set(),
            'func': rename_bulk_vars
        },
        {
            'out_var_names': set(), 'in_var_names': set(),
            'func': Drakkar_correction_bulk
        },
        {
            'out_var_names': set(), 'in_var_names': {'d2m','sp','mtpr'},
            'func': remove_unneeded_bulk_vars
        },
    ]
else:
    forcing_adjustments += [
        {
            'out_var_names': set(), 'in_var_names': set(),
            'func': shflux_adjustment
        },
        {
            'out_var_names': set(), 'in_var_names': set(), 'func': swflux_adjustment
        },
        {
            'out_var_names': set(), 'in_var_names': set(), 'func': wstress_adjustment
        },
        {
            'out_var_names': set(), 'in_var_names': set(),
            'func': rename_flux_vars
        },
        {
            'out_var_names': set(), 'in_var_names': set(), 'func': Drakkar_correction
        },
        {
            'out_var_names': set(), 'in_var_names': set(), 'func': seaice_correction
        },
    ]
# The final adjustment needs to be the era5_time_axes_adjustment:
forcing_adjustments += [
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': river_swflux_correction
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': add_data_source
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': create_n2o
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': era5_time_axes_adjustment
    },
]

# Adjustments to be done on climatological forcings only:
forcing_adjustments_clim = [
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': dust_adjustment
    },
    {
        'out_var_names': set(), 'in_var_names': set(),
        'func': dqdsst_adjustment
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': river_npload
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': add_data_source
    },
    {
        'out_var_names': set(), 'in_var_names': set(), 
        'func': monthly_time_axes_adjustment
    },
]

# Adjustments to be done on atm. pCO2 forcing files only:
forcing_adjustments_pco2 = [
    {
        'out_var_names': set(), 'in_var_names': set(), 'func': check_pco2_file
    },
]
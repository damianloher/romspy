import cdo
import netCDF4
import os
import numpy as np
import glob
from itertools import count
import sys
import time

from romspy.interpolation.interpolator import ShiftPairCollection
from romspy.verification import test_cdo, has_vertical, verify_sources
from .grid_routines import scrip_grid_from_nc
from .interpolation.vertical import sigma_stretch_sc, sigma_stretch_cs, get_z_levels
from .interpolation import Interpolator
from romspy import Global_settings
import subprocess

"""
Author: Nicolas Munnich
License: GNU GPL2+
"""

# Class for creating forcing files:
class PreProcessorFrc:
    def __init__(self, ROMSsetup: str, outdir: str, target_grid: str, sources: list, **kwargs):
        """
        Contains universal methods

        :param ROMSsetup: name of ROMS setup, e.g. 'Pactcs30'
        :param outdir: folder where output files are to be stored
        :param target_grid: ROMS grid file
        :param sources: Information about which variables should be taken from which files using
                which interpolation method onto which type of grid_routines and whether to interpolate them vertically
        :param scrip_grid: Scrip file on rho grid_routines to interpolate with. Will be created if not provided
        :param verbose: whether text should be printed as the program is running
        Can have any of the following optional arguments:
            theta_s - S-coordinate surface control parameter - default 7.0
            theta_b - S-coordinate bottom control parameter - default 0.0
            layers - Number of S-coordinate layers - default 32
            hc - S-coordinate critical depth - default 150
            tcline - S-coordinate surface/bottom layer width - default 150
            sigma_type - default 3
            zeta_source - dict with keys 'name' 'file'. Sets zeta to the first timestep of 'name' in 'file'.
            file_type - output filetype -  default nc4c
            processes - number of processes cdo should use - default 8
            scrip_grid - SCRIP version of target_grid - optional, will be created if not passed
            verbose - level of verbosity - default 1
            time_underscored - whether 'time' variables should be replaced with '#_time' - default False
            keep_weights - whether to keep calculated weights - default False
            keep_z_clim - whether to keep zclim - default False
            use_ROMS_grdfile - whether the ROMS grid file is to be used instead of a SCRIP format grid file - default False
        """
        print()
        print('\033[1;32m===================\033[0m')
        print('\033[1;32mAtmospheric forcing\033[0m')
        print('\033[1;32m===================\033[0m')
        print()
        sys.stdout.flush()
        # Level of verbosity:
        verbose = kwargs.get('verbose', 1)
        # cdo
        cdo_debug = (verbose>2)
        self.cdo = cdo.Cdo(debug=cdo_debug)
        test_cdo(self.cdo)
        # Sources
        #verify_sources(sources, kwargs.get('verbose', False))
        self.sources, self.target_grid = sources, target_grid

        # Check if start_year and start_year_run are equal:
        for gr in sources:
            if not 'start_year' in gr or not 'start_year_run' in gr:
                continue
            if gr['start_year'] < gr['start_year_run']:
                msg = f"start_year set to {gr['start_year']}, but must be >= {gr['start_year_run']}"
                raise ValueError(msg)

        # Vertical interpolation information
        # Replace anything not passed in with default values
        self.has_vertical = has_vertical(self.sources)
        self.theta_s, self.theta_b, self.layers, self.hc, self.tcline, self.sigma_type = (
            kwargs.get('theta_s', 7.0), kwargs.get('theta_b', 0.0),
            kwargs.get("layers", 32), kwargs.get("hc", 150),
            kwargs.get('tcline', 150), kwargs.get("sigma_type", 3)
        )
        self.sc = sigma_stretch_sc(self.layers, True)
        self.cs = sigma_stretch_cs(self.theta_s, self.theta_b, self.sc, self.sigma_type)

        # Get z_levels
        with netCDF4.Dataset(target_grid, mode='r') as my_grid:
            self.h = my_grid.variables['h'][:]
        self.zeta = self.get_zeta(kwargs['zeta_source']) if 'zeta_source' in kwargs else np.zeros_like(self.h)
        self.z_level_rho, self.z_level_u, self.z_level_v = get_z_levels(self.h, self.sc, self.cs, self.hc,
                                                                        self.zeta)

        self.do_seaice_correction = kwargs.get("do_seaice_correction",True)
        self.seaice_file = kwargs.get("seaice_file", "")
        self.snowice_file = kwargs.get("snowice_file", "")
        self.seaice_indir = kwargs.get("seaice_indir", "")
        # If both the seaice and the snowice file are given (and exist) then the following
        # two arguments are not needed:
        self.seaice_ref_file = kwargs.get("seaice_ref_file", "")
        # When (after which year) to do the seaice correction: the seaice correction can only
        # be done when seaice_ref_file exists. If seaice_ref_file is a file which is created
        # during the call to the "make" method of this PreProcessorFrc instance, then the seaice
        # correction can only be done after seaice_ref_file has been created. The following
        # parameter may then be needed to defer the seaice correction until seaice_ref_file
        # exists. Set to None if the ref file exists already.
        self.seaice_corr_after_year = None

        # CDO options
        self.file_type, self.processes = kwargs.get('file_type', 'nc4c'), kwargs.get('processes', 8)
        # Other Options
        # ERA land-sea mask file:
        self.lsm_file = kwargs.get('lsm_file', "")
        self.lsm_var = kwargs.get('lsm_var', "")
        # Limit for considering cells of ERA grid as land: cells with a land fraction above
        # this limit will be considered as land
        self.lsm_limit = kwargs.get('lsm_limit', 0.0)
        self.verbose, self.time_underscored, self.keep_weights, self.keep_z_clim = (
            kwargs.get('verbose', 1), kwargs.get('time_underscored', False),
            kwargs.get('keep_weights', False), kwargs.get('keep_z_clim', False)
        )
        self._adjustments = None
        self.ROMS_setup = ROMSsetup
        self.outdir = outdir
        # Make sure output filder exists:
        os.makedirs(outdir, exist_ok=True)
        self.outfile = f'{outdir}/{ROMSsetup}_frc.nc'
        self.use_ROMS_grdfile = kwargs.get('use_ROMS_grdfile', False)
        # Fill in missing values after horizontal interplolation:
        self.fillmiss_after_hor = kwargs.get('fillmiss_after_hor', False)
        # Boolean or list of variables for which to extrapolate to land at the end:
        self.fill_missing = kwargs.get('fill_missing', True)
        # Interpolator
        self.scrip_grid = kwargs.get('scrip_grid', scrip_grid_from_nc(target_grid,outdir))
        self.shift_pairs = ShiftPairCollection()

        self.river_Ninput_csv = kwargs.get('river_Ninput_csv', '')
        self.river_Pinput_csv = kwargs.get('river_Pinput_csv', '')

        self.start_year_pco2_data = None

        # Supported data sources:
        self.supported_dsources = ['ERA5', 'COADS05', 'CESM', 'pCO2']

        self.vars_in_file = {}
        self.data_source_files = {}

        if self.verbose > 0:
            print("Finished PreProcessorFrc setup")

    @property
    def options(self):
        return " -b F32 -f " + self.file_type + " -P " + str(self.processes)

    @property
    def adjustments(self):
        return self._adjustments

    @adjustments.setter
    def adjustments(self, value: list):
        if not isinstance(value, list):
            print("ERROR: Your adjustments are in an incorrect format. Adjustments must be a list of dictionaries!")
            return
        for adj in value:
            if not isinstance(adj, dict):
                print("ERROR: Your adjustments are in an incorrect format. Adjustments must be a list of dictionaries!")
                print(adj)
                return
            if not isinstance(adj.get('in_var_names'), set):
                print("ERROR: An adjustment has an incorrect 'in_var_name' key. "
                      "All dicts must have the key 'in_var_names' pointing to a set of input variable strings")
                print(adj)
                return
            if not isinstance(adj.get('out_var_names'), set):
                print("ERROR: An adjustment has an incorrect 'out_var_name' key. "
                      "All dicts must have the key 'out_var_names' pointing to a set of output variable strings")
                print(adj)
                return
            if adj.get('func') is None:
                print("ERROR: All dicts must have the key 'func' pointing to a function!")
                print(adj)
                return
        self._adjustments = value

    def make(self):
        if self.adjustments is None:
            print("Please set your adjustments first!")
            return

        print("PreProcessorFrc --> make called")
        sys.stdout.flush()
        # dict of all variables produced
        #all_vars_out = {var['out'] for sublist in [x['variables'] for x in self.sources] for var in sublist}
        # Dictionary giving the list of input Netcdf variables for each output variable:
        all_vars_in = {}
        for x in self.sources:
            for v in x['variables']:
                if v['out'] in all_vars_in:
                    msg = f"multiple input variable specs found for {v['out']}"
                    raise ValueError(msg)
                if isinstance(v['in'], list):
                    all_vars_in[v['out']] = v['in']
                elif isinstance(v['in'], str):
                    all_vars_in[v['out']] = [v['in']]
                else:
                    msg = f"incorrect input variable spec found for {v['out']}"
                    raise ValueError(msg)
        # Set of all data sources that have been used in this run of "make":
        data_sources = set()
        for group, group_index in zip(self.sources, count()):
            # if "var_group" in group:
            #     print("var group = "+group["var_group"])
            # elif "data_source" in group:
            #     print("data source = "+group["data_source"])
            #else:
            #    msg = "group found without neither 'var_group' nor 'data_source' att"
            #    raise ValueError(msg)
            if not 'data_source' in group:
                group['data_source'] = None
            # Figure out which data files we need to use:
            if group['data_source'] == 'ERA5':
                # If data_source is present as a key in the goup, then key 'files' is not
                # taken into account in case it is there.
                if not group['data_source'] in self.supported_dsources:
                    msg = 'unsopported data source: {}\n'.format(group['data_source'])
                    msg += 'Suported data source(s): {}'.format(self.supported_dsources)
                    raise ValueError(msg)
                # Check start/end year and time resolution to figure out which files to use
                # and over how many time records in the input files we need to average:
                # if group['time_resolution'] == '1d':
                #     dfolder = group['base_folder'] + '/daily'
                #     timavg = 1
                # elif group['time_resolution'] == '1d_1h':
                if group['time_resolution'] == '1d_1h':
                    dfolder = group['base_folder'] + '/hourly'
                    timavg = 24
                elif group['time_resolution'][-1] == 'h':
                    dfolder = group['base_folder'] + '/hourly'
                    timavg = int(group['time_resolution'][:-1])
                    # timavg must divide 24:
                    if 24%timavg != 0:
                        msg = 'time resolution not supported: {}h\n'.format(timavg)
                        msg += '{} does not divide 24'.format(timavg)
                        raise ValueError(msg)
                else:
                    msg = 'time resolution not supported: {}\n'.format(group['time_resolution'])
                    msg += 'supported time resolutions: 1d_1h, [n]h (where n divides 24)'
                    raise ValueError(msg)
                era_vnames = {}
                for x in group['variables']:
                    era_vnames[x['out']] = x['in']
                yr1 = group['start_year']
                yr2 = group['end_year']
                flist = {}
                # Check if all the necessary ERA data files are available. Also,
                # set up self.vars_in_file, which for each ERA data file gives
                # a list of variables we need to process.
                all_vars_out = {var['out'] for sublist in [group['variables']] for var in sublist}
                for var in all_vars_out:
                    #print("var = "+var)
                    flist[var] = {}
                    for yr in range(yr1,yr2+1):
                        flist[var][yr] = {}
                        for m in range(1,13):
                            flist[var][yr][m] = []
                            fname_found = False
                            if var in Global_settings.era_paths:
                                # Variable specific file name:
                                fname = f"{Global_settings.era_paths[var]}/{yr}/{era_vnames[var]}_1hr_era5_{yr}{m:02}.nc"
                            else:
                                # Check default ERA file in UP dataset folder:
                                fname = '{0}/{1}/ERA5_{1}_{2:02}.nc'.format(dfolder,yr,m)
                            if os.path.exists(fname):
                                fname_found = True
                                if not fname in flist[var][yr][m]:
                                    flist[var][yr][m].append(fname)
                                nc_varname = era_vnames[var]
                                if fname in self.vars_in_file:
                                    if isinstance(nc_varname,str):
                                        self.vars_in_file[fname].add(nc_varname)
                                    else:
                                        self.vars_in_file[fname] = self.vars_in_file[fname].union(set(nc_varname))
                                else:
                                    if isinstance(nc_varname,str):
                                        self.vars_in_file[fname] = {nc_varname}
                                    else:
                                        self.vars_in_file[fname] = set(nc_varname)
                                if "swflux_year" in group and yr==group["swflux_year"]:
                                    if "sst" in self.vars_in_file[fname]:
                                        # Add evap and total precip, since they will be needed
                                        # for computing swflux:
                                        self.vars_in_file[fname].add("e")
                                        self.vars_in_file[fname].add("tp")
                            if not fname_found:
                                msg = f"no data file found for var={var}, year={yr}, month={m}"
                                raise ValueError(msg)
                for var in flist:
                    for yr in range(yr1,yr2+1):
                        for m in range(1,13):
                            if len(flist[var][yr][m]) == 0:
                                msg = f'no ERA5 data files found for "{var}", {yr}, month {m}'
                                raise ValueError(msg)
                for x in group['variables']:
                    x['files'] = flist[x['out']]
                    #self.data_source_files[x['out']] = dfolder
            elif 'files' in group:
                for x in group['variables']:
                    self.data_source_files[x['out']] = ','.join(group['files'])
                timavg = 0
            else:
                for x in group['variables']:
                    self.data_source_files[x['out']] = 'not specified'
                timavg = 0
            variables = group['variables']
            # set of all variables present in out_file after interpolation
            out_variables = {i["out"] for i in variables}
            fidx_iter = count(start=1)
            if 'files' in group:
                lsources = [self.sources[group_index]]
                # Set up interpolator:
                interp = Interpolator(self.cdo, self.outdir, lsources, self.target_grid,
                            self.scrip_grid,
                            (self.z_level_rho, self.z_level_u, self.z_level_v) if self.has_vertical else None,
                            self.shift_pairs,
                            self.options, self.vars_in_file, '', self.keep_weights, self.keep_z_clim, 
                            self.use_ROMS_grdfile,
                            timavg, self.fillmiss_after_hor,
                            self.lsm_file, self.lsm_var, self.lsm_limit, self.verbose)
                # For each file associated with the group of variables
                for in_file, file_index in zip(group['files'], fidx_iter):
                    # Get the unique filename for each file
                    out_file = '{}_{}_{:03}.nc'.format(self.outfile[:-3],group_index,file_index)
                    # Get year of in_file and check if the final output file of this year is
                    # available already:
                    in_file_year = in_file[-10:-6]
                    frc_file_final = f"{self.outfile[:-3]}_{in_file_year}.nc"
                    # Continue with next iteration if output file for this year exists already:
                    if os.path.exists(frc_file_final):
                        continue
                    # Remove output file if it exists already:
                    if os.path.exists(out_file):
                        os.remove(out_file)
                    # Interpolate everything necessary
                    interp.interpolate(in_file, out_file, group, group_index, variables, self.data_source_files)
                    # Make any adjustments to variables necessary
                    self.make_adjustments(out_file, False, out_variables, group_index, self.data_source_files,
                                        all_vars_out)
                    # Rename time to starting with an underscore if necessary
                    if self.time_underscored:
                        self.__rename_time(out_file, group_index)
                    # add 1D information
                    if has_vertical(self.sources):
                        self.add_1d_attrs(out_file)
            else:
                if group['data_source'] == 'COADS05' or group['data_source'] == 'CESM'\
                        or group['data_source'] == 'pCO2':
                    data_sources.add(group['data_source'])
                    ls = group['data_source']
                    out_file_month = f"{self.outdir}/{self.ROMS_setup}_gr{group_index}_{ls}.nc"
                    out_files = []
                    if group['data_source'] == 'pCO2':
                        self.start_year_pco2_data = group['start_year_pco2_data']
                    if os.path.exists(out_file_month):
                        print("file found: "+out_file_month)
                        out_files.append(out_file_month)
                        continue
                    lsources = [self.sources[group_index]]
                    out_variables = {i["out"] for i in variables}
                    for x in variables:
                        var_files = ','.join(x['files'])
                        if not x['out'] in self.data_source_files:
                            self.data_source_files[x['out']] = var_files
                        else:
                            self.data_source_files[x['out']] += var_files
                        # Update self.vars_in_file:
                        for f in x['files']:
                            if f in self.vars_in_file:
                                self.vars_in_file[f].append(x['in'])
                            else:
                                self.vars_in_file[f] = [x['in']]
                    # Set up interpolator:
                    interp = Interpolator(self.cdo, self.outdir, lsources, self.target_grid,
                        self.scrip_grid,
                        (self.z_level_rho, self.z_level_u, self.z_level_v) if self.has_vertical else None,
                        self.shift_pairs,
                        self.options, self.vars_in_file, '', self.keep_weights, self.keep_z_clim,
                        self.use_ROMS_grdfile,
                        timavg, self.fillmiss_after_hor,verbose=self.verbose)
                    for x in variables:
                        for in_file, file_index in zip(x['files'], count(start=1)):
                            out_file = f"{self.outdir}/{self.ROMS_setup}_gr{group_index}_{x['out']}_{ls}.nc"
                            out_files.append(out_file)
                            if os.path.exists(out_file):
                                continue
                            _ = interp.interpolate(in_file, out_file, group, group_index, [x], None)
                    if not os.path.exists(out_file_month):
                        if len(out_files) > 1:
                            # Merge variable files:
                            fstr = ' '.join(out_files)
                            self.cdo.merge(input=(fstr), output=out_file_month, options=self.options)
                            if Global_settings.remove_temporary_frc_files:
                                cmd = ["/usr/bin/rm","-f"] + out_files
                                subprocess.run(cmd, check=True)
                        else:
                            subprocess.run(["/usr/bin/mv",out_files[0],out_file_month], check=True)
                elif group['data_source'] == 'ERA5':
                    # Input files are given per variable:
                    for yr in range(yr1,yr2+1):
                        frc_file_year = f"{self.outdir}/{self.ROMS_setup}_frc_{yr}.nc"
                        # Continue with next year if the output file of this year exists already:
                        if os.path.exists(frc_file_year):
                            # Skip this year:
                            continue
                        for m in range(1,13):
                            out_file_month = f"{self.outdir}/{self.ROMS_setup}_{yr}_m{m:02}.nc"
                            if os.path.exists(out_file_month):
                                print("file found: " +out_file_month)
                                print(f"   skipped year={yr}, month{m}")
                                continue
                            # List of files with data for different variables and current month:
                            outfiles = []
                            lsources = [self.sources[group_index]]
                            # List of processed input (ERA) variables:
                            in_vars_processed = []
                            for x in variables:
                                for in_file, file_index in zip(x['files'][yr][m], count(start=1)):
                                    # Check if the input variables needed by this output variable
                                    # already have been processed (since they might be present in
                                    # an data file which was processed for another output variable)
                                    if isinstance(x['in'], str):
                                        if x['in'] in in_vars_processed:
                                            continue
                                    elif isinstance(x['in'], list):
                                        all_present = True
                                        for lvar in x['in']:
                                            if not lvar in in_vars_processed:
                                                all_present = False
                                        if all_present:
                                            continue
                                    # Output file for current variable x['out'] on ROMS grid:
                                    out_file_var = f'{self.outfile[:-3]}_{x['out']}_gr{group_index}_{yr}_{m:02}.nc'
                                    # Skip output file if it exists already:
                                    if os.path.exists(out_file_var):
                                        print("file found: "+out_file_var)
                                        # Update list of processed input variables:
                                        in_vars_processed += self.vars_in_file[in_file]
                                        #outfiles.append(out_file_var)
                                        outfiles.append(out_file_var)
                                        continue
                                    # Set up interpolator:
                                    interp = Interpolator(self.cdo, self.outdir, lsources, self.target_grid,
                                        self.scrip_grid,
                                        (self.z_level_rho, self.z_level_u, self.z_level_v) if self.has_vertical else None,
                                        self.shift_pairs,
                                        self.options, self.vars_in_file, in_file, self.keep_weights, self.keep_z_clim,
                                        self.use_ROMS_grdfile,
                                        timavg, self.fillmiss_after_hor,
                                        self.lsm_file, self.lsm_var, self.lsm_limit, self.verbose)
                                    # Get year of in_file and check if the final output file of this year is
                                    # available already:
                                    #in_file_year = in_file[-10:-6]
                                    #out_file = self.outfile[:-3] + '_' + x['out'] + '_' + \
                                    #    str(group_index) + '_' + '{:03}'.format(str(file_index)) + '.nc'
                                    var_files = ','.join(x['files'][yr][m])
                                    lvars = [x]
                                    if not x['out'] in self.data_source_files:
                                        self.data_source_files[x['out']] = os.path.dirname(x['files'][yr][m][0])
                                    #else:
                                    #    self.data_source_files[x['out']] += var_files

                                    # Interpolate everything necessary
                                    #print(f"before interp.interpolate: group = {group}")
                                    #sys.stdout.flush()
                                    out_file_var2 = interp.interpolate(in_file, out_file_var, group, group_index, lvars, var_files)
                                    if len(out_file_var2) == 0:
                                        # Interpolate did nothing since the file was already interpolated during an
                                        # earlier iteration:
                                        if os.path.exists(out_file_var):
                                            outfiles.append(out_file_var)
                                        continue
                                    if os.path.exists(out_file_var2):
                                        outfiles.append(out_file_var2)
                                    # Rename time to starting with an underscore if necessary
                                    if self.time_underscored:
                                        self.__rename_time(out_file_var, group_index)
                                    # add 1D information
                                    if has_vertical(self.sources):
                                        self.add_1d_attrs(out_file_var)
                                    # Update list of processed input variables:
                                    in_vars_processed += self.vars_in_file[in_file]
                                    #print(f"make: processed variables: {in_vars_processed}")
                            # Create merged file for this year and month:
                            file_index = next(fidx_iter)
                            out_file_month_1h = f"{self.outdir}/{self.ROMS_setup}_{yr}_m{m:02}.nc"
                            if not os.path.exists(out_file_month_1h):
                                # Merge hourly forcing files:
                                print("create file: "+out_file_month_1h)
                                print(f"    from files: {outfiles}")
                                fstr = ' '.join(outfiles)
                                self.cdo.merge(input=(fstr), output=out_file_month_1h, options=self.options)
                                if Global_settings.remove_temporary_frc_files:
                                    # Remove temporary ERA files:
                                    cmd = ["/usr/bin/rm"] + outfiles
                                    subprocess.run(cmd, check=True)
                                # Make any adjustments to variables necessary
                                print(f"\033[1;32m\nApply adjustements to file:\033[0m {out_file_month_1h}")
                                self.make_adjustments(out_file_month_1h, False, out_variables, yr, m, group_index)
                                print()
                    # Include clim frc files from all data sources, if any are present: they 
                    # are needed for certain adjustments (e.g. for computing dQdSST)
                    # Note that pCO3 is special, since it is a monthly forcing but not climatological.
                    clim_frc_files = []
                    pco2_frc_file = None
                    for dd in data_sources:
                        if dd == "pCO2":
                            pco2_frc_file_list = glob.glob(f"{self.outdir}/{self.ROMS_setup}_gr?_{dd}.nc")
                            if len(pco2_frc_file_list) > 1:
                                msg = f"multiple pCO2 frc files found in folder {self.outdir}"
                                raise ValueError(msg)
                            if len(pco2_frc_file_list) == 0:
                                msg = f"no pCO2 frc files found in folder {self.outdir}"
                                raise ValueError(msg)
                            pco2_frc_file = pco2_frc_file_list[0]
                        if dd=="pCO2" or dd=="ERA5":
                            continue
                        clim_frc_files += glob.glob(f"{self.outdir}/{self.ROMS_setup}_gr?_{dd}.nc")
                    # Finalize pCO2 frc file, if found:
                    if pco2_frc_file:
                        print(f"\033[1;32m\nApply adjustements to file:\033[0m {pco2_frc_file}")
                        self.make_adjustments_pco2(pco2_frc_file, out_variables, group_index)
                        print()
                    # Finalize climatological forcing data:
                    out_file_1m = f"{self.outdir}/{self.ROMS_setup}_frc_monthly_clim.nc"
                    if not os.path.exists(out_file_1m):
                        # Make sure the monthly files have a time dimension "time_monthly" instead of "time":
                        for f in clim_frc_files:
                            nc = netCDF4.Dataset(f)
                            # Look for time dimension:
                            tdim = ""
                            if "time" in nc.dimensions:
                                tdim = "time"
                            elif "T" in nc.dimensions:
                                tdim = "T"
                            elif "time_monthly" in nc.dimensions or "pco2_time" in nc.dimensions:
                                # Okay, since time dim has already been renamed
                                continue
                            else:
                                nc.close()
                                msg = f"no time dimension found in file {f}"
                                raise ValueError(msg)
                            tdim_len = len(tdim)
                            is_pco2 = False
                            for var in nc.variables:
                                if 'co2' in var or 'CO2' in var:
                                    is_pco2 = True
                            nc.close()
                            if tdim_len == 12 and not is_pco2:
                                # Rename time dim to "time_monthly":
                                print(f"rename {tdim} --> time_monthly in: {f}")
                                subprocess.run([Global_settings.ncrename,"-d",f"{tdim},time_monthly","-v",
                                    f"{tdim},time_monthly",f,f"{f}_trenamed"], check=True)
                                subprocess.run(["/usr/bin/mv",f"{f}_trenamed",f], check=True)
                        # Merge monthly forcing files:
                        print("create file: "+out_file_1m)
                        print(f"    from files: {clim_frc_files}")
                        fstr = ' '.join(clim_frc_files)
                        self.cdo.merge(input=(fstr), output=out_file_1m, options=self.options)
                        if Global_settings.remove_temporary_frc_files:
                            cmd = ["/usr/bin/rm"] + clim_frc_files
                            subprocess.run(cmd, check=True)
                        # Make any adjustments to variables necessary
                        print(f"\033[1;32m\nApply adjustements to file:\033[0m {out_file_1m}")
                        self.make_adjustments(out_file_1m, True, out_variables, yr, m, group_index)
                else:
                    # Unknown data source:
                    msg = f"unknown data source: {group['data_source']}"
                    raise ValueError(msg)

    @staticmethod
    def __rename_time(file, group_index):
        with netCDF4.Dataset(file, mode='r+') as my_file:
            my_file.renameDimension('time', str(group_index) + '_time')
            my_file.renameVariable('time', str(group_index) + '_time')

    def add_1d_attrs(self, file_name):
        vertical = [
            {'name': 'theta_s', 'long_name': 'S-coordinate surface control parameter', 'datatype': 'f',
             'dimensions': 'one', 'units': '-', 'data': self.theta_s},
            {'name': 'theta_b', 'long_name': 'S-coordinate bottom control parameter', 'datatype': 'f',
             'dimensions': 'one', 'units': '-', 'data': self.theta_b},
            {'name': 'Tcline', 'long_name': 'S-coordinate surface/bottom layer width', 'datatype': 'f',
             'dimensions': 'one', 'units': 'meter', 'data': self.tcline},
            {'name': 'hc', 'long_name': 'S-coordinate critical depth', 'datatype': 'f',
             'dimensions': 'one', 'units': 'meter', 'data': self.hc},
            {'name': 'sc_r', 'long_name': 'S-coordinate at RHO-points', 'datatype': 'f',
             'dimensions': 's_rho', 'units': '-', 'data': self.sc},
            {'name': 'Cs_r', 'long_name': 'S-coordinate stretching curve at RHO-points', 'datatype': 'f',
             'dimensions': 's_rho', 'units': '-', 'data': self.cs}
        ]
        with netCDF4.Dataset(file_name, mode="r+") as my_file:  # with automatically opens and closes
            for var in vertical:
                #my_file.setncattr(var['name'], str(var['long_name'] + " := " + str(var['data'])))
                my_file.setncattr(var['name'], var['data'])

    def add_time_underscores(self):
        self.time_underscored = True

    def make_adjustments(self, file: str, is_clim: bool, out_variables: set, 
                         year: int, month: int, group_index: int):
        if self.verbose > 0:
            print("Making adjustments to file contents as per adjustments.")
        # Set some variables depending on the current group:
        tres = self.sources[group_index].get('time_resolution')
        dsource = self.sources[group_index].get('data_source')
        if not is_clim and dsource == 'ERA5':
            if tres == '1d':
                # Daily ROMS forcing based on daily ERA5 data:
                # Set scaling factors assuming that daily ERA5 data is used as input:
                # Number of time records per day in ERA5 files:
                stepday = 1
                # Summing time of ERA data of data [h]:
                stime = 24/stepday
                # Conversion factor to convert to time averages [sec^-1]:
                stimei = 1/ (stime*3600)
                # Conversion factor: ei units: [m] (or [m]/"Integration time"), 
                # i.e., [m/stime] or [m/12h] to  
                # ROMs units [cm/day] for stime = 12 h: 100cm/12h = 200cm/day, 
                # sign change due to different conventions
                swflux_scale = str(-100.0*stepday)
                # Conversion factor to convert wind stress to time averages (conversion from
                # N m**-2 s to N m**-2):
                wind_stress_scale = 1/86400.0
                # Solar flux conversion factor (to convert from J/m^2 to W/m^2):
                swrad_scale = stimei
            elif tres == '1d_1h':
                # Daily ROMS forcing based on hourly ERA5 data: set scaling factors
                # based on *hourly* ERA5 input
                # Number of time records per day in ERA5 files:
                stepday = 24
                stime = 24/stepday
                # Conversion factor to convert to time averages [sec^-1]:
                stimei = 1/ (stime*3600)
                # For converting m/h to cm/day:
                swflux_scale = str(-100.0*stepday)
                # Conversion factor to convert wind stress to time averages (conversion from
                # N m**-2 s to N m**-2):
                wind_stress_scale = 1/3600.0
                # Solar flux conversion factor (to convert from J/m^2 to W/m^2):
                swrad_scale = stimei
            elif tres[-1] == 'h':
                # Set scaling factors based on *hourly* ERA5 input:
                # Number of time records per day in ERA5 files:
                stepday = 24
                stime = 24/stepday
                # Conversion factor to convert to time averages [sec^-1]:
                stimei = 1/ (stime*3600)
                # For converting m/h to cm/day:
                swflux_scale = str(-100.0*stepday)
                # Conversion factor to convert wind stress to time averages (conversion from
                # N m**-2 s to N m**-2):
                wind_stress_scale = 1/3600.0
                # Solar flux conversion factor (to convert from J/m^2 to W/m^2):
                swrad_scale = 1/3600.0
            else:
                msg = f'time resolution not supported: {tres}\n'
                msg += 'supported time resolutions: 1d, 1d_1h, [n]h (where n divides 24)'
                raise ValueError(msg)
        else:
            # Set scale factors which are not needed to None:
            swflux_scale = None
            wind_stress_scale = None
            swrad_scale = None

        # Get list of variables in file passed in by arg "file":
        nc = netCDF4.Dataset(file)
        in_variables = set(nc.variables)
        nc.close()
        if is_clim:
            ladjust = self.adjustments_clim
        else:
            ladjust = self.adjustments
        for adjustment in ladjust:
            adj_name = str(adjustment['func'].__name__)
            if not (adjustment['out_var_names'].issubset(out_variables)):
                print(f"SKIP adjustment {adj_name} since out variables condition is not satisfied")
                print(f"   adjustment['out_var_names'] = {adjustment['out_var_names']}")
                print(f"   all output variables = {out_variables}")
                continue
            if not (adjustment['in_var_names'].issubset(in_variables)):
                print(f"SKIP adjustment {adj_name} since input variables condition is not satisfied")
                print(f"   adjustment['in_var_names'] = {adjustment['in_var_names']}")
                print(f"   all input variables = {in_variables}")
                continue

            if self.verbose > 0:
                adj_name = str(adjustment['func'].__name__)
                print("Calling adjustment: " + adj_name)
                sys.stdout.flush()
            t1 = time.time()
            adjustment['func'](file, group_index=group_index, options=self.options,
                                swflux_scale=swflux_scale, wind_stress_scale=wind_stress_scale,
                                swrad_scale=swrad_scale, year=year, month=month,
                                seaicefile=self.seaice_file, snowicefile=self.snowice_file,
                                adjustments=self.adjustments, **vars(self))
            t2 = time.time()
            print(f"time for adjustment {adj_name}: {t2-t1:.1f} s")
            sys.stdout.flush()
            # Update out_variables, if this adjustment has added a variable:
            out_variables |= adjustment['out_var_names']


    def make_adjustments_pco2(self, file: str, out_variables: set, group_index: int):
        if self.verbose > 0:
            print("Making adjustments to pco2 file")
        # Set some variables depending on the current group:
        tres = self.sources[group_index].get('time_resolution')
        dsource = self.sources[group_index].get('data_source')

        # Get list of variables in file passed in by arg "file":
        nc = netCDF4.Dataset(file)
        in_variables = set(nc.variables)
        nc.close()
        ladjust = self.adjustments_pco2
        for adjustment in ladjust:
            adj_name = str(adjustment['func'].__name__)
            if not (adjustment['out_var_names'].issubset(out_variables)):
                print(f"SKIP adjustment {adj_name} since out variables condition is not satisfied")
                print(f"   adjustment['out_var_names'] = {adjustment['out_var_names']}")
                print(f"   all output variables = {out_variables}")
                continue
            if not (adjustment['in_var_names'].issubset(in_variables)):
                print(f"SKIP adjustment {adj_name} since input variables condition is not satisfied")
                print(f"   adjustment['in_var_names'] = {adjustment['in_var_names']}")
                print(f"   all input variables = {in_variables}")
                continue

            if self.verbose > 0:
                adj_name = str(adjustment['func'].__name__)
                print("Calling adjustment: " + adj_name)
                sys.stdout.flush()
            t1 = time.time()
            adjustment['func'](file, group_index=group_index, options=self.options,
                                adjustments=self.adjustments_pco2, **vars(self))
            t2 = time.time()
            print(f"time for adjustment {adj_name}: {t2-t1:.1f} s")
            sys.stdout.flush()
            # Update out_variables, if this adjustment has added a variable:
            out_variables |= adjustment['out_var_names']

    def get_zeta(self, zeta_source):
        temp = self.cdo.remapbil(self.scrip_grid, input="-selname," + zeta_source['name'] + " " + zeta_source['file'],
                                 options=self.options)
        with netCDF4.Dataset(temp) as zetafile:
            zeta = np.array(zetafile.variables[zeta_source['name']][0])
        return zeta

    def mark_as_vectors(self, vector_u_name, vector_v_name):
        self.shift_pairs.add_shift_pair(vector_u_name, vector_v_name)

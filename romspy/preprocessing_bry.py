import cdo
import netCDF4
import os
import sys
import numpy as np
from itertools import count
from romspy import Global_settings

from romspy.interpolation.interpolator import ShiftPairCollection
from romspy.verification import test_cdo, has_vertical, verify_sources
#from .grid_routines import scrip_grid_from_nc
from .interpolation.vertical import sigma_stretch_sc, sigma_stretch_cs, get_z_levels
#from .interpolation import Interpolator

"""
Author: Damian Loher, based on code from Nicolas Munnich
License: GNU GPL2+
"""


class PreProcessorBry:
    def __init__(self, ROMSsetup: str, clim_file: str, grd_file: str, outdir: str, 
                 sources: list, **kwargs):
        """
        Contains universal methods for generating lateral boundary conditions (bry files)
        from a clim file

        :param clim_file: path to clim file to be used for the bry files
        :param verbose: whether text should be printed as the program is running
        Can have any of the following optional arguments:
            theta_s - S-coordinate surface control parameter - default 7.0
            theta_b - S-coordinate bottom control parameter - default 0.0
            layers - Number of S-coordinate layers - default 32
            hc - S-coordinate critical depth - default 150
            tcline - S-coordinate surface/bottom layer width - default 150
            sigma_type - default 3
            file_type - output filetype -  default nc4c
            processes - number of processes cdo should use - default 8
            cycle_length - value of cycle_length variable attribute (days) - default 365.25
            bry_time - list of times - default [ 15 45 ... 345 ]
            obc - list of flags indicating open boundaries (1=open 0=closed, [S E N W])
                - default [0, 0, 0, 0]
            verbose - whether to print runtime information - default false
        """
        self.verbose = kwargs.get('verbose', False)
        #if self.verbose:
        print()
        print('\033[1;32m=================================\033[0m')
        print('\033[1;32mLateral boundary conditions (bry)\033[0m')
        print('\033[1;32m=================================\033[0m')
        print()
        # cdo
        self.cdo = cdo.Cdo(debug=kwargs.get('verbose', False))
        test_cdo(self.cdo)
        self.clim_file = clim_file
        if not os.path.exists(clim_file):
            raise ValueError('clim file not found found: '+clim_file)
        self.ROMS_setup = ROMSsetup
        self.grd_file = grd_file
        self.outdir = outdir
        self.sources = sources
        self.dic_clm_year = kwargs.get('dic_clm_year',2000)

        # Information about the sigma coordinates:
        # Replace anything not passed in with default values
        self.theta_s, self.theta_b, self.layers, self.hc, self.tcline, self.sigma_type = (
            kwargs.get('theta_s', 7.0), kwargs.get('theta_b', 0.0),
            kwargs.get("layers", 32), kwargs.get("hc", 150),
            kwargs.get('tcline', 150), kwargs.get("sigma_type", 3)
        )
        self.sc = sigma_stretch_sc(self.layers, True)
        self.cs = sigma_stretch_cs(self.theta_s, self.theta_b, self.sc, self.sigma_type)

        # Get z_levels
        print("compute z levels")
        sys.stdout.flush()
        with netCDF4.Dataset(grd_file, mode='r') as my_grid:
            self.h = my_grid.variables['h'][:]
        self.zeta = self.get_zeta(kwargs['zeta_source']) if 'zeta_source' in kwargs else np.zeros_like(self.h)
        self.z_level_rho, self.z_level_u, self.z_level_v = get_z_levels(self.h, self.sc, self.cs, self.hc,
                                                                        self.zeta)

        # CDO options
        self.file_type, self.processes = kwargs.get('file_type', 'nc4c'), kwargs.get('processes', 8)
        # Other Options
        self._adjustments = None
        self.cycle_length = kwargs.get('cycle_length', 365.25)
        self.bry_time = kwargs.get('bry_time', [ 15+i*30 for i in range(12)])
        self.obc = kwargs.get('obc', [0, 0, 0, 0])
        self.bry_first_yr = kwargs.get('bry_first_yr',1979)
        self.bry_last_yr = kwargs.get('bry_last_yr',1980)
        # # List of variables: each entry is a list specifying variable name, type of horizontal grid,
        # # unit and dimensions
        # self.var_list = [ 
        #     [ 'temp','rho','potential temperature','Celsius','tzyx' ],
        #     [ 'salt','rho','salinity','PSU','tzyx' ],
        #     [ 'zeta','rho','sea surface height','meter','tyx' ],
        #     [ 'ubar','u','vertically averaged u velocity','m/s','tyx' ],
        #     [ 'vbar','v','vertically averaged v velocity','m/s','tyx' ],
        #     [ 'u','u','u velocity','meter second-1','tzyx' ],
        #     [ 'v','v','v velocity','meter second-1','tzyx' ]
        # ]
        if self.verbose:
            print("Finished PreProcessorBry setup")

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
        # Get sizes of dimensions in clim file:
        nc_clm = netCDF4.Dataset(self.clim_file,'r')
        if "time" in nc_clm.dimensions:
            nt = len(nc_clm.dimensions['time'])
        elif "T" in nc_clm.dimensions:
            nt = len(nc_clm.dimensions['T'])
        else:
            msg = 'time dimension not found '
            msg += 'in file:\n'
            msg += self.clim_file
            raise ValueError(msg)
        if 's_rho' in nc_clm.dimensions:
            nz = len(nc_clm.dimensions['s_rho'])
        elif 'depth' in nc_clm.dimensions:
            nz = len(nc_clm.dimensions['depth'])
        elif 'z' in nc_clm.dimensions:
            nz = len(nc_clm.dimensions['z'])
        else:
            msg = 'z dimension not found '
            msg += 'in file:\n'
            msg += f"{self.clim_file}   ==> skipped"
            raise ValueError(msg)
        if 'eta_rho' in nc_clm.dimensions:
            ny = len(nc_clm.dimensions['eta_rho'])
        elif 'y' in nc_clm.dimensions:
            ny = len(nc_clm.dimensions['y'])
        else:
            msg = 'y dimension of rho grid not found '
            msg += 'in file:\n'
            msg += self.clim_file
            raise ValueError(msg)
        if 'xi_rho' in nc_clm.dimensions:
            nx = len(nc_clm.dimensions['xi_rho'])
        elif 'x' in nc_clm.dimensions:
            nx = len(nc_clm.dimensions['x'])
        else:
            msg = 'x dimension of rho grid not found '
            msg += 'in file:\n'
            msg += self.clim_file
            raise ValueError(msg)
        # Determine output file name:
        fdir, fname = os.path.split(self.clim_file)
        if 'clm' in fname:
            outfile = fdir + '/' + fname.replace('clm','bry')
        elif 'clim' in fname:
            outfile = fdir + '/' + fname.replace('clim','bry')
        else:
            tmp = fname.split('_')
            if len(tmp)>=3:
                outfile = fdir + '/' + tmp[:-2] + '_bry_' + tmp[-2] + '_' + tmp[-1]
            else:
                outfile = fdir + '/' + f'bry.nc'
        # If the output file exists already, we do not overwrite it:
        if os.path.exists(outfile):
            nc_clm.close()
            print("found file: "+outfile)
            return
        # Create output file:
        print("Create bry file: "+outfile)
        nc = netCDF4.Dataset(outfile, 'w', format='NETCDF4')
        nc.createDimension('bry_time', size=nt)
        nc.createDimension('s_rho', size=nz)
        nc.createDimension('eta_rho', size=ny)
        nc.createDimension('xi_rho', size=nx)
        nc.createDimension('eta_u', size=ny)
        nc.createDimension('xi_u', size=nx-1)
        nc.createDimension('eta_v', size=ny-1)
        nc.createDimension('xi_v', size=nx)
        # Create time variable:
        v_out = nc.createVariable('bry_time','f8',('bry_time',))
        v_out.units = 'day'
        v_out.cycle_length = self.cycle_length
        v_out[:] = self.bry_time
        # Global attributes: those related to the vertical coordinates will be
        # added later (call to add_1d_attrs):
        self.add_1d_attrs(outfile)
        nc.title = self.ROMS_setup
        nc.grd_file = self.grd_file
        import datetime
        now = datetime.datetime.today()
        nc.date = f'Generated on {now.strftime("%d-%b-%Y %H:%M")}'
        # Add variables:
        directions = ['south', 'east', 'north', 'west']
        for var in Global_settings.ini_vars_all:
            is_3d = (var in Global_settings.ini_vars_3d)
            if not var[0] in nc_clm.variables:
                # Go to next variable:
                continue
            #print(f"   add {var[0]}")
            dims = ('bry_time',)
            for i in range(4):
                if self.obc[i] == 1:
                    vname = f'{var[0]}_{directions[i]}'
                    if self.verbose:
                        print('   adding '+vname)
                    if is_3d:
                        dims += ('s_rho',)
                    if i%2 == 0:
                        # south or north:
                        if var[0]=='u' or var[0]=='ubar':
                            dims += ('xi_u',)
                        else:
                            dims += ('xi_rho',)
                    else:
                        # east or west:
                        if var[0]=='v' or var[0]=='vbar':
                            dims += ('eta_v',)
                        else:
                            dims += ('eta_rho',)
                    v_clm = nc_clm.variables[var[0]]
                    if hasattr(v_clm,'missing_value'):
                        missing_value = nc_clm.variables[var[0]].missing_value
                    elif hasattr(v_clm,'_FillValue'):
                        missing_value = nc_clm.variables[var[0]]._FillValue
                    else:
                        missing_value = np.nan
                    v_new = nc.createVariable(vname, 'f4', dims, fill_value=np.float64(missing_value))
                    lname = f'{var[1]} {directions[i]}ern boundary condition'
                    v_new.long_name = lname
                    v_new.units = var[2]
                    v_new.missing_value = np.float64(missing_value)
                    # Write values:
                    if i == 0:
                        # south:
                        v_new[:] = nc_clm.variables[var[0]][...,0,:]
                        #import pdb
                        #pdb.set_trace()
                    elif i == 1:
                        # east:
                        v_new[:] = nc_clm.variables[var[0]][...,-1]
                    elif i == 2:
                        # north:
                        v_new[:] = nc_clm.variables[var[0]][...,-1,:]
                    else:
                        # west:
                        v_new[:] = nc_clm.variables[var[0]][...,0]
        nc_clm.close()
        nc.close()
        self.add_1d_attrs(outfile)
        #for group, group_index in zip(self.sources, count()):
        self.make_adjustments(outfile)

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

    def make_adjustments(self, file: str):
        for adjustment in self.adjustments:
            if self.verbose:
                adj_name = str(adjustment['func'].__name__)
                print("Calling adjustment: " + adj_name)
                sys.stdout.flush()
            adjustment['func'](file, options=self.options,
                                adjustments=self.adjustments, **vars(self))

    # def make_adjustments(self, file: str, out_variables: set, group_index: int, all_vars: set):
    #     if self.verbose:
    #         print("Making adjustments to file contents as per adjustments.")
    #     for adjustment in self.adjustments:
    #         # If a variable in out_var_names is not preprovided or it doesn't produce variables
    #         if len(adjustment['out_var_names'] - all_vars) > 0 or len(adjustment['out_var_names']) == 0:
    #             # If the file has all the necessary inputs
    #             if len(adjustment['in_var_names'] & out_variables) == len(adjustment['in_var_names']):
    #                 # If the output isn't already pre-calculated and all the inputs are in the same file
    #                 try:
    #                     if self.verbose:
    #                         print("Calling " + str(adjustment))
    #                     adjustment['func'](file, group_index=group_index, options=self.options,
    #                                        adjustments=self.adjustments, **vars(self))
    #                 except TypeError as missingflag:
    #                     print("A flag necessary to run an adjustment was missing, so the adjustment was skipped.")
    #                     print("Culprit(s): " + str(missingflag))
    #                     print("File: " + file)
    #                     print("Please review the documentation on flags and the adjustments you have chosen.")
    #                     print("If the number of culprit arguments seems extremely long,"
    #                           " maybe you forgot to add **kwargs to your function?")
    #                     print("If you still wish to perform the adjustment, then you may call the adjustment manually.")
    #             elif len(adjustment['in_var_names'] & out_variables) >= 1:
    #                 print("ERROR: The variables needed to calculate " + str(adjustment['out_var_names']) +
    #                       " were not all present in the same file! Variables needed: " +
    #                       str(adjustment['in_var_names']))

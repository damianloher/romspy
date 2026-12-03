#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Adapted from:
# /home/jahaerri/scripts/python/phd/humpac15_Ncycle/comparison_daily_vs_hourly_forcing.py

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import glob
import xarray as xr

OUTDIR = "/home/loher/plots/ROMSpy_check"
#depth and width of ROMS grid
gridfile = '/nfs/kryo/work/koehne/roms/inputs/humpac15/hindcast_1979_2016/grd/humpac15_grd.nc'
mask_rho = xr.open_dataset(gridfile)['mask_rho'][:].values
mask_u =  mask_rho[:,:-1] * mask_rho[:,1:]
mask_v =  mask_rho[:-1,:] * mask_rho[1:,:]
lat_u =  xr.open_dataset(gridfile)['lat_u'][:].values
lon_u =  xr.open_dataset(gridfile)['lon_u'][:].values
lat_v =  xr.open_dataset(gridfile)['lat_v'][:].values
lon_v =  xr.open_dataset(gridfile)['lon_v'][:].values

#===============================================================================
fn = sorted(glob.glob('/net/sea/work/koehne/roms/inputs/humpac15/hindcast_1979_2019/frc/hindcast/humpac15_1day_1979-2019_frc_corrtime_sms_corrdim.nc'))
fn_hourly = sorted(glob.glob('/net/sea/work/loher/ROMSpy_output/ERA5_hourly_4/humpac15_frc_1979.nc'))

#===============================================================================
data_ustress = xr.open_dataset(fn[0])['sustr'][0:366].values
data_ustress_hourly = xr.open_dataset(fn_hourly[0])['sustr'].values

data_ustress_avg = np.average(data_ustress, axis = 0)
data_ustress_hourly_avg = np.average(data_ustress_hourly, axis = 0)

data_vstress = xr.open_dataset(fn[0])['svstr'][0:366].values
data_vstress_hourly = xr.open_dataset(fn_hourly[0])['svstr'].values

data_vstress_avg = np.average(data_vstress, axis = 0)
data_vstress_hourly_avg = np.average(data_vstress_hourly, axis = 0)


fig = plt.figure(figsize = (10,10), dpi = 500)
gs1 = gridspec.GridSpec(200, 200)
plt.rcParams['font.size'] = '6'

ax = fig.add_subplot(gs1[0:30,0:40])
cax = ax.pcolormesh(lon_u, lat_u, data_ustress_avg*mask_u, cmap = 'RdBu_r', vmin = -0.1, vmax = 0.1)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 daily ustress (non rot)')

ax = fig.add_subplot(gs1[0:30,50:90])
cax = ax.pcolormesh(lon_u, lat_u, data_ustress_hourly_avg*mask_u, cmap = 'RdBu_r', vmin = -0.1, vmax = 0.1)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 hourly ustress (non rot)')

ax1 = fig.add_subplot(gs1[77:80,0:40])
plt.colorbar(cax, cax = ax1, orientation = 'horizontal', ticks = np.arange(-0.1, 0.11, 0.05))

ax = fig.add_subplot(gs1[40:70,0:40])
cax = ax.pcolormesh(lon_v, lat_v, data_vstress_avg*mask_v, cmap = 'RdBu_r', vmin = -0.1, vmax = 0.1)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 daily vstress (non rot)')

ax = fig.add_subplot(gs1[40:70,50:90])
cax = ax.pcolormesh(lon_v, lat_v, data_vstress_hourly_avg*mask_v, cmap = 'RdBu_r', vmin = -0.1, vmax = 0.1)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 hourly vstress (non rot)')

ax1 = fig.add_subplot(gs1[77:80,50:90])
plt.colorbar(cax, cax = ax1, orientation = 'horizontal', ticks = np.arange(-0.1, 0.11, 0.05))

ax = fig.add_subplot(gs1[0:30,100:140])
cax = ax.pcolormesh(lon_u, lat_u, (data_ustress_hourly_avg - data_ustress_avg)*mask_u, cmap = 'RdBu_r', vmin = -0.01, vmax = 0.01)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 diff. ustress (hourly - daily)')

ax = fig.add_subplot(gs1[40:70,100:140])
cax = ax.pcolormesh(lon_v, lat_v, (data_vstress_hourly_avg - data_vstress_avg)*mask_v, cmap = 'RdBu_r', vmin = -0.01, vmax = 0.01)
ax.set_ylim(-30,30)
ax.set_xlim(190,300)
ax.set_title('1979 diff. vstress (hourly - daily)')

ax1 = fig.add_subplot(gs1[77:80,100:140])
plt.colorbar(cax, cax = ax1, orientation = 'horizontal', ticks = np.arange(-0.01, 0.011, 0.005))

# Save plot:
fout = f'{OUTDIR}/comparison_daily_vs_hourly_wind_forcing_ustress_vstress_corrected_1979.png'
print(f"Save file: {fout}")
fig.savefig(fout, bbox_inches='tight')
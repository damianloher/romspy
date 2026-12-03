import os
from romspy import Global_settings

def get_era_filename(var,year,month,tres):
    """
    Finds an ERA file containing data for a specified year and month.
    """
    if var in Global_settings.era_paths:
        era_path = f"{Global_settings.era_paths[var]}/{tres}"
    else:
        era_path = f"{Global_settings.era_path_default}/{tres}"
    if var == 'str':
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/for_romstools/{year}/ERA5_{year}_{month:02}.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}_daily.nc'
        if os.path.exists(infile):
            return infile
        msg = 'no ERA data found for variable "str" (surface net thermal radiation)'
        raise ValueError(msg)
    else:
        infile = f'{era_path}/{year}/{var}_1hr_era5_{year}{month:02}.nc'  # e.g. sp_1hr_era5_197909.nc
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}_strd.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/for_romstools/{year}/ERA5_{year}_{month:02}_strd.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}_strd_daily.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/for_romstools/{year}/ERA5_{year}_{month:02}.nc'
        if os.path.exists(infile):
            return infile
        infile = f'{era_path}/{year}/ERA5_{year}_{month:02}_daily.nc'
        if os.path.exists(infile):
            return infile
        msg = f'no ERA data found for variable "{var}"'
        raise ValueError(msg)

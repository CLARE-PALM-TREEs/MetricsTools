import pandas as pd
import iris
import os
from datetime import datetime
import calc_EHI_luromps2022 as luromps2022

'''
This script calculates the heat stress metrics from the processed ERA5-Land data.
It loads the processed data, applies the necessary calculations to compute the heat stress metrics,
and saves the output as new NetCDF files.

Note:
- The heat stress metrics calculated in this script include the EHI from Lu and Romps 2022
    and the HUMIDEX from Masterton and Richardson 1979.
- The script assumes that the processed data from main_01A_process_hourly_tas_rh_ERA55_Land.py 
    is available in the specified path and follows the expected naming convention.
- The script can be run for a specified date range, and it will loop through each day in that
    range to calculate the heat stress metrics for that day.
'''

def get_era5_land_filename(path, var, day):
    '''
    Construct the filename for the ERA5-Land data based on the variable and date.

    Inputs:
    -------
    path -- the base path where the data is stored
    var -- the variable name (e.g. 'tas', 'rh', 'es', 'EHI_LuRomps2022', 'HUMIDEX_MastertonRichardson1979')
    day -- the date for which to construct the filename (used for naming the output file)

    Returns:
    -------
    A string representing the filename for the specified variable and date.
    '''
    fname = f'{path}/{var}/era5-land_{var}_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    return fname

def set_permission(path, mode=0o777):
    '''
    Give a filename(s) permissions 

    Inputs:
    -------
    filename - a string of the filename
    mode - permission mode (default=0777)
    '''
    try:
        os.chmod(path, mode)
    except OSError:
        print("Cannot change permissions: {}".format(path))

def mkdir(path, mode=0o777):
    '''
    Create a directory and set permissions

    Inputs:
    -------
    path - a string of the directory
    mode - permission mode (default=0777)
    '''
    if not os.path.exists(path):
            os.makedirs(path, exist_ok=True)
    set_permission(path)

def save_cube(cube, filename):
    '''
    Save an iris cube to a NetCDF file, creating the directory if it does not exist.

    Inputs:
    -------
    cube -- the iris cube to save
    filename -- the path and name of the file to save the cube to
    '''
    components = filename.split('/')
    opath = ''
    for component in components[0:-1]:
        opath = opath + component + '/'
    mkdir(opath)
    iris.save(cube, filename)
    set_permission(filename)
    print('Saved {}'.format(filename))

def file_exist(filename):
    '''
    Check if filename(s) exists

    Inputs:
    -------
    filename - a string of the filename or a list of filenames

    Returns:
    -------
    A boolean or a list of booleans indicating whether the file(s) exist.

    '''
    if isinstance(filename, str):
        return os.path.isfile(filename)

    elif isinstance(filename, (tuple, list, set)):
        return [os.path.isfile(ifile) for ifile in filename]

    else:
        msg = "Input type: {0}, Input value: {1}"
        raise ValueError(msg.format(type(filename), filename))

def load_data(path, var, day):
    '''
    Load the ERA5-Land data for a given variable and date.

    Inputs:
    -------
    path -- the base path where the data is stored
    var -- the variable name (e.g. 'tas', 'rh', 'es')
    day -- the date for which to load the data

    Returns:
    -------
    An instance of `iris.cube.Cube` representing the loaded data for the specified variable and date.
    '''
    fname = get_era5_land_filename(path, var, day)
    cube = iris.load_cube(fname)
    return cube

def load_cubes(path, day):
    '''
    Load the ERA5-Land data for temperature, relative humidity, and water vapor pressure for a
    given date.
    
    Inputs:
    -------
    path -- the base path where the data is stored
    day -- the date for which to load the data

    Returns:
    -------
    A tuple of four `iris.cube.Cube` instances representing the temperature in Celsius,
    temperature in Kelvin, relative humidity, and water vapor pressure data for the specified date.
    '''
    rh_cube = load_data(path, 'relative_humidity_percent', day)
    es_cube = load_data(path, 'absolute_vapour_pressure_kPa', day)
    tas_cube_C = load_data(path, '2m_temperature_Celsius', day)
    tas_cube_K = load_data(path, '2m_temperature_Kelvin', day)
    return tas_cube_C, tas_cube_K, rh_cube, es_cube

def EHI_LuRomps2022(tas_cube, rh_cube, day):
    """
    Returns the Lu and Romps 2022 heat index from a tas and rh cube.

    Inputs:
    -------
    tas_cube -- an instance of `iris.cube.Cube` representing temperature data in K
    rh_cube -- an instance of `iris.cube.Cube` representing relative humidity data in %
    day -- the date for which to calculate the heat index

    Returns:
    -------
    An instance of `iris.cube.Cube` representing the EHI from Lu and Romps 2022 for the specified date.
    """
    ofname = get_era5_land_filename(path, 'EHI_LuRomps2022', day)
    if file_exist(ofname):
        print('EHI from Lu and Romps 2022 already exists for {}'.format(day))
        pass
    else:
        print('Calculating Lu and Romps 2022 heat index for {}'.format(day))
        assert tas_cube.units == 'K', "Temperature units must be in Kelvin"
        assert rh_cube.units == '%', 'Ensure humidity units are in %'
        heat_index_cube = tas_cube.copy()
        num_lons = len(tas_cube.coord('longitude').points)
        for i,lon in enumerate(tas_cube.coord('longitude').points):
            print(f'Processing longitude {i} of {num_lons}')
            for j,lat in enumerate(tas_cube.coord('latitude').points):
                for t,time in enumerate(tas_cube.coord('time').points):
                    heat_index_cube.data[t,j,i] = luromps2022.heatindex(tas_cube.data[t,j,i], rh_cube.data[t,j,i] / 100.0)

        heat_index_cube.long_name = 'EHI Lu and Romps 2022'
        save_cube(heat_index_cube,ofname)

def HUMIDEX_MastertonRichardson1979(tas_cube, es_cube, day):
    """
    Returns the Masterton and Richardson 1979 heat index from a tas and es cube.

    Inputs:
    -------
    tas_cube -- an instance of `iris.cube.Cube` representing temperature data in ˚C
    es_cube -- an instance of `iris.cube.Cube` representing water vapor pressure data in kPa
    day -- the date for which to calculate the heat index

    Returns:
    -------
    An instance of `iris.cube.Cube` representing the HUMIDEX from Masterton and Richardson 1979
    for the specified date.
    """
    ofname = get_era5_land_filename(path, 'HUMIDEX_MastertonRichardson1979', day)
    if file_exist(ofname):
        print('HUMIDEX from Masterton and Richardson 1979 already exists for {}'.format(day))
        pass
    else:
        print('Calculating Masterton and Richardson 1979 heat index for {}'.format(day))
        assert tas_cube.units == 'celsius' 
        assert es_cube.units == 'kPa', 'Ensure water vapor pressure units are in Kilopascals'

        heat_index_cube = tas_cube.copy()
        heat_index_cube.data = tas_cube.data + (0.5555*(es_cube.data - 10.0))
        heat_index_cube.long_name = 'HUMIDEX_Masterton and Richardson 1979'
        save_cube(heat_index_cube,ofname)

def run():
    '''
    Main function to run the heat stress metric calculations for a specified date range.
    '''
    all_days= pd.date_range(start=datetime(start_year, start_month, start_day), end=datetime(end_year, end_month, end_day), freq='D')
    for day in all_days:
        tas_cube_C, tas_cube_K, rh_cube, es_cube = load_cubes(path,day)
        EHI_LuRomps2022(tas_cube_K, rh_cube, day)
        HUMIDEX_MastertonRichardson1979(tas_cube_C, es_cube, day)
    print('Heat index calculation complete.')


if __name__ == "__main__":

    path = '/data/scratch/catherine.bradshaw/ERA5-Land/hourly/timezone_corrected/'
    start_day = 1
    start_month = 3
    start_year = 2025
    end_day = 31
    end_month = 3
    end_year = 2025
    run()
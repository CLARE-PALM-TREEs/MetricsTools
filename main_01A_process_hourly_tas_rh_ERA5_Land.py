import pandas as pd
import iris
import iris.coord_categorisation
from datetime import datetime
import os
import numpy as np

'''
This script processes hourly 2m temperature and dewpoint temperature data from era5-land,
applies timezone correction, and calculates relative humidity.
The processed data is saved in a structured format for further analysis.

It is assumed that the data is stored in a directory structure with raw data in a 'raw'
subdirectory and processed data in a 'timezone_corrected' subdirectory.

It is assumed that the input files are named in the format:
era5-land_hourly_2m_temperature_YYYYMMDD.nc
era5-land_hourly_2m_dewpoint_temperature_YYYYMMDD.nc
'''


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

def remove_problematic_coords(cube):
    '''
    Remove coordinates that cannot be saved to NetCDF (e.g., object dtype)
    
    Inputs:
    -------
    cube -- the cube to clean
    
    Returns:
    --------
    cube -- the cube with problematic coordinates removed
    '''
    coords_to_remove = ['expver']
    for coord_name in coords_to_remove:
        try:
            cube.remove_coord(coord_name)
        except iris.exceptions.CoordinateNotFoundError:
            pass
    return cube

def save_cube(cube, filename):
    '''
    Save a cube to a file, creating the directory if it doesn't exist

    Inputs:
    -------
    cube - the cube to save
    filename - the filename to save to
    '''
    components = filename.split('/')
    opath = ''
    for component in components[0:-1]:
        opath = opath + component + '/'
    mkdir(opath)
    cube = remove_problematic_coords(cube)  # <-- ADD THIS LINE
    iris.save(cube, filename)
    print('Saved {}'.format(filename))

def add_hour_dim(cube):
    '''
    Add the hour dimension to a cube

    Inputs:
    -------
    cube  -- the cube to add the hour to

    Returns:
    --------
    cube -- the cube with the hour attached as a dimension
    '''
    try:
        cube.remove_coord('hour')
    except iris.exceptions.CoordinateNotFoundError:
        pass
    iris.coord_categorisation.add_hour(cube, 'time', name='hour')
    return cube

def convert_timezone(cube, timezone_offset):
    '''
    Converts the time coordinate of a cube to local time by applying a timezone offset.
    
    Inputs:
    -------
    cube -- the cube to convert the timezone of
    timezone_offset -- the number of hours to add to convert to local time (e.g. 3 for GMT+3)

    Returns:
    --------
    cube -- the cube with the time converted to local time
    '''
    t_coord = cube.coord('time')
    unit = t_coord[0].units
    new_times = [x+timezone_offset for x in t_coord.points]
    new_t_coord = iris.coords.DimCoord(new_times, standard_name='time', units=unit)
    t_coord_dim = cube.coord_dims('time')
    cube.remove_coord('time')
    cube.add_dim_coord(new_t_coord, t_coord_dim)
    return cube

def add_year_dim(cube):
    '''
    Add the year dimension to a cube

    Inputs:
    -------
    cube  -- the cube to add the year to

    Returns:
    --------
    cube -- the cube with the year attached as a dimension
    '''
    try:
        cube.remove_coord('year')
    except iris.exceptions.CoordinateNotFoundError:
        pass
    iris.coord_categorisation.add_year(cube, 'time', name='year')
    return cube

def add_month_dim(cube):
    '''
    Add the month dimension to a cube

    Inputs:
    -------
    cube -- the cube to add the month to
    
    Returns:
    --------
    cube -- the cube with the month attached as a dimension
    '''
    try:
        cube.remove_coord('month')
    except:
        pass
    iris.coord_categorisation.add_month(cube, 'time', name='month')
    return cube

def file_exist(filename):
    '''
    Check if a file or list of files exists

    Inputs:
    -------
    filename - a string of the filename or a list of filenames to check

    Returns:
    --------
    True if the file(s) exist, False otherwise
    '''
    if isinstance(filename, str):
        return os.path.isfile(filename)

    elif isinstance(filename, (tuple, list, set)):
        return [os.path.isfile(ifile) for ifile in filename]

    else:
        msg = "Input type: {0}, Input value: {1}"
        raise ValueError(msg.format(type(filename), filename))

def calculate_absolute_vapour_pressure(path, corrected_cube_dewpointtemperature, day):
    '''
    Calculate the absolute vapour pressure from the dewpoint temperature using the formula:
    es = 0.6108 * exp(17.27 * T_dew / (237.3 + T_dew))
    where:
        es is the absolute vapour pressure in kPa
        T_dew is the dewpoint temperature in degrees Celsius
     
    Inputs:
    ------- 
    corrected_cube_dewpointtemperature -- the cube containing the corrected dewpoint temperature in Celsius
    day -- the day for which to calculate the absolute vapour pressure (used for naming the output file)
    
    Returns:
    --------
    es_cube -- a cube containing the absolute vapour pressure in kPa
    '''
    ofname_es = f'{path}/timezone_corrected/absolute_vapour_pressure_kPa/era5-land_absolute_vapour_pressure_kPa_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_es):
        es_cube = iris.load_cube(ofname_es)
    else:
        print(f'Processing absolute vapour pressure data for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        es_cube = corrected_cube_dewpointtemperature.copy()
        es_cube.data = (0.6108 * np.exp(17.27 * corrected_cube_dewpointtemperature.data / (237.3 + corrected_cube_dewpointtemperature.data)))
        es_cube.long_name = "absolute vapour pressure"
        es_cube.var_name = None
        es_cube.units = "kPa"
        save_cube(es_cube, ofname_es)

    return es_cube

def calculate_saturation_vapour_pressure(path, corrected_cube_2m_temperatureC, day):
    '''
    Calculate the saturation vapour pressure from the 2m temperature using the formula:
    es = 0.6108 * exp(17.27 * T / (237.3 + T))
    where:
        es is the saturation vapour pressure in kPa
        T is the 2m temperature in degrees Celsius
    
    Inputs:
    -------
    corrected_cube_2m_temperatureC -- the cube containing the corrected 2m temperature in Celsius
    day -- the day for which to calculate the saturation vapour pressure (used for naming the output file)
    
    Returns:
    --------
    saturation_vapour_pressure_cube -- a cube containing the saturation vapour pressure in kPa
    '''
    ofname_svp = f'{path}/timezone_corrected/saturation_vapour_pressure_kPa/era5-land_saturation_vapour_pressure_kPa_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_svp):
        saturation_vapour_pressure_cube = iris.load_cube(ofname_svp)
    else:
        print(f'Processing saturation vapour pressure data for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        saturation_vapour_pressure_cube = corrected_cube_2m_temperatureC.copy()
        saturation_vapour_pressure_cube.data = (0.6108 * np.exp(17.27 * corrected_cube_2m_temperatureC.data / (237.3 + corrected_cube_2m_temperatureC.data)))
        saturation_vapour_pressure_cube.long_name = "saturation vapour pressure"
        saturation_vapour_pressure_cube.var_name = None
        saturation_vapour_pressure_cube.units = "kPa"
        save_cube(saturation_vapour_pressure_cube, ofname_svp)

    return saturation_vapour_pressure_cube

def process_2m_temperature_Kelvin(path, day, timezone_offset, lat_min, lat_max, lon_min, lon_max):
    '''
    Process the 2m temperature in Kelvin by applying timezone correction and adding hour,
    year, and month dimensions.

    Inputs:
    -------
    path -- the base path where the data is stored
    day -- the day for which to process the data (used for naming the output file)
    timezone_offset -- the number of hours to add to convert to local time (e.g. 3 for GMT+3)
    lat_min -- the minimum latitude of the region of interest
    lat_max -- the maximum latitude of the region of interest
    lon_min -- the minimum longitude of the region of interest
    lon_max -- the maximum longitude of the region of interest

    Returns:
    --------
    corrected_cube_2m_temperatureK -- the processed cube containing the 2m temperature
    '''
    ofname_2m_temperatureK = f'{path}/timezone_corrected/2m_temperature_Kelvin/era5-land_2m_temperature_Kelvin_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_2m_temperatureK):
        corrected_cube_2m_temperatureK = iris.load_cube(ofname_2m_temperatureK)
    else:
        print(f'Processing 2m_temperature_Kelvin for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        ifname_2m_temperatureK = f'{path}/raw/2m_temperature/era5-land_hourly_2m_temperature_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
        if file_exist(ifname_2m_temperatureK):
            cube_2m_temperatureK = iris.load_cube(ifname_2m_temperatureK)
        else:
            raise FileNotFoundError(f"Input file not found: {ifname_2m_temperatureK}")
        cube_2m_temperatureK= cube_2m_temperatureK.intersection(latitude=(lat_min, lat_max), longitude=(lon_min, lon_max))
        corrected_cube_2m_temperatureK = convert_timezone(cube_2m_temperatureK, timezone_offset)
        corrected_cube_2m_temperatureK = add_hour_dim(corrected_cube_2m_temperatureK)
        corrected_cube_2m_temperatureK = add_year_dim(corrected_cube_2m_temperatureK)
        corrected_cube_2m_temperatureK = add_month_dim(corrected_cube_2m_temperatureK)
        save_cube(corrected_cube_2m_temperatureK, ofname_2m_temperatureK)
    return corrected_cube_2m_temperatureK

def process_dewpoint_temperature_Celsius(path, day, timezone_offset, lat_min, lat_max, lon_min, lon_max):
    '''
    Process the 2m dewpoint temperature in Kelvin by applying timezone correction and adding hour,
    year, and month dimensions.

    Inputs:
    -------
    path -- the base path where the data is stored
    day -- the day for which to process the data (used for naming the output file)
    timezone_offset -- the number of hours to add to convert to local time (e.g. 3 for GMT+3)
    lat_min -- the minimum latitude of the region of interest
    lat_max -- the maximum latitude of the region of interest
    lon_min -- the minimum longitude of the region of interest
    lon_max -- the maximum longitude of the region of interest

    Returns:
    --------
    corrected_cube_dewpointtemperatureC -- the processed cube containing the corrected 2m dewpoint temperature in Celsius
    '''
    ofname_dewpointC = f'{path}/timezone_corrected/2m_dewpoint_temperature_Celsius/era5-land_dewpoint_temperature_Celsius_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_dewpointC):
        corrected_cube_dewpointtemperatureC = iris.load_cube(ofname_dewpointC)
    else:
        print(f'Processing dewpoint temperature Celsius for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        ifname_dewpointtemperatureK = f'{path}/raw/2m_dewpoint_temperature/era5-land_hourly_2m_dewpoint_temperature_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
        if file_exist(ifname_dewpointtemperatureK):
            cube_2m_dewpointtemperatureC = iris.load_cube(ifname_dewpointtemperatureK)
        else:
            raise FileNotFoundError(f"Input file not found: {ifname_dewpointtemperatureK}")
        cube_2m_dewpointtemperatureC = cube_2m_dewpointtemperatureC.intersection(latitude=(lat_min, lat_max), longitude=(lon_min, lon_max))
        corrected_cube_dewpointtemperatureC = convert_timezone(cube_2m_dewpointtemperatureC, timezone_offset)
        corrected_cube_dewpointtemperatureC.convert_units('celsius') 
        corrected_cube_dewpointtemperatureC = add_hour_dim(corrected_cube_dewpointtemperatureC)
        corrected_cube_dewpointtemperatureC = add_year_dim(corrected_cube_dewpointtemperatureC)
        corrected_cube_dewpointtemperatureC = add_month_dim(corrected_cube_dewpointtemperatureC)
        save_cube(corrected_cube_dewpointtemperatureC, ofname_dewpointC)
    return corrected_cube_dewpointtemperatureC

def process_2m_temperature_Celsius(path, corrected_cube_2m_temperatureK, day):
    '''
    Process the 2m temperature in Celsius by converting from Kelvin and saving the result.

    Inputs:
    -------
    path -- the base path where the data is stored
    corrected_cube_2m_temperatureK -- the cube containing the corrected 2m temperature in Kelvin
    day -- the day for which to process the data (used for naming the output file)

    Returns:
    --------
    corrected_cube_2m_temperatureC -- the processed cube containing the corrected 2mtemperature in Celsius
    '''
    ofname_2m_temperatureC = f'{path}/timezone_corrected/2m_temperature_Celsius/era5-land_2m_temperature_Celsius_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_2m_temperatureC):
        corrected_cube_2m_temperatureC = iris.load_cube(ofname_2m_temperatureC)
    else:
        print(f'Processing 2m_temperature_Celsius for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        corrected_cube_2m_temperatureC = corrected_cube_2m_temperatureK.copy()
        corrected_cube_2m_temperatureC.convert_units('celsius')
        save_cube(corrected_cube_2m_temperatureC, ofname_2m_temperatureC)
    return corrected_cube_2m_temperatureC


def process_relative_humidity_percent(path, corrected_cube_2m_temperatureC,
                                      corrected_cube_dewpointtemperature, day):
    '''
    Process the relative humidity in percent by calculating it from the 2m temperature and
    dewpoint temperature, and saving the result.

    Inputs:
    -------
    path -- the base path where the data is stored
    corrected_cube_2m_temperatureC -- the cube containing the corrected 2m temperature in Celsius
    corrected_cube_dewpointtemperature -- the cube containing the corrected dewpoint temperature in Celsius
    day -- the day for which to process the data (used for naming the output file)
    '''
    ofname_relativehumiditypc = f'{path}/timezone_corrected/relative_humidity_percent/era5-land_relative_humidity_percent_hourly_{day.year:04d}{day.month:02d}{day.day:02d}.nc'
    if file_exist(ofname_relativehumiditypc):
        pass
    else:
        print(f'Processing relative_humidity_percent for {day.day:02d}/{day.month:02d}/{day.year:04d}')
        corrected_cube_relativehumiditypc = corrected_cube_2m_temperatureC.copy()
        es_cube = calculate_absolute_vapour_pressure(path,
                                                     corrected_cube_dewpointtemperature,
                                                     day)
        svp_cube = calculate_saturation_vapour_pressure(path, corrected_cube_2m_temperatureC,
                                                        day)
        corrected_cube_relativehumiditypc.data = (es_cube.data / svp_cube.data) * 100
        corrected_cube_relativehumiditypc.long_name = "relative humidity"
        corrected_cube_relativehumiditypc.var_name = "RH"
        corrected_cube_relativehumiditypc.units = "%"
        save_cube(corrected_cube_relativehumiditypc, ofname_relativehumiditypc)
    

def extract_data(path, start_day, start_month, start_year, end_day, end_month, end_year, timezone_offset,
                 lat_min, lat_max, lon_min, lon_max):
    '''
    Extract and process the 2m temperature, dewpoint temperature, and relative humidity data from
    era5-land for the specified date range and timezone offset.

    Inputs:
    -------
    path -- the base path where the data is stored
    start_day -- the starting day ofthe date range (1-31)
    start_month -- the starting month of the date range (1-12)
    start_year -- the starting year of the date range (e.g. 2020)
    end_day -- the ending day of the date range (1-31)
    end_month -- the ending month of the date range (1-12)
    end_year -- the ending year of the date range (e.g. 2020)
    timezone_offset -- the timezone offset to apply to the data (e.g. 3 for GMT+3)
    lat_min -- the minimum latitude of the region of interest
    lat_max -- the maximum latitude of the region of interest
    lon_min -- the minimum longitude of the region of interest
    lon_max -- the maximum longitude of the region of interest
    '''
    all_days= pd.date_range(start=datetime(start_year, start_month, start_day), end=datetime(end_year, end_month, end_day), freq='D')
    for day in all_days:

        corrected_cube_2m_temperatureK = process_2m_temperature_Kelvin(path, day, timezone_offset, lat_min,
                                                                       lat_max, lon_min, lon_max)
        corrected_cube_2m_temperatureC = process_2m_temperature_Celsius(path,
                                                                        corrected_cube_2m_temperatureK,
                                                                        day)
        corrected_cube_dewpointtemperature = process_dewpoint_temperature_Celsius(path, day, timezone_offset,
                                                                                  lat_min, lat_max, lon_min,
                                                                                  lon_max)
        process_relative_humidity_percent(path, corrected_cube_2m_temperatureC,
                                          corrected_cube_dewpointtemperature, day)
    print('Data extraction and processing complete.')

if __name__ == "__main__":

    path = '/data/scratch/catherine.bradshaw/ERA5-Land/hourly/'
    start_day = 1
    start_month = 3
    start_year = 2025
    end_day = 31
    end_month = 3
    end_year = 2025
    timezone_offset = 3 # e.g. Limpopo = GMT+2, Guangdong GMT+8
    lat_min = 0.85
    lat_max = 5.50
    lon_min = 33.95
    lon_max = 36.75
    extract_data(path, start_day, start_month, start_year, end_day, end_month, end_year, timezone_offset,
                 lat_min, lat_max, lon_min, lon_max)

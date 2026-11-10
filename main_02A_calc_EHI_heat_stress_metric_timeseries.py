import pandas as pd
import calc_EHI_luromps2022 as luromps2022
import numpy as np

'''
This script calculates the heat stress metrics from a timeseries of temperature and relative
humidity data.
It loads the data, applies the necessary calculations to compute the heat stress metrics,
and saves the output as a new .csv file.
Note:
- The heat stress metrics calculated in this script include the EHI from Lu and Romps 2022
    and the HUMIDEX from Masterton and Richardson 1979.
- The script assumes that the input data is available in the specified path and follows the
    expected format (i.e. a .csv file with 'temperature' and 'relative_humidity' columns).

'''


def dewpoint_from_t_rh(T_c, RH, a=17.625, b=243.04):
    """
    Calculate the dew point temperature (°C) from temperature (°C) and relative humidity (%)
    using the Magnus formula.

    Inputs:
    -------
    T_c -- temperature in degrees Celsius
    RH -- relative humidity in percent (0-100)
    a -- Magnus formula constant (default=17.625)
    b -- Magnus formula constant (default=243.04)

    Returns:
    -------
    Dew point temperature in degrees Celsius.
    """
    # Guard against invalid RH values
    RH = np.clip(RH, 1e-6, 100.0)  # avoid log(0)

    gamma = np.log(RH / 100.0) + (a * T_c) / (b + T_c)
    Td_c = (b * gamma) / (a - gamma)
    return Td_c


def es_from_t_rh(df):
    """
    Compute the absolute saturation pressure (hPa) from temperature (°C) and relative humidity (%)
    and add it as a new column to the DataFrame.

    Inputs:
    -------
    df -- a pandas DataFrame containing 'temperature' (°C) and 'relative_humidity' (%) columns.

    Returns:
    -------
    A pandas DataFrame with an additional column 'absolute_saturation_pressure' (hPa)
    representing the absolute saturation pressure calculated from the temperature and
    relative humidity.
    """

    # 1) Dew point (°C)
    df['dewpoint_temperature'] = dewpoint_from_t_rh(df['temperature'], df['relative_humidity'])

    # 2) Vapour pressure (hPa) from dew point
    #    e = 6.11 * exp[ 5417.7530 * (1/273.16 - 1/(Td+273.15)) ]
    #    (Td must be in Kelvin in the denominator term)
    Td_k = df['dewpoint_temperature'] + 273.15
    df['absolute_saturation_pressure'] = 6.11 * np.exp(5417.7530 * (1.0 / 273.16 - 1.0 / Td_k))
    return df
    
def load_data(path):
    '''
    Load the .csv file containing the temperature and relative humidity data

    Inputs:
    -------
    path -- the base path where the data is stored

    Returns:
    -------
    A pandas DataFrame containing the temperature and relative humidity data.
    '''
    fname = f'{path}test_data.csv'
    df = pd.read_csv(fname)
    # calculate es if not already in the dataframe
    if 'absolute_saturation_pressure' not in df.columns:
        df = es_from_t_rh(df)
    if 'temperature_kelvin' not in df.columns:
        df['temperature_kelvin'] = df['temperature'] + 273.15
    if 'relative_humidity_fraction' not in df.columns:
        df['relative_humidity_fraction'] = df['relative_humidity'] / 100.0
    return df

def EHI_LuRomps2022(df):
    """
    Returns the Lu and Romps 2022 heat index from a temperature and relative humidity dataframe.

    Inputs:
    -------
    df -- a pandas DataFrame containing 'temperature_kelvin' (K) and 'relative_humidity_fraction' (0-1) columns.

    Returns:
    -------
    A pandas DataFrame with an additional column 'EHI_LuRomps2022' representing the EHI from
    Lu and Romps 2022 calculated from the temperature and relative humidity.
    """
    df['EHI_LuRomps2022'] = df.apply(lambda row: luromps2022.heatindex(row['temperature_kelvin'], row['relative_humidity_fraction']), axis=1)
    return df

def HUMIDEX_MastertonRichardson1979(df):
    """
    Returns the Masterton and Richardson 1979 humidex from a temperature and absolute saturation
    pressure dataframe.

    Inputs:
    -------
    df -- a pandas DataFrame containing 'temperature' (°C) and 'absolute_saturation_pressure' (hPa)
    columns.

    Returns:
    -------
    A pandas DataFrame with an additional column 'HUMIDEX_MastertonRichardson1979' representing
    the HUMIDEX from Masterton and Richardson 1979 calculated from the temperature and
    absolute saturation pressure.
    """
    df['HUMIDEX_MastertonRichardson1979'] = df['temperature'] + (0.5555*(df['absolute_saturation_pressure'] - 10.0))
    return df

def run():
    '''
    Main function to run the heat stress metric calculations for a specified date range.
    '''
    df = load_data(path)
    EHI_LuRomps2022(df)
    HUMIDEX_MastertonRichardson1979(df)
    df.to_csv(f'{path}test_data_with_heat_indices.csv', index=False)
    print('Heat index calculation complete.')


if __name__ == "__main__":

    path = '/data/scratch/catherine.bradshaw/timeseries/'
    run()
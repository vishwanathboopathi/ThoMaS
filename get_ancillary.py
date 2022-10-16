import xarray as xr
import cdsapi
import numpy as np
import pandas as pd
import os
import math
from pysolar.solar import *
import datetime
import ephem
import configparser
import decimal

'''Retrieve, from several sources, ancillary information (astronomical, meteorological, biogeophysical) corresponding to
a given time stamp in UTC and lat-lon pair.

1) Sun position: from pysolar. https://pypi.org/project/pysolar/

2) Sun-Earth distance: from pyephem. https://pypi.org/project/pyephem/

3) Meteorological information: from ECMWF ERA5 reanalysis single level dataset (1959-present)
See: https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=form

4) Atmospheric composition information (including aerosol optical depth, ozone, NOx): from ECMWF EAC4 reanalysis dataset (2003-present)
No uncertainty estimation is available for this dataset.
See: https://ads.atmosphere.copernicus.eu/cdsapp#!/dataset/cams-global-reanalysis-eac4?tab=overview

To be available to retrieve 3. and 4., you must obtain the respective url's and keys (and to do that, must register both to 'CDS' and 'ADS'):

For 3:
https://cds.climate.copernicus.eu/api-how-to

For 4:
https://ads.atmosphere.copernicus.eu/api-how-to

Once you obtained these, you must store them at a plain txt file named ".ecmwf_api_config" under your local HOME directory

This file must contain the following lines:

# CDS: obtain url and key at: https://cds.climate.copernicus.eu/api-how-to
[cds]
cds_url: CDS_URL
cds_key: YOUR_CDS_KEY

# ADS: obtain url and key at: https://ads.atmosphere.copernicus.eu/api-how-to
[ads]
ads_url: ADS_URL
ads_key: YOUR_ADS_KEY


'''

def timeStamp2yrMnthDayHrMinSec(timeStamp):
    '''
    gets year, month, day and hour from time stamp in the format yyyy-mm-ddThh:MM:ss
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :return:
    year, month, day, hour, minute, second in string format (with leading zeros)
    '''
    try:
        timeStamp = pd.Timestamp(timeStamp)
    except:
        raise ValueError('Incorrect timeStamp value. Check format and date!')

    year   = str(timeStamp.year)
    month  = '%02d' % timeStamp.month
    day    = '%02d' % timeStamp.day
    hour   = '%02d' % timeStamp.hour
    minute = '%02d' % timeStamp.minute
    second = '%02d' % timeStamp.second

    return year, month, day, hour, minute, second

def solarPosition(lat,lon,timeStamp):
    '''
    Get solar position (local solar zenith and azimuth angles) from latitude, longitude and time in UTC
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :return:
    SZA, a float, the sun zenith angle in degrees
    SAA, a float, the sun azimuth angle in degrees. Positive azimuth estimates correspond to estimates east of north;
    negative estimates, or estimates larger than 180 are west of north.
    '''

    # TEST
    # latitude  = 90
    # longitude = 0
    # timeStamp = '2020-12-21T09:10:01'

    year, month, day, hour, minute, second = timeStamp2yrMnthDayHrMinSec(timeStamp)

    date = datetime.datetime(int(year), int(month), int(day), int(hour), int(minute), int(second), tzinfo=datetime.timezone.utc)

    SZA = 90 - get_altitude(lat, lon, date)
    SAA = get_azimuth(lat, lon, date)

    # These uncertainty values correspond to the standard deviation values (k=1) for solar azimuth and altitude error
    # reported at: https://pysolar.readthedocs.io/en/latest/

    dSZA = 0.0795
    dSAA = 0.0055

    return SZA, SAA, dSZA, dSAA

def sunEarthDistance(timeStamp):
    '''
    Retrieves Sun-Earth distance corresponding to the input time stamp in UTC.
    Follows VSOP87, for wich the uncertainty is constrained to 725 km, according to:
    (https://stackoverflow.com/questions/45548632/uncertainty-of-sun-earth-distance-in-pyephem)
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :return:
    D_SunEarth, a float, Sun-Earth distance (in Astronomical Units) --> ~1AU
    dD_SunEarth, a float, the uncertainty (in Astronomical Units).
    '''

    # TEST
    # timeStamp = '2020-06-21T09:10:01'

    year, month, day, hour, minute, second = timeStamp2yrMnthDayHrMinSec(timeStamp)

    date = datetime.datetime(int(year), int(month), int(day), int(hour), int(minute), int(second), tzinfo=datetime.timezone.utc)

    sun = ephem.Sun()
    sun.compute(date)

    D_SunEarth = sun.earth_distance
    dD_SunEarth = 725*6.6846e-9/np.sqrt(3) # Max uncertainty = 725 km, AU to km factor: 6.6846e-9, k=1 conversion factor: sqrt(3)

    return D_SunEarth,dD_SunEarth

def write_cdsapirc_file(ecmwf_source):
    '''
    Automated definition of the ".cdsapirc file" required to run "cdsapi", according to the "ecmwf source" from where
    the script is intending to obtain data.
    For this workflow:
        ERA5 data are obtained from CDS
        EAC4 data are obtained from ADS
    This function assumes the existence of an ancillary file named ".ecmwf_api_config" located at your HOME dir
    The file must have the following structure:

    [cds]
    cds_url: CDS_URL
    cds_key: YOUR_CDS_KEY

    [ads]
    ads_url: ADS_URL
    ads_key: YOUR_ADS_KEY

    Obtain the CDS_URL and YOUR_CDS_KEY at: https://cds.climate.copernicus.eu/api-how-to
    Obtain the ADS_URL and YOUR_ADS_KEY at: https://ads.atmosphere.copernicus.eu/api-how-to

    :param ecmwf_source: a string, either 'ads' (Atmosphere Data Source) or 'cds' (Climate Data Source)
    :return:
    '''
    homeDir = os.path.expanduser('~')

    ecmwf_api_config = os.path.join(homeDir, '.ecmwf_api_config')
    if not os.path.exists(ecmwf_api_config):
        raise IOError('file not found: %s!' % ecmwf_api_config)

    config = configparser.ConfigParser()
    config.read(ecmwf_api_config)

    with open(os.path.join(homeDir, '.cdsapirc'), 'w') as f:
        f.write('url: ' + config[ecmwf_source][ecmwf_source + '_url'])
        f.write('\n')
        f.write('key: ' + config[ecmwf_source][ecmwf_source + '_key'])
        f.close()

def ECMWF_latLonTimeTags(lat, lon, timeStamp, latRes, lonRes, timeResHours):
    '''
    Retrieve strings to compose the name of the ERA5 product that will be downloaded.
    Retrieve the effective lat and lon (NB: ERA5 "ensembles": products have a spacial resolution of 0.5)
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :return:
    latEff: a float, the effective latitude - i.e. to the closest half degree (ERA5 "ensembles" resolution: 0.5)
    lonEff: a float, the effective latitude - i.e. to the closest half degree (ERA5 "ensembles" resolution: 0.5)
    latLonTagERA5: a string, a tag to indicate the effective lat/lon.
        e.g. for latEff = -19.5, lonEff = 160 --> latLonTagERA5 = E1600S195
        e.g. for latEff = 7, lonEff = -5 --> latLonTagERA5 = W0050N070
    dateTagERA5: a string, a tag to indicate time stamp, to the hour
        e.g. for timeStamp = 2018-02-25T19:00:25 --> 20180225T190000
    '''

    # TEST
    # lat = -34.1
    # lon = -7.3
    # timeStamp = '2021-10-10T10:13:12'
    #
    # latRes = 0.5
    # lonRes = 0.25
    # timeResHours = 3

    # Lat-Lon
    latEff = np.round(lat / latRes) * latRes
    lonEff = np.round(lon / lonRes) * lonRes

    latSigFigures = np.abs(decimal.Decimal(str(latRes)).as_tuple().exponent)
    lonSigFigures = np.abs(decimal.Decimal(str(lonRes)).as_tuple().exponent)

    latLonTagFormat = '%s%0' + str(3 + lonSigFigures) + 'd%s%0' + str(2 + latSigFigures) + 'd'

    latLonTag = latLonTagFormat % (str(int(np.sign(lonEff))).replace('-1', 'W').replace('1', 'E'),
                                   np.abs(lonEff * (10 ** lonSigFigures)),
                                   str(int(np.sign(latEff))).replace('-1', 'S').replace('1', 'N'),
                                   np.abs(latEff * (10 ** latSigFigures)))

    # Time
    year, month, day, hour, minute, second = timeStamp2yrMnthDayHrMinSec(timeStamp)

    timeSec = datetime.datetime(int(year), int(month), int(day), int(hour), int(minute), int(second)).timestamp()
    timeEffSec = np.round(timeSec / (3600 * timeResHours)) * (3600 * timeResHours)

    timeStampEff = str(pd.Timestamp(datetime.datetime.fromtimestamp(timeEffSec))).replace(' ','T')

    dateTag = timeStampEff.replace(':','').replace('-','').replace('T','')

    return latEff,lonEff,timeStampEff,latLonTag,dateTag

def ERA5_download_ensembles(lat, lon, timeStamp, ERA5_product_type, ERA5_variables, pathOut):
    '''
    Performs CDSAPI command to download the required data from ERA5 (dataset "reanalysis-era5-single-levels") in netCDF
    format. It will retrieve the variables in a single space-time point corresponding to

    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss,
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param ERA5_product_type: a string, indicating the type of product to be obtained from ERA5:
        i.   reanalysis
        ii.  ensemble_members
        iii. ensemble_mean
        iv.  ensemble_spread
        For more information, please check: https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels-monthly-means-preliminary-back-extension?tab=overview
    :param ERA5_variables: a list, with the variables of interest
    :param pathOut: full path to output, a netCDF file with the requested variables.
    :return:
    '''
    if os.path.exists(pathOut):
        pass
    else:
        year, month, day, hour, _, _ = timeStamp2yrMnthDayHrMinSec(timeStamp)
        if int(year) < 1959:
            print('ERA5 dataset not available before 1959, skipping')
        else:
            try:
                c = cdsapi.Client(timeout=5)
                c.retrieve(
                    'reanalysis-era5-single-levels',
                    {
                        'product_type': ERA5_product_type,
                        'format'  : 'netcdf',
                        'area'    : [lat, lon, lat, lon],
                        'time'    : '%s:00' % hour,
                        'day'     : day,
                        'month'   : month,
                        'year'    : year,
                        'variable': list(ERA5_variables.keys())
                    },
                    target=pathOut)
            except:
                print('ERA5 meteorological data could not be retrieved. Check inputs.')


def EAC4_download_ensembles(lat, lon, timeStamp, EAC4_variables, pathOut):
    '''
    Performs CDSAPI command to download the required data from EAC4 (dataset "cams-global-reanalysis-eac4") in netCDF
    format. It will retrieve the variables in a single space-time point corresponding to

    For more information, please check: https://ads.atmosphere.copernicus.eu/cdsapp#!/dataset/cams-global-reanalysis-eac4?tab=overview

    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss,
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East

    :param EAC4_variables: a list, with the variables of interest
    :param pathOut: full path to output, a netCDF file with the requested variables.
    :return:
    '''

    if os.path.exists(pathOut):
        pass
    else:
        year, month, day, hour, _, _ = timeStamp2yrMnthDayHrMinSec(timeStamp)
        if int(year) < 2003:
            print('EAC4 dataset not available before 2003, skipping')
        else:
            try:
                c = cdsapi.Client(timeout=5)
                c.retrieve(
                    'cams-global-reanalysis-eac4',
                    {
                        'format': 'netcdf',
                        'variable': list(EAC4_variables.keys()),
                        'date': '%s-%s-%s/%s-%s-%s' % (year, month, day, year, month, day),
                        'time': '%s:00' % (hour,),
                        'area': [lat, lon, lat, lon],
                    },
                    pathOut)
            except:
                print('EAC4 atmospheric data could not be retrieved. Check inputs.')

def get_ancillary_main(lat, lon, timeStamp, pathAncillary):
    '''
    Retrieves ancillary
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :param pathAncillary:a string, /full/path/to/where_you_wish_to_store_the_ECMWF_netcdfs
    :return:
    ancillary: a dictionary, organised as:
        --> variable
            --> value
            --> units
            --> description
        --> variable absolute uncertainty (k=1), var_unc
            --> value
            --> units
            --> description
    '''

    ancillary = {}

    #################### Sun position ####################
    SZA, SAA, dSZA, dSAA = solarPosition(lat,lon,timeStamp)

    ancillary['SZA_pysolar'] = {}
    ancillary['SZA_pysolar']['value'] = SZA
    ancillary['SZA_pysolar']['units'] = 'Degrees'
    ancillary['SZA_pysolar']['long_name'] = 'Local solar zenith angle. SZA = 0 --> Sun at zenith. SZA>90 --> Sun below horizon.'
    ancillary['SZA_pysolar']['source'] = 'pysolar. https://pypi.org/project/pysolar/'

    ancillary['SZA_pysolar_unc'] = {}
    ancillary['SZA_pysolar_unc']['value'] = dSZA
    ancillary['SZA_pysolar_unc']['units'] = 'Degrees'
    ancillary['SZA_pysolar_unc']['long_name'] = 'Uncertainty (k=1) of solar zenith angle.'
    ancillary['SZA_pysolar_unc']['source'] = 'pysolar. https://pypi.org/project/pysolar/'

    ancillary['SAA_pysolar'] = {}
    ancillary['SAA_pysolar']['value'] = SAA
    ancillary['SAA_pysolar']['units'] = 'Degrees'
    ancillary['SAA_pysolar']['long_name'] = 'Local solar azimuth angle. SAA = 0 --> Sun at North. SZA=90 --> Sun at East.'
    ancillary['SAA_pysolar']['source'] = 'pysolar. https://pypi.org/project/pysolar/'

    ancillary['SAA_pysolar_unc'] = {}
    ancillary['SAA_pysolar_unc']['value'] = dSAA
    ancillary['SAA_pysolar_unc']['units'] = 'Degrees'
    ancillary['SAA_pysolar_unc']['long_name'] = 'Uncertainty (k=1) of solar azimuth angle.'
    ancillary['SAA_pysolar_unc']['source'] = 'pysolar. https://pypi.org/project/pysolar/'

    #################### Sun-Earth distance ####################

    D_SunEarth,dD_SunEarth = sunEarthDistance(timeStamp)

    ancillary['D_SunEarth'] = {}
    ancillary['D_SunEarth']['value'] = D_SunEarth
    ancillary['D_SunEarth']['units'] = 'AU'
    ancillary['D_SunEarth']['long_name'] = 'Sun-Earth distance (Astronmical units)'
    ancillary['D_SunEarth']['source'] = 'pyephem. https://pypi.org/project/pyephem/'

    ancillary['D_SunEarth_unc'] = {}
    ancillary['D_SunEarth_unc']['value'] = dD_SunEarth
    ancillary['D_SunEarth_unc']['units'] = 'AU'
    ancillary['D_SunEarth_unc']['long_name'] = 'Uncertainty (k=1) of Sun-Earth distance (Astronmical units)'
    ancillary['D_SunEarth_unc']['source'] = 'pyephem. https://pypi.org/project/pyephem/'

    #################### ERA5 ####################
    pathERA5 = os.path.join(pathAncillary, 'ERA5')
    if not os.path.exists(pathERA5):
        os.mkdir(pathERA5)

    ERA5_product_types = ['ensemble_mean', 'ensemble_spread']
    ERA5_variables = {  '10m_u_component_of_wind':'u10',
                        '10m_v_component_of_wind':'v10',
                        'mean_wave_direction': 'mwd',
                        'mean_wave_period': 'mwp',
                        'significant_height_of_combined_wind_waves_and_swell': 'swh',
                        '2m_temperature':'t2m',
                        'sea_surface_temperature': 'sst',
                        'mean_sea_level_pressure':'msl',
                        'surface_pressure': 'sp',
                        'total_cloud_cover':'tcc',
                        'total_precipitation':'tp'}

    ERA5nc = {}

    # Check https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview for ensemble_members
    latRes = 0.5
    lonRes = 0.5
    timeResHours = 3

    for ERA5_product_type in ERA5_product_types:

        latEff,lonEff,timeStampEff,latLonTag,dateTag = ECMWF_latLonTimeTags(lat, lon, timeStamp, latRes, lonRes, timeResHours)

        pathOut = os.path.join(pathERA5, 'ERA5_%s_%s_%s.nc' % (latLonTag, dateTag, ERA5_product_type))

        # Put the correct url and key in the ~/.cdsapirc file
        # NB: Both ERA5_download_ensembles and EAC4_download_ensembles request an url and a key from ~/.cdsapirc but
        # these are different (ERA5 is hosted in cds, EAC4 in ads). Hence this file has to be overwritten every time...
        write_cdsapirc_file('cds')

        ERA5_download_ensembles(latEff, lonEff, timeStampEff, ERA5_product_type, ERA5_variables, pathOut)

        try:
            ERA5nc[ERA5_product_type] = xr.open_dataset(pathOut,engine='netcdf4')
            ERA5_flag = True
        except:
            ERA5_flag = False
            print('ERA5 data missing. Skipping...')
            continue
    if ERA5_flag:
        try:
            ## ERA5: Wind
            U10  = ERA5nc['ensemble_mean'  ][ERA5_variables['10m_u_component_of_wind']].values[0][0][0]
            dU10 = ERA5nc['ensemble_spread'][ERA5_variables['10m_u_component_of_wind']].values[0][0][0]
            V10  = ERA5nc['ensemble_mean'  ][ERA5_variables['10m_v_component_of_wind']].values[0][0][0]
            dV10 = ERA5nc['ensemble_spread'][ERA5_variables['10m_v_component_of_wind']].values[0][0][0]

            # ERA5: Wind speed:
            ancillary['10m_windSpeed'] = {}
            ancillary['10m_windSpeed']['value'] = np.sqrt(U10 ** 2 + V10 ** 2)
            ancillary['10m_windSpeed']['units'] = 'm.s-1'
            ancillary['10m_windSpeed']['long_name'] = 'Horizontal wind speed at 10 m from surface.'
            ancillary['10m_windSpeed']['source'] = 'ERA5 (ECMWF). https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview'

            # ERA5: Wind speed, uncertainty:
            ancillary['10m_windSpeed_unc'] = {}
            ancillary['10m_windSpeed_unc']['value'] = np.sqrt((U10 * dU10) ** 2 + (V10 * dV10) **2) / ancillary['10m_windSpeed']['value']
            ancillary['10m_windSpeed_unc']['units'] = 'm.s-1'
            ancillary['10m_windSpeed_unc']['long_name'] = 'Uncertainty (k=1) of horizontal wind speed at 10 m from surface.'
            ancillary['10m_windSpeed_unc']['source'] = 'ERA5 (ECMWF). https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview'

            # ERA5: Wind direction:
            ancillary['10m_windDir'] = {}
            ancillary['10m_windDir']['value']  = 360 * (1 - np.heaviside(-U10, 1)) + math.atan2(-U10, -V10) * 180 / np.pi
            ancillary['10m_windDir']['units'] = 'Degrees'
            ancillary['10m_windDir']['long_name'] = 'Horizontal wind direction (degrees) at 10 m from surface. [0: wind blowing from South to North. 90: wind blowing from West to East]'
            ancillary['10m_windDir']['source'] = 'ERA5 (ECMWF). https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview'

            # ERA5: Wind direction:
            ancillary['10m_windDir_unc'] = {}
            ancillary['10m_windDir_unc']['value']  = 180 / np.pi * (np.sqrt((U10 * dV10) ** 2 + (V10 * dU10) ** 2)) / (ancillary['10m_windSpeed']['value'] ** 2)
            ancillary['10m_windDir_unc']['units'] = 'Degrees'
            ancillary['10m_windDir_unc']['long_name'] = 'Uncertainty (k=1) of horizontal wind direction (degrees) at 10 m from surface.'
            ancillary['10m_windDir_unc']['source'] = 'ERA5 (ECMWF). https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview'

            for ERA5_variable,shortName in ERA5_variables.items():
                for (ERA5_product_type,tags) in {'ensemble_mean':['', ''],'ensemble_spread':['_unc', 'Uncertainty (k=1) of ']}.items():
                    var = ERA5nc[ERA5_product_type][shortName]
                    ancillary[ERA5_variable + tags[0]] = {}
                    ancillary[ERA5_variable + tags[0]]['value'] = var.values[0][0][0]
                    ancillary[ERA5_variable + tags[0]]['units'] = var.units
                    ancillary[ERA5_variable + tags[0]]['long_name']  = tags[1] + var.long_name
                    ancillary[ERA5_variable + tags[0]]['source'] = 'ERA5 (ECMWF). https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview'
        except:
            print('Problem processing ERA5 data. Skipping...')
    #################### EAC4 ####################
    pathEAC4 = os.path.join(pathAncillary, 'EAC4')
    if not os.path.exists(pathEAC4):
        os.mkdir(pathEAC4)


    EAC4_variables = {
    'total_aerosol_optical_depth_469nm' :'aod469',
    'total_aerosol_optical_depth_550nm' :'aod550',
    'total_aerosol_optical_depth_670nm' :'aod670',
    'total_aerosol_optical_depth_865nm' :'aod865',
    'total_aerosol_optical_depth_1240nm':'aod1240',
    'black_carbon_aerosol_optical_depth_550nm'  :'bcaod550',
    'dust_aerosol_optical_depth_550nm'          :'duaod550',
    'organic_matter_aerosol_optical_depth_550nm':'omaod550',
    'sea_salt_aerosol_optical_depth_550nm'      :'ssaod550',
    'sulphate_aerosol_optical_depth_550nm'      :'suaod550',
    'particulate_matter_1um'  :'pm1',
    'particulate_matter_2.5um':'pm2p5',
    'particulate_matter_10um' :'pm10',
    'total_column_ozone'               :'gtco3',
    'total_column_sulphur_dioxide'     :'tcso2',
    'total_column_water_vapour'        :'tcwv',
    'total_column_carbon_monoxide'     :'tcco',
    'total_column_nitrogen_dioxide'    :'tcno2',
    'total_column_nitrogen_monoxide'   :'tc_no',
    'total_column_methane'             :'tc_ch4',
    'total_column_ethane'              :'tc_c2h6',
    'total_column_propane'             :'tc_c3h8',
    'total_column_isoprene'            :'tc_c5h8',
    'total_column_formaldehyde'        :'tchcho',
    'total_column_hydrogen_peroxide'   :'tc_h2o2',
    'total_column_hydroxyl_radical'    :'tc_oh',
    'total_column_nitric_acid'         :'tc_hno3',
    'total_column_peroxyacetyl_nitrate':'tc_pan'
    }

    EAC4nc = {}

    # Check https://ads.atmosphere.copernicus.eu/cdsapp#!/dataset/cams-global-reanalysis-eac4
    latRes = 0.75
    lonRes = 0.75
    timeResHours = 3

    latEff, lonEff, timeStampEff, latLonTag, dateTag = ECMWF_latLonTimeTags(lat, lon, timeStamp, latRes, lonRes, timeResHours)

    pathOut = os.path.join(pathEAC4, 'EAC4_%s_%s.nc' % (latLonTag, dateTag))

    # Put the correct url and key in the ~/.cdsapirc file
    # NB: Both ERA5_download_ensembles and EAC4_download_ensembles request an url and a key from ~/.cdsapirc but
    # these are different (ERA5 is hosted in cds, EAC4 in ads). Hence this file has to be overwritten every time...
    write_cdsapirc_file('ads')

    EAC4_download_ensembles(latEff, lonEff, timeStampEff, EAC4_variables, pathOut)

    try:
        EAC4nc['reanalysis'] = xr.open_dataset(pathOut,engine='netcdf4')
        EAC4_flag = True
    except:
        EAC4_flag = False
        print('EAC4 data missing. Skipping...')

    if EAC4_flag:
        try:
            for EAC4_variable, shortName in EAC4_variables.items():
                var = EAC4nc['reanalysis'][shortName]
                ancillary[EAC4_variable] = {}
                ancillary[EAC4_variable]['value']      = var.values[0][0][0]
                ancillary[EAC4_variable]['units']      = var.units
                ancillary[EAC4_variable]['long_name']  = var.long_name
                ancillary[EAC4_variable]['source']     = 'EAC4 (ECMWF). https://ads.atmosphere.copernicus.eu/cdsapp#!/dataset/cams-global-reanalysis-eac4?tab=overview'
        except:
            print('Problem processing EAC4 data. Skipping...')


    return ancillary

def get_ancillary_batch(insitu_data, pathAncillary):
    '''
    Get ancillary data in batch mode (for many statiions)

    :param insitu_data: a pd.DataFrame, must contain columns 'lat', 'lon', 'acquisition_time' (this one in format 'yyyy-mm-ddThh:mm:ss')
    :param pathAncillary:a string, /full/path/to/where_you_wish_to_store_the_ECMWF_netcdfs
    :return:
    ancillary_allStations: a pd.DataFrame, containing the retreived ancillary info for all the stations (rows in insitu_data)
    ancillary_allStations_metadata: a dictionary, metadata for the ancillary fields: units, long_name, source.
    '''

    ancillary_allStations = pd.DataFrame(index=insitu_data.index)
    ancillary_allStations_metadata = {}

    # Check whether lat, lon and acquisition_time are included in insitu_data:
    for mandatory_field in ['lat','lon','acquisition_time']:
        if mandatory_field not in insitu_data:
            raise IOError('%s must be included in the dataframe "insitu_data"!')

    for station, data in insitu_data.iterrows():
        ancillary_station = get_ancillary_main(data['lat'], data['lon'], data['acquisition_time'], pathAncillary)
        for field,v in ancillary_station.items():
            ancillary_allStations.loc[station,field] = v['value']
            if field not in ancillary_allStations_metadata:
                ancillary_allStations_metadata[field] = {}
                ancillary_allStations_metadata[field]['units'    ] = ancillary_station[field]['units']
                ancillary_allStations_metadata[field]['long_name'] = ancillary_station[field]['long_name']
                ancillary_allStations_metadata[field]['source'   ] = ancillary_station[field]['source']

    return ancillary_allStations,ancillary_allStations_metadata


# TEST
# if __name__ == '__main__':
#     lat = 70
#     lon = -58
#     timeStamp = '2020-11-15T12:00:00'
#     pathAncillary = '/path/to/ancillary'
#
#     ancillary = get_ancillary_main(lat, lon, timeStamp, pathAncillary)
#     print(ancillary)

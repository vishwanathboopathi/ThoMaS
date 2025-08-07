import matplotlib.pyplot as plt
import xarray as xr
import numpy as np
import datetime
import os
import cdsapi
import pandas as pd
import math
import configparser
import decimal
import glob

import workflow_common as wfc

'''Retrieve RH corresponding to
a given time stamp in UTC and lat-lon pair, with a resolution of 0.5x0.5 and 1 hour.

Meteorological information: from ECMWF ERA5 reanalysis single level dataset (1959-present)
See: https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=form

API key and url:
https://cds.climate.copernicus.eu/api-how-to

Once you obtained this, you must store them at a plain txt file named ".ecmwf_api_config.txt" under your local HOME directory

This file must contain the following lines:

# CDS: obtain url and key at: https://cds.climate.copernicus.eu/api-how-to
[cds]
cds_url: CDS_URL
cds_key: YOUR_CDS_KEY

'''

def write_cdsapirc_file(ecmwf_source):
    '''
    Automated definition of the ".cdsapirc file" required to run "cdsapi", according to the "ecmwf source" from where
    the script is intending to obtain data.
    For this workflow:
        ERA5 data are obtained from CDS
        EAC4 data are obtained from ADS
    This function assumes the existence of an ancillary file named ".ecmwf_api_config.txt" located at your HOME dir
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

    ecmwf_api_config = os.path.join(homeDir, '.ecmwf_api_config.txt')
    if not os.path.exists(ecmwf_api_config):
        raise IOError('file not found: %s!' % ecmwf_api_config)

    config = configparser.ConfigParser()
    config.read(ecmwf_api_config)

    with open(os.path.join(homeDir, '.cdsapirc'), 'w') as f:
        f.write('url: ' + config[ecmwf_source][ecmwf_source + '_url'])
        f.write('\n')
        f.write('key: ' + config[ecmwf_source][ecmwf_source + '_key'])
        f.close()

def ECMWF_latLonTimeTags(lat, lon, timeStamp):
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
    latEff = round(lat * 2) / 2
    lonEff = round(lon * 2) / 2

    latNumDecimal = 3
    lonNumDecimal = 3

    latLonTagFormat = '%s%0' + str(3 + lonNumDecimal) + 'd%s%0' + str(2 + latNumDecimal) + 'd'

    latLonTag = latLonTagFormat % (str(int(np.sign(lonEff))).replace('-1', 'W').replace('1', 'E'),
                                   np.abs(lonEff * (10 ** lonNumDecimal)),
                                   str(int(np.sign(latEff))).replace('-1', 'S').replace('1', 'N'),
                                   np.abs(latEff * (10 ** latNumDecimal)))

    # Time
    year, month, day, hour, _, _ = wfc.timeStamp2yrMnthDayHrMinSec(timeStamp)

    timeSec = datetime.datetime(int(year), int(month), int(day), int(hour), 0, 0).timestamp()
    timeEffSec = int(np.round(timeSec / 3600) * 3600)

    timeStampEff = str(pd.Timestamp(datetime.datetime.fromtimestamp(timeEffSec))).replace(' ','T')

    dateTag = timeStampEff.replace(':','').replace('-','').replace('T','')

    return latEff,lonEff,timeStampEff,latLonTag,dateTag

def get_RH(lat, lon, timeStamp, pressure_levels, pathOut):
    '''
    Performs CDSAPI command to download the required data from ERA5 (dataset "reanalysis-era5-single-levels") in netCDF
    format. It will retrieve RH (ensemble_mean) in a single space-time point corresponding to

    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss,
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param ERA5_product_type: a string, indicating the type of product to be obtained from ERA5:
    :param pathOut: full path to output, a netCDF file with the requested variables.
    :return:
    '''
    if os.path.exists(pathOut):
        pass
    else:
        year, month, day, hour, minute, _ = wfc.timeStamp2yrMnthDayHrMinSec(timeStamp)
        if int(year) < 1959:
            print('ERA5 dataset not available before 1959, skipping')
        else:
            try:
                c = cdsapi.Client(timeout=5)
                c.retrieve('reanalysis-era5-pressure-levels',{
                            'product_type': 'reanalysis',
                            'format': 'netcdf',
                            'variable': 'relative_humidity',
                            'pressure_level': [str(p) for p in pressure_levels],
                            'time' : '%s:00' % (hour),
                            'day'  : day,
                            'month': month,
                            'year' : year,
                            'area' : [lat, lon, lat, lon],},target=pathOut)
            except:
                print('ERA5 meteorological data could not be retrieved. Check inputs.')

def get_ancillary_main(lat, lon, timeStamp, pressure_levels, pathAncillary):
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

    if not os.path.exists(pathAncillary):
        os.mkdir(pathAncillary)

    #################### ERA5 ####################
    pathERA5 = os.path.join(pathAncillary, 'ERA5')
    if not os.path.exists(pathERA5):
        os.mkdir(pathERA5)

    # lat lon and time rounded, since queries to ECMWF have to coincide with their nodes:
    #   lat = 0.5 deg
    #   lon = 0.5 deg
    #   time = 1 hour
    latEff,lonEff,timeStampEff,latLonTag,dateTag = ECMWF_latLonTimeTags(lat, lon, timeStamp)

    # Name of the outputted ERA5
    pathOut = os.path.join(pathERA5, 'ERA5_%s_%s_ensemble_mean.nc' % (latLonTag, dateTag))

    # Put the correct url and key in the ~/.cdsapirc file
    # NB: Both get_RH and EAC4_download_ensembles request an url and a key from ~/.cdsapirc but
    # these are different (ERA5 is hosted in cds, EAC4 in ads). Hence this file has to be overwritten every time...
    write_cdsapirc_file('cds')

    if not os.path.exists(pathOut):
        # Call to ECMWF with rounded lat lon and time
        get_RH(latEff, lonEff, timeStampEff, pressure_levels, pathOut)

    try:
        ancillary = xr.open_dataset(pathOut,engine='netcdf4')['r']
    except:
        ancillary = None

    return ancillary

def MDB_RH(MDB, pressure_levels, pathAncillary, process_Str):
    '''
    MDB =  an xarray dataset, containing the info from the MDB
    pressure_levels = the pressure levels in integers
    pathAncillary = path to ancillary ECMWF/ERA5 ancillary info
    '''

    record = list(MDB['satellite_id'].values)
    recordStr = 'satellite_id'
    recordTime = list(MDB['satellite_time'].values)

    Nr = len(record)

    # BUG FIX... solve issue with MDB for Ieodo with only one station and incorrectly indexed...
    if not 'satellite_id' in MDB.coords:
        MDB = MDB.assign_coords(satellite_id=record)

    for geo_coord in ['latitude', 'longitude']:
        if 'satellite_id' not in MDB['satellite_' + geo_coord].dims:
            if Nr > 1:
                raise ValueError('Your satellite_%s is missing a coordinate...' % geo_coord)

            geo_coord_vals = MDB['satellite_%s' % geo_coord].values
            geo_coord_vals_reshaped = geo_coord_vals[np.newaxis, :, :]

            del MDB['satellite_%s' % geo_coord]

            MDB['satellite_%s' % geo_coord] = xr.DataArray(geo_coord_vals_reshaped,
                                                           dims=('satellite_id','rows', 'columns'),
                                                           coords={'satellite_id': record})

    RH_vals = np.zeros((len(pressure_levels),Nr,len(MDB.rows),len(MDB.columns)))
    MDB['satellite_humidity_levels'] = xr.DataArray(RH_vals,
                                                           dims=('pressure_levels',
                                                                 'satellite_id',
                                                                 'rows', 'columns'),
                                                           coords={'pressure_levels': pressure_levels,
                                                                   'satellite_id': record})

    i=0
    for r,t in zip(record,recordTime):

        i=i+1

        print(process_Str)
        print('%f%%' % (100*i/Nr))

        # Get the mean lat and lon of the window and retrieve a constant RH through the window...
        # The variations within these windows are infinitesimal, especially considering that the resolution
        # of the ERA5 dataset is 0.5 x 0.5 deg
        lat = np.nanmean(MDB['satellite_latitude' ].sel({recordStr:r}).values.flatten())
        lon = np.nanmean(MDB['satellite_longitude'].sel({recordStr:r}).values.flatten())

        winSize = len(MDB.rows)

        # Convert seconds since epoch to a datetime object
        # (seconds since epoch: a nightmare and old fashioned format for storing time....)
        dt_object = datetime.datetime.utcfromtimestamp(float(t))
        # Format the datetime object as a string in the specified format
        timeStamp = dt_object.strftime('%Y-%m-%dT%H:%M:%S')

        # Call to ECMWF/ERA5
        ancillary = get_ancillary_main(lat, lon, timeStamp, pressure_levels, pathAncillary)
        try:
            RH = ancillary.values.flatten()

            RH = RH[:, np.newaxis, np.newaxis]

            RH = np.repeat(RH, winSize, axis=1)
            RH = np.repeat(RH, winSize, axis=2)

        except:
            RH = np.nan

        MDB['satellite_humidity_levels'].loc[{'satellite_id': r}] = RH

    return MDB

def changeRHvalues(path0,pathAncillary,pressure_levels):
    '''
    path0 = where your MDBs are stored
    pathAncillary = where the ERA5 runs will be stored
    pressure levels = a list of pressure levels, in hPa
    '''

    # Read MDB list (those belonging to AERONET)
    # --> as you may have noticed the old MDBs have a lack of coherence in format...
    # e.g. MDB for SPG is indexed according to "record" and not satellite_id, etc...
    MDBlist = glob.glob(os.path.join(path0,'MDB_*AERONET*.nc'))
    MDBlist = [m for m in MDBlist if (('_RH_profile.nc') not in m) and ((m[:-3] + '_RH_profile.nc') not in MDBlist)]

    N = len(MDBlist)

    for m0,MDBfile in enumerate(MDBlist):

        process_Str = 'MDB: %s (%s out of %s)' % (os.path.basename(MDBfile), m0+1, N)

        # Read MDB
        MDB = xr.open_dataset(MDBfile,engine='netcdf4',decode_times=False, decode_timedelta=False)

        # Replace RH
        MDB = MDB_RH(MDB,pressure_levels,pathAncillary,process_Str)

        # Store it under a new name with corresponding suffix e.g. RH975
        wfc.store_netcdf(MDB,MDBfile[:-3] + '_RH_profile.nc')

if __name__ == "__main__":

    # TEST
    # path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/OLD_MDB_L1_full_RH'
    # pathAncillary = os.path.join(path0,'RH_ancillary')
    # pressure_levels = [700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000]

    # TEST number of failed retrievals
    # import xarray as xr
    # import numpy as np
    # import glob
    # import os
    #
    # path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/OLD_MDB_L1_full_RH'
    #
    # mdbs = sorted(glob.glob(os.path.join(path0, '*RH_profile*')))
    #
    # for mdbPath in mdbs:
    #     sensor = os.path.basename(mdbPath).split('_')[1]
    #     station = mdbPath.split('_AERONET_')[1].split('_RH_p')[0]
    #
    #     mdb = xr.open_dataset(mdbPath, engine='netcdf4', decode_times=False)
    #
    #     N = len(mdb.satellite_id)
    #
    #     nans = np.sum(np.isnan(mdb['satellite_humidity_levels'].values[0, :, 0, 0]))
    #     print('%s/%i, %s, %s' % (nans, N, station, sensor))

    changeRHvalues(path0,pathAncillary,pressure_levels)

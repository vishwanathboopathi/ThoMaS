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

import workflow_common as wfc

'''
Draft script to transform MDB in new format to old format.
'''

def check_NaN_detectors(test_MDB, test_variable, quality_flags):
    if np.any(np.isnan(test_MDB[test_variable])):
        try:
            invalid_bit_index = np.where(np.array([flag.lower() for flag in test_MDB[quality_flags].flag_meanings.split(' ')]) == 'invalid')[0].item()
        except:
            raise ValueError('INVALID flag missing from flag list!')
        invalid_bit = test_MDB[quality_flags].flag_masks[invalid_bit_index]
        invalid_flag = test_MDB[quality_flags].sel({'rows': 0}) & invalid_bit > 0
        check_NaN_detector = np.any(np.isnan(test_MDB[test_variable].isel({'satellite_bands': 0})) & ~invalid_flag)
        if check_NaN_detector:
            raise ValueError('NaN values found in %s where INVALID flag is not raised!' % test_variable)

def insitu_transform(insitu_old_shape, M0,fill=-999):
    '''
    Transform insitu-related variables from new to old format
    param: insitu_old_shape, a np.array of strings, containing how matchup ids are reshuffled following
           the old format indexation, i.e. (satellite_id,insitu_id), the insitu being ordered in increasing
           temporal difference.
    param: M0, a xr.dataArray containing the insitu data ordered according to matchup pairs (new format).
    param: fill, a float. It's the fill value to be assigned in the old formatted MDB.. default: -999

    returns:
    M, a xr.dataArray containing the insitu data indexed according to the old format
    '''

    # define the output (np.array)
    M_array = np.zeros(np.shape(insitu_old_shape),dtype=M0.dtype)
    M_array[:] = fill

    # Convert to xr and assign values
    M = xr.DataArray(M_array, dims=['satellite_id', 'insitu_id'])
    for s in range(M_array.shape[0]):
        for i in range(M_array.shape[1]):
            mu = insitu_old_shape[s, i]
            if mu:
                try:
                    M.loc[{'satellite_id': s, 'insitu_id': i}] = M0.sel({'matchup_id': mu}).values
                except:
                    M.loc[{'satellite_id': s, 'insitu_id': i}] = M0.sel({'matchup_id_all': mu}).values
            else:
                continue

    return M

def insitu_transform_bands(insitu_old_shape, M0,bandsStr,bands,fill=-999):
    '''
    Transform new-formatted (spectral) insitu data array (M0) to old format (M).
    param: insitu_old_shape, a np.array containing info on the correspondence between new and old indexation
        new inexation: matchup pairs
        old indexation: indexed by satellite id and matching (60 max) in situ.
                        The in situ are ordered from closest to farthest in time..
    param: M0, a xr.dataArray, containing the insitu variable in the new format.
    param: bandsStr, a string, the name of the band dimension in the old format.
    param: bands, a np.array, containing the bands (nm).
    param: fill, a float. It's the fill value to be assigned in the old formatted MDB.. default: -999

    returns:
    M, a xr.dataArray containing the insitu data indexed according to the old format
    '''

    # Initialize the output (np.array)
    M_array = np.zeros((np.shape(insitu_old_shape)[0],len(bands),np.shape(insitu_old_shape)[1]))
    M_array[:] = fill

    # convert to xr.
    M = xr.DataArray(M_array, dims=['satellite_id', 'insitu_bands', 'insitu_id'],
                            coords={'insitu_bands':bands})

    # Fill M according to the old format indexation..
    for s in range(M_array.shape[0]):
        for b0,b in enumerate(bands):
            for i in range(M_array.shape[1]):
                mu = insitu_old_shape[s, i]
                if mu:
                    try:
                        M.loc[{'satellite_id': s, 'insitu_bands': b, 'insitu_id': i}] = M0.sel({'matchup_id': mu, bandsStr:b}).values
                    except:
                        M.loc[{'satellite_id': s, 'insitu_bands': b, 'insitu_id': i}] = -9999
                else:
                    continue

    return M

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
    year, month, day, hour, minute, second = wfc.timeStamp2yrMnthDayHrMinSec(timeStamp)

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
        year, month, day, hour, _, _ = wfc.timeStamp2yrMnthDayHrMinSec(timeStamp)
        if int(year) < 1959:
            print('ERA5 dataset not available before 1959, skipping')
        else:
            try:
                c = cdsapi.Client(timeout=5)
                c.retrieve(
                    'reanalysis-era5-pressure-levels',
                    {
                        'product_type': 'reanalysis',
                        'format': 'netcdf',
                        'variable': 'relative_humidity',
                        'pressure_level': [
                            '1', '2', '3',
                            '5', '7', '10',
                            '20', '30', '50',
                            '70', '100', '125',
                            '150', '175', '200',
                            '225', '250', '300',
                            '350', '400', '450',
                            '500', '550', '600',
                            '650', '700', '750',
                            '775', '800', '825',
                            '850', '875', '900',
                            '925', '950', '975',
                            '1000',
                        ],
                        'time': '%s:00' % hour,
                        'day': day,
                        'month': month,
                        'year': year,
                        'area': [lat, lon, lat, lon],
                    },
                    target=pathOut)
            except:
                print('ERA5 meteorological data could not be retrieved. Check inputs.')

def get_ancillary_main(lat, lon, timeStamp, pathAncillary):
    '''
    Retrieves ancillary information from ECMWF.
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

    #################### ERA5 ####################
    pathERA5 = os.path.join(pathAncillary, 'ERA5')
    if not os.path.exists(pathERA5):
        os.mkdir(pathERA5)

    ERA5_product_types = ['ensemble_mean']
    ERA5_variables = {'relative_humidity':'r'}

    # Check https://cds.climate.copernicus.eu/cdsapp#!/dataset/reanalysis-era5-single-levels?tab=overview for ensemble_members
    latRes = 0.5
    lonRes = 0.5
    timeResHours = 1

    for ERA5_product_type in ERA5_product_types:

        latEff,lonEff,timeStampEff,latLonTag,dateTag = ECMWF_latLonTimeTags(lat, lon, timeStamp, latRes, lonRes, timeResHours)

        pathOut = os.path.join(pathERA5, 'ERA5_%s_%s_%s.nc' % (latLonTag, dateTag, ERA5_product_type))

        # Put the correct url and key in the ~/.cdsapirc file
        # NB: Both ERA5_download_ensembles and EAC4_download_ensembles request an url and a key from ~/.cdsapirc but
        # these are different (ERA5 is hosted in cds, EAC4 in ads). Hence this file has to be overwritten every time...
        write_cdsapirc_file('cds')

        if not os.path.exists(pathOut):
            ERA5_download_ensembles(latEff, lonEff, timeStampEff, ERA5_product_type, ERA5_variables, pathOut)

        try:
            ancillary = xr.open_dataset(pathOut,engine='netcdf4')['r']
        except:
            ancillary = None
    return ancillary

def MDB_RH_at_all_pressure_levels(MDB,pathAncillary):
    '''
    Get RH profiles at "all pressure levels"

    param: MDB, an xr.Dataset, Match-Up DataBase
    param: pathAncillary a string, /full/path/to/ancillary
    '''

    # Define extractions and winSize..
    extractions = MDB.satellite_id
    winSize = len(MDB.rows)

    # Keep old RH at surface
    MDB = MDB.rename({'satellite_humidity': 'satellite_humidity_surface'})

    # Get RH profiles
    createMDB_rh = True
    for extraction in extractions:
        print('Extraction: %s' % int(extraction))
        lat = np.nanmean(MDB['satellite_latitude'].sel({'satellite_id':extraction}).values.flatten())
        lon = np.nanmean(MDB['satellite_longitude'].sel({'satellite_id':extraction}).values.flatten())
        time0 = float(MDB['satellite_time'].sel({'satellite_id': extraction}))

        # Convert seconds since epoch to a datetime object
        dt_object = datetime.datetime.utcfromtimestamp(time0)
        # Format the datetime object as a string in the specified format
        timeStamp = dt_object.strftime('%Y-%m-%dT%H:%M:%S')

        ancillary = get_ancillary_main(lat, lon, timeStamp, pathAncillary)
        rh = ancillary.values.flatten()

        # if True, initialize MDB_rh
        if createMDB_rh:
            satellite_id = MDB.satellite_id
            rows = MDB.rows
            columns = MDB.columns
            pressure_levels = ancillary.level.values

            # New RH at all pressure levels
            MDB_rh = xr.DataArray(np.zeros((len(satellite_id), len(rows), len(columns), len(pressure_levels)), dtype=float),
                                  dims=('satellite_id', 'rows', 'columns', 'pressure_levels'),
                                  coords={'pressure_levels': pressure_levels})

            createMDB_rh = False

        # Multiply along/across window
        rh = np.repeat(rh[np.newaxis, np.newaxis, :], winSize, axis=0)
        rh = np.repeat(rh, winSize, axis=1)

        # Fill variable - per extraction
        MDB_rh.sel({'satellite_id':extraction})[:] = rh

    # add to MDB
    MDB['satellite_humidity'] = MDB_rh
    return MDB

def MDB2MDB_old_format_main_L1(inputFile,outputFile,platform,timeDiff2Zero=False):
    '''
    Main function to convert new- to old-format L1 MDB.

    param: inputFile, a string, /full/path/to/inputfile
    param: outputFile, a string, /full/path/to/outputfile
    param: platform a string, the platform (S3A or S3B).

    returns:
    MDB_out, a xr.dataArray the MDB in the old format...
    '''

    # Open input - new formatted MDB
    MDB_in = xr.open_dataset(inputFile, engine='netcdf4', decode_times=False, decode_timedelta=False).load()

    # Initialise output - old formatted MDB
    MDB_out = xr.Dataset()

    # MOBY: Add calibration status, HARDCODED!...
    if 'MOBY' in MDB_in['SetID'].values:
        deployments = [m[6:9] if s == 'MOBY' else 'notMOBY' for m,s in zip(MDB_in['insitu_stations'].values.flatten(),MDB_in['SetID'].values.flatten())]
        status = np.array([0 if d == '271' else 1 for d in deployments],dtype='uint8')

        MDB_in['insitu_process_status'] = xr.DataArray(status,dims=('matchup_id'))

    # 0. Re-shape satellite products:
    # Define satellite_id as before (sat_ids, integers)
    #   and select matchup_ids not repeating sat_id (mu_ids_sel)
    # sat_ids = !!!a given EXTRACTION and not a given PDU!!!
    mu_ids = MDB_in['matchup_id'].values
    mu_ids_sel = []
    sat_ids0 = []

    for mu_id in mu_ids:
        if mu_id.startswith('Set'):
            sat_id0 = '_'.join([mu_id.split('_')[0], mu_id.split('_')[2]])
        else:
            sat_id0 = mu_id.split('_')[1]
        if sat_id0 not in sat_ids0:
            sat_ids0.append(sat_id0)
            mu_ids_sel.append(mu_id)
    sat_ids = list(range(1, len(sat_ids0) + 1))

    # 1. 'satellite_time' from 'satellite_acquisition_time'
    M = MDB_in['satellite_acquisition_time'].sel({'matchup_id_all':mu_ids_sel})
    M_val = np.zeros(np.shape(M))
    for m0,m in enumerate(M.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M_val[m0] = (dt - datetime.datetime(1970, 1, 1)).total_seconds()
    M[:] = M_val
    M = M.astype(np.float64)
    M = M.rename({'matchup_id_all':'satellite_id'})
    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})
    M.attrs['long_name'] = 'Index with acquisition time (central pixel)'
    M.attrs['units'] = 'Seconds since 1970-1-1'
    MDB_out['satellite_time'] = M

    # 2. 'satellite_PDU' from 'satellite_SatData_name',
    M = MDB_in['satellite_SatData_name'].sel({'matchup_id':mu_ids_sel})
    M = M.rename({'matchup_id':'satellite_id'})
    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})
    M = M.drop('satellite_id',dim=None)
    M.attrs['long_name'] = 'OLCI source PDU name'
    M.attrs['units'] = '-'
    M = M.astype('str')
    MDB_out['satellite_PDU'] = M

    # 3. 'satellite_bands' from 'satellite_ltoa_bands'
    M = MDB_in['satellite_ltoa_bands']
    M = M.rename({'satellite_ltoa_bands':'satellite_bands'})
    M.attrs['long_name'] = 'Sensor nominal central bands'
    M.attrs['units'] = 'nm'
    MDB_out['satellite_bands'] = M

    # 4. 'satellite_Oa01_radiance' from 'satellite_ltoa',
    for b in range(21):

        b0 = '%02d' % (b+1)
        band = MDB_in['satellite_ltoa_bands'].values[int(b0)-1]
        M = MDB_in['satellite_ltoa'].sel({'matchup_id':mu_ids_sel, 'satellite_ltoa_bands': band}).drop_vars('satellite_ltoa_bands')
        M = M.astype(np.float64)
        M = M.rename({'matchup_id':'satellite_id','satellite_rows':'rows','satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})
        del M.attrs['standard-name']
        M.attrs['standard_name'] = 'toa_upwelling_spectral_radiance'
        M.attrs['long_name'] = 'TOA radiance for OLCI acquisition band Oa'
        M.attrs['units'] = 'mW.m-2.sr-1.nm-1'
        M.attrs['valid_min'] = 0.0
        M.attrs['valid_max'] = 65534.0
        M.attrs['ancillary_variables'] = 'Oa%s_radiance_err' % b0
        MDB_out['satellite_Oa%s_radiance' % b0] = M

    # 5. 'satellite_quality_flags' from 'satellite_flags',
    M = MDB_in['satellite_flags'].sel({'matchup_id':mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M.attrs['long_name'] = 'Classification and quality flags'
    del M.attrs['standard-name']
    del M.attrs['units']
    M = M.astype('uint32')
    MDB_out['satellite_quality_flags'] = M

    # 6. 'satellite_atmospheric_temperature_profile' from 'satellite_atmospheric_temperature_profile',
    M = MDB_in['satellite_atmospheric_temperature_profile'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_tie_pressure_levels':'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_temperature'
    M.attrs['long_name'] = 'Air temperature profile'
    M.attrs['units'] = 'K'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 400.0
    M.attrs['ancillary_variables'] = 'reference_pressure_level'
    MDB_out['satellite_atmospheric_temperature_profile'] = M

    # 7. 'satellite_horizontal_wind' from 'satellite_wind',
    M = MDB_in['satellite_wind'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_wind_vectors':'wind_vectors'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Horizontal wind vector at 10m altitude'
    M.attrs['units'] = 'm.s-1'
    M.attrs['valid_min'] = -100.0
    M.attrs['valid_max'] = 100.0
    MDB_out['satellite_horizontal_wind'] = M

    # 8. 'satellite_humidity' from 'satellite_humidity'
    M = MDB_in['satellite_humidity'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'relative_humidity'
    M.attrs['long_name'] = 'Relative humidity'
    M.attrs['units'] = '%'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0
    MDB_out['satellite_humidity'] = M

    # 9. 'satellite_reference_pressure_level' from 'satellite_reference_pressure_level'
    M = MDB_in['satellite_reference_pressure_level'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_tie_pressure_levels': 'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_pressure'
    M.attrs['long_name'] = 'Reference pressure level'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0
    MDB_out['satellite_reference_pressure_level'] = M

    # 10. 'satellite_sea_level_pressure' from 'satellite_sea_level_pressure'
    M = MDB_in['satellite_sea_level_pressure'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_pressure_at_sea_level'
    M.attrs['long_name'] = 'Mean sea level pressure'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0
    MDB_out['satellite_sea_level_pressure'] = M

    # 11. 'satellite_total_columnar_water_vapour' from 'satellite_total_columnar_water_vapour'
    M = MDB_in['satellite_total_columnar_water_vapour'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'atmosphere_water_vapor_content'
    M.attrs['long_name'] = 'Total column water vapour'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0
    MDB_out['satellite_total_columnar_water_vapour'] = M

    # 12. 'satellite_total_ozone', 'satellite_Oz',
    M = MDB_in['satellite_Oz'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'atmosphere_mass_content_of_ozone'
    M.attrs['long_name'] = 'Total columnar ozone'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0
    MDB_out['satellite_total_ozone'] = M

    # 13. geometry variables
    geometries = ['saa','oaa','sza','oza']
    descriptions = ['Sun Azimuth Angle',
                    'Observation (Viewing) Azimuth Angle',
                    'Sun Zenith Angle',
                    'Observation (Viewing) Zenith Angle']
    ranges = [[-180000000.0,180000000.0],
              [-180000000.0,180000000.0],
              [0.0,180000000.0],
              [0.0,180000000.0]]
    for g,d,r in zip(geometries,descriptions,ranges):
        M = MDB_in['satellite_%s' % g].sel({'matchup_id': mu_ids_sel})
        M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M = M.astype('float32')
        del M.attrs['standard-name']
        M.attrs['long_name'] = d
        M.attrs['units'] = 'degrees'
        M.attrs['valid_min'] = r[0]
        M.attrs['valid_max'] = r[-1]
        MDB_out['satellite_%s' % g.upper()] = M

    # 14. 'satellite_frame_offset' from 'satellite_frame_offset'
    M = MDB_in['satellite_frame_offset'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('int16')
    del M.attrs['units']
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Re-sampling along-track frame offset'
    M.attrs['valid_min'] = -15
    M.attrs['valid_max'] = 15
    M.attrs['ancillary_variables'] = 'detector_index'
    MDB_out['satellite_frame_offset'] = M

    # 15. 'satellite_detector_index' from 'satellite_detector_index',
    M = MDB_in['satellite_detector_index'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('int16')
    del M.attrs['units']
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Detector index'
    M.attrs['valid_min'] = 0
    M.attrs['valid_max'] = 3699
    MDB_out['satellite_detector_index'] = M

    # 16. 'central_latitude' and 'central_longitude'
    for n,n0 in {'central_latitude':'satellite_lat','central_longitude':'satellite_lon'}.items():
        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})
        winSize = len(M.satellite_rows.values)
        M = M.sel({'satellite_rows': winSize//2, 'satellite_columns': winSize//2})
        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M = M.astype(np.float64)
        del M.attrs['standard-name']
        M.attrs['long_name'] = 'Central pixel latitude'
        M.attrs['units'] = 'degrees_north'
        MDB_out[n] = M

    # 17. latitude, longitude, altitude
    lla = {'satellite_lat':{
                'old_name': 'satellite_latitude',
                'long_name': 'DEM corrected latitude',
                'units': 'degrees_north'},
           'satellite_lon':{
                'old_name':'satellite_longitude',
                'long_name': 'DEM corrected longitude',
                'units': 'degrees_east'},
           'satellite_alt': {
                'old_name':'satellite_altitude',
                'long_name': 'DEM corrected altitude',
                'units': 'm'}}

    for n0,n in lla.items():
        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})
        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M = M.astype(np.float64)
        del M.attrs['standard-name']
        M.attrs['long_name'] = n['long_name']
        M.attrs['units'] = n['units']
        MDB_out[n['old_name']] = M

    # 18. solar_flux FWHM lambda0

    detector_vars = ['satellite_solar_flux',
                     'satellite_FWHM',
                     'satellite_lambda0']
    detector_vars_long_names = ['In-band solar irradiance, seasonally corrected',
                                'OLCI bandwidth (Full Widths at Half Maximum)',
                                'OLCI characterised central wavelength']
    detector_vars_long_units = ['mW.m-2.nm-1','nm','nm']

    # Detectors:
    for v,n,u in zip(detector_vars,detector_vars_long_names,detector_vars_long_units):
        M = MDB_in[v].sel({'matchup_id': mu_ids_sel, 'satellite_detectors':range(len(MDB_in['satellite_rows']))}).copy(deep=True)
        M0 = MDB_in[v].sel({'matchup_id': mu_ids_sel}).copy(deep=True)
        Mval = np.zeros(M.values.shape)

        for mu0,mu in enumerate(mu_ids_sel):
            detectors_mu = MDB_out['satellite_detector_index'].values[mu0,0,:]
            detectors_mu_nan = np.isnan(detectors_mu)
            Mval[mu0, :, :] = M0.sel({'matchup_id': mu, 'satellite_detectors': detectors_mu}, method='pad').values
            Mval[mu0, :, detectors_mu_nan] = np.nan

        M[:] = Mval
        M = M.rename({'matchup_id': 'satellite_id','satellite_detectors':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M = M.astype('float64')
        del M.attrs['standard-name']
        M.attrs['long_name'] = n
        M.attrs['units'] = u
        MDB_out[v] = M
        MDB_out[v].values = M.values

        # Check NaN detectors! Raise Error if NaN found where INVALID is not set.
        check_NaN_detectors(MDB_out, v, 'satellite_quality_flags')

    # Define old-formatted shape for insitu vars:
    # Indexed by satellite id and matching (60 max) in situ
    # The in situ are ordered from closest to farthest in time..
    insitu_old_shape = np.zeros((len(sat_ids),60))
    insitu_old_shape = insitu_old_shape.astype(str)
    insitu_old_shape[:] = ''

    # If requested, Set time difference to 0
    # NB Used if fictional in situ timestamps where used just to produce an MDB format, like SPG for SVC gains
    if timeDiff2Zero:
        MDB_in['time_difference'] = 0 * np.abs(MDB_in['time_difference'])

    # Identify which insitu correspond to which sat id and order in increasing temporal difference..
    mu_ids = MDB_in['matchup_id']
    for s0, (sat_id, sat_id0) in enumerate(zip(sat_ids, sat_ids0)):
        if mu_ids.values[0].startswith('Set'):
            mu0 = [mu for mu in mu_ids.values if ('_'.join([mu.split('_')[0], mu.split('_')[2]]) == sat_id0)]
        else:
            mu0 = [mu for mu in mu_ids.values if (mu.split('_')[-1] == 'S%04d' % sat_id)]
        times_0 = np.abs(MDB_in['time_difference'].sel({'matchup_id': mu0}))
        mu0 = times_0.sortby(times_0).matchup_id.values
        for m0, m in enumerate(mu0):
            insitu_old_shape[s0, m0] = m

    # 19. 'insitu_time', 'insitu_acquisition_time',
    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = (dt - datetime.datetime(1970, 1, 1)).total_seconds()
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'Seconds since 1970-1-1'
    M.attrs['long_name'] = 'Insitu observation time'
    MDB_out['insitu_time'] = M


    # 20. 'time_difference' from 'time_difference'
    M0 = -(10**-9)*MDB_in['time_difference'].astype(np.float64)
    M = insitu_transform(insitu_old_shape, M0,fill=9.969210e+36)
    M.attrs['long_name'] = 'Absolute time difference between satellite acquisition and insitu'
    M.attrs['units'] = 'seconds'
    MDB_out['time_difference'] = M

    # 21.'insitu_bands',
    MDB_out = MDB_out.assign_coords({"insitu_bands": MDB_in['insitu_Rrs_%s_OLCI_bands' % platform].values})
    MDB_out['insitu_bands'].attrs['long_name'] = 'Sensor nominal central bands'
    MDB_out['insitu_bands'].attrs['units'] = 'nm'

    # 22. 'insitu_Es_bands' from 'insitu_Ed_S3x_OLCI_bands'
    if 'insitu_Ed_%s_OLCI_bands' % platform in MDB_in:
        MDB_out = MDB_out.assign_coords({"insitu_Es_bands": MDB_in['insitu_Ed_%s_OLCI_bands' % platform].values})
        MDB_out['insitu_Es_bands'].attrs['long_name'] = 'Insitu bands central wavelengths for Es'
        MDB_out['insitu_Es_bands'].attrs['units'] = 'nm'

    # 23. insitu_Rrs
    insitu_bands0 = 'insitu_Rrs_%s_OLCI_bands' % platform
    bands = MDB_out['satellite_bands'].values
    for b0,b in enumerate(bands):
        bStr = '%02d' % (b0+1)
        try:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: b}).drop_vars(insitu_bands0)
        except:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: 400.0}).drop_vars(insitu_bands0)
            M0[:] = -9999
        M = insitu_transform(insitu_old_shape, M0,fill=-9999)
        M.attrs['long_name'] = 'Remote Sensing Reflectance at %s nm' % b
        M.attrs['units'] = 'sr-1'
        MDB_out['insitu_Oa%s_Rrs' % bStr] = M

    # 24. 'insitu_Lwn'

    # 25. 'insitu_Lw' from 'insitu_Lw',
    if 'insitu_Lw_%s_OLCI' % platform in MDB_in:
        bandsStr = 'insitu_Lw_%s_OLCI_bands' % platform
        bands = MDB_out['satellite_bands'].values
        M0 = MDB_in['insitu_Lw_%s_OLCI' % platform]
        M = insitu_transform_bands(insitu_old_shape, M0,bandsStr,bands)
        M.attrs['long_name'] = 'Water Leaving Radiance'
        M.attrs['units'] = 'uW.cm-2.sr-1.nm-1'
        MDB_out['insitu_Lw'] = M

    # 26. 'insitu_Es'
    if 'insitu_Ed_%s_OLCI_bands' % platform in MDB_in:
        bandsStr = 'insitu_Ed_%s_OLCI_bands' % platform
        bands = MDB_out['satellite_bands'].values
        M0 = MDB_in['insitu_Ed_%s_OLCI' % platform]
        M = insitu_transform_bands(insitu_old_shape, M0,bandsStr,bands)
        M.attrs['long_name'] = 'Surface Irradiance'
        M.attrs['units'] = 'uW.cm-2.nm-1'
        MDB_out['insitu_Es'] = M

    # 'SetID', MDB_in['SetID']
    M0 = MDB_in['SetID'].copy(deep=True).load()
    insitu_sets = {str(k):v for (v,k) in enumerate(list(set([s for s in M0.values])))}

    M1 = np.zeros(np.shape(M0), dtype=int)
    for m0, m in enumerate(M0.values):
        M1[m0] = insitu_sets[str(m)]
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0, fill=-999)
    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'Insitu instrument: (%s)' % ', '.join(['%s: %s' % (v,k) for (k,v) in insitu_sets.items()])
    MDB_out['insitu_instrument'] = M

    # 27. 'insitu_available_measurements',
    insitu_num = np.zeros(len(sat_ids),dtype=int)
    for s in range(insitu_old_shape.shape[0]):
        insitu_num[s] = 0
        for m in range(insitu_old_shape.shape[1]):
            if insitu_old_shape[s,m]:
                insitu_num[s] += 1
            else:
                continue

    MDB_out['insitu_available_measurements'] = xr.DataArray(insitu_num,dims='satellite_id')
    MDB_out['insitu_available_measurements'].attrs['long_name'] = 'Number of available measurements within +/- X hours from satellite overpassing time'
    MDB_out['insitu_available_measurements'].attrs['units'] = '-'

    # 28. 'insitu_Year' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = dt.year
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'years'
    M.attrs['long_name'] = 'Year of the corresponding insitu acquisition'
    MDB_out['insitu_Year'] = M

    # 29. 'insitu_JDay' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0, m in enumerate(M0.values):
        M1[m0] = datetime.datetime.fromisoformat(str(m)).toordinal() + 1721424
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0, fill=-999)
    M.attrs['units'] = 'days'
    M.attrs['long_name'] = 'Julian day according to the proleptic calendar (1 = January 1 4713 BC) of the corresponding insitu acquisition'
    MDB_out['insitu_JDay'] = M

    #  'insitu_Deploy', MDB_in['insitu_stations']
    M0 = MDB_in['insitu_stations'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        try:
            M1[m0] = float(m.split('_')[0].split('-')[1][1:])
        except:
            M1[m0] = m0
    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'Deployment identification number'
    MDB_out['insitu_Deploy'] = M


    if 'MOBY' in MDB_in['SetID'].values:
        #  'insitu_process_status', MDB_in['insitu_process_status']
        M0 = MDB_in['insitu_process_status'].copy(deep=True).load()
        M = insitu_transform(insitu_old_shape, M0,fill=99)
        M.attrs['long_name'] = "Insitu data reprocessing status: pre (0) or post (1) deployment calibration"
        M.attrs['units'] = "-"
        MDB_out['insitu_process_status'] = M

    #  'insitu_latitude','insitu_lat',
    M0 = MDB_in['insitu_lat'].copy(deep=True).load()
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'degrees_north'
    M.attrs['long_name'] = 'Latitude'
    MDB_out['insitu_latitude'] = M

    #  'insitu_longitude','insitu_lon',
    M0 = MDB_in['insitu_lon'].copy(deep=True).load()
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'degrees_east'
    M.attrs['long_name'] = 'Longitude'
    MDB_out['insitu_longitude'] = M

    #  'insitu_status', 'insitu_status',
    if 'insitu_status' in MDB_in:
        M0 = MDB_in['insitu_status'].copy(deep=True).load()
        M1 = np.zeros(np.shape(M0),dtype=np.float64)
        for m0,m in enumerate(M0.values):
            if 'good' in m.lower():
                M1[m0] = 1
            elif 'ques' in m.lower():
                M1[m0] = 2
        M0[:] = 0
        M0 = M0.astype(int)
        M0[:] = M1
        M = insitu_transform(insitu_old_shape, M0,fill=-999)
        M.attrs['units'] = '-'
        M.attrs['long_name'] = 'Data status (0= Neither Good nor Questionable, 1 = Good and 2 = Questionable)'
        MDB_out['insitu_status'] = M

    #  'insitu_arm', 'insitu_comment',
    try:
        if 'insitu_comment' in MDB_in:
            M0 = MDB_in['insitu_comment'].copy(deep=True).load()
            M1 = np.zeros(np.shape(M0),dtype=np.float64)
            for m0,m in enumerate(M0.values):
                M1[m0] = float(m.split(': ')[1])
            M0[:] = 0
            M0 = M0.astype(np.float64)
            M0[:] = M1
            M = insitu_transform(insitu_old_shape, M0,fill=-999)
            M.attrs['units'] = '-'
            M.attrs['long_name'] = 'Fixed arms used: 1 = LuTop-LuMid, 2 = LuTop-LuBot, 7 = LuMid-LuBot'
            MDB_out['insitu_arm'] = M
    
            #  'insitu_process_status',????????????????????????????]
            M0 = MDB_in['insitu_comment'].copy(deep=True).load()
            M1 = np.zeros(np.shape(M0),dtype=np.float64)
            for m0,m in enumerate(M0.values):
                M1[m0] = 1 # Discuss with Constant...
            M0[:] = 0
            M0 = M0.astype(np.float64)
            M0[:] = M1
            M = insitu_transform(insitu_old_shape, M0,fill=-999)
            M.attrs['units'] = '-'
            M.attrs['long_name'] = 'In situ reprocessing status: pre (0) or post (1) deployment calibration'
    
            MDB_out['insitu_process_status'] = M
    except:
        pass

    MDB_out = MDB_out.drop('satellite_id',dim=None)
    MDB_out = MDB_out.drop('rows',dim=None)
    MDB_out = MDB_out.drop('columns',dim=None)
    MDB_out = MDB_out.drop('tie_pressure_levels',dim=None)
    MDB_out = MDB_out.drop('wind_vectors',dim=None)
    MDB_out = MDB_out.drop('satellite_detectors',dim=None)
    MDB_out.attrs['creation_time']   =  datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%dT%H:%M:%S.%f')
    MDB_out.attrs['MDB_version']     = wfc.get_last_commit()
    MDB_out.attrs['satellite']       = platform
    MDB_out.attrs['sensor']          = 'olci'
    site = os.path.basename(outputFile).split('_')[-1].split('.')[0]
    MDB_out.attrs['description']     =  '%s OLCI EFR L1 - %s Matchups Data Base' % (platform,site)
    if 'MOBY' in MDB_in['SetID'].values:
        MDB_out.attrs['data_policy'] =  ('MOBY data have been downloaded from https://www.star.nesdis.noaa.gov/sod/moby/gold/. '
                                         'We acknowledge NOAA CoastWatch/OceanWatch for them. The applicable data policies must be followed. '
                                         'Please check at https://www.mlml.calstate.edu/moby/ about data usage policy.'
                                         'MOBY-Refresh and MARONET data have been downloaded from https://oceandata.sci.gsfc.nasa.gov'
                                         )
    MDB_out.attrs['site'] = site

    return MDB_out

def MDB2MDB_old_format_main_L2(inputFile,outputFile,platform,timeDiff2Zero=False):
    '''
        Main function to convert new- to old-format L2 MDB.

        param: inputFile, a string, /full/path/to/inputfile
        param: outputFile, a string, /full/path/to/outputfile
        param: platform a string, the platform (S3A or S3B).

        returns:
        MDB_out, a xr.dataArray the MDB in the old format...
    '''


    MDB_in = xr.open_dataset(inputFile, engine='netcdf4', decode_times=False, decode_timedelta=False).load()
    MDB_out = xr.Dataset()

    # Add calibration status HARDCODED!...
    if 'MOBY' in MDB_in['SetID'].values:
        deployments = [m[6:9] if s == 'MOBY' else 'notMOBY' for m,s in zip(MDB_in['insitu_stations'].values.flatten(),MDB_in['SetID'].values.flatten())]
        status = np.array([0 if d == '271' else 1 for d in deployments],dtype='uint8')

        MDB_in['insitu_process_status'] = xr.DataArray(status,dims=('matchup_id'))

    # 0. Re-shape satellite products:
    # Define satellite_id as before (sat_ids, integers)
    #   and select matchup_ids not repeating sat_id (mu_ids_sel)
    # sat_ids = !!!a given EXTRACTION and not a given PDU!!!
    mu_ids = MDB_in['matchup_id'].values
    mu_ids_sel = []
    sat_ids0 = []

    for mu_id in mu_ids:
        if mu_id.startswith('Set'):
            sat_id0 = '_'.join([mu_id.split('_')[0],mu_id.split('_')[2]])
        else:
            sat_id0 = mu_id.split('_')[1]
        if sat_id0 not in sat_ids0:
            sat_ids0.append(sat_id0)
            mu_ids_sel.append(mu_id)
    sat_ids = list(range(1,len(sat_ids0)+1))

    # 1. 'satellite_time' from 'satellite_acquisition_time'
    M = MDB_in['satellite_acquisition_time'].sel({'matchup_id_all':mu_ids_sel})
    M_val = np.zeros(np.shape(M))

    for m0,m in enumerate(M.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M_val[m0] = (dt - datetime.datetime(1970, 1, 1)).total_seconds()

    M[:] = M_val
    M = M.astype(np.float64)
    M = M.rename({'matchup_id_all':'satellite_id'})

    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})

    M.attrs['long_name'] = 'Index with acquisition time (central pixel)'
    M.attrs['units'] = 'Seconds since 1970-1-1'

    MDB_out['satellite_time'] = M


    # 2. 'satellite_PDU' from 'satellite_SatData_name',

    M = MDB_in['satellite_SatData_name'].sel({'matchup_id':mu_ids_sel})

    M = M.rename({'matchup_id':'satellite_id'})
    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})
    M = M.drop('satellite_id',dim=None)

    M.attrs['long_name'] = 'OLCI source PDU name'
    M.attrs['units'] = '-'

    M = M.astype('str')

    MDB_out['satellite_PDU'] = M

    # 3. 'satellite_bands' from 'satellite_Rrs_bands'

    M = MDB_in['satellite_Rrs_bands']

    M = M.rename({'satellite_Rrs_bands':'satellite_bands'})
    M.attrs['long_name'] = 'Sensor nominal central bands'
    M.attrs['units'] = 'nm'

    MDB_out['satellite_bands'] = M

    # 4. 'satellite_Oa01_reflectance' from 'satellite_Rrs',
    for b0,b in enumerate(list(range(1,13)) + [16,17,18,21]):

        bandName = '%02d' % b
        band = MDB_in['satellite_Rrs_bands'].values[int(b0)]

        M = MDB_in['satellite_Rrs'].sel({'matchup_id':mu_ids_sel, 'satellite_Rrs_bands': band}).drop_vars('satellite_Rrs_bands')

        M = M.astype(np.float64)
        M = M.rename({'matchup_id':'satellite_id','satellite_rows':'rows','satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})

        del M.attrs['standard-name']
        M.attrs['standard_name'] = ''
        M.attrs['long_name'] = 'Above water Remote Sensing Reflectance for OLCI acquisition band %s with BRDF correction applied' % str(band)
        M.attrs['units'] = 'sr-1'

        MDB_out['satellite_Oa%s_Rrs' % bandName] = M

    # 4.2 'satellite_BRDF from satellite_BRDFfactors
    if 'satellite_BRDFfactors' in MDB_in:
        M = MDB_in['satellite_BRDFfactors'].sel({'matchup_id':mu_ids_sel})
        M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
        # remove spare bands
        spareBRDF = np.all(M == 1, axis=(0, 1, 2))
        satellite_BRDF_Bands = M.satellite_Rrs_bands.values[~spareBRDF.values]
        M = M.sel({'satellite_Rrs_bands':satellite_BRDF_Bands})
        M = M.rename({'satellite_Rrs_bands': 'satellite_BRDF_Bands'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M.attrs['long_name'] = 'BRDF correction coefficients for BRDF bands'
        M.attrs['units'] = '-'
        M = M.astype('float64')
        MDB_out['satellite_BRDF'] = M
        # Add units to "satellite_BRDF_Bands"
        MDB_out['satellite_BRDF_Bands'].attrs['long_name'] = "OLCI bands central wavelengths for which BRDF coefficients are provided"
        MDB_out['satellite_BRDF_Bands'].attrs['units'] = "nm"

    # 4.3. 'satellite_CHL_OC4ME' from 'satellite_chl'
    M = MDB_in['satellite_chl'].sel({'matchup_id': mu_ids_sel})
    M = M.astype(np.float64)
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'log10 scaled (OC4ME) Algal pigment concentration'
    M.attrs['units'] = 'lg(re mg.m-3)'
    MDB_out['satellite_CHL_OC4ME'] = M

    # 4.4. 'satellite_TSM_NN' from 'satellite_tsm'
    M = MDB_in['satellite_tsm'].sel({'matchup_id': mu_ids_sel})
    M = M.astype(np.float64)
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'log10 scaled (Neural Net) Total suspended matter concentration'
    M.attrs['units'] = 'lg(re g.m-3)'
    MDB_out['satellite_TSM_NN'] = M

    # 4.5. 'satellite_PAR' from 'satellite_par'
    M = MDB_in['satellite_par'].sel({'matchup_id': mu_ids_sel})
    M = M.astype(np.float64)
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Photosynthetically active radiation'
    M.attrs['units'] = 'microeinstein.m-2.s'
    MDB_out['satellite_PAR'] = M

    # 4.6. 'satellite_A865' from 'satellite_ang'
    M = MDB_in['satellite_ang'].sel({'matchup_id': mu_ids_sel}).isel({'satellite_ang_bands':0})
    M = M.astype(np.float64)
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Aerosol Angstrom exponent'
    M.attrs['units'] = '-'
    MDB_out['satellite_A865'] = M

    # 4.7. 'satellite_T865' from 'satellite_aot'
    M = MDB_in['satellite_aot'].sel({'matchup_id': mu_ids_sel}).isel({'satellite_aot_bands':0})
    M = M.astype(np.float64)
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Aerosol optical thickness'
    M.attrs['units'] = '-'
    MDB_out['satellite_T865'] = M

    # 5. 'satellite_WQSF' from 'satellite_flags',
    M = MDB_in['satellite_flags'].sel({'matchup_id':mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M.attrs['long_name'] = 'Classification flags, quality and science flags for Marine and Inland Waters pixels'
    M.attrs['units'] = '-'
    del M.attrs['standard-name']
    M = M.astype('uint64')
    MDB_out['satellite_WQSF'] = M

    # 6. 'satellite_horizontal_wind' from 'satellite_wind',

    M = MDB_in['satellite_wind'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_wind_vectors':'wind_vectors'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Horizontal wind vector at 10m altitude'
    M.attrs['units'] = 'm.s-1'
    M.attrs['valid_min'] = -100.0
    M.attrs['valid_max'] = 100.0
    MDB_out['satellite_horizontal_wind'] = M

    # 7. 'satellite_humidity' from 'satellite_humidity'

    M = MDB_in['satellite_humidity'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'relative_humidity'
    M.attrs['long_name'] = 'Relative humidity'
    M.attrs['units'] = '%'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 100.0
    MDB_out['satellite_humidity'] = M

    # 8. 'satellite_sea_level_pressure' from 'satellite_sea_level_pressure'

    M = MDB_in['satellite_sea_level_pressure'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_pressure_at_sea_level'
    M.attrs['long_name'] = 'Mean sea level pressure'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0
    MDB_out['satellite_sea_level_pressure'] = M

    # 9. 'satellite_total_columnar_water_vapour' from 'satellite_total_columnar_water_vapour'

    M = MDB_in['satellite_total_columnar_water_vapour'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'atmosphere_water_vapor_content'
    M.attrs['long_name'] = 'Total column water vapour'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 100.0
    MDB_out['satellite_total_columnar_water_vapour'] = M

    # 10. 'satellite_total_ozone', 'satellite_Oz',

    M = MDB_in['satellite_Oz'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'atmosphere_mass_content_of_ozone'
    M.attrs['long_name'] = 'Total columnar ozone'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 100.0
    MDB_out['satellite_total_ozone'] = M

    # 11. 'satellite_atmospheric_temperature_profile' from 'satellite_atmospheric_temperature_profile',

    M = MDB_in['satellite_atmospheric_temperature_profile'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_tie_pressure_levels':'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_temperature'
    M.attrs['long_name'] = 'Air temperature profile'
    M.attrs['units'] = 'K'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 400.0
    M.attrs['ancillary_variables'] = 'reference_pressure_level'
    MDB_out['satellite_atmospheric_temperature_profile'] = M

    # 12. 'satellite_reference_pressure_level' from 'satellite_reference_pressure_level'

    M = MDB_in['satellite_reference_pressure_level'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_tie_pressure_levels': 'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('float32')
    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_pressure'
    M.attrs['long_name'] = 'Reference pressure level'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0
    MDB_out['satellite_reference_pressure_level'] = M

    # 13. geometry variables

    geometries = ['saa','oaa','sza','oza']
    descriptions = ['Sun Azimuth Angle',
                    'Observation (Viewing) Azimuth Angle',
                    'Sun Zenith Angle',
                    'Observation (Viewing) Zenith Angle']
    ranges = [[-180000000.0,180000000.0],
              [-180000000.0,180000000.0],
              [0.0,180000000.0],
              [0.0,180000000.0]]
    for g,d,r in zip(geometries,descriptions,ranges):
        M = MDB_in['satellite_%s' % g].sel({'matchup_id': mu_ids_sel})
        M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
        M = M.astype('float32')
        del M.attrs['standard-name']
        M.attrs['long_name'] = d
        M.attrs['units'] = 'degrees'
        M.attrs['valid_min'] = r[0]
        M.attrs['valid_max'] = r[-1]
        MDB_out['satellite_%s' % g.upper()] = M

    # 14. 'satellite_detector_index' from 'satellite_detector_index',

    M = MDB_in['satellite_detector_index'].sel({'matchup_id': mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})
    M = M.astype('int16')
    del M.attrs['units']
    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Detector index'
    M.attrs['valid_min'] = 0
    M.attrs['valid_max'] = 3699
    MDB_out['satellite_detector_index'] = M

    # 15. 'central_latitude' and 'central_longitude'
    for n,n0 in {'central_latitude':'satellite_lat','central_longitude':'satellite_lon'}.items():

        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})

        winSize = len(M.satellite_rows.values)
        M = M.sel({'satellite_rows': winSize//2, 'satellite_columns': winSize//2})

        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype(np.float64)

        del M.attrs['standard-name']

        M.attrs['long_name'] = 'Central pixel latitude'
        M.attrs['units'] = 'degrees_north'

        MDB_out[n] = M

    # 16. latitude, longitude, altitude

    lla = {'satellite_lat':{
                'old_name': 'satellite_latitude',
                'long_name': 'DEM corrected latitude',
                'units': 'degrees_north'},
           'satellite_lon':{
                'old_name':'satellite_longitude',
                'long_name': 'DEM corrected longitude',
                'units': 'degrees_east'},
           'satellite_alt': {
                'old_name':'satellite_altitude',
                'long_name': 'DEM corrected altitude',
                'units': 'm'}}

    for n0,n in lla.items():

        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})

        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype(np.float64)

        del M.attrs['standard-name']

        M.attrs['long_name'] = n['long_name']
        M.attrs['units'] = n['units']

        MDB_out[n['old_name']] = M

    # 17. solar_flux FWHM lambda0

    detector_vars = ['satellite_solar_flux',
                     'satellite_FWHM',
                     'satellite_lambda0']
    detector_vars_long_names = ['In-band solar irradiance, seasonally corrected',
                                'OLCI bandwidth (Full Widths at Half Maximum)',
                                'OLCI characterised central wavelength']
    detector_vars_long_units = ['mW.m-2.nm-1','nm','nm']

    bands0 = np.array([1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,21]) -1

    # Detectors:
    for v,n,u in zip(detector_vars,detector_vars_long_names,detector_vars_long_units):
        M = MDB_in[v].sel({'matchup_id': mu_ids_sel, 'satellite_detectors':range(len(MDB_in['satellite_rows'])), 'satellite_bands':bands0}).copy(deep=True)
        M0 = MDB_in[v].sel({'matchup_id': mu_ids_sel,'satellite_bands':bands0})
        Mval = np.zeros(M.values.shape)

        for mu0,mu in enumerate(mu_ids_sel):
            detectors_mu = MDB_out['satellite_detector_index'].values[mu0,0,:]
            detectors_mu_nan = np.isnan(detectors_mu)
            Mval[mu0, :, :] = M0.sel({'matchup_id': mu, 'satellite_detectors': detectors_mu}, method='pad').values
            Mval[mu0, :, detectors_mu_nan] = np.nan

        M[:] = Mval

        M = M.rename({'matchup_id': 'satellite_id','satellite_detectors':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype('float64')

        del M.attrs['standard-name']
        M.attrs['long_name'] = n
        M.attrs['units'] = u

        MDB_out[v] = M
        MDB_out[v].values = M.values

        # Check NaN detectors! Raise Error if NaN found where INVALID is not set.
        check_NaN_detectors(MDB_out, v, 'satellite_WQSF')


    insitu_old_shape = np.zeros((len(sat_ids),60))
    insitu_old_shape = insitu_old_shape.astype(str)
    insitu_old_shape[:] = ''

    # If requested, Set time difference to 0
    # NB Used if fictional in situ timestamps where used just to produce an MDB format, like SPG for SVC gains
    if timeDiff2Zero:
        MDB_in['time_difference'] = 0 * np.abs(MDB_in['time_difference'])

    #
    mu_ids = MDB_in['matchup_id']
    for s0,(sat_id,sat_id0) in enumerate(zip(sat_ids,sat_ids0)):
        if mu_ids.values[0].startswith('Set'):
            mu0 = [mu for mu in mu_ids.values if ('_'.join([mu.split('_')[0],mu.split('_')[2]]) == sat_id0)]
        else:
            mu0 = [mu for mu in mu_ids.values if (mu.split('_')[-1] == 'S%04d' % sat_id)]
        times_0 = np.abs(MDB_in['time_difference'].sel({'matchup_id': mu0}))
        mu0 = times_0.sortby(times_0).matchup_id.values
        for m0,m in enumerate(mu0):
            insitu_old_shape[s0,m0] = m

    # 18. 'insitu_time', 'insitu_acquisition_time',

    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = (dt - datetime.datetime(1970, 1, 1)).total_seconds()
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'Seconds since 1970-1-1'
    M.attrs['long_name'] = 'Insitu observation time'
    MDB_out['insitu_time'] = M

    # 19. 'time_difference' from 'time_difference'
    M0 = -(10**-9)*MDB_in['time_difference'].astype(np.float64)
    M = insitu_transform(insitu_old_shape, M0,fill=9.969210e+36)
    M.attrs['long_name'] = 'Absolute time difference between satellite acquisition and insitu'
    M.attrs['units'] = 'seconds'
    MDB_out['time_difference'] = M

    # 20.'insitu_bands',
    MDB_out = MDB_out.assign_coords({"insitu_bands": MDB_in['insitu_Rrs_%s_OLCI_bands' % platform].values})
    MDB_out['insitu_bands'].attrs['long_name'] = 'Sensor nominal central bands'
    MDB_out['insitu_bands'].attrs['units'] = 'nm'

    # 21. 'insitu_Es_bands' from 'insitu_Ed_S3x_OLCI_bands' x = A, B
    if 'insitu_Ed_%s_OLCI_bands' % platform in MDB_in:
        MDB_out = MDB_out.assign_coords({"insitu_Es_bands": MDB_in['insitu_Ed_%s_OLCI_bands' % platform].values})
        MDB_out['insitu_Es_bands'].attrs['long_name'] = 'Insitu bands central wavelengths for Es'
        MDB_out['insitu_Es_bands'].attrs['units'] = 'nm'

    # 22. insitu_Rrs
    insitu_bands0 = 'insitu_Rrs_%s_OLCI_bands' % platform
    bands = MDB_out['satellite_bands'].values
    for b0,b in enumerate(bands):
        bStr = '%02d' % (b0+1)
        try:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: b}).drop_vars(insitu_bands0)
        except:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: 400.0}).drop_vars(insitu_bands0)
            M0[:] = -999
        M = insitu_transform(insitu_old_shape, M0,fill=-999)
        M.attrs['long_name'] = 'Remote Sensing Reflectance at %s nm' % b
        M.attrs['units'] = 'sr-1'
        MDB_out['insitu_Oa%s_Rrs' % bStr] = M

    # 23. 'insitu_Lwn'

    # 24. 'insitu_Lw' from 'insitu_Lw',
    if 'insitu_Lw_%s_OLCI' % platform in MDB_in:
        bandsStr = 'insitu_Lw_%s_OLCI_bands' % platform
        bands = MDB_out['satellite_bands'].values
        M0 = MDB_in['insitu_Lw_%s_OLCI' % platform]
        M = insitu_transform_bands(insitu_old_shape, M0,bandsStr,bands)
        M.attrs['long_name'] = 'Water Leaving Radiance'
        M.attrs['units'] = 'uW.cm-2.sr-1.nm-1'
        MDB_out['insitu_Lw'] = M

    # 25. 'insitu_Es'
    if 'insitu_Ed_%s_OLCI_bands' % platform in MDB_in:
        bandsStr = 'insitu_Ed_%s_OLCI_bands' % platform
        bands = MDB_out['satellite_bands'].values
        M0 = MDB_in['insitu_Ed_%s_OLCI' % platform]
        M = insitu_transform_bands(insitu_old_shape, M0,bandsStr,bands)
        M.attrs['long_name'] = 'Surface Irradiance'
        M.attrs['units'] = 'uW.cm-2.nm-1'
        MDB_out['insitu_Es'] = M

    # 'SetID', MDB_in['SetID']
    M0 = MDB_in['SetID'].copy(deep=True).load()
    insitu_sets = {str(k): v for (v, k) in enumerate(list(set([s for s in M0.values])))}

    M1 = np.zeros(np.shape(M0), dtype=int)
    for m0, m in enumerate(M0.values):
        M1[m0] = insitu_sets[str(m)]
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0, fill=-999)
    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'Insitu instrument: (%s)' % ', '.join(['%s: %s' % (v, k) for (k, v) in insitu_sets.items()])
    MDB_out['insitu_instrument'] = M

    # 26. 'insitu_available_measurements',
    insitu_num = np.zeros(len(sat_ids),dtype=int)
    for s in range(insitu_old_shape.shape[0]):
        insitu_num[s] = 0
        for m in range(insitu_old_shape.shape[1]):
            if insitu_old_shape[s,m]:
                insitu_num[s] += 1
            else:
                continue
    MDB_out['insitu_available_measurements'] = xr.DataArray(insitu_num,dims='satellite_id')
    MDB_out['insitu_available_measurements'].attrs['long_name'] = 'Number of insitu available measurements within +/- 24 hours from satellite overpassing time'
    MDB_out['insitu_available_measurements'].attrs['units'] = '-'

    # 27. 'insitu_Year' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = dt.year
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'years'
    M.attrs['long_name'] = 'Year of the corresponding insitu acquisition'
    MDB_out['insitu_Year'] = M

    # 28. 'insitu_JDay' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        M1[m0] = datetime.datetime.fromisoformat(str(m)).toordinal() + 1721424
    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'days'
    M.attrs['long_name'] = 'Julian day according to the proleptic calendar (1 = January 1 4713 BC) of the corresponding insitu acquisition'
    MDB_out['insitu_JDay'] = M

    # 29. 'insitu_Deploy', MDB_in['insitu_stations']
    M0 = MDB_in['insitu_stations'].copy(deep=True).load()
    M1 = np.zeros(np.shape(M0))
    for m0,m in enumerate(M0.values):
        try:
            M1[m0] = float(m.split('_')[0].split('-')[1][1:])
        except:
            M1[m0] = m0
    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'Insitu deployment identification number'
    MDB_out['insitu_Deploy'] = M

    if 'MOBY' in MDB_in['SetID'].values:
        # 30. 'insitu_process_status', MDB_in['insitu_process_status']
        M0 = MDB_in['insitu_process_status'].copy(deep=True).load()
        M = insitu_transform(insitu_old_shape, M0,fill=99)
        M.attrs['long_name'] = "Insitu data reprocessing status: pre (0) or post (1) deployment calibration"
        M.attrs['units'] = "-"
        MDB_out['insitu_process_status'] = M

    # 31. 'insitu_latitude','insitu_lat',
    M0 = MDB_in['insitu_lat'].copy(deep=True).load()
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'degrees_north'
    M.attrs['long_name'] = 'Latitude'
    MDB_out['insitu_latitude'] = M

    # 32. 'insitu_longitude','insitu_lon',
    M0 = MDB_in['insitu_lon'].copy(deep=True).load()
    M = insitu_transform(insitu_old_shape, M0,fill=-999)
    M.attrs['units'] = 'degrees_east'
    M.attrs['long_name'] = 'Longitude'
    MDB_out['insitu_longitude'] = M

    # 33. 'insitu_status', 'insitu_status',
    if 'insitu_status' in MDB_in:
        M0 = MDB_in['insitu_status'].copy(deep=True).load()
        M1 = np.zeros(np.shape(M0),dtype=np.float64)
        for m0,m in enumerate(M0.values):
            if 'good' in m.lower():
                M1[m0] = 1
            elif 'ques' in m.lower():
                M1[m0] = 2
        M0[:] = 0
        M0 = M0.astype(int)
        M0[:] = M1
        M = insitu_transform(insitu_old_shape, M0,fill=-999)
        M.attrs['units'] = '-'
        M.attrs['long_name'] = 'Data status (0= Neither Good nor Questionable, 1 = Good and 2 = Questionable)'
        MDB_out['insitu_status'] = M

    try:
        if 'insitu_comment' in MDB_in:
            #  'insitu_arm', 'insitu_comment',
            M0 = MDB_in['insitu_comment'].copy(deep=True).load()
            M1 = np.zeros(np.shape(M0),dtype=np.float64)
            for m0,m in enumerate(M0.values):
                M1[m0] = float(m.split(': ')[1])

            M0[:] = 0
            M0 = M0.astype(np.float64)
            M0[:] = M1
            M = insitu_transform(insitu_old_shape, M0,fill=-999)
            M.attrs['units'] = '-'
            M.attrs['long_name'] = 'Fixed arms used: 1 = LuTop-LuMid, 2 = LuTop-LuBot, 7 = LuMid-LuBot'
            MDB_out['insitu_arm'] = M

            #  'insitu_process_status',????????????????????????????]
            M0 = MDB_in['insitu_comment'].copy(deep=True).load()
            M1 = np.zeros(np.shape(M0),dtype=np.float64)
            for m0,m in enumerate(M0.values):
                M1[m0] = 1 # Discuss with Constant...
            M0[:] = 0
            M0 = M0.astype(np.float64)
            M0[:] = M1
            M = insitu_transform(insitu_old_shape, M0,fill=-999)
            M.attrs['units'] = '-'
            M.attrs['long_name'] = 'Insitu data reprocessing status: pre (0) or post (1) deployment calibration'
            MDB_out['insitu_process_status'] = M
    except:
        pass

    MDB_out = MDB_out.drop('satellite_id',dim=None)
    MDB_out = MDB_out.drop('rows',dim=None)
    MDB_out = MDB_out.drop('columns',dim=None)
    MDB_out = MDB_out.drop('tie_pressure_levels',dim=None)
    MDB_out = MDB_out.drop('wind_vectors',dim=None)
    # MDB_out = MDB_out.drop('satellite_detectors',dim=None)

    MDB_out.attrs['creation_time']   =  datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%dT%H:%M:%S.%f')
    MDB_out.attrs['MDB_version']     = wfc.get_last_commit()
    MDB_out.attrs['satellite']       = platform
    MDB_out.attrs['sensor']          = 'olci'
    site = os.path.basename(outputFile).split('_')[-1].split('.')[0]
    MDB_out.attrs['description']     =  '%s OLCI WFR L2 - %s Matchups Data Base' % (platform,site)
    if 'MOBY' in MDB_in['SetID'].values:
        MDB_out.attrs['data_policy'] =  ('MOBY data have been downloaded from https://www.star.nesdis.noaa.gov/sod/moby/gold/. '
                                         'We acknowledge NOAA CoastWatch/OceanWatch for them. The applicable data policies must be followed. '
                                         'Please check at https://www.mlml.calstate.edu/moby/ about data usage policy.'
                                         'MOBY-Refresh and MARONET data have been downloaded from https://oceandata.sci.gsfc.nasa.gov'
                                         )
    MDB_out.attrs['site'] = site

    return MDB_out

def MDBnew2old_and_RH(inputFile,outputFile,pathAncillary,platform,level='L2',RHflag=False,timeDiff2Zero=False):
    '''
    Convert MDB new to old and add RH profiles

    param: inputFile, a string, /full/path/to/input_file
    param: outputFile, a string, /full/path/to/output_file
    param: pathAncillary, a string, /full/path/to/ancillary
    param: platform, a string, platform
    param: level, a string, level (default 'L2')
    param: RHflag, a Boolean, if True query RH profile from CDS (default False)

    return (nothing):
    Save MDB to outputFile
    '''

    # MDB new format to old
    if level == 'L1':
        MDB = MDB2MDB_old_format_main_L1(inputFile,outputFile,platform,timeDiff2Zero=timeDiff2Zero)
    elif level == 'L2':
        MDB = MDB2MDB_old_format_main_L2(inputFile,outputFile,platform,timeDiff2Zero=timeDiff2Zero)
    else:
        raise ValueError('Level should be either L1 or L2.')

    # Add RH profile
    if RHflag:
        MDB = MDB_RH_at_all_pressure_levels(MDB,pathAncillary)

    # Drop insitu_id dimension, only keep first
    MDB = MDB.sel({'insitu_id': [0]})

    # Drop if PDU is repeated... (different wrt
    satellite_ids = list(MDB['satellite_id'].values)
    keep_ids = np.ones(np.shape(satellite_ids),dtype=bool)
    for s,sat in enumerate(satellite_ids):
        pdu = MDB['satellite_PDU'].values[s]
        time_differences = np.abs(MDB['time_difference'][MDB['satellite_PDU']==pdu].values)
        if len(time_differences) > 1:
            if np.abs(MDB['time_difference'].values[s]) > np.min(time_differences):
                keep_ids[s] = False
    MDB = MDB.isel({'satellite_id':keep_ids})

    unlimited_dims = ['satellite_id']

    # Save MDB to netCDF4 - outputFile
    wfc.store_netcdf(MDB,outputFile,unlimited_dims=["satellite_id"])
#!/usr/bin/env python
# coding: utf-8
#%%

import xarray as xr
import glob
import argparse
import PDU2EDB_common as P2E
import os

'''
Check completeness of PDUs.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def PDU_sanity_check(path2PDUs,path2Log,processor,level, platform, sensor,date_start=None, date_end=None, check_files=None):
    '''

    Perform "sanity checks" over a dataset of PDUs
    Produces output text files with the list of PDUs that ave not surpassed the sanity checks

    What is the sanity check? It checks that all xml and netCDF files that should be contained in the PDU exist.
    In particular, for a netCDF file, it checks that it can be opened with standard netCDF reader (xarray.open_dataset)

    Two error log files are created for each run:
        1) path2Log/PROCESSOR_LEVEL_PLATFORM_SENSOR_DATESTART_DATEEND: This one just contains a list of PDUs that failed he "sanity check"
        2) path2Log/PROCESSOR_LEVEL_PLATFORM_SENSOR_DATESTART_DATEEND_compelte: Same as before, but the detail on which xml/netCDFs are missing/failing is specified


    Only supports S3/OLCI IPF-generated PDUs - for the moment (but can be easily extended to other sensors).


    :param path2PDUs: string, /full/path/to/PDUDirectory that you wish to check (PDUs must be stored in subdirectories path2PDUs/yyyy/mm/dd/)
    :param path2Log: string, /full/path/to/LogDirectory. Error logs will be stored in path2Log (automatic names to logs will be assigned: PROCESSOR_LEVEL_PLATFORM_SENSOR_DATESTART_DATEEND)
    :param processor: string, processor name (only "IPF" is supported)
    :param level: string, Level (only "L1" and "L2" are supported for the moment...)
    :param platform: string, Platform name (only "S3A" and "S3B" are supported for the moment)
    :param sensor: string, Sensor name (only "OLCI" is supported for the moment)
    :param date_start: string, Start date (yyyymmdd). Optional. If not specified, the check will be performed from the oldest PDU in the database
    :param date_end: string, End date (yyyymmdd). Optional. If not specified, the check will be performed upto the newest PDU in the database
    :return: None

    '''

    file_path = os.path.realpath(__file__)
    path_CODE_HOME = os.path.dirname(file_path)

    fileStructConfigFile = os.path.join(path_CODE_HOME,'PDU_minifile_config','%s_%s_%s_%s' % (processor,level,platform,sensor))

    FS = P2E.config2options(fileStructConfigFile)

    if check_files:
        filesInPDU = check_files.split(', ')
    else:
        filesInPDU = FS['PDU_expected-files'].split(', ')



    if not os.path.exists(path2PDUs):
        errStr = '%s does not exist!' % path2PDUs
        raise IOError(errStr)

    if not os.path.exists(path2Log):
        os.mkdir(path2Log)

    errorLog = os.path.join(path2Log,'_'.join(['errorLog',processor,level, platform, sensor,date_start,date_end])).replace('_None','')
    if not os.path.exists(errorLog):
        open(errorLog, 'a').close()

    errorLogComplete = errorLog + '_complete'
    if not os.path.exists(errorLogComplete):
        open(errorLogComplete, 'a').close()

    if date_start:
        year_start  = int(date_start[:4])
        month_start = int(date_start[4:6])
        day_start   = int(date_start[6:8])
    else:
        year_start  = 0
        month_start = 0
        day_start   = 0

    if date_end:
        year_end    = int(date_end[:4])
        month_end   = int(date_end[4:6])
        day_end     = int(date_end[6:8])
    else:
        year_end    = 9999
        month_end   = 9999
        day_end     = 9999

    dates = {}
    years = sorted(os.listdir(os.path.join(path2PDUs)))
    try:
        test = [int(year) for year in years]
    except:
        raise ValueError('PDU directory should only contain subdirectories following the format /yyyy/mm/dd')

    for year in years:
        if (int(year) < year_start) or (int(year) > year_end):
            continue

        dates[year] = {}
        months = sorted(os.listdir(os.path.join(path2PDUs,year)))
        try:
            test = [int(month) for month in months]
        except:
            raise ValueError('PDU directory should only contain subdirectories following the format /yyyy/mm/dd')

        for month in months:
            if int(year) == year_start:
                if int(month) < month_start:
                    continue
            if int(year) == year_end:
                if int(month) > month_end:
                    continue
            dates[year][month] = {}
            days = sorted(os.listdir(os.path.join(path2PDUs,year,month)))
            if int(year) == year_start and int(month) == month_start:
                days = [day for day in days if int(day) >= day_start]
            if int(year) == year_end and int(month) == month_end:
                days = [day for day in days if int(day) <= day_end]

            try:
                test = [int(day) for day in days]
            except:
                raise ValueError('PDU directory should only contain subdirectories following the format /yyyy/mm/dd')

            dates[year][month] = days

    for year,months in dates.items():
        for month,days in months.items():
            for day in days:
                datePDUs = os.path.join(path2PDUs,year,month,day)

                PDUlist = sorted(glob.glob(os.path.join(datePDUs,FS['PDU_name_format'])))

                for PDU in PDUlist:
                    status = []
                    for file in filesInPDU:
                        filePath = os.path.join(PDU, file)
                        try:
                            assert(os.path.exists(filePath))
                            if file.endswith('.nc'):
                                xr.open_dataset(filePath)
                        except:
                            status.append(file)
                            print('Problem reading %s, %s' % (os.path.basename(PDU),file))
                    if status:
                        P2E.append2listlog(path2Log, os.path.basename(errorLog        ), PDU)
                        P2E.append2listlog(path2Log, os.path.basename(errorLogComplete), PDU + ': ' + ', '.join(status))


if __name__ == '__main__':

    '''
    Purpose of this script:
    
    Perform "sanity checks" over a dataset of PDUs
    Produces output text files with the list of PDUs that ave not surpassed the sanity checks
    
    What is the sanity check? It checks that all xml and netCDF files that should be contained in the PDU exist.
    In particular, for a netCDF file, it checks that it can be opened with standard netCDF reader (xarray.open_dataset)
    
    
    Only supports S3/OLCI IPF-generated PDUs - for the moment (but can be easily extended to other sensors).
    
    It can be run as:
    
    python /path/PDU_sanity.check.py -cf /full/path/to/config_file.ini


    ############################################# CONFIG FILE #################################################
    Example: 
    path2PDUs: /DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/
    path2Log: /tcenas/s3optcal/workdata/ocean_colour/mdb/PDU_sanity-check_error_logs
    processor: IPF
    level: L2
    platform: S3A
    sensor: OLCI
    date_start: 20170624 [OPTIONAL PARAMETER]
    date_end: 20170628 [OPTIONAL PARAMETER]
    check_files: tie_geo_coordinates.nc [OPTIONAL PARAMETER]
    '''


    parser = argparse.ArgumentParser(description=".")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    parser.add_argument('-i', '--path2PDUs',
                        action='store',
                        dest='path2PDUs',
                        metavar='PATH2PDUS',
                        help='/full/path/to/PDUDirectory that you wish to check (PDUs must be stored in subdirectories path2PDUs/yyyy/mm/dd/)')

    parser.add_argument('-o', '--path2Log',
                        action='store',
                        dest='path2Log',
                        metavar='PATH2LOG',
                        help='/full/path/to/LogDirectory. Error logs will be stored in path2Log '
                             '(automatic names to logs will be assigned: PROCESSOR_LEVEL_PLATFORM_SENSOR_DATESTART_DATEEND)')

    parser.add_argument('-pr', '--processor',
                        action='store',
                        dest='processor',
                        metavar='PROCESSOR',
                        help='processor name (only "IPF" is supported)')

    parser.add_argument('-l', '--level',
                        action='store',
                        dest='level',
                        metavar='LEVEL',
                        help='Level (only "L1" and "L2" are supported for the moment...)')

    parser.add_argument('-pl', '--platform',
                        action='store',
                        dest='platform',
                        metavar='PLATFORM',
                        help='Platform name (only "S3A" and "S3B" are supported for the moment)')

    parser.add_argument('-s', '--sensor',
                        action='store',
                        dest='sensor',
                        metavar='SENSOR',
                        help='Sensor name (only "OLCI" is supported for the moment)')

    parser.add_argument('-ds', '--date_start',
                        action='store',
                        dest='date_start',
                        metavar='DATE_START',
                        help='Start date (yyyymmdd). Optional. If not specified, the check will be performed from the oldest PDU in the database')

    parser.add_argument('-de', '--date_end',
                        action='store',
                        dest='date_end',
                        metavar='DATE_END',
                        help='End date (yyyymmdd). Optional. If not specified, the check will be performed upto the newest PDU in the database')

    parser.add_argument('-ch', '--check_files',
                        action='store',
                        dest='check_files',
                        metavar='CHECK_FILES',
                        help='comma+SPACE separated list of xml/nc files over which to perform sanity check. Optional. If not specified, the check will be performed over the complete set of xml/nc files expected for that PDU.')

    parserNameSpace = parser.parse_args()

    inputs = parserNameSpace.__dict__

    # TEST 1
    # inputs['config_file'] = None
    # inputs['path2PDUs']   = '/DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/'
    # inputs['path2Log']    = '/tcenas/s3optcal/workdata/ocean_colour/mdb/PDU_sanity-check_error_logs'
    # inputs['processor']   = 'IPF'
    # inputs['level']       = 'L2'
    # inputs['platform']    = 'S3A'
    # inputs['sensor']      = 'OLCI'
    # inputs['date_start']  = '20170626'
    # inputs['date_end']    = '20170626'
    # inputs['check_files'] = 'tie_geo_coordinates.nc, fake-filename'

    # TEST 2
    # inputs['config_file'] = '/tcenas/s3optcal/workdata/ocean_colour/mdb/PDU_sanity-check_error_logs/config/sanity-check.ini'
    # inputs['path2PDUs']   = None
    # inputs['path2Log']    = None
    # inputs['processor']   = None
    # inputs['level']       = None
    # inputs['platform']    = None
    # inputs['sensor']      = None
    # inputs['date_start']  = None
    # inputs['date_end']    = None
    # inputs['check_files'] = None

    options = {}

    if inputs['config_file'] is None:
        for par,val in inputs.items():
            if par != 'config_file':
                if val is not None:
                    options[par] = val
                else:
                    if (par == 'date_start') or (par == 'date_end') or (par == 'check_files'):
                        options[par] = val
                    else:
                        errStr = 'You should specify a %s value when running this script!' % par
                        raise IOError(errStr)
    elif type(inputs['config_file']) == str:
        for par,val in inputs.items():
            if par != 'config_file':
                if val is not None:
                    errStr = 'You should not specify a %s value if config file option is specified!' % par
                    raise IOError(errStr)
        options = P2E.config2options(inputs['config_file'])
        for par, val in inputs.items():
            if par != 'config_file':
                if par not in options:
                    if (par == 'date_start') or (par == 'date_end') or (par == 'check_files'):
                        options[par] = None
                    else:
                        errStr = 'You should specify a %s value in the config file!' % par
                        raise IOError(errStr)
    else:
        raise IOError('config_file input should be a string (full path to config_file)')


    path2PDUs   = options['path2PDUs']
    path2Log    = options['path2Log']
    processor   = options['processor']
    level       = options['level']
    platform    = options['platform']
    sensor      = options['sensor']
    date_start  = options['date_start']
    date_end    = options['date_end']
    check_files = options['check_files']

    PDU_sanity_check(path2PDUs,path2Log,processor,level, platform, sensor,date_start=date_start, date_end=date_end, check_files=check_files)
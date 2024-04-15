#!/usr/bin/env python
# coding: utf-8
#%%

import configparser
import numpy as np
import warnings
warnings.filterwarnings('ignore')
import glob
import datetime
import os
import shutil
import pandas as pd
import ephem
import json
from time import sleep
# import pysolar.solar as pysol --> GPL license, not belonging to BSD
from scipy import stats as scipy_stats


'''
This script contains many of the 'common' functions used by more than one routine in ThoMaS.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def set_path_CODE_HOME(options):
    '''
    Purpose: set path_CODE_HOME if inexistent

    :param options: dictionary, containing the info of config_file.ini.
    :return:
    options: modified (path_CODE_HOME added if previously inexistent)
    '''
    if 'path_CODE_HOME' not in options:
        options['path_CODE_HOME'] = os.path.dirname(__file__)
    if not all([os.path.exists(os.path.join(options['path_CODE_HOME'], file)) for file in ['main.py','workflow_common.py']]):
        raise ValueError('Path to ThoMaS CODE_HOME (%s) is set incorrectly! Try setting it manually (and correctly) in '
                         'config_file.ini:\n\n[global]\npath_CODE_HOME: /full/path/to/ThoMaS' % options['path_CODE_HOME'])
    return options

def checkrequiredFields(inputDict, requiredFields=[], message='Mandatory field %s missing'):
    '''
    Purpose: Check whether all the 'requiredFields' are specified in 'inputDict', otherwise, raise error with 'message':
    :param inputDict: an input dictionary
    :param requiredFields: a list (of strings)
    :param message: a string containing one %s character (corresp. missing field will be filled in)
    :return: (nothing)
    '''

    for field in requiredFields:
        if field not in inputDict:
            raise KeyError(message % field)

    return

def list_files_in_directory(directory):
    '''
    List all files in directory including those in saubdirectories
    '''
    file_list = []
    for root, _, files in os.walk(directory):
        for file in files:
            file_list.append(os.path.join(root, file))
    return file_list

def listlog(pathFile,logfileName,fileName):
    '''
    Purpose of this function:
    If the log "/pathFile/logfileName" exists, it checks whether fileName is among the lines of the log.
    If it does not exist, it creates it and returns fileInList=False.

    :param pathFile: string, path to log file
    :param logfileName: string, name of log file
    :param fileName: string, name of SatData
    :return: a bool, fileInList, True if /pathFile/logfileName exists and fileName is among its lines, False otherwise.
    '''

    file0 = os.path.join(pathFile, logfileName)
    if not os.path.exists(file0):
        open(file0, 'a').close()
        fileInList = False
    else:
        with open(file0) as f:
            fileList = f.readlines()
            fileList = [o.replace('\n', '') for o in fileList]

        fileInList = fileName in fileList

    return fileInList

def append2listlog(pathFile,logfileName,fileName):
    '''
    Purpose of this function:
    Appends line 'fileName' to 'logfileName' in 'pathFile'.
    Asssumes /pathFile/logfileName exists.

    :param pathFile: string, path to log file
    :param logfileName: string, name of log file
    :param fileName: string, name of SatData to be appended as a new line to logfileName.
    :return: (nothing)
    '''

    file0 = os.path.join(pathFile, logfileName)
    with open(file0, 'a') as f:
        f.write('\n' + fileName)
    return

def splitS(string):
    '''
    Purpose of this function: Split using COMMA+SPACE as separator. If no COMMA+SPACE is found, return empty list [].
    :param string:
    :return: a, a list
    '''
    a = string.split(', ')
    if a == ['']:
        a = []
    return a

def exists_remove_file(file,overwrite_flag):
    '''
    Purpose: If overwrite_flag=True, attempt to delete file/directory. Skip if error raised (most likely: permission issue)
    Then check whether file exists
    :param file, a string, '/full/path/to/file' or directory.
    :param overwrite_flag, a Boolean. If True, overwrite.
    return:
    exists_flag, a Boolean. If True file exists.
    '''

    # Remove file if overwrite_flag  = True
    if overwrite_flag and os.path.exists(file):
        delete_status = False; k=0
        while (not delete_status) and k<3:
            try:
                if os.path.isdir(file):
                    shutil.rmtree(file)
                elif os.path.isfile(file):
                    os.remove(file)
            except:
                k+=1
                print('Retrying k=%s' % k)
                sleep(10)
            else:
                delete_status = True

        if not delete_status:
            print('Cannot remove "%s". Check permissions.' % file)

    # If file exists, skip the process
    if os.path.exists(file):
        print('Already exists!: %s' % file)
        exists_flag = True
    else:
        exists_flag = False

    return exists_flag

def read_satellite_datasets(path_to_satellite_datasets):
    '''
    Purpose: Read satellite_datasets.csv file

    :param path_to_satellite_datasets: path where satellite_datasets.csv should be stored
    (Should be 'path_output' defined in config_file.ini)
    :return:
    satellite_datasets, a pd.DataFrame with strings, with the table defined in satellite_datasets.csv
     (after checks for spaces, NaNs, etc.)
    '''

    # Get full path and check file is existing.
    satellite_datasets_file = os.path.join(path_to_satellite_datasets,'satellite_datasets.csv')
    if not os.path.exists(satellite_datasets_file):
        raise ValueError('Missing satellite_datasets.csv file. Should be stored under path_output, defined in config_file.ini')

    # Read into DataFrame
    satellite_datasets = pd.read_csv(satellite_datasets_file,header=0, dtype=str)

    # Fill NaNs with 'NA'
    satellite_datasets = satellite_datasets.fillna('NA')

    # Remove unnecessary spaces from column names and inputs
    satellite_datasets = satellite_datasets.apply(lambda x: x.str.strip()).rename(columns=lambda x: x.strip())

    # Check all input fields are correct
    satellite_datasets_mandatory_columns =  ['SetID', 'Platform', 'Sensor', 'Level', 'Processor', 'Collection',
                                             'Resolution', 'path_to_SatData']
    errorMessage = 'Mandatory field %s missing from satellite_datasets.csv'
    checkrequiredFields(satellite_datasets.columns,satellite_datasets_mandatory_columns, message=errorMessage)

    return satellite_datasets

def config2options(path_to_config, sections=False, import_defaults=False, overwrite_options=False):
    '''
    Purpose of this function: Parse config_file.ini (located in path_to_config) to a dictionary (options)

    :param path_to_config: a string, /full/path/to/config_file.ini
    :param sections: optional, a boolean, if True returns 'sections_list' in addition to 'options' (default=False)
    :param import_defaults: optional, a boolean, if True defaults are imported from config_defaults.json (default=False)
    :param overwrite_options: optional, a boolean, if True overwrite options interpreted (default=False)
        overwrite flag can be set to any of these: SatData, minifiles, SeaBASS, searches, lists, IDB, EDB, MDB, PNG
        special options:
            'all' --> overwrite all of the above listed.
            'all_except_SatData_minifiles' (config default) --> overwrite everythin except SatData and minifiles.
    :return:
    options, a dictionary (containing all the options defined in config_file.ini).
    sections_list, a list (containing all the names of the sections in config_file.ini)
    '''
    if type(path_to_config) != str:
        raise ValueError('path_to_config must be a string, %s instead' % path_to_config)

    Config = configparser.ConfigParser()
    Config.optionxform = str
    Config.read(path_to_config)

    options = {}

    # Iterate over sections contained in config_file.ini
    sections_list = list(Config.sections())

    for section in sections_list:
        options_section = Config.options(section)
        for option in options_section:
            options[option] = Config.get(section, option)

    if not options:
        raise IOError('No (or empty) file found in %s' % path_to_config)

    if sections:
        return options, sections_list

    if import_defaults:
        # If not specified in config_file.ini set path_to_CODE_HOME
        options = set_path_CODE_HOME(options)

        # Import defaults from config_defaults.json
        path_defaults = os.path.join(options['path_CODE_HOME'], 'config_defaults.json')
        with open(path_defaults) as json_file:
            defaults = json.load(json_file)

        for option in defaults.keys():
            if option not in options:
                options[option] = defaults[option]

    # Replace strings "True", "False" and "None"
    for option in options.keys():
        if options[option] == 'True':
            options[option] = True
        if options[option] == 'False':
            options[option] = False
        if options[option] == 'None':
            options[option] = None

    # Overwrite_options
    if overwrite_options:
        overwrite_large = ['searches', 'SatData', 'minifiles']
        overwrite_small = ['SeaBASS', 'lists', 'IDB', 'EDB', 'MDB', 'PNG']
        if not options['overwrite']:
            overwrite_list = []
        elif (options['overwrite'] == True) or (options['overwrite'] == 'all'):
            overwrite_list = overwrite_large + overwrite_small
        elif options['overwrite'] == 'all_except_SatData_minifiles':
            overwrite_list = overwrite_small
        else:
            try:
                overwrite_list = splitS(options['overwrite'])
                assert(np.all([True if ov in overwrite_large + overwrite_small else False for ov in overwrite_list]))
            except:
                raise ValueError('Invalid option "overwrite: %s" in config_file.ini' % options['overwrite'])

        for ov in overwrite_small + overwrite_large:
            if ov in overwrite_list:
                options['overwrite_%s' % ov] = True
            else:
                options['overwrite_%s' % ov] = False

    # Get the keys of the dictionary sorted alphabetically
    sorted_keys = sorted(options.keys(), key=lambda x: x.lower())

    # Create a new dictionary with keys sorted alphabetically
    options = {key: options[key] for key in sorted_keys}

    return options

def setInfo2setID(setInfo):
    '''
    Purpose: Return set ID from setInfo

    :param setInfo: a dictionary, containing the info on the set (a row in satellite_datasets.csv)
    :return:
    setID, a string, the ID of the set...
    '''
    setID = '_'.join([setInfo['Platform'],
                      setInfo['Sensor'],
                      setInfo['Level'],
                      setInfo['Processor'],
                      setInfo['Collection'],
                      setInfo['Resolution'],
                      setInfo['SetID']])

    return setID

def minifileSuffix(stationLat, stationLon, minifiles_winSize):
    '''
    Purpose of this function: Add minifile suffix, indicating station lat/lon and window size

    e.g. of suffix: '.W01813000N2760000_5x5.nc'

    indicating that:
        i)   the station longitude is -18.130,
        ii)  the station latitude is 27.600, and
        iii) the minifile window size is 5x5

    :param stationLon: a float, station longitude
    :param stationLat: a float, station latitude
    :param minifiles_winSize: an (odd) integer, indicating minifile window size
    :return:
        suffix, a string
    '''
    suffix = '.%s%08d%s%07d_%ix%i.nc' % (
    str(int(np.sign(stationLon))).replace('-1', 'W').replace('1', 'E').replace('0', 'E'), np.abs(stationLon * 100000),
    str(int(np.sign(stationLat))).replace('-1', 'S').replace('1', 'N').replace('0', 'N'), np.abs(stationLat * 100000),
    minifiles_winSize, minifiles_winSize)
    return suffix

def minifileSuffix2latLonWinSize(minifile):
    '''
    Purpose of this function: Obtain lat, lon and minifiles_winSize from minifile name

    :param minifile: a string, name of minifile (either full path or basename)
    :return:
    latIS: a float, latitude of station, decimal degrees North
    lonIS: a float, longitude of station, decimal degrees East
    minifiles_winSize: an (odd) integer, size (px) of minifile
    '''

    try:
        suffixPattern = minifile.split('.')[-2].split('_')
        assert(len(suffixPattern) == 2)

        latIS = int(suffixPattern[0][9:].replace('N', '').replace('S', '-'))/100000
        lonIS = int(suffixPattern[0][:9].replace('E', '').replace('W', '-'))/100000

        minifiles_winSizePattern = suffixPattern[1].split('x')
        assert(minifiles_winSizePattern[0] == minifiles_winSizePattern[1])
        minifiles_winSize = int(minifiles_winSizePattern[0])
    except:
        raise ValueError('Check if input string is actually the name of a minifile: %s' % minifile)

    return latIS, lonIS, minifiles_winSize

def extractionSuffix2latLonWinSize(extractionID):
    '''
    Purpose of this function: Obtain lat, lon and minifiles_winSize from extraction ID
    :param extractionID: a string, an extraction ID
    :return:
    latIS: a float, the latitude of the lat/lon pair used to identify the centroid of the extraction
    lonIS: a float, the longitude of the lat/lon pair used to identify the centroid of the extraction
    timeStamp: a string, the time stamp, of format yyyy-mm-ddThh:mm:ss
    '''
    try:
        extractionInfo = extractionID.split('_')

        latIS = int(extractionInfo[-1][9:].replace('N', '').replace('S', '-'))/100000
        lonIS = int(extractionInfo[-1][:9].replace('E', '').replace('W', '-'))/100000

        year   = extractionInfo[-7]
        month  = extractionInfo[-6]
        day    = extractionInfo[-5]
        hour   = extractionInfo[-4]
        minute = extractionInfo[-3]
        second = extractionInfo[-2]

        timeStamp = pd.Timestamp('%s-%s-%sT%s:%s:%s' % (year,month,day,hour,minute,second))

    except:
        raise ValueError('Check if input string is actually an extraction ID: %s' % extractionID)

    return latIS, lonIS, timeStamp

def dateUTC(img,FS,product_stage='minifiles'):
    '''
    Purpose of this function: return date string, extracted from SatData/minifile name
    :param img: a string, minifile basename (not full path)
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param product_stage: a string, either 'minifiles' or 'SatData' (default is 'minifiles').
    :return:
        dateUTC: a string, containing the date. format: yyyy-mm-dd hh:mm:ss
    '''
    try:
        timeFormat0 = splitS(FS['%s_name_time' % product_stage])
        assert (len(timeFormat0) >= 2)
        timeFormat = timeFormat0[0]
        timeImg = ''
        for timeStr in timeFormat0[1:]:
            assert (len(timeStr.split(':')) == 2)
            start = int(timeStr.split(':')[0])
            end = int(timeStr.split(':')[1])
            timeImg += img[start:end]
        dateUTC = str(datetime.datetime.strptime(timeImg, timeFormat))
    except:
        raise ValueError(
            'Check %s_name_time entry in config file' % (product_stage))

    return dateUTC

def SatData_dir(path_to_SatData):
    '''
    Separate path_to_SatData into source and proper path_to_SatData
    NB: path_to_SatData in setInfo is given as "source:path_to_SatData".

    param: path_to_SatData, a string in the format "source:/path/to/SatData",
        following options in config_file.ini.
        Exception: "query_local_DB_vertices".
    output:
        source: a string
        path_to_SatData: a string
    '''

    if path_to_SatData == 'query_local_DB_vertices':
        source = 'query_local_DB_vertices'
    else:
        path_to_SatData0 = path_to_SatData.split(':')
        if len(path_to_SatData0) == 2:
            source, path_to_SatData = path_to_SatData0
        else:
            raise ValueError('Function not supported for path_to_SatData option: %s' % (path_to_SatData))

    return source, path_to_SatData

def imgSeries(time_start, time_stop, setInfo, FS):
    '''
    Purpose of this function: Obtain which is the SatData/minifile dataset according to the specifications in setInfo

    :param time_start: a string, format yyyy-mm-ddThh:mm:ss, indicating the start of the queried period.
    :param time_stop: a string, format yyyy-mm-ddThh:mm:ss, indicating the stop of the queried period.
    :param setInfo: a dictionary, containing the info on the set (a row in satellite_datasets.csv)
    :param FS: a dictionary, containing info on SatData and minifile file structure.
    :return:
    imgList, a list of images compatible with the queried lat/lon time frame.
    '''

    # Define "img" tag according to product_stage
    imgTag    = FS['SatData_name_format']

    _, path_to_SatData = SatData_dir(setInfo['path_to_SatData'])

    if path_to_SatData == 'query_local_DB_vertices':
        raise ValueError('Function does not support option "query_local_DB_vertices".')

    imgPaths0 = list_files_in_directory(path_to_SatData)

    # mainDir: In which level is the main directory of SatData...
    mainDir = {}
    mainDir['multiple_netcdf'] = -2
    mainDir['single_netcdf'] = -1

    if FS['SatData_format'] not in mainDir:
        raise ValueError('Please include %s in mainDir (dict)' % FS['SatData_format'])

    imgPaths1 = list(set([os.path.sep.join(f.split(os.path.sep)[:mainDir[FS['SatData_format']]]) for f in imgPaths0]))

    imgPaths = []
    for path in imgPaths1:
        imgPath0 = glob.glob(os.path.join(path, imgTag))
        imgPaths += imgPath0

    imgList = []
    for imgPath in imgPaths:
        img = os.path.basename(imgPath)
        status = True
        # Check properties in name
        if 'SatData_name_check' in FS.keys():
            checks = splitS(FS['SatData_name_check'])
            for check in checks:
                try:
                    property = check.split('_')[0]
                    start = int(check.split('_')[1].split(':')[0])
                    end = int(check.split('_')[1].split(':')[1])
                    if not setInfo[property] == img[start:end]:
                        status = False
                        break
                except:
                    raise ValueError('Check SatData_name_check entry in SatData_minifiles_config/%s_%s_%s_%s' % (setInfo['Processor'],
                                                                                                                 setInfo['Level'],
                                                                                                                 setInfo['Platform'],
                                                                                                                 setInfo['Sensor']))
        # Check time of product lies between time_start and time_stop:
        imgTime = dateUTC(img, FS, product_stage='SatData')
        status = status and (pd.to_datetime(imgTime) > pd.to_datetime(time_start)) and (pd.to_datetime(imgTime) < pd.to_datetime(time_stop))

        # If any of the checks fail, drop file, else keep it
        if status:
            imgList += [imgPath]

    return imgList

def fileStruct(setInfo,options):
    '''
    Purpose of this function: Parse file structure file (see CODE_HOME/SatData_minifiles_config)
    :param setInfo: a dictionary, containing the info on the set (a row in satellite_datasets.csv)
    :param options: dictionary, containing the info of config_file.ini.
    :return:
        FS: a dictionary, containing info on SatData and minifile file structure.
    '''

    platform  = setInfo['Platform']
    sensor    = setInfo['Sensor']
    processor = setInfo['Processor']
    level     = setInfo['Level']

    try:
        minifiles_winSize = options['minifiles_winSize']
    except:
        minifiles_winSize = '?'

    if 'path_CODE_HOME' not in options:
        options = set_path_CODE_HOME(options)

    path_CODE_HOME   = options['path_CODE_HOME']

    fileStructConfigFile = os.path.join(path_CODE_HOME,'SatData_minifiles_config','%s_%s_%s_%s' % (processor,level,platform,sensor))
    FS = config2options(fileStructConfigFile)
    if not FS:
        raise ValueError('Minifile/EDB creation not supported for processor %s, level %s, platform %s, sensor %s' % (processor,level,platform,sensor))
    FS['minifiles_name_format'] = FS['minifiles_name_format'].replace('_?x?.', '_%sx%s.' % (minifiles_winSize,minifiles_winSize))

    return FS

def flag_data(flags,flags_we_want,flag_meanings='standard',flag_masks='standard',ignore_flag_missing=False):
    '''
    Purpose of this function: Return a mask, turned on wherever any of the 'flags_we_want' is turned on and the flag info contained in flags
    :param flags: an xarray data array, containing the flag-to-bit mapping
        e.g. if a certain pixel/element is 21, then flags associated to bits 1, 4 and 16 are turned on for that pixel/element (1+4+16=21)
    :param flags_we_want: a list of "flag meanings" or "flag names" e.g. ['COAST','CLOUD','LAND']
    :param flag_meanings: list of flag meanings (if 'standard', taken from the homonymous attribute of the "flags" data array)
    :param flag_masks: list of bits assigned to each flag in flag_meanings (if 'standard', taken from the homonymous attribute of the "flags" data array)
    :param ignore_flag_missing, optional, if True, simply skip this flag if missing from the list of flags, otherwise raise error. Default: False
    :return:
        flag_mask: a numpy array of booleans, indicating whether the set of flags in flags_we_want is or not activated for each pixel.
            In other words: if a certain element/pixel in flag_mask is 1, this means that
            one or more of the flags listed in 'flags_we_want' is turned on for that element/pixel
        flag_info: a dictionary, containing the meanings and associated bits of the input set of flags 'flag_meanings'.
    '''

    if isinstance(flag_meanings, str) and flag_meanings == 'standard':
        flag_meanings  = flags.flag_meanings
    if isinstance(flag_masks, str) and flag_masks    == 'standard':
        flag_masks     = flags.flag_masks

    flag_meanings = flag_meanings.split(' ')

    assert(len(flag_meanings) == len(flag_masks))

    flag_bits   = np.uint32()
    flag_data   = flags[:]

    for flag in flags_we_want:
        try:
            flag_bits = flag_bits | flag_masks[flag_meanings.index(flag)]
        except:
            if ignore_flag_missing:
                continue
            else:
                raise ValueError(flag + " not present")
    flag_mask = (flag_data & flag_bits) > 0
    flag_mask = np.ma.getdata(flag_mask)

    flag_info   = dict(zip(flag_meanings, flag_masks))

    return flag_mask, flag_info

def statsUnits(stat):
    '''
    Purpose: Retrieve units of statistic.
    if 'keep', the units are kept from the original data (e.g. units of Rrs_mean is 1/sr, i.e. the same as Rrs)

    :param stat: a string, the statistic
    :return:
    units of the statistic, a string.
    '''

    units = {}
    units['mean'  ] = 'keep'
    units['median'] = 'keep'
    units['std'   ] = 'keep'
    units['iqr'   ] = 'keep'
    units['cv'    ] = '%'
    units['qcd'   ] = '%'
    units['q1'    ] = 'keep'
    units['q3'    ] = 'keep'
    units['N'     ] = 'unitless'
    units['N_flagged'] = 'unitless'
    units['N_outliers'] = 'unitless'

    # Statistics relevant for categorical cases e.g. OWC
    units['mode'  ] = 'keep'
    units['std_categorical'] = 'keep'
    units['non_mode_proportion'] = '%'

    return units[stat]

def stats_categorical(data,ignore_nans=True):
    '''
    Define statistics for categorical data, e.g. Optical Water Class.
    1) measure of central value --> mode.
    2) measure of dispersion from central value --> "std_categorical"
        std_categorical= sqrt{sum(i=0...K ocurrences[i]*(i^2))/sum(occurrences)}
        where occurences is sorted in descending order.
    3) measure of percentual dispersion --> non_mode_proportion = 100*"non-mode counts"/"total counts"

    e.g. if data = ['class1','class2','class1','class1','class3','class3','class1']
    (equivalently, data = [1,2,1,1,3,3,1])
    then
    mode = 'class1' (with 4 occurrences)
    std_categorical = sqrt{(4*(0^2) {class 1} + 2*(1^2) {class 3} + 1*(2^2) {class 2})/7} = (6/7)^0.5 = 0.92582009977
    non_mode_proportion = 100*3/7 = 42.857142857
    '''

    # TEST
    # data = np.ma.array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2,
    #                     1, 1, 1, 1, 1, 1, 1, 3, 2, 3, 1, 1], mask=False)
    # data.mask[-1] = True
    # ignore_nans = True

    stats_categorical = {}
    stats_categorical['mode'] = np.nan
    stats_categorical['std_categorical'] = np.nan
    stats_categorical['non_mode_proportion'] = np.nan

    if ignore_nans:
        data = data[~np.isnan(data)]

    # All NaN, return NaN
    if len(data) == 0:
        return stats_categorical

    categories, counts = np.unique(data, return_counts=True)

    sortCountsIdx = np.argsort(counts)[::-1]

    categories = categories[sortCountsIdx]
    counts = counts[sortCountsIdx]
    # non mono-modal case: return Nan

    if len(counts) == 1:
        stats_categorical['mode'] = categories[0]
        stats_categorical['std_categorical'] = 0
        stats_categorical['non_mode_proportion'] = 0
    elif counts[0] == counts[1]:
            return stats_categorical
    else:
        stats_categorical['mode'] = categories[0]
        stats_categorical['std_categorical'] = np.sqrt(np.sum(counts*(np.arange(len(counts))**2)) / np.sum(counts))
        stats_categorical['non_mode_proportion'] = 100*np.sum(counts[1:])/np.sum(counts)

    return stats_categorical

def statsArray(data,mask=False,stats_set=['mean', 'std', 'cv'],outliercond=None,ignore_nan=True):
    '''
    Purpose of this function: Compute statistics listed in 'stats_set' over 'data'.
    Masked data ('mask') will be excluded, as well as outliers detected by 'outliercond'

    :param data: a numpy.array. These data will be flattened (i.e. the result will be independent on the shape of 'data')
    :param mask: optional, a numpy array of booleans. Pixels/elements marked as True (1) won't be considered for the statistics. default: False
    :param stats_set: optional, a list of strings, containing the statistics that you wish to calculate. default: ['mean','std','cv']
        Default stats are mean, standard deviation and coefficient of variation.
    :param outliercond: optional, a list of strings, indicating a criterion to exclude outliers. If None, no criterion is applied. Default: None
        e.g. outliercond = ['below_q1_1.5_iqr','above_q3_1.5_iqr']
    :param ignore_nan: optional, a boolean (default True).
        If True, NaNs won't be considered in the statistics calculation.
        If False, statistics will retrieve NaN in case a NaN is found among the non-masked set of data.
    :return:
        stats: a dictionary, containing the values of the desired stats (specified in 'stats_set').
            Additionally, it retrieves:
                i)   N ----------> Number of elements in 'data'.
                ii)  N_flagged --> Number of 'flagged' or non-valid elements in 'data'
                iii) N_outliers -> Number of outliers detected

        outlierFlag: a numpy array of booleans, the same shape as 'data', indicating where outliers where detected.
    '''

    if ignore_nan:
        nanCond = 'ignore-nan'
    else:
        nanCond = 'keep-nan'

    op = {'keep-nan':{},'ignore-nan':{}}
    op['keep-nan'  ]['mean'  ] = lambda x: np.mean(   x.compressed())
    op['ignore-nan']['mean'  ] = lambda x: np.nanmean(x.compressed())
    op['keep-nan'  ]['median'] = lambda x: np.median(   x.compressed())
    op['ignore-nan']['median'] = lambda x: np.nanmedian(x.compressed())
    op['keep-nan'  ]['std'   ] = lambda x: np.std(    x.compressed())
    op['ignore-nan']['std'   ] = lambda x: np.nanstd( x.compressed())
    op['keep-nan'  ]['iqr'   ] = lambda x: np.percentile(   x.compressed(),75) - np.percentile(   x.compressed(),25)
    op['ignore-nan']['iqr'   ] = lambda x: np.nanpercentile(x.compressed(),75) - np.nanpercentile(x.compressed(),25)
    op['keep-nan'  ]['cv'    ] = lambda x: 100*np.std(   x.compressed())/np.abs(np.mean(   x.compressed()))
    op['ignore-nan']['cv'    ] = lambda x: 100*np.nanstd(x.compressed())/np.abs(np.nanmean(x.compressed()))
    op['keep-nan'  ]['qcd'   ] = lambda x: 100*(np.percentile(   x.compressed(),75) - np.percentile(   x.compressed(),25))/np.abs(np.percentile(   x.compressed(),75) + np.percentile(   x.compressed(),25))
    op['ignore-nan']['qcd'   ] = lambda x: 100*(np.nanpercentile(x.compressed(),75) - np.nanpercentile(x.compressed(),25))/np.abs(np.nanpercentile(x.compressed(),75) + np.nanpercentile(x.compressed(),25))
    op['keep-nan'  ]['q1'    ] = lambda x: np.percentile(   x.compressed(),25)
    op['ignore-nan']['q1'    ] = lambda x: np.nanpercentile(x.compressed(),25)
    op['keep-nan'  ]['q3'    ] = lambda x: np.percentile(   x.compressed(),75)
    op['ignore-nan']['q3'    ] = lambda x: np.nanpercentile(x.compressed(),75)

    op['keep-nan'  ]['mode'] = lambda x: stats_categorical(x.compressed(),ignore_nans=True)['mode']
    op['ignore-nan']['mode'] = lambda x: stats_categorical(x.compressed(),ignore_nans=False)['mode']
    op['keep-nan'  ]['std_categorical'] = lambda x: stats_categorical(x.compressed(),ignore_nans=True)['std_categorical']
    op['ignore-nan']['std_categorical'] = lambda x: stats_categorical(x.compressed(),ignore_nans=False)['std_categorical']
    op['keep-nan'  ]['non_mode_proportion'] = lambda x: stats_categorical(x.compressed(),ignore_nans=True)['non_mode_proportion']
    op['ignore-nan']['non_mode_proportion'] = lambda x: stats_categorical(x.compressed(),ignore_nans=False)['non_mode_proportion']

    data_masked = np.ma.array(data, mask=mask)

    # BOR: Before Outlier Removal
    stats_BOR = {key:val(data_masked) for key,val in op[nanCond].items() if key in stats_set}

    # Outlier removal, only if outliercond=True
    outlierFlag = np.zeros(np.shape(data_masked),dtype=bool)
    if not outliercond:
        pass
    else:
        for outC in outliercond:
            outlierFlagCond = np.zeros(np.shape(data))
            # e.g. outC = above_mean_1.5_std
            cond0 = outC.split('_')
            assert(len(cond0) == 4)
            # NB: performed over "data", i.e., not masked... then outlier mask is corrected for this.
            if cond0[0] == 'above':
                outlierFlagCond = data > stats_BOR[cond0[1]] + float(cond0[2])*stats_BOR[cond0[3]]
            elif cond0[0] == 'below':
                outlierFlagCond = data < stats_BOR[cond0[1]] - float(cond0[2])*stats_BOR[cond0[3]]

            outlierFlagCond = (outlierFlagCond) & (~ mask)

            outlierFlag = (outlierFlag) | (outlierFlagCond)

    data_masked = np.ma.array(data, mask=(mask) | (outlierFlag))

    stats = {key:val(data_masked) for key,val in op[nanCond].items() if key in stats_set}

    stats['N'         ] = np.size(data)
    stats['N_flagged' ] = np.sum(mask)
    stats['N_outliers'] = np.sum(outlierFlag)

    return stats, outlierFlag

def DB_general_attributes(D):
    '''
    Purpose: Add general attributes (institution, contact, creation time) to attributes dictionary
    :param D: a dictionary, containing attributes
    :return:
    D, the same dictionary but with attributes institution, contact and creation_time added...
    '''

    D['institution'] = 'European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)'
    D['contact'] = 'Juan Ignacio Gossn, ops@eumetsat.int'
    D['creation_time'] = str(datetime.datetime.utcnow()).replace(' ', 'T')

    return D

def differenceStat(insitu,satell,central,log10scale,absolute,percentual):
    '''
    Purpose: Calculate the following comparison metrics:
        (Log) Mean/Median (Absolute) (Percentual) Difference
    for insitu vs. satellite. An acronym for each of these metrics is retrieved.

    Some examples
    i)   Mean Difference (MD) = sum(insitu-satell)/N [N = number of data points]
    ii)  Median Difference (MdD) = median(insitu-satell)
    iii) Median Absolute Difference (MdAD) = median(|insitu-satell|)
    iv)  Log10-transformed Mean Absolute Difference (LogMAD) = 10^sum(log_10(|satell|)-log_10(|insitu|))/N
    v)   Median Absolute Percentual Difference = 100*median(|(insitu-satell)/insitu|)

    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param central: a string, either 'mean' or 'median' (see examples above)
    :param log10scale: a boolean, if True, apply log10-transform (see examples above)
    :param absolute: a boolean, if True, take absolute value (see examples above)
    :param percentual: a boolean, if True, take percentual value (see examples above)
    :return:
    stat: a float, the value of the requested metric, according to the input parameters
    acronym: a string, the acronym of the requested metric (see examples above)
    '''

    if not log10scale:
        mag = satell-insitu
    else:
        mag = np.log10(satell)-np.log10(insitu)

    if percentual:
        mag = mag/insitu

    if absolute:
        mag = np.abs(mag)

    if central == 'mean':
        stat = np.mean(mag)
    elif central == 'median':
        stat = np.median(mag)
    else:
        raise ValueError('%s must be either "mean" or "median"' % central)

    if log10scale:
        stat = 10**stat

    if percentual:
        stat = 100*stat

    acronym = ''

    if log10scale:
        acronym = 'Log'

    if central == 'mean':
        acronym += 'M'
    elif central == 'median':
        acronym += 'Md'

    if absolute:
        acronym += 'A'

    if percentual:
        acronym += 'P'

    acronym += 'D'

    return stat,acronym

def statsMetrics1D(insitu,satell,prod,stats_prod_singleBand):
    '''
    Purpose: Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param prod: a string, representing the name of the comparison product.
    :param stats_prod_singleBand: a list, specifying the subset of statistic parameters of interest
    :return:
    statistics, a pandas dataframe, with the requested statistics
    '''
    # Initial check, dimensions of inputted insitu and satell arrays
    try:
        assert(np.shape(insitu) == np.shape(satell))
        assert(np.squeeze(insitu).ndim  == np.squeeze(satell).ndim <= 1)
    except:
        raise ValueError('both "insitu" and "satell" shoud be arrays of the same shape and with dimensions <=1.')

    # Eliminate NaNs to compute statistics.
    notNans = ~(np.isnan(insitu) | np.isnan(satell))
    insitu = insitu[notNans,...]
    satell = satell[notNans,...]

    # Initialise output dataframe
    statistics = pd.DataFrame()
    statistics.index.name = 'product_singleband'
    statistics.loc[prod,'N'] = len(insitu)
    statistics['N'] = statistics['N'].astype(int)

    # Perform linear regression
    try:
        assert(statistics.loc[prod,'N'] >= 3)
        gradient, intercept, r_value, p_value, std_err = scipy_stats.linregress(insitu, satell)
    except:
        print('%s: cannot perform linear regression with less than 3 points' % prod)
        gradient, intercept, r_value, p_value, std_err = (np.nan,np.nan,np.nan,np.nan,np.nan)
    statistics.loc[prod,'slope'] = gradient
    statistics.loc[prod,'intercept'] = intercept
    statistics.loc[prod,'R2'] = r_value

    # Compute deviation metrics (e.g MAD = Mean Absolute Deviation)
    for central in ['mean', 'median']:
        for log10scale in [False,True]:
            for absolute in [False,True]:
                for percentual in [False, True]:
                    # NB: Log percentual deviation statistics are avoided
                    if not (percentual and log10scale):
                        value,acronym = differenceStat(insitu,satell,central,log10scale,absolute,percentual)
                        statistics.loc[prod,acronym] = value

    # Set to NaN all columns not specified in stats_prod_singleBand
    statistics[statistics.columns.difference(stats_prod_singleBand)] = np.nan
    return statistics

def statsMetrics2D(insitu,satell,prod_bands,prod_chi2_band,stats_prod_spectral,prod):
    '''
    Purpose: Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, (N,Nbands) with the insitu data.
    :param satell: np.array, (N,Nbands) with the satellite data, all bands.
    :param prod_bands: np.array (Nbands) bands where prod is reported, in nm.
    :param prod: a string, representing the name of the comparison product.
    :return:
    statistics: a pandas dataframe, containing the requested statistical parameters.
    '''

    # Initial check: shape of insitu and satell
    try:
        assert(np.shape(insitu) == np.shape(satell))
    except:
        raise ValueError('Input arrays "insitu" and "satell" should be of the same shape.')

    # Eliminate scans with all NaNs.
    notNansScans = ~(np.all(np.isnan(insitu),axis=1) | np.all(np.isnan(satell),axis=1))
    insitu = insitu[notNansScans,:]
    satell = satell[notNansScans,:]

    # Eliminate bands with all NaNs.
    notNansBands = ~(np.any(np.isnan(insitu),axis=0) | np.any(np.isnan(satell),axis=0))
    insitu = insitu[:,notNansBands]
    satell = satell[:,notNansBands]
    prod_bands = prod_bands[notNansBands]

    # Initialise output
    statistics = pd.DataFrame()
    statistics.index.name = 'product_spectral'
    statistics.loc[prod,'N'] = insitu.shape[0]
    statistics['N'] = statistics['N'].astype(int)
    statistics.loc[prod,'Nbands'] = insitu.shape[1]
    statistics['Nbands'] = statistics['Nbands'].astype(int)

    # Compute SAM: Spectral Angle Mapper
    scalarProd = np.sum(insitu * satell, axis=1)
    insitu_norm = np.linalg.norm(insitu, axis=1)
    satell_norm = np.linalg.norm(satell, axis=1)
    statistics.loc[prod,'SAM'] = np.mean(180/np.pi*np.arccos(scalarProd/(insitu_norm * satell_norm)))

    # Compute chi2
    try:
        prod_chi2_band_index = np.where(prod_bands == prod_chi2_band)[0][0]
    except:
        print('%s not valid to estimate chi_2' % prod_chi2_band)
    else:
        insitu_Y = (insitu.T/insitu[:,prod_chi2_band_index]).T
        satell_Y = (satell.T/satell[:,prod_chi2_band_index]).T
        statistics.loc[prod,'chi2'] = np.mean(np.sum((insitu_Y-satell_Y)**2/insitu_Y,axis=1))

    # Set to NaN all columns not specified in stats_prod_spectral
    statistics[statistics.columns.difference(stats_prod_spectral)] = np.nan
    return statistics

def reshuffleDatasetVariables(DB):
    '''
    Purpose: Reshuffle variables and coordinates in xarray dataset "DB":
        1) coordinates
        2) variables not starting with number (e.g. Rrs)
        3) variables starting with number (e.g. 2m_wind)
    :param DB: an xarray dataset
    :return:
    DB, the same dataset but with re-shuffled variables
    '''

    variables = []
    variables = variables + sorted(list(DB.coords))
    variables = variables + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and not (v[0].isnumeric())])
    variables = variables + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and (v[0].isnumeric())])
    DB = DB[variables]
    return DB

def timeStamp2yrMnthDayHrMinSec(timeStamp):
    '''
    Purpose: gets year, month, day and hour from time stamp in the format yyyy-mm-ddThh:MM:ss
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
    Purpose: Get solar position (local solar zenith and azimuth angles) from latitude, longitude and time in UTC
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :return:
    SZA, a float, the sun zenith angle in degrees
    SAA, a float, the sun azimuth angle in degrees.
        Positive azimuth values correspond to east of north;
        Negative larger than 180 values correspond to west of north.
    '''

    # TEST
    # latitude  = 90
    # longitude = 0
    # timeStamp = '2020-12-21T09:10:01'

    year, month, day, hour, minute, second = timeStamp2yrMnthDayHrMinSec(timeStamp)

    date = datetime.datetime(int(year), int(month), int(day), int(hour), int(minute), int(second), tzinfo=datetime.timezone.utc)

    # PYSOLAR - GPL license :(
    # SZA = 90 - pysol.get_altitude(lat, lon, date)
    # SAA = pysol.get_azimuth(lat, lon, date)

    # with ephem: - no license issues :)
    Sun = ephem.Sun()
    observer = ephem.Observer()
    observer.lat = str(lat)
    observer.lon = str(lon)
    observer.date = date.strftime("%Y/%m/%d %H:%M:%S")
    Sun.compute(observer)
    SZA = 90 - np.rad2deg(float(repr(Sun.alt)))
    SAA = np.rad2deg(float(repr(Sun.az)))

    # These uncertainty values correspond to the standard deviation values (k=1) for solar azimuth and altitude error
    # reported at: https://pysolar.readthedocs.io/en/latest/ --> Shall we assume similar values for ephem??

    dSZA = 0.0795
    dSAA = 0.0055

    return SZA, SAA, dSZA, dSAA

def sunEarthDistance(timeStamp):
    '''
    Purpose: Retrieves Sun-Earth distance corresponding to the input time stamp in UTC.
    Follows VSOP87, for which the uncertainty is constrained to 725 km, according to pyephem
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
########## END ##########
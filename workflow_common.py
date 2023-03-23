#!/usr/bin/env python
# coding: utf-8
#%%

import configparser
import numpy as np
np.warnings.filterwarnings('ignore')
import glob
import datetime
import os
import pandas as pd
import ephem
# import pysolar.solar as pysol --> GPL license, not belonging to BSD
from scipy import stats


'''
This script contains many of the 'common' functions used by more than one routine in ThoMaS.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def set_path_CODE_HOME(options):
    '''
    Purpose: set path_CODE_HOME if inexistent

    '''
    if 'path_CODE_HOME' not in options:
        options['path_CODE_HOME'] = os.path.dirname(__file__)
    if not all([os.path.exists(os.path.join(options['path_CODE_HOME'], file)) for file in ['main.py','workflow_common.py']]):
        raise ValueError('Path to ThoMaS CODE_HOME (%s) is set incorrectly! Try setting it manually (and correctly) in '
                         'config_file.ini:\n\n[global]\npath_CODE_HOME: /full/path/to/ThoMaS' % options['path_CODE_HOME'])
    return options

def checkrequiredFields(inputDict, requiredFields=[], message='Mandatory field %s missing'):

    # Check whether all the required fields are specified in "options":
    for field in requiredFields:
        if field not in inputDict:
            raise KeyError(message % field)

    return

def listlog(pathFile,logfileName,fileName):
    '''
    Purpose of this function:
    If the log "/pathFile/logfileName" exists, it checks whether fileName is among the lines of the log.
    If it does not exist, it creates it and returns fileInList=False.

    :param pathFile: string, path to log file
    :param logfileName: string, name of log file
    :param fileName: string, name of SatData
    :return: bool, fileInList, True if /pathFile/logfileName exists and fileName is among its lines, False otherwise.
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

def config2options(path_to_config, sections=False):
    '''
    Purpose of this function: Parse config file (located in path_to_config) to a dictionary (options)

    :param path_to_config: a string, /full/path/to/configFile
    :param str2list: optional, a boolean, if True all values in the output dictionary are converted to strings following the "splitS" method
    :return: options, a dictionary (containing all the options defined in the config file).
    '''
    if type(path_to_config) != str:
        raise ValueError('path_to_config must be a string, %s instead' % path_to_config)

    Config = configparser.ConfigParser()
    Config.optionxform = str
    Config.read(path_to_config)

    options = {}

    sections_list = list(Config.sections())

    for section in sections_list:
        options_section = Config.options(section)
        for option in options_section:
            options[option] = Config.get(section, option)

            if options[option] == 'True':
                options[option] = True
            if options[option] == 'False':
                options[option] = False

    if not options:
        raise IOError('No (or empty) file found in %s' % path_to_config)

    if sections:
        return options, sections_list

    return options

def setInfo2setID(setInfo):
    '''
    Return set ID from setInfo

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

    e.g. of suffix: '.W018130N27600_5x5.nc'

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
    :param FS: a dictionary, File Structure (depends on Satellite platform, Satellite sensor, Processor, and Level)
        This will indicate how to extract the time string from the image name.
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

def imgSeries(lat, lon, time_start, time_stop, setInfo, FS, options, product_stage='minifiles', EDB_winSize=None, EDB_protocol='EUMETSAT'):
    '''
    Purpose of this function: Obtain which is the SatData/minifile dataset according to the specifications in setInfo

    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData/minifiles.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file.
    :param EDB_winSize: an integer, size of the window or macropixel (less or equal than size of the minifile window!)
    :param product_stage: a string, either 'minifiles' or 'SatData' (default is 'minifiles').
    :param EDB_protocol: a string, defining an extraction protocol (default is 'EUMETSAT'). Check CODE_HOME/protocols
    :return:
    extractions_setID: a string, an ID for the extraction set
        naming convention:
            for EDB:
                EDB_Platform_Sensor_Level_Processor_Collection_Resolution_EDB_protocol_WinSizexWinSize_siteID
    extractions: a dictionary, whose keys are the extraction IDs and whose values are the /full/paths/to/each/SatData-or-minifile
        naming convention: extractions_setID_yyyy_mm_dd_hh_mm_ss
    '''

    # Define "img" tag accroding to product_stage
    if product_stage == 'SatData':
        imgTag    = FS['%s_name_format' % product_stage]
    elif product_stage == 'minifiles':
        imgTag = FS['%s_name_format' % product_stage]
        minifiles_winSize = int(options['minifiles_winSize'])
        minifiles_suffix = minifileSuffix(float(lon), float(lat), minifiles_winSize)
        imgTag = imgTag.replace('.?????????????_*x*.nc',minifiles_suffix)
    elif product_stage == 'EDB':
        startString = '_'.join(['EDB',
                                setInfo['Platform'],
                                setInfo['Sensor'],
                                setInfo['Level'],
                                setInfo['Processor'],
                                setInfo['Collection'],
                                setInfo['Resolution']])
        endString = setInfo['SetID'] + '.nc'

        imgTag = '%s*%s' % (startString, endString)
    else:
        raise ValueError('product_stage must be either "SatData", or "minifiles", or "EDB"')

    imgDir = setInfo['path_to_%s' % product_stage]

    if product_stage == 'SatData':
        if imgDir.startswith('EUMETSATdataStore:'):
            imgDir = imgDir.replace('EUMETSATdataStore:','')
        elif imgDir.startswith('local:'):
            imgDir = imgDir.replace('local:','')
        elif imgDir == 'query_local_DB':
            raise ValueError('Function not supported for path_to_%s option: %s' % (product_stage, imgDir))

    # TODO
    imgPaths = glob.glob(os.path.join(imgDir,imgTag))

    if len(imgPaths) == 0:
        print('No %s available in %s' % (product_stage,imgDir))

    imgList = []
    for imgPath in imgPaths:
        img = os.path.basename(imgPath)
        status = True
        if product_stage in ['SatData', 'minifiles']:
            # Check properties in name
            if '%s_name_check' % product_stage in FS.keys():
                checks = splitS(FS['%s_name_check' % product_stage])
                for check in checks:
                    try:
                        property = check.split('_')[0]
                        start = int(check.split('_')[1].split(':')[0])
                        end = int(check.split('_')[1].split(':')[1])
                        if not setInfo[property] == img[start:end]:
                            status = False
                            break
                    except:
                        raise ValueError('Check %s_name_check entry in SatData_minifiles_config/%s_%s_%s_%s' % (product_stage,
                                                                                                        setInfo['Processor'],
                                                                                                        setInfo['Level'],
                                                                                                        setInfo['Platform'],
                                                                                                        setInfo['Sensor']))
            # Check time of product lies between time_start and time_stop:
            imgTime = dateUTC(img, FS, product_stage=product_stage)
            status = status and (pd.to_datetime(imgTime) > pd.to_datetime(time_start)) and (pd.to_datetime(imgTime) < pd.to_datetime(time_stop))

        elif product_stage == 'EDB':
            pass
        else:
            raise ValueError('product_stage must be either "SatData", or "minifiles", or "EDB".')

        # If any of the checks fail, drop file, else keep it
        if status:
            imgList += [imgPath]

    return imgList

def fileStruct(setInfo,options):
    '''
    Purpose of this function: Parse file structure file (see CODE_HOME/SatData_minifiles_config)
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData/minifiles.
    :param options: dictionary, containing the info of the config file.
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

    path_CODE_HOME   = options['path_CODE_HOME']

    fileStructConfigFile = os.path.join(path_CODE_HOME,'SatData_minifiles_config','%s_%s_%s_%s' % (processor,level,platform,sensor))
    FS = config2options(fileStructConfigFile)
    if not FS:
        raise ValueError('Minifile/EDB creation not supported for processor %s, level %s, platform %s, sensor %s' % (processor,level,platform,sensor))
    FS['minifiles_name_format'] = FS['minifiles_name_format'].replace('_?x?.', '_%sx%s.' % (minifiles_winSize,minifiles_winSize))

    return FS

def flag_data(flags,flags_we_want,flag_meanings='standard',flag_masks='standard',ignore_flag_missing=False):
    '''
    Purpose of this function:

    :param flags: a numpy array, containing the flag-to-bit mapping
        e.g. if a certain pixel/element is 21, then flags associated to bits 1, 4 and 16 are turned on for that pixel/element (1+4+16=21)
    :param flags_we_want: a list of "flag meanings" or "flag names" e.g. ['COAST','CLOUD','LAND']
    :param flag_meanings: list of flag meanings (if 'standard', taken from the homonymous attribute of the "flags" data array)
    :param flag_masks: list of bits assigned to each flag in flag_meanings (if 'standard', taken from the homonymous attribute of the "flags" data array)
    :param ignore_flag_missing if True, simply skip this flag if missing from the list of flags, otherwise raise error!
    :return:
        flag_mask: a numpy array of booleans, indicating whether the set of flags in flags_we_want is or not activated for each pixel.
            In other words: if a certain element/pixel in flag_mask is 1, this means that
            one or more of the flags listed in 'flags_we_want' is turned on for that element/pixel
        flag_info: a dictionary, containing the meanings and associated bits of the input set of flags 'flag_meanings'.
    '''


    if flag_meanings == 'standard':
        flag_meanings  = flags.flag_meanings
    if flag_masks    == 'standard':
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
    Purpose: Retrieve units of statistic
    if 'keep', the units are kept from the original data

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

    return units[stat]

def statsArray(data,mask=False,stats_set=['mean', 'std', 'cv'],outliercond=None,ignore_nan=True):
    '''
    Purpose of this function: Compute statistics listed in 'stats_set' over 'data'.
    Masked data ('mask') will be excluded, as well as outliers detected by 'outliercond'

    :param data: a numpy.array. These data will be flattened (i.e. the result will be independent on the shape of 'data')
    :param mask: a numpy array of booleans. Pixels/elements marked as True (1) won't be considered for the statistics.
    :param stats_set: a list of strings, containing the statistics that you wish to calculate.
        Default stats are mean, standard deviation and coefficient of variation.
    :param outliercond: a list of strings, indicating a criterion to exclude outliers. If None, no criterion is applied
        e.g. outliercond = ['below_q1_1.5_iqr','above_q3_1.5_iqr']
    :param ignore_nan: a boolean (default True). If True, NaNs won't be considered in the statistics calculation.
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

    data_masked = np.ma.array(data, mask=mask)

    stats_BOR = {key:val(data_masked) for key,val in op[nanCond].items() if key in stats_set}

    # Outlier removal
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
    Add general attributes (institution, contact, creation time) to attributes dictionary
    :param D: a dictionary, containing attributes
    :return:
    The same dictionary but with attributes institution, contact and creation_time added...
    '''

    D['institution'] = 'European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)'
    D['contact'] = 'Juan Ignacio Gossn, ops@eumetsat.int'
    D['creation_time'] = str(datetime.datetime.utcnow()).replace(' ', 'T')

    return D

def differenceStat(insitu,satell,central,log10scale,absolute,percentual):
    '''
    Calculate the following comparison metrics:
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
    Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param prod: a string, representing the name of the comparison product.
    :return:
    '''
    assert(np.shape(insitu) == np.shape(satell))
    assert(np.squeeze(insitu).ndim  == np.squeeze(satell).ndim <= 1)

    notNans = ~(np.isnan(insitu) | np.isnan(satell))

    insitu = insitu[notNans,...]
    satell = satell[notNans,...]

    statistics = pd.DataFrame()
    statistics.index.name = 'product_singleband'

    statistics.loc[prod,'N'] = len(insitu)
    statistics['N'] = statistics['N'].astype(int)

    try:
        assert(statistics.loc[prod,'N'] >= 3)
        gradient, intercept, r_value, p_value, std_err = stats.linregress(insitu, satell)
    except:
        print('%s: cannot perform linear regression with less than 3 points' % prod)
        gradient, intercept, r_value, p_value, std_err = (np.nan,np.nan,np.nan,np.nan,np.nan)

    statistics.loc[prod,'slope'] = gradient
    statistics.loc[prod,'intercept'] = intercept
    statistics.loc[prod,'R2'] = r_value
    for central in ['mean', 'median']:
        for log10scale in [False,True]:
            for absolute in [False,True]:
                for percentual in [False, True]:
                    if not (percentual and log10scale):
                        value,acronym = differenceStat(insitu,satell,central,log10scale,absolute,percentual)
                        statistics.loc[prod,acronym] = value
    statistics[statistics.columns.difference(stats_prod_singleBand)] = np.nan
    return statistics

def statsMetrics2D(insitu,satell,prod_bands,prod_chi2_band,stats_prod_spectral,prod):
    '''
    Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param prod: a string, representing the name of the comparison product.
    :return:
    '''
    assert(np.shape(insitu) == np.shape(satell))

    notNansScans = ~(np.all(np.isnan(insitu),axis=1) | np.all(np.isnan(satell),axis=1))

    insitu = insitu[notNansScans,:]
    satell = satell[notNansScans,:]

    notNansBands = ~(np.any(np.isnan(insitu),axis=0) | np.any(np.isnan(satell),axis=0))

    insitu = insitu[:,notNansBands]
    satell = satell[:,notNansBands]
    prod_bands = prod_bands[notNansBands]

    statistics = pd.DataFrame()
    statistics.index.name = 'product_spectral'

    statistics.loc[prod,'N'] = insitu.shape[0]
    statistics['N'] = statistics['N'].astype(int)

    statistics.loc[prod,'Nbands'] = insitu.shape[1]
    statistics['Nbands'] = statistics['Nbands'].astype(int)

    # SAM: Spectral Angle Mapper
    scalarProd = np.sum(insitu * satell, axis=1)
    insitu_norm = np.linalg.norm(insitu, axis=1)
    satell_norm = np.linalg.norm(satell, axis=1)
    statistics.loc[prod,'SAM'] = np.mean(180/np.pi*np.arccos(scalarProd/(insitu_norm * satell_norm)))

    # chi2
    try:
        prod_chi2_band_index = np.where(prod_bands == prod_chi2_band)[0][0]
    except:
        print('%s not valid to estimate chi_2' % prod_chi2_band)
    else:
        insitu_Y = (insitu.T/insitu[:,prod_chi2_band_index]).T
        satell_Y = (satell.T/satell[:,prod_chi2_band_index]).T
        statistics.loc[prod,'chi2'] = np.mean(np.sum((insitu_Y-satell_Y)**2/insitu_Y,axis=1))

    statistics[statistics.columns.difference(stats_prod_spectral)] = np.nan
    return statistics

def reshuffleDatasetVariables(DB):
    # TODO
    variables = sorted(list(DB.coords)) + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and not (v[0].isnumeric())]) + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and (v[0].isnumeric())])
    DB = DB[variables]
    return DB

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
    Retrieves Sun-Earth distance corresponding to the input time stamp in UTC.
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
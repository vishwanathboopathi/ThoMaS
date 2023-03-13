#!/usr/bin/env python
# coding: utf-8
# %%
import os
import pandas as pd
import numpy as np
import argparse
import xarray as xr
import datetime
import workflow_common as wfc

import operator

import BRDF
'''
Extraction Data Base (EDB) file creation from minifiles

Purpose of this script: create EDBs from minifiles (created from SatData - Product Dissemination Unit - by SatData2minifile).

Currently operational for the following combinations of:

platform/sensors-processor-level:

S3x/OLCI-IPF-L1 [x=A,B,C,D]
S3x/OLCI-IPF-L2 [x=A,B,C,D]
Aqua/MODIS-SeaDAS-L2
x/VIIRS-SeaDAS-L2 [x=Suomi-NPP,NOAA20]

author: Juan Ignacio Gossn (EUMETSAT)
'''

# Dictionary with operators to be used
ops = {'+' : operator.add,
       '-' : operator.sub,
       '*' : operator.mul,
       '/' : operator.truediv,
       '>' : operator.gt,
       '>=': operator.ge,
       '=' : operator.eq,
       '<=': operator.le,
       '<' : operator.lt,
       '!=': operator.ne}


stats_main_0 = ['central', 'dispersion', 'percentual-dispersion'] # e.g. mean, standard deviation and CV.

# Statistics of the products in the macropixel, according to stages:
#   1) BFOR (Before Flag and Outlier Removal)
#   2) BOR (Before Outlier Removal)
#   3) final

stats_stages = ['final','BOR','BFOR']


# Check correctness of macropixel screening criterion
macropixelScreeningCheck = {}
macropixelScreeningCheck['flag-free-fraction'] = {'len': 3, 'format': 'prod:flag-free-fraction:<_X, with X belonging to [0,1]'}
macropixelScreeningCheck['otherSpectral']      = {'len': 4, 'format': 'prod:Y:band:OP_X, with Y the name of a statistic (e.g. mean, cv), "band" the nominal wavelength of the band in nm, OP a comparison operator (<,>,=,<=,>=,!=) and X a number'}
macropixelScreeningCheck['otherNonSpectral']        = {'len': 3, 'format': 'prod:Y:OP_X, with Y the name of a statistic (e.g. mean, cv), OP a comparison operator (<,>,=,<=,>=,!=) and X a number'}

########### AUXILIARY FUNCTIONS ###########

def replace_str_index(text,index,replacement):
    '''
    Purpose of this function: replace character in position 'index' of string 'text' by a string 'replacement'

    :param text: a string, to be modified by this function
    :param index: an integer
    :param replacement: a string to replace character placed at position 'index' in 'text'
    :return: modified string 'text'
    '''
    return '%s%s%s'%(text[:index],replacement,text[index+1:])

def prod_specs(EPS,prod,attribute,mandatory=False):
    '''
    Purpose of this function: Extract values of an 'attribute' of a product 'prod' detailed in the Extraction Protocol
    Specifications. These values will concatenate both the global and specific values of the specific attribute.

    e.g. in protocol SVC_VIS_PP, for IPF_L2_S3A_OLCI:

    global_flags-exclude: CLOUD, CLOUD_AMBIGUOUS, and others ...
    chl_flags-exclude: OC4ME_FAIL

    then
        prod_specs(EPS,'chl','flags-exclude') --> values = ['OC4ME_FAIL', 'CLOUD', 'CLOUD_AMBIGUOUS', ... ]

    NB: These values must be COMMA+SPACE separated in the Extraction Protocol File.

    :param EPS: a dictionary, 'Extraction Protocol Specifications', obtained from parsing extraction protocol file.
    :param prod: a string, the name of a product (e.g. 'rhow')
    :param attribute: an attribute of the product (e.g. 'bands')
    :param mandatory: bool (default is False), if True it means that this attribute must be specified in EPS,
        if not found an error will be raised.
    :return:
        values: a list, of extracted values.
    '''

    values = []

    if 'global_%s' % (attribute,) in EPS:
        values = wfc.splitS(EPS['global_%s' % (attribute,)])
    if '%s_%s' % (prod, attribute) in EPS:
        values += wfc.splitS(EPS['%s_%s' % (prod,attribute)])
    if not values and mandatory:
        raise ValueError('%s must be specified for %s' % (attribute, prod))

    return values

def EDBlist(setInfo, FS, options, EDB_protocol, EDB_winSize):
    '''
    Return a list of minifiles that will be used to perform the statistics, to be stored in the EDB netCDF.
    This list matches all the SatData over which extractions (minifiles) were successfully retrieved.
    The remaining SatData either yielded an error while producing the minifile or were detected as "out of scene"
    (extraction window out of scene or too close to the edge of the SatData).

    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main.
    :param EDB_protocol: a string, the identifier of the extraction protocol used (e.g. SVC_VIS_PP, defined in the dir: /path/to/EDB/code/protocols
    :param EDB_winSize: an integer, the size of the window that will be used to obtain the statistics (to be stored in the corresponding EDB file)
    :return:
    extractions_setID, a string containing the ID of the EDB
    extractions, a dictionary, containing the ID of each extraction belonging to the EDB identified with "extractions_setID" and the path to the
    corresponding minifile.
    '''
    path_to_minifilesLists = os.path.join(options['path_output'], 'minifilesLists')


    setID     = setInfo['SetID']
    platform  = setInfo['Platform']
    sensor    = setInfo['Sensor']
    level     = setInfo['Level']
    processor = setInfo['Processor']
    coll      = setInfo['Collection']
    res       = setInfo['Resolution']

    winStr = '%sx%s' % (str(EDB_winSize), str(EDB_winSize))

    extractions_setID = '_'.join(['EDB',platform,sensor,level,processor,coll,res,EDB_protocol,winStr,setID])

    minifilesList0 = os.path.join(path_to_minifilesLists, '_'.join(['minifilesList',platform,sensor,level,processor,coll,res,setID]))
    try:
        minifilesList = sorted([minifile.replace('\n','') for minifile in open(minifilesList0, 'r').readlines()])
        minifilesList.remove('')
    except:
        minifilesList = []

    if len(minifilesList) == 0:
        print('No minifiles available in %s' % minifilesList0)

    extractions = {}

    for minifile in minifilesList:
        minifile_name = os.path.basename(minifile)

        minifile_time = wfc.dateUTC(minifile_name,FS,product_stage='minifiles').replace(':','_').replace('-','_').replace(' ','_')

        minifile_latLonTag = minifile_name.split('_')[-2].split('.')[-1]

        extrID     = '_'.join([extractions_setID,minifile_time,minifile_latLonTag])
        extractions[extrID] = minifile

    return extractions_setID,extractions

def ApplyBRDF2EDB(EDB,satellite_BRDF,platform,sensor,options):
    '''
    Purpose: Adapt EDB format to apply BRDF correction function (see BRDF.ApplyBRDF)

    :param EDB: xarray dataset, extraction data base file
    :param options: dict, options
    :return:
    EDB, with updated Rrs, i.e. with BRDF factors applied
    + BRDF factors (e.g. BRDFfactors_S3A_OLCI defined over the same bands as Rrs_S3A_OLCI)
    '''

    I = {}

    try:
        I['sza'] = EDB['sza'].values
        I['oza'] = EDB['oza'].values
    except:
        raise ValueError('Both sza and oza (solar and observing zenith angles must be defined in EDB.')

    if 'raa' in EDB.variables:
        I['raa'] = EDB['raa'].values
    elif 'saa' in EDB.variables and 'oaa' in EDB.variables:
        I['saa'] = EDB['saa'].values
        I['oaa'] = EDB['oaa'].values
    else:
        raise ValueError('Either raa (relative azimuth angle) or both saa and oaa (solar and oberving azimuth angles) '
                         'must be defined in EDB for BRDF correction')

    if 'wind' in EDB.variables:
        if np.shape(EDB['wind']) != np.shape(EDB['sza']):
            if ('wind_vectors' in EDB['wind'].coords) and np.all(EDB['wind_vectors'].values == np.array([0,1])):
                I['wind'] = np.sqrt((EDB['wind'].sel({'wind_vectors':0})**2 + EDB['wind'].sel({'wind_vectors':1})**2).values)
            else:
                raise ValueError('EDB: Given wind variable has shape %s and not %s (like sza), then wind_vectors should '
                                 'be among wind coordinates (%s), and wind_vectors should be (0,1).'
                                 % (np.shape(EDB['wind']),
                                    np.shape(EDB['sza']),
                                    ', '.join(list(EDB['wind'].coords))))
        else:
            I['wind'] = EDB['wind'].values
    else:
        I['wind'] = 0*I['sza'] # Else assume wind = 0

    # AOT: Choose the NIR value in case aot is spectral, otherwise read aot from ECMWF, since if field aot is reported without
    # wavelength specification it's assumed to be given at 550 nm, however BRDF correction requires aot at 865 nm TODO TBD
    if ('aot' in EDB.variables) and ('aot_bands' in EDB.variables):
        NIRband = EDB['aot_bands'].values[np.argmin(np.abs(EDB['aot_bands'].values - 865))]
        NIRbandFlag = np.abs(NIRband - 865) < 10
    else:
        NIRbandFlag = False

    if NIRbandFlag:
        I['aot'] = EDB['aot'].sel({'aot_bands':NIRband}).values
    else:
        I['aot'] = 0.1*np.ones(np.shape(I['sza'])) # Use default value

    # Chlorophyll: If available, provide as initial input for the iterative Rrs-Chl process (in case Morel's BRDF is chosen)
    if 'chl' in EDB.variables:
        I['chl'] = EDB['chl'].values

    # Apply BRDF
    path_CODE_HOME = options['path_CODE_HOME']

    try:
        I['Rrs'] = EDB['Rrs'].values
    except:
        raise ValueError('Rrs should be defined in EDB!')

    I['wavelengths'] = EDB['Rrs_bands'].values

    pathADF = BRDF.getPathADF(platform, sensor, path_CODE_HOME)
    I, BRDFfactors = BRDF.ApplyBRDF(I,satellite_BRDF,pathADF)

    # Replace by BRDF-corrected Rrs
    EDB['Rrs'].loc[:] = I['Rrs']
    EDB['BRDFfactors'] = xr.DataArray(BRDFfactors,dims=EDB['Rrs'].dims,coords=EDB['Rrs'].coords)
    EDB['BRDFfactors'].attrs = {'units':'unitless','long_name':'BRDF factors applied over Rrs using %s BRDF approach' % satellite_BRDF}

    return EDB

def flagMatrices_combine(minifile, FS):
    '''
    Fuse two flag matrices if required
    :param minifile:
    :param FS:
    :return:
    '''

    flags_name = wfc.splitS(FS['flags_name'])
    for flag in flags_name:
        if flag not in minifile:
            raise ValueError('flag variable %s not found in minifile. Please check input in SatData_minifile_config' % flag)

    if len(flags_name)>1:
        if not (FS['flag_meanings'] == FS['flag_masks'] == 'standard'):
            raise ValueError('flagMatrices_combine only supported if flag_meanings and flag_masks follow the "standard" definition.')
        add_bit = 0
        new_flag = xr.DataArray(dims=('rows','columns'),coords={'rows':minifile.rows.values,'columns':minifile.columns.values}).astype('uint64')
        new_flag[:] = 0
        new_flag_masks = np.array([],dtype='uint64')
        new_flag_meanings = ''
        for flags_name_set in flags_name:
            flag_set = minifile[flags_name_set].values
            flag_set[np.isnan(flag_set)] = 0
            flag_set = flag_set.astype('uint64')
            flag_set_masks = minifile[flags_name_set].flag_masks
            flag_set_meanings = minifile[flags_name_set].flag_meanings

            new_flag_set = np.zeros(np.shape(flag_set)).astype('uint64')
            new_flag_masks = np.concatenate([new_flag_masks,2**(np.log2(flag_set_masks).astype('uint64') + add_bit)])
            new_flag_meanings = '%s %s' % (new_flag_meanings,flag_set_meanings)
            for bit0,flag in zip(flag_set_masks,flag_set_meanings.split(' ')):
                bit = int(np.log2(bit0))
                flagged, _ = wfc.flag_data(flag_set, [flag], flag_meanings=flag_set_meanings, flag_masks=flag_set_masks)
                new_flag_set+= (flagged*(2**(bit+add_bit))).astype('uint64')
            new_flag[:] += new_flag_set.astype('uint64')
            add_bit += int(np.log2(np.max(flag_set_masks))+1)
            if add_bit > 64:
                raise ValueError('This function supports fused "flag matrices" with bits upto 64 (9223372036854775808)')

        new_flag.attrs['flag_masks'] = new_flag_masks
        new_flag.attrs['flag_meanings'] = new_flag_meanings.strip()

        new_flag_name = ', '.join(flags_name)
        minifile[new_flag_name] = new_flag

    return minifile
########### MAIN FUNCTION ###########

def minifile2EDB_main(options):
    '''
    Purpose of this function: Generates EDB (Extraction Data Base) files.
    These are netCDF files containing the statistics obtained from the extractions of a set of minifiles
    (specified in 'satellite_datasets' in config file). An EDB file is obtained per:
        i)   Each extraction set (each entry in the satellite_datasets file specified in the config file)
        ii)  Each extraction protocol (of the corresponding product level, either L1 or L2), specified in config file
        iii) Each window size specified in config file (not minifile window size!).

    All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.

    An example:

    Global attributes

    EDB_protocol: SVC_VIS_PP
    EDB_winSize: 3
    products_level: L2
    products_spectral: rhow, aot
    products_nonSpectral: chl
    products_ancillary: lat, lon, sza, oza, flags
    rhow_bands: 400, 412, 443, 490, 510, 560, 620, 665, 674, 681, 709, 754, 779, 865, 885, 1016
    aot_bands: 865
    global_flags-exclude: nonOp_sza_>_70, nonOp_oza_>_56, CLOUD, CLOUD_AMBIGUOUS, CLOUD_MARGIN, INVALID, COSMETIC, SATURATED, SUSPECT, HISOLZEN, MEGLINT, HIGHGLINT, SNOW_ICE, WHITECAPS, ANNOT_ABSO_D, ANNOT_MIXR1, ANNOT_TAU06
    chl_flags-exclude: OC4ME_FAIL
    global_outliers: above_mean_1.5_std, below_mean_1.5_std
    global_stats: mean, median, std, iqr, cv, qcd, N, N_flagged, N_outliers
    global_stats_central: median
    global_stats_dispersion: std
    global_stats_percentual-dispersion: cv
    macropixel-screening: rhow:flag-free-fraction:<_1, rhow:cv:412:>_15, rhow:cv:443:>_15, rhow:cv:490:>_15, rhow:cv:510:>_15, rhow:cv:560:>_15, chl:median:>_0.2, aot:median:865:>_0.15
    rhow_central: median
    rhow_dispersion: std
    rhow_percentual-dispersion: cv
    aot_central: median
    aot_dispersion: std
    aot_percentual-dispersion: cv
    chl_central: median
    chl_dispersion: std
    chl_percentual-dispersion: cv

    Dimensions

    dimensions(sizes): extractions(116), ancillary_set(7), rows(3), columns(3), rhow_bands(16), stats_stages(3), aot_bands(1)

    Variables

    variables(dimensions): <class 'str'> extractions(extractions), <class 'str'> ancillary_set(ancillary_set), float64 ancillary_info(extractions, ancillary_set), <class 'str'> acquisition_time(extractions), uint32 flags_macropixel(extractions), int64 rows(rows), int64 columns(columns), <class 'str'> rhow_bands(rhow_bands), float64 rhow(extractions, rows, columns, rhow_bands), <class 'str'> stats_stages(stats_stages), float64 rhow_mean(extractions, stats_stages, rhow_bands), float64 rhow_median(extractions, stats_stages, rhow_bands), float64 rhow_std(extractions, stats_stages, rhow_bands), float64 rhow_iqr(extractions, stats_stages, rhow_bands), float64 rhow_cv(extractions, stats_stages, rhow_bands), float64 rhow_qcd(extractions, stats_stages, rhow_bands), float64 rhow_N(extractions, stats_stages, rhow_bands), float64 rhow_N_flagged(extractions, stats_stages, rhow_bands), uint32 rhow_N_outliers(extractions, stats_stages, rhow_bands), uint32 rhow_flags(extractions, rows, columns), uint32 rhow_outliers(extractions, rows, columns, rhow_bands), <class 'str'> aot_bands(aot_bands), float64 aot(extractions, rows, columns, aot_bands), float64 aot_mean(extractions, stats_stages, aot_bands), float64 aot_median(extractions, stats_stages, aot_bands), float64 aot_std(extractions, stats_stages, aot_bands), float64 aot_iqr(extractions, stats_stages, aot_bands), float64 aot_cv(extractions, stats_stages, aot_bands), float64 aot_qcd(extractions, stats_stages, aot_bands), float64 aot_N(extractions, stats_stages, aot_bands), float64 aot_N_flagged(extractions, stats_stages, aot_bands), uint32 aot_N_outliers(extractions, stats_stages, aot_bands), uint32 aot_flags(extractions, rows, columns), uint32 aot_outliers(extractions, rows, columns, aot_bands), float64 chl(extractions, rows, columns), float64 chl_mean(extractions, stats_stages), float64 chl_median(extractions, stats_stages), float64 chl_std(extractions, stats_stages), float64 chl_iqr(extractions, stats_stages), float64 chl_cv(extractions, stats_stages), float64 chl_qcd(extractions, stats_stages), float64 chl_N(extractions, stats_stages), float64 chl_N_flagged(extractions, stats_stages), uint32 chl_N_outliers(extractions, stats_stages), uint32 chl_flags(extractions, rows, columns), uint32 chl_outliers(extractions, rows, columns), float64 lat(extractions, rows, columns), float64 lon(extractions, rows, columns), float64 sza(extractions, rows, columns), float64 oza(extractions, rows, columns), uint32 flags(extractions, rows, columns)

    EDB file naming convention:

        EDB_(Satellite)Platform_(Satellite)Sensor_Level_Processor_Collection_Resolution_ExtractionProtocol_WinSizexWinSize_SiteID.nc

        e.g.
        EDB_S3A_OLCI_L2_IPF_OL_L2M.003.01_RR_SVC_VIS_PP_3x3_Perth.nc



    :param options: dictionary, resulting from the parsing of the options specified in the config file.
    :return: (nothing)
    '''

    wfc.checkrequiredFields(options,requiredFields=['path_CODE_HOME','path_output','EDB_winSizes'],
                            message="if running step 'EDB' then %s should be specified in config_file.ini.")

    path_CODE_HOME = options['path_CODE_HOME']

    path_satellite_datasets = os.path.join(options['path_output'],'satellite_datasets.csv')
    satellite_datasets = pd.read_csv(path_satellite_datasets,header=0, dtype=str).fillna('NA').apply(lambda x: x.str.strip())
    EDB_winSizes = [int(w) for w in wfc.splitS(options['EDB_winSizes'])]

    # Loop over the different satellite_datasets (entries or rows of the satellite_datasets file).
    for _,setInfo in satellite_datasets.iterrows():

        FS = wfc.fileStruct(setInfo,options)

        spectral    = wfc.splitS(FS['products_spectral'])
        nonSpectral = wfc.splitS(FS['products_nonSpectral'])
        ancillary   = wfc.splitS(FS['products_ancillary'])

        products = spectral + nonSpectral + ancillary

        platform  = setInfo['Platform']
        sensor    = setInfo['Sensor']
        level     = setInfo['Level']
        processor = setInfo['Processor']

        wfc.checkrequiredFields(options, requiredFields=['EDB_protocols_%s' % level],
                                message="if running step 'EDB' for level " + level + " products, then %s should be "
                                                                                     "specified in config_file.ini.")

        EDB_protocols = wfc.splitS(options['EDB_protocols_%s' % level])

        EDB_coordinates = {}
        EDB_coordinates['stats_stages'] = stats_stages

        # Loop over the extraction protocols specified in config file (associated to the correpsonding product level
        # defined for the current set, setInfo['Level'])
        for EDB_protocol in EDB_protocols:
            # Extraction Protocol Specifications (EPS)
            EPS_file = os.path.join(path_CODE_HOME, 'protocols', '%s_%s_%s_%s' % (processor,level,platform,sensor), EDB_protocol)
            EPS = wfc.config2options(EPS_file)

            # EDB_coordinates: The coordinates (dimensions + values taken) of the EDB file. This includes
            # extractions: length = # of extractions of the set
            # ancillary_set, containing lat,lon and values of ancillary products at the centroid pixel.
            # rows: length = window size
            # columns: length = window size
            # prod_bands: length = # of bands for the product (specified in the extraction protocol file, see CODE_HOME/protocols)
            # stats_stages: length = 3 = BFOR(Before Flag and Outlier Removal) + BOR(Before Outlier Removal) + final

            # Macropixel screening criteria
            macro_cond = wfc.splitS(EPS['macropixel-screening'])

            # stats_main: specifying which statistic is selected as the
            # i)   central               value (typically the mean                     of the valid pixels),
            # ii)  dipsersion            value (typically the standard deviation       of the valid pixels), and
            # iii) porcentual dispersion value (typically the coefficient of variation of the valid pixels)
            # ... of a certain product (e.g. rhow)
            stats_main = {}

            for prod in spectral + nonSpectral:
                # bands
                if prod in spectral:
                    bands = [float(b) for b in prod_specs(FS, prod, 'bands', mandatory=True)]
                    EDB_coordinates['%s_bands' % prod] = bands

                stats_prod = prod_specs(EPS, prod, 'stats', mandatory=True)

                for stat in stats_main_0:
                    stat_val = prod_specs(EPS, prod, 'stats_%s' % stat, mandatory=True)

                    # Must be length 1
                    try:
                        assert(len(stat_val) == 1)
                    except:
                        raise ValueError('%s should be a single statistic specified in %s' % (stat_val,EPS_file))

                    # Must belong to the stats
                    try:
                        assert(stat_val[0] in stats_prod)
                    except:
                        raise ValueError('%s should be either in global_stats or in %s_stats in %s' % (prod,EPS_file))


                    stats_main['%s_%s' % (prod, stat)]  = stat_val[0]

            # Loop over EDB_winSizes specified in config file (an EDB per set, extraction protocol and EDB_winSize will be produced)
            for EDB_winSize in EDB_winSizes:
                # Find all the minifiles associated to this set
                extractions_setID, extractions = EDBlist(setInfo, FS, options, EDB_protocol, EDB_winSize)

                path_EDB = os.path.join(options['path_output'],'EDB')
                if not os.path.exists(path_EDB):
                    os.makedirs(path_EDB)
                pathEDB = os.path.join(path_EDB, extractions_setID + '.nc')
                print('creating EDB: %s' % extractions_setID)

                # If EDB exists, skip the process
                if os.path.exists(pathEDB):
                    print('File already exists!')
                    continue

                # Add global attributes to EDB

                EDB_coordinates['rows']        = list(range(EDB_winSize))
                EDB_coordinates['columns']     = list(range(EDB_winSize))
                EDB_coordinates['extractions'] = list(extractions.keys())

                EDB = xr.Dataset()

                EDB.attrs['description'] = 'Extraction database file (EDB) for set %s, satellite platform %s, satellite ' \
                                           'sensor %s, product level %s, processor %s, collection %s, resolution %s, ' \
                                           'extraction protocol %s and window size %s' % \
                                           (setInfo['SetID'],setInfo['Platform'],setInfo['Sensor'],
                                            setInfo['Level'],setInfo['Processor'],setInfo['Collection'],
                                            setInfo['Resolution'],EDB_protocol, EDB_winSize)

                EDB.attrs = wfc.DB_general_attributes(EDB.attrs)

                EDB.attrs['EDB_protocol'] = EDB_protocol
                EDB.attrs['EDB_winSize' ] = EDB_winSize

                EDB.attrs['products_spectral']    = ', '.join(spectral)
                EDB.attrs['products_nonSpectral'] = ', '.join(nonSpectral)
                EDB.attrs['products_ancillary']   = ', '.join(ancillary)

                # Protocol specifications as global attributes
                for key,val in EPS.items():
                    EDB.attrs[key] = val
                for key,val in stats_main.items():
                    EDB.attrs[key] = val

                # Add set Info as global attributes
                for key,val in setInfo.items():
                    EDB.attrs[key.replace('/','_').replace(' ','_')] = val

                # Defining data array dimensions to be stored in EDB
                data_arrays_dims = {'acquisition_time' : ['extractions'],
                                    'flags_macropixel' : ['extractions'],
                                    'query_lat' : ['extractions'],
                                    'query_lon' : ['extractions'],
                                    'SatData_name': ['extractions']}

                for prod in products:
                    if prod + '_special-dimensions' in FS:
                        prod_dims = wfc.splitS(FS['%s_special-dimensions' % prod])
                        data_arrays_dims[prod] = ['extractions'] + prod_dims
                        # Add coordinates of special dimension
                        for dim in prod_dims:
                            if dim not in EDB_coordinates:
                                EDB_coordinates[dim] = list(range(int(FS['special-dimensions_'+ dim])))
                    else:
                        data_arrays_dims[prod] = ['extractions', 'rows', 'columns']
                    if prod in spectral + nonSpectral:
                        stats_prod = prod_specs(EPS, prod, 'stats', mandatory=False)
                        for stat in stats_prod:
                            data_arrays_dims['%s_%s' % (prod,stat)] = ['extractions', 'stats_stages']
                        data_arrays_dims['%s_flags'    % prod] = ['extractions', 'rows', 'columns']
                        data_arrays_dims['%s_outliers' % prod] = ['extractions', 'rows', 'columns']
                        if prod in spectral:
                            data_arrays_dims[prod].append('%s_bands' % prod)
                            data_arrays_dims['%s_outliers' % prod].append('%s_bands' % prod)
                            for stat in stats_prod:
                                data_arrays_dims['%s_%s' % (prod, stat)].append('%s_bands' % prod)
                    elif (prod in ancillary) and (prod + '_special-dimensions' not in FS):
                        data_arrays_dims['centroid_%s' % prod] = ['extractions']

                # Initialize the data arrays in EDB according to the dimensions specified above
                for da,dims in data_arrays_dims.items():
                    da_coords = {dim:EDB_coordinates[dim] for dim in dims}
                    da_coords_lengths = tuple([len(val) for key,val in da_coords.items()])
                    da_vals = np.empty(da_coords_lengths); da_vals[:] = 0

                    EDB[da] = xr.DataArray(da_vals,dims=dims,coords=da_coords)
                    if da in ['acquisition_time','SatData_name']:
                        EDB[da] = EDB[da].astype(str)

                ### FILL EDB RAW PRODUCTS FROM MINIFILES (before flags, outliers, statistics, macropixel screening)
                flag_attrs = False
                for extrID,imgPath in extractions.items():

                    latIS, lonIS, _ = wfc.minifileSuffix2latLonWinSize(imgPath)
                    SatData_name = '.'.join(os.path.basename(imgPath).split('.')[:-2])
                    # minifile in its original size
                    minifile0 = xr.open_dataset(imgPath, engine='netcdf4') # pre-sliced minifile
                    # Minifile metadata (xarray does not support groups in netcfd4)
                    # minifile0_metadata = xr.open_dataset(imgPath, group='/Source', engine='netcdf4')

                    # Slice minifile0 according to EDB_winSize
                    # some checks
                    if len(minifile0.rows) != len(minifile0.columns):
                        ValueError('Minifile rows and columns should be the same size!')
                    elif len(minifile0.rows)<EDB_winSize:
                        ValueError('Minifile window size is smaller than %i!' % EDB_winSize)

                    winSizeMF = len(minifile0.rows)

                    win = slice(winSizeMF//2-EDB_winSize//2,winSizeMF//2+EDB_winSize//2+1)

                    # Minifile sliced to the required window size
                    minifile = minifile0.sel(rows=win,columns=win)

                    # Fill EDB with data...
                    # 0) Ancillary info
                    # 0.1) Acquisition time
                    EDB['acquisition_time'].loc[{'extractions': extrID}] = wfc.dateUTC(os.path.basename(imgPath), FS, product_stage='minifiles').replace(' ','T')
                    # 0.2) lat, lon of station, i.e. as reported in the minifile suffix
                    EDB['query_lat'].loc[{'extractions': extrID}] = latIS
                    EDB['query_lon'].loc[{'extractions': extrID}] = lonIS
                    EDB['SatData_name'].loc[{'extractions': extrID}] = SatData_name

                    EDB['query_lat'].attrs['units'] = 'degrees'
                    EDB['query_lon'].attrs['units'] = 'degrees'
                    EDB['SatData_name'].attrs['units'] = 'none'

                    EDB['query_lat'].attrs['standard-name'] = 'Queried latitude  (e.g. of insitu measurement).'
                    EDB['query_lon'].attrs['standard-name'] = 'Queried longitude (e.g. of insitu measurement).'
                    EDB['SatData_name'].attrs['standard-name'] = 'SatData name'

                    minifile = flagMatrices_combine(minifile, FS)
                    # 0.3) values of all ancillary products at the centroid of the macropixel
                    for prod in ancillary:
                        if prod + '_special-dimensions' not in FS:
                            centroid_value = minifile[FS['%s_name' % (prod)]].values[EDB_winSize//2,EDB_winSize//2]
                            EDB['centroid_%s' % prod].loc[{'extractions': extrID}] = centroid_value
                            EDB['centroid_%s' % prod].attrs['units'        ] = FS['%s_units'         % prod]
                            EDB['centroid_%s' % prod].attrs['standard-name'] = FS['%s_standard-name' % prod] + ' (at centroid of extraction window).'

                    # 1) Add products in raw as they are in the minifiles (eventually apply correponding gain, offset and scale transformation).
                    for prod in products:
                        if prod in spectral:
                            # bands
                            bands = [float(band) for band in prod_specs(FS, prod, 'bands', mandatory=False)]
                            for band in bands:
                                EDB[prod].loc[{'extractions': extrID,'%s_bands' % prod: band}] = minifile[FS['%s_%s_name' % (prod,band)]].values
                        else:
                            EDB[prod].loc[{'extractions': extrID}] = minifile[FS['%s_name' % (prod)]].values

                    # 2) Fill EDB 'flags' data array with flags following the minifile's original flag convention
                    flags = minifile[FS['flags_name']]

                    if not flag_attrs:
                        flag_meanings = minifile[FS['flags_name']].flag_meanings
                        flag_masks    = minifile[FS['flags_name']].flag_masks
                        EDB['flags'].attrs['flag_meanings'] = flag_meanings
                        EDB['flags'].attrs['flag_masks'   ] = flag_masks

                    for prod in spectral + nonSpectral:
                        flags_prod = prod_specs(EPS, prod, 'flags-exclude', mandatory=False)
                        if not flag_attrs:
                            EDB['%s_flags' % prod].attrs['flag_meanings'] = ''
                            EDB['%s_flags' % prod].attrs['flag_masks'   ] = []

                        for bit,flag in enumerate(flags_prod):
                            if flag.startswith('nonOp'):
                                flagCond0     = flag.split('_')
                                flagCondProd0 = flagCond0[1] # the product over which the condition is expressed (e.g. 'sza' for sza>70)
                                flagCondComp  = ops[flagCond0[2]]
                                flagThresh    = float(flagCond0[3])
                                assert(flagCondProd0 in spectral + nonSpectral + ancillary)
                                if flagCondProd0 in nonSpectral + ancillary:
                                    flagCondProd = EDB[flagCondProd0].sel({'extractions': extrID}).values
                                    flagged      = flagCondComp(flagCondProd,flagThresh)
                                else:
                                    raise ValueError('Flag condition with spectral product (%s) still not implemented' % flagCondProd0)
                            else:
                                flagged,_ = wfc.flag_data(flags,[flag],flag_meanings=flag_meanings,flag_masks=flag_masks)
                            if not flag_attrs:
                                EDB['%s_flags' % prod].attrs['flag_meanings'] += ' %s' % flag
                                EDB['%s_flags' % prod].attrs['flag_masks'   ] += [2**bit]
                            EDB['%s_flags' % prod].loc[{'extractions': extrID}] += (2**bit)*flagged
                        if not flag_attrs:
                            # Supress first space from flag meanings
                            EDB['%s_flags' % prod].attrs['flag_meanings'] = EDB['%s_flags' % prod].attrs['flag_meanings'][1:]
                        flag_attrs = False

                # Apply scale/gain/offset transformation over raw products (NB: SCALE is applied first! Check/change if necessary)
                for prod in products:
                    if '%s_scale' % prod in FS:
                        if FS['%s_scale' % prod] == 'log-10':
                            EDB[prod] = 10 ** EDB[prod]
                        else:
                            raise ValueError('Scale transformation %s still not implemented' % FS['%s_scale' % prod])
                    if '%s_gain' % prod in FS:
                        if FS['%s_gain' % prod].isdigit():
                            gain = float(FS['%s_gain' % prod])
                        elif FS['%s_gain' % prod] == 'pi':
                            gain = np.pi
                        elif FS['%s_gain' % prod] == '1/pi':
                            gain = 1/np.pi
                        else:
                            raise ValueError('Check gain for %s: %s' % (prod, FS['%s_gain' % prod]))
                        EDB[prod] = gain * EDB[prod]
                    if '%s_offset' % prod in FS:
                        if FS['%s_offset' % prod].isdigit():
                            offset = float(FS['%s_gain' % prod])
                        else:
                            raise ValueError('Check offset for %s: %s' % (prod, FS['%s_offset' % prod]))
                        EDB[prod] = EDB[prod] + offset

                # Add definition and units of products as attributes
                for prod in products:
                    try:
                        EDB[prod].attrs['units'        ] = FS['%s_units'         % prod]
                        EDB[prod].attrs['standard-name'] = FS['%s_standard-name' % prod]
                    except:
                        raise ValueError('Standard name and/or units not defined for %s in config file (in %s/SatData_minifile_config)!' % (prod,options['path_CODE_HOME']))

                ############## BRDF ##############
                # If BRDF_option not specified in header of SeaBASS file, assume non-BRDF correction was applied
                if 'SatData_BRDF' not in FS:
                    raise KeyError('SatData_BRDF should be specified in FS for processor %s, platform %s, sensor %s, level %s' %
                                     (processor, platform, sensor, level))

                if 'satellite_BRDF' not in options:
                    satellite_BRDF = FS['SatData_BRDF']
                elif level=='L1':
                    satellite_BRDF = 'noBRDF'
                else:
                    satellite_BRDF = options['satellite_BRDF']
                EDB.attrs['BRDF'] = satellite_BRDF

                # If a BRDF correction is desired (config_file), check whether it's already applied (sat file structure, FS) or not.
                # If already applied, skip. If another BRDF scheme other than the desired one already applied, ERROR!
                if satellite_BRDF != FS['SatData_BRDF']:
                    if FS['SatData_BRDF'] != 'noBRDF':
                        raise ValueError('Desired BRDF scheme (%s) can only be applied over non-BRDF corrected data, '
                                         '%s correction applied instead (file structure FS should contain SatData_BRDF=noBRDF instead of'
                                         ' %s)' % (satellite_BRDF, FS['SatData_BRDF'],FS['SatData_BRDF']))
                    elif level=='L1':
                        # BRDF correction is not applicable to L1 data, skipping.
                        pass
                    else:
                        EDB = ApplyBRDF2EDB(EDB, satellite_BRDF, platform, sensor, options)
                elif satellite_BRDF == FS['SatData_BRDF'] == 'noBRDF':
                    # BRDF not required
                    pass
                else:
                    # BRDF correction already applied to SatData according to SatData structure file.'
                    pass
                ##################### END BRDF #####################


                # OUTLIERS AND STATS
                flag_attrs = False
                for extrID, imgPath in extractions.items():

                    # 3) Stats and outliers

                    # extraction_slices: Slice by particular extraction and, if product is spectral, by band.
                    extraction_slices = {}

                    spectral    = wfc.splitS(FS['products_spectral'])
                    nonSpectral = wfc.splitS(FS['products_nonSpectral'])
                    for prod in spectral:
                        bands = [float(band) for band in prod_specs(FS, prod, 'bands', mandatory=False)]
                        for band in bands:
                            extraction_slices['%s_%s' % (prod, band)] = {'extractions': extrID, '%s_bands' % prod: band}
                    for prod in nonSpectral:
                        extraction_slices[prod] = {'extractions': extrID}

                    for prod_band,extraction_slice in extraction_slices.items():

                        prod = prod_band.split('_')[0]

                        data = EDB[prod].sel(extraction_slice).values
                        mask = EDB['%s_flags' % prod].sel({'extractions': extrID}).values > 0
                        stats_set   = prod_specs(EPS, prod, 'stats'   , mandatory=False)
                        outlierCond = prod_specs(EPS, prod, 'outliers', mandatory=False)

                        try:
                            band = prod_band.split('_')[1]
                        except:
                            band = None

                        for stage in stats_stages:
                            if stage == 'BFOR':
                                maskInp     = False
                                outlierInp  = None
                            if stage == 'BOR':
                                maskInp     = mask
                                outlierInp  = None
                            if stage == 'final':
                                maskInp     = mask
                                outlierInp  = outlierCond

                            stats_data,_ = wfc.statsArray(data,
                                                       mask=maskInp,
                                                       stats_set=stats_set,
                                                       outliercond=outlierInp,
                                                       ignore_nan=True)
                            if stage == 'final':
                                EDB['%s_outliers' % prod].loc[extraction_slice] = _
                            for stat in stats_set:
                                statSlice = {}
                                statSlice.update(extraction_slice)
                                statSlice.update({'stats_stages': stage})
                                if prod in spectral:
                                    statSlice.update({'%s_bands' % prod: band})
                                EDB['%s_%s' % (prod,stat)].loc[statSlice] = stats_data[stat]
                                units = wfc.statsUnits(stat)
                                if units == 'keep':
                                    units = EDB[prod].attrs['units']
                                EDB['%s_%s' % (prod, stat)].attrs['units'] = units
                                EDB['%s_%s' % (prod, stat)].attrs['standard-name'] = '%s of %s' % (stat,EDB[prod].attrs['standard-name'])
                    # 4) Macropixel flagging
                    if not flag_attrs:
                        EDB['flags_macropixel'].attrs['flag_meanings'] = ''
                        EDB['flags_macropixel'].attrs['flag_masks'] = []

                    for bit,flag in enumerate(macro_cond):
                        cond0 = flag.split(':')
                        prod  = cond0[0]

                        # Simple check of correctness of condition
                        if 'flag-free-fraction' in flag:
                            type = 'flag-free-fraction'
                        elif prod in spectral:
                            type = 'otherSpectral'
                        else:
                            type = 'otherNonSpectral'
                        cond0Len = macropixelScreeningCheck[type]['len']
                        flagFormat = macropixelScreeningCheck[type]['format']

                        try:
                            assert(len(cond0) == cond0Len)
                        except:
                            raise ValueError('Check macropixel-screeing criterion %s in %s.\nIt should have the format %s:' % (flag,EPS_file,flagFormat))

                        stat  = cond0[1]
                        if stat == 'flag-free-fraction':
                            flags = EDB['%s_flags' % prod].sel({'extractions': extrID}).values
                            flagIndex = np.sum(flags == 0)/np.size(flags)
                        else:
                            stat = cond0[1]
                            statSlice = {'extractions': extrID, 'stats_stages': 'final'}
                            if prod in spectral:
                                band = cond0[2]
                                try:
                                    assert(float(band)>0)
                                except:
                                    raise ValueError('%s should be an positive number. Check macropixel-screeing criterion %s in %s' % (band,flag,EPS_file))

                                statSlice.update({'%s_bands' % prod: band})
                            flagIndex = EDB['%s_%s' % (prod,stat)].sel(statSlice).values[()]

                        flagOP = cond0[-1].split('_')[0]
                        try:
                            assert(flagOP in ops)
                        except:
                            raise ValueError('%s should be a comparison operator (<, >, =, etc.).'
                                          ' Check macropixel-screeing criterion %s in %s' % (flagOP, flag, EPS_file))

                        flagThresh = cond0[-1].split('_')[1]
                        try:
                            flagThresh = float(flagThresh)
                        except:
                            raise ValueError('%s should be a float. Check macropixel-screeing criterion %s in %s' % (flagThresh, flag, EPS_file))

                        flagged = ops[flagOP](flagIndex,flagThresh) or np.isnan(flagIndex)
                        if not flag_attrs:
                            EDB['flags_macropixel'].attrs['flag_meanings'] += ' %s' % flag
                            EDB['flags_macropixel'].attrs['flag_masks'] += [2 ** bit]
                        EDB['flags_macropixel'].loc[{'extractions': extrID}] += (2 ** bit) * flagged
                    # Supress first space from flag meanings string
                    if not flag_attrs:
                        EDB['flags_macropixel'].attrs['flag_meanings'] = EDB['flags_macropixel'].attrs['flag_meanings'][1:]
                        flag_attrs = True

                # 5) Set flags and outliers as uint64
                for da in EDB.keys():
                    if ('flags' in da) or ('outliers' in da):
                        EDB[da] = EDB[da].astype('uint64')

                # Store EDB in netcdf4

                EDB.to_netcdf(path=pathEDB,mode='w',engine='netcdf4')

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    # Config file must contain
    [global]
    path_CODE_HOME: path to EDB workflow code

    [satellite]
    satellite_datasets: /full/path/to/satellite_datasets.csv containing specifications on the sets of interest
    (SetID,Lat,Lon,Platform,Sensor,Level,Processor,Collection,Resolution,path_to_SatData,path_to_minifiles,path_to_EDB,path_to_timeRanges)

    [minifiles]
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    [EDB]
    EDB_protocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_protocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_winSizes:     a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)

    NB: could contain other additional fields, but not mandatory at this stage
    '''

    parser = argparse.ArgumentParser(description="Create EDB files, containing information on extractions.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/path/to/config_file.ini'

    options = wfc.config2options(config_file.config_file)

    minifile2EDB_main(options)

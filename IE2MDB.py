import xarray as xr
import argparse
import numpy as np
import pandas as pd
import datetime
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.rc('xtick', labelsize=20)
matplotlib.rc('ytick', labelsize=20)
from collections import OrderedDict

import workflow_common as wfc
import buildSatelliteDatasets

'''
Create MDB files and MDB plots

Authors: Juan Ignacio Gossn (EUMETSAT), Eleni Kalogeraki (EUMETSAT)
'''

def get_unitsString(prod):
    '''
    Get units string, in the form ' [units]', e.g. 'Rrs [sr-1]'.
    If no units, returns empty string.
    '''
    unitsString = ''
    try:
        units = prod.units
        if units != 'none':
            unitsString = ' [%s]' % units
    except:
        pass
    return unitsString

def MDBplotRange(prod, options, prod_values, prod_values_unc, logscale=False):
    '''
    Determine axis range.
    If specified in options (e.g. MDB_plots_Rrs_range: 0, 0.1) then axis will span [0; 0.1]
    else axis will span [min-D; max+D], where D = 0.1*(max-min)
    :param prod: a string, the name of the product
    :param options: dictionary, containing the info of the config file.
    :param prod_values: a numpy array, the values
    :param prod_values_unc: a numpy array, the uncertainty values
    :param logscale: a Boolean, indicating whether log-scale should be used (True) or not (False). default=False.
    :return:
    plotRangeMin, a float, the minimum of the axis (or np.nan)
    plotRangeMax, a float, the maximum of the axis (or np.nan)
    '''

    xRange = options.get('MDB_plots_%s_range' % prod)
    if xRange is not None:
        try:
            plotRangeMin, plotRangeMax = [float(x) for x in wfc.splitS(xRange)]
            assert (plotRangeMin < plotRangeMax)
        except:
            raise ValueError('MDB_plots_%s_range in config_file.ini should be an ascending pair of numbers,'
                             ' separated by COMMA+SPACE, e.g. "0, 0.1", "%s" provided instead' % (prod, xRange))
    else:

        prod_values_unc[np.isnan(prod_values_unc)] = 0

        plotRangeMin = np.nanmin(prod_values-prod_values_unc)
        plotRangeMax = np.nanmax(prod_values+prod_values_unc)

        if np.isnan(plotRangeMin) or np.isnan(plotRangeMax):
            pass
        elif not logscale:
            # Stretch the range linearly by +/- 10%
            plotRangeMin = plotRangeMin - 0.05 * (plotRangeMax - plotRangeMin)
            plotRangeMax = plotRangeMax + 0.05 * (plotRangeMax - plotRangeMin)
        else:
            # Avoid negatives when plotting log-scale
            plotRangeMin = np.max([plotRangeMin,10**-4])
            plotRangeMax = np.max([plotRangeMax,10**-3]) # Give it a minimum range...
            # Stretch the range logarithmically
            plotRangeMin = plotRangeMin / (10 ** (0.05 * np.log10(plotRangeMax / plotRangeMin)))
            plotRangeMax = plotRangeMax * (10 ** (0.05 * np.log10(plotRangeMax / plotRangeMin)))


    return plotRangeMin,plotRangeMax

def wave2rgb(wave):
    '''
    Transform wavelength (nm) to RGB.
    This is an adaptation to python of Earl F. Glynn's wave2RGB algo.

    :param wave: a float, wavelength (in nm)
    :return:
    :R, G, B values
    '''
    gamma = 0.8
    intensity_max = 1

    if wave < 380:
        red, green, blue = 0, 0, 0
    elif wave < 440:
        red = -(wave - 440) / (440 - 380)
        green, blue = 0, 1
    elif wave < 490:
        red = 0
        green = (wave - 440) / (490 - 440)
        blue = 1
    elif wave < 510:
        red, green = 0, 1
        blue = -(wave - 510) / (510 - 490)
    elif wave < 580:
        red = (wave - 510) / (580 - 510)
        green, blue = 1, 0
    elif wave < 645:
        red = 1
        green = -(wave - 645) / (645 - 580)
        blue = 0
    elif wave <= 780:
        red, green, blue = 1, 0, 0
    else:
        red, green, blue = 0, 0, 0

    # let the intensity fall of near the vision limits
    if wave < 380:
        factor = 0
    elif wave < 420:
        factor = 0.3 + 0.7 * (wave - 380) / (420 - 380)
    elif wave < 700:
        factor = 1
    elif wave <= 780:
        factor = 0.3 + 0.7 * (780 - wave) / (780 - 700)
    else:
        factor = 0

    def f(c):
        if c == 0:
            return 0
        else:
            return intensity_max * pow(c * factor, gamma)

    return f(red), f(green), f(blue)

def MDB_decompose_by_camera(MDB):
    '''
    Decompose the matchup set in MDB according to the camera that contains the macropixel.
    Sentinel-3 images are acquired by 5 different cameras. It has been observed that atmospheric corrections may be
    sensitive to the camera number.
    (Only supported for Sentinel-3)

    This function will add the variable 'satellite_camera' to MDB:
    - CAM_1, CAM_2, CAM_3, CAM_4, CAM_5
    Please see commented section if willing to additionally distinguish macropixels falling in between cameras
    - e.g. CAM_1.5 would mean a macropixel fell between CAM_1 and CAM_2
    - Otherwise, the camera number is assigned according to the left part of the macropixel

    This function will also compute the statistics of each of the subsets and assign them the "CAM_#" tag
    - e.g matchup_statistics_singleBand_CAM_1, matchup_statistics_singleBand_CAM_2, etc.
    - This is similar to what happens in MDB_merge
    - These statistics will be stored in the MDB CSV output.
    '''

    # detector range across macropixel
    detector_L = MDB['satellite_detector_index'].sel({'satellite_rows': 0, 'satellite_columns': 0})

    # Get camera number (Francesco D'Amico pers. comm.)
    camera = (np.floor(detector_L / 740) + 1)

    # Uncomment in case you wish to report macropixels falling in camera boundaries
    # e.g. CAM 1.5 (falling between CAM 1 and CAM 2)
    # # detector range across macropixel
    # R_corner = MDB.attrs['satellite_winSize'] - 1
    # detector_L = MDB['satellite_detector_index'].sel({'satellite_rows': 0, 'satellite_columns': 0})
    # detector_R = MDB['satellite_detector_index'].sel({'satellite_rows': R_corner, 'satellite_columns': R_corner})
    #
    # # Get camera number (Francesco D'Amico pers. comm.)
    # camera_L = np.floor(detector_L / 740) + 1
    # camera_R = np.floor(detector_R / 740) + 1
    #
    # # In principle, take the "mean of cameras" to catch cases where macropixels fall in camera boundaries...
    # camera = np.mean([camera_L, camera_R], axis=0)

    # Re-assign SetID
    MDB['satellite_camera'] = camera

    return MDB

def MDBtemporalInterpolation(MDB,options):
    '''
    Perform temporal interpolation of MDB

    :param MDB: an xarray dataset, the matchup database
    :param options: dictionary, containing the info of the config file.
    :return:
    MDB: time interpolated according to options (see README documentation)
    '''

    # Time interpolation
    interpOption = options['MDB_time-interpolation']
    MDB.attrs['MDB_time_interpolation'] = interpOption

    if interpOption == 'noTimeInterp':
        return MDB

    # Extract method and query nodes from "interpOption"
    interpOptionParse = interpOption.split('_')
    interpMethod = interpOptionParse[-1]
    timeQueryNodes = interpOption.split('_')[0].split('2')

    # Check validity of the inputted "interpOption" first
    interpMethodValid = ['NN']
    interpOptionErrorMessage = 'MDB_time-interpolation in config_file.ini must be a string of the form "x2y_interpMethod" or "noTimeInterp"'

    if len(interpOptionParse) != 2 or len(timeQueryNodes) != 2:
        raise ValueError(interpOptionErrorMessage + ', "%s" provided instead' % interpOption)
    elif interpMethod not in interpMethodValid:
        raise ValueError(interpOptionErrorMessage +
                         ', "%s" not valid as interpMethod, should be one of the following: %s'  % (interpMethod, ', '.join(interpMethodValid)))
    elif not (timeQueryNodes == ['insitu','satellite'] or timeQueryNodes == ['satellite','insitu']):
        raise ValueError(interpOptionErrorMessage +
                         ', x and y must be "satellite" and "insitu", resp., or viceversa, x="%s" and y="%s" instead' % (timeQueryNodes[0],timeQueryNodes[1]))

    timeQueries, timeNodes = timeQueryNodes

    # Determine node index
    nodeIndex = 0 if timeNodes == 'insitu' else 1

    # Perform interpolation
    if interpMethod == 'NN':
        # Select the available 'nodes' in the MDB:
        # case interpMethod = 'insitu2satellite', then
        #   nodes = the available satellite extractions
        # case interpMethod = 'satellite2insitu', then
        #   nodes = the available insitu station_IDs
        nodes = sorted(list(set([mu.split('_')[nodeIndex] for mu in MDB['matchup_id'].values])))
        # Only keep the NNs (nearest neighbors).
        NNs = []
        for node in nodes:
            nodeMUids = [MUid for MUid in MDB['matchup_id'].values if MUid.split('_')[nodeIndex] == node]
            MDB['time_difference'].sel({'matchup_id':nodeMUids})
            time_differenceNodes = MDB['time_difference'].sel({'matchup_id': nodeMUids})
            nodeNN = list(time_differenceNodes.coords['matchup_id'].values[np.where(time_differenceNodes == time_differenceNodes.min())])

            NNs = NNs + nodeNN

        # Identify those matchup ids that will be flagged as "not NN"
        notNNs = [mu for mu in MDB['matchup_id'].values if mu not in NNs]

        # Keep only NNs in MDB (except satellite lat/lon/time and satellite flags)
        MDB = MDB.sel({'matchup_id':NNs})

        # Define interpolation flags, determine bit as twice the greatest that's already present in "satellite_flags_macropixel"
        flags_last_bit = len(MDB['satellite_flags_macropixel'].flag_masks)
        new_bit = np.uint64(2 ** (flags_last_bit + 1))

        # Add interpolation flag to the macropixel flags.
        MDB['satellite_flags_macropixel'].loc[{'matchup_id_all':notNNs}] +=  new_bit
        MDB['satellite_flags_macropixel'].attrs['flag_meanings'] = (MDB['satellite_flags_macropixel'].attrs['flag_meanings'] + ' time_not_closest').strip()
        MDB['satellite_flags_macropixel'].attrs['flag_masks']    = np.append(MDB['satellite_flags_macropixel'].attrs['flag_masks'].astype('uint64'), new_bit)

    else:
        raise ValueError('interpMethod %s not yet implemented!' % interpMethod)

    return MDB

def MDBstatistics(MDB,MC,MDBstatsOptions,group=None):
    '''
    TODO check function
    Add statistics to MDB
    - If options['MDB_stats_plots'] is set to False, then nothing is done.
    - The stats will be calculated following what is specified in options['MDB_stats_protocol']
    - If options['MDB_stats_MonteCarlo'] is 1 (default), the uncertainties in the inputs won't be propagated to the
        performance metrics.
    - If options['MDB_stats_MonteCarlo'] > 1 (recommended 500), the performance metrics will be sampled following
        the Monte-Carlo approach. Measured value and uncertainty (k=1) on the performance metrics will be assumed as the
            mean and standard deviation (resp.) of the distribution of the metrics.
        NB: Monte-Carlo sampling is done using by numpy random generator assuming normal distributions N(mean=X,std=dX)
            where X is the original - in situ or satellite - quantity(ies) and dX the uncertainties.
            - If no uncertainties reported, then they will be assumed 0.
        NB1: No correlation is assumed between matchup pairs when generating the Monte-Carlo sampling!
        NB2: For spectral metrics (e.g. Spectral Angle Mapper), no correlation is assumed between bands when generating
            the Monte-Carlo sampling!

    :param MDB: an xarray dataset, the matchup database
    :param options: dictionary, containing the info of the config file.
    :return:
    MDB: with statistics added
    '''

    # Group parameters
    if group is None:
        MDB_subset = MDB.copy(deep=True)
        group_criterion = 'global'
        group_num = 'set'
    else:
        MDB_subset = group['MDB_subset'].copy(deep=True)
        group_criterion = group['group_criterion']
        group_num = group['group_num']

    # Read spectral and non-spectral products
    spectral    = wfc.splitS(MDB_subset.satellite_products_spectral)
    nonSpectral = wfc.splitS(MDB_subset.satellite_products_nonSpectral)

    ## Metrics non-spectral data
    commonBands = {}
    satellite_platform = MDB_subset.satellite_Platform
    satellite_sensor = MDB_subset.satellite_Sensor


    statistics_sets = {}
    statistics_sets['singleBand'] = {'products':spectral + nonSpectral,'metrics_set':[],'desc':'Statistics of non-spectral products or spectral products at a single-wavelength.'}
    statistics_sets['spectral'  ] = {'products':spectral              ,'metrics_set':[],'desc':'Statistics of spectral products.'}

    # Define the performance metrics set from the inputted MDB protocol.
    matchup_statistics_DFs = {}
    for statistics_set,statistics_set_spec in statistics_sets.items():
        for prod in statistics_set_spec['products']:
            statistics_set_spec['metrics_set'] = statistics_set_spec['metrics_set'] + wfc.splitS(MDBstatsOptions['%s_%s' % (prod,statistics_set)])
        # Eliminate repeated metrics but keeping order...
        statistics_set_spec['metrics_set'] = list(dict.fromkeys(statistics_set_spec['metrics_set']))
        # Add std if MC>1
        if MC>1:
            statistics_set_spec['metrics_set'] = [stat for statPair in [[stat0, stat0 + '_std'] for stat0 in statistics_set_spec['metrics_set']] for stat in statPair]
            statistics_set_spec['metrics_set'] = [stat for stat in statistics_set_spec['metrics_set'] if stat not in ['N_std','Nbands_std','MCFk1_std','MCFk2_std','MCFk3_std']]
        matchup_statistics_DFs[statistics_set] = pd.DataFrame(columns=statistics_set_spec['metrics_set'])

    # Get the performance metrics for each of the products.
    for prod in nonSpectral + spectral:
        # Load product from MDB
        # Read satellite component
        # Satellite uncertainties are assumed as the 'dispersion' value of the satellite window...
        central = MDB.attrs['satellite_%s_central' % prod]
        dispersion = MDB.attrs['satellite_%s_dispersion' % prod]
        satellite_prod = 'satellite_%s_%s' % (prod,central)
        satellite_prod_unc = 'satellite_%s_%s' % (prod,dispersion)
        # Read insitu component
        if prod in spectral:
            insitu_prod = 'insitu_%s_%s_%s' % (prod,satellite_platform,satellite_sensor)
            insitu_prod_unc = 'insitu_%s_unc_%s_%s' % (prod,satellite_platform,satellite_sensor)
        else:
            insitu_prod = 'insitu_%s' % (prod)
            insitu_prod_unc = 'insitu_%s_unc_%s_%s' % (prod,satellite_platform,satellite_sensor)

        # Skip if product is missing from MDB
        if not ((insitu_prod in MDB_subset) and (satellite_prod in MDB_subset)):
            continue

        # Load product uncertainties from MDB_subset
        if insitu_prod_unc in MDB_subset:
            insitu_unc = MDB_subset[insitu_prod_unc]
        else:
            insitu_unc = 0*MDB_subset[insitu_prod]
        satellite_unc = MDB_subset[satellite_prod_unc]
        if prod in nonSpectral:
            commonBands[prod] = ['nonSpectral']
        else:
            insitu_bands = 'insitu_%s_%s_%s_bands' % (prod,satellite_platform,satellite_sensor)
            satellite_bands = 'satellite_%s_bands' % prod
            commonBands[prod] = np.intersect1d(MDB_subset[insitu_bands], MDB_subset[satellite_bands])
            prod_chi2_band = float(MDBstatsOptions['%s_bandChi2' % prod])
            metrics2D = wfc.thomstat.statsMetrics2D(MDB_subset[insitu_prod].sel({insitu_bands: commonBands[prod]}).values,
                                                    MDB_subset[satellite_prod].sel({satellite_bands: commonBands[prod]}).values,
                                                    insitu_unc.sel({insitu_bands: commonBands[prod]}).values,
                                                    satellite_unc.sel({satellite_bands: commonBands[prod]}).values,
                                                    commonBands[prod],prod_chi2_band,
                                                    prod,
                                                    matchup_statistics_DFs['spectral'].columns,
                                                    MC=MC)
            matchup_statistics_DFs['spectral'] = pd.concat([matchup_statistics_DFs['spectral'], metrics2D], axis=0)
        for band in commonBands[prod]:
            if band == 'nonSpectral':
                insitu_sel = {}
                satellite_sel = {}
                prod_band  = prod
                prod_spectral = False
            else:
                insitu_sel = {insitu_bands: band}
                satellite_sel = {satellite_bands: band}
                prod_band  = '%s_%s' % (prod,str(band))
                prod_spectral = True
            metrics1D = wfc.thomstat.statsMetrics1D(MDB_subset[insitu_prod].sel(insitu_sel).values,
                                                    MDB_subset[satellite_prod].sel(satellite_sel).values,
                                                    insitu_unc.sel(insitu_sel).values,
                                                    satellite_unc.sel(satellite_sel).values,
                                                    prod_band,
                                                    matchup_statistics_DFs['singleBand'].columns,
                                                    MC=MC)
            metrics1D['spectral'] = prod_spectral
            matchup_statistics_DFs['singleBand'] = pd.concat([matchup_statistics_DFs['singleBand'],metrics1D],axis=0)

    # Statistics: pd.Dataframes to pd.DataArrays
    for statistics_set, statistics_set_spec in statistics_sets.items():
        coords = {'products_%s' % statistics_set: list(matchup_statistics_DFs[statistics_set].index),
                  'statistics_%s' % statistics_set: list(matchup_statistics_DFs[statistics_set].columns)}
        matchup_statistics_DFs[statistics_set] = xr.DataArray(matchup_statistics_DFs[statistics_set],
                                                              coords=coords).astype(float)
        matchup_statistics_DFs[statistics_set].attrs['desc'] = statistics_set_spec['desc']
        MDB['matchup_statistics_%s_%s_%s' % (statistics_set, group_criterion, group_num)] = matchup_statistics_DFs[statistics_set]

    return MDB

def MDBqualityFlags(MDB, group=None):
    '''
    TODO check function
    Report in MDB satellite quality flag and match-up screening prevalence in MDB
    MDB: an xarray Dataset, an MDB file...
    '''

    #
    if group is None:
        MDB_subset = MDB.copy(deep=True)
        group_criterion = 'global'
        group_num = 'set'
    else:
        MDB_subset = group['MDB_subset'].copy(deep=True)
        group_criterion = group['group_criterion']
        group_num = group['group_num']

    # PIXEL-BY-PIXEL QUALITY FLAGS

    # Extract necessary specs from MDB_subset
    winSize = MDB_subset.attrs['satellite_winSize']

    # Read flag raster and bitmap
    flagsRaster = MDB_subset['satellite_flags_protocol']

    # bug fix: xarray stores as integer if only one mask....
    flags_masks = flagsRaster.flag_masks
    if isinstance(flags_masks, (int, float, np.integer, np.floating)):
        flags_masks = np.array([flags_masks])

    # flag-to-bit map
    flags_bitmap = OrderedDict({flag: bit for flag, bit in zip(flagsRaster.flag_meanings.split(' '), flags_masks)})

    # Initialise flag prevalence
    flags_prevalence = np.zeros((len(flags_bitmap), winSize ** 2 + 1), dtype=int)

    # Flag prevalence for each flag considered by the extraction protocol (considering all products)
    for fNum, flag_bit in enumerate(flags_bitmap.items()):
        num_pix_flagged = np.sum(flagsRaster & flag_bit[1] > 0, axis=(1, 2)).values
        flags_prevalence[fNum, :] = np.bincount(num_pix_flagged, minlength=winSize ** 2 + 1)

    # Store in MDB
    MDB['satellite_flags_prevalence_%s_%s' % (group_criterion, group_num)] = xr.DataArray(flags_prevalence, coords={'flag_num':range(len(flags_bitmap)), 'number_of_pixels': range(winSize ** 2 + 1)})
    MDB['satellite_flags_prevalence_%s_%s' % (group_criterion, group_num)].attrs['units'        ] = 'none'
    MDB['satellite_flags_prevalence_%s_%s' % (group_criterion, group_num)].attrs['standard-name'] = 'Occurrence of quality flags in macropixel.'
    MDB['satellite_flags_prevalence_%s_%s' % (group_criterion, group_num)].attrs['flag_meanings'] = MDB_subset['satellite_flags_protocol'].flag_meanings

    # MACROPIXEL SCREENING PREVALENCE

    # A copy must be created because a mutually-exclusive prevalence is stored - in a way that flags_macropixel_raster will be altered after each iteration...
    flags_macropixel_raster = MDB_subset['satellite_flags_macropixel'].copy()

    # bug fix: xarray stores as integer if only one mask....
    flags_macropixel_masks = flags_macropixel_raster.flag_masks
    if isinstance(flags_macropixel_masks, (int, float, np.integer, np.floating)):
        flags_macropixel_masks = np.array([flags_macropixel_masks])

    # flag-to-bit map
    flags_macropixel_bitmap = OrderedDict({flag: bit for flag, bit in zip(flags_macropixel_raster.flag_meanings.split(' '), flags_macropixel_masks)})

    # Initialise macropixel flag prevalence
    flags_macropixel_prevalence = np.zeros((len(flags_macropixel_bitmap)+1,), dtype=int)

    # Store number of "valid" matchups
    flags_macropixel_prevalence[0] = np.sum(flags_macropixel_raster == 0)
    macropixel_screening_flags = 'Valid ' + MDB_subset['satellite_flags_macropixel'].flag_meanings

    for fNum, flag_bit in enumerate(flags_macropixel_bitmap.items()):
        cond = flags_macropixel_raster & flag_bit[1] > 0
        flags_macropixel_prevalence[fNum+1] = np.sum(cond)
        flags_macropixel_raster[cond] = 0

    # Store to MDB
    MDB['satellite_macropixel_screening_prevalence_%s_%s' % (group_criterion, group_num)] = xr.DataArray(flags_macropixel_prevalence, coords={'macropixel_flag_num':range(len(flags_macropixel_bitmap)+1)})
    MDB['satellite_macropixel_screening_prevalence_%s_%s' % (group_criterion, group_num)].attrs['units'        ] = 'none'
    MDB['satellite_macropixel_screening_prevalence_%s_%s' % (group_criterion, group_num)].attrs['standard-name'] = 'Number of screened macropixels according to screening criteria'
    MDB['satellite_macropixel_screening_prevalence_%s_%s' % (group_criterion, group_num)].attrs['description'  ] = 'Mutually exclusive prevalence counting (in the following order: %s)' % ', '.join(macropixel_screening_flags.split(' '))
    MDB['satellite_macropixel_screening_prevalence_%s_%s' % (group_criterion, group_num)].attrs['flag_meanings'] = macropixel_screening_flags

    return MDB

def MDB_statistics_qualityFlags(MDB,options):
    '''TODO check function'''

    MDB_stats_plots = options['MDB_stats_plots']
    MDB.attrs['MDB_stats_plots'] = str(MDB_stats_plots)

    prod_spectral    = wfc.splitS(MDB.attrs['satellite_products_spectral'])
    prod_nonSpectral = wfc.splitS(MDB.attrs['satellite_products_nonSpectral'])
    prod_ancillary   = wfc.splitS(MDB.attrs['satellite_products_ancillary'])

    if not MDB_stats_plots:
        return MDB


    # Delete all variables related to statistics or flag prevalence that are already present in MDB.
    vars_to_delete = ['matchup_statistics_singleBand', 'products_singleBand', 'statistics_singleBand',
                       'matchup_statistics_spectral'  , 'products_spectral'  , 'statistics_spectral'  ,
                       'satellite_flags_prevalence'   , 'satellite_macropixel_screening_prevalence',
                       'flag_num', 'number_of_pixels']

    MDB_vars = list(MDB.variables.keys())

    for MDB_var in MDB_vars:
        for var_to_delete in vars_to_delete:
            if MDB_var.startswith(var_to_delete):
                del MDB[MDB_var]

    # Number of Monte-Carlo iterations (default: 1, i.e. no iterations)
    try:
        MC = int(options['MDB_stats_MonteCarlo'])
        assert (MC >= 1)
    except:
        raise ValueError('MDB_stats_MonteCarlo in config_file.ini must be a positive integer.')

    if not options['MDB_stats_protocol']:
        raise ValueError('MDB_stats_protocol must be defined in config_file.ini if MDB_stats_plots = True.'
                         'Check valid protocols under ThoMaS/MDB_stats_protocols')
    try:
        path_stats_options = os.path.join(options['path_CODE_HOME'], 'MDB_stats_protocols', options['MDB_stats_protocol'])
        MDBstatsOptions = wfc.config2options(path_stats_options)
    except:
        raise ValueError('%s defined in config_file.ini is not a valid MDB statistics protocol.'
                         'A file should exist called %s. Check valid protocols under ThoMaS/MDB_stats_protocols' % (options['MDB_stats_protocol'],path_stats_options))

    # global stats and quality flags
    MDB = MDBstatistics(MDB, MC, MDBstatsOptions)
    MDB = MDBqualityFlags(MDB)

    # per group

    group_criteria = wfc.splitS(options['MDB_stats_plots_group'])

    group_criteria_not_applicable = []

    for group_criterion in group_criteria:
        if group_criterion == 'SetID':
            prod_val1 = MDB['SetID']
            group_type = 'categories'
        elif group_criterion == 'camera':
            # Decompose sets according to cameras (supported only for S3A and S3B)
            if MDB.attrs['satellite_Platform'] not in ['S3A', 'S3B']:
                print('Camera decomposition not supported for %s' % MDB.attrs['satellite_Platform'])
                group_criteria_not_applicable = group_criteria_not_applicable + ['camera']
                continue
            MDB = MDB_decompose_by_camera(MDB)
            prod_val1 = MDB['satellite_camera']
            group_type = 'categories'
            prod_categories = [1, 2, 3, 4, 5]
        else:# product case
            if group_criterion in prod_ancillary:
                prod_val0 = 'satellite_centroid_%s' % group_criterion
            elif group_criterion in prod_spectral + prod_nonSpectral:
                prod_val0 = 'satellite_%s_%s' % (group_criterion, MDB.attrs.get('satellite_%s_central' % group_criterion))
            else:
                prod_val0 = None # product not there...

            if (prod_val0 is None) or (prod_val0 not in MDB):
                print('MDB decomposition by %s not possible as not a product in MDB. skipping...' % (group_criterion))
                group_criteria_not_applicable = group_criteria_not_applicable + [group_criterion]
                continue

            prod_val1 = MDB[prod_val0]

            if group_criterion in prod_spectral:
                prod_band = np.float64(MDBstatsOptions.get('stats_by_%s_bands' % group_criterion))
                if prod_band is None:
                    raise ValueError('Please specify band to be used for matchup decomposition by "%s": '
                                     'Define new entry "stats_by_%s_bands" in file %s' % (group_criterion,group_criterion,path_stats_options))
                prod_val1 = MDB[prod_val0].sel({'satellite_%s_bands' % group_criterion: prod_band})

            prod_ranges = [np.dtype(prod_val1.dtype).type(value_str) for value_str in wfc.splitS(MDBstatsOptions.get('stats_by_%s_ranges' % group_criterion))]
            prod_categories = [np.dtype(prod_val1.dtype).type(value_str) for value_str in wfc.splitS(MDBstatsOptions.get('stats_by_%s_categories' % group_criterion))]

            if prod_ranges and prod_categories:
                raise ValueError('Product "%s" cannot be split in both ranges and categories. '
                                 'Define either "stats_by_%s_ranges" or "stats_by_%s_categories" (not both) in %s' %
                                 (group_criterion, group_criterion, group_criterion, path_stats_options))
            elif not prod_ranges and not prod_categories:
                raise ValueError('Define either "stats_by_%s_ranges" or "stats_by_%s_categories" (not both) in %s' %
                                 (group_criterion, group_criterion, path_stats_options))
            elif prod_categories:
                group_type = 'categories'
            elif prod_ranges:
                group_type = 'ranges'

        if group_criterion == 'SetID':
            if len(np.unique(prod_val1.values)) == 1:
                print('SetID decomposition meaningless as only one set available in MDB')
                group_criteria_not_applicable = group_criteria_not_applicable + ['SetID']
                continue

            setID2int = {g_val: (g_num+1) for g_num, g_val in enumerate(np.unique(prod_val1))}
            MDB['grouping_SetID'] = xr.DataArray([setID2int[v] for v in prod_val1.values],dims=prod_val1.dims,coords=prod_val1.coords)
            MDB.attrs['grouping_SetID_bins'] = [b for b in setID2int.values()]
            MDB.attrs['grouping_SetID_bins_meanings'] = ' '.join([('SetID=%s' % str(k)) for k in setID2int.keys()])
            MDB.attrs['grouping_SetID_bins_N'] = len(MDB.attrs['grouping_SetID_bins'])
        else:
            if group_type == 'ranges':
                bin_edges = prod_ranges
            else:
                bin_edges = prod_categories

            MDB['grouping_%s' % group_criterion] = xr.DataArray(np.digitize(prod_val1.values, bin_edges), dims=prod_val1.dims,coords=prod_val1.coords)
            MDB['grouping_%s' % group_criterion][np.isnan(prod_val1.values)] = -1

            MDB.attrs['grouping_%s_bins' % group_criterion] = [g for g in np.unique(MDB['grouping_%s' % group_criterion].values) if g != -1]
            bin_meanings = ''

            for binNum in MDB.attrs['grouping_%s_bins' % group_criterion]:
                if group_type == 'categories':
                    try:
                        bin_meanings += '%s=%g ' % (group_criterion,bin_edges[binNum-1])
                    except:
                        raise ValueError('Category missing?')
                elif group_type == 'ranges':
                    if binNum == 0:
                        bin_meanings += '%s<%g ' % (group_criterion, bin_edges[0])
                    elif binNum < len(bin_edges):
                        bin_meanings += '%g<=%s<%g ' % (bin_edges[binNum-1], group_criterion, bin_edges[binNum])
                    elif binNum == len(bin_edges):
                        bin_meanings += '%g<=%s ' % (bin_edges[0], group_criterion)
                    else:
                        raise ValueError('Category missing?')

            bin_meanings = bin_meanings.strip(' ')
            MDB.attrs['grouping_%s_bins_meanings' % group_criterion] = bin_meanings

            if group_type == 'ranges':
                MDB.attrs['grouping_%s_bins_N' % group_criterion] = len(bin_edges)+1
            else:
                MDB.attrs['grouping_%s_bins_N' % group_criterion] = len(bin_edges)
        for group_value in MDB.attrs['grouping_%s_bins' % group_criterion]:
            MDB_subset = MDB.sel({'matchup_id': MDB['grouping_%s' % group_criterion] == group_value})

            group = {'MDB_subset': MDB_subset, 'group_criterion': group_criterion, 'group_num': group_value}

            MDB = MDBstatistics(MDB, MC, MDBstatsOptions,group=group)
            MDB = MDBqualityFlags(MDB,group=group)

    MDB.attrs['MDB_stats_plots_group'] = ', '.join([f for f in group_criteria if f not in group_criteria_not_applicable])
    return MDB

def MDB2CSV(MDBfile):
    '''
    TODO check function
    Write main MDB information to CSV file
    :param MDBfile: /full/path/to/MDB.nc file
    :return: (nothing)
    # Creates an MDB CSV file (only statistics stored, more detailed information is only kept in MDB netCDF4 file).
    '''

    # Read MDB file.NB: .load() is there to avoid issues with loading in memory
    MDB = xr.open_dataset(MDBfile,engine='netcdf4')
    MDB = MDB.load()

    # Set output
    pathOut = '.'.join(MDBfile.split('.')[:-1] + ['csv'])

    wfc.printSpec('Creating MDB CSV: %s' % pathOut)

    # Screen for valid matchups
    N = len(MDB['matchup_id_all'])
    matchup_valid = MDB['matchup_id_all'].sel({'matchup_id_all': MDB['satellite_flags_macropixel'] == 0}).values.tolist()
    MDB = MDB.sel({'matchup_id_all': matchup_valid}).sortby(['matchup_id_all', 'matchup_id'])

    # Write general attributes as header
    with open(pathOut, 'w') as f:
        f.write('GLOBAL INFO\n\n')
        for key,val in MDB.attrs.items():
            f.write('%s,%s\n' % (key,str(val)))

        # flags_macropixel: Write down flag masks and meanings
        mask = MDB['satellite_flags_macropixel'].flag_masks
        if isinstance(mask, (int, float, np.integer, np.floating)):
            mask = np.array([mask])
        f.write('%s,%s\n' % ('flags_macropixel', MDB['satellite_flags_macropixel'].flag_meanings.replace(' ',',')))
        f.write('%s,%s\n' % ('flags_macropixel_bits',','.join([str(b) for b in mask])))

    f.close()

    # Statistics of MDB sets
    # If only one set, then just take global statistics...

    # Global + set-specific statistics
    statsSets = OrderedDict({'global':{'set':'global set'}})

    grouping_criteria = wfc.splitS(MDB.attrs['MDB_stats_plots_group'])

    for group_criterion in grouping_criteria:
        statsSets[group_criterion] = OrderedDict(zip(np.atleast_1d(MDB.attrs['grouping_%s_bins' % group_criterion]),
                                               np.atleast_1d(MDB.attrs['grouping_%s_bins_meanings' % group_criterion].split(' '))))

    # Write down all statistics
    for group_criterion,group_clusters in statsSets.items():

        for cluster_bin, cluster_label in group_clusters.items():
            statsSetLabel = ' %s' % cluster_label

            with open(pathOut, 'a') as f:
                f.write('\n\nSTATISTICS: BAND PER BAND%s\n\n' % statsSetLabel)
            f.close()

            if cluster_bin == 'set':
                cluster_bin_str = 'set'
            else:#global case
                cluster_bin_str = '%i' % cluster_bin

            # MDB main statistics to pandas dataframe: single band statistics
            df_single = pd.DataFrame(index=MDB['products_singleBand'],columns=MDB['statistics_singleBand'])
            df_single.index.name = 'Product'
            df_single[:] = MDB['matchup_statistics_singleBand_%s_%s' % (group_criterion,cluster_bin_str)].values
            df_single = df_single.drop(columns=['spectral'],errors='ignore')

            df_single.to_csv(pathOut,mode='a')

            # MDB main statistics to pandas dataframe: spectral statistics (e.g. Spectral Angle Mapper)
            with open(pathOut, 'a') as f:
                f.write('\n\nSTATISTICS: SPECTRAL%s\n\n' % statsSetLabel)
            f.close()

            df_spectral = pd.DataFrame(index=MDB['products_spectral'],columns=MDB['statistics_spectral'])
            df_spectral.index.name = 'Product'
            df_spectral[:] = MDB['matchup_statistics_spectral_%s_%s' % (group_criterion,cluster_bin_str)].values

            df_spectral.to_csv(pathOut,mode='a')

    # QUALITY FLAGS: PREVALENCE
    with open(pathOut, 'a') as f:
        f.write('\n\nQUALITY FLAGS: PREVALENCE (TOTAL NR. OF MATCHUPS: %s)\n\n' % N)
    f.close()

    # Read flag prevalence
    df_flag_prevalence = pd.DataFrame(index=MDB['satellite_flags_prevalence_global_set'].flag_meanings.split(' '),
                             columns=['%s px.' % n for n in MDB['number_of_pixels'].values])
    df_flag_prevalence.index.name = 'Flag name'
    df_flag_prevalence[:] = MDB['satellite_flags_prevalence_global_set'].values

    df_flag_prevalence.to_csv(pathOut, mode='a')

    # MATCH-UP SCREENING
    with open(pathOut, 'a') as f:
        f.write('\n\nMATCH-UP SCREENING\n\n')
    f.close()

    # MDB main statistics to pandas dataframe: single band statistics
    df_macropixel_screening = pd.DataFrame(index=MDB['satellite_macropixel_screening_prevalence_global_set'].flag_meanings.split(' '),
                             columns=['Number of matchups (mutually exclusive)'])
    df_macropixel_screening.index.name = 'Screening criterion'
    df_macropixel_screening.loc[:] = MDB['satellite_macropixel_screening_prevalence_global_set'].values.reshape(len(MDB['satellite_macropixel_screening_prevalence_global_set'].values),1)
    df_macropixel_screening.loc['Total matchups'] = N

    df_macropixel_screening.to_csv(pathOut, mode='a')

    # MDB all valid matchup pairs
    with open(pathOut, 'a') as f:
        f.write('\n\nDATA\n\n')
    f.close()

    # Dataframe to store the individual (valid) match-up results
    df = pd.DataFrame(index=MDB.matchup_id)
    df.index.name = 'Matchup ID'

    # Store main ancillary/spatial/temporal information
    df['insitu_station']         = MDB['insitu_station'].values
    df['insitu_station_ID']      = MDB['insitu_station_IDs'].values
    df['satellite_SatData_name'] = MDB['satellite_SatData_name'].values

    df['insitu_acquisition_time'] = MDB['insitu_acquisition_time'].values
    df['satellite_acquisition_time'] = MDB['satellite_acquisition_time'].values
    df['time_difference'] = MDB['time_difference'].values

    geometries = ['lat','lon','alt','sza','saa','oza','oaa','raa']

    for geo in geometries:
        for attrName,attrName0 in {'insitu_%s':'insitu_%s', 'satellite_%s':'satellite_centroid_%s'}.items():
            try:
                val0 = MDB[attrName0 % geo]
                unitsString = get_unitsString(val0)
                df[(attrName % geo) + unitsString] = val0.values
            except:
                pass

    # This should be always 0 if only valid matchups are kept...
    df['satellite_flags_macropixel'] = MDB['satellite_flags_macropixel'].values

    # Insitu variables first
    insitu0 = [m for m in MDB.variables if m.startswith('insitu') and m not in MDB.coords and m not in df.columns]

    # Get the spectral bands corresponding to the platform and sensor corresponding to the given MDB
    platform = MDB.attrs['satellite_Platform']
    sensor = MDB.attrs['satellite_Sensor']
    platSen = '%s_%s' % (platform, sensor)

    # Get in situ
    insitu = []
    for prod in insitu0:
        # Suppress insitu spectral data that is not reported in the corresponding satellite bands...
        condBands = [c for c in list(MDB[prod].coords) if c.endswith('_bands') and not c.endswith('%s_bands' % platSen)]
        if (not condBands) and (not 'BRDFfactors' in prod):
            insitu.append(prod)

    for prod in insitu:
        unitsString = get_unitsString(MDB[prod])
        condBands = [c for c in list(MDB[prod].coords) if c.endswith('%s_bands' % platSen)]
        if condBands:
            bands = MDB[condBands[0]].values
            for band in bands:
                df['%s_%s%s' % (prod[:-(len(platSen)+1)], band, unitsString)] = MDB[prod].sel({condBands[0]: band}).values
        elif list(MDB[prod].coords) == ['matchup_id']:
            df[prod + unitsString] = MDB[prod].values
        else:
            # Do not store if variable is indexed by coords other than matchup_id or bands
            pass

    # Store only products central, dispersion and percentual-dispersion
    satellite = wfc.splitS(MDB.attrs['satellite_products_spectral']) + wfc.splitS(MDB.attrs['satellite_products_nonSpectral'])
    for prod in satellite:
        for stat0 in ['central','dispersion','percentual-dispersion']:
            try:
                stat = MDB.attrs['satellite_%s_%s' % (prod,stat0)]
            except:
                stat = stat0
            val0 = MDB['satellite_%s_%s' % (prod,stat)]

            unitsString = get_unitsString(val0)

            if ('satellite_%s_bands' % prod) not in val0.coords:
                df['satellite_%s_%s%s' % (prod, stat, unitsString)] = val0.values
            else:
                bands = val0['satellite_%s_bands' % prod].values
                for band in bands:
                    df['satellite_%s_%s_%s%s' % (prod, band, stat, unitsString)] = val0.sel({'satellite_%s_bands' % prod: band}).values

    # Append dataframe to CSV file
    df.to_csv(pathOut, mode='a'); del df; MDB.close()

    return

def MDB_build(IDBfile,EDBfile,MDBfile,options):
    '''
    TODO check function
    Purpose: Create MDB file

    :param IDBfile: /full/path/to/IDB.nc file
    :param EDBfile: /full/path/to/EDB.nc file
    :param MDBfile: /full/path/to/MDB.nc file
    :param options: dictionary, containing the info of the config file.
    :return: (nothing)
    Creates MDB file
    '''

    wfc.printSpec('Building MDB file: %s' % os.path.basename(MDBfile))

    # Initialise output
    MDB = xr.Dataset()
    MDB.attrs['description'] = 'Matchup Data Base (MDB) file from In situ Data Base (IDB) file %s and Extraction Data Base (EDB) file %s' % (os.path.basename(IDBfile),os.path.basename(EDBfile))
    MDB.attrs = wfc.DB_general_attributes(MDB.attrs)

    # Read IDB and EDB
    IDB = xr.open_dataset(IDBfile, engine='netcdf4')
    EDB = xr.open_dataset(EDBfile, engine='netcdf4')

    ## IDB: xarray BUG
    for variable in list(IDB.variables.keys()):
        spare = IDB[variable].values

    ## EDB: xarray BUG
    for variable in list(EDB.variables.keys()):
        spare = EDB[variable].values

    # Get IDB lat/lon/time into array of size (N_IDB,3)
    IDB_latLonTime = np.zeros((len(IDB.station_IDs),3))
    IDB_latLonTime[:,0] = IDB.lat.values
    IDB_latLonTime[:,1] = IDB.lon.values
    IDB_latLonTime[:,2] = np.array([datetime.datetime.strptime(wfc.arr2scalar(t), "%Y-%m-%dT%H:%M:%S").timestamp() for t in IDB.acquisition_time.values])

    # Get EDB lat/lon/time into array of size (N_EDB,3)
    EDB_latLonTime = np.zeros((len(EDB.extractions),3))
    EDB_latLonTime[:,0] = EDB.query_lat.values
    EDB_latLonTime[:,1] = EDB.query_lon.values
    EDB_latLonTime[:, 2] = np.array([datetime.datetime.strptime(wfc.arr2scalar(t), "%Y-%m-%dT%H:%M:%S").timestamp() for t in EDB.acquisition_time.values])

    # Define lat-lon-time thresholds
    thresholds = np.array([float(options["insitu_satellite_lat_tolerance_degrees"]),float(options["insitu_satellite_lon_tolerance_degrees"]),float(IDB.attrs['insitu_satellite_time_tolerance_seconds'])])

    # Get matching pairs
    MU = wfc.get_matching_pairs(IDB_latLonTime, EDB_latLonTime, thresholds, unique=False)

    # If nothing found, return
    if len(MU) == 0:
        wfc.printSpec('No matchups found! Skipping...')
        return

    # Define matchup index according to selected IDB (e.g. I0001, I0003,..) and EDB (e.g. S0005, S0005,..) indices
    MU_index = [('I%04d_S%04d' % (MU[mu,0]+1,MU[mu,1]+1)) for mu in range(MU.shape[0])]

    ## Slice IDB according to found matching station_IDs, here isel is used to avoid issues with repeated station names!
    IDB = IDB.isel({'station_IDs':MU[:,0]})
    IDB['matchup_id'] = xr.DataArray(MU_index, coords=[IDB.station_IDs], dims=['station_IDs'])

    # Re index by matchup_id while keeping station_IDs
    IDB = IDB.swap_dims({'station_IDs':'matchup_id'})
    IDB['station_IDs0'] = IDB.station_IDs
    IDB = IDB.reset_coords('station_IDs', drop=True)
    IDB = IDB.rename({'station_IDs0':'station_IDs'})

    # Rename IDB variables before merging with EDB to form MDB file
    IDB = IDB.assign_coords(matchup_id=MU_index)
    IDB_rename = {var: 'insitu_' + var for var in IDB.variables if (var != 'matchup_id' and not var.startswith('insitu_'))}
    IDB = IDB.rename(IDB_rename)

    except_attrs = ['description','institution','contact','creation_time']
    IDB.attrs = {('insitu_%s' % key): val for key, val in IDB.attrs.items() if key not in except_attrs}

    ## Slice EDB according to found matching extractions
    EDB = EDB.sel({'extractions':EDB.extractions[MU[:,1]]})

    # Select 'final' stage at EDB (after mask and outlier removal)
    EDB = EDB.sel({'stats_stages': 'final'})
    EDB = EDB.drop('stats_stages')
    EDB.attrs['stats_stages'] = 'final'

    # Rename EDB variables before merging with IDB to form MDB file
    EDB['satellite_extractions'] = EDB.extractions
    EDB = EDB.rename({'extractions':'matchup_id'})
    EDB = EDB.assign_coords(matchup_id=MU_index)
    EDB_rename = {var: 'satellite_' + var for var in EDB.variables if (var != 'matchup_id' and not var.startswith('satellite_'))}
    EDB = EDB.rename(EDB_rename)

    # Redefine some global EDB attributes
    winSize  = EDB.attrs['EDB_winSize']
    protocol = EDB.attrs['EDB_protocol']
    EDB.attrs = {('satellite_%s' % key): val for key, val in EDB.attrs.items() if (not key.startswith('EDB') and (key not in except_attrs))}
    EDB.attrs['satellite_winSize'] = winSize
    EDB.attrs['satellite_protocol'] = protocol
    EDB.attrs['insitu_satellite_time_tolerance_seconds'] = options['insitu_satellite_time_tolerance_seconds']

    # # Shrink EDB and IDB to only valid matchups except for geo-coordinates, acquisition time, and flags.
    for var in ['insitu_lat', 'insitu_lon', 'insitu_acquisition_time']:
        # Rename the coordinate for the selected variable
        IDB[var] = IDB[var].rename({'matchup_id': 'matchup_id_all'})

    for var in ['satellite_centroid_lat', 'satellite_centroid_lon', 'satellite_centroid_alt','satellite_acquisition_time', 'satellite_flags_protocol', 'satellite_flags_macropixel']:
        # Rename the coordinate for the selected variable
        if var in EDB:
            EDB[var] = EDB[var].rename({'matchup_id': 'matchup_id_all'})

    # Slice IDB and EDB to only valid matchups before merging.
    matchups_valid = EDB['matchup_id_all'].where(EDB['satellite_flags_macropixel'] == 0, drop=True).values.tolist()
    IDB = IDB.sel({'matchup_id': matchups_valid})
    EDB = EDB.sel({'matchup_id': matchups_valid})

    # Merge IDB and EDB into MDB
    MDB = MDB.merge(IDB.merge(EDB, combine_attrs='no_conflicts'),combine_attrs='no_conflicts')
    MDB  = MDB.sortby(['matchup_id_all', 'matchup_id'])

    # Compute time difference
    insitu_times    = MDB.insitu_acquisition_time.sel({   'matchup_id_all': MDB['satellite_flags_macropixel'] == 0}).values.flatten()
    satellite_times = MDB.satellite_acquisition_time.sel({'matchup_id_all': MDB['satellite_flags_macropixel'] == 0}).values.flatten()
    time_difference = np.array([pd.Timestamp(wfc.arr2scalar(t)) for t in insitu_times]) - np.array([pd.Timestamp(wfc.arr2scalar(t)) for t in satellite_times])

    time_difference = np.array([t.total_seconds() for t in time_difference])
    MDB['time_difference'] = xr.DataArray(time_difference, dims='matchup_id', coords={'matchup_id':MDB.matchup_id})
    MDB['time_difference'].attrs['long_name'] = 'Time difference between insitu and satellite acquisitions (Positive: in situ before satellite).'
    MDB['time_difference'].attrs['units'] = 'seconds'

    # Close IDB and EDB and delete variables
    IDB.close(); EDB.close(); del IDB; del EDB

    # Perform time interpolation
    MDB = MDBtemporalInterpolation(MDB,options)

    # Check if MDB is empty, in such case, discard...
    if len(MDB.matchup_id) == 0:
        wfc.printSpec('No matchups found! Skipping...')
        return

    # Add SetID as variable if missing (not the case for merged MDBs)
    if 'SetID' not in MDB:
        MDB['SetID'] = 0 * MDB.matchup_id.astype(object) + [MDB.attrs['satellite_SetID']][0]

    MDB = MDB_statistics_qualityFlags(MDB,options)

    # Store into netCDF4
    try:
        wfc.store_netcdf(MDB,MDBfile)
        MDB.close()
    except:
        wfc.printSpec('Problem creating MDB file. Skipping...')

    # Preventively delete MDB variable
    del MDB

    # Create CSV output
    if options['MDB_stats_plots']:
        MDB2CSV(MDBfile)

    return

def MDBold_build(MDBfile,options):
    '''
    TODO check function
    '''
    # Get necessary options
    RHflag = options['MDB_old_format_RH']
    timeDiff2Zero = options['MDB_old_format_timeDiff2Zero']

    path_output = options['path_output']
    setID = options['SetID']

    # Open MDB in ThoMaS format to get attributes...
    MDB = xr.open_dataset(MDBfile, engine='netcdf4', decode_times=False, decode_timedelta=False)

    if MDB.attrs['satellite_protocol'] != 'noOutliers_noScreening':
        wfc.printSpec('MBD: conversion to old format only valid for protocol noOutliers_noScreening, skipping')
        return

    if options['MDB_time-interpolation'] != 'noTimeInterp':
        wfc.printSpec('!!!WARNING!!! MDB: conversion to old format will be skipped because '
              'MDB_time-interpolation is not set to "noTimeInterp".')
        return

    level    = MDB.attrs['satellite_Level']
    platform = MDB.attrs['satellite_Platform']
    sensor   = MDB.attrs['satellite_Sensor']
    # Preventively delete MDB variable
    del MDB

    pathAncillary = os.path.join(path_output, 'RH_ancillary')

    MDBoldFile = os.path.join(path_output,'MDB','MDB_%s_%s_%s_%s.nc' % (platform,sensor,level,setID))

    # Check if MDBoldFile exists
    MDBoldFile_exists = wfc.exists_remove_file(MDBoldFile, options['overwrite_MDB'])

    if not MDBoldFile_exists:
        import MDB_old_format.MDB2MDB_old as MDB_old
        wfc.printSpec('Creating MDB file (old-format): %s' % MDBoldFile)
        MDB_old.MDBnew2old_and_RH(MDBfile, MDBoldFile, pathAncillary, platform, level=level, RHflag=RHflag, timeDiff2Zero=timeDiff2Zero)

def MDB_batch(options):
    '''
    TODO check function
    MDB batch processing
    :param options: dictionary, containing the info of the config file.
    :return: MDB_outputted_flag, a Boolean (True if at least one MDB is created)
    Executes MDB_build several times... (several MDB created)
    '''

    MDB_outputted_flag = False

    pathMDB = os.path.join(options['path_output'],'MDB')
    if not os.path.exists(pathMDB):
        os.makedirs(pathMDB)

    satellite_datasets = wfc.read_satellite_datasets(options['path_output'])

    for s0, setInfo in satellite_datasets.iterrows():
        platform = setInfo['Platform']
        sensor = setInfo['Sensor']
        collection_hash = setInfo['CollectionHash']

        try:
            IDBfile = wfc.listxDBfiles(options,'IDB', target_platform=platform, target_sensor=sensor)[0]
        except:
            raise ValueError('In situ database file for platform "%s" and sensor "%s" is missing. Cannot process MDB.'
                             'Please try re-running the insitu step' % (platform, sensor))
        EDBfiles = wfc.listxDBfiles(options,'EDB', target_platform=platform, target_sensor=sensor, target_collection=collection_hash)

        if len(EDBfiles) > 0:
            MDB_outputted_flag = True

        for EDBfile in EDBfiles:
            MDBfile = os.path.join(pathMDB,os.path.basename(EDBfile).replace('EDB','MDB'))

            MDBfile_exists = wfc.exists_remove_file(MDBfile, options['overwrite_MDB'])

            if not MDBfile_exists:
                wfc.printSpec('Creating MDB file: %s!' % MDBfile)
                MDB_build(IDBfile, EDBfile, MDBfile, options)

            # Create old-formatted MDB
            merge_not_requested = options['MDB_merge_path'] is None or options['MDB_merge_group'] is None
            if options['MDB_old_format'] and merge_not_requested and os.path.exists(MDBfile):
                MDBold_build(MDBfile,options)

    return MDB_outputted_flag

def MDB_plot_specs(MDBfile, options):
    '''
    TODO check function
    Get plot specifications for MDB_plot_spectral_main and MDB_plot_nonSpecrral_main.
    MDBfile: a string, /full/path/to/MDBfile.nc
    options: a dict, the options

    output:
    P: a dictionary, containing the specifications
    '''

    # Open MDB file and extract necessary specs
    MDB = xr.open_dataset(MDBfile, engine='netcdf4', decode_times=False, decode_timedelta=False)

    # Initialise output
    P = {}

    # Extract attributes
    P['setInfo'] = {'Platform': MDB.attrs['satellite_Platform'], 'Sensor': MDB.attrs['satellite_Sensor'],
                    'Processor': MDB.attrs['satellite_Processor'], 'Collection': MDB.attrs['satellite_Collection'],
                    'Level': MDB.attrs['satellite_Level'], 'Resolution': MDB.attrs['satellite_Resolution']}
    P['setInfo']['CollectionHash'] = MDB.attrs.get('satellite_CollectionHash')

    # Update attributes with fileStruct with the attrs_dict and options
    P['setInfo'].update(wfc.fileStruct(P['setInfo'], options))

    # SetIDs found in MDB: this will indicate the colours of the plots.
    grouping0 = ['global'] + wfc.splitS(MDB.attrs['MDB_stats_plots_group'])
    P['grouping'] = {g:{'color_assigned': False} for g in grouping0}

    P['grouping_paths'] = {g: os.path.join(options['path_output'], 'MDB', 'plots_%s' % g) for g in grouping0}

    # Lists of spectral and non-spectral products according to MDB attributes and performance metrics
    P['spectral'] = [prod for prod in wfc.splitS(MDB.satellite_products_spectral) if prod in MDB.products_spectral]
    P['nonSpectral'] = [prod for prod in wfc.splitS(MDB.satellite_products_nonSpectral) if prod in MDB.products_singleBand]

    # Dict of all products, with Rrs always to the front
    P['prods'] = OrderedDict({**{prod: {} for prod in P['spectral'] if prod == 'Rrs'}, **{prod: {} for prod in P['spectral'] + P['nonSpectral'] if prod != 'Rrs'}})

    # "Sources" to be plotted spectrally
    P['sources'] = OrderedDict({'satellite' :'Satellite',
                                'insitu'    :'In Situ'  ,
                                'difference':'diff: Satellite - In Situ'})

    # plot title suffix (essentially same as MDB suffix), will appear as header title of all plots.
    P['plot_title_suffix'] = '_'.join(os.path.basename(MDBfile).split('_')[1:])[:-3]

    # Define match up performance metrics ("stats") to be plotted spectrally, and their units.
    P['stats_spectral_plots'] = {}
    P['stats_spectral_plots']['Absolute_Deviations'] = (['MD', 'MAD', 'LogMD', 'LogMAD', 'MdD', 'MdAD', 'LogMdD', 'LogMdAD'], 'prodUnits')
    P['stats_spectral_plots']['Percentual_Deviations'] = (['MPD', 'MAPD', 'MdPD', 'MdAPD'], 'unitless')
    P['stats_spectral_plots']['Metrologically_Compatible_Fraction'] = (['MCFk1', 'MCFk2', 'MCFk3'], 'unitless')
    P['stats_spectral_plots']['Slope'] = (['slope', 'slope_TS'], 'unitless')
    P['stats_spectral_plots']['Intercept'] = (['intercept', 'intercept_TS'], 'prodUnits')
    P['stats_spectral_plots']['R2'] = (['R2'], 'unitless')

    P['lineStyles'] = [
        (0, ()),
        (0, (5, 5)),
        (0, (1, 3)),
        (0, (5, 3, 1, 3)),
        (0, (10, 5)),
        (0, (1, 5)),
        (0, (5, 2, 1, 2, 1, 2)),
        (0, (3, 5, 1, 5, 1, 5))
    ]

    # Store match up performance metrics values and how they will be printed in the plots.
    stats_info = {}
    stats_info['values'] = 'float'
    stats_info['values_std'] = 'float'
    stats_info['values_str'] = 'object'
    stats_info['pos_x'] = 'float'
    stats_info['pos_y'] = 'float'
    stats_info['fontWeight'] = 'object'

    # stats_options according to EUMETSAT protocol
    stats_options = wfc.config2options(os.path.join(options['path_CODE_HOME'], 'MDB_stats_protocols', options['MDB_stats_protocol']))

    # List of products that should be plotted in log-scale
    prod_logscale = wfc.splitS(stats_options.get('MDB_logscale'))

    # Loop over products fill in values prod_v
    for prod,prod_v in P['prods'].items():

        # If flag is off, plots won't be attempted.
        prod_v['plot_flag_spectral'] = True
        prod_v['plot_flag_singleBand'] = True

        # In situ prod name in MDB
        if prod in P['spectral']:
            insitu_prod = 'insitu_%s_%s_%s' % (prod, P['setInfo']['Platform'], P['setInfo']['Sensor'])
            insitu_prod_unc = 'insitu_%s_unc_%s_%s' % (prod, P['setInfo']['Platform'], P['setInfo']['Sensor'])
        elif prod in P['nonSpectral']:
            insitu_prod = 'insitu_%s' % (prod)
            insitu_prod_unc = 'insitu_%s_unc' % (prod)
            # Do not attempt spectral plot for non-spectral product...
            prod_v['plot_flag_spectral'] = False

        # Satellite prod name in MDB
        satellite_prod = 'satellite_%s_%s' % (prod, MDB.attrs['satellite_%s_central' % prod])
        satellite_prod_unc = 'satellite_%s_%s' % (prod, MDB.attrs['satellite_%s_dispersion' % prod])

        # If either is missing, skip plots
        if (insitu_prod not in MDB) or (satellite_prod not in MDB):
            prod_v['plot_flag_spectral'] = False
            prod_v['plot_flag_singleBand'] = False
            continue

        # Find common available bands between insitu and satellite.
        if prod in P['spectral']:
            # How bands are called in MDB for insitu and satellite
            insitu_bands = 'insitu_%s_%s_%s_bands' % (prod, P['setInfo']['Platform'], P['setInfo']['Sensor'])
            satellite_bands = 'satellite_%s_bands' % prod
            prod_v['commonBands'] = np.intersect1d(MDB[insitu_bands], MDB[satellite_bands])

            # Skip spectral plot if only 1 band in common between insitu and satellite
            if len(prod_v['commonBands']) < 2:
                prod_v['plot_flag_spectral'] = False

            # Select only common bands in MDB (done below)
            insitu_sel = {insitu_bands: prod_v['commonBands']}
            satellite_sel = {satellite_bands: prod_v['commonBands']}
        else:
            # Band dummy "0" for the non-spectral case
            prod_v['commonBands'] = np.array([0])

            # Dummy selection of bands in MDB
            insitu_sel = {}
            satellite_sel = {}

        # Select values from MDB
        prod_v['insitu_values'   ] = MDB[insitu_prod   ].sel(insitu_sel   ).values
        prod_v['satellite_values'] = MDB[satellite_prod].sel(satellite_sel).values

        # Get units and assert whether they coincide between satellite and insitu.
        prod_v['units'] = MDB[insitu_prod].units
        assert (MDB[satellite_prod].units == prod_v['units'])

        # Read insitu uncertainties if existing
        if insitu_prod_unc in MDB:
            prod_v['insitu_values_unc'] = MDB[insitu_prod_unc].sel(insitu_sel).values
        else:
            prod_v['insitu_values_unc'] = np.full(np.shape(prod_v['insitu_values']), np.nan)

        # Read satellite uncertainties
        prod_v['satellite_values_unc'] = MDB[satellite_prod_unc].sel(satellite_sel).values

        # Ensure that prod_values are stored in 2D arrays (N,Nb), N=number of matchups, Nb=number of bands
        for source in ['satellite', 'insitu']:
            for type in ['', '_unc']:
                # Transform:
                # a) (N,) into (1,N) [N>1, case of only one common band or non-spectral product], and
                # b) (Nb,) into (1,Nb) [Nb>1, case of only one match-up and several number of bands]
                # c) (1,) into (1,1) [N=Nb=1, one match-up, one band]
                prod_v['%s_values%s' % (source,type)] = np.atleast_2d(prod_v['%s_values%s' % (source,type)])

                # If falling into cases b or c above, transpose so that bands are falling in second index (c=indistinct)
                if (prod_v['%s_values%s' % (source,type)].shape[0] == 1) and (len(prod_v['commonBands']) == 1):
                    prod_v['%s_values%s' % (source,type)] = prod_v['%s_values%s' % (source,type)].reshape(-1, 1)

        # Keep only bands that do not contain entirely invalid values (NaN for all bands for either insitu or satellite, or both)
        if prod in P['spectral']:
            # Slice 'commonBands' accordingly
            notNansBands = ~(np.all(np.isnan(prod_v['insitu_values']), axis=0) | np.all(np.isnan(prod_v['satellite_values']),axis=0))
            prod_v['commonBands'] = prod_v['commonBands'][notNansBands]

            # commonBandsReduced: plot only for reduced number of bands (mainly for the PACE case)
            spectral_bands_plot = np.array(wfc.splitS(P['setInfo'].get('spectral_bands_plot')), dtype=float)
            if spectral_bands_plot.size>0:
                prod_v['commonBandsReduced'] = np.intersect1d(prod_v['commonBands'], spectral_bands_plot)
            else:
                prod_v['commonBandsReduced'] = prod_v['commonBands']

            # Slice prod values with selected bands
            prod_v['insitu_values'       ] = prod_v['insitu_values'       ][:,notNansBands]
            prod_v['satellite_values'    ] = prod_v['satellite_values'    ][:,notNansBands]
            prod_v['insitu_values_unc'   ] = prod_v['insitu_values_unc'   ][:,notNansBands]
            prod_v['satellite_values_unc'] = prod_v['satellite_values_unc'][:,notNansBands]
        elif prod in P['nonSpectral']:
            # commonBandsReduced: keep dummy band '0'
            prod_v['commonBandsReduced'] = prod_v['commonBands']

        # If no actual matchup found, skip plot
        if len(prod_v['insitu_values']) == 0:
            prod_v['plot_flag_spectral'] = False
            prod_v['plot_flag_singleBand'] = False
            continue

        # Colors of individual spectra:
        #   If only one SetID contained in MDB:
        #    - based on Rrs(560) if available (but common to all products)
        #    - NB: "Based on Rrs if available" because it's set to be the first product in the list P['prods']
        #   If multiple sets: Each set colored differently
        # Color assignment for each matchup pair will be extended to other bands and products
        N = prod_v['insitu_values'].shape[0]
        for group_criterion, group_colors in P['grouping'].items():
            if not group_colors['color_assigned']:
                if group_criterion == 'global':
                    group_colors['name2num'] = {'set': 'set'}
                    # Order spectra according to values in chi2 band (Rrs: 560 nm in EUMETSAT matchup protocols)
                    try:
                        sort_band = int(np.where(prod_v['commonBands'] == float(stats_options['%s_bandChi2' % prod]))[0])
                        sorted_indexes = prod_v['insitu_values'][:, sort_band].argsort()
                    except:
                        # If chi2 band not available, use first available band
                        try:
                            sort_band = 0
                            sorted_indexes = prod_v['insitu_values'][:, sort_band].argsort()
                        except:
                            sorted_indexes = prod_v['insitu_values'].argsort()

                    try:
                        # Sort according to sort_band. All those with NaN will be taken to the end.


                        # Define colorscale.
                        spectra_colors0 = np.array([wave2rgb(w) for w in np.linspace(400, 700, N)])

                        spectra_colors = np.empty_like(spectra_colors0)
                        spectra_colors[sorted_indexes,:] = spectra_colors0

                        # All those with NaN values in sorted_band will be painted in gray.
                        nan_cases = np.sum(np.isnan(prod_v['insitu_values'][:, sort_band]))
                        spectra_colors[(N-nan_cases):N,:] = 0.5

                        group_colors['spectra_colors'] = spectra_colors
                    except:
                        continue

                else:
                    grouping = MDB['grouping_%s' % group_criterion].values
                    grouping_bins = np.atleast_1d(MDB.attrs['grouping_%s_bins' % group_criterion])
                    grouping_bins_names = MDB.attrs['grouping_%s_bins_meanings' % group_criterion].split(' ')
                    grouping_N = MDB.attrs['grouping_%s_bins_N' % group_criterion]

                    spectra_colors0 = [tuple(o[:-1]) for o in plt.cm.turbo(np.linspace(0, 1, grouping_N))]
                    group_colors['spectra_colors_sets'] = {b: m0 for b, m0 in zip(grouping_bins, spectra_colors0)}
                    group_colors['spectra_colors_sets'][-1] = (np.float64(0.5), np.float64(0.5), np.float64(0.5))
                    group_colors['spectra_colors'] = np.array([group_colors['spectra_colors_sets'][g] for g in grouping])


                    group_colors['name2num'] = {name: num for name, num in zip(grouping_bins, grouping_bins_names)}
                    
                group_colors['num2name'] = {v: k for k,v in group_colors['name2num'].items()}

                group_colors['color_assigned'] = True

        # # Sorting
        for s0, source in enumerate(P['sources'].keys()):
            if source in ['insitu','satellite']:
                pass
                # prod_v['%s_values'     % source] = prod_v['%s_values'     % source][sorted_indexes, :]
                # prod_v['%s_values_unc' % source] = prod_v['%s_values_unc' % source][sorted_indexes, :]
            elif source == 'difference':
                # NB: No sorting here! Was already done before ("difference" is the last in an ordered dictionary...)
                prod_v['%s_values'     % source] = prod_v['satellite_values'] - prod_v['insitu_values']
                prod_v['%s_values_unc' % source] = np.sqrt(np.nansum([prod_v['satellite_values_unc'] ** 2, prod_v['insitu_values_unc'] ** 2], axis=0))

        # Keep matchups only if they are not entirely invalid (NaN for all bands for either insitu or satellite, or both)
        notNans = ~(np.all(np.isnan(prod_v['insitu_values']), axis=1) | np.all(np.isnan(prod_v['satellite_values']), axis=1))

        # Slice accordingly...
        prod_v['insitu_values'       ] = prod_v['insitu_values'       ][notNans,:]
        prod_v['satellite_values'    ] = prod_v['satellite_values'    ][notNans,:]
        prod_v['insitu_values_unc'   ] = prod_v['insitu_values_unc'   ][notNans,:]
        prod_v['satellite_values_unc'] = prod_v['satellite_values_unc'][notNans,:]

        # If no actual matchup found, skip plot
        if len(prod_v['insitu_values']) == 0:
            prod_v['plot_flag_spectral'] = False
            prod_v['plot_flag_singleBand'] = False
            continue

        # Keep on slicing.
        prod_v['N'] = prod_v['insitu_values'].shape[0]

        #
        prod_v['spectra_colors'] = {}
        for group_criterion, group_colors in P['grouping'].items():
            prod_v['spectra_colors'][group_criterion] = group_colors['spectra_colors'][notNans,:]


        # Calculate Median and Std
        for s0, source in enumerate(P['sources'].keys()):

            prod_v['%s_median'     % source] = np.nanmedian(prod_v['%s_values'     % source], axis=0)
            prod_v['%s_std'        % source] = np.nanstd(   prod_v['%s_values'     % source], axis=0)

        # log-scale flag
        prod_v['logscale'] = True if prod in prod_logscale else False

        # Determine plot range for each band
        prod_v['plotRangeMin'] = np.zeros((len(prod_v['commonBands']),),dtype=object)
        prod_v['plotRangeMax'] = np.zeros((len(prod_v['commonBands']),),dtype=object)
        for b0, _ in enumerate(prod_v['commonBands']):
            prod_v['plotRangeMin'][b0], prod_v['plotRangeMax'][b0] = MDBplotRange(prod, options, logscale=prod_v['logscale'],
                                                          prod_values     = np.concatenate([prod_v['insitu_values'       ][:,b0],prod_v['satellite_values'    ][:,b0]]).flatten(),
                                                          prod_values_unc = np.concatenate([prod_v['insitu_values_unc'   ][:,b0],prod_v['satellite_values_unc'][:,b0]]).flatten())

        # Get range for spectral plot
        if prod in P['spectral']:
            prod_v['plotRangeMin_spectral'] = np.nanmin(prod_v['plotRangeMin'])
            prod_v['plotRangeMax_spectral'] = np.nanmax(prod_v['plotRangeMax'])

            # Establish same plot range for all bands if requested in options
            if options.get('MDB_plots_%s_same_range_all_bands' % prod):
                prod_v['plotRangeMin'][:] = prod_v['plotRangeMin_spectral']
                prod_v['plotRangeMax'][:] = prod_v['plotRangeMax_spectral']

        prod_v['sets_stats'] = {}

        # Statistics per set (if only one set, only keep general statistics...)
        for group_criterion, group_colors in P['grouping'].items():

            if group_criterion == 'global':
                prod_v['sets_stats'][group_criterion] = OrderedDict([('set', {})])
            else:
                prod_v['sets_stats'][group_criterion] = OrderedDict((k, {}) for k in np.atleast_1d(MDB.attrs['grouping_%s_bins' % group_criterion]))

            for stat_set_name in prod_v['sets_stats'][group_criterion].keys():
                # Statistics (matchup performance metrics): cache and define how they will be printed in the plots.
                prod_v['sets_stats'][group_criterion][stat_set_name] = {'singleBand':{}}

                # Add spectral statistics
                if prod in P['spectral']:
                    prod_v['sets_stats'][group_criterion][stat_set_name]['spectral'] = {}

                # Two types of performance metrics: singleBand (e.g. Median Absolute Difference) and spectral (e.g. Spectral Angle Mapper)
                for stat_type in prod_v['sets_stats'][group_criterion][stat_set_name].keys():

                    # Original list according to the options in MDB_stats_protocols
                    stats0 = wfc.splitS(stats_options['%s_%s' % (prod,stat_type)])

                    # Highlighted metric will appear separate and in bold face, if indicated in MDB_stats_protocols
                    highlightMetric = stats_options.get('highlight_%s' % stat_type)
                    if highlightMetric in stats0:
                        stats0 = [s for s in stats0 if s != highlightMetric] + [highlightMetric]

                    # Metrics will be stored in pandas Dataframes indexed according to bands:
                    # A dummy band "spectral" will be created for spectral metrics
                    if stat_type == 'spectral':
                        bands0 = ['spectral']
                        bands0_str = None
                    elif stat_type == 'singleBand':
                        bands0 = prod_v['commonBands']
                        bands0_str = [str(float(b)) for b in bands0]

                    # Initialise dataframes for the product metrics according to stat_info (e.g. position in the plots, values, strings)
                    prod_v['sets_stats'][group_criterion][stat_set_name][stat_type] = OrderedDict({stat_info: pd.DataFrame(index=bands0, columns=stats0, dtype=stat_info_dtype) for stat_info, stat_info_dtype in stats_info.items()})

                    # Loop over the list of statistics.
                    for stat_num, stat in enumerate(stats0):

                        # Define how to extract the statistics from the given MDB data array
                        if stat_type == 'spectral' or prod in P['nonSpectral']:
                            prod_sel = prod
                        else:
                            prod_sel = ['%s_%s' % (prod, band) for band in bands0_str]

                        # Get values
                        values0 = MDB['matchup_statistics_%s_%s_%s' % (stat_type, group_criterion, stat_set_name)].sel({'products_%s' % stat_type: prod_sel,'statistics_%s' % stat_type: stat}).values

                        # Transform to array if needed
                        values0 = np.atleast_1d(values0)

                        # Determine significant figures to show up in the plot's info.
                        if stat in ['N', 'Nbands']:
                            values0 = values0.astype('int')
                            prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['values_str'][stat] = ['%s=%i' % (stat, value) for value in values0]
                        elif stat + '_std' in MDB['matchup_statistics_%s_%s_%s' % (stat_type, group_criterion, stat_set_name)]['statistics_%s' % stat_type]:
                            values0_std = MDB['matchup_statistics_%s_%s_%s' % (stat_type, group_criterion, stat_set_name)].sel({'products_%s' % stat_type: prod_sel, 'statistics_%s' % stat_type: stat + '_std'}).values
                            prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['values_std'][stat] = values0_std

                            values0_std = np.atleast_1d(values0_std)
                            values0_std_format = [np.format_float_positional(v, precision=2, unique=False, fractional=False, trim='-') for v in values0_std]
                            values0_decimal_places = [len(v.split('.')[1]) if '.' in  v else 0 for v in values0_std_format]
                            values0_format = ['{:.{}f}'.format(v, dp) for v, dp in zip(values0,values0_decimal_places)]
                            values0_std_format = ['{:.{}f}'.format(v, dp) for v, dp in zip(values0_std,values0_decimal_places)]
                            prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['values_str'][stat] = ['%s=%s%s%s' % (stat, v, r'$\pm$', vstd) if v!='nan' else ('%s=%s' % (stat,'NA')) for v,vstd in zip(values0_format,values0_std_format)]
                        else:
                            prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['values_str'][stat] = ['%s=%s' % (stat, float('%.2g' % v)) if v!='nan' else ('%s=%s' % (stat,'NA')) for v in values0]

                        # Store numeric values
                        prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['values'][stat] = values0

                        # Specific placing and bolding for "highlighted metrics"
                        dsHL, weightHL = (0.04, 'bold') if stat == highlightMetric else (0, None)

                        # Position and bolding stored to dataframe
                        prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['pos_x'][stat] = 1
                        prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['pos_y'][stat] = 0.71 - 0.04 * stat_num - dsHL
                        prod_v['sets_stats'][group_criterion][stat_set_name][stat_type]['fontWeight'][stat] = weightHL

        # Establish plot ranges for the stat groups
        if prod_v['plot_flag_spectral']:
            for stat_plot,stat_plot_specs in P['stats_spectral_plots'].items():

                for group_criterion in P['grouping'].keys():

                    stat_values = []
                    stat_values_unc = []

                    for stat_set_name in prod_v['sets_stats'][group_criterion].keys():
                        stat_set_values     = prod_v['sets_stats'][group_criterion][stat_set_name]['singleBand']['values'    ]
                        stat_set_values_unc = prod_v['sets_stats'][group_criterion][stat_set_name]['singleBand']['values_std']

                        column_select = [col for col in stat_set_values.columns if col in stat_plot_specs[0]]

                        if len(column_select) == 0:
                            continue

                        stat_values     = stat_values     + [stat_set_values[    column_select].values.flatten()]
                        stat_values_unc = stat_values_unc + [stat_set_values_unc[column_select].values.flatten()]

                    stat_values = np.concatenate(stat_values)
                    stat_values_unc = np.concatenate(stat_values_unc)

                    rm, rM = MDBplotRange('%s_%s' % (prod, stat_plot), options,prod_values = stat_values,prod_values_unc = stat_values_unc)

                    spg = '%s_%s' % (stat_plot, group_criterion)
                    prod_v['plotRangeMin_%s' % spg] = rm
                    prod_v['plotRangeMax_%s' % spg] = rM

        # Compose the names and full paths of the MDB plots (spectral plots)
        if prod_v['plot_flag_spectral']:

            # Store paths here
            prod_v['paths_spectral'] = {}
            for group_criterion in P['grouping'].keys():
                prod_v['paths_spectral'][group_criterion] = {}
                # Common name to all
                path0 = os.path.join(P['grouping_paths'][group_criterion], '%s_AllBands_01_Spectra_%s.png' % (prod, P['plot_title_suffix']))

                # Spectral plots of insitu, satellite, and difference
                for s0, source in enumerate(P['sources'].keys()):
                    prod_v['paths_spectral'][group_criterion]['01_%s' % source] = path0.replace('_01_Spectra', '_01_Spectra_%i_%s' % (s0, source))

                # Scatter plot of all bands
                prod_v['paths_spectral'][group_criterion]['02'] = os.path.join(P['grouping_paths'][group_criterion], '%s_AllBands_02_Scatter_%s.png' % (prod, P['plot_title_suffix']))

                # Spectral plot of single band metrics
                for p0, plotType in enumerate(P['stats_spectral_plots'].keys()):
                    pNum = '%02d' % (p0+3)
                    prod_v['paths_spectral'][group_criterion]['%s_%s' % (pNum,plotType)] = os.path.join(P['grouping_paths'][group_criterion], '%s_AllBands_%s_%s_%s.png' % (prod, pNum, plotType, P['plot_title_suffix']))

        # Compose the names and full paths of the MDB plots (single band plots)
        if prod_v['plot_flag_singleBand']:

            # Store paths here
            prod_v['paths_singleBand'] = {}
            for group_criterion in P['grouping'].keys():
                prod_v['paths_singleBand'][group_criterion] = {}
                # Loop over bands
                for band in prod_v['commonBandsReduced']:
                    if band != 0:
                        prod_band = '%s_%s' % (prod,float(band))
                    else:
                        # Avoid including band in name if dummy value "0" was used.
                        prod_band = prod
                    prod_v['paths_singleBand'][group_criterion][prod_band] = os.path.join(P['grouping_paths'][group_criterion], '%s_%s.png' % (prod_band, P['plot_title_suffix']))

    # Close MDB to avoid issues....
    MDB.close()
    return P

def MDB_plot_spectral_main(P, options):
    '''
    TODO check function
    Plots of spectral products (e.g. Rrs) available in "P" following "options", including:
     - All insitu, satellite and "insitu - satellite" spectra
     - Scatter plot containing all common insitu/satellite bands
     - Spectral plots of single band metrics (e.g. RMSE, slope, intercept) across all matching bands
    NB: Spectral plots will not be produced if only a single matching band exists between insitu and satellite spectra.

    P: A dictionary, containing all the plot specifications and values to be plotted (the output to "MDB_plot_specs")
    options: a dictionary, the options.
    '''

    # Loop over the products
    for prod,prod_v in P['prods'].items():

        # Skip if plot flag is OFF
        if not prod_v['plot_flag_spectral']:
            continue

        for group_criterion in P['grouping'].keys():

            path_group = P['grouping_paths'][group_criterion]
            if not os.path.exists(path_group):
                os.mkdir(path_group)


            # Get product statistics
            stats_spectral   = prod_v['sets_stats']['global']['set']['spectral']
            stats_singleBand = prod_v['sets_stats']['global']['set']['singleBand']

            # Plot set 1: Spectral plots of all insitu and satellite spectra (and differences) in matching bands
            for source,source_label in P['sources'].items():

                # Get path, check whether file exists (remove old if requested)
                pathPlot = prod_v['paths_spectral'][group_criterion]['01_%s' % source]
                pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])
                if pathPlot_exists:
                    continue
                wfc.printSpec('Creating MDB plot: %s' % pathPlot)

                # Initialise figure
                fig, ax = plt.subplots(figsize=(10, 10), dpi=300)

                # Plot values and uncertainty "envelopes" (shaded areas)
                for s0 in range(prod_v['N']):

                    # Remove NaN to avoid holes in envelopes
                    notNansBandsScan = ~ np.isnan(prod_v['%s_values' % source][s0,:])
                    ax.plot(prod_v['commonBands'][notNansBandsScan], prod_v['%s_values' % source][s0,notNansBandsScan], color=prod_v['spectra_colors'][group_criterion][s0], lw=1,alpha=0.7,zorder=2)
                    ax.fill_between(prod_v['commonBands'][notNansBandsScan],
                                     prod_v['%s_values' % source][s0,notNansBandsScan] - prod_v['%s_values_unc' % source][s0,notNansBandsScan],
                                     prod_v['%s_values' % source][s0,notNansBandsScan] + prod_v['%s_values_unc' % source][s0,notNansBandsScan],
                                     color=prod_v['spectra_colors'][group_criterion][s0], edgecolor=None, alpha=0.1,zorder=1)

                # Plot median and median+/-std
                notNansBands = np.any(~ np.isnan(prod_v['%s_values' % source]), axis=0)
                ax.plot(prod_v['commonBands'][notNansBands], prod_v['%s_median' % source][notNansBands],'-k',label=source_label + ': Median',lw=3)
                ax.plot(prod_v['commonBands'][notNansBands], prod_v['%s_median' % source][notNansBands]+prod_v['%s_std' % source][notNansBands],'--k',label=source_label + ': Median '+r'$\pm$'+' Std',lw=2)
                ax.plot(prod_v['commonBands'][notNansBands], prod_v['%s_median' % source][notNansBands]-prod_v['%s_std' % source][notNansBands],'--k',lw=2)

                # Collection info
                for atr0,atr in enumerate(['Platform','Sensor','Level','Resolution','Processor','Collection']):
                    ax.text(1, 0.99-0.04 * atr0, '%s=%s' % (atr,P['setInfo'][atr]), ha='left', va='top', fontsize=20, transform=ax.transAxes)

                # Print spectral statistics to a side
                for stat in  list(stats_spectral['values'].columns):
                    pos_x = stats_spectral['pos_x'][stat].values[0]
                    pos_y = stats_spectral['pos_y'][stat].values[0]
                    values_str = stats_spectral['values_str'][stat].values[0]
                    fontWeight = stats_spectral['fontWeight'][stat].values[0]
                    ax.text(pos_x,pos_y,values_str, ha='left', va='top', fontsize=20,transform=ax.transAxes, weight=fontWeight)

                # Legend and title, labels, plot range, etc
                ax.plot(ax.set_xlim(), np.array([0, 0]), '--', color=(0.5,0.5,0.5))
                ax.plot(np.nan, np.nan, '-ok', label=source_label)
                if group_criterion != 'global':
                    for group,color in P['grouping'][group_criterion]['spectra_colors_sets'].items():
                        group_label=P['grouping'][group_criterion]['name2num'].get(group)
                        if group_label:
                            N_set = wfc.arr2scalar(prod_v['sets_stats'][group_criterion][group]['spectral']['values_str']['N'])
                            ax.plot(np.nan, np.nan, '-o',c=color, label='%s (%s)' % (group_label, N_set))
                ax.legend(fontsize=14)
                ax.set_title(P['plot_title_suffix'],fontsize=20)
                if source != 'difference':
                    ax.set_ylim(prod_v['plotRangeMin_spectral'], prod_v['plotRangeMax_spectral'])
                ax.tick_params(axis='x', rotation=35)
                ax.set_ylabel('%s [%s]' % (prod,prod_v['units']),fontsize=20)
                ax.set_xlabel('Wavelength [nm]',fontsize=20)

                # Save and close fig
                fig.savefig(pathPlot, bbox_inches='tight',dpi=fig.dpi)
                plt.close(fig); del fig, ax

            # Plot set 02: Scatter plot of all bands
            # Get path, check whether file exists (remove old if requested)
            if group_criterion == 'global':
                pathPlot = prod_v['paths_spectral'][group_criterion]['02']
                pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])
                if not pathPlot_exists:
                    wfc.printSpec('Creating MDB plot: %s' % pathPlot)

                    # Initialise figure
                    fig, ax = plt.subplots(figsize=(10, 10), dpi=300)

                    # Plot only for a reduced set of bands
                    for band in prod_v['commonBandsReduced']:
                        b = wfc.arr2scalar(np.where(prod_v['commonBands'] == band)[0])
                        ax.errorbar(prod_v['insitu_values'][:,b],
                                     prod_v['satellite_values'][:,b],
                                     xerr=prod_v['insitu_values_unc'][:,b],
                                     yerr=prod_v['satellite_values_unc'][:,b], fmt="or",
                                     markersize=5,
                                     linewidth=2,
                                     color=np.array(wave2rgb(band)),
                                     label=str(band))

                    # Collection info
                    for atr0, atr in enumerate(['Platform','Sensor','Level','Resolution','Processor','Collection']):
                        ax.text(1, 0.99 - 0.04 * atr0, '%s=%s' % (atr, P['setInfo'][atr]), ha='left', va='top',fontsize=20, transform=ax.transAxes)

                    # Print spectral statistics to a side
                    for stat in list(stats_spectral['values'].columns):
                        pos_x = stats_spectral['pos_x'][stat].values[0]
                        pos_y = stats_spectral['pos_y'][stat].values[0]
                        values_str = stats_spectral['values_str'][stat].values[0]
                        fontWeight = stats_spectral['fontWeight'][stat].values[0]
                        ax.text(pos_x, pos_y, values_str, ha='left', va='top', fontsize=20, transform=ax.transAxes, weight=fontWeight)

                    # Set log scale
                    if prod_v['logscale']:
                        plt.xscale('log')
                        plt.yscale('log')

                    # Legend and title, labels, plot range, etc
                    ax.legend(fontsize=14)
                    xMin = prod_v['plotRangeMin_spectral']; xMin = None if np.isnan(xMin) else xMin
                    xMax = prod_v['plotRangeMax_spectral']; xMax = None if np.isnan(xMax) else xMax
                    ax.set_xlim(xMin, xMax)
                    ax.set_ylim(xMin, xMax)
                    ax.tick_params(axis='x', rotation=35)
                    ax.set_title(P['plot_title_suffix'],fontsize=20)
                    ax.plot(np.array([prod_v['plotRangeMin'], prod_v['plotRangeMax']]), np.array([prod_v['plotRangeMin'], prod_v['plotRangeMax']]), '--k', linewidth=1)
                    ax.set_ylabel('Satellite %s [%s]' % (prod, prod_v['units']), fontsize=20)
                    ax.set_xlabel('In situ %s [%s]'   % (prod, prod_v['units']), fontsize=20)

                    # Save and close fig
                    fig.savefig(pathPlot, bbox_inches='tight',dpi=fig.dpi)
                    plt.close(fig); del fig, ax

            # Plot sets: single band statistics (e.g. RMSE) plotted spectrally across common bands
            for p0, (stat_plot, stat_plot_units) in enumerate(P['stats_spectral_plots'].items()):
                # If stat_plot was skipped for whatever reason in MDB_plot_specs, then skip plot
                spg = '%s_%s' % (stat_plot, group_criterion)
                if prod_v.get('plotRangeMin_%s' % spg) is None:
                    continue

                # Get path, check whether file exists (remove old if requested)
                pathPlot = prod_v['paths_spectral'][group_criterion]['%02d_%s' % (p0 + 3, stat_plot)]
                pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])
                if pathPlot_exists:
                    continue
                wfc.printSpec('Creating MDB plot: %s' % pathPlot)

                # Stats in stat_plot, and color to be used for plotting
                plotStats = [stat for stat in stats_singleBand['values'] if stat in stat_plot_units[0]]
                plotStats_Line = P['lineStyles'][:len(plotStats)]

                # Initialise figure
                fig, ax = plt.subplots(figsize=(10, 10), dpi=300)

                # Leave global stats to the end so that they are plotted in the foreground.
                sets_stats = [(group_criterion,k) for k in prod_v['sets_stats'][group_criterion].keys()]
                if group_criterion != 'global':
                    sets_stats = sets_stats + [('global', 'set')]

                for s0,set_stat in enumerate(sets_stats):

                    N_set = wfc.arr2scalar(prod_v['sets_stats'][set_stat[0]][set_stat[1]]['spectral']['values_str']['N'])
                    if set_stat[0] == 'global':
                        col = 'k'
                        lw = 3
                        for stat, stat_line in zip(plotStats, plotStats_Line):
                            ax.plot(np.nan, np.nan, c=col, label='%s: %s (%s)' % ('Global ', stat, N_set), linestyle=stat_line, lw=lw)
                    else:
                        col = P['grouping'][group_criterion]['spectra_colors_sets'][set_stat[1]]
                        set_name = P['grouping'][group_criterion]['name2num'][set_stat[1]]
                        lw = 1
                        ax.plot(np.nan, np.nan, c=col, label='%s: (%s)' % (set_name, N_set), lw=lw)

                    for stat,stat_line in zip(plotStats,plotStats_Line):
                        y = prod_v['sets_stats'][set_stat[0]][set_stat[1]]['singleBand']['values'][stat].values
                        y_unc = prod_v['sets_stats'][set_stat[0]][set_stat[1]]['singleBand']['values_std'][stat].values
                        ax.plot(prod_v['commonBands'],y,c=col, linestyle=stat_line, lw=lw, zorder=2*s0+2)
                        ax.fill_between(prod_v['commonBands'], y - y_unc, y + y_unc, color=col, edgecolor=None, alpha=0.2, zorder=2*s0+1)

                # Legend and title, labels, plot range, etc
                spg = '%s_%s' % (stat_plot, group_criterion)
                xMin = prod_v['plotRangeMin_%s' % spg]; xMin = None if np.isnan(xMin) else xMin
                xMax = prod_v['plotRangeMax_%s' % spg]; xMax = None if np.isnan(xMax) else xMax
                ax.set_ylim(xMin, xMax)
                if 'Deviations' in stat_plot:
                    ax.plot(ax.set_xlim(),np.array([0,0]),'--k')
                if 'Metrologically_Compatible_Fraction' in stat_plot:
                    ax.plot(ax.set_xlim(),np.array([0,0]),'--k')
                    ax.plot(ax.set_xlim(),np.array([1,1]),'--k')
                ax.legend(fontsize=14)
                ax.set_title(P['plot_title_suffix'],fontsize=20)
                ax.tick_params(axis='x', rotation=35)
                stat_plot_units_prod = stat_plot_units[1].replace('prodUnits',prod_v['units'])
                ax.set_ylabel('%s: %s [%s]' % (prod,stat_plot.replace('_',' '),stat_plot_units_prod),fontsize=20)
                ax.set_xlabel('Wavelength [nm]',fontsize=20)

                # Save and close fig
                fig.savefig(pathPlot, bbox_inches='tight',dpi=fig.dpi)
                plt.close(fig); del fig, ax

def MDB_plot_nonSpectral_main(P,options):
    '''
    TODO check function
    Create scatter plots of non spectral products (e.g. tsm) and single bands of spectral products (e.g. Rrs_560)

    P: A dictionary, containing all the plot specifications and values to be plotted (the output to "MDB_plot_specs")
    options: a dictionary, the options.
    '''

    # Loop over the products
    for prod,prod_v in P['prods'].items():

        # Skip if plot flag is OFF
        if not prod_v['plot_flag_singleBand']:
            continue

        # Get product statistics
        for group_criterion in P['grouping'].keys():

            path_group = P['grouping_paths'][group_criterion]
            if not os.path.exists(path_group):
                os.mkdir(path_group)

            # Get product statistics
            stats_singleBand = prod_v['sets_stats']['global']['set']['singleBand']

            # Loop over the product bands
            for band in prod_v['commonBandsReduced']:

                # Select band (band=0 corresponds to non-spectral products)
                if band != 0:
                    b    = wfc.arr2scalar(np.where(prod_v['commonBands'       ] == band)[0])
                    bRed = wfc.arr2scalar(np.where(prod_v['commonBandsReduced'] == band)[0])
                    prod_band = '%s_%s' % (prod, float(band))
                else:
                    b    = 0
                    bRed = 0
                    prod_band = prod


                pathPlot = prod_v['paths_singleBand'][group_criterion][prod_band]
                pathPlot_exists = wfc.exists_remove_file(pathPlot,options['overwrite_PNG'])
                if pathPlot_exists:
                    continue
                wfc.printSpec('Creating MDB plot: %s' % pathPlot)


                fig, ax = plt.subplots(figsize=(10, 10), dpi=300)

                for s0 in range(prod_v['N']):
                    ax.errorbar(prod_v['insitu_values'][s0, b],
                                 prod_v['satellite_values'][s0, b],
                                 xerr=prod_v['insitu_values_unc'][s0, b],
                                 yerr=prod_v['satellite_values_unc'][s0, b], fmt="or",
                                 markersize=5,
                                 linewidth=2,
                                 alpha=0.5,
                                 color=prod_v['spectra_colors'][group_criterion][s0])

                # 1:1 line
                ax.plot(np.array([prod_v['plotRangeMin'][bRed],prod_v['plotRangeMax'][bRed]]),
                         np.array([prod_v['plotRangeMin'][bRed],prod_v['plotRangeMax'][bRed]]),'-k',linewidth=1)
                if prod_v['logscale']:
                    linearFitGrid = np.logspace(np.log10(prod_v['plotRangeMin'][bRed]), np.log10(prod_v['plotRangeMax'][bRed]),num=50)
                else:
                    linearFitGrid = np.array([prod_v['plotRangeMin'][bRed], prod_v['plotRangeMax'][bRed]])

                # Standard least squares plotting
                slope = stats_singleBand['values'].loc[band,'slope']
                intercept = stats_singleBand['values'].loc[band,'intercept']
                ax.plot(linearFitGrid, slope * linearFitGrid + intercept   , '--k', linewidth=1,label='Linear fit (Least Squares)')

                # Theil Sen linear regressor plotting
                slope_TS = stats_singleBand['values'].loc[band,'slope_TS']
                intercept_TS = stats_singleBand['values'].loc[band,'intercept_TS']
                ax.plot(linearFitGrid, slope_TS * linearFitGrid + intercept_TS, '-.k', linewidth=1,label='Linear fit (Theil-Sen)')

                # Collection info
                for atr0,atr in enumerate(['Platform','Sensor','Level','Resolution','Processor','Collection']):
                    ax.text(1, 0.99-0.04 * atr0, '%s=%s' % (atr,P['setInfo'][atr]), ha='left', va='top', fontsize=20, transform=ax.transAxes)

                # Print spectral statistics to a side
                for stat in list(stats_singleBand['values'].columns):
                    pos_x = stats_singleBand['pos_x'].loc[band,stat]
                    pos_y = stats_singleBand['pos_y'].loc[band,stat]
                    values_str = stats_singleBand['values_str'].loc[band,stat]
                    fontWeight = stats_singleBand['fontWeight'].loc[band,stat]
                    ax.text(pos_x, pos_y, values_str, ha='left', va='top', fontsize=20, transform=ax.transAxes,
                             weight=fontWeight)

                # Set log scale
                if prod_v['logscale']:
                    ax.set_xscale('log')
                    ax.set_yscale('log')

                # Legend and title, labels, plot range, etc
                if group_criterion != 'global':
                    for group,color in P['grouping'][group_criterion]['spectra_colors_sets'].items():
                        group_label=P['grouping'][group_criterion]['name2num'].get(group)
                        if group_label:
                            N_set = prod_v['sets_stats'][group_criterion][group]['singleBand']['values_str']['N'][band]
                            ax.plot(np.nan, np.nan, '-o',c=color, label='%s (%s)' % (group_label, N_set))
                ax.set_title(P['plot_title_suffix'], fontsize=20)
                xMin = prod_v['plotRangeMin'][bRed]; xMin = None if np.isnan(xMin) else xMin
                xMax = prod_v['plotRangeMax'][bRed]; xMax = None if np.isnan(xMax) else xMax
                ax.set_xlim(xMin, xMax)
                ax.set_ylim(xMin, xMax)
                ax.tick_params(axis='x', rotation=35)
                ax.set_ylabel('Satellite %s [%s]' % (prod_band,prod_v['units']),fontsize=20)
                ax.set_xlabel('In situ %s [%s]'   % (prod_band,prod_v['units']),fontsize=20)
                ax.legend(fontsize=14)

                # Save and close fig
                fig.savefig(pathPlot, bbox_inches='tight',dpi=fig.dpi)
                plt.close(fig); del fig, ax

def MDB_plot_quality_flags_main(MDBfile, options):
    '''
    TODO check function
    Plot satellite quality flag and matchup screening prevalences in MDB
    MDBfile: a string, /full/path/to/MDB/file
    options: a dictionary, the config options of the run
    '''

    # Plots: create directory
    pathPlotFlags = os.path.join(options['path_output'], 'MDB', 'quality_flags_screening')
    pathPlotFlags_exists = wfc.exists_remove_file(pathPlotFlags, False, verbose=False)
    if not pathPlotFlags_exists:
        os.mkdir(pathPlotFlags)

    # Open MDB file
    MDB = xr.open_dataset(MDBfile, engine='netcdf4', decode_times=False, decode_timedelta=False)

    subtitle = '%s = %s' % (MDB.attrs['satellite_CollectionHash'], ', '.join([MDB.attrs['satellite_%s' % atr] for atr in ['Sensor', 'Processor', 'Level', 'Resolution', 'Collection']]))

    # Extract necessary specs from MDB
    winSize = MDB.attrs['satellite_winSize']
    N = len(MDB.matchup_id_all)

    # Flag prevalence
    flags_prevalence = MDB['satellite_flags_prevalence_global_set']
    flags_list = flags_prevalence.flag_meanings.split(' ')

    # Check which flags are applied to which product according to extraction protocol
    prods = wfc.splitS(MDB.attrs['satellite_products_spectral']) + wfc.splitS(MDB.attrs['satellite_products_nonSpectral'])

    # Plot title
    plotTitle = '_'.join(os.path.basename(MDBfile).split('_')[1:])[:-3]

    # flags_prods = OrderedDict({flag: ', '.join([prod for prod in prods if flag in MDB['satellite_%s' % prod].flags_protocol.split(' ')]) for flag in flags_list})
    # # Plot flag prevalence for each flag considered by the extraction protocol (considering all products)
    # for fNum, flag_prods in enumerate(flags_prods.items()):
    #
    #     flag, prods = flag_prods
    #
    #     pathPlot = os.path.join(pathPlotFlags, 'flags_%s_%s.png' % (wfc.flag2file_name(flag), plotTitle))
    #     pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])
    #
    #     if pathPlot_exists:
    #         continue
    #
    #     wfc.printSpec('Creating MDB plot: %s' % pathPlot)
    #
    #     # Bar plot
    #     fig = plt.figure(figsize=(10, 10), dpi=300)
    #     bars = plt.bar(range((winSize**2) +1), flags_prevalence[fNum, :])
    #     plt.bar_label(bars, fontsize=20)
    #     plt.plot(np.nan, np.nan, '-b', label=flag)
    #     plt.xlim(-0.5, (winSize**2) +1)
    #     plt.legend(fontsize=20)
    #     plt.ylim(0, N * 1.1)
    #     plt.title('%s\nApplied to: %s' % (plotTitle,prods), fontsize=20)
    #     plt.ylabel('Occurrences (N=%s)' % (N,), fontsize=20)
    #     plt.xlabel('Number of flagged pixels within macropixel', fontsize=20)
    #     plt.savefig(pathPlot, bbox_inches='tight', dpi=fig.dpi)
    #     plt.clf(); plt.close()

    # Plot overall prevalence of flags (all plotted together)
    pathPlot = os.path.join(pathPlotFlags, 'flags_0_Overall_%s.png' % (plotTitle))
    pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])

    if not pathPlot_exists:
        wfc.printSpec('Creating MDB plot: %s' % pathPlot)

        colors = np.zeros((winSize ** 2 + 1, 3))
        colors[:, 0] = np.linspace(0, 1, winSize ** 2 + 1)
        colors[:, 1] = np.flip(colors[:, 0])

        # Plot stacked bar chart
        fig, ax = plt.subplots(figsize=(10, 10), dpi=300)
        bottom = np.zeros(len(flags_list))  # Start stacking from zero

        # Label in plot (only shown at endpoints)
        for pix in range(winSize ** 2 + 1):
            if (pix == 0) or (pix == winSize ** 2):
                labelStr = '%s flagged pixels' % pix
            else:
                labelStr = '_'
            ax.bar(flags_list, flags_prevalence.values[:, pix], label=labelStr, color=colors[pix, :], bottom=bottom)
            bottom += flags_prevalence.values[:, pix]  # Stack bars

        # Formatting
        ax.set_ylabel('Occurrences (N=%s)' % (N,), fontsize=20)
        ax.set_ylim(0, N)
        ax.legend(title='Nr. of flagged pixels', fontsize=20)
        ax.xaxis.tick_top()
        ticks = ax.get_yticks()
        ax.set_yticks(ticks)
        ax.set_yticklabels((N-ticks).astype(int))
        ax.set_ylim(0, N)
        ax.set_title('%s\n%s' % (plotTitle,subtitle), fontsize=20)
        ax.tick_params(axis='x', rotation=90, labelsize=12)
        fig.savefig(pathPlot, bbox_inches='tight', dpi=fig.dpi)
        plt.close(fig); del fig, ax

    # Matchup screening: Pie chart
    pathPlot = os.path.join(pathPlotFlags, 'flags_1_macropixel_screening_%s.png' % (plotTitle))
    pathPlot_exists = wfc.exists_remove_file(pathPlot, options['overwrite_PNG'])

    if not pathPlot_exists:
        wfc.printSpec('Creating MDB plot: %s' % pathPlot)

        flags_macropixel = MDB['satellite_macropixel_screening_prevalence_global_set']

        sizes = flags_macropixel.values.copy()
        labels = ['%s\n%s out of %s' % (l, s, N) for l, s in zip(flags_macropixel.flag_meanings.split(' '), sizes) if s>0]

        specColors = np.array([wave2rgb(w) for w in np.linspace(400, 700, len(sizes))])
        specColors = specColors[sizes>0,:]

        sizes = sizes[sizes>0]

        fig, ax = plt.subplots(figsize=(10, 10), dpi=300)
        ax.pie(sizes, labels=labels, autopct='%1.1f%%', colors=specColors, textprops={'fontsize': 20})
        ax.set_title('%s\n%s' % (plotTitle,subtitle), fontsize=20)
        fig.savefig(pathPlot, bbox_inches='tight', dpi=fig.dpi)
        plt.close(fig); del fig, ax

    MDB.close()

    return

def preprocess_band(band):
    '''
    Preprocess a band: Replace NaNs with 0 and set negative values to 0.
    Clip and Normalize a band: Clip to 5th and 95th percentiles, then normalize.

    param band: a np.array containing the Rrs (or other radiometrical quantities) to be assigned

    output
    band: preprocessed and clipped.
    '''

    #Convert xarray DataArray to numpy array for processing
    band = np.nan_to_num(band,nan=0)
    band[band<0] = 0

    band_min, band_max =  np.percentile(band,5), np.percentile(band,95)
    band_clipped = np.clip(band, band_min, band_max)
    normalized_band = (band_clipped - band_min) / (band_max - band_min)

    return normalized_band

def MDB_plot_RGB_main(MDBfile, options, RGBplot=True):
    '''
    Create plots for RGB where information of three bands is included, e.g. red, green, blue and Rrs for insitu
    and satellite with information of all bands.
    :param MDBfile: /full/path/to/MDB.nc
    :param options: dictionary, containing the info of the config file.
    :return: (nothing)
    RGB and Rrs plot for insitu and satellite bands will be created and stored under path_output/MDB for each match up.
    '''

    # Open MDB file and extract necessary specs
    MDB = xr.open_dataset(MDBfile, engine='netcdf4', decode_times=False, decode_timedelta=False)
    setID      = MDB.attrs['satellite_SetID']
    platform   = MDB.attrs['satellite_Platform']
    sensor     = MDB.attrs['satellite_Sensor']
    level      = MDB.attrs['satellite_Level']
    processor  = MDB.attrs['satellite_Processor']
    collection = MDB.attrs['satellite_Collection']
    collecHash = MDB.attrs['satellite_CollectionHash']
    protocol   = MDB.attrs['satellite_protocol']

    # Calculate boundaries for zooming in
    winSize = int(MDB.satellite_winSize)

    # Extract attributes
    setInfo = {'Platform': platform,'Sensor': sensor,'Processor': processor,'Level': level}

    # Call fileStruct with the attrs_dict and options
    FS = wfc.fileStruct(setInfo, options)

    # Extract red, green, and blue band names from FS
    try:
        red_band_name   = FS['RGB_red']
        green_band_name = FS['RGB_green']
        blue_band_name  = FS['RGB_blue']
    except:
        wfc.printSpec('RGB plots not supported for %s' % ', '.join(setInfo.values()))
        RGBplot = False

    # RGB not available for option download_extract_delete´
    if options['satellite_download_option'] == 'download_extract_delete':
        RGBplot = False

    # Create output directory 'matchup-by-matchup'
    pathMbyM = os.path.join(options['path_output'],'MDB','matchup-by-matchup')
    if not os.path.exists(pathMbyM):
        os.makedirs(pathMbyM)

    # Where original imagery is (or "may be") stored.
    satellite_datasets = buildSatelliteDatasets.buildSatelliteDatasets(options, save_flag=False)
    satellite_datasets = satellite_datasets.loc[satellite_datasets['CollectionHash'] == collecHash,:]

    pathSatData_suffix_options = ['_%s' % satellite_datasets['Collection'     ].values[0],
                                  '_%s' % satellite_datasets['CollectionAlias'].values[0],
                                  '_%s' % satellite_datasets['CollectionHash' ].values[0],
                                  '']

    satellite_data_path = None
    for suffOpt in pathSatData_suffix_options:
        satellite_data_path = options.get('satellite_path-to-SatData' + suffOpt)
        if satellite_data_path:
            break


    # Iterate along matchups
    for mu in MDB.matchup_id:

        # Do not plot if time_not_closest flag is raised
        flag_list = MDB['satellite_flags_macropixel'].flag_meanings.split(' ')
        if 'time_not_closest' in flag_list:
            if len(MDB['satellite_flags_macropixel'].flag_masks) == 1:
                bit = 1
            else:
                bit = [b for b0,b in enumerate(MDB['satellite_flags_macropixel'].flag_masks) if flag_list[b0] == 'time_not_closest'][0]
            flagged_tint = bool(MDB['satellite_flags_macropixel'].sel({'matchup_id_all': mu}).values & bit > 0)
            if flagged_tint:
                continue

        insitu_station = MDB['insitu_station'].sel({'matchup_id':mu}).values

        pathPlot = os.path.join(pathMbyM,'matchupID_%s_station_%s_%s_%s_%s_%s_%s_%s_%ix%i_Rrs.png' % (
                                    mu.values,insitu_station,platform,
                                    sensor,level,processor,collection,protocol,winSize,winSize))

        pathPlot2 = os.path.join(pathMbyM,'matchupID_%s_station_%s_%s_%s_%s_%s_%s_%s_%ix%i_RGB.png' % (
                                    mu.values,insitu_station,platform,
                                    sensor,level,processor,collection,protocol,winSize,winSize))

        if os.path.exists(pathPlot) and os.path.exists(pathPlot2):
            wfc.printSpec('MDB plots already exist: %s and %s' % (os.path.basename(pathPlot),os.path.basename(pathPlot2)))
            continue

        # Get name of original PDU from MDB
        PDU = str(MDB['satellite_SatData_name'].sel({'matchup_id':mu}).values)
        PDUfile = os.path.join(satellite_data_path,PDU)

        # Rrs in the small window
        Rrs_satellite_window = MDB['satellite_Rrs'].sel({'matchup_id':mu})
        Rrs_satellite_central_value = MDB['satellite_Rrs_median'].sel({'matchup_id':mu})  #SATELLITE Rrs central on attrbs median
        Rrs_insitu_central_value = MDB['insitu_Rrs_%s_%s' % (platform,sensor)].sel({'matchup_id': mu})
        bands = MDB['satellite_Rrs_bands'].values.tolist()
        bands_insitu = MDB['insitu_Rrs_%s_%s_bands' % (platform,sensor)].values.tolist()

        date_str =wfc.arr2scalar(MDB['satellite_acquisition_time'].sel({'matchup_id_all': mu}).values)
        date_obj = datetime.datetime.strptime(date_str, "%Y-%m-%dT%H:%M:%S")
        formatted_date = date_obj.strftime("%Y-%m-%d %H:%M:%S")

        flagged_mpx = MDB['satellite_flags_macropixel'].sel({'matchup_id_all':mu}).values

        #To keep only one label for the satellite individual window pixels
        label_added = False

        wfc.printSpec('Creating MDB plot: %s' % pathPlot)

        fig, ax = plt.subplots(figsize=(10, 10), dpi=300)

        # Iterate inside macropixel
        for row in range(winSize):
            for col in range(winSize):

                # Extract the data for this pixel across all bands
                pixel_values = Rrs_satellite_window.isel(satellite_rows=row, satellite_columns=col).values

                if not label_added:
                    ax.plot(bands, pixel_values, marker='o', color='lightblue', label='Satellite Rrs individual pxs')
                    label_added = True  # Ensure the label is not added again
                else:
                    ax.plot(bands, pixel_values, marker='o', color='lightblue')

        ax.plot(bands, Rrs_satellite_central_value, marker='o', color='blue', label='Satellite Rrs median')
        ax.plot(bands_insitu, Rrs_insitu_central_value, marker='o', color='red', label='Insitu Rrs')

        # Labeling axes
        ax.set_xlabel('Wavelength (nm)', fontsize =12)
        ax.set_ylabel('Rrs (sr-1)', fontsize =12)
        ax.set_title('Rrs for satellite and in-situ (Station: {}, matchup_id: {})'.format(insitu_station, mu.values), fontsize = 14)
        ax.tick_params(axis ='both', labelsize = 10)

        #If the variable flagged_mpx diff than 0 indicate invalid match-up
        if flagged_mpx != 0:
            fig.text(0.70, 0.40, f"Satellite: {platform}"
            f"\nSensor: {sensor}"
            f"\nStation: {insitu_station}"
            f"\nSat Acquisition Date: {formatted_date}"
            f"\nInvalid matchup (failed screening)",
                        ha="left", fontsize=8, color='black',
                        bbox=dict(facecolor='white', alpha=0.7, edgecolor='black'))
        else:
            fig.text(0.70, 0.40, f"Satellite: {platform}"
            f"\nSensor: {sensor}"
            f"\nStation: {insitu_station}"
            f"\nSat Acquisition Date: {formatted_date}",
                        ha="left", fontsize=8, color='black',
                        bbox=dict(facecolor='white', alpha=0.7, edgecolor='black'))
        # Adding legend
        ax.legend()

        fig.savefig(pathPlot, bbox_inches='tight', dpi=fig.dpi)
        plt.close(fig); del fig, ax

        # If RGB plot not supported, continue
        if not RGBplot:
            continue

        wfc.printSpec('Creating MDB plot: %s' % pathPlot2)

        #2. Steps for plotting the RGB and Zoom plots
        try:
            if FS['SatData_format'] == 'single_netcdf':
                latGroup = '/'.join(FS['SatData_latitude'].split('/')[1:-1])
                lonGroup = '/'.join(FS['SatData_longitude'].split('/')[1:-1])
                latVar = FS['SatData_latitude'].split('/')[-1]
                lonVar = FS['SatData_longitude'].split('/')[-1]
                lat = xr.open_dataset(PDUfile + '.nc', group=latGroup, engine='netcdf4')[latVar].values
                lon = xr.open_dataset(PDUfile + '.nc', group=lonGroup, engine='netcdf4')[lonVar].values
            elif FS['SatData_format'] == 'multiple_netcdf':
                latFile, latVar = FS['SatData_latitude'].split(':/')
                lonFile, lonVar = FS['SatData_longitude'].split(':/')
                lat = xr.open_dataset(os.path.join(PDUfile,latFile), engine='netcdf4')[latVar].values
                lon = xr.open_dataset(os.path.join(PDUfile,lonFile), engine='netcdf4')[lonVar].values
        except:
            wfc.printSpec('%s: Issue reading latitude and longitude rasters, skipping' % PDUfile)
            continue

        # Revert accordingly to keep North up and East to the right...
        revertYaxis = True if lat[0, 0] < lat[-1, -1] else False
        revertXaxis = True if lon[-1, 0] > lon[0, -1] else False

        #Select the centroind pixel of the satellite for the lon and lat
        lat_centroid = MDB['satellite_centroid_lat'].sel({'matchup_id_all':mu}).values
        lon_centroid = MDB['satellite_centroid_lon'].sel({'matchup_id_all':mu}).values

        row_centroid, col_centroid = np.where((lat == lat_centroid) & (lon == lon_centroid))
        if row_centroid.size > 0 and col_centroid.size > 0:
            row_centroid = int(row_centroid[0])
            col_centroid = int(col_centroid[0])
        else:
            wfc.printSpec('Issue locating lat/lon, skipping')
            continue

        #Setting the insitu lon and lat
        insitu_lon = MDB['insitu_lon'].values
        insitu_lat = MDB['insitu_lat'].values

        #Read the bands
        try:
            if FS['SatData_format'] == 'single_netcdf':
                redGroup   = '/'.join(red_band_name.split('/')[1:-1])
                greenGroup = '/'.join(green_band_name.split('/')[1:-1])
                blueGroup  = '/'.join(blue_band_name.split('/')[1:-1])
                redVar   = red_band_name.split('/')[-1]
                greenVar = green_band_name.split('/')[-1]
                blueVar  = blue_band_name.split('/')[-1]
                if FS.get('Rrs_spectral_format') == 'single_array':
                    red_ds   = xr.open_dataset(PDUfile + '.nc', group=redGroup  , engine='netcdf4')[  redVar.split(':')[0]].values[:,:,int(  redVar.split(':')[1])]
                    green_ds = xr.open_dataset(PDUfile + '.nc', group=greenGroup, engine='netcdf4')[greenVar.split(':')[0]].values[:,:,int(greenVar.split(':')[1])]
                    blue_ds  = xr.open_dataset(PDUfile + '.nc', group=blueGroup , engine='netcdf4')[ blueVar.split(':')[0]].values[:,:,int( blueVar.split(':')[1])]
                else:
                    red_ds   = xr.open_dataset(PDUfile + '.nc', group=redGroup, engine='netcdf4')[redVar].values
                    green_ds = xr.open_dataset(PDUfile + '.nc', group=greenGroup, engine='netcdf4')[greenVar].values
                    blue_ds  = xr.open_dataset(PDUfile + '.nc', group=blueGroup, engine='netcdf4')[blueVar].values
            elif FS['SatData_format'] == 'multiple_netcdf':
                redFile  , redVar   = FS['RGB_red'  ].split(':/')
                greenFile, greenVar = FS['RGB_green'].split(':/')
                blueFile , blueVar  = FS['RGB_blue' ].split(':/')
                red_ds   = xr.open_dataset(os.path.join(PDUfile, redFile  ), engine='netcdf4')[redVar  ].values
                green_ds = xr.open_dataset(os.path.join(PDUfile, greenFile), engine='netcdf4')[greenVar].values
                blue_ds  = xr.open_dataset(os.path.join(PDUfile, blueFile ), engine='netcdf4')[blueVar ].values
        except:
            wfc.printSpec('%s: Issue reading RGB rasters, skipping' % os.path.basename(PDUfile))
            continue

        # Extract and preprocess band data
        red_processed = preprocess_band(red_ds)
        green_processed = preprocess_band(green_ds)
        blue_processed = preprocess_band(blue_ds)

        # Stack the normalized bands
        rgb_normalized = np.stack((red_processed, green_processed, blue_processed), axis=-1)

        offset = (winSize - 1) // 2

        zoom_margin = winSize + 5  # 5 pixels in each direction
        # Ensure the boundaries do not go beyond the image dimensions
        start_row = max(row_centroid - zoom_margin, 0)
        end_row = min(row_centroid + zoom_margin + 1, rgb_normalized.shape[0])
        start_col = max(col_centroid - zoom_margin, 0)
        end_col = min(col_centroid + zoom_margin + 1, rgb_normalized.shape[1])
        zoomed_rgb_normalized = rgb_normalized[start_row:end_row, start_col:end_col]

        # Plotting
        fig, axs = plt.subplots(1, 2, figsize=(12, 5))

        axs[0].imshow(rgb_normalized)
        axs[0].scatter(col_centroid, row_centroid, color='red', marker='.', edgecolors='black', s=50)
        axs[0].set_xlabel('Columns (px)',fontsize=12)
        axs[0].set_ylabel('Rows (px)',fontsize=12)
        axs[0].set_title("RGB Image in sensor geometry\n%s" % os.path.basename(PDUfile),fontsize =14)
        axs[0].tick_params(axis='both', labelsize=10)
        axs[0].figure.text(0.30, 0.20, f"Satellite: {platform}"
        f"\nSensor: {sensor}"
        f"\nStation: {insitu_station}", ha="left", fontsize=10,color='black',
                    bbox=dict(facecolor='white', alpha=0.7, edgecolor='black'))

        if revertXaxis:
            axs[0].invert_xaxis()
        if revertYaxis:
            axs[0].invert_yaxis()

        axs[1].imshow(zoomed_rgb_normalized)
        if start_row <= row_centroid < end_row and start_col <= col_centroid < end_col:
            adjusted_row_centroid = row_centroid - start_row
            adjusted_col_centroid = col_centroid - start_col
            axs[1].scatter(adjusted_col_centroid, adjusted_row_centroid, color='red', marker='.', edgecolors='black',
                        s=10)
        window_start_row = max(int(adjusted_row_centroid) - offset -0.5, 0)
        window_end_row = min(int(adjusted_row_centroid) + offset + 1.5, zoomed_rgb_normalized.shape[0])
        window_start_col = max(int(adjusted_col_centroid) - offset - 0.5 , 0)
        window_end_col = min(int(adjusted_col_centroid) + offset + 1.5, zoomed_rgb_normalized.shape[1])
        axs[1].hlines([window_start_row, window_end_row - 1], window_start_col, window_end_col - 1, color='red', lw=2)
        axs[1].vlines([window_start_col, window_end_col - 1], window_start_row, window_end_row - 1, color='red', lw=2)
        text_position_x = window_start_col
        text_position_y = window_start_row - 0.5 # Slightly above the window
        # Ensure the text position is within the zoomed-in image
        text_position_y = max(text_position_y, 0)
        # Window size text format
        winSize_text = 'window = %i x %i' % (winSize,winSize)
        time_difference_nanoseconds = float(MDB['time_difference'].sel({'matchup_id': mu}).values)
        # Convert nanoseconds to minutes
        time_difference_minutes = (time_difference_nanoseconds / 1e9) / 60
        # Add text annotation for the window size
        axs[1].text(text_position_x, text_position_y, winSize_text, color='black', fontsize=9)
        axs[1].set_xlabel('Columns (px)', fontsize=12)
        axs[1].set_ylabel('Rows (px)', fontsize =12)
        axs[1].tick_params(axis='both', labelsize=10)
        fig.text(0.65, 0.75, f"Satellite: {platform}"
        f"\nSensor: {sensor}"
        f"\nStation: {insitu_station}"
        f"\nInsitu location: {insitu_lon[0]}, {insitu_lat[0]}"
        f"\nTime difference: {time_difference_minutes:.2f} minutes"
        f"\nSat Acquisition Time: {formatted_date}"
        f"\nmatchup_id: {mu.values}",
        ha="left", fontsize=8,color='black',
        bbox=dict(facecolor='white', alpha=0.7, edgecolor='black'))

        if revertXaxis:
            axs[1].invert_xaxis()
        if revertYaxis:
            axs[1].invert_yaxis()

        axs[1].figure.tight_layout()
        fig.savefig(pathPlot2, bbox_inches='tight', dpi=fig.dpi)
        plt.close(fig); del fig, axs

    MDB.close()

    return

def MDB_plot_batch(options, MDBfiles=None, paths_output=None):
    '''
    TODO check function
    Plots batch function
    :param options: dictionary, containing the info of the config file.
    :param MDBfiles: a list of strings, /paths/to/MDBs.nc
        default: None
            if None: then list corresponds to MDB_files according to config_file.
    :param paths_output: a list of strings, /paths/to/paths_output.png
        default: None
            if None: then path_output is set according to 'options'.
    :return:(nothing)
    Several plots will be created and stored under path_output/MDB
    '''

    MDB_matchup_by_matchup_plots = options['MDB_matchup_by_matchup_plots']

    # Should be skipped if plots were not 'requested' or option set to False
    #   NB: Could be False if running in batch mode for an individual set even the option was set to True.
    if not options['MDB_stats_plots']:
        return

    wfc.printSpec('\nCreating MDB (matchup data base) plots')

    # Define MDBfiles list if None
    if not MDBfiles:
        MDBfiles = wfc.listxDBfiles(options,'MDB')

    # Define paths_output list if None
    path_output0 = options['path_output']
    if not paths_output:
        paths_output = [path_output0 for p in range(len(MDBfiles))]
    else:
        assert(len(paths_output) == len(MDBfiles))

    # Initialize: Dictionary of plot specifications.
    Ps = {}

    # Populate Ps calling MDB_plot_specs
    for MDBfile,path_output in zip(MDBfiles,paths_output):

        # Set path_output according to inputted paths_output
        if path_output != path_output0:
            options['path_output'] = path_output

        # Call MDB_plot_specs for each MDBfile
        Ps[MDBfile] = MDB_plot_specs(MDBfile, options)

    # Return to original path_output
    options['path_output'] = path_output0

    # Establish same axes range for plots if requested by user.
    if options.get('MDB_plots_same_ranges'):

        # Initialize dictionary containing common axes ranges...
        common_ranges = {}

        # Loop over Ps, dictionary of plot specifications, each key corresponds to an individual MDB file.
        for _,P in Ps.items():

            # List products
            prods = list(P['prods'].keys())

            # Establish ranges for each product
            for prod in prods:

                # Initialise range as np.nan for a given product if not initialised before.
                if prod not in common_ranges:

                    common_ranges[prod] = {}

                    # Initialise special ranges for spectral products
                    if prod in P['spectral']:
                        common_ranges[prod]['plotRangeMin_spectral'] = np.nan
                        common_ranges[prod]['plotRangeMax_spectral'] = np.nan
                        for stat_plot in P['stats_spectral_plots']:
                            for group_criterion in P['grouping'].keys():
                                spg = '%s_%s' % (stat_plot,group_criterion)
                                common_ranges[prod]['plotRangeMin_%s' % spg] = np.nan
                                common_ranges[prod]['plotRangeMax_%s' % spg] = np.nan

                    # Initialise plot range for all "bands" (for non-spectral a dummy single band 'nonSpectral' is given)
                    common_ranges[prod]['plotRangeMin'] = pd.Series(index=P['prods'][prod]['commonBands'])
                    common_ranges[prod]['plotRangeMax'] = pd.Series(index=P['prods'][prod]['commonBands'])

                # Update product ranges for every new MDBfile.
                if 'plotRangeMin' in P['prods'][prod]:

                    # Special ranges for spectral products
                    if prod in P['spectral']:

                        # Full spectrum ranges
                        common_ranges[prod]['plotRangeMin_spectral'] = np.nanmin([common_ranges[prod]['plotRangeMin_spectral'],P['prods'][prod]['plotRangeMin_spectral']])
                        common_ranges[prod]['plotRangeMax_spectral'] = np.nanmax([common_ranges[prod]['plotRangeMax_spectral'],P['prods'][prod]['plotRangeMax_spectral']])

                        # Ranges for spectral plots of statistics
                        for stat_plot in P['stats_spectral_plots']:
                            for group_criterion in P['grouping'].keys():
                                spg = '%s_%s' % (stat_plot, group_criterion)
                                if 'plotRangeMin_%s' % spg in P['prods'][prod]:
                                    # this could happen if a given grouping (e.g. OWC) is defined in one MDB and not in the other...
                                    if ('plotRangeMin_%s' % spg) not in common_ranges[prod]:
                                        common_ranges[prod]['plotRangeMin_%s' % spg] = np.nan
                                        common_ranges[prod]['plotRangeMax_%s' % spg] = np.nan

                                    common_ranges[prod]['plotRangeMin_%s' % spg] = np.nanmin([common_ranges[prod]['plotRangeMin_%s' % spg],P['prods'][prod]['plotRangeMin_%s' % spg]])
                                    common_ranges[prod]['plotRangeMax_%s' % spg] = np.nanmax([common_ranges[prod]['plotRangeMax_%s' % spg],P['prods'][prod]['plotRangeMax_%s' % spg]])

                    # Band-by-band, prod-by-prod ranges
                    for b0,band in enumerate(P['prods'][prod]['commonBands']):
                        # Band may be present in one MDB file but not in other... initialise if necessary.
                        if band in common_ranges[prod]['plotRangeMin'].index:
                            common_ranges[prod]['plotRangeMin'].loc[band] = np.nanmin([common_ranges[prod]['plotRangeMin'].loc[band],P['prods'][prod]['plotRangeMin'][b0]])
                            common_ranges[prod]['plotRangeMax'].loc[band] = np.nanmax([common_ranges[prod]['plotRangeMax'].loc[band],P['prods'][prod]['plotRangeMax'][b0]])
                        else:
                            common_ranges[prod]['plotRangeMin'].loc[band] = P['prods'][prod]['plotRangeMin'][b0]
                            common_ranges[prod]['plotRangeMax'].loc[band] = P['prods'][prod]['plotRangeMax'][b0]

        # Replace product ranges in original "P" dictionaries containing plotting specifications.
        for _,P in Ps.items():
            prods = list(P['prods'].keys())
            for prod in prods:

                # Skip if range is not defined...
                if 'plotRangeMin' in P['prods'][prod]:

                    # Special ranges for spectral products
                    if prod in P['spectral']:

                        # Full spectrum ranges
                        P['prods'][prod]['plotRangeMin_spectral'] = common_ranges[prod]['plotRangeMin_spectral']
                        P['prods'][prod]['plotRangeMax_spectral'] = common_ranges[prod]['plotRangeMax_spectral']

                        # Ranges for spectral plots of statistics
                        for stat_plot in P['stats_spectral_plots']:
                            for group_criterion in P['grouping'].keys():
                                spg = '%s_%s' % (stat_plot,group_criterion)
                                if 'plotRangeMin_%s' % spg in P['prods'][prod]:
                                    P['prods'][prod]['plotRangeMin_%s' % spg] = common_ranges[prod]['plotRangeMin_%s' % spg]
                                    P['prods'][prod]['plotRangeMax_%s' % spg] = common_ranges[prod]['plotRangeMax_%s' % spg]

                    # Band-by-band, prod-by-prod ranges
                    for b0,band in enumerate(P['prods'][prod]['commonBands']):
                        P['prods'][prod]['plotRangeMin'][b0] = common_ranges[prod]['plotRangeMin'].loc[band]
                        P['prods'][prod]['plotRangeMax'][b0] = common_ranges[prod]['plotRangeMax'].loc[band]

    # Launch plotting
    for MDBfile,path_output in zip(MDBfiles,paths_output):

        if path_output != path_output0:
            options['path_output'] = path_output

        MDB_plot_spectral_main(Ps[MDBfile], options)
        MDB_plot_nonSpectral_main(Ps[MDBfile], options)
        MDB_plot_quality_flags_main(MDBfile, options)

        if MDB_matchup_by_matchup_plots:
            MDB_plot_RGB_main(MDBfile,options)

    options['path_output'] = path_output0

    return

def MDB_main(options):
    '''
    TODO check function
    MDB build + plots batch function
    :param options: dictionary, containing the info of the config file.
    :return:(nothing)
    Several MDB netCDF4 and CSV files and plots (PNGs) will be created and stored under path_output/MDB
    '''
    MDB_outputted_flag = MDB_batch(options)

    if MDB_outputted_flag:
        # If merging was not requested, run plots and compare_collections
        # If merging was requested, run plots and compare_collections only if MDB_plots_unmerged_sets = True
        # (If merging was requested, plots and compare_collections will in any case be run after the MDB_merge step)
        merge_not_requested = options['MDB_merge_path'] is None or options['MDB_merge_group'] is None
        if merge_not_requested or options['MDB_plots_unmerged_sets']:
            MDB_plot_batch(options)
            if options['compare_collections']:
                import compare_collections as cc
                cc.compare_collections_batch(options)

    return MDB_outputted_flag

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Perform step MDB (Matchup Data Base).")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/full/path/to/config_file.ini'

    options = wfc.config2options(args.config_file, import_defaults=True, overwrite_options=True)

    MDB_outputted_flag = MDB_main(options)
#!/usr/bin/env python
# coding: utf-8
# %%
import os
import pandas as pd
import numpy as np
import argparse
import xarray as xr
import time
import workflow_common as wfc
import EDB_flagExpressionParser as fep
import EDB_add_products

import ocbrdf.ocbrdf_main as oc_brdf
from ocbrdf.brdf_utils import drop_unused_coords

'''
Extraction Data Base (EDB) file creation from minifiles

Purpose of this script: create EDBs from minifiles (created from SatData - Product Dissemination Unit - by SatData2minifile).

author: Juan Ignacio Gossn (EUMETSAT)
'''

# List of relevant statistical measures over macropixels.
stats_main_0 = ['central', 'dispersion', 'percentual-dispersion'] # e.g. mean, standard deviation and CV.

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

def prod_specs(EPS,prod,attribute,mandatory=False,overtake_global=False):
    '''
    Purpose of this function: Extract values of an 'attribute' of a product 'prod' detailed in the Extraction Protocol
    Specifications. These values will concatenate both the global and specific values of the specific attribute.

    e.g. in protocol SVC_VIS_PP, for IPF_L2_S3A_OLCI:

    global_flags-exclude: CLOUD, CLOUD_AMBIGUOUS, and others ...
    chl_flags-exclude: OC4ME_FAIL

    then
        if overtake_global = False
            prod_specs(EPS,'chl','flags-exclude') --> values = ['OC4ME_FAIL', 'CLOUD', 'CLOUD_AMBIGUOUS', ... ]
        if overtake_global = True
            prod_specs(EPS,'chl','flags-exclude') --> values = ['OC4ME_FAIL']

    NB: These values must be COMMA+SPACE separated in the Extraction Protocol File.

    :param EPS: a dictionary, 'Extraction Protocol Specifications', obtained from parsing extraction protocol file.
    :param prod: a string, the name of a product (e.g. 'rhow')
    :param attribute: an attribute of the product (e.g. 'bands')
    :param mandatory: bool (default is False), if True it means that this attribute must be specified in EPS,
        if not found an error will be raised.
    :param overtake_global: bool (default is False), if True it means that if attribute x is specified by product
        (i.e. EPS[prod_x] exists, then values specified in EPS[prod_x] will overtake the global values EPS[glob_x]
        instead of appending (see example above).

    :return:
        values: a list, of extracted values.
    '''

    values = []

    if 'global_%s' % (attribute,) in EPS:
        values = wfc.splitS(EPS['global_%s' % (attribute,)])
    if '%s_%s' % (prod, attribute) in EPS:
        if overtake_global:
            values = wfc.splitS(EPS['%s_%s' % (prod,attribute)])
        elif not overtake_global:
            values += wfc.splitS(EPS['%s_%s' % (prod,attribute)])
        else:
            raise ValueError('"overtake_global" should be a boolean, %s instead' % type(overtake_global))
    if not values and mandatory:
        raise ValueError('%s must be specified for %s' % (attribute, prod))

    return values

def EDB_extractions_list(minifilesList, extractions_setID, FS):
    '''
    :param minifilesList: a list of minifiles
    :param extractions_setID: a string containing the ID of the EDB set
    :param FS: dictionary, containing info on SatData and minifile file structure.

    :return:

    extractions, a dictionary, containing the paths to the corresponding minifiles indexed by extraction IDs.
    '''

    extractions = {}

    for minifile in minifilesList:
        minifile_name = os.path.basename(minifile)

        minifile_time = wfc.dateUTC(minifile_name,FS,product_stage='minifiles')
        minifile_time = minifile_time.replace(':','_').replace('-','_').replace(' ','_')

        minifile_latLonTag = minifile_name.split('_')[-2].split('.')[-1]

        extrID     = '_'.join([extractions_setID,minifile_time,minifile_latLonTag])
        extractions[extrID] = minifile

    return extractions

def ApplyBRDF2EDB(EDB,satellite_BRDF):
    '''
    Purpose: Adapt EDB format to apply BRDF correction function (see BRDF.ApplyBRDF)

    :param EDB: xarray dataset, extraction data base file
    :param satellite_BRDF
    :return:
    EDB, with updated Rrs, i.e. with BRDF factors applied
    + BRDF factors (e.g. BRDFfactors_S3A_OLCI defined over the same bands as Rrs_S3A_OLCI)
    '''

    # Define input data array for ocbrdf module
    I = xr.Dataset()

    # Solar zenith angle
    try:
        I['sza'] = EDB['sza']
        I['vza'] = EDB['oza']
    except:
        raise ValueError('Both sza and oza (solar and observing zenith angles must be defined in EDB to apply BRDF correction.')

    # OLCI convention applied!
    # oaa: OAA is defined as the angle subtended between azimuthal components of vectors pointing from:
    #   i) observed water patch to sensor, and
    #   ii) observed water patch to North
    #   NB: This is clockwise towards North, however BRDF is symmetrical wrt. supplementary angles...
    # saa: SAA is defined as the angle subtended between azimuthal components of vectors pointing from:
    #   i) observed water patch to Sun, and
    #   ii) observed water patch to North
    #   NB: This is clockwise towards North, however BRDF is symmetrical wrt. supplementary angles...
    #   NB: "OLCI" convention, see https://www.eumetsat.int/media/50720, Fig. 6.

    # Relative azimuth angle
    if 'raa' in EDB.variables:
        I['raa'] = EDB['raa']
        I['raa'] = 180-np.abs(EDB['raa']) # RAA is assumed to follow SeaBASS convention
    elif 'saa' in EDB.variables and 'oaa' in EDB.variables:
        saa = EDB['saa']
        oaa = EDB['oaa']
        raa = saa-oaa
        raa = np.abs(raa) # symmetry
        # Take supplementary angle when above 180 (Boolean indexing is not supported)
        raa = raa * (raa<=180).astype(float) + (360 - raa) * (raa>180).astype(float)
        # NB: This raa is already following OLCI convention
        I['raa'] = raa
    else:
        raise ValueError('Either raa (relative azimuth angle) or both saa and oaa (solar and oberving azimuth angles) '
                         'must be defined in EDB for BRDF correction')

    # Surface wind speed
    if 'wind' in EDB.variables:
        if np.shape(EDB['wind']) != np.shape(EDB['sza']):
            if ('wind_vectors' in EDB['wind'].coords) and np.all(EDB['wind_vectors'].values == np.array([0,1])):
                I['wind'] = np.sqrt(EDB['wind'].sel({'wind_vectors':0})**2 + EDB['wind'].sel({'wind_vectors':1})**2)
            else:
                raise ValueError('EDB: Given wind variable has shape %s and not %s (like sza), then wind_vectors should '
                                 'be among wind coordinates (%s), and wind_vectors should be (0,1).'
                                 % (np.shape(EDB['wind']),
                                    np.shape(EDB['sza']),
                                    ', '.join(list(EDB['wind'].coords))))
        else:
            I['wind'] = EDB['wind']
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
        I['aot'] = EDB['aot'].sel({'aot_bands':NIRband})
    else:
        I['aot'] = 0*I['sza'] + 0.1

    # Apply BRDF
    try:
        rrs = EDB['Rrs']
    except:
        raise ValueError('Rrs should be defined in EDB to apply BRDF correction!')

    I['Rw'] = np.pi * rrs
    I['bands'] = EDB['Rrs_bands']

    I = I.swap_dims({'Rrs_bands': 'bands'})
    I = I.drop('Rrs_bands')

    extractions = I.extractions.values
    I.coords['extractions'] = np.array(range(len(extractions)))

    start = time.perf_counter()
    if satellite_BRDF == 'M02':
        # Split I in chunks of lenght chunk_size to avoid memory overflow 
        # when interpolating in the M02 initialization
        chunk_size = 50
        brdf_chunks = []
        cc = 0
        for el in range(0, len(I.extractions), chunk_size):
                cc+=1
                print('Processing EDB chunk {} of {}'.format(cc, int(np.ceil(len(I.extractions)/chunk_size))))
                I_chunk = I.isel(extractions=slice(el, el+chunk_size))
                OC_BRDF_chunk = oc_brdf.brdf_prototype(I_chunk, brdf_model=satellite_BRDF)
                brdf_chunks.append(OC_BRDF_chunk)
        # Ricombine processed chunks into OC_BRDF
        OC_BRDF = xr.concat(brdf_chunks, dim="extractions")
    
    else:
        OC_BRDF = oc_brdf.brdf_prototype(I, brdf_model=satellite_BRDF)
    end = time.perf_counter()
    print(f"BRDF processing: {end - start:.3f} s")

    OC_BRDF = OC_BRDF.rename({'bands': 'Rrs_bands'})
    OC_BRDF.coords['extractions'] = extractions

    nrrs = drop_unused_coords(OC_BRDF['nrrs'])
    C_brdf = drop_unused_coords(OC_BRDF['C_brdf'])

    # Replace by BRDF-corrected Rrs
    EDB['Rrs'].loc[:] = nrrs.values
    EDB['BRDFfactors'] = xr.DataArray(C_brdf.values,dims=EDB['Rrs'].dims,coords=EDB['Rrs'].coords)
    EDB['BRDFfactors'].attrs = {'units':'unitless','long_name':'BRDF factors applied over Rrs using %s BRDF approach' % satellite_BRDF}

    # BRDF_fail flag
    C_brdf_fail = drop_unused_coords(OC_BRDF['C_brdf_fail'])
    brdf_unc_fail = drop_unused_coords(OC_BRDF['brdf_unc_fail'])
    BRDFfactors_fail = C_brdf_fail + 2 * brdf_unc_fail
    EDB['BRDFfactors_fail'] = xr.DataArray(BRDFfactors_fail.values,
                                  dims=EDB['Rrs'].dims,
                                  coords=EDB['Rrs'].coords).astype('uint8')
    EDB['BRDFfactors_fail'].attrs['flags_masks'] = [int(1), int(2)]
    EDB['BRDFfactors_fail'].attrs['flags_meanings'] = 'BRDF_fail BRDF_unc_fail'
    EDB['BRDFfactors_fail'].attrs = {'units': 'unitless',
                                    'long_name': 'Fail flag for BRDF factors applied over Rrs using %s BRDF scheme.' % satellite_BRDF}

    # Uncertainties in EDB?
    uncStr = 'Rrs_' + EDB.attrs['Rrs_dispersion']
    if uncStr in EDB:
        # Mpx: macropixel
        rrs_Mpx = drop_unused_coords(rrs).mean(dim=['rows','columns'],skipna=True)
        brdf_unc_Mpx = drop_unused_coords(OC_BRDF['brdf_unc']).mean(dim=['rows', 'columns'], skipna=True)
        rrs_unc_Mpx = drop_unused_coords(EDB[uncStr])
        C_brdf_Mpx = drop_unused_coords(OC_BRDF['C_brdf']).mean(dim=['rows','columns'],skipna=True)
        nrrs_unc = np.sqrt((rrs_unc_Mpx ** 2) * (C_brdf_Mpx ** 2) + (rrs_Mpx ** 2) * (brdf_unc_Mpx ** 2))

        EDB[uncStr].loc[:] = nrrs_unc.values

    return EDB

def flagMatrices_combine(minifileName, minifile, FS):
    '''
    Fuse two flag matrices if required
    :param minifileName: an string, /full/path/to/minifile.nc
    :param minifile: an xarray dataset, a minifile
    :param FS: dictionary, containing info on SatData and minifile file structure
    :return:
    minifile: the xarray dataset with the flag matrices combined.
    '''

    flags_name = wfc.splitS(FS['flags_name'])
    for flags_name_set in flags_name:
        if flags_name_set not in minifile:
            raise ValueError('flag variable %s not found in minifile:\n%s\n'
                             'Please check if minifile is corrupted and the definition of the "flags_name" parameter in SatData_minifiles_config' % (flags_name_set, minifileName))

        if FS.get('flag_meanings') != 'standard':
            minifile[flags_name_set].flag_meanings = FS['flag_meanings_%s' % flags_name_set]
        if FS.get('flag_masks') != 'standard':
            minifile[flags_name_set].flag_masks = [np.uint64(b) for b in wfc.splitS(FS['flag_masks_%s' % flags_name_set])]

        minifile[flags_name_set] = minifile[flags_name_set].astype('uint64')
        minifile[flags_name_set].attrs['flag_masks'] = np.uint64(minifile[flags_name_set].attrs['flag_masks'])

    if len(flags_name)>1:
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
                try:
                    bit = np.uint64(np.log2(bit0))
                except:# negative bit? e.g. SPARE in the case of NASA OBPG
                    bit = np.uint64(0)
                flagged, _ = wfc.flag_data(flag_set, [flag])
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

def EDB2CSV(pathEDB):
    '''
    Write main EDB information to CSV file
    :param pathEDB: /full/path/to/EDB.nc file
    :return: (nothing)
    # Creates an EDB CSV file
    '''

    # Read EDB file
    try:
        EDB = xr.open_dataset(pathEDB,engine='netcdf4')
    except:
        pass

    # Set output
    pathOut = '.'.join(pathEDB.split('.')[:-1] + ['csv'])

    wfc.printSpec('Creating EDB CSV: %s' % pathOut)

    # Write general attributes as header
    with open(pathOut, 'w') as f:
        f.write('GLOBAL INFO\n\n')
        for key,val in EDB.attrs.items():
            f.write('%s,%s\n' % (key,str(val)))
        f.write('%s,%s\n' % ('flags_macropixel',EDB['flags_macropixel'].flag_meanings.replace(' ',',')))
        f.write('%s,%s\n' % ('flags_macropixel_bits',','.join([str(b) for b in EDB['flags_macropixel'].flag_masks])))
        f.write('\n\nDATA\n\n')
    f.close()

    # EDB main data to pandas dataframe
    df = pd.DataFrame(index=EDB.extractions.values)
    df.index.name = 'Extraction ID'

    # Store main ancillary
    df['SatData_name'] = EDB['SatData_name'].values
    df['acquisition_time'] = EDB['acquisition_time'].values
    df['query_lat']    = EDB['query_lat'].values
    df['query_lon']    = EDB['query_lon'].values
    df['flags_macropixel']    = EDB['flags_macropixel'].values
    try:
        df['sza'] = EDB['centroid_sza'].values
        df['oza'] = EDB['centroid_oza'].values
    except:
        pass

    # Store only products central, dispersion and percentual-dispersion in its final status (stats_stage='final')
    products = wfc.splitS(EDB.attrs['products_spectral']) + wfc.splitS(EDB.attrs['products_nonSpectral'])
    for prod in products:
        for stat0 in ['central','dispersion','percentual-dispersion','N_flagged','N_outliers']:
            try:
                stat = EDB.attrs['%s_%s' % (prod,stat0)]
            except:
                stat = stat0
            val0 = EDB['%s_%s' % (prod,stat)]
            if prod + '_bands' not in val0.coords:
                df['%s_%s' % (prod,stat)] = val0.sel({'stats_stages': 'final'}).values
            else:
                bands = val0[prod + '_bands'].values
                for band in bands:
                    df['%s_%s_%s' % (prod, band, stat)] = val0.sel({'stats_stages': 'final', prod + '_bands': band}).values

    # Save to CSV
    df.to_csv(pathOut,mode='a')

    return

def minifiles2EDB_main(options):
    '''
    Purpose of this function: Generates EDB (Extraction Data Base) files.
    These are netCDF files containing the statistics obtained from the extractions of a set of minifiles
    (specified in 'satellite_datasets' in config file). An EDB file is obtained per:
        i)   Each extraction set (each entry in the satellite_datasets file specified in the config file)
        ii)  Each extraction protocol (of the corresponding product level, either L1 or L2), specified in config file
        iii) Each window size specified in config file (not minifile window size!).

    All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.

    :param options: dictionary, resulting from the parsing of the options specified in the config file.
    :return: (nothing)
    Created EDB files
    '''

    wfc.checkrequiredFields(options,requiredFields=['path_CODE_HOME','path_output','EDB_winSizes'],
                            message="if running step 'EDB' then %s should be specified in config_file.ini.")

    path_CODE_HOME = options['path_CODE_HOME']

    satellite_datasets = wfc.read_satellite_datasets(options['path_output'])
    EDB_winSizes = [int(w) for w in wfc.splitS(options['EDB_winSizes'])]

    EDB_coordinates = {}

    # Statistics of the products in the macropixel, according to stages:
    #   1) BFOR (Before Flag and Outlier Removal)
    #   2) BOR (Before Outlier Removal)
    #   3) final
    EDB_coordinates['stats_stages'] = wfc.splitS(options['EDB_stats_stages'])

    if 'final' not in EDB_coordinates['stats_stages']:
        raise ValueError('Statistics stage "final" (after flag and outlier removal in mandatory - please include it in "EDB_stats_stages" in config_file)')

    # Loop over the different satellite_datasets (entries or rows of the satellite_datasets file).
    for _,setInfo in satellite_datasets.iterrows():
        wfc.printSpec('')

        platform  = setInfo['Platform']
        sensor    = setInfo['Sensor']
        level     = setInfo['Level']
        processor = setInfo['Processor']
        collHash  = setInfo['CollectionHash']
        coll      = setInfo['Collection']
        res       = setInfo['Resolution']
        setID     = setInfo['SetID']

        wfc.checkrequiredFields(options, requiredFields=['EDB_protocols_%s' % level],
                                message="if running step 'EDB' for level " + level + " products, then %s should be "
                                                                                     "specified in config_file.ini.")
        EDB_protocols = wfc.splitS(options['EDB_protocols_%s' % level])

        # Load list of matching minifiles
        path_to_minifilesLists = os.path.join(options['path_output'], 'minifilesLists')
        minifilesList0 = os.path.join(path_to_minifilesLists, '_'.join(['minifilesList', platform, collHash, sensor, level, processor, coll, res, setID]) + '.txt')
        minifilesError = os.path.join(path_to_minifilesLists, '_'.join(['errorSceneLog', platform, collHash, sensor, level, processor, coll, res, setID]) + '.txt')
        try:
            minifilesList = sorted([minifile.replace('\n', '') for minifile in open(minifilesList0, 'r').readlines()])
        except:
            minifilesList = []

        # Remove empty lines if existent
        minifilesList = [m for m in minifilesList if m != '']

        if len(minifilesList) == 0:
            wfc.printSpec('No minifiles available for set "%s", platform "%s", sensor "%s", level "%s", processor "%s", '
                  'collection "%s", resolution "%s", skipping...' % (setID, platform, sensor, level, processor, coll, res))
            continue

        # Load file structure
        FS = wfc.fileStruct(setInfo,options)

        spectral    = wfc.splitS(FS['products_spectral'])
        nonSpectral = wfc.splitS(FS['products_nonSpectral'])
        ancillary   = wfc.splitS(FS['products_ancillary'])

        products = spectral + nonSpectral + ancillary

        # Loop over the extraction protocols specified in config file (associated to the corresponding product level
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
            # stats_stages: max. length = 3 = BFOR (Before Flag and Outlier Removal) + BOR (Before Outlier Removal) + final

            # Macropixel screening criteria
            macro_cond = [flag.replace(' ','') for flag in wfc.splitS(EPS['macropixel-screening'])]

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
                    stat_val = prod_specs(EPS, prod, 'stats_%s' % stat, mandatory=True, overtake_global=True)

                    # Must be length 1
                    try:
                        assert(len(stat_val) == 1)
                    except:
                        raise ValueError('%s should be a single statistic specified in %s' % (stat_val,EPS_file))

                    # Must belong to the stats
                    try:
                        assert(stat_val[0] in stats_prod)
                    except:
                        raise ValueError('%s should be either in global_stats or in %s_stats in %s' % (stat_val[0],prod,EPS_file))


                    stats_main['%s_%s' % (prod, stat)]  = stat_val[0]

            # Loop over EDB_winSizes specified in config file (an EDB per set, extraction protocol and EDB_winSize will be produced)
            for EDB_winSize in EDB_winSizes:

                # Should only activate if no minifiles are left after a corrupted minifile was detected
                if len(minifilesList) == 0:
                    continue

                # Define extraction set ID:
                winStr = '%sx%s' % (str(EDB_winSize), str(EDB_winSize))
                extractions_setID = '_'.join(['EDB',platform,sensor,level,processor,coll,res,EDB_protocol,winStr,setID])

                # Find all the minifiles associated to this set
                extractions = EDB_extractions_list(minifilesList, extractions_setID, FS)

                # Path to output EDB
                pathEDB = os.path.join(options['path_output'],'EDB')
                if not os.path.exists(pathEDB):
                    os.makedirs(pathEDB)
                EDBfile = os.path.join(pathEDB, extractions_setID + '.nc')
                wfc.printSpec('creating EDB: %s' % extractions_setID)

                # if overwrite_EDB = True, then delete EDB
                EDBfile_exists = wfc.exists_remove_file(EDBfile, options['overwrite_EDB'])

                # If EDB exists, skip the process
                if EDBfile_exists:
                    continue

                # Add global attributes to EDB

                EDB_coordinates['rows']        = list(range(EDB_winSize))
                EDB_coordinates['columns']     = list(range(EDB_winSize))
                EDB_coordinates['extractions'] = list(extractions.keys())

                EDB = xr.Dataset()

                EDB.attrs['description'] = 'Extraction database file (EDB) for set %s satellite platform %s satellite ' \
                                           'sensor %s, product level %s, processor %s collection %s resolution %s ' \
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
                        if options['EDB_keep_outliers']:
                            data_arrays_dims['%s_outliers' % prod] = ['extractions', 'rows', 'columns']
                        if prod in spectral:
                            data_arrays_dims[prod].append('%s_bands' % prod)
                            if options['EDB_keep_outliers']:
                                data_arrays_dims['%s_outliers' % prod].append('%s_bands' % prod)
                            for stat in stats_prod:
                                data_arrays_dims['%s_%s' % (prod, stat)].append('%s_bands' % prod)
                    elif (prod in ancillary) and (prod + '_special-dimensions' not in FS):
                        data_arrays_dims['centroid_%s' % prod] = ['extractions']

                # Flags according to extraction protocol
                data_arrays_dims['flags_protocol'] = ['extractions', 'rows', 'columns']

                # Initialize the data arrays in EDB according to the dimensions specified above
                for da,dims in data_arrays_dims.items():
                    da_coords = {dim:EDB_coordinates[dim] for dim in dims}
                    da_coords_lengths = tuple([len(val) for key,val in da_coords.items()])
                    da_vals = np.empty(da_coords_lengths); da_vals[:] = 0

                    EDB[da] = xr.DataArray(da_vals,dims=dims,coords=da_coords)

                # Set flags and outliers as uint64
                for da in EDB.keys():
                    if ('flags' in da):
                        EDB[da] = EDB[da].astype('uint64')
                    elif ('outliers' in da) or ('N' in da.split('_')):
                        EDB[da] = EDB[da].astype('uint16')

                # Set string variables
                EDB['acquisition_time'] = EDB['acquisition_time'].astype('<U32')
                EDB['SatData_name'    ] = EDB['SatData_name'    ].astype('<U128')

                ### FILL EDB RAW PRODUCTS FROM MINIFILES (before flags, outliers, statistics, macropixel screening)
                flag_prod_attrs = False

                # List of extrIDs for which the corresponding minifile is found to be corrupted
                extrID_corrupted = []

                for extrID,minifileName in extractions.items():
                    wfc.printSpec('')
                    _, latIS, lonIS, _ = wfc.minifileSuffix2latLonWinSize(minifileName)
                    SatData_name = '.'.join(os.path.basename(minifileName).split('.')[:-2])

                    # TODO: check!
                    minifiles_winSize = int(options['minifiles_winSize'])
                    try:
                        # minifile in its original size
                        minifile0 = xr.open_dataset(minifileName, engine='netcdf4') # pre-sliced minifile

                        winSizeMF = len(minifile0.rows)

                        win = slice(winSizeMF//2-EDB_winSize//2,winSizeMF//2+EDB_winSize//2+1)

                        # Minifile sliced to the required window size
                        minifile = minifile0.sel(rows=win,columns=win)

                        assert (len(minifile0.rows) == len(minifile0.columns) == minifiles_winSize)
                    except:
                        wfc.printSpec('Corrupted minifile %s, removing from Extraction Data Base' % os.path.basename(minifileName))

                        # Mark extrID as corrupted
                        extrID_corrupted.append(extrID)

                        # Remove from minifilesList log and add to error log
                        wfc.append2listlog(os.path.dirname(minifilesError),os.path.basename(minifilesError),minifileName)
                        wfc.delete_from_listlog(os.path.dirname(minifilesList0),os.path.basename(minifilesList0),minifileName)

                        # remove from minifilesList
                        minifilesList = [mf for mf in minifilesList if mf != minifileName]

                        # Abort EDB creation if no un-corrupted minfiles are left...
                        if len(minifilesList) == 0:
                            wfc.printSpec('No minifiles available for set "%s", platform "%s", sensor "%s", level "%s", processor "%s", '
                                          'collection "%s", resolution "%s", skipping...' % (setID, platform, sensor, level, processor, coll, res))
                            break

                    if minifiles_winSize < EDB_winSize:
                        raise ValueError('Minifile window size (minifiles_winSize=%i) is smaller than one of the '
                                         'requested extraction sizes (EDB_winSize=%i). '
                                         'Please check inputted config_file.ini!' % (minifiles_winSize, EDB_winSize))



                    # Fill EDB with data...
                    # 1) Ancillary info
                    # 1.1) Acquisition time
                    EDB['acquisition_time'].loc[{'extractions': extrID}] = wfc.dateUTC(os.path.basename(minifileName), FS, product_stage='minifiles').replace(' ','T')
                    # 1.2) lat, lon of station, i.e. as reported in the minifile suffix
                    EDB['query_lat'].loc[{'extractions': extrID}] = latIS
                    EDB['query_lon'].loc[{'extractions': extrID}] = lonIS
                    EDB['SatData_name'].loc[{'extractions': extrID}] = SatData_name

                    if not flag_prod_attrs:
                        EDB['acquisition_time'].attrs['units'] = 'yyyy-mm-ddThh:MM:ss'
                        EDB['query_lat'].attrs['units'] = 'degrees'
                        EDB['query_lon'].attrs['units'] = 'degrees'
                        EDB['SatData_name'].attrs['units'] = 'none'

                        EDB['acquisition_time'].attrs['standard-name'] = 'Satellite acquisition time.'
                        EDB['query_lat'].attrs['standard-name'] = 'Queried latitude  (e.g. of insitu measurement).'
                        EDB['query_lon'].attrs['standard-name'] = 'Queried longitude (e.g. of insitu measurement).'
                        EDB['SatData_name'].attrs['standard-name'] = 'SatData name.'

                    minifile = flagMatrices_combine(minifileName, minifile, FS)
                    # 1.3) values of all ancillary products at the centroid of the macropixel
                    for prod in ancillary:
                        if prod + '_special-dimensions' not in FS:
                            centroid_value = minifile[FS['%s_name' % (prod)]].values[EDB_winSize//2,EDB_winSize//2]
                            EDB['centroid_%s' % prod].loc[{'extractions': extrID}] = centroid_value
                            EDB['centroid_%s' % prod].attrs['units'        ] = FS['%s_units'         % prod]
                            EDB['centroid_%s' % prod].attrs['standard-name'] = FS['%s_standard-name' % prod] + ' (at centroid of extraction window).'

                    # 2) Add products in raw as they are in the minifiles (eventually apply corresponding gain, offset and scale transformation).
                    for prod in products:
                        if prod in spectral:
                            # bands
                            bands = [float(band) for band in prod_specs(FS, prod, 'bands', mandatory=False)]
                            if ('%s_spectral_format' % prod in FS) and (FS['%s_spectral_format' % prod] == 'single_array'):
                                EDB[prod].loc[{'extractions': extrID}] = minifile[FS['%s_name' % (prod)]].values
                            else:
                                for band in bands:
                                    EDB[prod].loc[{'extractions': extrID,'%s_bands' % prod: band}] = minifile[FS['%s_%s_name' % (prod,band)]].values
                        else:
                            try:
                                EDB[prod].loc[{'extractions': extrID}] = minifile[FS['%s_name' % (prod)]].values
                            except:
                                wfc.printSpec('Shape Mismatch! Exceptionally skipping... : \n'
                                      'extraction ID: %s\n'
                                      'product: %s' % (extrID, prod))
                                EDB[prod].loc[{'extractions': extrID}] = np.nan
                        # Add masks and meanings as attributes
                        if prod == 'flags' and not flag_prod_attrs:
                            EDB['flags'].attrs['flag_meanings'] = minifile[FS['flags_name']].flag_meanings
                            EDB['flags'].attrs['flag_masks'] = minifile[FS['flags_name']].flag_masks
                            flag_prod_attrs = True

                # Should only activate if no minifiles are left after a corrupted minifile was detected
                if len(minifilesList) == 0:
                    continue

                # Remove corrupted extrIDs from EDB and extractions
                if len(extrID_corrupted) > 0:
                    EDB = EDB.sel({'extractions': [extr for extr in extractions.keys() if extr not in extrID_corrupted]})
                    for extr in extrID_corrupted:
                        extractions.pop(extr)


                # 3) Apply scale/gain/offset transformation over raw products (NB: SCALE is applied first! Check/change if necessary)
                for prod in products:
                    if '%s_scale' % prod in FS:
                        if FS['%s_scale' % prod] == 'log-10':
                            EDB[prod] = 10 ** EDB[prod]
                        else:
                            raise ValueError('Scale transformation %s still not implemented' % FS['%s_scale' % prod])
                    if '%s_gain' % prod in FS:
                        try:
                            gain = float(FS['%s_gain' % prod])
                        except:
                            if FS['%s_gain' % prod] == 'pi':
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

                # 4) Add definition and units of products as attributes
                for prod in products:
                    try:
                        EDB[prod].attrs['units'        ] = FS['%s_units'         % prod]
                        EDB[prod].attrs['standard-name'] = FS['%s_standard-name' % prod]
                    except:
                        raise ValueError('Standard name and/or units not defined for %s in config file (in %s/SatData_minifiles_config)!' % (prod,options['path_CODE_HOME']))

                ############## BRDF ##############
                # 5) If BRDF_correction not specified in header of SeaBASS file, assume non-BRDF correction was applied
                if 'SatData_BRDF' not in FS:
                    raise KeyError('SatData_BRDF should be specified in FS for processor %s, platform %s, sensor %s, level %s' %
                                     (processor, platform, sensor, level))

                if options['satellite_BRDF'] == 'not_defined':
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
                        EDB = ApplyBRDF2EDB(EDB, satellite_BRDF)
                elif satellite_BRDF == FS['SatData_BRDF'] == 'noBRDF':
                    # BRDF not required
                    pass
                else:
                    # BRDF correction already applied to SatData according to SatData structure file.'
                    pass
                ##################### END BRDF #####################

                # Add requested products
                EDB = EDB_add_products.EDB_add_products_main(EDB, options)

                # 6) FLAGS! PIXEL BY PIXEL
                EDB['flags_protocol'].attrs['flag_meanings'] = ''
                EDB['flags_protocol'].attrs['flag_masks'] = []

                # List with all protocol flags
                flags_protocol = []
                for prod in spectral + nonSpectral:
                    # Read flag from extraction protocol, remove spaces
                    flags_protocol_prod = [flag.replace(' ','') for flag in prod_specs(EPS, prod, 'flags-exclude', mandatory=False)]
                    # Report them in attributes under each product
                    EDB[prod].attrs['flags_protocol'] = ' '.join(flags_protocol_prod)
                    # Add product-specific flags yet not present in the overall list of flags
                    flags_protocol = flags_protocol + [flag for flag in flags_protocol_prod if flag not in flags_protocol]

                # Build flags_protocol map
                for bit, flag in enumerate(flags_protocol):
                    flagged = fep.solve_flag_expression(flag, EDB,expected_size=(len(extractions),EDB_winSize,EDB_winSize))
                    bit0 = np.uint64(2 ** bit)
                    EDB['flags_protocol'].attrs['flag_masks'] += [bit0]
                    EDB['flags_protocol'][:] += (bit0 * flagged).astype('uint64')
                # Flag meanings
                EDB['flags_protocol'].attrs['flag_meanings'] = ' '.join(flags_protocol)

                # 7) OUTLIERS AND STATS
                for stage in EDB_coordinates['stats_stages']:
                    for prod in spectral + nonSpectral:
                        unitsFlag = True
                        stats_set   = prod_specs(EPS, prod, 'stats'   , mandatory=False, overtake_global=True)
                        outlierCond = prod_specs(EPS, prod, 'outliers', mandatory=False, overtake_global=True)

                        mask,_ = wfc.flag_data(EDB['flags_protocol'],EDB[prod].attrs['flags_protocol'].split(' '))

                        if stage == 'final':
                            maskInp = mask
                            outlierInp = outlierCond
                        elif stage == 'BOR':
                            maskInp = mask
                            outlierInp = None
                        elif stage == 'BFOR':
                            maskInp = False
                            outlierInp = None
                        else:
                            raise ValueError('"%s" is not a valid EDB_stats_stage. Value can be "BFOR", "BOR", or "final". Check config_ini.' % stage)

                        if prod in spectral:
                            bands = EDB[prod]['%s_bands' % prod].values
                        elif prod in nonSpectral:
                            bands = [None]

                        for band in bands:
                            if not band:
                                extraction_slice = {}
                            else:
                                extraction_slice = {'%s_bands' % prod: band}

                            data = EDB[prod].sel(extraction_slice).values

                            # Patch for the case of 1 extraction
                            if len(extractions) == 1:
                                if np.shape(data) != (1,EDB_winSize,EDB_winSize):
                                    data = data[np.newaxis,...]
                                if (maskInp is not False) and (np.shape(maskInp) != (1, EDB_winSize, EDB_winSize)):
                                    maskInp = maskInp[np.newaxis, ...]

                            stats_data,_ = wfc.thomstat.statsArray(data,
                                                                   mask=maskInp,
                                                                   axis=(1, 2),
                                                                   stats_set=stats_set,
                                                                   outliercond=outlierInp,
                                                                   ignore_nan=True)

                            if options['EDB_keep_outliers'] and stage == 'final':
                                # Patch for the case of one extraction
                                if len(extractions) == 1:
                                    _ = _[0, ...]
                                EDB['%s_outliers' % prod].loc[extraction_slice] = _

                            for stat in stats_set:
                                if band:
                                    statSlice = {'stats_stages': stage, '%s_bands' % prod: band}
                                else:
                                    statSlice = {'stats_stages': stage}

                                EDB['%s_%s' % (prod,stat)].loc[statSlice] = stats_data[stat]
                                if unitsFlag:
                                    units = wfc.thomstat.units[stat]
                                    if units == 'keep':
                                        units = EDB[prod].attrs['units']
                                    EDB['%s_%s' % (prod, stat)].attrs['units'] = units
                                    EDB['%s_%s' % (prod, stat)].attrs['standard-name'] = '%s of %s' % (stat,EDB[prod].attrs['standard-name'])
                            unitsFlag = False

                # 8) Macropixel flagging
                EDB['flags_macropixel'].attrs['flag_meanings'] = ''
                EDB['flags_macropixel'].attrs['flag_masks'] = []

                for bit,flag in enumerate(macro_cond):
                    flagged = fep.solve_flag_expression(flag,EDB,expected_size=(len(extractions),))
                    bit0 = np.uint64(2 ** bit)
                    EDB['flags_macropixel'].attrs['flag_masks'] += [bit0]
                    EDB['flags_macropixel'][:] += (bit0 * flagged).astype('uint64')

                # Flag meanings
                EDB['flags_macropixel'].attrs['flag_meanings'] = ' '.join(macro_cond)

                # 9) Store EDB in netcdf4
                wfc.store_netcdf(EDB, EDBfile)

                EDB2CSV(EDBfile)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Create EDB files, containing information on extractions.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/path/to/config_file.ini'

    options = wfc.config2options(args.config_file)

    minifiles2EDB_main(options)

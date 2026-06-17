import numpy as np
import argparse
import pandas as pd
import os
import datetime
import xarray as xr

import workflow_common as wfc
import get_ancillary as anc
import insitu2satellite_spectralMatching as i2s_spectral
from SeaBASS_revert_Excel_changes import SeaBASS_revert_Excel_changes
import AERONETOC2OCDB
import WHYPERNET2OCDB
import MOBY2OCDB
import MARONET2OCDB
import MOBYref2OCDB
import ocbrdf.ocbrdf_main as oc_brdf
from ocbrdf.brdf_utils import drop_unused_coords

'''
ThoMaS, step insitu, see readme.md

author: Juan Ignacio Gossn (EUMETSAT)
'''

def insitu_data2OCDBfile(insitu_input,options):
    '''
    Purpose: Activate converter of insitu data to SeaBASS/OCDB format.
    :param insitu_input: a string, /full/path/to/SeaBASS_file.sb
    :param options: dictionary, containing the info of config_file.ini.
    :return: (nothing)
    will activate the corresp converter, e.g. MOBY2OCDB
    '''
    if not options['insitu_data2OCDBfile']:
        return

    fileSeaBASS_exists = wfc.exists_remove_file(insitu_input, options['overwrite_SeaBASS'])

    if fileSeaBASS_exists:
        return

    # AERONET-OC and MOBY converters
    if options['insitu_data2OCDBfile'] == 'AERONETOC':
        wfc.printSpec('Downloading AERONET-OC data from %s and converting to OCDB/SeaBASS format!' % (
            options['AERONETOC_URL'].replace('%%s',options['AERONETOC_dataLevel'].replace('.',''))))
        AERONETOC2OCDB.AERONETOC2OCDB_main(insitu_input,options)
    elif options['insitu_data2OCDBfile'] == 'WHYPERNET':
        wfc.printSpec('Converting WHYPERNET data to OCDB/SeaBASS format!')
        WHYPERNET2OCDB.WHYPERNET2OCDB_main(insitu_input,options)
    elif options['insitu_data2OCDBfile'] == 'MOBY':
        wfc.printSpec('Downloading MOBY data from %s and converting to OCDB/SeaBASS format!' % options['MOBY_URL'])
        MOBY2OCDB.MOBY2OCDB_main(insitu_input,options)
    elif options['insitu_data2OCDBfile'] == 'MOBYref':
        wfc.printSpec('Downloading MOBYref data from %s and converting to OCDB/SeaBASS format!' % options['MOBYref_URL'])
        MOBYref2OCDB.MOBYref2OCDB_main(insitu_input,options)
    elif options['insitu_data2OCDBfile'] == 'MARONET':
        wfc.printSpec('Downloading MARONET data from %s and converting to OCDB/SeaBASS format!' % options['MARONET_URL'])
        MARONET2OCDB.MARONET2OCDB_main(insitu_input,options)
    else:
        raise ValueError('Insitu file converter option %s not implemented yet!' % options['insitu_data2OCDBfile'])
    return

def field2RootWaveSuffix(field,IDB_config):
    '''
    Purpose: Separate a given OCDB field into its root, its wavelength and its suffix.
    e.g. field: 'Rrs560'  --> root: 'Rrs', wave: '560', suffix: ''       (no suffix detected)
    e.g. field: 'spm_unc' --> root: 'spm', wave: '',     suffix: '_unc'  (no wavelength detected)
    e.g. field: 'spm'     --> root: 'spm', wave: '',     suffix: ''

    suffix is detected from a set of specified suffixes in IFB_config ("fields_suffixes").
    NB: field suffixes always start with an underscore.

    :param field: a string, the name of the input field.
    :param IDB_config: a dictionary, summarizing the contents of the 'IDB_config' config file.
    :return:
    fieldRoot: a string, the root of the field name.
    fieldWave: a string, the wavelength of the field name.
    fieldSuffix: a string, the suffix of the field name.
    '''

    # Read IDB (In situ DataBase) fields
    IDB_fields = [key[:-10] for key in IDB_config.keys() if ((key[-10:] == '_long_name') and (key[:-10] not in IDB_config['fields_suffixes']))]

    # Read IDB suffixes
    suffixes       = IDB_config['fields_suffixes']
    fieldSuffix = '_' + field.split('_')[-1]
    if fieldSuffix in suffixes:
        fieldRoot = field[:(-len(fieldSuffix))]
    else:
        fieldRoot = field
        fieldSuffix = ''

    # Identify IDB fields ending with digit to avoid mixing it with wavelength
    fieldsEndedInDigit = [field for field in IDB_fields if field[-1].isdigit()]
    fieldsEndedInDigitAlias = [k[:-len('_alias')] for k,v in IDB_config.items() if k.endswith('_alias') and v in fieldsEndedInDigit]
    fieldsEndedInDigit = fieldsEndedInDigit + fieldsEndedInDigitAlias
    fieldRootEndDigit = [f for f in fieldsEndedInDigit if fieldRoot==f]

    # Detect wavelength, fieldWave
    if len(fieldRootEndDigit) == 1:
        fieldWave = fieldRoot[len(fieldRootEndDigit[0]):]
        fieldRoot = fieldRootEndDigit[0]
    elif len(fieldRootEndDigit)>1:
        raise ValueError('More than one field ending in digits is compatible with your field root "%s": %s. '
                         'A field ending in digits (e.g. "total_no2") cannot be substrings of other fields ending in digits '
                         'e.g. ("total_no2_no3")! Please re-define corresponding field names so that this does not occur'
                         ' in IDB_config and in the SeaBASS/OCDB field list.' % (fieldRoot, ' and '.join(fieldRootEndDigit)))
    elif fieldRoot in IDB_fields:
        fieldWave = ''
    else:
        fieldWave = ''
        for char in fieldRoot[::-1]:
            if char.isdigit() or char == '.':
                fieldWave+=char
            else:
                break
        fieldWave = fieldWave[::-1]
        if fieldWave:
            fieldRoot = fieldRoot[:(-len(fieldWave))]

    # replace suffix alias:
    if (fieldSuffix != '') and (fieldSuffix not in suffixes):
        if fieldSuffix + '_alias' in IDB_config:
            fieldSuffix = IDB_config[fieldSuffix + '_alias']
        else:
            raise ValueError('%s not valid (fieldSuffix detected=%s, not in IDB_config file). Check OCDB submission' % (field, fieldSuffix))

    # replace root alias
    if (fieldRoot not in IDB_fields) and (fieldRoot + '_alias' in IDB_config):
        fieldRoot = IDB_config[fieldRoot + '_alias']

    if (fieldRoot not in IDB_fields) and (fieldRoot not in IDB_config['fields_exclude']) and (fieldRoot not in IDB_config['fields_ECMWF']) and ('%s_dtype' % fieldRoot not in IDB_config):
        raise ValueError('%s not valid (fieldRoot detected=%s, not in IDB_config file). Check inputted SeaBASS/OCDB file' % (field, fieldRoot))

    return fieldRoot,fieldWave,fieldSuffix

def replace_alias(dataset, IDB_config):
    '''
    Purpose:
    For each field belonging to 'dataset', replace field's root or field's suffix by the corresponding alias, specified
    in IDB_config. See field2RootWaveSuffix for definition of field root and suffix.

    The alias of a field root or field suffix is defined in IDB_config as:

    e.g. SPM_alias: spm --> if a field root is 'SPM' then it's replaced by 'spm'
    e.g. _quality_alias: _qa --> if a field suffix is '_quality' then it's replaced by '_qa'
    NB: field suffixes always start with an underscore.

    :param dataset: a dictionary or a pd.DataFrame, containing names of OCDB-like fields as keys/columns
    :param IDB_config: a dictionary, summarizing the contents of the 'IDB_config' config file.
    :return:
    dataset, with the fields replace by their corresponding aliases.
    '''

    fields = list(dataset.keys())
    for field in fields:
        fieldRoot, fieldWave, fieldSuffix = field2RootWaveSuffix(field,IDB_config)

        fieldNew = fieldRoot + fieldWave + fieldSuffix
        if fieldNew != field:
            if type(dataset) == dict:
                dataset[fieldNew] = dataset.pop(field)
            elif type(dataset) == pd.core.frame.DataFrame:
                dataset = dataset.rename({field: fieldNew}, axis=1)
    return dataset

def readOCDBsubmission(insitu_input):
    '''
    Purpose: Read header and body of OCDB submission.
    :param insitu_input: /full/path/to/OCDBsubmission
    :return:
    insitu_metadata: a dictionary, with the values of the fields declared in the OCDB submission's header,
        including COMMENT.
    insitu_data: a pd.DataFrame, with the values of the fields that appear in the body of the ODCB submission.
    insitu_data_units: a dictionary, with the units of the fields that appear in the body of the ODCB submission
    '''

    # Read header of OCDB file and store into insitu_metadata
    insitu_metadata = {}
    with open(insitu_input) as file:
        insitu_lines = file.readlines()
        insitu_lines = [line.replace('\n','') for line in insitu_lines]

    mandatory_in_header = ['/begin_header', '/end_header', '/fields', '/units']
    for m in mandatory_in_header:
        is_line = [h for h in insitu_lines if h.startswith(m)]
        if not is_line:
            raise ValueError('%s should be defined in SeaBASS file header, check %s' % (m, insitu_input))

    header  = True
    line    = 0
    comment = ''
    while header:
        lineContent = insitu_lines[line]
        if lineContent == '/begin_header':
            pass
        elif lineContent.startswith('/fields'):
            try:
                fields = lineContent.split('=')[1].split(',')
            except:
                raise ValueError('Check the line "/fields" in the header of the insitu file: %s' % insitu_input)
        elif lineContent.startswith('/units'):
            try:
                units = lineContent.split('=')[1].split(',')
            except:
                raise ValueError('Check the line "/units" in the header of the insitu file: %s.'
                                 '/units should come after /fields' % insitu_input)
        elif lineContent == '/end_header':
            header = False
        elif lineContent.startswith('/'):
            lineContent = lineContent[1:]
            try:
                assert(len(lineContent.split('='))==2)
                key, value = lineContent.split('=')
                key = key.replace(' ',''); value = value.replace(' ','')
                insitu_metadata[key] = value
            except:
                raise ValueError('Check the line "/%s" in the header of the insitu file: %s' % (lineContent,insitu_input))
        elif lineContent.startswith('!'):
            if not((lineContent == '!') or ('COMMENTS' in lineContent)):
                comment += lineContent.replace('!','')
        line += 1

    # Add comment
    try:
        insitu_metadata['comment'] = comment
    except:
        pass

    # Check fields and units coincide
    try:
        assert(len(fields)==len(units))
    except:
        raise ValueError('Check header inputs: /fields, /units. Both must exist and have the same length as the number of columns in the file.')
    insitu_data_units = dict(zip(fields, units))

    # Read file with pandas
    try:
        insitu_data = pd.read_csv(insitu_input,names=insitu_data_units.keys(),index_col=False,skiprows=line,engine='python',encoding='utf-8')
    except:
        raise ValueError('Possible malformed input SeaBASS file, %s. Check for unexpected characters and well-positioned'
                         ' delimiters (delimiter character specified in SeaBASS header) ' % insitu_input)

    #  Replace "missing" values by NaN ("missing" should be defined in header of OCDB/SeaBASS file)
    insitu_data[insitu_data == float(insitu_metadata['missing'])] = np.nan

    return insitu_metadata, insitu_data, insitu_data_units

def extractSpectralFields(IDB_DF,IDB_metadata,IDB_config):
    '''
    Purpose extract data belonging to spectral fields from the inputted IDB_DF
    :param IDB_DF: a pandas dataframe, with all the spectral non-spectral fields in IDB
    :param IDB_metadata: a dictionary, with all the metadata for each column in IDB_DF
    :param IDB_config: a dictionary, summarizing the contents of the 'IDB_config' config file.
    :return:
    IDB_DF_out, a dictionary, containing datframes that are subsets of IDB_DF, each belonging to a spectral field, e.g. Rrs
    IDB_metadata_out, a dictionary, a subset of IDB_metadata, only keys belonging to spectral fields (without wavelength in name)
    '''

    # Detect spectral fields in IDB_DF
    spectralFieldsDetected = {}
    for field in IDB_DF:
        fieldRoot,fieldWave,fieldSuffix = field2RootWaveSuffix(field,IDB_config)
        if fieldWave:
            fieldWaveAggreg = fieldRoot + fieldSuffix
            if not fieldWaveAggreg in spectralFieldsDetected:
                spectralFieldsDetected[fieldWaveAggreg] = []
            spectralFieldsDetected[fieldWaveAggreg].append(fieldWave)

    # Initialise output
    IDB_DF_out       = {}
    IDB_metadata_out = {}

    # Susbset dataframes of IDB_DF are added to IDB_DF_out as new keys.
    for specField,specWaves in spectralFieldsDetected.items():
        fieldRoot, _, fieldSuffix = field2RootWaveSuffix(specField, IDB_config)
        specColumns = [fieldRoot + wave + fieldSuffix for wave in specWaves]
        IDB_DF_out[specField] = IDB_DF[specColumns]
        IDB_DF_out[specField].rename(columns={fieldWave:wave for (fieldWave,wave) in zip(IDB_DF_out[specField].columns,specWaves)}, inplace=True)
        IDB_DF = IDB_DF.drop(specColumns,axis=1)
        IDB_metadata_out[specField] = IDB_metadata[specColumns[0]]
        IDB_metadata_out[specField]['bands'] = [float(w) for w in specWaves]

    for field in IDB_DF:
        IDB_DF_out[field] = IDB_DF[field]
        IDB_metadata_out[field] = IDB_metadata[field]

    return IDB_DF_out,IDB_metadata_out

def ApplyBRDF2IDB(IDB,insitu_BRDF):
    '''
    Purpose: Adapt IDB format to apply BRDF correction (see ocbrdf module)

    :param IDB: xarray dataset, in situ data base file
    :return:
    IDB, with updated Rrs for each platform-sensor available in IDB, e.g. S3A/OLCI, i.e. with BRDF factors applied
    + BRDF factors (e.g. BRDFfactors_S3A_OLCI defined over the same bands as Rrs_S3A_OLCI)
    '''

    # NB: I Dataset has to be re-defined from scratch for every platform-sensor combination (seems to be an xarray bug).
    # Apply BRDF for the Rrs's of the different sensors/platforms available in the IDB
    # (e.g. Rrs_S3A_OLCI, obtained after convolution/band-shifting considering S3A/OLCI bands)
    varSplits = [var.split('_') for var in IDB.variables]
    platformsSensors = [(var[1],var[2]) for var in varSplits if ((var[0] == 'Rrs') and (len(var) == 3) and ('bands' not in var))]

    # Rrs for the various inputted sensors
    for platform, sensor in platformsSensors:
        # Define input data array for ocbrdf module
        I = xr.Dataset()

        # Viewing zenith angle
        if 'oza' in IDB:
            I['vza'] = IDB['oza']
        else:
            raise ValueError('oza (viewing zenith angle) must be defined in IDB to apply BRDF correction. '
                             'If this is not specified in input SeaBASS/OCDB file (SeaBASS name: SenZ), please remove '
                             'insitu_BRDF from config_file.ini or select insitu_BRDF: noBRDF')

        # Solar zenith angle
        if 'sza' in IDB:
            # In case of different SZA across bands (e.g. AERONET-OC), assume a mean SZA
            if 'sza_bands' in IDB['sza'].dims:
                I['sza'] = IDB['sza'].mean(dim='sza_bands',skipna=True)
            else:
                I['sza'] = IDB['sza']
        elif 'sza_pyephem' in IDB:
            I['sza'] = IDB['sza_pyephem']
        else:
            wfc.printSpec('SZA not reported in SeaBASS file and required for BRDF correction. Computing it with ephem Python module...')
            I['sza'] = 0 * IDB['lat']
            for station_ID0 in I.station_IDs:
                station_ID = wfc.arr2scalar(station_ID0)
                sel_station_ID = {'station_IDs': station_ID}
                I['sza'].loc[sel_station_ID], _, _, _ = wfc.solarPosition(wfc.arr2scalar(IDB['lat'             ].loc[sel_station_ID].values),
                                                                          wfc.arr2scalar(IDB['lon'             ].loc[sel_station_ID].values),
                                                                          wfc.arr2scalar(IDB['acquisition_time'].loc[sel_station_ID].values))

        # Relative azimuth angle
        # SeaBASS' relaz [-180;180] convention:
        # relaz is the angle between azimuthal projections of:
        #     i) vector pointing from the sensor (your location) to target water patch, and
        #     ii) vector pointing from the sensor (your location) to Sun
        # BRDF LUT follow convention "B", or "OLCI" convention, see https://www.eumetsat.int/media/50720, Fig. 6.
        # Additionally, BRDF LUTs are have azimuth ranged [0-180] due to azimuthal symmetry w.r.t. solar plane
        if 'raa' in IDB.variables:
            I['raa'] = 180-np.abs(IDB['raa'])
        elif 'oaa' in IDB.variables:
            # oaa: Azimuth is defined as the angle subtended between vector pointing from sensor base to North
            # and from sensor base to target water
            oaa = IDB['oaa']
            if 'saa' in IDB.variables:
                # Azimuth is measured as the angle subtended between vector pointing from insitu location to North
                # and from insitu location to Sun
                # In case of different SAA across bands (e.g. AERONET-OC), assume a mean SAA
                if 'saa_bands' in IDB['saa'].dims:
                    saa = IDB['saa'].mean(dim='saa_bands', skipna=True)
                else:
                    saa = IDB['saa']
            elif 'saa_pyephem' in IDB.variables:
                saa = IDB['saa_pyephem']
            else:
                raise ValueError('saa (solar azimuth angle) must be defined in IDB to apply BRDF correction if relative azimuth angle '
                                 'not provided in SeaBASS file (SeaBASS variable RelAz). '
                                 'If saa is not specified in input SeaBASS/OCDB file (SeaBASS variable SAZ) '
                                 'BRDF correction cannot be performed. Please select insitu_BRDF: noBRDF')
            raa = saa-oaa
            raa = np.abs(raa) # symmetry
            raa[raa>180] = 360 - raa[raa>180] # Take supplementary angle when above 180
            raa = 180 - raa # switch from SeaBASS convention to OLCI convention (as used in ocbrd)
            IDB['raa'] = raa
        else:
            raise ValueError('Either raa (relative) or oaa (observing) azimuth angle '
                             'must be defined in IDB for BRDF correction. If not supplied in input SeaBASS/OCDB file, '
                             '(SeaBASS variable RelAz) BRDF correction cannot be performed. Please select insitu_BRDF: noBRDF')

        # Surface wind speed
        if 'wind' in IDB.variables:
            I['wind'] = IDB['wind']
        elif '10m_windSpeed' in IDB.variables: # ECMWF wind speed
            I['wind'] = IDB['10m_windSpeed']
        else:
            I['wind'] = 0*I['sza'] # Else assume wind = 0!

        # AOT: Choose the NIR value in case aot is spectral, otherwise read aot from ECMWF, since if field aot is reported without
        # wavelength specification it's assumed to be given at 550 nm, however BRDF correction requires aot at 865 nm TODO TBD
        if ('aot' in IDB.variables) and ('aot_bands' in IDB.variables):
            NIRband = IDB['aot_bands'].values[np.argmin(np.abs(IDB['aot_bands'].values - 865))]
            NIRbandFlag = np.abs(NIRband - 865) < 10
        else:
            NIRbandFlag = False


        if NIRbandFlag:
            I['aot'] = IDB['aot'].sel({'aot_bands':NIRband})
        elif 'total_aerosol_optical_depth_865nm' in IDB.variables: # ECMWF AOT
            I['aot'] = IDB['total_aerosol_optical_depth_865nm']
        else:
            I['aot'] = 0*I['sza'] + 0.1 # Use default value

        bandsSensorStr = 'Rrs_%s_%s_bands' % (platform,sensor)
        rrs = IDB['Rrs_%s_%s' % (platform, sensor)]

        I['Rw'] = np.pi * rrs # Rw: water reflectance (pi*Rrs)
        I['bands'] = IDB[bandsSensorStr]

        I = I.swap_dims({bandsSensorStr:'bands'})
        I = I.drop(bandsSensorStr)

        station_IDs = I.station_IDs.values
        I.coords['station_IDs'] = np.array(range(len(station_IDs)))

        OC_BRDF = oc_brdf.brdf_prototype(I, brdf_model=insitu_BRDF)
        OC_BRDF = OC_BRDF.rename({'bands': bandsSensorStr})
        OC_BRDF.coords['station_IDs'] = station_IDs

        nrrs          = drop_unused_coords(OC_BRDF['nrrs'])
        C_brdf        = drop_unused_coords(OC_BRDF['C_brdf'])

        # Replace by BRDF-corrected Rrs
        IDB['Rrs_%s_%s' % (platform, sensor)].loc[:] = nrrs.values
        IDB['BRDFfactors_%s_%s' % (platform, sensor)] = xr.DataArray(C_brdf.values,
                                                                     dims=IDB['Rrs_%s_%s' % (platform, sensor)].dims,
                                                                     coords=IDB['Rrs_%s_%s' % (platform, sensor)].coords)
        IDB['BRDFfactors_%s_%s' % (platform, sensor)].attrs = {'units':'unitless',
                                                               'long_name':'BRDF factors applied over Rrs_%s_%s using %s BRDF approach' %
                                                                           (platform, sensor, insitu_BRDF)}

        # BRDF_fail flag
        C_brdf_fail   = drop_unused_coords(OC_BRDF['C_brdf_fail'])
        brdf_unc_fail = drop_unused_coords(OC_BRDF['brdf_unc_fail'])
        BRDFfactors_fail = C_brdf_fail + 2*brdf_unc_fail
        IDB['BRDFfactors_fail_%s_%s' % (platform, sensor)] = xr.DataArray(BRDFfactors_fail.values,
                                                                          dims=IDB['Rrs_%s_%s' % (platform, sensor)].dims,
                                                                          coords=IDB['Rrs_%s_%s' % (platform, sensor)].coords).astype('uint8')
        IDB['BRDFfactors_fail_%s_%s' % (platform, sensor)].attrs['flags_masks'] = [int(1),int(2)]
        IDB['BRDFfactors_fail_%s_%s' % (platform, sensor)].attrs['flags_meanings'] = 'BRDF_fail BRDF_unc_fail'
        IDB['BRDFfactors_fail_%s_%s' % (platform, sensor)].attrs = {'units':'unitless',
                                                                    'long_name':'Fail flag for BRDF factors applied over Rrs_%s_%s using %s BRDF scheme.' % (platform, sensor, insitu_BRDF)}

        # Uncertainties in IDB?
        if 'Rrs_unc_%s_%s' % (platform, sensor) in IDB:
            rrs_unc = IDB['Rrs_unc_%s_%s' % (platform, sensor)]
            brdf_unc = drop_unused_coords(OC_BRDF['brdf_unc'])
            nrrs_unc = np.sqrt((rrs ** 2) * (brdf_unc ** 2) + (rrs_unc ** 2) * (C_brdf ** 2))

            IDB['Rrs_unc_%s_%s' % (platform, sensor)].loc[:] = nrrs_unc.values

        # Delete input DataArray to avoid issues...
        del I

    return IDB

def insitu2latLonTimeRanges_IDB(insitu_input,options):
    '''
    Create Insitu Data Base file and a latLonTimeRanges_SetID.csv file, corresponding to the inputted insitu submission in OCDB format

    :param insitu_input: a string, /full/path/to/SeaBASS_file.sb
    :param options: dictionary, containing the info of config_file.ini.
    :return:
    latLonTime: a pd.DataFrame, with lat-lon and time windows associated to each station_ID in insitu_input
    IDB: Insitu Data Base xr.Dataset, with all the information contained in insitu_input.
        - saves the IDB netCDF file and a latLonTimeRanges_SetID.csv file
    '''

    SetID = options['SetID']

    # Read OCDB subimission
    insitu_header, insitu_data, insitu_data_units = readOCDBsubmission(insitu_input)

    ### IDB_config
    IDB_config_path = os.path.join(options['path_CODE_HOME'], 'IDB_config', 'IDB_config')
    IDB_config, IDB_config_sections = wfc.config2options(IDB_config_path, sections=True)

    # IDB_config: Split fields_xxxx in IDB_config into lists.
    for key, value in IDB_config.items():
        if key.startswith('fields_'):
            IDB_config[key] = wfc.splitS(value)
        else:
            IDB_config[key] = value

    # Field aliases: If field given as an alias instead of "official" name (e.g. SPM instead of spm),
    # replace alias by official name. Apply this for: insitu_header, insitu_data, insitu_data_units
    insitu_header     = replace_alias(insitu_header    , IDB_config)
    insitu_data       = replace_alias(insitu_data      , IDB_config)
    insitu_data_units = replace_alias(insitu_data_units, IDB_config)

    # Now that field aliases are replaced, check whether fields in header and body are valid:
    for dataset in [insitu_header, insitu_data]:
        for field in dataset:
            fieldRoot,_,_ = field2RootWaveSuffix(field,IDB_config)
            IDB_fields = [key[:-10] for key in IDB_config.keys() if ((key[-10:] == '_long_name') and (key[:-10] not in IDB_config['fields_suffixes']))]
            if (fieldRoot not in IDB_fields) and (fieldRoot not in IDB_config['fields_exclude']):
                raise ValueError('Field "%s" is not valid (according to %s). Check header and body of submission: %s' % (field, IDB_config_path, insitu_input))

    # If field in header and not defined in body and not "special field", then add it to the body of submission, assuming units are correct
    # Does not support fields with suffixes or wavelengths!
    special_fields = IDB_config['fields_exclude'] + IDB_config['fields_ECMWF'] + IDB_config['fields_body_mandatory'] + IDB_config['fields_header_mandatory']
    for field,value in insitu_header.items():
        fieldRoot, _, _ = field2RootWaveSuffix(field, IDB_config)
        if (field not in special_fields) and (field not in insitu_data.columns) and (fieldRoot == field):
            try:
                field_dtype = IDB_config[IDB_config[field + '_convert_name'] + '_dtype'] if (field + '_convert_name' in IDB_config) else IDB_config[field + '_dtype']
                insitu_data[field] = np.array(value, dtype=field_dtype).item()
                insitu_data_units[field] = IDB_config[field + '_units']
            except:
                wfc.printSpec('Warning: header "%s" could not be converted to body field, check header value.' % field)

    # Check that units are correct
    for field in insitu_data.columns:
        if field not in IDB_config['fields_exclude']:
            fieldRoot, _, fieldSuffix = field2RootWaveSuffix(field, IDB_config)
            if fieldSuffix and (IDB_config[fieldSuffix + '_units'] != 'keep'):
                units_shouldBe = IDB_config[fieldSuffix + '_units'].lower()
            else:
                units_shouldBe = IDB_config[fieldRoot + '_units'].lower()
            units_are = insitu_data_units[field].lower()
            if units_are != units_shouldBe:
                # Attempt look for equivalent units
                equivalent_units = [unit.lower() for unit in wfc.splitS(IDB_config['unit_equivalences_%s' % units_shouldBe])]
                if units_are in equivalent_units:
                    insitu_data_units[field] = units_shouldBe
                else:
                    raise ValueError('Units of %s are incorrect in the body of submission: %s'
                                  '\nShould be %s, are %s instead.' % (field, insitu_input, units_shouldBe, units_are))

    # Exclude fields if listed in fields_exclude (see IDB_config)
    for field in insitu_data.columns:
        if (field in IDB_config['fields_exclude']) and (field != 'station'):
            insitu_data = insitu_data.drop(columns=[field])

    # Replace 'NA' (string) with proper np.nan:
    insitu_data = insitu_data.replace('NA', np.nan)


    # Create fields "acquisition_time", "time_start" and "time_stop" from fields "time" and "date" and the tolerance
    # threshold set for insitu-satellite matchups.

    # If absent in SeaBAS file, build 'date' from 'year', 'month', and 'day'
    if 'date' not in insitu_data:
        if np.all([f in insitu_data for f in ['year', 'month', 'day']]):
            try:
                insitu_data['date'] = insitu_data['year'].astype(str).str.zfill(4) + insitu_data['month'].astype(str).str.zfill(2) + insitu_data['day'].astype(str).str.zfill(2)
                insitu_data = insitu_data.drop(['year', 'month', 'day'], axis=1)
            except:
                raise ValueError('Check format of fields "year" (yyyy), "month" (mo) and "day" (dd) in insitu file %s.' % insitu_input)
        else:
            raise ValueError('If date (yyyymmdd) column not present in SeaBASS submission, then year (yyyy), month (mo) '
                             'and day (dd) should be defined in three different columns.')

    # If absent in SeaBAS file, build 'time' from 'hour', 'minute', and 'second'
    if 'time' not in insitu_data:
        if np.all([f in insitu_data for f in ['hour', 'minute', 'second']]):
            try:
                insitu_data['time'] = insitu_data['hour'].astype(str).str.zfill(2) + ':' + insitu_data['minute'].astype(str).str.zfill(2) + ':' + insitu_data['second'].astype(str).str.zfill(2)
                insitu_data = insitu_data.drop(['hour', 'minute', 'second'], axis=1)
            except:
                raise ValueError('Check format of fields "hour" (hh), "minute" (mn) and "second" (ss) in insitu file %s.' % insitu_input)
        else:
            raise ValueError('If time (hh:mm:ss) column not present in SeaBASS submission, then hour (hh), minute (mn) '
                             'and second (ss) should be defined in three different columns.')

    # Define station ID from lat, lon and time. Lat and Lon precision: 0.000001 degree. Time precision: 1 s
    # e.g. 2019-04-06T10:34:47_N040717000_E001358000
    # refers to a station at 40.717N, 13.58E taken at 10:34:47 UTC on April 6th 2019
    llt_ids = {}
    for llt in ['latitude', 'longitude', 'datetime']:
        try:
            if llt == 'latitude':
                llt_ids[llt]  = insitu_data['lat'].apply(lambda x: '%s%09d' % (str(int(np.sign(x))).replace('-1','S').replace('1','N'),np.abs(x)*10**6))
            elif llt == 'longitude':
                llt_ids[llt] = insitu_data['lon'].apply(lambda x: '%s%09d' % (str(int(np.sign(x))).replace('-1', 'W').replace('1', 'E'),np.abs(x) * 10 ** 6))
            else:
                llt_ids[llt] = insitu_data['date'].apply(lambda x: '%s-%s-%s' % (str(x)[:4], str(x)[4:6], str(x)[6:8])) + 'T' + insitu_data['time']
        except:
            raise ValueError('Issues with format of %s for at least one station, check insitu input file: %s' % (llt,insitu_input))


    insitu_data['station_IDs'] = llt_ids['datetime'] + '_' + llt_ids['latitude'] + '_' + llt_ids['longitude']
    insitu_data = insitu_data.set_index('station_IDs')

    # Check if repeated stations, raise error (repeated stations introduce metric biases...)
    duplicate_llt = insitu_data.index.duplicated(keep=False)
    if np.any(duplicate_llt):
        duplicated_rows = np.where(duplicate_llt)[0]
        duplicated_stations = insitu_data.loc[duplicate_llt, 'station'].values
        duplicate_str0 = ['station "%s", row %s - starting from \end_header' % (row,station+1) for (row,station) in zip(duplicated_stations,duplicated_rows)]
        duplicate_str = '\n'.join(duplicate_str0)

        raise ValueError('ThoMaS does not accept duplicated stations (same lat, lon, date, and time) in OCDB/SeaBASS submissions!\n'
                         'Please check the following stations:\n%s' % duplicate_str)

    # Check if mandatory headers are there
    for field in IDB_config['fields_header_mandatory']:
        if field not in insitu_header.keys():
            raise ValueError('%s should be contained in the header of %s in the form %s=xxxx' % (field,insitu_input,field))

    # Check if mandatory fields are there
    for field in IDB_config['fields_body_mandatory']:
        if field not in insitu_data.columns:
            raise ValueError('%s should be a column in %s and should have units: %s' % (field,insitu_input,IDB_config[field + '_units']))

    # Create acquisition_time from date and time
    try:
        insitu_data['acquisition_time'] = pd.to_datetime(insitu_data['date'].astype(str).map(str) + 'T' + insitu_data['time'].astype(str).map(str))
        insitu_data = insitu_data.drop(['date','time'],axis=1)
    except:
        raise ValueError('Check fields "date" (yyyymmdd) and "time" (hh:mm:ss) in insitu file: %s' % insitu_input)

    # Create time_start and time_stop from acquisition_time and insitu_satellite_time_tolerance_seconds
    try:
        toleranceTime = int(options['insitu_satellite_time_tolerance_seconds'])
    except:
        raise ValueError('Must provide "insitu_satellite_time_tolerance_seconds" in config file, and must be an integer!')
    insitu_data['time_start'] = (insitu_data['acquisition_time'] - datetime.timedelta(seconds=toleranceTime)).values
    insitu_data['time_stop']  = (insitu_data['acquisition_time'] + datetime.timedelta(seconds=toleranceTime)).values

    # Transform time stamps to ISO format
    for timeCol in  ['time_start','time_stop','acquisition_time']:
        insitu_data[timeCol] = insitu_data[timeCol].astype(str).str.replace(' ','T')

    # Put acquisition time as first column in insitu_data
    insitu_data_cols = list(insitu_data)
    insitu_data_cols.insert(0, insitu_data_cols.pop(insitu_data_cols.index('acquisition_time')))
    insitu_data = insitu_data.loc[:, insitu_data_cols]

    # Convert fields to standard IDB/EDB/MDB names and units
    insitu_data_metadata = {}
    for field in insitu_data:
        fieldRoot,fieldWave,fieldSuffix = field2RootWaveSuffix(field,IDB_config)
        # Convert name from SeaBASS standard to ThoMaS standard (matching satellite), e.g. "relAz"-->"raa"
        if fieldRoot + '_convert_name' in IDB_config:
            new_field_name = IDB_config[fieldRoot + '_convert_name'] + fieldWave + fieldSuffix
            insitu_data = insitu_data.rename({field: new_field_name}, axis=1)
        else:
            new_field_name = field
        # Convert units from SeaBASS standard to ThoMaS standard, typically slight differences in math notation.
        # e.g. 1/m --> m-1 (absoprtion)
        if (fieldRoot + '_convert_units' in IDB_config) and ((not fieldSuffix) or (IDB_config[fieldSuffix + '_units'] == 'keep')):
            new_field_units = IDB_config[fieldRoot + '_convert_units']
            convert_factor = float(IDB_config[fieldRoot + '_convert_units_factor'])
            insitu_data[new_field_name] = convert_factor*insitu_data[new_field_name]
        elif not fieldSuffix:
            new_field_units = IDB_config[fieldRoot + '_units']
        else:
            new_field_units = IDB_config[fieldSuffix + '_units']

        insitu_data_metadata[new_field_name] = {}
        insitu_data_metadata[new_field_name]['units'] = new_field_units

        # Add suffiIDB.station_IDsx (e.g. _unc) long_name/description in case present
        # e.g. Rrs_unc long name: "Accumulated estimate of standard uncertainty (k=1) of Remote-sensing reflectance"
        if fieldSuffix:
            suffix_long_name = IDB_config[fieldSuffix + '_long_name']
            suffix_description = IDB_config[fieldSuffix + '_description']
        else:
            suffix_long_name = ''; suffix_description = ''

        insitu_data_metadata[new_field_name]['long_name'] = (suffix_long_name + ' ' + IDB_config[fieldRoot + '_long_name']).strip()
        if field + '_description' in IDB_config:
            insitu_data_metadata[new_field_name]['desc'] = (suffix_description + ' ' + IDB_config[fieldRoot + '_description']).strip()

    # Assign correct dtype to all columns:
    for field in insitu_data.keys():
        fieldRoot, _, fieldSuffix = field2RootWaveSuffix(field, IDB_config)
        if (not fieldSuffix) or (IDB_config[fieldSuffix + '_dtype'] == 'keep'):
            insitu_data[field] = insitu_data[field].astype(IDB_config[fieldRoot + '_dtype'])
        else:
            insitu_data[field] = insitu_data[field].astype(IDB_config[fieldSuffix + '_dtype'])

    # Create latLonTimeRanges_SetID.csv
    latLonTime = insitu_data[['lat','lon','time_start','time_stop']]
    latLonTime = latLonTime.rename({'lat': 'Lat', 'lon': 'Lon'}, axis=1)
    latLonTime.index.name = 'station_IDs'

    ## Replace by Nan if data exceed thresholds defined in IDB_config
    for field in insitu_data.columns:
        fieldRoot, _, fieldSuffix = field2RootWaveSuffix(field, IDB_config)
        if (not fieldSuffix) and (fieldRoot + '_threshMin' in IDB_config):
            insitu_data.loc[insitu_data[field]<float(IDB_config[fieldRoot + '_threshMin']),field] = np.nan
        if (not fieldSuffix) and (fieldRoot + '_threshMax' in IDB_config):
            insitu_data.loc[insitu_data[field]>float(IDB_config[fieldRoot + '_threshMax']),field] = np.nan

    # # Ancillary data
    if options['insitu_getAncillary']:
        path_ancillary = os.path.join(options['path_output'], 'IDB')
        ancillaryStr = ' + ancillary information (astronomical, meteorological, atmospheric composition) from pyephem and ECMWF ads and cds datasets.'
        ancillary_allStations,ancillary_allStations_metadata = anc.get_ancillary_batch(insitu_data, path_ancillary)
    else:
        ancillaryStr = '.'

    # Drop time_start and time_stop
    insitu_data = insitu_data.drop(columns=['time_start','time_stop'])

    # Concatenate insitu_data and ancillary
    if options['insitu_getAncillary']:
        IDB_DF       = pd.concat([insitu_data,ancillary_allStations], axis=1)
    else:
        IDB_DF       = insitu_data

    IDB_metadata = {}
    IDB_metadata.update(insitu_data_metadata)
    if options['insitu_getAncillary']:
        IDB_metadata.update(ancillary_allStations_metadata)

    # Add global attributes to IDB
    IDB_coordinates = {}
    IDB_coordinates['station_IDs'] = list(IDB_DF.index)

    # Extract spectral fields
    IDB_DF,IDB_metadata = extractSpectralFields(IDB_DF,IDB_metadata,IDB_config)

    # Define IDB coordinates
    for field,metadata in IDB_metadata.items():
        if 'bands' in metadata:
            fieldRoot,_,_ = field2RootWaveSuffix(field,IDB_config)
            IDB_coordinates[fieldRoot + '_bands'] = [float(b) for b in metadata['bands']]

    IDB_pack = {}
    IDB_pack['insitu_header'] = insitu_header
    IDB_pack['insitu_input'] = insitu_input
    IDB_pack['IDB_config'] = IDB_config
    IDB_pack['IDB_DF'] = IDB_DF
    IDB_pack['IDB_metadata'] = IDB_metadata
    IDB_pack['IDB_coordinates'] = IDB_coordinates
    IDB_pack['SetID'] = SetID
    IDB_pack['ancillaryStr'] = ancillaryStr
    IDB_pack['toleranceTime'] = toleranceTime
    IDB_pack['latLonTime'] = latLonTime

    return IDB_pack

def build_IDB(IDB_pack, platform, sensor, options):
    '''
    TODO
    '''

    insitu_header = IDB_pack['insitu_header']
    insitu_input = IDB_pack['insitu_input']
    IDB_config = IDB_pack['IDB_config']
    IDB_DF = IDB_pack['IDB_DF']
    IDB_metadata = IDB_pack['IDB_metadata']
    IDB_coordinates = IDB_pack['IDB_coordinates']
    SetID = IDB_pack['SetID']
    ancillaryStr = IDB_pack['ancillaryStr']
    toleranceTime = IDB_pack['toleranceTime']

    wfc.printSpec('Building insitu netCDF file for insitu set %s, spectrally matched to platform %s, sensor %s' % (SetID, platform, sensor))

    # Initialise IDB xarray file
    IDB = xr.Dataset()

    # IDB: define attributes
    IDB.attrs['description'] = 'In situ database file (IDB) for insitu set %s%s' % (SetID,ancillaryStr)
    IDB.attrs = wfc.DB_general_attributes(IDB.attrs)

    for h in IDB_config['fields_header_mandatory']:
        IDB.attrs[h] = insitu_header[h]

    # IDB: define dimensions
    data_arrays_dims = {}
    for field in IDB_DF:
        data_arrays_dims[field] = ['station_IDs']
        if 'bands' in IDB_metadata[field]:
            fieldRoot,_,_ = field2RootWaveSuffix(field,IDB_config)
            data_arrays_dims[field].append(fieldRoot + '_bands')

    # Initialize the data arrays in IDB according to the dimensions specified above
    for da, dims in data_arrays_dims.items():
        da_coords = {dim: IDB_coordinates[dim] for dim in dims}
        da_coords_lengths = tuple([len(val) for key, val in da_coords.items()])
        da_vals = np.empty(da_coords_lengths)
        da_vals[:] = 0

        # Initialize variable
        IDB[da] = xr.DataArray(da_vals, dims=dims, coords=da_coords)
        if (da + '_dtype' in IDB_config) and (IDB_config[da + '_dtype'] == 'str'):
            IDB[da] = IDB[da].astype(object)
        # Assign values to variable
        IDB[da].loc[:] = IDB_DF[da].values
        # Add attributes to variable
        for attribute,val in IDB_metadata[da].items():
            IDB[da].attrs[attribute] = val

    # Perform spectral matching (only if insitu_spectralMatch is set to True - which is the case by default)
    if options['insitu_spectralMatch']:
        IDB = i2s_spectral.insitu2satellite_spectralMatching_main(IDB, platform, sensor, options)

    ############## BRDF ##############
    # If BRDF_correction not specified in header of SeaBASS file, assume non-BRDF correction was applied
    if 'BRDF_correction' not in insitu_header:
        insitu_header['BRDF_correction'] = 'noBRDF'

    if options['insitu_BRDF'] == 'not_defined':
        insitu_BRDF = insitu_header['BRDF_correction']
    else:
        insitu_BRDF = options['insitu_BRDF']

    IDB.attrs['BRDF'] = insitu_BRDF
    IDB.attrs['insitu_satellite_time_tolerance_seconds'] = toleranceTime

    # If a BRDF correction is desired (config_file), check whether it's already applied (SeaBASS header) or not.
    # If already applied, skip. If another BRDF scheme other than the desired one already applied, ERROR!
    if insitu_BRDF != insitu_header['BRDF_correction']:
        if insitu_header['BRDF_correction'] != 'noBRDF':
            raise ValueError('Desired BRDF scheme (%s) can only be applied over non-BRDF corrected data, '
                             '%s correction applied instead (SeaBass header in %s should contain BRDF_correction=noBRDF'
                             ' instead of %s)' % (insitu_BRDF,insitu_header['BRDF_correction'],
                                                  os.path.basename(insitu_input),insitu_header['BRDF_correction']))
        else:
            IDB = ApplyBRDF2IDB(IDB,insitu_BRDF)
    elif insitu_BRDF == insitu_header['BRDF_correction'] == 'noBRDF':
        wfc.printSpec('%s: BRDF correction not required.' % os.path.basename(insitu_input))
    else:
        wfc.printSpec('%s: BRDF correction %s already applied to in situ data '
              'according to SeaBASS header.' % (os.path.basename(insitu_input), insitu_BRDF))
    ##################### END BRDF #####################

    # Reshuffle variable order and store in netcdf file
    IDB = wfc.reshuffleDatasetVariables(IDB)

    return IDB

def insitu2latLonTimeRanges_batch(options):
    '''
    Create IDB netCDF file and latLonTimeRanges_SetID.csv file by concatenating all SeaBASS files inputted in
    options['insitu_input'].
    param: options: a dictionary, the options specified in config_file.ini + config_defaults.json
    '''

    # SetID will be used to define the output name
    SetID = options['SetID']

    # If non-existent, create path to IDB
    pathIDB = os.path.join(options['path_output'],'IDB')
    if not os.path.exists(pathIDB):
        os.makedirs(pathIDB)


    # IDB will be filled with all convoluted band shifted Rrs's from all the platform/sensors detailed in satellite_datasets.csv
    satellite_datasets = wfc.read_satellite_datasets(options['path_output'])

    # Check mandatory inputs in config_file.ini
    wfc.checkrequiredFields(options, requiredFields=['insitu_input', 'SetID'],
                            message='%s must be defined in config_file.ini')

    # TODO
    IDB_packs = {}
    latLonTime_saved = False

    # iterate over platforms/sensors
    for _,satVal in satellite_datasets.iterrows():

        platform = satVal['Platform']
        sensor   = satVal['Sensor']

        wfc.printSpec('insitu: Spectral matching for sensor %s and platform %s' % (sensor, platform))

        # Define output path: IDB, if exists, skip.
        IDBfile = os.path.join(pathIDB, 'IDB_%s_%s_%s.nc' % (SetID,platform,sensor))
        IDBfile_exists = wfc.exists_remove_file(IDBfile, options['overwrite_IDB'])
        if IDBfile_exists:
            continue

        # latLonFlag = False

        # parse insitu_inputs and iterate in SeaBASS files.
        insitu_inputs = wfc.splitS(options['insitu_input'])

        latLonTimes = []
        IDBs = []
        merge_attributes = {'creation_time':'','contact':'','investigators':'','affiliations':'','experiment':'','cruise':'',}

        for i0, insitu_input0 in enumerate(insitu_inputs):
            # If /full/path not specified, assume the file is (or should be) located under path_output
            if insitu_input0 == os.path.basename(insitu_input0):
                insitu_input = os.path.join(options['path_output'],insitu_input0)
            else:
                insitu_input = insitu_input0

            # Convert to OCDB if input comes in another format.
            insitu_data2OCDBfile(insitu_input,options)

            # Apply SeaBASS sanitiser (Excel sometimes adds unnecessary commas and empty lines)
            _, insitu_input = SeaBASS_revert_Excel_changes(insitu_input)



            if i0 not in IDB_packs:
                IDB_packs[i0] = insitu2latLonTimeRanges_IDB(insitu_input,options)

                # if empty skip
                if len(IDB_packs[i0]['IDB_DF']['lat']) == 0:
                    print('SeaBASS file with header but without content... skipping.')
                    continue

            latLonTime0 = IDB_packs[i0]['latLonTime']
            IDB0 = build_IDB(IDB_packs[i0], platform, sensor, options)


            # Check if duplicate present in submission
            uniqueIDs, countsIDs = np.unique(IDB0.station_IDs.values, return_counts=True)
            duplicatesIDs = uniqueIDs[countsIDs > 1]

            if len(duplicatesIDs) > 0:
                print('Duplicate stations "%s" in SeaBASS submission %s! Removing duplicates' % ('", "'.join(duplicatesIDs), insitu_input))
                IDB0 = IDB0.drop_duplicates(dim='station_IDs')
                latLonTime0 = latLonTime0.drop_duplicates(keep='first')

            # Sort
            latLonTime0 = latLonTime0.sort_index()
            IDB0 = IDB0.sortby('station_IDs')

            # Check sort
            if not list(latLonTime0.index) == list(IDB0.station_IDs.values):
                raise ValueError('Error removing duplicates and sorting latitde/longitude/date/time tuples for insitu input. Please check file: %s' % insitu_input)

            IDBs = IDBs + [IDB0]

            if not latLonTime_saved:
                latLonTimes = latLonTimes + [latLonTime0]

            # # Initialize IDB and latLonTime
            # if not latLonFlag:
            #     latLonTime = latLonTime0.copy()
            #     IDB = IDB0.copy()
            #     latLonFlag = True
            #     continue

            # # Append IDB associated to current SeaBASS submission with previous iterations
            # # Create missing variables and assign missing coordinates on both new and pre-existing IDB and fill with NaN..
            # missing_vars_IDB  = set(IDB0.variables) - set(IDB.variables)  - set(IDB.coords) - set(IDB0.coords)
            # missing_vars_IDB0 = set(IDB.variables)  - set(IDB0.variables) - set(IDB.coords) - set(IDB0.coords)
            # for c in list(IDB.coords) + list(IDB0.coords):
            #     if c not in IDB0.coords:
            #         IDB0 = IDB0.assign_coords({c:IDB[c]})
            #     if c not in IDB.coords:
            #         IDB = IDB.assign_coords({c:IDB0[c]})
            # for var in missing_vars_IDB:
            #     IDB[var] = xr.DataArray(np.nan * np.ones(np.shape(IDB0[var])), coords=IDB0[var].coords)
            # for var in missing_vars_IDB0:
            #     IDB0[var] = xr.DataArray(np.nan * np.ones(np.shape(IDB[var])), coords=IDB[var].coords)
            #
            # # Combine both with "combine_nested" approach
            # IDB = xr.combine_nested([IDB, IDB0],
            #                         concat_dim="station_IDs",
            #                         fill_value=float('nan'),
            #                         combine_attrs='override')

            # Update global attributes
            merge_attributes['creation_time'] = IDB0.attrs['creation_time']
            for at in ['contact', 'investigators', 'affiliations', 'experiment', 'cruise']:
                merge_attributes[at] = ', '.join([merge_attributes[at],IDB0.attrs[at]])

        if len(IDBs) == 0:
            raise ValueError('No insitu data could be extracted from the SeaBASS input(s).')

        IDB = xr.merge(IDBs, join='outer', compat='no_conflicts')
        IDB = IDB.sortby('station_IDs')

        # Write down attributes
        for attr_name,attr_value in merge_attributes.items():
            IDB.attrs[attr_name] = attr_value

        # Save outputs
        wfc.store_netcdf(IDB, IDBfile)

        if not latLonTime_saved:
            latLonTime = pd.concat(latLonTimes)
            latLonTime = latLonTime.sort_index()
            latLonTime.to_csv(os.path.join(options['path_output'],'latLonTimeRanges_%s.csv' % SetID))
            latLonTime_saved = True


    return

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Main script for step insitu.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/full/path/to/config_file.ini'

    options = wfc.config2options(args.config_file)

    insitu2latLonTimeRanges_batch(options)
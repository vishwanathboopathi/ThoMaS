import numpy as np
import argparse
import pandas as pd
import os
import datetime
import xarray as xr

import workflow_common as wfc
import get_ancillary as anc
import hyp2satBands as h2s

import BRDF

import re

'''
Read OCDB submission, do the necessary name, unit conversions + ECMWF ancillary data and store into "IDB" (In situ Data
Base) netCDF4 file.
author: Juan Ignacio Gossn (EUMETSAT)
'''

def field2RootWaveSuffix(field,IDB_config):
    '''
    Separate a given OCDB field into its root and its suffix.
    e.g. field: 'spm_unc' --> root: 'spm', suffix: '_unc'
    e.g. field: 'spm'     --> root: 'spm', suffix: '' (no suffix detected)
    suffix is detected from a set of specified suffixes in IFB_config ("fields_suffixes").
    NB: field suffixes always start with an underscore.

    :param field: a string, the name of the input field.
    :param IDB_config: a dictionary, summarizing the contents of the 'IDB_config' config file.
    :return:
    fieldRoot: a string, the root of the field name.
    fieldSuffix: a string, the suffix of the field name.
    '''
    suffixes       = IDB_config['fields_suffixes']
    spectralFields = IDB_config['fields_spectral']
    fieldSuffix = '_' + field.split('_')[-1]
    if fieldSuffix in suffixes:
        fieldRoot = field[:(-len(fieldSuffix))]
    else:
        fieldRoot = field
        fieldSuffix = ''

    fieldWave = re.findall('\d+\.\d+|\d+', fieldRoot)

    if not fieldWave:
        fieldWave = ''
    elif len(fieldWave) == 1:
        fieldWave = fieldWave[0]
        fieldRoot0 = fieldRoot[:(-len(fieldWave))]
        if fieldRoot0 in spectralFields:
            fieldRoot = fieldRoot0
    else:
        raise IOError('Field name in SeaBASS can only contain one number, indicating the wavelength: %s is not allowed.' % field)

    return fieldRoot,fieldWave,fieldSuffix

def replace_alias(dataset, IDB_config):
    '''
    for each field belonging to 'dataset', replace field's root or field's suffix by the corresponding alias, specified
    in IDB_config. See field2RootWaveSuffix for definition of field root and suffix.

    alias of a field root or field suffix is defined in IDB_config as:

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

        replaceFlag = False
        # replace suffix alias:
        if fieldSuffix + '_alias' in IDB_config:
            fieldSuffix = IDB_config[fieldSuffix + '_alias']
            replaceFlag = True
        # replace root alias
        if fieldRoot + '_alias' in IDB_config:
            fieldRoot = IDB_config[fieldRoot + '_alias']
            replaceFlag = True

        if replaceFlag:
            fieldNew = fieldRoot + fieldWave + fieldSuffix
            if type(dataset) == dict:
                dataset[fieldNew] = dataset.pop(field)
            elif type(dataset) == pd.core.frame.DataFrame:
                dataset = dataset.rename({field: fieldNew}, axis=1)
    return dataset

def readOCDBsubmission(insitu_input):
    '''
    Read header and body of OCDB submission .
    :param insitu_input: /full/path/to/OCDBsubmission
    :return:
    insitu_metadata: a dictionary, with the values of the fields declared in the OCDB submission's header,
        including COMMENT.
    insitu_data: a pd.DataFrame, with the valued of the fields that appear in the body of the ODCB submission.
    insitu_data_units: a dictionary, with the units of the fields that appear in the body of the ODCB submission
    '''

    insitu_metadata = {}
    with open(insitu_input) as file:
        insitu_lines = file.readlines()
        insitu_lines = [line.replace('\n','') for line in insitu_lines]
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
    try:
        assert(len(fields)==len(units))
    except:
        raise ValueError('Check header inputs: /fields, /units. Both must exist and have the same length as the number of columns in the file.')
    insitu_data_units = dict(zip(fields, units))
    try:
        insitu_metadata['comment'] = comment
    except:
        pass

    insitu_data = pd.read_csv(insitu_input,names=insitu_data_units.keys(),skiprows=line)

    return insitu_metadata, insitu_data, insitu_data_units

def extractSpectralFields(IDB_DF,IDB_metadata,IDB_config):

    # Detect submitted spectral fields
    spectralFields = IDB_config['fields_spectral']
    spectralFieldsSubmitted = {}
    for field in IDB_DF:
        fieldRoot,fieldWave,fieldSuffix = field2RootWaveSuffix(field,IDB_config)
        if (fieldRoot in spectralFields) and fieldWave:
            fieldWaveAggreg = fieldRoot + fieldSuffix
            if not fieldWaveAggreg in spectralFieldsSubmitted:
                spectralFieldsSubmitted[fieldWaveAggreg] = []
            spectralFieldsSubmitted[fieldWaveAggreg].append(fieldWave)

    IDB_DF_out       = {}
    IDB_metadata_out = {}

    for specField,specWaves in spectralFieldsSubmitted.items():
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

def insitu2IDB(options):
    '''
    Create Insitu Data Base file.

    :param options:
    :return:
    '''

    # If non-existent, create path to IDB
    pathIDB = options['insitu_path-to-IDB']
    # If non-existent, create subdirectories in the ancillary directory
    if not os.path.exists(pathIDB):
        os.makedirs(pathIDB)

    try:
        insitu_input = options['insitu_input']
        insitu_SetID = options['insitu_SetID']
    except:
        raise ValueError('insitu_SetID and insitu_input must be defined in config_file.ini')

    fileIDB = os.path.join(pathIDB, 'IDB_%s.nc' % insitu_SetID)
    fileLatLonTimeRanges = options['satellite_path-to-latLonTimeRanges']

    print('creating IDB: %s' % insitu_SetID)
    print('creating latLonTimeRanges: %s' % insitu_SetID)

    # If IDB exists, skip the process
    if os.path.exists(fileIDB) and os.path.exists(fileLatLonTimeRanges):
        print('Files already exists: %s and %s !' % (fileIDB, fileLatLonTimeRanges))
        return

    insitu_header, insitu_data, insitu_data_units = readOCDBsubmission(insitu_input)

    ### IDB_config
    IDB_config_path = os.path.join(options['path_CODE_HOME'], 'IDB_config', 'IDB_config')
    IDB_config, IDB_config_sections = wfc.config2options(IDB_config_path, sections=True)

    # Obtain fields: Remove all sections of IDB_config before 'fields_specifications', this one included
    IDB_config_sections_aux = []; removeFlag = True
    for field in IDB_config_sections:
        if not removeFlag:
            IDB_config_sections_aux.append(field)
        if field == 'fields_specifications':
            removeFlag = False
    IDB_fields = IDB_config_sections_aux

    # IDB_config: Split fields_body_mandatory and fields_exclude into lists.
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
            if (fieldRoot not in IDB_fields) and (fieldRoot not in IDB_config['fields_exclude']):
                raise ValueError('Field "%s" is not valid (according to %s). Check header and body of submission: %s' % (field, IDB_config_path, insitu_input))

    # Check if mandatory fields are there...
    for field in IDB_config['fields_body_mandatory']:
        if field not in insitu_data.columns:
            raise IOError('%s should be a column of the submission %s and should have units: %s' % (field,options['insitu_input'],IDB_config[field + '_units']))

    # Check that units are correct
    for field in insitu_data.columns:
        if field not in IDB_config['fields_exclude']:
            fieldRoot, _, fieldSuffix = field2RootWaveSuffix(field, IDB_config)
            if fieldSuffix and (IDB_config[fieldSuffix + '_units'] != 'keep'):
                units_shouldBe = IDB_config[fieldSuffix + '_units']
            else:
                units_shouldBe = IDB_config[fieldRoot + '_units']
            units_are = insitu_data_units[field]
            units_are = units_are.replace('none','unitless')
            if units_are != units_shouldBe:
                raise IOError('Units of %s are incorrect in the body of submission: %s'
                              '\nShould be %s, are %s instead.' % (field, insitu_input, units_shouldBe, units_are))

    # Exclude fields if listed in fields_exclude (see IDB_config)
    for field in insitu_data.columns:
        if (field in IDB_config['fields_exclude']) and (field != 'station'):
            insitu_data = insitu_data.drop(columns=[field])

    # Replace 'NA' (string) with proper np.nan:
    insitu_data = insitu_data.replace('NA', np.NaN)

    ## Define stations

    # Create station if station ID is not defined
    if 'station' not in insitu_data.columns:
        if 'station' in insitu_header.keys():
            insitu_data['station'] = insitu_header['station']
        else:
            insitu_data['station'] = [('%05d' % st) for st in range(insitu_data.shape[0])]

    # Station prefix comes from 'insitu_SetID' (defined in config_file.ini)
    insitu_data['station'] = insitu_SetID + '-' + insitu_data['station'].astype(str)
    insitu_data = insitu_data.set_index('station')

    # Create fields "acquisition_time", "time_start" and "time_stop" from fields "time" and "date" and the tolerance
    # threshold set for insitu-satellite matchups.
    # time_start and time_stop
    try:
        insitu_data['acquisition_time'] = pd.to_datetime(insitu_data['date'].astype(str).map(str) + 'T' + insitu_data['time'].astype(str).map(str))
        insitu_data = insitu_data.drop(['date','time'],axis=1)
    except:
        raise IOError('Check fields "date" (yyyymmdd) and "time" (hh:mm:ss) in insitu file: %s' % insitu_input)

    try:
        toleranceTime = int(options['insitu_satelliteTimeToleranceSeconds'])
    except:
        raise IOError('Must provide "insitu_satelliteTimeToleranceSeconds" in config file, and must be an integer!')
    insitu_data['time_start'] = (insitu_data['acquisition_time'] - datetime.timedelta(seconds=toleranceTime)).values
    insitu_data['time_stop']  = (insitu_data['acquisition_time'] + datetime.timedelta(seconds=toleranceTime)).values

    for timeCol in  ['time_start','time_stop','acquisition_time']:
        insitu_data[timeCol] = insitu_data[timeCol].astype(str).str.replace(' ','T')

    insitu_data_cols = list(insitu_data)
    insitu_data_cols.insert(0, insitu_data_cols.pop(insitu_data_cols.index('acquisition_time')))
    insitu_data = insitu_data.loc[:, insitu_data_cols]

    # Convert fields to standard IDB/EDB/MDB names and units
    insitu_data_metadata = {}
    for field in insitu_data:
        fieldRoot,fieldWave,fieldSuffix = field2RootWaveSuffix(field,IDB_config)
        if fieldRoot + '_convert_name' in IDB_config:
            new_field_name = IDB_config[fieldRoot + '_convert_name'] + fieldWave + fieldSuffix
            insitu_data = insitu_data.rename({field: new_field_name}, axis=1)
        else:
            new_field_name = field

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
        if not fieldSuffix:
            if IDB_config[fieldRoot + '_dtype'] != 'spectral':
                insitu_data[field] = insitu_data[field].astype(IDB_config[fieldRoot + '_dtype'])
            else:
                insitu_data[field] = insitu_data[field].astype('float64')
        elif IDB_config[fieldSuffix + '_dtype'] == 'keep':
            insitu_data[field] = insitu_data[field].astype(IDB_config[fieldRoot + '_dtype'])
        else:
            insitu_data[field] = insitu_data[field].astype(IDB_config[fieldSuffix + '_dtype'])

    # latLonTime
    latLonTime = insitu_data[['lat','lon','time_start','time_stop']]
    latLonTime = latLonTime.rename({'lat': 'Lat', 'lon': 'Lon'}, axis=1)
    latLonTime.index.name = 'StationID'
    latLonTime.to_csv(options['satellite_path-to-latLonTimeRanges'])

    # # Ancillary data
    ancillary_allStations,ancillary_allStations_metadata = anc.get_ancillary_batch(insitu_data, pathIDB)

    # Concatenate insitu_data and ancillary
    IDB_DF       = pd.concat([insitu_data,ancillary_allStations], axis=1)
    IDB_metadata = {}
    IDB_metadata.update(insitu_data_metadata)
    IDB_metadata.update(ancillary_allStations_metadata)

    # Add global attributes to EDB

    IDB_coordinates = {}
    IDB_coordinates['stations'] = list(IDB_DF.index)

    IDB_DF,IDB_metadata = extractSpectralFields(IDB_DF,IDB_metadata,IDB_config)

    for field,metadata in IDB_metadata.items():
        if 'bands' in metadata:
            IDB_coordinates[field + '_bands'] = [float(b) for b in metadata['bands']]

    IDB = xr.Dataset()
    IDB.attrs['description'] = 'In situ database file (IDB) for insitu set %s (in situ information from %s combined with ' \
                               'ancillary information (astronomical, meteorological, atmospheric composition).' % (insitu_SetID,insitu_input)

    IDB.attrs = wfc.DB_general_attributes(IDB.attrs)

    data_arrays_dims = {}
    for prod in IDB_DF:
        data_arrays_dims[prod] = ['stations']
        if 'bands' in IDB_metadata[prod]:
            data_arrays_dims[prod].append(prod + '_bands')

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

    IDB = h2s.convolutionSpectralProds(IDB,options)
    IDB = BRDF.ApplyBRDF(IDB,options)
    IDB = wfc.reshuffleDatasetVariables(IDB)

    IDB.to_netcdf(path=fileIDB,mode='w',engine='netcdf4')

def insitu2satellite_datasets(options):
    # Generate satellite_datasets file
    if os.path.exists(options['satellite_datasets']):
        print('satellite_datasets file already exists! %s' % options['satellite_datasets'])
    else:

        insitu_SetID = options['insitu_SetID']

        EUMETSATdataStoreCollectionsPath = os.path.join(options['path_CODE_HOME'], 'collections_EUMETSATdataStore.csv')
        EUMETSATdataStoreCollections = pd.read_csv(EUMETSATdataStoreCollectionsPath, dtype=str)
        EUMETSATdataStorePlatforms = EUMETSATdataStoreCollections['Platforms'].str.split(';', expand=True)

        satellite_datasets_columns = ['SetID','Platform','Sensor','Level','Processor','Collection','Resolution','path_to_latLonTimeRanges','path_to_SatData','path_to_minifiles','path_to_EDB']
        satellite_datasets = pd.DataFrame(columns=satellite_datasets_columns)
        setNum = -1

        collections = wfc.splitS(options['satellite_collections'])
        resolutions = wfc.splitS(options['satellite_resolutions'])
        platforms   = wfc.splitS(options['satellite_platforms'  ])

        for collection in collections:
            for resolution in resolutions:
                for platform in platforms:
                    setNum += 1
                    cond = (EUMETSATdataStoreCollections['Collection'] == collection) & \
                           (EUMETSATdataStoreCollections['Resolution'] == resolution) & \
                           (EUMETSATdataStorePlatforms == platform).any(axis=1)
                    if np.sum(cond) != 1:
                        raise IOError('The combination (collection = %s, resolution = %s, platform = %s) is not defined or multiply defined at %s'
                                      % (collection, resolution, platform, EUMETSATdataStoreCollectionsPath))

                    satellite_datasets.loc[setNum,'SetID'               ] = insitu_SetID
                    satellite_datasets.loc[setNum,'Platform'            ] = platform
                    satellite_datasets.loc[setNum,'Sensor'              ] = EUMETSATdataStoreCollections.loc[cond,'Sensor'].values[0]
                    satellite_datasets.loc[setNum,'Level'               ] = EUMETSATdataStoreCollections.loc[cond,'Level'].values[0]
                    satellite_datasets.loc[setNum,'Processor'           ] = EUMETSATdataStoreCollections.loc[cond,'Processor'].values[0]
                    satellite_datasets.loc[setNum,'Collection'          ] = EUMETSATdataStoreCollections.loc[cond,'Collection' ].values[0]
                    satellite_datasets.loc[setNum,'Resolution'          ] = EUMETSATdataStoreCollections.loc[cond,'Resolution' ].values[0]
                    satellite_datasets.loc[setNum,'path_to_latLonTimeRanges'] =             options['satellite_path-to-latLonTimeRanges']
                    satellite_datasets.loc[setNum,'path_to_SatData'         ] = '%s:%s'  % (options['satellite_source'],options['satellite_path-to-SatData'])
                    satellite_datasets.loc[setNum,'path_to_minifiles'       ] =             options['satellite_path-to-minifiles'       ]
                    satellite_datasets.loc[setNum,'path_to_EDB'             ] =             options['satellite_path-to-EDB'             ]

        satellite_datasets.to_csv(options['satellite_datasets'],index=False)

def insitu2latLonTime_main(options):
    insitu2satellite_datasets(options)
    insitu2IDB(options)


if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################

    # TODO
    # ECMWF errors:
    # Missing/incomplete configuration file: /tcenas/home/gossn/.cdsapirc
    # Client has not agreed to the required terms and conditions.. To access this resource, you first need to accept the termsof 'Licence to use Copernicus Products' at https://cds.climate.copernicus.eu/cdsapp/#!/terms/licence-to-use-copernicus-products

    '''
    # Config file must contain

    NB: could contain other additional fields, but not mandatory at this stage
    '''

    parser = argparse.ArgumentParser(description="Obtain a list of SatData according to specifications.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_file.ini'
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Delgado_BahiaBlanca_20210629/config_file.ini'

    options = wfc.config2options(config_file.config_file)

    insitu2latLonTime_main(options)
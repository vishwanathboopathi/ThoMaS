import os
import pandas as pd
import numpy as np

import workflow_common as wfc

'''
Build satellite_datasets.csv file according to inputted options in config_file.ini.
See README.md for examples of satellite_datasets.csv

author: Juan Ignacio Gossn (EUMETSAT)
'''


def buildSatelliteDatasets(options, save_flag=True):
    '''
    Purpose: Generate satellite_datasets file (if not currently existing)
    :param options: a dictionary, containing all the options declared in config_file.ini
    :param save_flag: a boolean, if True save satellite_datasets dataframe to CSV
    :return:
    satellite_datasets a dataFrame, with the satellite_datasets.
    It will store satellite_datasets.csv under path_output (config_file.ini)
    '''

    # If insitu_spectralMatch is 'False':
    # - satellite_datasets.csv not required.
    # - workflow should contain only step insitu
    if not options['insitu_spectralMatch']:
        if options['workflow'] != 'insitu':
            raise ValueError('If insitu_spectralMatch is set to "False" then workflow should only contain step insitu.')
        return

    # Check required fields
    wfc.checkrequiredFields(options, requiredFields=['path_CODE_HOME','path_output'],
                            message='Field %s should be specified in the inputted config_file.ini (GUI Settings)!')

    # Create path_output if inexistent
    path_output = options['path_output']
    if not os.path.exists(path_output):
        os.makedirs(path_output)

    # Remove if file already exists
    path_satellite_datasets = os.path.join(path_output,'satellite_datasets.csv')
    if os.path.exists(path_satellite_datasets):
        os.remove(path_satellite_datasets)

    wfc.checkrequiredFields(options, requiredFields=['SetID'],message='Field %s should be specified in the inputted config_file.ini (GUI: Folder to Satellite Data)!')

    wfc.printSpec('Building satellite_datasets file from specified options in config_file...')

    # Check required field
    wfc.checkrequiredFields(options,requiredFields=['satellite_collections','satellite_levels','satellite_resolutions',
                                                    'satellite_platforms','satellite_source','satellite_path-to-SatData'],
                            message='Field %s should be specified in the inputted config_file.ini (GUI Settings)!')

    # Initialise output
    SetID = options['SetID']

    collectionsPath = os.path.join(options['path_CODE_HOME'], 'collections.csv')
    collectionsCatalogue = wfc.read_CSV_table(collectionsPath)
    platformsCatalogue = collectionsCatalogue['Platforms'].str.split(';', expand=True)

    satellite_datasets_columns = ['SetID','Platform','Sensor','Level','Processor','Collection','Resolution',
                                  'path_to_latLonTimeRanges','path_to_SatData']
    satellite_datasets = pd.DataFrame(columns=satellite_datasets_columns)
    setNum = -1

    collections = wfc.splitS(options['satellite_collections'])
    levels = wfc.splitS(options['satellite_levels'])
    resolutions = wfc.splitS(options['satellite_resolutions'])
    platforms   = wfc.splitS(options['satellite_platforms'  ])

    # Satellite source check
    satellite_source_options = ['online','local','EUMETSATdataStore','EUMETSATdataLake','NASA_OBPG','query_local_DB_vertices']
    if not options['satellite_source'] in satellite_source_options:
        raise ValueError('satellite_source should be any of: %s, %s instead.' %
                         (', '.join(satellite_source_options),options['satellite_source']))

    # satellite sources to replace alias "online" in options['satellite_source']. For a given collection, the satellite
    # source will be assigned when an existent ID is given.
    # e.g. 'EUMETSATdataStore' will be assigned to a given collection if 'EUMETSATdataStore_IDs' is not None
    # (this is the case for e.g. operational L2 OLCI FR data)
    satellite_sources = ['EUMETSATdataStore','NASA_OBPG']

    # Check for all valid combinations of collection, resolution, and platform according to collections.csv
    for collection in collections:
        for level in levels:
            for resolution in resolutions:
                for platform in platforms:
                    # collection can be also an alias. Then take proper collectionID to build satellite_datasets.csv
                    cond = ((collectionsCatalogue['CollectionAlias'] == collection) | (collectionsCatalogue['Collection'] == collection)) & \
                           (collectionsCatalogue['Level'] == level) & \
                           (collectionsCatalogue['Resolution'] == resolution) & \
                           (platformsCatalogue == platform).any(axis=1)

                    if np.sum(cond) > 1:
                        raise ValueError('The combination (collection = %s, resolution = %s, platform = %s) is multiply defined at %s'
                                      % (collection, resolution, platform, collectionsPath))
                    elif np.sum(cond) == 0:
                        continue
                    else:
                        setNum += 1

                    if options['satellite_source'] == 'online':
                        satellite_source = ''
                        for source in satellite_sources:
                            source_flag = not collectionsCatalogue.loc[cond,source + '_IDs'].isna().values[0]
                            if source_flag:
                                if satellite_source:
                                    raise ValueError('Collection online source is multiply defined! Check row %i in ThoMaS/collections.csv' % (setNum+1))
                                else:
                                    satellite_source = source
                    else:
                        satellite_source = options['satellite_source']

                    satellite_datasets.loc[setNum,'SetID'                   ] = SetID
                    satellite_datasets.loc[setNum,'Platform'                ] = platform
                    satellite_datasets.loc[setNum,'Sensor'                  ] = collectionsCatalogue.loc[cond,'Sensor'].values[0]
                    satellite_datasets.loc[setNum,'Level'                   ] = collectionsCatalogue.loc[cond,'Level'].values[0]
                    satellite_datasets.loc[setNum,'Processor'               ] = collectionsCatalogue.loc[cond,'Processor'].values[0]
                    satellite_datasets.loc[setNum,'Collection'              ] = collectionsCatalogue.loc[cond,'Collection' ].values[0]
                    satellite_datasets.loc[setNum,'Resolution'              ] = collectionsCatalogue.loc[cond,'Resolution' ].values[0]
                    satellite_datasets.loc[setNum,'path_to_latLonTimeRanges'] = os.path.join(path_output,'latLonTimeRanges.csv')
                    satellite_datasets.loc[setNum,'path_to_SatData'         ] = '%s:::%s'  % (satellite_source,options['satellite_path-to-SatData'])

    # No valid combinations of collection, resolution, platform were found!
    if setNum == -1:
        raise ValueError('No valid combination of collection, resolution, platform was found when building satellite_datasets.csv!'
                         'Check inputs satellite_collections, satellite_resolutions and satellite_platforms in config_file.ini')

    # Save to CSV
    if save_flag:
        satellite_datasets.to_csv(path_satellite_datasets,index=False)

    return satellite_datasets
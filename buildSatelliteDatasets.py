import os
import pandas as pd
import numpy as np

import workflow_common as wfc

def buildSatelliteDatasets(options):
    # Generate satellite_datasets file
    path_satellite_datasets = os.path.join(options['path_output'],'satellite_datasets.csv')
    if os.path.exists(path_satellite_datasets):
        print('satellite_datasets file already exists! %s' % path_satellite_datasets)
    else:
        print('Build satellite_datasets file from specified options in config_file...')

        requiredFields = ['SetID','satellite_collections','satellite_resolutions','satellite_platforms',
                          'satellite_source','satellite_path-to-SatData','satellite_datasets']

        # Check whether all the required fields are specified in "options":
        for field in requiredFields:
            if field not in options:
                IOError('Field %s should be specified in the inputted config_file.ini' % field)

        SetID = options['SetID']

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

                    satellite_datasets.loc[setNum,'SetID'                   ] = SetID
                    satellite_datasets.loc[setNum,'Platform'                ] = platform
                    satellite_datasets.loc[setNum,'Sensor'                  ] = EUMETSATdataStoreCollections.loc[cond,'Sensor'].values[0]
                    satellite_datasets.loc[setNum,'Level'                   ] = EUMETSATdataStoreCollections.loc[cond,'Level'].values[0]
                    satellite_datasets.loc[setNum,'Processor'               ] = EUMETSATdataStoreCollections.loc[cond,'Processor'].values[0]
                    satellite_datasets.loc[setNum,'Collection'              ] = EUMETSATdataStoreCollections.loc[cond,'Collection' ].values[0]
                    satellite_datasets.loc[setNum,'Resolution'              ] = EUMETSATdataStoreCollections.loc[cond,'Resolution' ].values[0]
                    satellite_datasets.loc[setNum,'path_to_latLonTimeRanges'] = os.path.join(options['path_output'],'latLonTimeRanges.csv')
                    satellite_datasets.loc[setNum,'path_to_SatData'         ] = '%s:%s'  % (options['satellite_source'],options['satellite_path-to-SatData'])

        satellite_datasets.to_csv(path_satellite_datasets,index=False)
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

        collectionsPath = os.path.join(options['path_CODE_HOME'], 'collections.csv')
        collectionsCatalogue = pd.read_csv(collectionsPath, dtype=str)
        platformsCatalogue = collectionsCatalogue['Platforms'].str.split(';', expand=True)

        satellite_datasets_columns = ['SetID','Platform','Sensor','Level','Processor','Collection','Resolution','path_to_latLonTimeRanges','path_to_SatData','path_to_minifiles','path_to_EDB']
        satellite_datasets = pd.DataFrame(columns=satellite_datasets_columns)
        setNum = -1

        collections = wfc.splitS(options['satellite_collections'])
        resolutions = wfc.splitS(options['satellite_resolutions'])
        platforms   = wfc.splitS(options['satellite_platforms'  ])

        for collection in collections:
            for resolution in resolutions:
                for platform in platforms:
                    cond = (collectionsCatalogue['Collection'] == collection) & \
                           (collectionsCatalogue['Resolution'] == resolution) & \
                           (platformsCatalogue == platform).any(axis=1)
                    if np.sum(cond) > 1:
                        raise IOError('The combination (collection = %s, resolution = %s, platform = %s) is multiply defined at %s'
                                      % (collection, resolution, platform, collectionsPath))
                    elif np.sum(cond) == 0:
                        print(collection, resolution, platform)
                        continue
                    else:
                        setNum += 1

                    satellite_datasets.loc[setNum,'SetID'                   ] = SetID
                    satellite_datasets.loc[setNum,'Platform'                ] = platform
                    satellite_datasets.loc[setNum,'Sensor'                  ] = collectionsCatalogue.loc[cond,'Sensor'].values[0]
                    satellite_datasets.loc[setNum,'Level'                   ] = collectionsCatalogue.loc[cond,'Level'].values[0]
                    satellite_datasets.loc[setNum,'Processor'               ] = collectionsCatalogue.loc[cond,'Processor'].values[0]
                    satellite_datasets.loc[setNum,'Collection'              ] = collectionsCatalogue.loc[cond,'Collection' ].values[0]
                    satellite_datasets.loc[setNum,'Resolution'              ] = collectionsCatalogue.loc[cond,'Resolution' ].values[0]
                    satellite_datasets.loc[setNum,'path_to_latLonTimeRanges'] = os.path.join(options['path_output'],'latLonTimeRanges.csv')
                    satellite_datasets.loc[setNum,'path_to_SatData'         ] = '%s:%s'  % (options['satellite_source'],options['satellite_path-to-SatData'])

        satellite_datasets.to_csv(path_satellite_datasets,index=False)
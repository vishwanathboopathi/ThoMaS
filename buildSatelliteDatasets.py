import os
import pandas as pd
import numpy as np
from itertools import combinations
import random
import string

import workflow_common as wfc

'''
Build satellite_datasets.csv file according to inputted options in config_file.ini.
See README.md for examples of satellite_datasets.csv

author: Juan Ignacio Gossn (EUMETSAT)
'''


def check_hash_correctness(hash_candidate, allCollectionTags, hash5_repo):
    '''
    Check hash format correctness
    - Should be of the format ##### where ##### belongs to the repo of 5-letter words e.g. "ABBOT"
    - Should not be repeated in allCollectionTags

    hash_candidate: a string, the candidate hash
    allCollectionTags: a list. Hash candidate should appear in list only once.
    '''

    # Check if hash is correct (belongs to the hash5_repo and is not repeated). Otherwise, replace
    try:
        hash_correct = hash_candidate in hash5_repo
        hash_correct = hash_correct and (len([h for h in allCollectionTags if h == hash_candidate]) == 1)
        assert(hash_correct)
    except:
        hash_correct = False
        hash_replaced = random.choice(hash5_repo)
        allCollectionTags.remove(hash_candidate)
        allCollectionTags.append(hash_replaced)
    else:
        hash_replaced = hash_candidate

    return hash_correct, hash_replaced, allCollectionTags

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
    if os.path.exists(path_satellite_datasets) and save_flag:
        os.remove(path_satellite_datasets)

    # Check required field
    wfc.checkrequiredFields(options, requiredFields=['SetID'],message='Field %s should be specified in the inputted config_file.ini (GUI Settings)!')

    wfc.printSpec('Building satellite_datasets file from specified options in config_file...')

    # Check required field
    wfc.checkrequiredFields(options,requiredFields=['satellite_collections','satellite_levels','satellite_resolutions',
                                                    'satellite_platforms','satellite_source'],
                            message='Field %s should be specified in the inputted config_file.ini (GUI Settings)!')

    # Initialise output
    SetID = options['SetID']

    # Read collections catalogue
    collectionsPath = os.path.join(options['path_CODE_HOME'], 'collections.csv')
    collectionsCatalogue = wfc.read_CSV_table(collectionsPath)

    # Read collection hash repo
    with open(os.path.join(os.path.dirname(__file__), 'ANC', 'five_letters_inventory.txt'), 'r', errors='ignore') as f:
        hash5_repo = f.readlines()[0].split(',')
        hash5_repo = [f.upper() for f in hash5_repo]

    # List of uncorrected collection hashes
    hashes_uncorrected = sorted(list(collectionsCatalogue['CollectionHash'].values), key=lambda x: str(type(x)) + str(x))

    # Create/check/correct hashes
    allCollectionTags =  list(collectionsCatalogue['CollectionHash' ].values)
    allCollectionTags += list(collectionsCatalogue['Collection'     ].values)
    allCollectionTags += list(collectionsCatalogue['CollectionAlias'].values)

    # Iterate over hashes
    for i, row in collectionsCatalogue.iterrows():

        # Iterate until hash is correct (could be repeated...)
        hash_candidate = row['CollectionHash']
        hash_correct = False
        while not hash_correct:
            hash_correct, hash_candidate, allCollectionTags = check_hash_correctness(hash_candidate, allCollectionTags, hash5_repo)

        # Replace in catalogue
        collectionsCatalogue['CollectionHash'].iloc[i] = hash_candidate

    # Check if any has was corrected. If yes, overwrite catalogue
    hashes_corrected = sorted(list(collectionsCatalogue['CollectionHash'].values), key=lambda x: str(type(x)) + str(x))
    if not np.all(hashes_uncorrected == hashes_corrected):
        collectionsCatalogue.to_csv(collectionsPath, index=False)

    # Check collection hashes, names and aliases
    collectionsTags = {}
    collectionsTags['hash'] = collectionsCatalogue['CollectionHash']
    collectionsTags['name'] = collectionsCatalogue['Collection']
    collectionsTags['alias'] = collectionsCatalogue['CollectionAlias']

    # Check forbidden characters ":" and " "
    forbidden_characters = [' ', ':']
    for forbidden_character in forbidden_characters:
        for k,v in collectionsTags.items():
            wrongly_named = [tag for tag in v.values if forbidden_character in tag]
            if len(wrongly_named) > 0:
                raise ValueError('Collection %s(s) "%s" contains one of the following forbidden characters: "%s" '
                                 'Please correct in collections.csv and re-run.' % (
                                    k, '", "'.join(wrongly_named), '", "'.join(forbidden_characters)))

    # Check that collection hashes are not multiply defined (CHECK may be redundant)
    duplicatedHashes = '", "'.join(list(set(collectionsTags['hash'][collectionsTags['hash'].duplicated().values])))
    if len(duplicatedHashes) > 0:
        raise ValueError('Collection hashes must be unique. Following hashes are duplicated: "%s". '
                         'Please correct in collections.csv and re-run.' % (duplicatedHashes))

    # Check that none of the collection names, hashes or aliases coincide.
    collTagPairs = list(combinations(collectionsTags.keys(), 2))
    for collTagPair in collTagPairs:
        tag0 = list(set(collectionsTags[collTagPair[0]].values))
        tag1 = list(set(collectionsTags[collTagPair[1]].values))

        in_both = list(set([t for t in tag0 if t in tag1]))
        if len(in_both) > 0:
            raise ValueError('The following are both a collection %s and a collection %s: "%s". '
                             '\nThis is forbidden, please correct in collections.csv and re-run.' % (
                                collTagPair[0], collTagPair[1], ', '.join(in_both)))

    # Initialize satellite_datasets output
    satellite_datasets_columns = ['SetID','Platform','Sensor','Level','Processor','Collection','CollectionHash','Resolution',
                                  'path_to_latLonTimeRanges','path_to_SatData']
    satellite_datasets = pd.DataFrame(columns=satellite_datasets_columns)
    setNum = -1

    # Define iteration variables
    collections = wfc.splitS(options['satellite_collections'])
    levels = wfc.splitS(options['satellite_levels'])
    resolutions = wfc.splitS(options['satellite_resolutions'])
    platforms   = wfc.splitS(options['satellite_platforms'  ])

    platformsCatalogue = collectionsCatalogue['Platforms'].str.split(';', expand=True)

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
        collectionCond = (collectionsCatalogue['Collection'     ] == collection) | (
                          collectionsCatalogue['CollectionHash' ] == collection) | (
                          collectionsCatalogue['CollectionAlias'] == collection)
        for level in levels:
            for resolution in resolutions:
                for platform in platforms:

                    # Find corresponding row in collections.csv (input table, global) to fill in satellite_datasets.csv (output table, specific to run)
                    cond = collectionCond & \
                           (collectionsCatalogue['Level'] == level) & \
                           (collectionsCatalogue['Resolution'] == resolution) & \
                           (platformsCatalogue == platform).any(axis=1)

                    # Multiply defined?
                    if np.sum(cond) > 1:
                        raise ValueError('The combination (collection = %s, resolution = %s, platform = %s) is multiply defined at %s'
                                      % (collection, resolution, platform, collectionsPath))
                    elif np.sum(cond) == 0: # combination not found
                        continue
                    else: # combination found
                        setNum += 1

                    # Collect collection info
                    collectionTags = {}
                    collectionTags['name']  = collectionsCatalogue.loc[cond,'Collection'].values[0]
                    collectionTags['hash']  = collectionsCatalogue.loc[cond,'CollectionHash'].values[0]
                    collectionTags['alias'] = collectionsCatalogue.loc[cond,'CollectionAlias' ].values[0]

                    # Get collection-specific path to SatData defined in config options
                    path_SatData = None
                    for v in collectionTags.values():
                        path_SatData = options.get('satellite_path-to-SatData_%s' % v)
                        if path_SatData is not None:
                            break

                    # If no collection-specific path provided in options, take global "satellite_path-to-SatData"
                    if path_SatData is None:
                        path_SatData = options.get('satellite_path-to-SatData')

                    # If no path detected: Error
                    if path_SatData is None:
                        raise ValueError('Path to satellite data products is undefined for %s' % ', '.join(['collection %s "%s"' % (k,v) for k,v in collectionTags.items()]))

                    # Check for forbidden string ":::" in path
                    if ":::" in path_SatData:
                        raise ValueError('Path to satellite data "%s" contains the forbidden string ":::", change path and re-run ThoMaS.' % path_SatData)

                    # Check satellite data source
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

                    # Fill satellite datasets dataframe
                    satellite_datasets.loc[setNum,'SetID'                   ] = SetID
                    satellite_datasets.loc[setNum,'Platform'                ] = platform
                    satellite_datasets.loc[setNum,'Sensor'                  ] = collectionsCatalogue.loc[cond,'Sensor'].values[0]
                    satellite_datasets.loc[setNum,'Level'                   ] = collectionsCatalogue.loc[cond,'Level'].values[0]
                    satellite_datasets.loc[setNum,'Processor'               ] = collectionsCatalogue.loc[cond,'Processor'].values[0]
                    satellite_datasets.loc[setNum,'Collection'              ] = collectionTags['name']
                    satellite_datasets.loc[setNum,'CollectionAlias'         ] = collectionTags['alias']
                    satellite_datasets.loc[setNum,'CollectionHash'          ] = collectionTags['hash']
                    satellite_datasets.loc[setNum,'Resolution'              ] = collectionsCatalogue.loc[cond,'Resolution' ].values[0]
                    satellite_datasets.loc[setNum,'path_to_latLonTimeRanges'] = os.path.join(path_output,'latLonTimeRanges_%s.csv' % SetID)
                    satellite_datasets.loc[setNum,'path_to_SatData'         ] = '%s:::%s'  % (satellite_source,path_SatData)

    # No valid combinations of collection, resolution, platform were found!
    if setNum == -1:
        raise ValueError('No valid combination of collection, resolution, platform was found when building satellite_datasets.csv!'
                         'Check inputs satellite_collections, satellite_resolutions and satellite_platforms in config_file.ini')

    # Save to CSV
    if save_flag:
        satellite_datasets.to_csv(path_satellite_datasets,index=False)

    return satellite_datasets
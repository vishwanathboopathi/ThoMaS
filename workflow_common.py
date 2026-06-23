#!/usr/bin/env python
# coding: utf-8
#%%

import configparser
import numpy as np
import warnings
warnings.filterwarnings('ignore')
import glob
import datetime
import os
import shutil
import pandas as pd
import ephem
import json
from time import sleep
from itertools import combinations, product
from collections import OrderedDict
# import pysolar.solar as pysol --> GPL license, not belonging to BSD

import ThoMaS_statistics as thomstat

'''
This script contains many of the 'common' functions used by more than one routine in ThoMaS.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def get_last_commit():
    '''TODO'''
    repo_path = os.path.dirname(__file__)
    head_file = os.path.join(repo_path, '.git', 'HEAD')
    ref = open(head_file, 'r').readlines()[0].strip()
    if ref.startswith("ref:"):
        ref_path = os.path.join(repo_path, '.git', ref.split(" ")[1])
        return open(ref_path, 'r').readlines()[0].strip()
    else:
        return ref

break_json = os.path.join(os.path.dirname(__file__), 'ThoMaS_break.json')

def ThoMaS_break_True():
    '''TODO'''
    data = {'ThoMaS_break': True}
    with open(break_json, 'w') as f:
        json.dump(data, f)

def ThoMaS_break_False():
    '''TODO'''
    data = {'ThoMaS_break': False}
    with open(break_json, 'w') as f:
        json.dump(data, f)

def printSpec(print_string):
    '''TODO'''


    if len(print_string) > 0:
        print(print_string)
    with open(break_json, 'r') as f:
        try:
            ThoMaS_break = json.load(f)
        except:
            ThoMaS_break = {'ThoMaS_break': False}
    if ThoMaS_break['ThoMaS_break']:
        raise ValueError('ThoMaS interrupted: exiting')

def set_path_CODE_HOME(options):
    '''
    Purpose: set path_CODE_HOME if inexistent

    :param options: dictionary, containing the info of config_file.ini.
    :return:
    options: modified (path_CODE_HOME added if previously inexistent)
    '''
    if 'path_CODE_HOME' not in options:
        options['path_CODE_HOME'] = os.path.dirname(__file__)
    if not all([os.path.exists(os.path.join(options['path_CODE_HOME'], file)) for file in ['main.py','workflow_common.py']]):
        raise ValueError('Path to ThoMaS CODE_HOME (%s) is set incorrectly! Try setting it manually (and correctly) in '
                         'config_file.ini:\n\n[global]\npath_CODE_HOME: /full/path/to/ThoMaS' % options['path_CODE_HOME'])
    return options

def checkrequiredFields(inputDict, requiredFields=[], message='Mandatory field %s missing'):
    '''
    Purpose: Check whether all the 'requiredFields' are specified in 'inputDict', otherwise, raise error with 'message':
    :param inputDict: an input dictionary
    :param requiredFields: a list (of strings)
    :param message: a string containing one %s character (corresp. missing field will be filled in)
    :return: (nothing)
    '''

    for field in requiredFields:
        if field not in inputDict:
            raise KeyError(message % field)

    return

def read_CSV_table(path_to_table):
    '''
    Read input CSV table using pandas, avoiding issues with blank spaces.
    param: path_to_table, a string, /full/path/to/input/CSV/table
    '''

    table = pd.read_csv(path_to_table, skipinitialspace=True, na_values=[""], dtype=str)
    table.replace(r'^\s*$', pd.NA, regex=True, inplace=True)

    return table

def get_dirs_with_only_files(directory,result=list()):
    '''
    Get a list of full paths to subdirectories containing only files and no further subdirectories.
    Will not list master directory (path_to_SatData)

    :param directory: /full/path/to/query/directory
    :param result: a list, containing the accumulated results (this is a recursive function).
    '''

    # os.scandir: supposedly more efficient than os.walk
    with os.scandir(directory) as entries:
        for entry in entries:
            # Only subdirectories will be potentially listed...
            if entry.is_dir(follow_symlinks=False):
                subdir_path = entry.path
                try:
                    # If everything inside subdir_path is a file, then list, otherwise skip.
                    with os.scandir(subdir_path) as sub_entries:
                        has_only_files = True
                        # Check if everything inside is just files
                        for sub_entry in sub_entries:
                            if sub_entry.is_dir(follow_symlinks=False):  # Contains a subdirectory
                                has_only_files = False
                                break
                        # If everything inside is just files, then list, else check in contained sub-directories
                        if has_only_files:
                            result.append(subdir_path)
                        else:
                            result = get_dirs_with_only_files(subdir_path, result=result)
                except:
                    pass
    return result

def list_files_in_directory(directory):
    '''
    List all files in directory including those in sub-directories
    '''
    file_list = []
    for root, _, files in os.walk(directory):
        for file in files:
            file_list.append(os.path.join(root, file))
    return file_list

def check_image_names(imgPaths, setInfo, FS, product_stage='SatData'):
    '''
    Check whether the images provided in imgPaths have names compatible with the given "setInfo" and file structure "FS".
    param imgPaths: a list of strings, each potentially satisfying being an image name following the specifications provided at "setInfo" and "FS"
    param product_stage: a string, either 'SatData' or 'minifiles' (default is 'SatData').
    return:
    imgPaths_checked: a list of strings, a subset of imgPaths satisfying the criteria as above.
    '''

    # imgTag: how the name of the file should look like
    imgTag = FS['%s_name_format' % product_stage]

    # Check imgTags
    imgPaths_checked_tags = [imgPath for imgPath in imgPaths if glob.fnmatch.fnmatch(os.path.basename(imgPath), imgTag)]

    # Check for properties in the file name detailed in the corresponding SatData_minifiles_config file:
    imgPaths_checked = []

    for imgPath in imgPaths_checked_tags:
        img = os.path.basename(imgPath)
        status = True
        # Check properties in name
        checks = splitS(FS.get('%s_namse_check' % product_stage))
        for check in checks:
            try:
                property = check.split('_')[0]
                start = int(check.split('_')[1].split(':')[0])
                end = int(check.split('_')[1].split(':')[1])
                if not setInfo[property] == img[start:end]:
                    status = False
                    break
            except:
                raise ValueError('Check "%s_name_check" entry in SatData_minifiles_config/%s_%s_%s_%s' % (
                product_stage,
                setInfo['Processor'],
                setInfo['Level'],
                setInfo['Platform'],
                setInfo['Sensor']))

        if status:
            imgPaths_checked += [imgPath]

    return imgPaths_checked

def listlog(pathFile,logfileName,fileName):
    '''
    Purpose of this function:
    If the log "/pathFile/logfileName" exists, it checks whether fileName is among the lines of the log.
    If it does not exist, it creates it and returns fileInList=False.

    :param pathFile: string, path to log file
    :param logfileName: string, name of log file
    :param fileName: string, name of SatData
    :return: a bool, fileInList, True if /pathFile/logfileName exists and fileName is among its lines, False otherwise.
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

    if os.path.exists(file0):
        # delete line if already existing...
        delete_from_listlog(pathFile, logfileName, fileName)

    with open(file0, 'a') as f:
        f.write('\n' + fileName)
    return

def delete_from_listlog(pathFile,logfileName,fileName):
    file0 = os.path.join(pathFile, logfileName)
    with open(file0, 'r') as f:
        lines = f.readlines()

    with open(file0, 'w') as f:
        for line in lines:
            if fileName not in line:
                f.write(line)
    return

def splitS(string):
    '''
    Purpose of this function: Split using COMMA+SPACE as separator. If no COMMA+SPACE is found, return empty list [].
    :param string:
    :return: a, a list
    '''

    if string is None:
        string = ''

    a = string.split(', ')

    if a == ['']:
        a = []

    return a

def exists_remove_file(file,overwrite_flag,verbose=True):
    '''
    Purpose: If overwrite_flag=True, attempt to delete file/directory. Skip if error raised (most likely: permission issue)
    Then check whether file exists
    :param file, a string, '/full/path/to/file' or directory.
    :param overwrite_flag, a Boolean. If True, overwrite.
    :param verbose, a Boolean. If True print statements.
    return:
    exists_flag, a Boolean. If True file exists.
    '''

    # Remove file if overwrite_flag  = True
    if overwrite_flag and os.path.exists(file):
        delete_status = False; k=0
        while (not delete_status) and k<3:
            try:
                if os.path.isdir(file):
                    shutil.rmtree(file)
                elif os.path.isfile(file):
                    os.remove(file)
            except:
                k+=1
                if verbose:
                    printSpec('Retrying k=%s' % k)
                sleep(10)
            else:
                delete_status = True

        if verbose and not delete_status:
            printSpec('Cannot remove "%s". Check permissions.' % file)

    # If file exists (NB: after potential removal as above - triggered for the case overwrite=True), skip the process
    if os.path.exists(file):
        if verbose:
            printSpec('Already exists!: %s' % file)
        exists_flag = True
    else:
        exists_flag = False

    return exists_flag

def read_satellite_datasets(path_output):
    '''
    Purpose: Read satellite_datasets.csv file

    :param path_output: path to output parent directory where satellite_datasets.csv should be stored
    (Should be 'path_output' defined in config_file.ini)
    :return:
    satellite_datasets, a pd.DataFrame with strings, with the table defined in satellite_datasets.csv
     (after checks for spaces, NaNs, etc.)
    '''

    # Get full path and check file is existing.
    satellite_datasets_file = os.path.join(path_output,'satellite_datasets.csv')
    if not os.path.exists(satellite_datasets_file):
        raise ValueError('Missing satellite_datasets.csv file. Should be stored under path_output, defined in config_file.ini')

    # Read into DataFrame
    satellite_datasets = pd.read_csv(satellite_datasets_file,header=0, dtype=str)

    # Fill NaNs with 'NA'
    satellite_datasets = satellite_datasets.fillna('NA')

    # Remove unnecessary spaces from column names and inputs
    satellite_datasets = satellite_datasets.apply(lambda x: x.str.strip()).rename(columns=lambda x: x.strip())

    # Check all input fields are correct
    satellite_datasets_mandatory_columns =  ['SetID', 'Platform', 'Sensor', 'Level', 'Processor', 'Collection',
                                             'CollectionHash', 'CollectionAlias', 'Resolution', 'path_to_SatData']
    errorMessage = 'Mandatory field %s missing from satellite_datasets.csv'
    checkrequiredFields(satellite_datasets.columns,satellite_datasets_mandatory_columns, message=errorMessage)

    return satellite_datasets

def get_matching_pairs(A, B, thresholds, unique=True):
    """
    Find pairs of matching M-tuples between two sets A and B within given thresholds (per dimension)

    param A: np.array, size (N_A,M)
    param B: np.array, size (N_B,M)
    param thresholds : np.array, size (M,1), threshold to be applied in each dimension.
    param unique: Boolean, if True do not repeat M-tuples within A and B, only keep the closest (Euclidean norm)
        e.g. Let A_1 match both B_1 and B_12 within the thresholds, being 5 and 2 the Euclidean distance to B_1 and to B_12, resp.
            - then keep only the pair (A_1, B_12)

    Returns:
    pairs_idx: np.array of tuples, size (N_pairs, 2), each tuple representing the pair of indices of each matching A and B M-tuples.

    Example 2-D
    A = np.array([[1, 2],
                  [5, 6],
                  [8, 8],
                  [10, 12]])

    B = np.array([[1.5, 2.2],
                  [6, 5.5],
                  [7.5, 7.5],
                  [11, 11],
                  [10.05,13],
                  [10.05,12]])
    thresholds = np.array([1, 2])

    Example 1-D
    A = np.array([1, 5, 8, 10,1])
    B = np.array([1.5, 6.0, 7.5, 11.0])
    thresholds = np.array([0.5])
    """

    # If either empty, return empty
    if A.shape[0] == 0 or B.shape[0] == 0:
        return np.array([])


    # Initialised the output
    pairs_idx = []

    # Store thos tuples that were already used
    used_A = set()
    used_B = set()

    # Store all valid pairs of M-tuples within the thresholds
    all_pairs = []
    for a, b in product(range(A.shape[0]), range(B.shape[0])):
        diff = np.abs(A[a] - B[b])  # Element-wise difference
        if np.all(diff < thresholds):  # Check if all dimensions are within threshold
            if unique:
                dist = np.linalg.norm(diff)  # Compute Euclidean distance (optional)
            else:
                dist = None
            all_pairs.append((a, b, dist))

    if unique:
        # Sort pairs by Euclidean distance (or sum of absolute differences)
        all_pairs.sort(key=lambda x: x[2])

    # Assign elements uniquely
    for a, b, _ in all_pairs:
        if a not in used_A and b not in used_B:
            pairs_idx.append((a, b))  # Store actual points, not indices
            if unique:
                used_A.add(a)
                used_B.add(b)

    # Transform to np.array of tuples
    pairs_idx = np.array(pairs_idx)

    # Sort them according to ascending A index
    if len(pairs_idx) > 0:
        pairs_idx = pairs_idx[pairs_idx[:, 0].argsort()]

    return pairs_idx

def get_collection_tuples(satellite_datasets, options, mode='pairs'):
    '''
    Get list of comparable collection pairs. "Comparable" here means
        - same platform e.g. S3A
        - same sensor e.g. OLCI
        - same resolution e.g. FR

    param satellite_datasets: a dictionary, containing the info from satellite_datasets.csv
    param options: a dictionary, the options.

    Returns:
        mode: pairs
            comparable_tuples, a list of pairs of size (2,1) with all pairs of comparable collections according to satellite_datasets.
        moe: tuples
            comparable_tuples, a list of tuples with all maximal tuples of comparable collections according to satellite_datasets.
    '''

    # Initialize output
    comparable_tuples = []

    # Find the available resolutions in satellite_datasets
    resolutions = satellite_datasets['Resolution'].unique()

    # Define collection tag
    satellite_datasets['collection_tag'] = satellite_datasets[['Platform', 'Sensor', 'Level', 'Processor', 'Collection']].apply('_'.join, axis=1)

    # Sort by collection tag and re-index
    satellite_datasets = satellite_datasets.sort_values(['collection_tag']).reset_index(drop=True)

    # Find matching pairs for each resolution.
    for resolution in resolutions:

        cond0 = (satellite_datasets['SetID'] == options['SetID']) & (satellite_datasets['Resolution'] == resolution)

        if mode == 'pairs':

            matching_datasets = satellite_datasets[cond0]
            matching_datasets_index = matching_datasets.index.tolist()
            comparable_tuples = comparable_tuples + [(matching_datasets.loc[i], matching_datasets.loc[j]) for i, j in list(combinations(matching_datasets_index, 2))]

            if not options['compare_collections_different_platforms']:
                comparable_tuples = [c for c in comparable_tuples if c[0]['Platform'] == c[1]['Platform']]

        elif mode == 'tuples':

            if not options['compare_collections_different_platforms']:
                platforms = satellite_datasets['Platform'].unique()
            else:
                platforms = [None]

            for platform in platforms:

                if platform:
                    cond1 = cond0 & (satellite_datasets['Platform'] == platform)
                else:
                    cond1 = cond0

                matching_datasets = satellite_datasets[cond1]

                matching_datasets_index = matching_datasets.index.tolist()

                # The case "2" belongs to mode='pairs'
                if len(matching_datasets_index) >= 3:
                    comparable_tuples = comparable_tuples + [tuple([matching_datasets.loc[i] for i in matching_datasets_index])]

    return comparable_tuples

def compare_collections_thresholds(platform_A, platform_B, options):
    '''
    Determine lat/lon/time thresholds below which images/extractions from platform_A and platform_B are considered concurrent.
    Thresholds can be read from two possible sources:
    - If defined explicitly in the configuration file, read from there.
    - If not, they are a priori platform-pair-dependent and read from:
        - /ANC/compare_collections_lat_thresh.csv
        - /ANC/compare_collections_lon_thresh.csv
        - /ANC/compare_collections_time_thresh.csv
    - If platform pair is missing from these CSV files, then threshold will be set to 0.
    param platform_A: a string, the name of platform "A" (see collections.csv)
    param platform_B: a string, the name of platform "B" (see collections.csv)
    param options: a dictionary, the options...
    '''

    # initialize output lat/lon/time thresholds as 0
    thresholds_out = np.zeros((3,))

    # Loop over lat/lon/time
    for llt0, llt in enumerate(['lat', 'lon', 'time']):

        # Read thresholds from config. They are set to None in the config_defaults.json
        thresh_config = options['compare_collections_%s_thresh' % llt]

        if thresh_config is None:
            # Read thresholds from matrices stored in CSV files under /ANC
            thresholds_file = os.path.join(options['path_CODE_HOME'], 'ANC', 'compare_collections_%s_thresh.csv' % llt)
            thresholds = read_CSV_table(thresholds_file); thresholds.set_index(thresholds.columns[0], inplace=True)
            thresholds = thresholds.astype(float).rename(columns={c: c.strip() for c in thresholds.columns}, index={i: i.strip() for i in thresholds.index})

            # List the available platforms in the file rows and columns
            platforms_A = list(thresholds.index)
            platforms_B = list(thresholds.columns)

            # Read thresholds (non-diagonal elements of the matrix are not repeated since it should be symmetric...)
            if (platform_A in platforms_A) and (platform_B in platforms_B) and not np.isnan(thresholds.loc[platform_A,platform_B]):
                thresholds_out[llt0] = thresholds.loc[platform_A, platform_B]
            elif (platform_B in platforms_A) and (platform_A in platforms_B) and not np.isnan(thresholds.loc[platform_B, platform_A]):
                thresholds_out[llt0] = thresholds.loc[platform_B, platform_A]
            else:
                # Keep the value from initialisation (0)
                pass
        else:
            # Attempt to read threshold from config file
            try:
                thresholds_out[llt0] = float(thresh_config)
                assert(thresholds_out[llt0]>=0)
            except:
                raise ValueError('Wrongly inputted compare_collections_%s_thresh in config file, should be a non-negative number, "%s" provided instead.' % (llt, thresh_config))

    return thresholds_out

def compare_collection_list(comparable_pairs,options,step='SatData'):
    '''
    Given a pair of satellite collections (e.g. "OL__L2M.003" and "OL__L2M.004", see ThoMaS/collections.csv), compare the
    listed available products (either "SatDataLists" or "minifilesLists") and

    param comparable_pairs: a list of tuples size (2,1) with all comparable pairs of collections (output of get_collection_pairs)
    param options: a dict, with the config options of the ThoMaS run
    param step: a string, either 'SatData' or 'minifiles' (default 'SatData')

    return: (nothing)
    Saves lists into .txt files in the given lists directory showing which products are in a given collection and not in other.

    e.g.
        For the case of a comparison between SatData for SetID='Gironde' of
            - S3A/OLCI L2 FR Collection 3 (L2_IPF_OL__L2M.003_FR) vs.
            - S3A/OLCI L2 FR Collection 4 (L2_IPF-Coll4_OL__L2M.004_FR),

        ... the original lists of SatData in each set and for each collection will be read:
            SatDataList_S3A_LOFTY_OLCI_L2_IPF_OL__L2M.003_FR_Gironde.txt
            SatDataList_S3A_RIOJA_OLCI_L2_IPF-Coll4_OL__L2M.004_FR_Gironde.txt

        ... and two extra lists will be produced:
            SatDataCOMP_S3A_LOFTY_notIN_S3A_RIOJA_Gironde.txt
            SatDataCOMP_S3A_RIOJA_notIN_S3A_LOFTY_Gironde.txt

            LOFTY = collection hash for S3 L2 FR Collection 3
            RIOJA = collection hash for S3 L2 FR Collection 4

        - If the two original lists have the "same" images (in the sense of "get_matching_pairs"), then the COMPARE lists will be empty.
    '''

    path_output=os.path.join(options['path_output'],'%sLists' % step)

    # Loop for collection pairs
    for setsInfo in comparable_pairs:
        # Initialise dictionary that will contain key info on both sets
        dataset_products = {}

        # setsInfo = the info of both collections within the pair
        for setInfo in setsInfo:
            datasetID = '%s_%s_%s_%s_%s_%s_%s_%s' % (setInfo['Platform'], setInfo['CollectionHash'], setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Collection'], setInfo['Resolution'], setInfo['SetID'])
            dataset_products[datasetID] = {'setInfo':setInfo}

            path_list = os.path.join(path_output,'%sList_%s.txt' % (step,datasetID))
            list_exists = exists_remove_file(path_list, False,verbose=False)

            if list_exists:
                dataset_products[datasetID]['products'] = [prod.replace('\n', '') for prod in open(path_list, 'r').readlines() if len(prod)>len('\n')]
            else:
                dataset_products[datasetID]['products'] = []

            # Initialise lat-lon-time array
            dataset_products[datasetID]['llt'] = np.zeros((len(dataset_products[datasetID]['products']), 3))

            # If minifiles, then consider extraction location for the comparison
            if step == 'minifiles':
                dataset_products[datasetID]['llt'][:,0] = np.array([[minifileSuffix2latLonWinSize(os.path.basename(prod))[1] for prod in dataset_products[datasetID]['products'] if len(prod) > 1]])
                dataset_products[datasetID]['llt'][:,1] = np.array([[minifileSuffix2latLonWinSize(os.path.basename(prod))[2] for prod in dataset_products[datasetID]['products'] if len(prod) > 1]])

            FS = fileStruct(setInfo,options)
            dataset_products[datasetID]['llt'][:,2] = np.array([[dateUTC(os.path.basename(prod),FS,product_stage=step,outputType='timeStamp') for prod in dataset_products[datasetID]['products']]])


        # Loop for both permutations in the pair: "prods in A not in B" and "prods in B not in A"
        datasetA, datasetB = dataset_products.values()

        # Get the lat-lon-time thresholds from the options.
        thresholds = compare_collections_thresholds(datasetA['setInfo']['Platform'],datasetB['setInfo']['Platform'],options)

        # Get matching pairs...
        matching_pairs = get_matching_pairs(datasetA['llt'], datasetB['llt'], thresholds, unique = True)
        if matching_pairs.size == 0:
            datasetA['matching'] = []; datasetB['matching'] = []
        else:
            datasetA['matching'] = matching_pairs[:,0]
            datasetB['matching'] = matching_pairs[:,1]

        # Produce comparison lists "in A not in B" and "in B not in A"
        for datasetPerm in [(datasetA, datasetB),(datasetB, datasetA)]:

            # Define datasets 1 and 2 based on the two permutations of A and B.
            dataset1 = datasetPerm[0]
            dataset2 = datasetPerm[1]

            # List products in dataset1 and not in B
            prod_in_1_not_in_2 = [os.path.basename(prod) for (p0, prod) in enumerate(dataset1['products']) if p0 not in dataset1['matching']]

            # Define the tags to create the comparison list name
            dataset1Tag = '%s_%s' % (dataset1['setInfo']['Platform'],dataset1['setInfo']['CollectionHash'])
            dataset2Tag = '%s_%s' % (dataset2['setInfo']['Platform'],dataset2['setInfo']['CollectionHash'])

            # Define tag of the list
            fileTag_in_1_not_in_2 = '%s_notIN_%s_%s' % (dataset1Tag, dataset2Tag, dataset1['setInfo']['SetID'])

            # Define absolute path of the list
            path_in_1_not_in_2 = os.path.join(path_output,'%sCOMP_%s.txt' % (step,fileTag_in_1_not_in_2))

            # Always replace if already existing
            exists_in_1_not_in_2 = exists_remove_file(path_in_1_not_in_2, True,verbose=False)

            # Save the list to file
            if not exists_in_1_not_in_2:
                with open(path_in_1_not_in_2, mode='wt', encoding='utf-8') as myfile:
                    myfile.write('\n'.join(prod_in_1_not_in_2))

    return

def config2options(path_to_config, sections=False, import_defaults=False, overwrite_options=False):
    '''
    Purpose of this function: Parse config_file.ini (located in path_to_config) to a dictionary (options)

    :param path_to_config: a string, /full/path/to/config_file.ini
    :param sections: optional, a boolean, if True returns 'sections_list' in addition to 'options' (default=False)
    :param import_defaults: optional, a boolean, if True defaults are imported from config_defaults.json (default=False)
    :param overwrite_options: optional, a boolean, if True overwrite options interpreted (default=False)
        overwrite flag can be set to any of these: SatData, minifiles, SeaBASS, searches, lists, IDB, EDB, MDB, PNG
        special options:
            'all' --> overwrite all of the above listed.
            'all_except_SatData_minifiles' (config default) --> overwrite everything except SatData and minifiles.
    :return:
    options, a dictionary (containing all the options defined in config_file.ini).
    sections_list, a list (containing all the names of the sections in config_file.ini)
    '''
    if type(path_to_config) != str:
        raise ValueError('path_to_config must be a string, %s instead' % path_to_config)

    Config = configparser.ConfigParser()
    Config.optionxform = str
    Config.read(path_to_config)

    options = {}

    # Iterate over sections contained in config_file.ini
    sections_list = list(Config.sections())

    for section in sections_list:
        if section.startswith('SetID:'):
            SetID = section.split(':')[-1] + ':'
        else:
            SetID = ''
        options_section = Config.options(section)
        for option in options_section:
            if SetID and option.startswith('overwrite'):
                raise ValueError('overwrite option "%s" must be defined in the global section and not in a specific set section!')
            options[SetID + option] = Config.get(section, option)

    if not options:
        raise IOError('No (or empty) file found in %s' % path_to_config)

    if sections:
        return options, sections_list

    if import_defaults:
        # If not specified in config_file.ini set path_to_CODE_HOME
        options = set_path_CODE_HOME(options)

        # Import defaults from config_defaults.json
        path_defaults = os.path.join(options['path_CODE_HOME'], 'config_defaults.json')
        with open(path_defaults) as json_file:
            defaults = json.load(json_file)

        for option in defaults.keys():
            if option not in options:
                options[option] = defaults[option]

    # Replace strings "True", "False" and "None"
    for option in options.keys():
        if options[option] == 'True':
            options[option] = True
        if options[option] == 'False':
            options[option] = False
        if options[option] == 'None':
            options[option] = None

    # Overwrite_options
    if overwrite_options:
        overwrite_large = ['SeaBASS', 'SatData', 'minifiles']
        overwrite_small = ['searches', 'SatDataLists', 'minifilesLists', 'IDB', 'EDB', 'MDB', 'PNG']
        if not options['overwrite']:
            overwrite_list = []
        elif options.get('overwrite') == 'all':
            overwrite_list = overwrite_large + overwrite_small
        elif options.get('overwrite') == 'all_except_SatData_minifiles':
            overwrite_list = overwrite_small
        else:
            try:
                overwrite_list = splitS(options['overwrite'])
                assert(np.all([True if ov in overwrite_large + overwrite_small else False for ov in overwrite_list]))
            except:
                raise ValueError('Invalid option "overwrite: %s" in config_file.ini' % options['overwrite'])

        for ov in overwrite_small + overwrite_large:
            ov_option = 'overwrite_%s' % ov
            if ov_option not in options:
                if ov in overwrite_list:
                    options[ov_option] = True
                else:
                    options[ov_option] = False

    # Get the keys of the dictionary sorted alphabetically
    sorted_keys = sorted(options.keys(), key=lambda x: x.lower())

    # Create a new dictionary with keys sorted alphabetically
    options = {key: options[key] for key in sorted_keys}

    return options

def options2batch(options):
    '''
    Purpose:
    '''
    SetIDs = list(set([opt.split(':')[0] for opt in options.keys() if ':' in opt]))
    if not SetIDs:
        if 'SetID' in options:
            SetIDs = [options['SetID']]
        else:
            raise ValueError('"SetID" must be defined in your configuration file!')

    options_generic = {op:val for op,val in options.items() if ':' not in op}
    options_batch = {}
    for SetID in SetIDs:
        options_batch[SetID] = {}
        options_batch[SetID]['SetID'] = SetID
        options_set = {op.split(':')[-1]:val for op,val in options.items() if op.startswith(SetID + ':')}
        for op, val in options_generic.items():
            options_batch[SetID][op] = val
        for op, val in options_set.items():
            options_batch[SetID][op] = val

        sorted_keys = sorted(options_batch[SetID].keys(), key=lambda x: x.lower())
        options_batch[SetID] = {key: options_batch[SetID][key] for key in sorted_keys}

    return options_batch

def setInfo2setID(setInfo):
    '''
    Purpose: Return set ID from setInfo

    :param setInfo: a dictionary, containing the info on the set (a row in satellite_datasets.csv)
    :return:
    setID, a string, the ID of the set...
    '''
    setID = '_'.join([setInfo['Platform'],
                      setInfo['CollectionHash'],
                      setInfo['Sensor'],
                      setInfo['Level'],
                      setInfo['Processor'],
                      setInfo['Collection'],
                      setInfo['Resolution'],
                      setInfo['SetID']])

    return setID

def minifileSuffix(collectionHash, stationLat, stationLon, minifiles_winSize):
    '''
    Purpose of this function: Add minifile suffix, indicating station lat/lon and window size

    e.g. of suffix: '.LOFTY_W01813000N2760000_5x5.nc'

    indicating that:
        i)   the station longitude is -18.130,
        ii)  the station latitude is 27.600, and
        iii) the minifile window size is 5x5

    :param collectionHash: a string, the collection hash, a five letter word in upper case from /ANC/five_letters_inventory.txt. e.g. 'LOFTY'
    :param stationLon: a float, station longitude
    :param stationLat: a float, station latitude
    :param minifiles_winSize: an (odd) integer, indicating minifile window size
    :return:
        suffix, a string
    '''
    suffix = '.%s_%s%08d%s%07d_%ix%i.nc' % (collectionHash,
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
        # minifile suffix: '.LOFTY_W01813000N2760000_5x5.nc'
        # suffixPattern = ['LOFTY','W01813000N2760000','5x5']
        suffixPattern = minifile.split('.')[-2].split('_')
        assert(len(suffixPattern) == 3)

        collectionHash = suffixPattern[0]

        latIS = int(suffixPattern[1][9:].replace('N', '').replace('S', '-'))/100000
        lonIS = int(suffixPattern[1][:9].replace('E', '').replace('W', '-'))/100000

        minifiles_winSizePattern = suffixPattern[2].split('x')
        assert(minifiles_winSizePattern[0] == minifiles_winSizePattern[1])
        minifiles_winSize = int(minifiles_winSizePattern[0])
    except:
        raise ValueError('Check if input string is actually the name of a minifile: %s' % minifile)

    return collectionHash, latIS, lonIS, minifiles_winSize

def extractionSuffix2latLonWinSize(extractionID):
    '''
    Purpose of this function: Obtain lat, lon and minifiles_winSize from extraction ID
    :param extractionID: a string, an extraction ID
    :return:
    latIS: a float, the latitude of the lat/lon pair used to identify the centroid of the extraction
    lonIS: a float, the longitude of the lat/lon pair used to identify the centroid of the extraction
    timeStamp: a string, the time stamp, of format yyyy-mm-ddThh:mm:ss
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

def dateUTC(img,FS,product_stage='SatData',outputType='string'):
    '''
    Purpose of this function: return date string, extracted from SatData/minifile name
    :param img: a string, minifile basename (not full path)
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param product_stage: a string, either 'SatData' or 'minifiles' (default is 'SatData').
    :param outputType: a string
        if 'string' output string
        if 'timeStamp' output datetime.datetime.timestamp
        if 'datetime' output datetime.datetime
    :return:
        dateUTC: a string, containing the date. format: yyyy-mm-dd hh:mm:ss
    '''

    # Read image time from FS
    # FS['<<product_stage>>_name_time'] has the format 'timeformat1, stringStart1:stringEnd1, timeformat2, stringStart2:stringEnd2, ...'
    # e.g. for OLCI standard filenames: '%Y%m%dT%H%M%S 16:31 %Y%m%dT%H%M%S 32:47'
    #       e.g. for the case 'S3A_OL_2_WFR____20160603T081405_20160603T081605_20210706T102334_0119_005_021______MAR_R_NT_003.SEN3'
    #       Acquisition time will be taken as the average of 20160603T081405 (string position 16:31) and 20160603T081605 (string position 32:47)
    try:
        # timeFormat0 read as a list, e.g. for OLCI ['%Y%m%dT%H%M%S', '16:31', '%Y%m%dT%H%M%S', '32:47']
        timeFormat0 = splitS(FS['%s_name_time' % product_stage])
        # Check sanity
        assert((len(timeFormat0) % 2 == 0) & (len(timeFormat0) >= 2))
        # Transform to list of dictionaries, e.g. for OLCI [{'format': '%Y%m%dT%H%M%S', 'start': 16, 'end': 31}, {'format': '%Y%m%dT%H%M%S', 'start': 32, 'end': 47}]
        timeFormat0 = [{'format':format, 'start':int(ts.split(':')[0]), 'end':int(ts.split(':')[1])} for (n, format, ts) in zip(range(len(timeFormat0[::2])), timeFormat0[::2],timeFormat0[1::2])]

        # Transform to np.array of timestamps, e.g. np.array([1464941645.0, 1464941765.0])
        dateUTC0 = np.array([datetime.datetime.strptime(img[t['start']:t['end']], t['format']).timestamp() for t in timeFormat0])
        # Average, to the closest second
        dateUTC0 = np.round(np.mean(dateUTC0))

        # Various output formats accroding to outputType selected
        if outputType == 'timeStamp':
            dateUTC = dateUTC0
        elif outputType == 'datetime':
            dateUTC = datetime.datetime.fromtimestamp(dateUTC0)
        elif outputType == 'string':
            dateUTC = str(datetime.datetime.fromtimestamp(dateUTC0))
        else:
            raise ValueError('Invalid "outputType"')

    except:
        raise ValueError(
            'Check "%s_name_time" entry in corresponding SatData/minifiles config file or image name "%s"' % (product_stage,img))

    return dateUTC

def SatData_dir(path_to_SatData):
    '''
    Separate path_to_SatData into source and proper path_to_SatData
    NB: path_to_SatData in setInfo is given as "source:path_to_SatData".

    param: path_to_SatData, a string in the format "source:/path/to/SatData",
        following options in config_file.ini.
        Exception: "query_local_DB_vertices".
    output:
        source: a string
        path_to_SatData: a string
    '''

    if path_to_SatData == 'query_local_DB_vertices':
        source = 'query_local_DB_vertices'
    else:
        path_to_SatData0 = path_to_SatData.split(':::')
        if len(path_to_SatData0) == 2:
            source, path_to_SatData = path_to_SatData0
        else:
            raise ValueError('Function not supported for path_to_SatData option: %s' % (path_to_SatData))

    return source, path_to_SatData

def fileStruct(setInfo,options):
    '''
    Purpose of this function: Parse file structure file (see CODE_HOME/SatData_minifiles_config)
    :param setInfo: a dictionary, containing the info on the set (a row in satellite_datasets.csv)
    :param options: dictionary, containing the info of config_file.ini.
    :return:
        FS: a dictionary, containing info on SatData and minifile file structure.
    '''

    platform  = setInfo['Platform']
    sensor    = setInfo['Sensor']
    processor = setInfo['Processor']
    level     = setInfo['Level']

    # collHash may not be present in old versions of setInfo ...
    collHash  = setInfo.get('CollectionHash')
    if not collHash:
        collHash = '?????'

    try:
        minifiles_winSize = options['minifiles_winSize']
    except:
        minifiles_winSize = '?'

    if 'path_CODE_HOME' not in options:
        options = set_path_CODE_HOME(options)

    path_CODE_HOME   = options['path_CODE_HOME']

    fileStructConfigFile = os.path.join(path_CODE_HOME,'SatData_minifiles_config','%s_%s_%s_%s' % (processor,level,platform,sensor))
    FS = config2options(fileStructConfigFile)
    if not FS:
        raise ValueError('Minifile/EDB creation not supported for processor %s, level %s, platform %s, sensor %s' % (processor,level,platform,sensor))

    FS['minifiles_name_format'] = FS['minifiles_name_format'].replace('_cHash_*x*.', '_%s_%sx%s.' % (collHash,minifiles_winSize,minifiles_winSize))

    return FS

def listxDBfiles(options,xDB, target_platform=None, target_sensor=None):
    '''
    Purpose: List available xDB files according to paths and filenames following what is specified in the options
     options: a dict, with the config options of the ThoMaS run for a given set
     xDB: a string. Three options are possible: 'IDB', 'EDB' and 'MDB'
    return:
    xDBfiles: a list, each element being a /full/path/to/found/xDBfile
        xDBfiles are netCDFs with a defined name convention (see ThoMaS READMEs)
    TODO
    '''

    # Define output list
    xDBfiles = []

    # Define SetID and path where xDB should be found.
    SetID = options['SetID']
    pathxDB = os.path.join(options['path_output'],xDB)

    satellite_datasets = read_satellite_datasets(options['path_output'])

    for s0, setInfo in satellite_datasets.iterrows():

        platform = setInfo['Platform']
        sensor = setInfo['Sensor']

        # Filter according to target platform and sensor
        if target_platform is not None:
            if platform != target_platform:
                continue

        if target_sensor is not None:
            if sensor != target_sensor:
                continue

        # List the files according to file name convention
        if xDB == 'IDB':
            xDBfile = os.path.join(pathxDB,'IDB_%s_%s_%s.nc' % (SetID,platform,sensor))
            if os.path.exists(xDBfile):
                xDBfiles += [xDBfile]
        elif xDB in ['EDB','MDB']:
            EDB_winSizes = splitS(options['EDB_winSizes'])
            protocols = splitS(options['EDB_protocols_%s' % setInfo['Level']])
            for protocol in protocols:
                for EDB_winSize in EDB_winSizes:
                    xDBfile = os.path.join(pathxDB, '%s_%s_%s_%s_%s_%s_%s_%s_%sx%s_%s.nc' % (xDB,platform,
                                                        sensor,setInfo['Level'],setInfo['Processor'],
                                                        setInfo['Collection'],setInfo['Resolution'],
                                                        protocol,EDB_winSize,EDB_winSize,SetID))
                    if os.path.exists(xDBfile):
                        xDBfiles += [xDBfile]
        else:
            raise ValueError('xDB should be a string, either "IDB", "EDB" or "MDB".')

    # Avoid repetition
    xDBfiles = sorted(list(set(xDBfiles)))

    return xDBfiles

def flag_data(flags,flags_we_want,ignore_flag_missing=False):
    '''
    Purpose of this function: Return a mask, turned on wherever any of the 'flags_we_want' is turned on and the flag info contained in flags
    :param flags: an xarray data array, containing the flag-to-bit mapping
        e.g. if a certain pixel/element is 21, then flags associated to bits 1, 4 and 16 are turned on for that pixel/element (1+4+16=21)
    :param flags_we_want: a list of "flag meanings" or "flag names" e.g. ['COAST','CLOUD','LAND']
    :param ignore_flag_missing, optional, if True, simply skip this flag if missing from the list of flags, otherwise raise error. Default: False
    :return:
        flag_mask: a numpy array of booleans, indicating whether the set of flags in flags_we_want is or not activated for each pixel.
            In other words: if a certain element/pixel in flag_mask is 1, this means that
            one or more of the flags listed in 'flags_we_want' is turned on for that element/pixel
        flag_info: a dictionary, containing the meanings and associated bits of the input set of flags 'flag_meanings'.
    '''

    # Special case: no flags
    if flags_we_want == ['']:
        flags_we_want = []

    flag_meanings = flags.flag_meanings.split(' ')
    # Special case: no flags
    if flag_meanings == ['']:
        flag_meanings = []
    flag_masks = flags.flag_masks

    assert(len(flag_meanings) == len(flag_masks))

    flag_bits   = np.uint64()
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

def flag2file_name(flag_name):
    '''
    Alter flag name so that issuer are not raised when flag name needs to be used as part of a file name (e.g. quality flag plots)

    param: flag_name, a string, the name of a flag.
        e.g. flag_name = '!(WATER|INLAND_WATER)'

    return:
        flag_name_modified: a string, now compatible with a file name in any OS.
        e.g. flag_name_modified = 'not(WATER_or_INLAND_WATER)'
    '''

    # Those things in flag names that should be replaced to avoid issues in file names
    flag_replace = OrderedDict({
        '&': '_and_',
        '|': '_or_',
        '>=': '_greater_or_equal_',
        '>': '_greater_',
        '<=': '_lower_or_equal_',
        '<': '_lower_',
        '!=': '_not_equal_',
        '!': 'not',
        '=': '_equal_',
        '+': '_plus_',
        '-': '_minus_',
        '*': '_times_',
        '/': '_over_',
        '{': '',
        '}': '',
        ':': '_'})

    # Loop over ordered dictionary to replace these characters.
    flag_name_modified = flag_name
    for o, r in flag_replace.items():
        flag_name_modified = flag_name_modified.replace(o, r)

    return flag_name_modified

def DB_general_attributes(D):
    '''
    Purpose: Add general attributes (institution, contact, creation time) to attributes dictionary
    :param D: a dictionary, containing attributes
    :return:
    D, the same dictionary but with attributes institution, contact and creation_time added...
    '''

    D['institution'] = 'European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)'
    D['contact'] = 'Juan Ignacio Gossn, JuanIgnacio.Gossn@eumetsat.int'
    D['creation_time'] = str(datetime.datetime.now(datetime.UTC)).replace(' ', 'T')

    return D

def reshuffleDatasetVariables(DB):
    '''
    Purpose: Reshuffle variables and coordinates in xarray dataset "DB":
        1) coordinates
        2) variables not starting with number (e.g. Rrs)
        3) variables starting with number (e.g. 2m_wind)
    :param DB: an xarray dataset
    :return:
    DB, the same dataset but with re-shuffled variables
    '''

    variables = []
    variables = variables + sorted(list(DB.coords))
    variables = variables + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and not (v[0].isnumeric())])
    variables = variables + sorted([v for v in list(DB.variables) if (v not in list(DB.coords)) and (v[0].isnumeric())])
    DB = DB[variables]
    return DB

def store_netcdf(xDB, xDBfile, unlimited_dims=None):
    '''
    Store netCDF with compression options
    param xDB, an xr.Dataset, to be stored under...
    param xDBfile, a string, /full/path/to/the/netCDF
    param unlimited_dims, a list (default None), see xarray.to_netcdf function
    '''

    global_encoding = {'zlib': True,'complevel': 5, 'shuffle': True}
    encoding = {var: {**global_encoding, **{'dtype': xDB[var].dtype}} for var in xDB.variables if not (np.issubdtype(xDB[var].dtype, str) or np.issubdtype(xDB[var].dtype, 'O'))}

    xDB.to_netcdf(path=xDBfile,mode='w',engine='netcdf4', encoding=encoding, unlimited_dims=unlimited_dims)
    xDB.close()
    return

def timeStamp2yrMnthDayHrMinSec(timeStamp):
    '''
    Purpose: gets year, month, day and hour from time stamp in the format yyyy-mm-ddThh:MM:ss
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

def arr2scalar(x):
    '''
    Transform an array of strings or similar into scalar
    '''
    return np.asarray(x).item()

def solarPosition(lat,lon,timeStamp):
    '''
    Purpose: Get solar position (local solar zenith and azimuth angles) from latitude, longitude and time in UTC
    :param lat: a float, the query latitude in degrees North
    :param lon: a float, the query longitude in degrees East
    :param timeStamp: a string, the time in UTC with format yyyy-mm-ddThh:MM:ss
    :return:
    SZA, a float, the sun zenith angle in degrees
    SAA, a float, the sun azimuth angle in degrees.
        Positive azimuth values correspond to east of north;
        Negative larger than 180 values correspond to west of north.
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
    Purpose: Retrieves Sun-Earth distance corresponding to the input time stamp in UTC.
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
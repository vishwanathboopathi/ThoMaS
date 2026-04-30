import numpy as np
import argparse
import pandas as pd
import os
from datetime import datetime
import shutil
from pathlib import Path
import zipfile
import json

import earthaccess as ea
import workflow_common as wfc
import eumdac
from GetAnc_credentials import GetAnc_credentials

'''
TODO update documentation
Purpose of this script: Creates a list of SatData from where minifiles (extractions) will be created.

The option 'query_local_DB_vertices' can only be used inside EUMETSAT's offline infrastructure, and is only supported for S3 IPF data.

author: Juan Ignacio Gossn (EUMETSAT)
'''

online_repositories = {}
online_repositories['EUMETSATdataStore'] = {
    'searchLog': 'eumdacSearchInventory',
    'collection_IDs': 'EUMETSATdataStore_IDs'
}

# EUMETSAT internal use only! Won't work out of EUMETSAT system
online_repositories['EUMETSATdataLake'] = {
    'searchLog': 'eumdacSearchInventory',
    'collection_IDs': 'EUMETSATdataStore_IDs'}

# NASA OBPG
online_repositories['NASA_OBPG'] = {
    'searchLog': 'OBPGsearchInventory',
    'collection_IDs': 'NASA_OBPG_IDs'}


def download_SatData(download_specs):
    '''
    Purpose: Download SatData from online sources.
    Currently supported sources:
        - EUMETSATdataStore
            - Alternatively, EUMETSATdataLake (only for internal use at EUMETSAT)
        - NASA_OBPG
    param: download_specs, a dictionary contaning necessary specifications for download.
        - global necessary specifications:
            online_dataset
            product: nominal name of product
            image_path: /full/path/to/product (where you wish to store the product)
    returns:
        status: a Boolean, (supposedly) True (False) if download was successful (unsuccessful).
        downloads product when executer
    '''
    if download_specs['online_dataset'] in ['EUMETSATdataStore', 'EUMETSATdataLake']:
        # If HTTP error is raised (due to lack of connection), re-try process several (kmax) times
        flag = True;
        k = 0;
        kMax = 10
        while (flag and k < kMax):
            try:
                with download_specs['product0'].open() as fsrc, open(download_specs['image_path'] + '.zip', mode='wb') as fdst:
                    shutil.copyfileobj(fsrc, fdst)
            except:
                wfc.printSpec('HTTP error, retrying!')
                k += 1
            else:
                flag = False

        if k == kMax:
            wfc.printSpec('Could not download %s, skipping...' % download_specs['product'])
            return False

        # Extract and remove zip file
        with zipfile.ZipFile(download_specs['image_path'] + '.zip', 'r') as zip_ref:
            zip_ref.extractall(os.path.dirname(download_specs['image_path']))
        os.remove(download_specs['image_path'] + '.zip')

    # elif download_specs['online_dataset']  == 'NASA_OBPG':
    #
    #     Not implemented...
    return True

def onlineCollections(setInfo, options, header):
    '''
    Determine the collection ID that corresponds to a given collection/bucket in a given online Data Store,
     given a subset of fields stored in setInfo (Sensor, Level, Processor, Resolution)

    The correspondence between this set and the collection ID is determined in path_CODE/collections.csv

    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param options: dictionary, containing the info of the config file.
    :param header: string, the header of the column in collections.csv with the collections of the given online database.
    :return:
    collection_IDs, a list of strings, each corresponding to the ID of a given collection in the online data store
    e.g. EUMETSAT's Data Store.
    NB: Multiple Data Store collections may be associated with a single processing baseline
        e.g. EUM:DAT:0557, EUM:DAT:0558, EUM:DAT:0407, EUM:DAT:0408 --> Collection 3
    '''
    pathCollections = os.path.join(options['path_CODE_HOME'], 'collections.csv')
    collections = wfc.read_CSV_table(pathCollections)
    cond = (collections['Sensor'              ] == setInfo['Sensor'              ]) & \
           (collections['Level'               ] == setInfo['Level'               ]) & \
           (collections['Collection'          ] == setInfo['Collection'          ]) & \
           (collections['Processor'           ] == setInfo['Processor'           ]) & \
           (collections['Resolution'          ] == setInfo['Resolution'          ]) & \
           (collections['Platforms'].apply(lambda x: setInfo['Platform'] in x.split(';')))

    collections = collections.loc[cond,:]

    errorMessageTuple =  (setInfo['Sensor'],setInfo['Level'],setInfo['Processor'],
                          setInfo['Resolution'],pathCollections)
    if collections.shape[0] == 0:
        raise ValueError('No entry for: %s, %s, %s, %s at %s' % errorMessageTuple)
    if collections.shape[0] > 1:
        raise ValueError('Multiple entries for: %s, %s, %s, %s at %s (should be unique!)' % errorMessageTuple)

    try:
        collections_IDs = collections[header].values[0].split(';')
    except:
        raise ValueError('Non-existent %s for: %s, %s, %s, %s at %s' % ((header,) + errorMessageTuple))

    collections_IDs = collections_IDs

    return collections_IDs


def download_SatDataList_prod_catalogue(SatDataList,lat,lon,prod_catalogue,download_specs,download_option):
    '''
    Purpose: Download/list/produce product catalogue according to download_option.
    param SatDataList: a list, with /full/path(s)/to/SatData
    param lat: a float, latitude
    param lon: a float, longitude
    param prod_catalogue:
        If download_option = 'download_extract_delete' --> a dictionary, with the products to be downloaded
            during step 'minifiles'
        Else:
            None
    param download_specs: a dictionary, with specifications to populate the product_catalogue
    param download_option: a string
        - 'standard' --> products are downloaded in batch in step SatData
        - 'download_extract_delete' --> products are catalogued in prod_catalogue and only downloaded in step 'minifiles'
            - once all minifiles associated to a given product (list of lat-lons) are extracted then product is deleted.
        - 'list_only' --> products are only listed, not downloaded

    returns:
    SatDataList --> updated accordingly (only if download does't fail)
    prod_catalogue --> updated according to online search retrieval
    '''
    image_exists = wfc.exists_remove_file(download_specs['image_path'], False,verbose=True)
    if download_option == 'standard' and not image_exists:
        status = download_SatData(download_specs)
    else:
        status = True
        if download_option == 'download_extract_delete':
            if download_specs['product'] not in prod_catalogue:
                prod_catalogue[download_specs['product']] = download_specs
            if 'lat_lon' not in prod_catalogue[download_specs['product']]:
                prod_catalogue[download_specs['product']]['lat_lon'] = []
            prod_catalogue[download_specs['product']]['lat_lon'] += [(float(lat), float(lon))]

        elif download_option not in ['standard','list_only']:
            raise ValueError('satellite_download_option should be "standard", "list_only" or "download_extract_delete", %s instead' % download_option)
    if status:
        SatDataList += [download_specs['image_path']]

    return SatDataList, prod_catalogue

def SatDataDownload(online_dataset, collection_IDs, platform, collection,
                    lat, lon, time_start, time_stop, path_to_SatData, prod_catalogue, download_option='standard', datastore=None):
    '''
    Retrieves a series of products from a given online dataset (e.g. EUMETSAT Data Store or NASA OBPG), that corresponds
    to the user's specific search:
        a single point lat/lon, a time range, and a product "collection" (i.e. specific sensor, level, processing baseline, resolution)
        The product collection is related to EUMETSATdataStore_IDs (this mapping is specified at eumdacCollection).

    :param online_dataset: a string, indicating the online SatData source.
        Current possible inputs are:
            - 'EUMETSATdataStore'
            - 'EUMETSATdataLake' (only for internal use at EUMETSAT, won't work otherwise)
            - 'NASA_OBPG'
    :param collection_IDs: a list of strings, each indicating a Collection ID in a given online dataset
        e.g. for EUMETSAT's Data Store, 'EUM:DAT:0407'
    :param path_credentials: a string, the full path to the file containing the online Data Set credentials
        The file must be in json format and must contain all the necessary keys,
        e.g. for EUMETSAT Data Store:
        consumer_key
        consumer_secret
        (get them by login at https://data.eumetsat.int/, under user icon --> API key)
        e.g. of file: ~/.eumdac_credentials.json [fake credentials]:
        {
        "consumer_key": "sar6lgwqpcF_ArsoFc_LQan0QxEa",
        "consumer_secret": "D1g1Lx9aIqKv7HtZzyjeoeWW7s4x"}

    :param platform: a string, indicating the satellite platform. Check supported inputs at CODE_HOME/collections.csv.
    :param collection: a string, indicating the collection baseline. Check supported inputs at CODE_HOME/collections.csv.
    :param lat: a string, indicating the latitude of the point of interest (decimal degrees North)
    :param lon: a string, indicating the latitude of the point of interest (decimal degrees East)
    :param time_start: a string, indicating the start time of the period of interest: format yyyy-mm-ddThh:mm:ss
    :param time_stop: a string, indicating the end time of the period of interest: format yyyy-mm-ddThh:mm:ss
    :param path_to_SatData: a string, the full path to the directory where you wish to store the SatData downloaded from EUMETSAT Data Store.
    :param prod_catalogue:
        if download_option = 'download_extract_delete' --> a dictionary, with the product catalogue to be downloaded/deleted during step "minifiles"
        else: None
    :param download_option: a string (optional, default: 'standard'),
        if 'standard' download and list products
        if 'list_only', just list retrieved matching SatData.
        if 'download_extract_delete', list available SatData according to search and generate "prod_catalogue" dictionary
            necessary to download-extract-delete in the step "minifiles".
    :return:
    SatDataList: a list, containing the list of SatData that satisfy the search
    prod_catalogue: updated according to the search.
    '''

    # Defining point-wise bounding box, E=W, N=S
    W = lon
    S = lat
    E = lon
    N = lat

    SatDataList = []
    if online_dataset in ['EUMETSATdataStore', 'EUMETSATdataLake']:
        # Bounding box
        bbox = ', '.join([W, S, E, N])

        # Collection number
        collNum = collection.split('.')[-1]

        # Platform
        sat = platform.replace('S3','Sentinel-3')

        # Iterate through collection IDs.
        for EUMETSATdataStore_ID in collection_IDs:
            selected_collection = datastore.get_collection(EUMETSATdataStore_ID)

            wfc.printSpec('')

            try:
                products = selected_collection.search(bbox=bbox, dtstart=time_start.replace(' ','T'), dtend=time_stop.replace(' ','T'), sat=sat)
                products = list(products)
            except:
                products = []
            finally:
                if len(products) == 0:
                    wfc.printSpec('')

            # List NRT and NTC products
            productsNRT = [str(p)[:31] for p in products if ('_NR_' + collNum in str(p))]
            productsNTC = [str(p)[:31] for p in products if ('_NT_' + collNum in str(p))]

            # Download full products
            for product0 in products:
                wfc.printSpec('Downloading product %s' % product0)
                product = str(product0)

                ## TODO (to improve) remove products whose nominal acquisiton time is not between time_start and time_stop
                product_time = datetime.strptime(product[16:31], '%Y%m%dT%H%M%S')
                if (product_time < datetime.strptime(time_start, '%Y-%m-%dT%H:%M:%S')) or (product_time > datetime.strptime(time_stop, '%Y-%m-%dT%H:%M:%S')):
                    wfc.printSpec('Skipping %s because it is out of time_start-time_stop bound' % product)
                    continue

                # If NRT product is retrieved together with the NTC equivalent, then skip...
                if ('_NR_' + collNum in product) and (product[:31] in productsNRT) and (product[:31] in productsNTC):
                    continue

                # define download specifications.
                image_path = os.path.join(path_to_SatData, product)
                download_specs = {}
                download_specs['image_path'] = image_path
                download_specs['product'] = product
                download_specs['online_dataset'] = online_dataset
                download_specs['product0'] = product0

                # Decide whether to download, list, add to product catalogue according to download_option
                SatDataList, prod_catalogue = download_SatDataList_prod_catalogue(SatDataList, lat, lon, prod_catalogue,
                                                                                  download_specs, download_option)

    elif online_dataset == 'NASA_OBPG':

        wfc.printSpec('')

        # Workaround for lat/lon whose first significant figure is on 10^-4 (very close to Equator or Greenwich...)
        W0 = float(W)
        if np.abs(W0)<10**-4:
            W0 = np.round(W0*(10**4))/10**4
            W = str(W0)
            E = W
        S0 = float(S)
        if np.abs(S0)<10**-4:
            S0 = np.round(S0*(10**4))/10**4
            S = str(S0)
            N = S

        # Perform search (check if NTC, otherwise fall back to NRT)
        got_products = False
        for collection_ID in collection_IDs:
            results0 = ea.search_data(
                short_name=collection_ID,
                bounding_box=(W, S, E, N), # (lower_left_lon, lower_left_lat, upper_right_lon, upper_right_lat)
                temporal=(time_start, time_stop),
                count=255)

            # Skip downloads if image already exists
            results = []
            SatDataList = []
            for result in results0:
                image = os.path.join(path_to_SatData, result.render_dict['umm']['DataGranule']['Identifiers'][0]['Identifier'])
                SatDataList.append(image)
                if not os.path.exists(image):
                    results.append(result)

            # Perform downloads
            if len(results) > 0:
                wfc.printSpec('NASA Earthaccess, downloading ... ')
                _ = ea.download(results, path_to_SatData)
                got_products = True
            else:
                wfc.printSpec('')

            # If products obtained for NTC, then skip NRT search...
            if got_products:
                break

        # TODO implement download_extract_delete option...
        prod_catalogue = None

    # Sort SatData by name
    SatDataList = sorted(SatDataList)
    return SatDataList, prod_catalogue

def latLonTime2SatData_batch(options):
    '''
    Purpose: Batch process each of the queried sets (each of the rows in )
    :param options: a dictionary (obtained from parsing config_file.ini
    :return:
        prod_catalogue:
        download_option = 'download_extract_delete' --> a dictionary, with the products to be downloaded
            during step 'minifiles'
        Else:
            None

    Creates:
        1) latLonTimeRanges_SetID.csv, a CSV containing queried lat/lon and time ranges
        2) SatDataLists directory with lists of satellite data...
    '''

    satellite_datasets = wfc.read_satellite_datasets(options['path_output'])

    path_to_SatDataLists = os.path.join(options['path_output'],'SatDataLists')
    if not os.path.exists(path_to_SatDataLists):
        os.mkdir(path_to_SatDataLists)

    # Check consistency between download_option and satellite_source
    if options['satellite_source'] == 'local':
        if options['satellite_download_option'] != 'list_only':
            wfc.printSpec('satellite_download_option changed to "list_only", because satellite_source: "local"')
        options['satellite_download_option'] = 'list_only'

    # Initialize prod_catalogue
    download_option = options['satellite_download_option']
    if download_option == 'download_extract_delete':
        prod_catalogue = {}
    else:
        prod_catalogue = None

    # Initialize latLonTimeRanges, loop according to sets in /path_output/satellite_datasets.csv
    latLonTimeRanges = {}
    for s0,setInfo in satellite_datasets.iterrows():
        wfc.printSpec('')
        collection = setInfo['Collection']

        SatDataSetID = wfc.setInfo2setID(setInfo)

        FS = wfc.fileStruct(setInfo, options)

        path_to_SatDataList = os.path.join(path_to_SatDataLists,'SatDataList_%s.txt' % SatDataSetID)
        SatDataList_exists = wfc.exists_remove_file(path_to_SatDataList, options['overwrite_SatDataLists'] or options['overwrite_SatData'])

        path_to_SatDataList_llt = os.path.join(path_to_SatDataLists,'SatDataList_%s_latLonTimeRanges.csv' % SatDataSetID)
        SatDataList_llt_exists = wfc.exists_remove_file(path_to_SatDataList_llt, options['overwrite_SatDataLists'] or options['overwrite_SatData'])

        if SatDataList_exists and SatDataList_llt_exists:
            continue

        # Dealt with Lat/lon/time ranges - according to how they are defined in satellite_datasets.csv
        if 'path_to_latLonTimeRanges' in setInfo:
            latLonTimeRanges[s0] = pd.read_csv(setInfo['path_to_latLonTimeRanges'],header=0)
        elif ('path_to_timeRanges' in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):
            latLonTimeRanges[s0] = pd.read_csv(setInfo['path_to_timeRanges'],header=0)
            latLonTimeRanges[s0]['Lat'] = setInfo['Lat']
            latLonTimeRanges[s0]['Lon'] = setInfo['Lon']
        elif ('time_start' in setInfo) and ('time_stop' in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):
            latLonTimeRanges[s0] = pd.DataFrame(data={'Lat':[setInfo['Lat']],'Lon':[setInfo['Lon']],
                                                      'time_start':[setInfo['time_start']], 'time_stop':[setInfo['time_stop']]},
                                             columns=['Lat','Lon','time_start','time_stop'])
        elif ('time_start' not in setInfo) and ('time_stop' not in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):# No time limit considered (arbitrary starting point: 1978-10-24, launch of CZCS ...)
            now = datetime.now(datetime.UTC); now = '%s-%02d-%02dT%02d:%02d:%02d' % (now.year,now.month,now.day,now.hour,now.minute,now.second)
            latLonTimeRanges[s0] = pd.DataFrame(data={'Lat':[setInfo['Lat']],'Lon':[setInfo['Lon']],
                                                      'time_start':['1978-10-24T00:00:00'], 'time_stop':[now]},
                                             columns=['Lat','Lon','time_start','time_stop'])
        else:
            raise ValueError('Please review lat, lon, time_start and time_stop inputs in: %s' % options['satellite_datasets'])

        latLonTimeRanges[s0][SatDataSetID] = np.nan

        platform = setInfo['Platform']

        # online_dataset: 'EUMETSATdataStore', 'EUMETSATdataLake', 'NASA_OBPG' or None
        online_dataset = next((r for r in online_repositories.keys() if setInfo['path_to_SatData'].startswith(r)), None)

        if online_dataset:
            # EUMETSATdataStore v. EUMETSATdataLake: Importing credentials and geting token are the only different steps
            if online_dataset == 'EUMETSATdataLake':  # Only for internal EUMETSAT use!!
                # Import will not work for standard users..
                import edlcli

                # Load credentials
                try:
                    with open(os.path.join(os.path.expanduser('~'), '.edlcli_credentials.json')) as json_file:
                        credentials = json.load(json_file)
                except:
                    raise ValueError('Problem reading credentials file. Please check format')

                # Get token
                token = edlcli.EDLApiKey(credentials['api-key'])
                datastore = edlcli.Edl(token)
            elif online_dataset == 'EUMETSATdataStore':

                credentials = GetAnc_credentials.read_user_credentials(online_dataset)

                token = eumdac.AccessToken((credentials[0], credentials[1]))
                datastore = eumdac.DataStore(token)

            elif online_dataset == 'NASA_OBPG':

                datastore = None

                # Earthaccess: Log in
                try:
                    ea.login()
                except:
                    raise ValueError('Could not log in to NASA Earth Access! '
                                     'Check connectivity, proxy, and firewall settings. Also check '
                                     'credentials under ~/.netrc (Windows: ~/_netrc)')

            # Get download and overwrite flags from options.
            overwrite_flag = options['overwrite_SatData']

            online_repository = online_repositories[online_dataset]

            online_search_error = 'If choosing the %s option, then path_to_SatData must be written as ' \
                                  '%s:::/full/path/to/SatData' % (online_dataset,online_dataset)

            # Read catalogue of already-performed searches (not to repeat them!)
            pathSearches = os.path.join(options['path_output'],online_repository['searchLog'])
            searches_exist = wfc.exists_remove_file(pathSearches, options['overwrite_searches'] or options['overwrite_SatData'])
            if searches_exist:
                searches = pd.read_csv(pathSearches,dtype=str)
            else:
                searches = pd.DataFrame(columns=['platform', 'collection', 'Lat','Lon','time_start','time_stop'])

            # Extract path_to_SatData from setInfo
            try:
                path_to_SatData = ':::'.join(setInfo['path_to_SatData'].split(':::')[1:])
                assert(len(path_to_SatData)>0)
            except:
                raise ValueError(online_search_error)

            # If overwrite_SatData = True, remove the WHOLE SatData directory
            path_to_SatData_exists = wfc.exists_remove_file(path_to_SatData, overwrite_flag,verbose=False)

            # If non-existent, create SatData output directory (at path_to_SatData)
            if not path_to_SatData_exists:
                Path(path_to_SatData).mkdir(parents=True)

            # Read collection IDs
            collection_IDs = onlineCollections(setInfo, options, online_repository['collection_IDs'])

            # Iterate over lat-lon-time query points
            SatDataList = []
            for l0, llt in latLonTimeRanges[s0].iterrows():
                wfc.printSpec('')

                Lat        = '%.10f' % llt['Lat']
                if '.' in Lat:
                    Lat = Lat.rstrip('0')

                Lon        = '%.10f' % llt['Lon']
                if '.' in Lon:
                    Lon = Lon.rstrip('0')

                time_start = llt['time_start']
                time_stop  = llt['time_stop']

                # Determine whether search was already performed, and skip in case True
                searchFlag = np.any( (searches['platform'] == platform) & \
                                           (searches['collection'] == collection) & \
                                           (searches['Lat'] == Lat) & \
                                           (searches['Lon'] == Lon) & \
                                           (searches['time_start'] == time_start) & \
                                           (searches['time_stop'] == time_stop))
                if searchFlag:
                    wfc.printSpec('Search was already done, skipping...')
                    continue
                else:
                    new_row = {  'platform': platform,
                                 'collection': collection,
                                 'Lat': Lat,
                                 'Lon': Lon,
                                 'time_start': time_start,
                                 'time_stop': time_stop}
                    # As proposed by https://stackoverflow.com/questions/75956209/error-dataframe-object-has-no-attribute-append
                    searches = pd.concat([searches, pd.DataFrame([new_row])], ignore_index=True)

                # Download SatData, append to SatDataList, and to prod_catalogue according to options.
                SatDatas_timeRange, prod_catalogue = SatDataDownload(online_dataset, collection_IDs, platform, collection,
                                                                 Lat, Lon, time_start, time_stop, path_to_SatData,
                                                                 prod_catalogue, download_option=download_option, datastore=datastore)
                SatDataList += SatDatas_timeRange
                latLonTimeRanges[s0].loc[l0, SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange])

            searches.to_csv(pathSearches,index=False)

        elif setInfo['path_to_SatData'].startswith('local'):

            # Build list of candidate images (before time check)

            # Get path to be queried from satellite_datasets.csv
            _, path_to_SatData = wfc.SatData_dir(setInfo['path_to_SatData'])

            # if single netcdf (e.g. MODIS standard OBPG product) then list files.
            if FS['SatData_format'] == 'single_netcdf':
                imgPaths = wfc.list_files_in_directory(path_to_SatData)
            # else list only sub-directories containing just files (e.g. OLCI standard EUM product)
            elif FS['SatData_format'] == 'multiple_netcdf':
                imgPaths = wfc.get_dirs_with_only_files(path_to_SatData,result=list())

            imgPaths_checked = wfc.check_image_names(imgPaths, setInfo, FS)

            # Check for time window, assign a time stamp for each image.
            SatDataList = []
            imgTimes = np.zeros((len(imgPaths_checked),), dtype= pd._libs.tslibs.timestamps.Timestamp)
            for i0, img in enumerate(imgPaths_checked):
                imgTimes[i0] = pd.to_datetime(wfc.dateUTC(os.path.basename(img), FS, product_stage='SatData'))

            # Iterate over each insitu station / queried lat lon time.
            for l0, llt in latLonTimeRanges[s0].iterrows():
                within_range = (imgTimes > pd.to_datetime(llt['time_start'])) & (imgTimes < pd.to_datetime(llt['time_stop']))
                SatDatas_timeRange = np.array(imgPaths_checked)[within_range].tolist()
                SatDataList += SatDatas_timeRange
                latLonTimeRanges[s0].loc[l0,SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange])

            # No SatData found
            if len(SatDataList) == 0:
                setInfoStr = ', '.join(['%s "%s"' % (k,v) for k,v in setInfo.items()])
                wfc.printSpec('No SatData found locally for ' + setInfoStr)

        elif setInfo['path_to_SatData'] == 'query_local_DB_vertices:query_local_DB_vertices':
            # Option only valid at EUMETSAT's offline infrastructure
            import latLonTime2SatData_vertices as l2s_vert

            SatDataList = l2s_vert.SatDataList_from_vertices(path_to_SatDataLists,SatDataSetID,latLonTimeRanges,s0,setInfo, options)

        SatDataList = sorted(list(set(SatDataList)))

        # Write SatDataList
        wfc.printSpec('Writing SatDataList for set %s to: %s' % (SatDataSetID,path_to_SatDataList))

        if not os.path.exists(path_to_SatDataList):
            with open(path_to_SatDataList, mode='wt', encoding='utf-8') as myfile:
                myfile.write('\n'.join(SatDataList))

        # Raise error if any image is "repeated"!
        times_SatDataList = set([wfc.dateUTC(os.path.basename(img), FS, product_stage='SatData') for img in SatDataList])
        if len(times_SatDataList) < len(SatDataList):
            wfc.printSpec('WARNING, CRITICAL: Repeated images in "%s"!' % path_to_SatDataList)

        if not os.path.exists(path_to_SatDataList_llt):
            latLonTimeRanges[s0].to_csv(path_to_SatDataList_llt,index=False)

    # Compare SatDataLists according to comparable collections in satellite_datasets
    if options['compare_collections']:
        comparable_pairs = wfc.get_collection_tuples(satellite_datasets, options, mode='pairs')
        wfc.compare_collection_list(comparable_pairs, options, step='SatData')

    return prod_catalogue

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Obtain a list of SatData according to specifications.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/full/path/to/config_file.ini'

    ####################################################################################################################

    # TEST
    # latq = -31.97475
    # lonq = 115.3875
    # vertices = {}
    # V0 = np.array([- 24.893138, -179.716134, -31.746149, 177.729677, -34.908614, -168.663904, -27.874623, -166.971115])
    # V0 = np.array([57.770475,111.709734,-69.782198, - 17.832427, - 78.336872, - 48.673694,55.04988,132.505158])
    # V0 = np.array([-29.295774, 112.309172, - 36.102519, 109.460222, - 39.408764, 123.789016, - 32.384994, 125.573452])
    # V0 = np.array([70.941298,147.62618799999998,-72.127594,62.985617,-82.95715899999999,86.754094,67.31069,179.50370999999998])
    # V0 = np.array([71.011541,122.384808,-72.111177,37.972775,-82.914205,61.982917,67.373088,154.35576799999998])
    # V0 = np.array([71.404637,154.230164,-72.02104,70.84417499999999,-82.70035299999999,95.867166,67.716593,-173.273728])
    #
    # vertices['lat00'] = V0[0]
    # vertices['lon00'] = V0[1]
    # vertices['lat10'] = V0[2]
    # vertices['lon10'] = V0[3]
    # vertices['lat11'] = V0[4]
    # vertices['lon11'] = V0[5]
    # vertices['lat01'] = V0[6]
    # vertices['lon01'] = V0[7]
    #
    # a = queryInsideVertices(latq,lonq,vertices)

    # TEST
    # time_start = '2013-01-01T14:06:00'
    # time_stop = '2020-12-31T14:36:00'
    # path_to_SatDataVertices = '/tcenas/s3optcal/workdata/ocean_colour/mdb/SatDataVertices/S3A'
    #
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.max_columns', None)
    #
    # lon = -18.1573
    # lat = 27.5876
    # llt2SatData(lat,lon,time_start,time_stop,path_to_SatDataVertices)

    options = wfc.config2options(args.config_file)

    latLonTime2SatData_batch(options)
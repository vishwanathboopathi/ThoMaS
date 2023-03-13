import numpy as np
import argparse
import math
import pandas as pd
import glob
import os
import workflow_common as wfc
from datetime import datetime
import eumdac
import shutil
from pathlib import Path
import zipfile

'''
Creation of SatData lists to obtain minifiles (extractions)

Purpose of this script: Creates a list of SatData from where minifiles (extractions) will be created.

Currently operational for the following combinations of:

platform/sensors-processor-level:

S3x/OLCI-IPF-L1 [x=A,B,C,D]
S3x/OLCI-IPF-L2 [x=A,B,C,D]
Aqua/MODIS-SeaDAS-L2
x/VIIRS-SeaDAS-L2 [x=Suomi-NPP,NOAA20]

The option 'query_local_DB' can only be used inside EUMETSAT's offline infrastructure, and is only operational for S3 IPF data.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def setInfo2verticesDB(setInfo, options):
    '''
    Purpose of this function: Retrieve path to set of "SatData vertices" (used to determine whether a certain location falls
     inside a SatData or not) and path to SatData database according to specifications provided in setInfo

    :param setInfo: a dictionary containing information on Platform, Sensor, Level, Processor and Resolution of a certain
    set of SatData. According to these specifications, a concrete path to where the required SatData can be found will ne returned.
    :param options: a dictionary containing the key path_CODE_HOME, with the full path to the EDB repository.
    (obtained from parsing config_file.ini)
    :return:
    path_to_DB: full path to the corresponding set of SatData (organised in trees /yyyy/mm/dd)
    path_to_SatDataVertices: full path to the corresponding set of vertices (organised in trees /yyyy, and files vertices_yyyymmdd.csv)
    '''
    path_CODE_HOME = options['path_CODE_HOME']
    path_collections = os.path.join(path_CODE_HOME,'collections_DSNNAS.csv')
    paths = pd.read_csv(path_collections,header=0, dtype=str)
    cond = (paths['Platform'  ] == setInfo['Platform'  ]) & \
           (paths['Sensor'    ] == setInfo['Sensor'    ]) & \
           (paths['Level'     ] == setInfo['Level'     ]) & \
           (paths['Processor' ] == setInfo['Processor' ]) & \
           (paths['Resolution'] == setInfo['Resolution'])
    paths = paths.loc[cond,:]

    if paths.shape[0] == 0:
        raise ValueError('No local vertices DB for: %s, %s, %s, %s, %s' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution']))
    elif paths.shape[0] > 1:
        raise ValueError('Multiply-defined entry for: %s, %s, %s, %s, %s \n Please check %s!' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution'],path_collections))

    path_to_DB = paths['path_to_DB'].values[0]
    path_to_SatDataVertices = paths['path_to_SatDataVertices'].values[0]

    return path_to_DB, path_to_SatDataVertices

def latlon2sphereR1(lat, lon):
    '''
    Transform lat and lon coordinates to cartesian vectors, assuming a spherical datum of radius = 1.
    :param lat: a float, latitude, degrees North
    :param lon: a float, longitude, degrees East
    :return:
    r: np.array (3x1), with the cartesian coordinates associated to lat and lon, assuming a spherical datum of radius = 1.
    '''
    x = np.cos(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    y = np.sin(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    z = np.sin(lat * np.pi / 180)
    r = np.array([x,y,z])
    return r

def angle(a,b,acute=False):
    '''
    Compute angle between vectors a and b.
    :param a: np.array (3x1) of floats.
    :param b: np.array (3x1) of floats.
    :param acute: optional, a Boolean. If True, obtuse (>90) angles are transformed to their supplementary acute ones.
    Also, if angle is negative, it is transformed to positive.
    :return:
    ang: a float, the angle between a and b.
    '''
    ang = math.acos(np.dot(a,b)/np.linalg.norm(a)/np.linalg.norm(b))
    if acute:
        if ang < 0:
            ang = - ang
        if ang > np.pi/2:
            ang = np.pi - ang
    return ang


def queryInsideVertices(latq,lonq,vertices):
    '''
    Purpose: Test whether a certain queried lat/lon pair belongs or not to a SatData, whose vertices are indicated in "vertices".
    This is an approximate procedure based on linear algebra. Please see diagram in: latlontime2SatData_tests/query_point_in_SatData_linearAlgebra.jpg

    :param latq: a float, the latitude  (decimal degrees North) of the query point.
    :param lonq: a float, the longitude (decimal degrees East) of the query point.
    :param vertices: a dictionary containing the latitudes and longitudes of the four vertices (corners rectangular grid) of the queried SatData.
    :return:
    insideVertices: a Boolean, True if the queried point was found to be contained "inside" the solid angle defined by the vertices.
    '''

    # Transform query point and vertices from lat-lon to cartesian coordinates using a datum of radius = 1
    q = latlon2sphereR1(latq, lonq)
    verticesIDs = ['00','01','10','11']
    for vertex in verticesIDs:
        vertices['r%s' % vertex] = latlon2sphereR1(vertices['lat%s' % vertex],vertices['lon%s' % vertex])

    # Find normals of the four planes defined by the four vertices passing through the origin (0,0,0)
    x0 = np.cross(vertices['r00'], vertices['r01'])
    x1 = np.cross(vertices['r10'], vertices['r11'])
    y0 = np.cross(vertices['r00'], vertices['r10'])
    y1 = np.cross(vertices['r01'], vertices['r11'])

    # Normalise the vectors (not strictly required).
    x0 = x0/np.linalg.norm(x0)
    x1 = x1/np.linalg.norm(x1)
    y0 = y0/np.linalg.norm(y0)
    y1 = y1/np.linalg.norm(y1)

    # Find intersection lines (passing through the origin) of planes defined by x0 and x1 (Lx) and of planes defined by y0 and y1 (Ly).
    Lx = np.cross(x0, x1)
    Ly = np.cross(y0, y1)

    # Normalise the vectors (not strictly required)
    Lx = Lx/np.linalg.norm(Lx)
    Ly = Ly/np.linalg.norm(Ly)

    # xq (yq): normal to the plane defined by the query point and Lx (Ly)
    xq = np.cross(Lx, q)
    yq = np.cross(Ly, q)

    # Normalise the vectors (not strictly required)
    xq = xq/np.linalg.norm(xq)
    yq = yq/np.linalg.norm(yq)

    # Orientate the semi-planes with normals xq, x0 and x1 in a (counter?)-clockwise direction wrt Lx:
    if np.dot(np.cross(xq, q),Lx)<0:
        xq = -xq
    if np.dot(np.cross(x0, vertices['r00'] + vertices['r01']),Lx)<0:
        x0 = -x0
    if np.dot(np.cross(x1, vertices['r10'] + vertices['r11']),Lx)<0:
        x1 = -x1

    # Orientate the semi-planes with normals yq, y0 and y1 in a (counter?)-clockwise direction wrt Ly:
    if np.dot(np.cross(yq, q),Ly)<0:
        yq = -yq
    if np.dot(np.cross(y0, vertices['r00'] + vertices['r10']),Ly)<0:
        y0 = -y0
    if np.dot(np.cross(y1, vertices['r01'] + vertices['r11']),Ly)<0:
        y1 = -y1

    # Compute the angles to decide wether semiplane xq lies within semiplanes x0 and x1
    acuteFlag = False
    angxq0 = angle(xq, x0, acute=acuteFlag)
    angxq1 = angle(xq, x1, acute=acuteFlag)
    angx01 = angle(x0, x1, acute=acuteFlag)

    # Compute the angles to decide wether semiplane yq lies within semiplanes y0 and y1
    angyq0 = angle(yq, y0, acute=acuteFlag)
    angyq1 = angle(yq, y1, acute=acuteFlag)
    angy01 = angle(y0, y1, acute=acuteFlag)

    # Apply condition with a tolerance factor, defined by "tolerance"
    tolerance = 0.0001
    if (angxq0 < angx01 + tolerance) and (angxq1 < angx01 + tolerance) and (angyq0 < angy01 + tolerance) and (angyq1 < angy01 + tolerance):
        insideVertices = True
    else:
        insideVertices = False

    # TEST
    # import matplotlib.pyplot as plt
    # plt.close('all')
    # fig = plt.figure()
    #
    # ax = fig.add_subplot(111, projection='3d')
    # plt.title("acuteFlag = %s: %s" % (acuteFlag,insideVertices))
    # ax.plot([0,q[0]], [0,q[1]], [0,q[2]],'-k', lw=1)
    #
    # ax.plot([0,Lx[0]],[0,Lx[1]],[0,Lx[2]],'--',color=np.random.rand(3), lw=1, label='Lx')
    # ax.plot([0,Ly[0]],[0,Ly[1]],[0,Ly[2]],'--',color=np.random.rand(3), lw=1, label='Ly')
    #
    # ax.plot([0,vertices['r00'][0]], [0,vertices['r00'][1]], [0,vertices['r00'][2]],'-r', lw=1, label='00')
    # ax.plot([0,vertices['r10'][0]], [0,vertices['r10'][1]], [0,vertices['r10'][2]],'-g', lw=1, label='10')
    # ax.plot([0,vertices['r11'][0]], [0,vertices['r11'][1]], [0,vertices['r11'][2]],'-b', lw=1, label='11')
    # ax.plot([0,vertices['r01'][0]], [0,vertices['r01'][1]], [0,vertices['r01'][2]],'-m', lw=1, label='01')
    #
    # ax.plot([vertices['r00'][0],vertices['r01'][0]], [vertices['r00'][1],vertices['r01'][1]], [vertices['r00'][2],vertices['r01'][2]],'--k', lw=1)
    # ax.plot([vertices['r01'][0],vertices['r11'][0]], [vertices['r01'][1],vertices['r11'][1]], [vertices['r01'][2],vertices['r11'][2]],'--k', lw=1)
    # ax.plot([vertices['r11'][0],vertices['r10'][0]], [vertices['r11'][1],vertices['r10'][1]], [vertices['r11'][2],vertices['r10'][2]],'--k', lw=1)
    # ax.plot([vertices['r10'][0],vertices['r00'][0]], [vertices['r10'][1],vertices['r00'][1]], [vertices['r10'][2],vertices['r00'][2]],'--k', lw=1)
    #
    # plt.legend()
    # ax.set_xlim(-1.1,1.1)
    # ax.set_ylim(-1.1,1.1)
    # ax.set_zlim(-1.1,1.1)
    return insideVertices

def eumdacCollection(setInfo, options):
    '''
    Determine the collection ID that corresponds to a given collection/bucket in EUMETSAT's Data Store, given a subset
    of fields stored in setInfo (Sensor, Level, Processor, Resolution)

    The correspondence between this set and the collection ID is determined in /path/to/EDBcode/collections.csv

    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param options: dictionary, containing the info of the config file.
    :return:
    EUMETSATdataStore_IDs, a list of strings, each corresponding to the ID of a given collection in EUMETSAT's Data Store.
    NB: Multiple Data Store collections may be associated with a single processing baseline
        e.g. EUM:DAT:0557, EUM:DAT:0558, EUM:DAT:0407, EUM:DAT:0408 --> Collection 3
    '''
    pathEUMETSATdataStoreCollections = os.path.join(options['path_CODE_HOME'], 'collections.csv')
    eumdacSpecs = pd.read_csv(pathEUMETSATdataStoreCollections,header=0, dtype=str)
    cond = (eumdacSpecs['Sensor'              ] == setInfo['Sensor'              ]) & \
           (eumdacSpecs['Level'               ] == setInfo['Level'               ]) & \
           (eumdacSpecs['Processor'           ] == setInfo['Processor'           ]) & \
           (eumdacSpecs['Resolution'          ] == setInfo['Resolution'          ])

    eumdacSpecs = eumdacSpecs.loc[cond,:]

    errorMessageTuple =  (setInfo['Sensor'],setInfo['Level'],setInfo['Processor'],
                          setInfo['Resolution'],pathEUMETSATdataStoreCollections)
    if eumdacSpecs.shape[0] == 0:
        raise ValueError('No entry for: %s, %s, %s, %s at %s' % errorMessageTuple)
    if eumdacSpecs.shape[0] > 1:
        raise ValueError('Multiple entries for: %s, %s, %s, %s at %s (should be unique!)' % errorMessageTuple)

    EUMETSATdataStore_IDs = eumdacSpecs['EUMETSATdataStore_IDs'].values[0].split(';')

    return EUMETSATdataStore_IDs

def eumdacSearchDownload(platform, collection, lat, lon, time_start, time_stop, EUMETSATdataStore_IDs, path_EUMETSATdataStore_credentials, path_to_SatData):
    '''
    Retrieves a series of products from EUMETSAT's Data Store that corresponds to the user's specific search:
        a single point lat/lon, a time range, and a product "collection" (i.e. specific sensor, level, processing baseline, resolution)
        The product collection is related to EUMETSATdataStore_IDs (this mapping is specified at eumdacCollection).

    :param platform: a string, indicating the satellite platform. Current possible inputs are: S3A, S3B.
    :param collection: a string, indicating the collection baseline.
    :param lat: a string, indicating the latitude of the point of interest (decimal degrees North)
    :param lon: a string, indicating the latitude of the point of interest (decimal degrees East)
    :param time_start: a string, indicating the start time of the period of interest: format yyyy-mm-dd hh:mm:ss
    :param time_stop: a string, indicating the end time of the period of interest: format yyyy-mm-dd hh:mm:ss
    :param EUMETSATdataStore_IDs: a list of strings, each indicating a Collection ID in EUMETSAT's Data Store (e.g. EUM:DAT:0407)
    :param path_EUMETSATdataStore_credentials: a string, the full path to the file containing the EUMETSAT's Data Store credentials
        The file must contain a single line containing your EUMETSAT Data Store consumer_key and consumer_secret
        (get them by login at https://data.eumetsat.int/, under user icon --> API key)
        e.g. of file: ~/.eumdac/credentials:
                                sar6lgwqpcF_ArsoFc_LQan0QxEa,D1g1Lx9aIqKv7HtZzyjeoeWW7s4x [fake credentials]
    :param path_to_SatData: a string, the full path to the directory where you wish to store the SatData downloaded from EUMETSAT Data Store.
    :return:
    SatDataList: a list, containing the list of SatData that satisfy the search
    '''

    if not os.path.exists(path_EUMETSATdataStore_credentials):
        raise IOError('Credentials file not found at: %s' % path_EUMETSATdataStore_credentials)

    try:
        credentials = open(path_EUMETSATdataStore_credentials, 'r').read().strip().split(',')
    except:
        raise ValueError('Problem reading credentials file. Please check format')

    if len(credentials)<2:
        raise ValueError('consumer secret and consumer key must be separated by a comma ","')

    consumer_key, consumer_secret = credentials

    token = eumdac.AccessToken((consumer_key, consumer_secret))

    datastore = eumdac.DataStore(token)

    # Collection number
    collNum = collection.split('.')[-1]

    # Single location bounding box, E=W, N=S
    W = lon
    S = lat
    E = lon
    N = lat

    bbox = ', '.join([W,S,E,N])

    sat = platform.replace('S3','Sentinel-3')

    SatDataList = []

    if not os.path.exists(path_to_SatData):
        Path(path_to_SatData).mkdir(parents=True)

    for EUMETSATdataStore_ID in EUMETSATdataStore_IDs:
        selected_collection = datastore.get_collection(EUMETSATdataStore_ID)
        try:
            products = selected_collection.search(bbox=bbox, dtstart=time_start.replace(' ','T'), dtend=time_stop.replace(' ','T'), sat=sat)
        except:
            print('Problem with EUMDAC search. Skipping')
            products = []
        # Download full products
        for product0 in products:

            product = str(product0)

            ## TODO (to improve) remove products whose nominal acquisiton time is not between time_start and time_stop
            product_time = datetime.strptime(product[16:31], '%Y%m%dT%H%M%S')
            if (product_time < datetime.strptime(time_start, '%Y-%m-%dT%H:%M:%S')) or (product_time > datetime.strptime(time_stop, '%Y-%m-%dT%H:%M:%S')):
                print('Skipping %s because it is out of time_start-time_stop bound' % product)
                continue

            # Do not include NR (near real time) products, and products whose collection does not coincide with the requested one...
            if not '_NT_' + collNum in product:
                continue

            # # TODO (to improve): Workaround to circumvent incorrect products in the operational collection
            # if glob.glob(os.path.join(path_to_SatData,product[:31] + '*')):
            #     continue

            dst = os.path.join(path_to_SatData,product)
            SatDataList += [dst]

            if os.path.exists(dst):
                print('%s: Product already exists, skipping...' % product)
                continue

            print('%s: Downloading product!' % product)

            # If HTTP error is raised (due to lack of connection), re-try process several (kmax) times
            flag = True; k = 0; kMax=10
            while (flag and k<kMax):
                try:
                    with product0.open() as fsrc, open(dst + '.zip', mode='wb') as fdst:
                        shutil.copyfileobj(fsrc, fdst)
                except:
                    print('HTTP error, retrying!')
                    k += 1
                else:
                    flag = False

            with zipfile.ZipFile(dst + '.zip', 'r') as zip_ref:
                zip_ref.extractall(path_to_SatData)
            os.remove(dst + '.zip')

    SatDataList = sorted(SatDataList)
    return SatDataList

def latLonTime2SatData(lat, lon, time_start, time_stop, path_to_SatDataVertices, path_to_DB=None, FS=None):
    '''
    Purpose: Selects SatData that overpass the queried "lat", "lon" and whose acquisition times
    fall between "time_start" and "time_stop".
    :param lat: a string, the queried latitude,  degrees North
    :param lon: a string, the queried longitude, degrees East
    :param time_start: a string, the start time, of the format 'yyyy-mm-dd hh:mm:ss'
    :param time_stop: a string, the stop time, of the format 'yyyy-mm-dd hh:mm:ss'
    :param path_to_SatDataVertices: a string, the full path to the SatDataVertices directory tree of a given set of SatData
        (defined according to Platform, Sensor, Level, Processor, Resolution)
    :param path_to_DB: optional (must be provided together with FS), a string, the path to the SatData database that is to be
        queried (defined according to Platform, Sensor, Level, Processor, Resolution)
    :param FS: optional (must be provided together with path_to_DB), a dictonary, with specifications on how to read the
        SatData from the SatData database (defined according to Platform, Sensor, Level, Processor, Resolution)
        FS is obtained from reading the corresponding configuration files stored at ./SatData_minifile_config
    :return: SatData, a pandas DataFrame, containing information on the selected SatData:
        1. Acquisition time,
        2. lat/lon of the four vertices of the SatData,
        3. N, S, W, E coordinates of the minimum rectangle in lat/lon space containing the full SatData
        4. A flag indicating whether the SatData intersects the Greenwich/AntiGreenwich line
            (in that case, the pre-selection according to N, S, W, E is not performed)
        5. full/path/to/SatData in the local DB (only if path_to_DB and FS are specified).
    '''
    lat = float(lat)
    lon = float(lon)

    if (path_to_DB is not None) and (FS is not None):
        acqTimeSpec = wfc.splitS(FS['SatData_name_time'])
        SatData_name_format = FS['SatData_name_format']
        SatData_name_format_aux = list(SatData_name_format)

    time_start = pd.to_datetime(time_start)
    time_stop  = pd.to_datetime(time_stop)

    years = [str(year) for year in range(time_start.year,time_stop.year+1)]

    date_start = str(time_start.year) + "%02d" % time_start.month + "%02d" % time_start.day
    date_stop  = str( time_stop.year) + "%02d" %  time_stop.month + "%02d" %  time_stop.day

    SatDatas = pd.DataFrame(columns=['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01','S','N','W','E','Greenwich/Anti-Greenwich','pathSatData'])

    # Loop over the tree structure of the vertices DB (/dd) to find the queried SatData
    for y0,year in enumerate(years):
        # Read the vertices files available in the vertices DB.
        dates_vertices = glob.glob(os.path.join(path_to_SatDataVertices,year,'vertices_*.csv'))
        dates = [int(os.path.basename(file)[9:-4]) for file in dates_vertices]
        dates = sorted([date for date in dates if ((date >= int(date_start)) and (date <= int(date_stop)))])
        for date in dates:
            # Read the vertices file corresponding to date
            date_vertices = pd.read_csv(os.path.join(path_to_SatDataVertices,year,'vertices_%i.csv' % date))
            # filter times only if date is the first or the last date of the queried time range
            # (otherwise, all SatData fall within queried timelapse)
            if str(date) in [date_start,date_stop]:
                date_vertices['timeStampUTC'] = pd.to_datetime(date_vertices['timeStampUTC'])
                date_vertices = date_vertices.loc[((date_vertices['timeStampUTC']>time_start) & (date_vertices['timeStampUTC']<time_stop)),:]

            # Slice acc. to latitude if queried lat falls outside lat limits englobing the SatData
            lat_vertices = date_vertices[['lat00','lat01','lat10','lat11']]
            date_vertices['S'] = lat_vertices.min(axis=1)
            date_vertices['N'] = lat_vertices.max(axis=1)
            date_vertices = date_vertices.loc[((date_vertices['N'] > lat) & (date_vertices['S'] < lat))]

            # Slice acc. to longitude if queried lon falls outside lon limits englobing the SatData
            # If SatData intersects the Greenwich/Anti-Greenwich meridians, slice does not occur.

            lon_vertices = date_vertices[['lon00','lon01','lon10','lon11']]
            date_vertices['W'] = lon_vertices.min(axis=1)
            date_vertices['E'] = lon_vertices.max(axis=1)
            date_vertices['Greenwich/Anti-Greenwich'] = date_vertices['W'] * date_vertices['E'] < 0
            date_vertices = date_vertices.loc[((date_vertices['E'] > lon) & (date_vertices['W'] < lon)) | (date_vertices['Greenwich/Anti-Greenwich'])]

            # Detect, for the remaining SatData, if queried lat/lon falls "inside" the (queryInsideVertices)
            date_vertices = date_vertices.set_index('timeStampUTC')
            for t0,SatDataVertices in date_vertices.iterrows():
                verticesCoords = SatDataVertices.loc[[col for col in SatDataVertices.index if col.startswith('l')]].to_dict()
                isinSatData = queryInsideVertices(lat,lon,verticesCoords)
                # If yes, write to output. Otherwise, skip.
                if isinSatData:
                    SatDatas.loc[t0,:-1] = SatDataVertices
                    if (path_to_DB is not None) and (FS is not None):
                        t = pd.Timestamp(t0)
                        SatData_name_format_aux[int(acqTimeSpec[1].split(':')[0]):int(acqTimeSpec[1].split(':')[1])] = t.strftime(acqTimeSpec[0])
                        SatData_name_format = ''.join(SatData_name_format_aux)
                        pathSatData = glob.glob(os.path.join(path_to_DB, str(t.year), '%02d' % t.month, '%02d' % t.day, SatData_name_format))
                        if len(pathSatData) == 0:
                            pathSatData += ['SatData missing from DB (acquisition time: %s)' % t.strftime(acqTimeSpec[0])]
                        SatDatas.loc[t0,'pathSatData'] = pathSatData[0]
    return SatDatas

def latLonTime2SatData_batch(options):
    '''
    Purpose: Batch process each of the queried sets (each of the rows in )
    :param options: a dictionary (obtained from parsing config_file.ini
    :return: Nothing

    Creates two files containing:
        1) A list of the SatData that correspond to the queried lat/lon and time ranges (/path/to//SatDataList_setID)
        2) Same as 1 but with more detailed information (/path/to/TODO/vertices_output_setID)
    '''

    path_satellite_datasets = os.path.join(options['path_output'],'satellite_datasets.csv')

    satellite_datasets = pd.read_csv(path_satellite_datasets,header=0, dtype=str).fillna('NA').apply(lambda x: x.str.strip())

    path_to_SatDataLists = os.path.join(options['path_output'],'SatDataLists')
    if not os.path.exists(path_to_SatDataLists):
        os.mkdir(path_to_SatDataLists)

    latLonTimeRanges = {}
    for s0,setInfo in satellite_datasets.iterrows():
        collection = setInfo['Collection']

        SatDataSetID = wfc.setInfo2setID(setInfo)

        FS = wfc.fileStruct(setInfo, options)

        path_to_SatDataList = os.path.join(path_to_SatDataLists,'SatDataList_' + SatDataSetID)
        if os.path.exists(path_to_SatDataList):
            print('List %s already exists at: %s!' % (os.path.basename(path_to_SatDataList),path_to_SatDataLists))
            continue

        # Time ranges
        if 'path_to_latLonTimeRanges' in setInfo:
            latLonTimeRanges[s0] = pd.read_csv(setInfo['path_to_latLonTimeRanges'],header=0, dtype=str)
        elif ('path_to_timeRanges' in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):
            latLonTimeRanges[s0] = pd.read_csv(setInfo['path_to_timeRanges'],header=0, dtype=str)
            latLonTimeRanges[s0]['Lat'] = setInfo['Lat']
            latLonTimeRanges[s0]['Lon'] = setInfo['Lon']
        elif ('time_start' in setInfo) and ('time_stop' in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):
            latLonTimeRanges[s0] = pd.DataFrame(data={'Lat':[setInfo['Lat']],'Lon':[setInfo['Lon']],
                                                      'time_start':[setInfo['time_start']], 'time_stop':[setInfo['time_stop']]},
                                             columns=['Lat','Lon','time_start','time_stop'])
        elif ('time_start' not in setInfo) and ('time_stop' not in setInfo) and ('Lat' in setInfo) and ('Lon' in setInfo):# No time limit considered (arbitrary starting point: 1978-10-24, launch of CZCS ...)
            now = datetime.utcnow(); now = '%s-%02d-%02d %02d:%02d:%02d' % (now.year,now.month,now.day,now.hour,now.minute,now.second)
            latLonTimeRanges[s0] = pd.DataFrame(data={'Lat':[setInfo['Lat']],'Lon':[setInfo['Lon']],
                                                      'time_start':['1978-10-24 00:00:00'], 'time_stop':[now]},
                                             columns=['Lat','Lon','time_start','time_stop'])
        else:
            raise ValueError('Please review lat, lon, time_start and time_stop inputs in: %s' % options['satellite_datasets'])

        latLonTimeRanges[s0][SatDataSetID] = np.nan

        platform = setInfo['Platform']

        if setInfo['path_to_SatData'].startswith('EUMETSATdataStore'):
            pathEumdacSearches = os.path.join(options['path_output'],'eumdacSearchInventory')
            if os.path.exists(pathEumdacSearches):
                eumdacSearches = pd.read_csv(pathEumdacSearches,dtype=str)
            else:
                eumdacSearches = pd.DataFrame(columns=['platform', 'collection', 'Lat','Lon','time_start','time_stop'])

            try:
                path_to_SatData = setInfo['path_to_SatData'].split(':')[1]
                assert(len(path_to_SatData)>0)
            except:
                raise ValueError('If choosing the EUMETSATdataStore option, then path_to_SatData must be written as EUMETSATdataStore:/full/path/to/SatData')

            homeDir = os.path.expanduser('~')

            path_EUMETSATdataStore_credentials = os.path.join(homeDir, '.eumdac','credentials')
            if not os.path.exists(path_EUMETSATdataStore_credentials):
                raise IOError('file not found: %s!' % path_EUMETSATdataStore_credentials)

            EUMETSATdataStore_IDs = eumdacCollection(setInfo, options)

            SatDataList = []
            for l0, llt in latLonTimeRanges[s0].iterrows():
                Lat        = llt['Lat']
                Lon        = llt['Lon']
                time_start = llt['time_start']
                time_stop  = llt['time_stop']

                eumdacSearchFlag = np.any( (eumdacSearches['platform'] == platform) & \
                                           (eumdacSearches['collection'] == collection) & \
                                           (eumdacSearches['Lat'] == str(Lat)) & \
                                           (eumdacSearches['Lon'] == str(Lon)) & \
                                           (eumdacSearches['time_start'] == time_start) & \
                                           (eumdacSearches['time_stop'] == time_stop))
                if eumdacSearchFlag:
                    print('Search was already done, skipping...')
                    continue
                else:
                    eumdacSearches = eumdacSearches.append({'platform': platform,
                                                            'collection': collection,
                                                            'Lat': str(Lat),
                                                            'Lon': str(Lon),
                                                            'time_start': time_start,
                                                            'time_stop':time_stop}, ignore_index=True)

                try:
                    SatDatas_timeRange = eumdacSearchDownload(platform, collection, Lat, Lon, time_start, time_stop, EUMETSATdataStore_IDs, path_EUMETSATdataStore_credentials, path_to_SatData)
                except:
                    print('Problem with EUMDAC, skipping...')
                    SatDatas_timeRange = []
                SatDataList += SatDatas_timeRange
                latLonTimeRanges[s0].loc[l0, SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange])

            eumdacSearches.to_csv(pathEumdacSearches,index=False)

        elif setInfo['path_to_SatData'].startswith('local'):
            SatDataList = []
            for l0, llt in latLonTimeRanges[s0].iterrows():
                SatDatas_timeRange = wfc.imgSeries(llt['Lat'], llt['Lon'], llt['time_start'], llt['time_stop'], setInfo, FS, options, product_stage='SatData')
                SatDataList += SatDatas_timeRange
                latLonTimeRanges[s0].loc[l0,SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange])
        elif setInfo['path_to_SatData'] == 'query_local_DB':# Option only valid at EUMETSAT's offline infrastructure

            path_to_DB, path_to_SatDataVertices = setInfo2verticesDB(setInfo, options)

            SatDatas = pd.DataFrame()

            for l0, llt in latLonTimeRanges[s0].iterrows():
                SatDatas_timeRange = latLonTime2SatData(llt['Lat'], llt['Lon'], llt['time_start'], llt['time_stop'], path_to_SatDataVertices,path_to_DB=path_to_DB, FS=FS)
                SatDatas = pd.concat([SatDatas, SatDatas_timeRange], axis=0)
                latLonTimeRanges[s0].loc[l0, SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange['pathSatData'].values])
            SatDataList = SatDatas['pathSatData'].to_list()
            SatDatas.index.name = 'timeStampUTC'
            SatDatas.to_csv(os.path.join(path_to_SatDataLists, 'vertices_output_%s.csv' % SatDataSetID))

        SatDataList = sorted(list(set(SatDataList)))

        # Write SatDataList
        print('Writing SatDataList for set %s to: %s' % (SatDataSetID,path_to_SatDataList))
        with open(path_to_SatDataList, mode='wt', encoding='utf-8') as myfile:
            myfile.write('\n'.join(SatDataList))

        latLonTimeRanges[s0].to_csv(path_to_SatDataList + '_latLonTimeRanges',index=False)

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
       # Config file must contain
       [global]
       path_CODE_HOME: path to EDB workflow code

       [satellite]
       satellite_datasets: /full/path/to/satellite_datasets.csv containing specifications on the sets of interest
       (SetID,Lat,Lon,Platform,Sensor,Level,Processor,Collection,Resolution,path_to_SatData,path_to_minifiles,path_to_EDB,path_to_timeRanges)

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
    # time_start = '2013-01-01 14:06:00'
    # time_stop = '2020-12-31 14:36:00'
    # path_to_SatDataVertices = '/tcenas/s3optcal/workdata/ocean_colour/mdb/SatDataVertices/S3A'
    #
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.max_columns', None)
    #
    # lon = -18.1573
    # lat = 27.5876
    # llt2SatData(lat,lon,time_start,time_stop,path_to_SatDataVertices)

    options = wfc.config2options(config_file.config_file)

    latLonTime2SatData_batch(options)
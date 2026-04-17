#!/usr/bin/env python
# coding: utf-8
#%%
import os
import pandas as pd
import xarray as xr
import glob
import argparse
import xml.etree.ElementTree as ET
import numpy as np
import datetime

import workflow_common as wfc

'''
Creation of databases of SatData vertices

This script will only work in EUMETSAT's offline infrastructure.

author: Juan Ignacio Gossn (EUMETSAT)
'''

############# AUXILIARY FUNCTIONS #############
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
    ang = np.arccos(np.clip(np.sum(a * b, axis=-1) / np.linalg.norm(a, axis=-1) / np.linalg.norm(b, axis=-1), -1, 1))
    if acute:
        ang[ang < 0] = - ang[ang < 0]
        ang[ang > np.pi/2] = np.pi - ang[ang > np.pi/2]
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
    # plt.clf(); plt.close()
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

def manifest2vertices(PDUfile):

    manifestFile = os.path.join(PDUfile,'xfdumanifest.xml')

    # Parse the XML file
    tree = ET.parse(manifestFile)
    root = tree.getroot()

    pos_list = root.find('.//{http://www.opengis.net/gml}posList')
    latLons = pos_list.text.strip().split()

    lats = np.array([float(f) for f0,f in enumerate(latLons) if not f0 % 2])[:-1]
    lons = np.array([float(f) for f0,f in enumerate(latLons) if f0 % 2])[:-1]

    latLons = np.array([lats,lons]).T

    r = latlon2sphereR1(lats, lons).T

    rVectors = r - np.roll(r,-1, axis=0)

    a = rVectors
    b = np.roll(rVectors, -1, axis=0)

    angles = np.round(np.abs(angle(a,b)/(np.pi/2)))

    vertices = latLons[angles==1,:]

    if np.shape(vertices) != (4,2):
        raise ValueError('Too few/many vertices detected at "%s"' % manifestFile)

    return vertices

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
    path_collections = os.path.join(path_CODE_HOME,'collections_vertices.csv')
    paths = wfc.read_CSV_table(path_collections)
    cond = (paths['Sensor'    ] == setInfo['Sensor'    ]) & \
           (paths['Level'     ] == setInfo['Level'     ]) & \
           (paths['Processor' ] == setInfo['Processor' ]) & \
           (paths['Resolution'] == setInfo['Resolution'])
    paths = paths.loc[cond,:]

    if paths.shape[0] == 0:
        raise ValueError('No local vertices DB for: %s, %s, %s, %s, %s' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution']))
    elif paths.shape[0] > 1:
        raise ValueError('Multiply-defined entry for: %s, %s, %s, %s, %s \n Please check %s!' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution'],path_collections))

    path_to_manifests = paths['path_to_manifests'].values[0]
    path_to_vertices = paths['path_to_vertices'].values[0]

    return path_to_manifests, path_to_vertices

def latLonTime2vertices(lat, lon, time_start, time_stop, path_to_vertices, path_to_manifests, setInfo, FS):
    '''
    Purpose: Selects SatData that overpass the queried "lat", "lon" and whose acquisition times
    fall between "time_start" and "time_stop".
    :param lat: a string, the queried latitude,  degrees North
    :param lon: a string, the queried longitude, degrees East
    :param time_start: a string, the start time, of the format 'yyyy-mm-ddThh:mm:ss'
    :param time_stop: a string, the stop time, of the format 'yyyy-mm-ddThh:mm:ss'
    :param path_to_vertices: a string, the full path to the vertices directory tree of a given set of SatData
        (defined according to Platform, Sensor, Level, Processor, Resolution)
    :return: SatDatas, a pandas DataFrame, containing information on the selected SatData:
        1. Acquisition time,
        2. lat/lon of the four vertices of the SatData,
        3. N, S, W, E coordinates of the minimum rectangle in lat/lon space containing the full SatData
        4. A flag indicating whether the SatData intersects the Greenwich/AntiGreenwich line
            (in that case, the pre-selection according to N, S, W, E is not performed)
        5. full/path/to/SatData in the local DB (only if path_to_manifests and FS are specified).
    '''
    platform = setInfo['Platform']
    # resolution = setInfo['Resolution']
    time_format, time_in_name = FS['SatData_name_time'].split(', ')
    time_in_name_start, time_in_name_end = [int(c) for c in time_in_name.split(':')]
    name_format = FS['SatData_name_format']

    lat = float(lat)
    lon = float(lon)

    time_start = pd.to_datetime(time_start)
    time_stop  = pd.to_datetime(time_stop)

    years = [str(year) for year in range(time_start.year,time_stop.year+1)]

    date_start = str(time_start.year) + "%03d" % time_start.day_of_year
    date_stop  = str( time_stop.year) + "%03d" %  time_stop.day_of_year

    SatDatas = pd.DataFrame(columns=['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01','S','N','W','E','Greenwich/Anti-Greenwich','pathSatData'])

    # Loop over the tree structure of the vertices DB (/dd) to find the queried SatData
    for y0,year in enumerate(years):
        # Read the vertices files available in the vertices DB.
        dates_vertices = glob.glob(os.path.join(path_to_vertices,platform.lower(),year,'vertices_*.csv'))
        dates = [os.path.basename(file)[9:-4] for file in dates_vertices]
        dates = sorted([date for date in dates if ((int(date) >= int(date_start)) and (int(date) <= int(date_stop)))])
        for date in dates:
            # Read the vertices file corresponding to date
            date_vertices = pd.read_csv(os.path.join(path_to_vertices,platform.lower(),year,'vertices_%s.csv' % date))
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
            for t0,vertices in date_vertices.iterrows():
                verticesCoords = vertices.loc[[col for col in vertices.index if col.startswith('l')]].to_dict()
                isinSatData = queryInsideVertices(lat,lon,verticesCoords)
                # If yes, write to output. Otherwise, skip.
                if isinSatData:
                    SatDatas.loc[t0,[c for c in SatDatas.columns if c != 'pathSatData']] = vertices
                    t1 = datetime.datetime.strptime(t0, '%Y-%m-%d %H:%M:%S').strftime(time_format)
                    SatData_name = list(name_format)
                    SatData_name[time_in_name_start:time_in_name_end] = list(t1)
                    SatData_name = ''.join(SatData_name)
                    pathSatData = glob.glob(os.path.join(path_to_manifests, platform.lower(), year, date.split('_')[1], SatData_name))
                    if len(pathSatData) == 0:
                        raise ValueError('SatData missing from DB (acquisition time: %s)' % t0)
                    SatDatas.loc[t0,'pathSatData'] = os.path.basename(pathSatData[0])
    return SatDatas

def vertices_date(FS,collection,date=None):
    '''
    Purpose: Generate database of vertices (containing lat and lon of each of the four corners of the SatData.
    Each vertices file contains all the lats and lons of each of the four vertices (named 00, 01, 10, 11) of all the
    SatData of the DB corresponding to a certain date
    :param FS: a dictionary, obtained from parsing the corresponding config_file stored at ./SatData_minifile_config
    :param collection: a dictionary, containing the paths to data bases of manifests and vertices.
        manifests: should be organised with structure path_to_manifests/yyyy/ddd/PDU_SAFE_NAME/xfdu.manifest.xml.
            yyyy=year
            ddd=day of year
        vertices: should be organised with structure path_to_vertices/platform/yyyy/vertices_yyyy_ddd.csv.
    :param date: optional, a string, the query date (yyyyddd).
        If none, all the SatData in the SatData DB will be read and the vertices will be extracted.
    :return: nothing

    A database of vertices is created, following the tree structure:
    path_to_vertices/Platform/yyyy
    '''
    pathIn0   = os.path.join(collection['path_to_manifests'],collection['Platform'].lower())
    pathOut0 = os.path.join(collection['path_to_vertices'],collection['Platform'].lower())
    if not os.path.exists(pathOut0):
        os.makedirs(pathOut0, exist_ok=True)

    errorLog = os.path.join(pathOut0,'errorLog')
    if not os.path.exists(errorLog):
        open(errorLog, 'a').close()

    if date:
        dates  = {date[:4]:[date[4:6]]}
    else:
        years = sorted(os.listdir(pathIn0))
        years = [year for year in years if (len(year) == 4) and (year.isnumeric())]

    for year in years:
        if date is not None and year not in dates:
            continue
        pathOut = os.path.join(pathOut0, year)
        if not os.path.exists(pathOut):
            os.mkdir(pathOut)
        for doy in ['{:03d}'.format(s+1) for s in range(366)]:
            if date is not None and year not in dates and doy not in dates[year]:
                continue
            fileOut = os.path.join(pathOut, 'vertices_%s_%s.csv' % (year,doy))
            if os.path.exists(fileOut):
                continue

            pathIn = os.path.join(pathIn0, year, doy)
            SatDataList = sorted(glob.glob(os.path.join(pathIn, FS['SatData_name_format'])))
            if len(SatDataList) == 0:
                continue

            wfc.printSpec('Vertices for %s, year %s, doy %s' % (collection['Platform'],year,doy))

            SatDataTimes = {wfc.dateUTC(os.path.basename(SatData),FS,product_stage='SatData'):SatData for SatData in SatDataList}

            verticesIDs = ['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01']
            vertices = pd.DataFrame(index=SatDataTimes.keys(),columns=verticesIDs)
            vertices.index.name = 'timeStampUTC'

            for t,SatData in SatDataTimes.items():
                if (collection['Sensor'] == 'OLCI') and (collection['Processor'] == 'IPF'):
                    try:
                        vertices_PDU = manifest2vertices(SatData)
                    except:
                        wfc.printSpec('Problem reading %s' % os.path.basename(SatData))
                        vertices.drop(index=t)
                        wfc.append2listlog(pathOut0, 'errorLog', SatData)
                        continue
                else:
                    raise ValueError('Not supported for sensor %s and processor %s' % (collection['Sensor'],collection['Processor']))
                for v0,vertex in enumerate(['00','10','11','01']):
                    vertices.loc[t,['lat' + vertex, 'lon' + vertex]] = vertices_PDU[v0,:]
            vertices.to_csv(fileOut)

def vertices_update(path_CODE_HOME=None):
    '''
    Purpose: Create the vertices database for all the sets of SatData specified in ./latlontime_config.csv
    :param options: a dictionary, created by parsing a config_file, as the config_file.ini at ./examples
    :return: Nothing

    The vertices database will be created, according to what is specified in ./latlontime_config.csv.
    '''

    if not path_CODE_HOME:
        path_CODE_HOME = os.path.dirname(__file__)

    options = {'path_CODE_HOME':path_CODE_HOME}

    collections_vertices = pd.read_csv(os.path.join(path_CODE_HOME, 'collections_vertices.csv'), header=0,
                               dtype=str).fillna('NA')
    for s0, collection_vertices in collections_vertices.iterrows():
        platforms = collection_vertices['Platforms'].split(';')
        for platform in platforms:
            collection_vertices['Platform'] = platform
            FS = wfc.fileStruct(collection_vertices, options)
            vertices_date(FS, collection_vertices, date=None)

def SatDataList_from_vertices(path_to_SatDataLists,SatDataSetID,latLonTimeRanges,s0,setInfo, options):
    path_to_manifests, path_to_vertices = setInfo2verticesDB(setInfo, options)

    FS = wfc.fileStruct(setInfo, options)

    SatDatas = pd.DataFrame()

    for l0, llt in latLonTimeRanges[s0].iterrows():
        SatDatas_timeRange = latLonTime2vertices(llt['Lat'], llt['Lon'], llt['time_start'], llt['time_stop'],
                                                 path_to_vertices,path_to_manifests,setInfo,FS)
        SatDatas = pd.concat([SatDatas, SatDatas_timeRange], axis=0)
        latLonTimeRanges[s0].loc[l0, SatDataSetID] = ';'.join([os.path.basename(SatData) for SatData in SatDatas_timeRange['pathSatData'].values])
    SatDataList = SatDatas['pathSatData'].to_list()
    SatDatas.index.name = 'timeStampUTC'
    SatDatas.to_csv(os.path.join(path_to_SatDataLists, 'vertices_output_%s.csv' % SatDataSetID))

    return SatDataList

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description=".")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')
    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_extractions.ini'
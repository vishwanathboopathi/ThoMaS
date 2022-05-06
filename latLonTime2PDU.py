import numpy as np
import argparse
import math
import pandas as pd
import glob
import os
import PDU2EDB_common as P2E

def setInfo2verticesDB(setInfo, options):
    path_CODE_HOME = options['path_CODE_HOME']
    path_lltConfig = os.path.join(path_CODE_HOME,'latlontime_config.csv')
    paths = pd.read_csv(path_lltConfig,header=0, dtype=str)
    cond = (paths['Platform'  ] == setInfo['Platform'  ]) & \
           (paths['Sensor'    ] == setInfo['Sensor'    ]) & \
           (paths['Level'     ] == setInfo['Level'     ]) & \
           (paths['Processor' ] == setInfo['Processor' ]) & \
           (paths['Resolution'] == setInfo['Resolution'])
    paths = paths.loc[cond,:]

    if paths.shape[0] == 0:
        raise IOError('No local DB for: %s, %s, %s, %s, %s' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution']))
    elif paths.shape[0] > 1:
        raise IOError('Multiply-defined entry for: %s, %s, %s, %s, %s \n Please check %s!' % (setInfo['Platform'],setInfo['Sensor'], setInfo['Level'], setInfo['Processor'], setInfo['Resolution'],path_lltConfig))

    path_to_DB = paths['path_to_DB'].values[0]
    path_to_PDUvertices = paths['path_to_PDUvertices'].values[0]

    return path_to_DB, path_to_PDUvertices

def latlon2sphereR1(lat, lon):
    '''

    :param lat:
    :param lon:
    :return:
    '''
    x = np.cos(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    y = np.sin(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    z = np.sin(lat * np.pi / 180)
    r = np.array([x,y,z])
    return r

def angle(a,b,acute=False):
    # a = np.array([1,0,0])
    # b = np.array([-1,-0.1,0])
    ang = math.acos(np.dot(a,b)/np.linalg.norm(a)/np.linalg.norm(b))
    if acute:
        if ang < 0:
            ang = - ang
        if ang > np.pi/2:
            ang = np.pi - ang
    return ang

# test whether it belongs or not to the PDU
def queryInsideVertices(latq,lonq,vertices):
    # see diagram

    tolerance = 0.0001

    q  = latlon2sphereR1(latq, lonq)

    verticesIDs = ['00','01','10','11']
    for vertex in verticesIDs:
        vertices['r%s' % vertex] = latlon2sphereR1(vertices['lat%s' % vertex],vertices['lon%s' % vertex])

    # Initial check to avoid query points in "opposite" side of the planet
    for vertex in verticesIDs:
        if np.dot(q, vertices['r%s' % vertex]) < 0:
            insideVertices = False
            return insideVertices

    x0 = np.cross(vertices['r00'], vertices['r01'])
    x1 = np.cross(vertices['r10'], vertices['r11'])
    y0 = np.cross(vertices['r00'], vertices['r10'])
    y1 = np.cross(vertices['r01'], vertices['r11'])

    Lx = np.cross(x0, x1)
    Ly = np.cross(y0, y1)

    xq = np.cross(Lx, q)
    yq = np.cross(Ly, q)

    angxq0 = angle(xq, x0, acute=True)
    angxq1 = angle(xq, x1, acute=True)
    angx01 = angle(x0, x1, acute=True)

    angyq0 = angle(yq, y0, acute=True)
    angyq1 = angle(yq, y1, acute=True)
    angy01 = angle(y0, y1, acute=True)

    if (angxq0 < angx01 + tolerance) and (angxq1 < angx01 + tolerance) and (angyq0 < angy01 + tolerance) and (angyq1 < angy01 + tolerance):
        insideVertices = True
    else:
        insideVertices = False
    return insideVertices

def latLonTime2PDU(lat, lon, time_start, time_stop, path_to_PDUvertices, path_to_DB=None, FS=None):

    if (path_to_DB is not None) and (FS is not None):
        acqTimeSpec = P2E.splitS(FS['PDU_name_time'])
        PDU_name_format = FS['PDU_name_format']
        PDU_name_format_1 = list(PDU_name_format)

    time_start = pd.to_datetime(time_start)
    time_stop  = pd.to_datetime(time_stop)

    years = [str(year) for year in range(time_start.year,time_stop.year+1)]

    date_start = str(time_start.year) + "%02d" % time_start.month + "%02d" % time_start.day
    date_stop  = str(time_stop.year) + "%02d" % time_stop.month + "%02d" % time_stop.day

    PDUs = pd.DataFrame(columns=['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01','S','N','W','E','Greenwich/Anti-Greenwich','pathPDU'])

    for y0,year in enumerate(years):
        dates_vertices = glob.glob(os.path.join(path_to_PDUvertices,year,'vertices_*.csv'))
        dates = [int(os.path.basename(file)[9:-4]) for file in dates_vertices]
        dates = sorted([date for date in dates if ((date >= int(date_start)) and (date <= int(date_stop)))])
        for date in dates:
            date_vertices = pd.read_csv(os.path.join(path_to_PDUvertices,year,'vertices_%i.csv' % date))
            # filter times only if date is the first or the last, otherwise, all PDUs fall within queried timelapse
            if str(date) in [date_start,date_stop]:
                date_vertices['timeStampUTC'] = pd.to_datetime(date_vertices['timeStampUTC'])
                date_vertices = date_vertices.loc[((date_vertices['timeStampUTC']>time_start) & (date_vertices['timeStampUTC']<time_stop)),:]

            # Slice acc. to latitude
            lat_vertices = date_vertices[['lat00','lat01','lat10','lat11']]
            date_vertices['S'] = lat_vertices.min(axis=1)
            date_vertices['N'] = lat_vertices.max(axis=1)
            date_vertices = date_vertices.loc[((date_vertices['N'] > lat) & (date_vertices['S'] < lat))]

            # Slice acc. to longitude (keep PDUs that intersect the Greenwich/Anti-Greenwich meridians!)
            lon_vertices = date_vertices[['lon00','lon01','lon10','lon11']]
            date_vertices['W'] = lon_vertices.min(axis=1)
            date_vertices['E'] = lon_vertices.max(axis=1)
            date_vertices['Greenwich/Anti-Greenwich'] = date_vertices['W'] * date_vertices['E'] < 0
            date_vertices = date_vertices.loc[(((date_vertices['E'] > lon) & (date_vertices['W'] < lon)) | date_vertices['Greenwich/Anti-Greenwich'])]

            date_vertices = date_vertices.set_index('timeStampUTC')
            for t0,PDUvertices in date_vertices.iterrows():
                verticesCoords = PDUvertices.loc[[col for col in PDUvertices.index if col.startswith('l')]].to_dict()
                isinPDU = queryInsideVertices(lat,lon,verticesCoords)
                if isinPDU:
                    PDUs.loc[t0,:-1] = PDUvertices
                    if (path_to_DB is not None) and (FS is not None):
                        t = pd.Timestamp(t0)
                        PDU_name_format_1[int(acqTimeSpec[1].split(':')[0]):int(acqTimeSpec[1].split(':')[1])] = t.strftime(acqTimeSpec[0])
                        PDU_name_format = ''.join(PDU_name_format_1)
                        pathPDU = glob.glob(os.path.join(path_to_DB, str(t.year), '%02d' % t.month, '%02d' % t.day, PDU_name_format))
                        if len(pathPDU) == 0:
                            pathPDU += ['PDU missing from DB (acquisition time: %s)' % t.strftime(acqTimeSpec[0])]
                        PDUs.loc[t0,'pathPDU'] = pathPDU[0]
    return PDUs

def latLonTime2PDU_batch(options):
    sets = pd.read_csv(options['setsCSV'],header=0, dtype=str).fillna('NA')
    path_to_PDUlists = os.path.split(options['setsCSV'])[0]

    for _,setInfo in sets.iterrows():

        FS = P2E.fileStruct(setInfo, options)

        setID = '_'.join([setInfo['Platform'],setInfo['Sensor'],setInfo['Level'],setInfo['Processor'],setInfo['Processor_version/AC'],setInfo['Collection'],setInfo['Resolution'],setInfo['Site ID']])

        if setInfo['path_to_PDU'] == 'query_local_DB':
            lat = float(setInfo['Lat'])
            lon = float(setInfo['Lon'])
            timeRanges = pd.read_csv(setInfo['path_to_timeRanges'],header=0, dtype=str)
            path_to_DB, path_to_PDUvertices = setInfo2verticesDB(setInfo, options)

            PDUs = pd.DataFrame()

            for _,timeRange in timeRanges.iterrows():
                time_start = timeRange['time_start']
                time_stop  = timeRange['time_stop']

                PDUs_timeRange = latLonTime2PDU(lat, lon, time_start, time_stop, path_to_PDUvertices, path_to_DB=path_to_DB, FS=FS)
                PDUs = pd.concat([PDUs,PDUs_timeRange], axis=0)
            PDUlist = sorted(PDUs['pathPDU'].to_list())
            PDUs.index.name = 'timeStampUTC'
            PDUs.to_csv(os.path.join(path_to_PDUlists,'vertices_output_%s.csv' % setID))
        else:
            _, PDUs = P2E.imgSeries(setInfo, FS, options, product_stage='PDU')
            PDUlist = sorted(list(PDUs.values()))

        # Write PDUlist
        path_to_PDUlist = os.path.join(path_to_PDUlists,'PDUlist_' + setID)
        print('Writing PDUlist for set %s to: %s' % (setID,path_to_PDUlist))
        with open(path_to_PDUlist, mode='wt', encoding='utf-8') as myfile:
            myfile.write('\n'.join(PDUlist))


if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    '''

    parser = argparse.ArgumentParser(description=".")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()
    # Manual test
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB/config/config_extractions.ini'

    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)


    # Manual test
    # time_start = '2013-01-01 14:06:00'
    # time_stop = '2020-12-31 14:36:00'
    # path_to_PDUvertices = '/tcenas/s3optcal/workdata/ocean_colour/mdb/PDUvertices/S3A'
    #
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.max_columns', None)
    #
    # lon = -18.1573
    # lat = 27.5876
    # llt2PDU(lat,lon,time_start,time_stop,path_to_PDUvertices)
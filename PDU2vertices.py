#!/usr/bin/env python
# coding: utf-8
#%%
import numpy as np
import os
import pandas as pd
import xarray as xr
import glob
import argparse
import PDU2EDB_common as P2E
import math

'''
ALGO
'''

############# AUXILIARY FUNCTIONS #############

def PDUvertices_update(options):
    '''

    :param options:
    :return:
    '''
    llt_sets = pd.read_csv(os.path.join(options['path_CODE_HOME'],'latlontime_config.csv'),header=0, dtype=str).fillna('NA')
    for _,llt_set in llt_sets.iterrows():
        FS = P2E.fileStruct(llt_set, options)
        PDUvertices_date(FS,llt_set,date=None)


def PDUvertices_date(FS,llt_set,date=None):

    pathOut0 = os.path.join(llt_set['path_to_PDUvertices'])
    if not os.path.exists(pathOut0):
        os.mkdir(pathOut0)

    errorLog = os.path.join(pathOut0,'errorLog')
    if not os.path.exists(errorLog):
        open(errorLog, 'a').close()

    if date:
        dates  = {date[:4]:{date[4:6]:[date[6:8]]}}
    else:
        dates = {}
        years = sorted(os.listdir(os.path.join(llt_set['path_to_lltdir'])))
        for year in years:
            dates[year] = {}
            months = sorted(os.listdir(os.path.join(llt_set['path_to_lltdir'],year)))
            for month in months:
                dates[year][month] = sorted(os.listdir(os.path.join(llt_set['path_to_lltdir'],year,month)))

    for year,months in dates.items():
        pathOut = os.path.join(pathOut0, year)
        if not os.path.exists(pathOut):
            os.mkdir(pathOut)
        for month,days in months.items():
            for day in days:
                pathIn  = os.path.join(llt_set['path_to_lltdir'],year,month,day)

                fileOut = os.path.join(pathOut, 'vertices_%s%s%s.csv' % (year,month,day))
                if os.path.exists(fileOut):
                    continue

                PDUlist = sorted(glob.glob(os.path.join(pathIn,FS['PDU_name_format'])))
                PDUtimes = {P2E.dateUTC(os.path.basename(PDU),FS,product_stage='PDU'):PDU for PDU in PDUlist}

                verticesIDs = ['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01']
                vertices = pd.DataFrame(index=PDUtimes.keys(),columns=verticesIDs)
                vertices.index.name = 'timeStampUTC'

                vertexLabelDef = {'0':0,'1':-1}

                for t,PDU in PDUtimes.items():
                    if (llt_set['Sensor'] == 'OLCI') and (llt_set['Processor'] == 'IPF'):
                        try:
                            tie = xr.open_dataset(os.path.join(PDU,'tie_geo_coordinates.nc'))
                        except:
                            print('Problem reading %s' % os.path.basename(PDU))
                            vertices.drop(index=t)
                            P2E.append2listlog(pathOut0, 'errorLog', PDU)
                            continue
                        coord = {}
                        coord['lat'] = tie['latitude' ][:].values
                        coord['lon'] = tie['longitude'][:].values
                    else:
                        raise IOError('Not supported for sensor %s and processor %s' % (llt_set['Sensor'],llt_set['Processor']))
                    for vertex in verticesIDs:
                        vertex_coord = vertex[:3]
                        vertex_x = vertexLabelDef[vertex[3]]
                        vertex_y = vertexLabelDef[vertex[4]]
                        vertices.loc[t,vertex] = coord[vertex_coord][vertex_x,vertex_y]
                vertices.to_csv(fileOut)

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

def llt2PDU(lat,lon,time_start,time_end,path_to_vertices):

    time_start = pd.to_datetime(time_start)
    time_end   = pd.to_datetime(time_end)

    years = [str(year) for year in range(time_start.year,time_end.year+1)]

    date_start = str(time_start.year) + "%02d" % time_start.month + "%02d" % time_start.day
    date_end   = str(  time_end.year) + "%02d" %   time_end.month + "%02d" %   time_end.day

    PDUs = pd.DataFrame(columns=['lat00','lon00','lat10','lon10','lat11','lon11','lat01','lon01','S','N','W','E','Greenwich/Anti-Greenwich'])

    for y0,year in enumerate(years):
        dates_vertices = glob.glob(os.path.join(path_to_vertices,year,'vertices_*.csv'))
        dates = [int(os.path.basename(file)[9:-4]) for file in dates_vertices]
        dates = sorted([date for date in dates if ((date >= int(date_start)) and (date <= int(date_end)))])
        for date in dates:
            date_vertices = pd.read_csv(os.path.join(path_to_vertices,year,'vertices_%i.csv' % date))
            # filter times only if date is the first or the last, otherwise, all PDUs fall within queried timelapse
            if str(date) in [date_start,date_end]:
                date_vertices['timeStampUTC'] = pd.to_datetime(date_vertices['timeStampUTC'])
                date_vertices = date_vertices.loc[((date_vertices['timeStampUTC']>time_start) & (date_vertices['timeStampUTC']<time_end)),:]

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
            for t,PDUvertices in date_vertices.iterrows():
                verticesCoords = PDUvertices.loc[[col for col in PDUvertices.index if col.startswith('l')]].to_dict()
                isinPDU = queryInsideVertices(lat,lon,verticesCoords)
                if isinPDU:
                    PDUs.loc[t,:] = PDUvertices

    print(lat,len(PDUs))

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

    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB/config/config_extractions.ini'

    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)
    # Manual test
    # time_start = '2013-01-01 14:06:00'
    # time_stop = '2020-12-31 14:36:00'
    # path_to_vertices = '/tcenas/s3optcal/workdata/ocean_colour/mdb/PDUvertices/S3A'
    #
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.max_columns', None)
    #
    # lon = -18.1573
    # lat = 27.5876
    # llt2PDU(lat,lon,time_start,time_stop,path_to_vertices)
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
import math
import glob
import os

import time

pathOut = '/tcenas/home/gossn/latLonTime2SatData_tests'

# Check tie_geo_coordinates vs. geo_coordinates (coverage)


testList = [4]

def edge(ncVar,tie_rows_ss,tie_columns_ss):
    original = np.array(tie[ncVar][:])
    subset   = np.concatenate(  [original[ 0,tie_columns_ss[1:-1]].flatten(),
                                 original[tie_rows_ss, -1].flatten(),
                                 np.flipud(original[-1,tie_columns_ss[1:-1]].flatten()),
                                 np.flipud(original[tie_rows_ss,0].flatten()),
                                 original[0,tie_columns_ss[1]].flatten()])
    return subset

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

def latlon2sphereR1(lat, lon):
    x = np.cos(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    y = np.sin(lon * np.pi / 180) * np.cos(lat * np.pi / 180)
    z = np.sin(lat * np.pi / 180)
    return x,y,z

######## TEST 1
if 1 in testList:
    path = '/DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/2017/01/01'
    print('Do TIE points span the same overall lat/lon range as the FULL grid?')
    print('TIE vs. FULL geometries: TIEvsFULL_geometries.png')

    print('Repeat this for SatData at the beginning, middle and eng of a given (day) orbit')

    SatDatas = {}
    SatDatas['beginning'] = 'S3A_OL_2_WFR____20170101T031226_20170101T031424_20210711T190956_0118_012_346______MAR_R_NT_003.SEN3'
    SatDatas['middle'   ] = 'S3A_OL_2_WFR____20170101T032824_20170101T033024_20210711T192401_0119_012_346______MAR_R_NT_003.SEN3'
    SatDatas['end'      ] = 'S3A_OL_2_WFR____20170101T035424_20170101T035626_20210711T185613_0122_012_346______MAR_R_NT_003.SEN3'


    for d0,SatData in SatDatas.items():
        print(d0)
        tie  = xr.open_dataset(os.path.join(path,SatData,'tie_geo_coordinates.nc'))
        full = xr.open_dataset(os.path.join(path,SatData,'geo_coordinates.nc'))

        ###### TIE vs. non TIE geometries
        tie_lat = np.array(tie['latitude'][:]).flatten()
        tie_lon = np.array(tie['longitude'][:]).flatten()

        full_lat = np.array(full['latitude' ][[0,-1],[0,-1]]).flatten()
        full_lon = np.array(full['longitude'][[0,-1],[0,-1]]).flatten()

        fig = plt.figure(figsize=(10, 6), dpi=300)
        plt.scatter( tie_lon, tie_lat,3,'g',label='Tie grid')
        plt.scatter(full_lon,full_lat,1,'r',label='Full grid extremes')
        plt.xlabel('Longitude',fontsize=12)
        plt.ylabel('Latitude',fontsize=12)
        plt.legend(fontsize=12)
        plt.title(SatData[:50])
        plt.savefig(os.path.join(pathOut, 'TIEvsFULL_geometries_%s.png' % d0), dpi=fig.dpi, bbox_inches='tight')
        plt.close('all')

        print('Are min/max lat/lon coincident?')

        print('The maximum LAT is: TIE: %.4f, FULL: %.4f' % (np.max(tie_lat),np.max(full_lat)))
        print('The minimum LAT is: TIE: %.4f, FULL: %.4f' % (np.min(tie_lat),np.min(full_lat)))

        print('The maximum LON is: TIE: %.4f, FULL: %.4f' % (np.max(tie_lon),np.max(full_lon)))
        print('The minimum LON is: TIE: %.4f, FULL: %.4f' % (np.min(tie_lon),np.min(full_lon)))


######## TEST 2
if 2 in testList:
    path = '/DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/2017/01/01'
    cMap = cm.get_cmap('viridis', 50)

    SatDatas = sorted(glob.glob(path + '/*.SEN3'))
    orbits = sorted(list(set([SatData.split(os.path.sep)[-1].split('_')[-10] for SatData in SatDatas])))
    for orbit in orbits:
        fig = plt.figure(figsize=(10, 6), dpi=300)
        color = -1
        for SatData in SatDatas:
            SatDataFile = SatData.split(os.path.sep)[-1]
            SatDataOrbit = SatDataFile.split('_')[-10]
            if orbit != SatDataOrbit:
                continue
            color += 1
            print(orbit,SatDataFile)
            time = int(SatDataFile[25:31])
            tie  = xr.open_dataset(os.path.join(path,SatData,'tie_geo_coordinates.nc'))
            tie_rows_ss    = np.round(np.linspace(int(   tie.tie_rows[:][0]),int(   tie.tie_rows[:][-1]),15)).astype(int)
            tie_columns_ss = np.round(np.linspace(int(tie.tie_columns[:][0]),int(tie.tie_columns[:][-1]),15)).astype(int)
            tie_lat = edge('latitude' ,tie_rows_ss,tie_columns_ss)
            tie_lon = edge('longitude',tie_rows_ss,tie_columns_ss)

            plt.plot(tie_lon,tie_lat,'.',color=cMap(color))
        plt.title(orbit)
        plt.savefig(os.path.join(pathOut, 'SatDatasEdges_orbit%s.png' % orbit), dpi=fig.dpi, bbox_inches='tight')
        plt.close('all')

######## TEST 3
if 3 in testList:
    path = '/DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/2017/01/01'
    cMap = cm.get_cmap('viridis', 300)

    SatDatas = sorted(glob.glob(path + '/*.SEN3'))
    fig = plt.figure(figsize=(10, 6), dpi=300)
    ax = fig.add_subplot(projection='3d')
    color = -1
    for SatData in SatDatas:
        SatDataFile = SatData.split(os.path.sep)[-1]
        print(SatDataFile)

        color += 1
        time = int(SatDataFile[25:31])
        tie  = xr.open_dataset(os.path.join(path,SatData,'tie_geo_coordinates.nc'))
        tie_rows_ss    = np.round(np.linspace(int(   tie.tie_rows[:][0]),int(   tie.tie_rows[:][-1]),15)).astype(int)
        tie_columns_ss = np.round(np.linspace(int(tie.tie_columns[:][0]),int(tie.tie_columns[:][-1]),15)).astype(int)
        tie_lat = edge('latitude' ,tie_rows_ss,tie_columns_ss)
        tie_lon = edge('longitude',tie_rows_ss,tie_columns_ss)

        tie_x,tie_y,tie_z = latlon2sphereR1(tie_lon,tie_lat)

        ax.scatter(tie_x,tie_y,tie_z,c=np.tile(np.array(cMap(color)),(len(tie_x),1)))
    ax.set_xlim(-1,1)
    ax.set_ylim(-1,1)
    ax.set_zlim(-1,1)
    ax.view_init(60, 0)
    plt.savefig(os.path.join(pathOut, 'SatDatasEdges_3d.png'), dpi=fig.dpi, bbox_inches='tight')
    plt.close('all')

#### TEST 4: test the approach!
if 4 in testList:
    margin = 1
    margin2 = 0.0001
    path = '/DSNNAS/Repro/processing/olci/level2x_bc003/data/S3A/level2x/OL_2_WFR/safe/2017/01/01'
    SatDatas = {}
    SatDatas['beginning'] = 'S3A_OL_2_WFR____20170101T031226_20170101T031424_20210711T190956_0118_012_346______MAR_R_NT_003.SEN3'
    SatDatas['middle'   ] = 'S3A_OL_2_WFR____20170101T032824_20170101T033024_20210711T192401_0119_012_346______MAR_R_NT_003.SEN3'
    SatDatas['end'      ] = 'S3A_OL_2_WFR____20170101T035424_20170101T035626_20210711T185613_0122_012_346______MAR_R_NT_003.SEN3'
    tic = time.time()
    for SatDataFile in SatDatas.values():
        tie = xr.open_dataset(os.path.join(path, SatDataFile,'tie_geo_coordinates.nc'))
        lon_tie = tie['longitude'][:].values
        lat_tie = tie['latitude' ][:].values

        North = np.max(lat_tie.flatten())
        South = np.min(lat_tie.flatten())
        East = np.max(lon_tie.flatten())
        West = np.min(lon_tie.flatten())

        vertices = {}

        vertices['IDs'] = ['00','01','11','10']
        vertices['Combs'] = [('00','01'),('01','11'),('11','10'),('10','00')]

        vertices['lat00'] = lat_tie[ 0, 0]
        vertices['lat01'] = lat_tie[ 0,-1]
        vertices['lat11'] = lat_tie[-1,-1]
        vertices['lat10'] = lat_tie[-1, 0]

        vertices['lon00'] = lon_tie[ 0, 0]
        vertices['lon01'] = lon_tie[ 0,-1]
        vertices['lon11'] = lon_tie[-1,-1]
        vertices['lon10'] = lon_tie[-1, 0]

        for vertex in vertices['IDs']:
            vertices['r%s' % vertex] = np.array(latlon2sphereR1(vertices['lat%s' % vertex],vertices['lon%s' % vertex]))

        latMesh = np.linspace(South - margin, North + margin, 100)
        lonMesh = np.linspace(West  - margin, East  + margin, 100)
        latv, lonv = np.meshgrid(latMesh, lonMesh)
        latv = latv.flatten(); lonv = lonv.flatten()

        N = len(latv)
        inSatData = np.zeros((N,))

        qs = np.array(latlon2sphereR1(latv,lonv)) # query point

        # test whether it belongs or not to the SatData

        for i in range(N):
            if (latv[i] > North) or (latv[i] < South) or (lonv[i] > East) or (lonv[i] < West):
                inSatData[i] = 0
                continue
            q = np.array([qs[0, i], qs[1, i], qs[2, i]])

            # see diagram
            x0 = np.cross(vertices['r00'],vertices['r01'])
            x1 = np.cross(vertices['r10'],vertices['r11'])
            y0 = np.cross(vertices['r00'],vertices['r10'])
            y1 = np.cross(vertices['r01'],vertices['r11'])


            Lx = np.cross(x0,x1)
            Ly = np.cross(y0,y1)

            xq = np.cross(Lx,q)
            yq = np.cross(Ly,q)

            angxq0 = angle(xq,x0,acute=True)
            angxq1 = angle(xq,x1,acute=True)
            angx01 = angle(x0,x1,acute=True)

            angyq0 = angle(yq,y0,acute=True)
            angyq1 = angle(yq,y1,acute=True)
            angy01 = angle(y0,y1,acute=True)

            if   (angxq0 > angx01+margin2) or (angxq1 > angx01+margin2) or (angyq0 > angy01+margin2) or (angyq1 > angy01+margin2):
                inSatData[i] = 1
            else:
                inSatData[i] = 2
        fig = plt.figure(figsize=(10, 6), dpi=300)

        plt.scatter(lon_tie.flatten(),lat_tie.flatten(),s=0.5,c='b',label='tie grid')

        plt.scatter(lonv[inSatData == 0],latv[inSatData == 0],s=4,c='r',label='out of lat-lon box')
        plt.scatter(lonv[inSatData == 1],latv[inSatData == 1],s=4,c='m',label='in lat-lon box but out of SatData')
        plt.scatter(lonv[inSatData == 2],latv[inSatData == 2],s=4,c='g',label='in SatData')
        plt.legend(fontsize=12)
        plt.title(SatDataFile)
        plt.savefig(os.path.join(pathOut, 'TEST%s.png' % SatDataFile), dpi=fig.dpi, bbox_inches='tight')
    toc = time.time()
    print(toc-tic)
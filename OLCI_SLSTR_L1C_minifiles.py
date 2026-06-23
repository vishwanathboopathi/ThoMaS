import xarray as xr
import subprocess
import os
from SatData2minifiles import locatePixel
import workflow_common as wfc
import numpy as np
import pandas as pd
import glob

# Tu archivo original y salida
# path0 = '/tcenas/s3optcal/workdata/ocean_colour/l1c_synergy/RdlP_3.2.1'

def create_L1C_minifile(insitu_station, insitu_time, satellite_time, input_file, path_output, latStation, lonStation, winSize):

    # If equivalent file exists, check if time difference to in situ is lower, if yes, rename minifile to match the closest-in-time in situ station
    no_insitu_time = '_'.join(['*'] + insitu_station.split('_')[1:])
    path_output0 = os.path.join(path_output, '%s_*%s_%ix%i.nc' % (os.path.basename(input_file)[:-3], no_insitu_time, winSize, winSize))
    minifiles0 = glob.glob(path_output0)

    if len(minifiles0) == 1:
        minifile0 = minifiles0[0]
        insitu0_time = pd.Timestamp(os.path.basename(minifiles0[0]).split('_')[-4])
        insitu_time
        satellite_time
        delta0 = np.abs((insitu0_time.to_datetime64() - satellite_time.to_datetime64())/10**9)
        deltaNew = np.abs((insitu_time.to_datetime64() - satellite_time.to_datetime64())/10**9)

        if deltaNew == delta0:
            print('minifile already exists, skipping')
            return True
        elif deltaNew > delta0:
            print('minifile already exists, referred to an insitu station which is closer in time... skipping')
            return True
        else:
            print('minifile already exists, updating in situ station suffix ...')
            old_name = minifile0
            new_name = os.path.join(path_output, '%s_%s_%ix%i.nc' % (os.path.basename(input_file)[:-3], insitu_station, winSize, winSize))
            os.rename(old_name,new_name)
            return True

    elif len(minifiles0) > 1:
        raise ValueError('Only one minifile expected following regex expression "%s", got multiple: "%s": ' % (path_output0, '", "'.join(minifiles0)))

    latLon = xr.open_dataset(input_file, engine='netcdf4', group='/Solar/Coordinates')
    lat = latLon.Latitude.values
    lon = latLon.Longitude.values

    R,C = lat.shape

    centroid = locatePixel(lat, lon, latStation, lonStation)

    print('Centroid pixel located at m_row=%i, m_col=%i' % (centroid[0][0],centroid[0][1]))

    row_ctrd,col_ctrd = centroid[0]

    if (row_ctrd + winSize//2 >= R) or (row_ctrd - winSize//2 < 0) or (col_ctrd + winSize//2 >= R) or (col_ctrd - winSize//2 < 0):
        print('ROI falls partially out, skipping')
        return False

    row_range = np.array([row_ctrd - winSize//2, row_ctrd + winSize//2])
    col_range = np.array([col_ctrd - winSize//2, col_ctrd + winSize//2])
    output_file = os.path.join(path_output, '%s_%s_%ix%i.nc' % (os.path.basename(input_file)[:-3], insitu_station, winSize, winSize))

    if os.path.exists(output_file):
        print('File already exists, skipping ...')
        return True

    # Recortar por índices en dimensiones m_row y m_col
    # Formato: -d dimension,min,max (índices base 0 en NCO con -F? Ver nota abajo)
    cmd = ['ncks', '-d', 'm_row,%i,%i' % (row_range[0],row_range[1]),
                   '-d', 'm_col,%i,%i' % (col_range[0],col_range[1]),
                   '-d', 's_row,0',
                   '-d', 's_col,0', input_file, output_file]

    # Ejecutar
    print('Creating file: %s ' % os.path.basename(output_file))
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode == 0:
        print('File created: %s ' % os.path.basename(output_file))
        return True
    else:
        print('File not properly sliced!')
        return False

def create_L1C_minifiles(path0, path_SatData, pathOut_csv, setInfo, delete_not_closest=False):

    FS = wfc.fileStruct(setInfo,{})

    SatDataSetID = wfc.setInfo2setID(setInfo)

    path_SatDataList = os.path.join(path0,'SatDataLists','SatDataList_%s_latLonTimeRanges.csv' % SatDataSetID)
    path_minifiles = os.path.join(path0,'minifiles')
    if not os.path.exists(path_minifiles):
        os.mkdir(path_minifiles)

    SatData_list = pd.read_csv(path_SatDataList)
    SatData_list = SatData_list.fillna('')

    SatData_list['SatTime'] = SatData_list[SatDataSetID].apply(lambda x: pd.to_datetime(wfc.dateUTC(x, FS, product_stage='SatData',outputType='string')) if x !='' else np.nan)
    SatData_list['insitu_time'] = SatData_list['station_IDs'].apply(lambda x: pd.to_datetime(x.split('_')[0], format='%Y-%m-%dT%H:%M:%S'))
    SatData_list['time_difference_seconds'] = (SatData_list['SatTime'].astype('int64') - SatData_list['insitu_time'].astype('int64'))/10**9


    SatData_list = SatData_list.rename(columns={SatDataSetID:'matching_PDU'})

    # Set Valid when minifile can be produced
    SatData_list['Valid'] = False
    for s0,station in SatData_list.iterrows():
        matching_PDU = station['matching_PDU']
        if matching_PDU != '':
            insitu_station = station['station_IDs']
            latStation = station['Lat']
            lonStation = station['Lon']
            insitu_time = station['insitu_time']
            SatTime = station['SatTime']
            input_file = os.path.join(path_SatData,matching_PDU)
            path_output = path_minifiles

            # SatData_list.loc[s0, 'Valid'] = True
            SatData_list.loc[s0,'Valid'] = create_L1C_minifile(insitu_station, insitu_time, SatTime, input_file, path_output, latStation, lonStation, winSize)

    # For each group, mark rows that are NOT the minimum
    SatData_list['time_difference_seconds'] = SatData_list.apply(lambda x: x['time_difference_seconds'] if x['Valid'] else 10**9, axis=1)

    SatData_list['closest_in_time'] = False
    SatData_list.loc[SatData_list.groupby('matching_PDU')['time_difference_seconds'].idxmin(),'closest_in_time'] = True
    SatData_list.loc[SatData_list['matching_PDU'] == '','closest_in_time'] = False




    # Replace values in specific column with '' for non-minimum rows
    # SatData_list.loc[~SatData_list['closest_in_time'], 'S3A_VIMEN_OLCI-SLSTR_L1_SYN-SWIR_SYN-SWIR_FR_RDP'] = ''



    SatData_list.to_csv(pathOut_csv)

    # Eliminate not closest in time
    if delete_not_closest:
        for s0, station in SatData_list.iterrows():
            if not station['closest_in_time']:
                file0 = glob.glob(path_minifiles + '/%s_%s*' % (station['matching_PDU'][:-3],station['station_IDs']))
                if len(file0) == 1:
                    os.remove(file0[0])

winSize = 3
path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/RdP_SWIR_L1C'
path_SatData = '/tcenas/s3optcal/workdata/ocean_colour/l1c_synergy/RdlP_3.2.1'

setInfo = {}
setInfo['Platform'] = 'S3A'
setInfo['CollectionHash'] = 'VIMEN'
setInfo['Sensor'] = 'OLCI-SLSTR'
setInfo['Level'] = 'L1'
setInfo['Processor'] = 'SYN-SWIR'
setInfo['Collection'] = 'SYN-SWIR'
setInfo['Resolution'] = 'FR'
setInfo['SetID'] = 'RDP'

pathOut_csv = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/RdP_SWIR_L1C/matching_L1C.csv'

create_L1C_minifiles(path0, path_SatData, pathOut_csv, setInfo, delete_not_closest=False)
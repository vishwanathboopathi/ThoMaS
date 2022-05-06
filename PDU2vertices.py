#!/usr/bin/env python
# coding: utf-8
#%%
import os
import pandas as pd
import xarray as xr
import glob
import PDU2EDB_common as P2E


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


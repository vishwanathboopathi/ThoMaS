#!/usr/bin/env python
# coding: utf-8
#%%
import os
import pandas as pd
import xarray as xr
import glob
import PDU2EDB_common as P2E
import argparse

'''
Creation of databases of PDU vertices

This script will only work in EUMETSAT's offline infrastructure.

author: Juan Ignacio Gossn (EUMETSAT)
'''

############# AUXILIARY FUNCTIONS #############

def PDUvertices_date(FS,llt_set,date=None):
    '''
    Purpose: Generate database of vertices (containing lat and lon of each of the four corners of the PDUs
    An example of vertices file is stored at ./examples.
    Each vertices file contains all the lats and lons of each of the four vertices (named 00, 01, 10, 11) of all the
    PDUs of the DB corresponding to a certain date
    :param FS: a dictionary, obtained from parsing the corresponding config_file stored at ./PDU_minifile_config
    :param llt_set: a dictionary, containing the paths to data bases of PDUs and vertices.
    :param date: optional, a string, the query date (yyyymmdd). If none, all the PDUs in the PDU DB will be read and the vertices will be extracted.
    :return: nothing

    A database of vertices is created, following the tree structure:
    .../Platform/Resolution/yyyy
    '''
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
        years = sorted(os.listdir(os.path.join(llt_set['path_to_DB'])))
        for year in years:
            dates[year] = {}
            months = sorted(os.listdir(os.path.join(llt_set['path_to_DB'],year)))
            for month in months:
                dates[year][month] = sorted(os.listdir(os.path.join(llt_set['path_to_DB'],year,month)))

    for year,months in dates.items():
        pathOut = os.path.join(pathOut0, year)
        if not os.path.exists(pathOut):
            os.mkdir(pathOut)
        for month,days in months.items():
            for day in days:
                pathIn  = os.path.join(llt_set['path_to_DB'],year,month,day)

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

def PDUvertices_update(options):
    '''
    Purpose: Create the PDUvertices database for all the sets of PDUs specified in ./latlontime_config.csv
    :param options: a dictionary, created by parsing a config_file, as the config_file.ini at ./examples
    :return: Nothing

    The vertices database will be created, according to what is specified in ./latlontime_config.csv.
    '''
    collections = pd.read_csv(os.path.join(options['path_CODE_HOME'], 'collections_DSNNAS.csv'), header=0,
                           dtype=str).fillna('NA')
    for s0, llt_set in collections.iterrows():
        FS = P2E.fileStruct(llt_set, options)
        PDUvertices_date(FS, llt_set, date=None)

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
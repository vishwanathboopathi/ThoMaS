import numpy as np
import argparse
import math
import pandas as pd
import glob
import os
import PDU2EDB_common as P2E
from datetime import datetime
import eumdac
import shutil
from pathlib import Path
import zipfile

'''
author: Juan Ignacio Gossn (EUMETSAT)
'''
def readOCDBsubmission(path_insitu):
    insitu_metadata = {}
    with open(path_insitu) as file:
        insitu_lines = file.readlines()
        insitu_lines = [line.replace('\n','') for line in insitu_lines]
    header  = True
    line    = 0
    comment = ''
    while header:
        lineContent = insitu_lines[line]
        if lineContent == '/begin_header':
            pass
        elif lineContent.startswith('/fields'):
            try:
                fields = lineContent.split('=')[1].split(',')
            except:
                raise ValueError('Check the line "/fields" in the header of the insitu file: %s' % path_insitu)
        elif lineContent.startswith('/units'):
            try:
                units = lineContent.split('=')[1].split(',')
            except:
                raise ValueError('Check the line "/units" in the header of the insitu file: %s.'
                                 '/units should come after /fields' % path_insitu)
        elif lineContent == '/end_header':
            header = False
        elif lineContent.startswith('/'):
            lineContent = lineContent[1:]
            try:
                assert(len(lineContent.split('='))==2)
                key, value = lineContent.split('=')
                key = key.replace(' ',''); value = value.replace(' ','')
                insitu_metadata[key] = value
            except:
                raise ValueError('Check the line "/%s" in the header of the insitu file: %s' % (lineContent,path_insitu))
        elif lineContent.startswith('!'):
            if not((lineContent == '!') or ('COMMENTS' in lineContent)):
                comment += lineContent.replace('!','')
        line += 1
    try:
        insitu_metadata['fields'] = dict(zip(fields, units))
    except:
        raise ValueError('Check header inputs: /fields, /units. Both must exist and have the same length!')
    try:
        insitu_metadata['comment'] = comment
    except:
        pass

    insitu_data = pd.read_csv(path_insitu,names=insitu_metadata['fields'].keys(),skiprows=line)
    return insitu_metadata, insitu_data

def insitu2latLonTime_batch(options):
    path_sets   = options['satellite_sets']
    path_insitu = options['path_insitu']

    insitu_metadata, insitu_data = readOCDBsubmission(path_insitu)
    print('Done')


if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
       # Config file must contain
       [global]
       path_CODE_HOME: path to EDB workflow code

       [sets]
       setsCSV: /full/path/to/CSVfile containing specifications on the sets of interest
       (Site ID,Lat,Lon,Platform,Sensor,Level,Processor,Processor_version/AC,Collection,Resolution,path_to_PDU,path_to_minifiles,path_to_EDB,path_to_timeRanges)

       NB: could contain other additional fields, but not mandatory at this stage
       '''

    parser = argparse.ArgumentParser(description="Obtain a list of PDU according to specifications.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_extractions.ini'

    options = P2E.config2options(config_file.config_file)

    insitu2latLonTime_batch(options)
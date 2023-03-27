import argparse
import os

import workflow_common as wfc
import buildSatelliteDatasets
import insitu2latLonTime as I2L
import latLonTime2SatData as L2S
import SatData2minifiles as S2M
import minifiles2EDB as M2E
import IE2MDB as IE2M

'''
Main script to execute ThoMaS workflow.

author: Juan Ignacio Gossn (EUMETSAT)

This script must be executed with a configuration file as input:

python ./main.py -cf /full/path/to/config_file.ini
'''

parser = argparse.ArgumentParser(description="Main file to run ThoMaS workflow")
parser.add_argument('-cf', '--config_file',
                    action='store',
                    dest='config_file',
                    metavar='CONFIG_FILE',
                    help='full path to config file')

# Read options from config_file.ini
config_file = parser.parse_args()

# Manually test the workflow:
# config_file.config_file = '/full/path/to/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_newMDB/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Venise/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/TestTriOS/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/TestNoInsitu/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Galata_Platform/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/examples/readme_case7/config_file.ini'
# config_file.config_file = '/tcenas/home/gossn/MOBY/config_file.ini'

# Read config_file.ini
options = wfc.config2options(config_file.config_file)

# If not specified in config_file.ini set path_to_CODE_HOME
options = wfc.set_path_CODE_HOME(options)

# Check workflow options
workflow_full = ['insitu','SatData','minifiles', 'EDB', 'MDB']
wfc.checkrequiredFields(options, requiredFields=['path_CODE_HOME', 'path_output', 'workflow'],
                        message='%s should be defined in config_file.ini!')
workflow = wfc.splitS(options['workflow'])
try:
    for task in workflow:
        assert(task in workflow_full)
except:
    raise ValueError('%s is not an valid step in the ThoMaS workflow: %s' % (task, ', '.join(workflow_full)))

# If not existent, create satellite_datasets.csv, containing all the sets of interest.
buildSatelliteDatasets.buildSatelliteDatasets(options)

# Run through all steps specified in workflow in config_file.ini
if 'insitu' in workflow:
    I2L.insitu_data2OCDBfile(options)
    print('\nStep insitu\nCreating IDB (in situ database) netcdf file and calculating timeRanges and satellite datasets '
          'from input SeaBASS/OCDB file (in situ)')
    I2L.insitu2latLonTimeRanges_IDB(options)
if 'SatData' in workflow:
    print('\nStep SatData\nDownloading and/or creating lists of satellite data')
    L2S.latLonTime2SatData_batch(options)
if 'minifiles' in workflow:
    print('\nStep minifiles\nExtracting minifiles from satellite data')
    S2M.SatData2minifiles_batch(options)
if 'EDB' in workflow:
    print('\nStep EDB\nCreating EDB (extraction data base)')
    M2E.minifiles2EDB_main(options)
if 'MDB' in workflow:
    print('\nStep MDB\nCreating MDB (matchup data base) by merging IDB (insitu) and EDB (extraction) data bases')
    IE2M.MDB_batch(options)
    print('\nCreating MDB (matchup data base) plots')
    IE2M.MDB_plot_batch(options)
print('\nCode ran successfully!')

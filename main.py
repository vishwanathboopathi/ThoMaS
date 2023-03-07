import argparse

import workflow_common as wfc
import buildSatelliteDatasets
import insitu2latLonTime as I2L
import latLonTime2SatData as L2S
import SatData2minifile as S2M
import minifile2EDB as M2E
import IE2MDB as IE2M

'''
Main script to execute ThoMaS workflow.

author: Juan Ignacio Gossn (EUMETSAT)

This script must be executed with a configuration file as input:

python ./main.py -cf /full/path/to/config_file.ini

Please read README.md for sample config_file.ini file

ThoMaS workflow:

1) Apply transformations to in situ data to make it comparable to satellite and store it into standard netCDF4 file (In situ database, IDB):"
    "1.a) standardisation of names and units of variables, "
    "1.b) convolution and band-shifting of spectral data, "
    "1.c) download relevant ancillary information (from ECMWF), "
    "1.d) BRDF correction of Remote-sensing reflectance (if not already applied),"

"2) Download the matching satellite products (from EUMETSAT's Data Store, only supported for S3/OLCI) 
- these can alternatively be stored in your local system."

"3) Select satellite products falling within the queried time windows and containing the queried lat/lon and 
extract 'minifiles'(sliced in horizontal dimensions, centred at the desired locations)"

"4) Apply transformations to satellite data to make it comparable to in situ and store into standard netCDF4 file (Extraction Data Base, EDB):"

    "4.a) standardisation of names and units of variables, "
    "4.b) BRDF correction of Remote-sensing reflectance (if not already applied), and"
    "4.c) computation statistics of macropixels under various extraction protocols."

"5) calculate the statistics of the insitu-satellite comparison. This tool can currently provide satellite extractions
 and insitu-satellite matchups for S3/OLCI, MODIS and VIIRS standard products. 
 Downloading capabilities are only available for S3/OLCI. For MODIS and VIIRS, the user should have an image repository in their local system.
'''

parser = argparse.ArgumentParser(description="Main file to run ThoMaS workflow")
parser.add_argument('-cf', '--config_file',
                    action='store',
                    dest='config_file',
                    metavar='CONFIG_FILE',
                    help='full path to config file')

config_file = parser.parse_args()

# Manual test
# config_file.config_file = '/full/path/to/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_newMDB/config_file.ini'
# config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET/config_file.ini'

options = wfc.config2options(config_file.config_file)

workflow_full = ['insitu','SatData','minifiles', 'EDB', 'MDB']

for config_input in ['path_CODE_HOME', 'workflow']:
    if config_input not in options:
        raise ValueError('%s should be defined in config_file.ini!' % config_input)

workflow = options['workflow']
try:
    workflow = wfc.splitS(options['workflow'])
    assert(len(workflow) > 0)
except:
    raise ValueError('Workflow parameter in config file is empty! '
            'It should contain at least one of the following elements: %s' % ', '.join(workflow_full))

try:
    for task in workflow:
        assert(task in workflow_full)
except:
    raise ValueError('%s is not an acceptable step in the EDB workflow: %s' % (task, ', '.join(workflow_full)))

# If not existent, create satellite_datasets.csv, containing all the sets of interest.
buildSatelliteDatasets.buildSatelliteDatasets(options)

if 'insitu' in workflow:
    I2L.insitu_data2OCDBfile(options)
    print('\nCreating IDB (in situ database) netcdf file and calculating timeRanges and satellite datasets '
          'from input SeaBASS/OCDB file (in situ)')
    I2L.insitu2latLonTimeRanges_IDB(options)
if 'SatData' in workflow:
    print('\nDownloading and creating lists of satellite data')
    L2S.latLonTime2SatData_batch(options)
if 'minifiles' in workflow:
    print('\nExtracting minifiles from satellite data')
    S2M.SatData2minifile_batch(options)
if 'EDB' in workflow:
    print('\nCreating EDB (extraction data base)')
    M2E.minifile2EDB_main(options)
if 'MDB' in workflow:
    print('\nCreating MDB (matchup data base) by merging IDB (insitu) and EDB (extraction) data bases')
    IE2M.MDB_batch(options)
    print('\nCreating MDB (matchup data base) plots')
    IE2M.MDB_plot_batch(options)
print('\nCode ran successfully!')
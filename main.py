import argparse
import workflow_common as wfc

import buildSatelliteDatasets
import insitu2latLonTime as I2L
import latLonTime2SatData as L2S
import SatData2minifile as S2M
import minifile2EDB as M2E
import MDB

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    # Config file must contain
    [global]
    path_CODE_HOME: path to EDB workflow code

    [satellite]
    satellite_datasets: /full/path/to/satellite_datasets.csv containing specifications on the sets of interest
    (Site ID,Lat,Lon,Platform,Sensor,Level,Processor,Collection,Resolution,path_to_SatData,path_to_minifiles,path_to_EDB,path_to_timeRanges)

    [workflow]
    workflow: (e.g. SatDataLists, minifiles, EDB, plot)

    Optional:

    [minifiles]
    path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    [EDB]
    EDB_protocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_protocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_winSizes:     a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)


    '''

    parser = argparse.ArgumentParser(description="Main file to run the EDB workflow: Perform minifile extractions, perform statistics, etc.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_file.ini'
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestTriOS/config_file.ini'
    config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET/config_file.ini'

    ####################################################################################################################

    options = wfc.config2options(config_file.config_file)

    workflow_full = ['insitu','SatData','minifiles', 'EDB', 'MDB']

    for config_input in ['path_CODE_HOME', 'workflow']:
        if config_input not in options:
            raise IOError('%s should be defined!' % config_input)

    workflow = options['workflow']
    try:
        workflow = wfc.splitS(options['workflow'])
        assert(len(workflow) > 0)
    except:
        raise IOError('Workflow parameter in config file is empty! '
                'It should contain at least one of the following elements: %s' % ', '.join(workflow_full))

    try:
        for task in workflow:
            assert(task in workflow_full)
    except:
        raise IOError('%s is not an acceptable step in the EDB workflow: %s' % (task, ', '.join(workflow_full)))

    buildSatelliteDatasets.buildSatelliteDatasets(options)

    if 'insitu' in workflow:
        print('\nGenerating IDB (in situ database) netcdf file and calculating timeRanges and satellite datasets '
              'from input SeaBASS file (in situ)')
        I2L.insitu2latLonTimeRanges_IDB(options)
    if 'SatData' in workflow:
        print('\nDownloading and creating lists of satellite data')
        L2S.latLonTime2SatData_batch(options)
    if 'minifiles' in workflow:
        print('\nCreating minifiles')
        S2M.SatData2minifile_batch(options)
    if 'EDB' in workflow:
        print('\nCreating EDBs')
        M2E.minifile2EDB_main(options)
    if 'MDB' in workflow:
        print('\nCreating MDBs')
        MDB.MDB_batch(options)
        print('\nCreating MDB plots')
        MDB.MDB_plot_batch(options)
    print('\nCode ran successfully!')

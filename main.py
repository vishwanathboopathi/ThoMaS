import argparse
import PDU2EDB_common as P2E
import insitu2latLonTime as I2L
import latLonTime2PDU as L2P
import PDU2minifile as P2M
import minifile2EDB as M2E
import EDB2plot as E2P


if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    # Config file must contain
    [global]
    path_CODE_HOME: path to EDB workflow code

    [satellite]
    satellite_sets: /full/path/to/CSVfile containing specifications on the sets of interest
    (Site ID,Lat,Lon,Platform,Sensor,Level,Processor,Processor_version/AC,Collection,Resolution,path_to_PDU,path_to_minifiles,path_to_EDB,path_to_timeRanges)

    [workflow]
    workflow: (e.g. PDUlists, minifiles, EDB, plot)

    Optional:

    [minifiles]
    path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    [EDB]
    Eprotocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
    Eprotocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
    winSizes:      a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)


    '''

    parser = argparse.ArgumentParser(description="Main file to run the EDB workflow: Perform minifile extractions, perform statistics, etc.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Delgado_BahiaBlanca_20210629/config_extractions.ini'
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/S3VTOCdemo_Gironde_20220712/config_extractions.ini'
    # config_file.config_file = '/full/path/to/config_extractions.ini'
    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)

    workflow_full = ['insitu', 'PDU','minifiles', 'EDB', 'plots']

    for config_input in ['path_CODE_HOME', 'satellite_sets', 'workflow']:
        if config_input not in options:
            raise IOError('%s should be defined!' % config_input)

    workflow = options['workflow']
    try:
        workflow = P2E.splitS(options['workflow'])
        assert(len(workflow) > 0)
    except:
        raise IOError('Workflow parameter in config file is empty! '
                'It should contain at least one of the following elements: %s' % ', '.join(workflow_full))

    try:
        for task in workflow:
            assert(task in workflow_full)
    except:
        raise IOError('%s is not an acceptable step in the EDB workflow: %s' % (task, ', '.join(workflow_full)))

    if 'insitu' in workflow:
        print('\nCalculating timeRanges and satellite sets from input SeaBASS file (in situ)!')
        I2L.insitu2latLonTime_batch(options)
    if 'PDU' in workflow:
        print('\nDownloading and creating lists of satellite data!')
        L2P.latLonTime2PDU_batch(options)
    if 'minifiles' in workflow:
        print('\nCreating minifiles!')
        P2M.PDU2minifile_batch(options)
    if 'EDB' in workflow:
        print('\nCreating EDBs!')
        M2E.minifile2EDB_main(options)
    if 'plots' in workflow:
        print('\nCreating plots!')
        E2P.EDB2plot_main(options)
    print('\nCode ran successfully!')

import argparse
import PDU2EDB_common as P2E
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

    [sets]
    setsCSV: /full/path/to/CSVfile containing all the required filed for each of the set entries.

    [minifiles]
    path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    [EDB]
    Eprotocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
    Eprotocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
    winSizes:      a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)

    [workflow]
    workflow: minifiles, EDB
    '''

    parser = argparse.ArgumentParser(description="Perform extractions for matchups. Provide statistics.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Antoine_Perth_20211005/config_extractions.ini'
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Bracher_Constanza_20220422/config_extractions.ini'

    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)

    workflow_full = ['PDUlist','minifiles', 'EDB', 'plots']

    if 'workflow' not in options:
        raise IOError('workflow should be defined! '
                      'It should contain at least one of the following elements: %s' % ', '.join(workflow_full))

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
        raise IOError('%s is not within the acceptable EDB workflow elements: %s' % (task, ', '.join(workflow_full)))

    if 'PDUlist' in workflow:
        print('Creating PDUlist!')
        L2P.latLonTime2PDU_batch(options)
    if 'minifiles' in workflow:
        print('Creating minifiles!')
        P2M.PDU2minifile_batch(options)
    if 'EDB' in workflow:
        print('Creating EDB!')
        M2E.minifile2EDB_main(options)
    if 'plots' in workflow:
        print('Creating plots!')
        E2P.EDB2plot_main(options)

import argparse
import workflow_common as wfc
import buildSatelliteDatasets

'''
Main script to execute ThoMaS workflow.

author: Juan Ignacio Gossn (EUMETSAT)

This script must be executed with a configuration file as input:

python ./main.py -cf /full/path/to/config_file.ini
'''


def ThoMaS_main(config_file):
    '''
    ThoMaS main function, execute ThoMaS following what specified in config_file
    '''
    # Read config_file.ini
    options = wfc.config2options(config_file)

    # If not specified in config_file.ini set path_to_CODE_HOME
    options = wfc.set_path_CODE_HOME(options)

    # Check workflow options
    workflow_full = ['insitu', 'SatData', 'minifiles', 'EDB', 'MDB']
    wfc.checkrequiredFields(options, requiredFields=['path_CODE_HOME', 'path_output', 'workflow'],
                            message='%s should be defined in config_file.ini!')
    workflow = wfc.splitS(options['workflow'])
    try:
        for task in workflow:
            assert (task in workflow_full)
    except:
        raise ValueError('%s is not an valid step in the ThoMaS workflow: %s' % (task, ', '.join(workflow_full)))

    # If not existent, create satellite_datasets.csv, containing all the sets of interest.
    buildSatelliteDatasets.buildSatelliteDatasets(options)

    # Run through all steps specified in workflow in config_file.ini
    if 'insitu' in workflow:
        import insitu2latLonTime as I2L
        I2L.insitu_data2OCDBfile(options)
        print(
            '\nStep insitu\nCreating IDB (in situ database) netcdf file and calculating timeRanges and satellite datasets '
            'from input SeaBASS/OCDB file (in situ)')
        I2L.insitu2latLonTimeRanges_IDB(options)
    if 'SatData' in workflow:
        import latLonTime2SatData as L2S
        print('\nStep SatData\nDownloading and/or creating lists of satellite data')
        L2S.latLonTime2SatData_batch(options)
    if 'minifiles' in workflow:
        import SatData2minifiles as S2M
        print('\nStep minifiles\nExtracting minifiles from satellite data')
        S2M.SatData2minifiles_batch(options)
    if 'EDB' in workflow:
        import minifiles2EDB as M2E
        print('\nStep EDB\nCreating EDB (extraction data base)')
        M2E.minifiles2EDB_main(options)
    if 'MDB' in workflow:
        import IE2MDB as IE2M
        print('\nStep MDB\nCreating MDB (matchup data base) by merging IDB (insitu) and EDB (extraction) data bases')
        IE2M.MDB_main(options)
    print('\nThoMaS finished!')

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Main file to run ThoMaS workflow")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    # Read options from config_file.ini
    args = parser.parse_args()

    # Manually test the workflow:
    # args.config_file = '/full/path/to/config_file.ini'
    args.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/HyperCP_outputs/config_file.ini'

    ThoMaS_main(args.config_file)
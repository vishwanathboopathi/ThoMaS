import argparse
import os
import time

import workflow_common as wfc
import buildSatelliteDatasets
from GetAnc_credentials import GetAnc_credentials


'''
Main script to execute ThoMaS workflow.

author: Juan Ignacio Gossn (EUMETSAT)

This script can run with a config file as input:

    python ./main.py -cf /full/path/to/config_file.ini

or otherwise, the ThoMaS GUI will be initialised:

    python ./main.py
'''

def ThoMaS_main(config_file):
    '''
    ThoMaS main function, execute ThoMaS following what specified in config_file
    '''

    wfc.ThoMaS_break_False()

    time.sleep(1)

    # Read config_file.ini
    options0 = wfc.config2options(config_file, import_defaults=True, overwrite_options=True)

    # Check if config is a batch config file
    options_batch = wfc.options2batch(options0)

    for SetID in sorted(options_batch.keys()):

        options = options_batch[SetID]

        wfc.printSpec('\nRunning %s\n' % SetID)
        # Check workflow options
        workflow_full = ['insitu', 'SatData', 'minifiles', 'EDB', 'MDB']
        wfc.checkrequiredFields(options, requiredFields=['path_CODE_HOME', 'path_output', 'workflow'],
                                message='%s should be defined in the configuration settings (GUI: ThoMaS Steps)!')
        workflow = wfc.splitS(options['workflow'])
        try:
            for task in workflow:
                assert (task in workflow_full)
        except:
            raise ValueError('Invalid step(s) defined in ThoMaS workflow, valid steps are: "%s" (separated by COMMA+SPACE), inputted are "%s"' % (', '.join(workflow_full), workflow.split(', ')))

        # Create satellite_datasets.csv, containing all the sets of interest.
        _ = buildSatelliteDatasets.buildSatelliteDatasets(options)

        # Run through all steps specified in workflow in config_file.ini
        if 'insitu' in workflow:
            wfc.printSpec('')
            # Automatically populate the insitu_input if empty and insitu2OCDB= AERONETOC or MOBY
            if not options.get('insitu_input'):
                if options.get('insitu_data2OCDBfile') == 'AERONETOC':
                    if options.get('AERONETOC_station') and (options.get('AERONETOC_station') != 'Choose AERONET-OC station'):
                        options['insitu_input'] = os.path.join(options['path_output'],'%s_OCDB.sb' % options['AERONETOC_station'])
                    else:
                        raise ValueError('If no insitu input file is specified and AERONET-OC option is selected, then an AERONET-OC station should be selected!')
                elif options.get('insitu_data2OCDBfile') == 'WHYPERNET':
                    if options.get('WHYPERNET_station') and (options.get('WHYPERNET_station') != 'Choose WHYPERNET station'):
                        options['insitu_input'] = os.path.join(options['path_output'],'%s_OCDB.sb' % options['WHYPERNET_station'])
                    else:
                        raise ValueError('If no insitu input file is specified and WHYPERNET option is selected, then an WHYPERNET station should be selected!')
                elif options.get('insitu_data2OCDBfile') == 'MOBY':
                    options['insitu_input'] = os.path.join(options['path_output'],'MOBY_OCDB.sb')
                elif options.get('insitu_data2OCDBfile') == 'MOBYref':
                    options['insitu_input'] = os.path.join(options['path_output'], 'MOBYref_OCDB.sb')
                elif options.get('insitu_data2OCDBfile') == 'MARONET':
                    options['insitu_input'] = os.path.join(options['path_output'],'MARONET_OCDB.sb')
                else:
                    raise ValueError('An insitu input file available on disk should be selected')

            import insitu2latLonTime as I2L
            wfc.printSpec('\nStep insitu\nCreating IDB (in situ database) netcdf file and calculating timeRanges and satellite '
                  'datasets from input SeaBASS/OCDB file (in situ)')

            # TEST in situ
            # I2L.insitu2latLonTimeRanges_batch(options)

            try:
                I2L.insitu2latLonTimeRanges_batch(options)
            except Exception as e:
                wfc.printSpec('Error processing step insitu for SetID %s: %s' % (SetID,e))
                wfc.printSpec('Skipping set %s' % SetID)
                continue
        if 'SatData' in workflow:
            import latLonTime2SatData as L2S
            wfc.printSpec('\nStep SatData\nDownloading and/or creating lists of satellite data')
            prod_catalogue = L2S.latLonTime2SatData_batch(options)
        if 'minifiles' in workflow:
            import SatData2minifiles as S2M
            wfc.printSpec('\nStep minifiles\nExtracting minifiles from satellite data')
            if not 'SatData' in workflow:
                prod_catalogue = None
            S2M.SatData2minifiles_batch(options, prod_catalogue)
        if 'EDB' in workflow:
            import minifiles2EDB as M2E
            wfc.printSpec('\nStep EDB\nCreating EDB (extraction data base)')
            M2E.minifiles2EDB_main(options)
        if 'MDB' in workflow:
            import IE2MDB as IE2M
            wfc.printSpec('\nStep MDB\nCreating MDB (matchup data base) by merging IDB (insitu) and EDB (extraction) data bases')
            MDB_outputted_flag = IE2M.MDB_main(options)
            if not MDB_outputted_flag:
                wfc.printSpec('No MDB created!')

        wfc.printSpec('\nRun "%s" finished\n' % SetID)

    # Merge MDBs
    if 'MDB' in workflow:
        wfc.printSpec('')
        import MDB_merge
        MDB_merge.MDB_merge_main(options_batch)

    wfc.printSpec('\nThoMaS finished!')

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Main file to run ThoMaS workflow")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to configuration file')

    # Read options from config_file.ini
    args = parser.parse_args()

    # Manually test the workflow:
    # args.config_file = '/full/path/to/config_file.

    # If config file is given, then run main with given parameters, otherwise open GUI
    if args.config_file:
        ThoMaS_main(args.config_file)
    else:
        GetAnc_credentials.credentialsWindow('EUMETSATdataStore', PyQT_or_Tk='Tk')
        GetAnc_credentials.credentialsWindow('NASA_OBPG', PyQT_or_Tk='Tk')
        import gui
        gui.gui_main()

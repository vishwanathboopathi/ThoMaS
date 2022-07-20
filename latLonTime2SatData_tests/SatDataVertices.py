import workflow_common as wfc
import argparse

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################

    parser = argparse.ArgumentParser(description="Perform extractions for matchups. Provide statistics.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/latLonTime2SatData'
    #
    ####################################################################################################################

    options = wfc.config2options(config_file.config_file)

    EDB2plot_main(options)
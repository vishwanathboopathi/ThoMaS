

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################

    # TODO
    # ECMWF errors:
    # Missing/incomplete configuration file: /tcenas/home/gossn/.cdsapirc
    # Client has not agreed to the required terms and conditions.. To access this resource, you first need to accept the termsof 'Licence to use Copernicus Products' at https://cds.climate.copernicus.eu/cdsapp/#!/terms/licence-to-use-copernicus-products

    '''
    # Config file must contain

    NB: could contain other additional fields, but not mandatory at this stage
    '''

    parser = argparse.ArgumentParser(description="Obtain a list of SatData according to specifications.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_file.ini'
    # config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Delgado_BahiaBlanca_20210629/config_file.ini'

    options = wfc.config2options(config_file.config_file)

    MDB_plot_batch(options)
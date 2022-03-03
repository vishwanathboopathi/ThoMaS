import xarray as xr
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
import math
import glob
import os
import argparse

import time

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
    config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/latlontime2PDU'
    #
    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)

    EDB2plot_main(options)
import matplotlib
from matplotlib import cm
import matplotlib.pyplot as plt
import numpy as np
import colorsys
import os
import pandas as pd
import collections
import matplotlib.dates as mdates
from scipy.stats import kurtosis
from scipy.stats import skew
# from matplotlib_venn import venn3_unweighted
import copy
import xarray as xr
import sys
import argparse
import PDU2EDB_common as P2E

colors = np.array([[178,69,124],
                    [155,178,64],
                    [186,71,88],
                    [71,187,138],
                    [90,56,138],
                    [99,180,97],
                    [109,128,216],
                    [186,87,56],
                    [51,212,209],
                    [202,146,54],
                    [199,114,197],
                    [129,130,55]])/255

filled_markers = ('o', 'v', '^', '<', '>', '8', 's', 'p', '*', 'h', 'H', 'D', 'd', 'P', 'X')

# pathEDB = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB'
#
# EDB = xr.open_dataset(os.path.join(pathEDB,), engine='netcdf4')

def EDBs2groups(EDBs, EDBsMeta, grouping, index):
    groups0 = list(EDBsMeta.groupby(grouping))

    groupsEDB = {}
    for group0 in groups0:
        idx = '_'.join(group0[0])
        groupsEDB[idx] = {}
        for EDBidx, EDBMeta in group0[1].iterrows():
            if type(index) == str:
                groupIndex = EDBMeta[index]
            elif type(index) == list:
                groupIndex = ':'.join(EDBMeta[index].to_list())

            groupsEDB[idx][groupIndex] = EDBs[EDBidx]

    return groupsEDB

def macropixelFlagNames(flag):
    prodName = {'rhow':'Rhow',
                'aot' :'AOT' ,
                'ang' :'ANG',
                'chl':'CHL',
                'tsm':'TSM',
                'sza':'SZA',
                'oza':'OZA',
                'lat':'Lat',
                'lon':'Lon',
                'alt':'Alt'}
    mathCompInverse = {'>': '<', '<': '>'}
    flagNames = []
    flag0    = flag.split(':')
    flagProd = prodName[flag0[0]]
    flagMag  = flag0[1]
    bandSpec = len(flag0) == 4
    if bandSpec:
        flagBand = flag0[2]
    flagComp   = flag0[2 + bandSpec].split('_')[0]
    flagThresh = flag0[2 + bandSpec].split('_')[1]

    sign = mathCompInverse[flagComp]
    if flagMag == 'flag-free-fraction':
        flagThresh = str(100 * float(flagThresh))
        if flagThresh == '100':
            sign = '='
        flagName = 'Valid Pixels%s%s%%' % (sign, flagThresh)
    elif flagMag == 'cv' and flagProd == 'Rhow':
        flagName = 'CV[%s]%s%s%%' % (flagBand, sign, flagThresh)
    elif flagMag == 'median':
        if bandSpec:
            bandStr = '[%s]' % flagBand
        else:
            bandStr = ''
        flagName = '%s%s%s%s' % (flagProd, bandStr, sign, flagThresh)
    else:
        raise IOError('Not supported for this flag: %s' % flag)

    return flagName

def EDBgraphs(options):

    sets = pd.read_csv(options['setsCSV'],header=0, dtype=str).fillna('NA')

    EDBsMeta = pd.DataFrame(columns=list(sets.columns)+['winSize','Eprotocol'])

    miniFile_winSize = int(options['miniFile_winSize'])
    winSizes   = P2E.splitS(options['winSizes'])

    EDBidx = -1
    EDBs = {}

    for _,setInfo in sets.iterrows():
        pathEDBs = setInfo['path_to_EDB']

        Eprotocols = P2E.splitS(options['Eprotocols_%s' % setInfo['Level']])

        for Eprotocol in Eprotocols:
            for winSize in winSizes:
                EDBidx += 1
                EDBsMeta = EDBsMeta.append(pd.Series(), ignore_index = True)
                EDBsMeta.loc[EDBidx,sets.columns] = pd.Series(setInfo)
                EDBsMeta.loc[EDBidx, 'winSize'  ] = winSize
                EDBsMeta.loc[EDBidx, 'Eprotocol'] = Eprotocol
                print(setInfo['Site ID'],setInfo['Platform'],winSize,Eprotocol)

                EDB_ID,_  = P2E.imgSeries(setInfo, None, options, winSize=winSize, product_stage='EDB',Eprotocol=Eprotocol)
                EDBs[EDBidx] = xr.open_dataset(os.path.join(pathEDBs,EDB_ID) + '.nc', engine='netcdf4')

    # BAR PLOTS

    grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Processor_version/AC', 'Collection', 'Resolution', 'winSize', 'Eprotocol']
    index    = 'Site ID'
    groupsEDB = EDBs2groups(EDBs,EDBsMeta,grouping,index)

    groupsDF = {}

    for groupEDBidx,groupEDB in groupsEDB.items():
        print(groupEDBidx)
        DFinit = False
        for EDBidx,EDB in groupEDB.items():
            flagsMacroPixel = EDB['flags_macropixel']
            flagsMacroPixelMeanings  = EDB['flags_macropixel'].flag_meanings
            flagsMacroPixelMeanings1 = [macropixelFlagNames(flag) for flag in flagsMacroPixelMeanings.split(' ')]
            flagsMacroPixelMasks     = EDB['flags_macropixel'].flag_masks
            if not DFinit:
                groupsDF[groupEDBidx] = pd.DataFrame(index = groupEDB.keys(), columns = ['Total Overpasses'] + flagsMacroPixelMeanings.split(' ') + ['Valid Matchups'])
                DFinit = True
            groupsDF[groupEDBidx].loc[EDBidx,'Total Overpasses'] = len(flagsMacroPixel)
            groupsDF[groupEDBidx].loc[EDBidx,'Valid Matchups'] = float(np.sum(flagsMacroPixel[:] == 0))
            for flag in flagsMacroPixelMeanings.split(' '):
                flagged, _ = P2E.flag_data(flagsMacroPixel, [flag])
                groupsDF[groupEDBidx].loc[EDBidx, flag] = np.sum(flagged)
                print(flag,np.sum(flagged))



        fig = plt.figure(figsize=(10, 6), dpi=300)
        dataBarPlot = D[QCmode][sensor]['General'].copy()
        validPDUs   = dataBarPlot['Valid PDUs']
        dataBarPlot.drop(labels=['Valid PDUs'], axis=1, inplace=True)
        dataBarPlot.insert(0, 'Valid PDUs', validPDUs)
        dataBarPlot = dataBarPlot.drop('PDUs', axis=1)
        dataBarPlot.T.plot.barh(color=colors)
        plt.gca().invert_yaxis()
        plt.xlabel('Number of extractions')
        plt.savefig(os.path.join(pathDB, 'Analysis_20211021', 'BarPlot_%s_%s.png' % (QCmode,sensor)),dpi=fig.dpi)
        plt.close('all')



    print('Done')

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
    config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB/config/config_extractions.ini'

    ####################################################################################################################

    options = P2E.config2options(config_file.config_file)

    EDBgraphs(options)
import workflow_common as wfc
import xarray as xr
import argparse
import numpy as np
import pandas as pd
import datetime
import glob
import os
import matplotlib
import matplotlib.pyplot as plt

matplotlib.rc('xtick', labelsize=20)
matplotlib.rc('ytick', labelsize=20)

def MDB_main(IDBfile,EDBfile,MDBfile,options):

    MDB = xr.Dataset()
    MDB.attrs['description'] = 'Matchup Data Base (MDB) file from In situ Data Base (IDB) file %s and Extraction Data Base (EDB) file %s' % (IDBfile,EDBfile)
    MDB.attrs = wfc.MDB_create_general_attributes(MDB.attrs)

    IDB = xr.open_dataset(IDBfile, engine='netcdf4')
    EDB = xr.open_dataset(EDBfile, engine='netcdf4')

    MU_cond_lat  = np.abs(np.subtract.outer(IDB.lat.values,EDB.query_lat.values)) < 0.00001
    MU_cond_lon  = np.abs(np.subtract.outer(IDB.lon.values,EDB.query_lon.values)) < 0.00001

    time_IDB = np.array([pd.Timestamp(t) for t in IDB.acquisition_time.values.flatten()])
    time_EDB = np.array([pd.Timestamp(t) for t in EDB.acquisition_time.values.flatten()])

    MU_cond_time = np.abs(np.subtract.outer(time_IDB,time_EDB)) < datetime.timedelta(seconds=int(options['insitu_satelliteTimeToleranceSeconds']))

    MU_cond = MU_cond_lat & MU_cond_lon & MU_cond_time

    MU = np.argwhere(MU_cond)

    if len(MU) == 0:
        print('No matchups found! Skipping...')
        return

    MU_index = [('I%04d_S%04d' % (MU[mu,0]+1,MU[mu,1]+1)) for mu in range(MU.shape[0])]

    ## xarray BUG https://stackoverflow.com/questions/73545135/python-xarray-sel-unstable-for-xr-dataarray-of-strings?noredirect=1#comment129876388_73545135
    for variable in list(IDB.variables.keys()):
        spare = IDB[variable].values

    ##
    IDB = IDB.sel({'stations':IDB.stations[MU[:,0]]})

    IDB['insitu_stations'] = IDB.stations
    IDB = IDB.rename({'stations':'matchup_id'})
    IDB = IDB.assign_coords(matchup_id=MU_index)


    IDB_rename = {var: 'insitu_' + var for var in IDB.variables if (var != 'matchup_id' and not var.startswith('insitu_'))}

    IDB = IDB.rename(IDB_rename)

    IDB.attrs = {('IDB_%s' % key): val for key, val in IDB.attrs.items()}

    ## xarray BUG https://stackoverflow.com/questions/73545135/python-xarray-sel-unstable-for-xr-dataarray-of-strings?noredirect=1#comment129876388_73545135
    for variable in list(EDB.variables.keys()):
        spare = EDB[variable].values

    ##
    EDB = EDB.sel({'extractions':EDB.extractions[MU[:,1]]})

    EDB = EDB.sel({'stats_stages': 'final'})
    EDB = EDB.drop('stats_stages')
    EDB.attrs['stats_stages'] = 'final'

    EDB['satellite_extractions'] = EDB.extractions
    EDB = EDB.rename({'extractions':'matchup_id'})
    EDB = EDB.assign_coords(matchup_id=MU_index)

    EDB_rename = {var: 'satellite_' + var for var in EDB.variables if (var != 'matchup_id' and not var.startswith('satellite_'))}

    EDB = EDB.rename(EDB_rename)

    EDB.attrs = {('EDB_%s' % key): val for key, val in EDB.attrs.items() if (not key.startswith('EDB'))}
    ##

    MDB = MDB.merge(IDB.merge(EDB, combine_attrs='no_conflicts'),combine_attrs='no_conflicts')

    time_difference = np.array([pd.Timestamp(t) for t in MDB.insitu_acquisition_time.values.flatten()]) - np.array([pd.Timestamp(t) for t in MDB.satellite_acquisition_time.values.flatten()])
    time_difference = np.array([str(t) for t in time_difference])


    MDB['time_difference'] = xr.DataArray(time_difference, dims='matchup_id', coords={'matchup_id':MDB.matchup_id})
    MDB['time_difference'].attrs['long_name'] = 'Time difference between insitu and satellite acquisitions (Positive: in situ before satellite).'
    MDB['time_difference'].attrs['units'] = 'days hh:MM:ss'

    IDB.close(); EDB.close(); del IDB; del EDB

    ## Metrics non-spectral data
    nonSpectral = wfc.splitS(MDB.EDB_products_nonSpectral)
    matchup_statistics_singleband = pd.DataFrame()
    matchup_statistics_singleband.index.name = 'product_singleband'
    for prod in nonSpectral:
        central = MDB.attrs['EDB_%s_central' % prod]
        if ('insitu_%s' % prod in MDB) and ('satellite_%s_%s' % (prod,central) in MDB):
            matchup_statistics_singleband = pd.concat([matchup_statistics_singleband,wfc.statsMetrics1D(MDB['insitu_%s' % prod].values,MDB['satellite_%s_%s' % (prod,central)].values,prod)],axis=0)

    matchup_statistics_singleband = xr.DataArray(matchup_statistics_singleband)
    matchup_statistics_singleband = matchup_statistics_singleband.rename({'dim_1':'statistics_singleband'})
    matchup_statistics_singleband.attrs['desc'] = 'Statistics of non-spectral products or spectral products at a single-wavelength.'

    MDB['matchup_statistics_singleband'] = matchup_statistics_singleband

    MDB.to_netcdf(path=MDBfile,mode='w',engine='netcdf4')
    MDB.close(); del MDB

def MDB_batch(options):

    pathIDB = options['insitu_path-to-IDB']
    pathEDB = options['satellite_path-to-EDB']

    insitu_SetID = options['insitu_SetID']

    pathMDB = options['MDB_path-to-MDB']
    if not os.path.exists(pathMDB):
        os.makedirs(pathMDB)

    IDBfiles = glob.glob(os.path.join(pathIDB,'IDB*%s.nc' % insitu_SetID))
    EDBfiles = glob.glob(os.path.join(pathEDB,'EDB*%s.nc' % insitu_SetID))

    for IDBfile in IDBfiles:
        for EDBfile in EDBfiles:
            MDBfile = os.path.join(pathMDB,os.path.basename(EDBfile).replace('EDB','MDB'))
            if os.path.exists(MDBfile):
                print('MDB file already exists!: %s' % MDBfile)
                continue
            else:
                print('Creating MDB file: %s!' % MDBfile)
                MDB_main(IDBfile, EDBfile, MDBfile, options)

def MDB_plot_nonSpectral_main(fileMDB,options):


    MDB = xr.open_dataset(fileMDB,engine='netcdf4')

    statsOptions = wfc.config2options(os.path.join(options['path_CODE_HOME'],'MDB_stats_protocols',options['MDB_stats_protocol']))

    nonSpectral = wfc.splitS(statsOptions['products_nonSpectral'])


    for prod in nonSpectral:
        if not prod in MDB.product_singleband:
            continue

        plotTitle = '_'.join(os.path.basename(fileMDB).split('_')[1:])[:-3]

        pathPlot = os.path.join(options['MDB_path-to-MDB'], 'Scatter_%s_%s.png' % (prod,plotTitle))

        if os.path.exists(pathPlot):
            print('MDB plot already exists: %s' % pathPlot)
            continue

        print('Creating MDB plot: %s' % pathPlot)

        prod_stats = MDB['matchup_statistics_singleband'].sel({'product_singleband':prod})

        statsNonSpectral = wfc.splitS(statsOptions['%s_singleBand' % prod])

        slope     = float(prod_stats.sel({'statistics_singleband':'slope'}).values)
        intercept = float(prod_stats.sel({'statistics_singleband':'intercept'}).values)

        prod_insitu = MDB['insitu_%s' % prod].values
        prod_satell = MDB['satellite_%s_%s' % (prod, MDB.attrs['EDB_%s_central' % prod])].values

        if 'insitu_%s_unc' % prod in MDB:
            prod_insitu_unc = MDB['insitu_%s_unc' % prod].values
        else:
            prod_insitu_unc = np.full(np.shape(prod_insitu),np.nan)

        prod_satell_unc = MDB['satellite_%s_%s' % (prod,MDB.attrs['EDB_%s_dispersion' % prod])].values

        units = MDB['insitu_%s'    % prod].units
        assert( MDB['satellite_%s' % prod].units == units)

        notNans = ~(np.isnan(prod_insitu) | np.isnan(prod_satell))

        prod_insitu = prod_insitu[notNans, ...]
        prod_satell = prod_satell[notNans, ...]
        prod_insitu_unc = prod_insitu_unc[notNans, ...]
        prod_satell_unc = prod_satell_unc[notNans, ...]

        xMin = np.min([np.min(prod_insitu),np.min(prod_satell)])
        xMax = np.max([np.max(prod_insitu),np.max(prod_satell)])

        xMin = xMin - 0.1*(xMax-xMin)
        xMax = xMax + 0.1*(xMax-xMin)

        fig = plt.figure(figsize=(10, 10), dpi=300)

        plt.errorbar(prod_insitu, prod_satell,
                 xerr=prod_insitu_unc,
                 yerr=prod_satell_unc, fmt="or",
                 markersize=3,
                 linewidth=1,
                 color='r',
                 label='Spectra')

        plt.plot(np.array([xMin,xMax]),np.array([xMin,xMax]),'--k',linewidth=1)
        plt.plot(np.array([xMin,xMax]),slope*np.array([xMin,xMax])+intercept,'--r',linewidth=1)

        for ds,statistic in enumerate(statsNonSpectral):
            value = prod_stats.sel({'statistics_singleband':statistic}).values
            plt.text(1,0.95-0.04*ds,'%s=%s' % (statistic,float('%.3g' % value)),ha='left',va='top',fontsize=20,transform = plt.gca().transAxes)

        plt.title(plotTitle,fontsize=20)

        plt.xlim(xMin,xMax)
        plt.ylim(xMin,xMax)

        plt.ylabel('Satellite %s [%s]' % (prod,units),fontsize=20)
        plt.xlabel('In situ %s [%s]' % (prod,units),fontsize=20)

        plt.savefig(pathPlot, bbox_inches='tight',dpi=fig.dpi)
        plt.close('all')

def MDB_plot_batch(options):

    pathMDB = options['MDB_path-to-MDB']

    filesMDB = glob.glob(os.path.join(pathMDB,'MDB_*.nc'))

    for fileMDB in filesMDB:
       MDB_plot_nonSpectral_main(fileMDB, options)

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

    options = wfc.config2options(config_file.config_file)

    MDB_batch(options)
import numpy as np
import pandas as pd
from scipy import stats as scipy_stats

# Statistical operators
op = {'keep-nan': {}, 'ignore-nan': {}}
op['keep-nan'  ]['mean'] = lambda x,axis: np.mean(x, axis=axis)
op['ignore-nan']['mean'] = lambda x,axis: np.nanmean(x, axis=axis)
op['keep-nan'  ]['median'] = lambda x,axis: np.median(x, axis=axis)
op['ignore-nan']['median'] = lambda x,axis: np.nanmedian(x, axis=axis)
op['keep-nan'  ]['std'] = lambda x,axis: np.std(x, axis=axis)
op['ignore-nan']['std'] = lambda x,axis: np.nanstd(x, axis=axis)
op['keep-nan'  ]['iqr'] = lambda x,axis: np.percentile(x, 75, axis=axis) - np.percentile(x, 25, axis=axis)
op['ignore-nan']['iqr'] = lambda x,axis: np.nanpercentile(x, 75, axis=axis) - np.nanpercentile(x, 25, axis=axis)
op['keep-nan'  ]['cv'] = lambda x,axis: 100 * np.std(x, axis=axis) / np.abs(np.mean(x, axis=axis))
op['ignore-nan']['cv'] = lambda x,axis: 100 * np.nanstd(x, axis=axis) / np.abs(np.nanmean(x, axis=axis))
op['keep-nan'  ]['qcd'] = lambda x,axis: 100 * (np.percentile(x, 75, axis=axis) - np.percentile(x, 25, axis=axis)) / np.abs(np.percentile(x, 75, axis=axis) + np.percentile(x, 25, axis=axis))
op['ignore-nan']['qcd'] = lambda x,axis: 100 * (np.nanpercentile(x, 75, axis=axis) - np.nanpercentile(x, 25, axis=axis)) / np.abs(np.nanpercentile(x, 75, axis=axis) + np.nanpercentile(x, 25, axis=axis))
op['keep-nan'  ]['q1'] = lambda x,axis: np.percentile(x, 25, axis=axis)
op['ignore-nan']['q1'] = lambda x,axis: np.nanpercentile(x, 25, axis=axis)
op['keep-nan'  ]['q3'] = lambda x,axis: np.percentile(x, 75, axis=axis)
op['ignore-nan']['q3'] = lambda x,axis: np.nanpercentile(x, 75, axis=axis)
op['keep-nan'  ]['mode'] = lambda x,axis: stats_categorical(x, stat='mode', axis=axis, ignore_nans=True)
op['ignore-nan']['mode'] = lambda x,axis: stats_categorical(x, stat='mode', axis=axis, ignore_nans=False)
op['keep-nan'  ]['std_categorical'] = lambda x,axis: stats_categorical(x, stat='std_categorical',axis=axis, ignore_nans=True)
op['ignore-nan']['std_categorical'] = lambda x,axis: stats_categorical(x, stat='std_categorical',axis=axis, ignore_nans=False)
op['keep-nan'  ]['non_mode_proportion'] = lambda x,axis: stats_categorical(x, stat='non_mode_proportion',axis=axis, ignore_nans=True)
op['ignore-nan']['non_mode_proportion'] = lambda x,axis: stats_categorical(x, stat='non_mode_proportion',axis=axis, ignore_nans=False)

# Statistical operators: units
units = {}
units['mean'] = 'keep'
units['median'] = 'keep'
units['std'] = 'keep'
units['iqr'] = 'keep'
units['cv'] = '%'
units['qcd'] = '%'
units['q1'] = 'keep'
units['q3'] = 'keep'
units['N'] = 'unitless'
units['N_flagged'] = 'unitless'
units['N_outliers'] = 'unitless'
units['mode'] = 'keep'
units['std_categorical'] = 'keep'
units['non_mode_proportion'] = '%'

def stats_categorical(data,stat='mode',axis=(1,2),ignore_nans=True):
    '''
    Define statistics for categorical data, e.g. Optical Water Class.
    1) measure of central value --> mode.
    2) measure of dispersion from central value --> "std_categorical"
        std_categorical= sqrt{sum(i=0...K ocurrences[i]*(i^2))/sum(occurrences)}
        where occurences is sorted in descending order.
    3) measure of percentual dispersion --> non_mode_proportion = 100*"non-mode counts"/"total counts"

    e.g. if data = ['class1','class2','class1','class1','class3','class3','class1']
    (equivalently, data = [1,2,1,1,3,3,1])
    then
    mode = 'class1' (with 4 occurrences)
    std_categorical = sqrt{(4*(0^2) {class 1} + 2*(1^2) {class 3} + 1*(2^2) {class 2})/7} = (6/7)^0.5 = 0.92582009977
    non_mode_proportion = 100*3/7 = 42.857142857
    '''

    # TEST
    # data = np.zeros((3,2,14))
    # data[0,...] = np.array([[2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2],
    #                         [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, np.nan]])
    # data[1,...] = np.array([[11, 11, 21, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2],
    #                  [1, 1, 1, 1, 1, 1, 1, np.nan, 2, 3, 1, 1, np.nan, 1]])
    # data[2,...] = np.array([[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2],
    #                  [1, 1, 1, -1, 1, 1, 1, np.nan, 2, 3, 1, 1, np.nan, 1]])
    # stat = 'mode'
    # axis = (1,2)
    # ignore_nans = True

    if stat not in ['mode','std_categorical','non_mode_proportion']:
        raise ValueError('stat=%s not supported!' % stat)

    N = np.shape(data)[nonContractedAxes]

    stat_out = np.full((N,), np.nan)

    # Slice the array along the generic axis
    try:
        nonContractedAxes = int([ax for ax in range(data.ndim) if ax not in axis][0])
    except:
        raise ValueError('Check data shape and axis.')

    for n in range(N):
        data_n = data.take(indices=n, axis=nonContractedAxes)
        if ignore_nans:
            data_n = data_n[~np.isnan(data_n)]
        else:
            data_n = data_n.flatten()

        # All NaN, return NaN
        if len(data_n) == 0:
            continue

        categories, counts = np.unique(data_n, return_counts=True)

        sortCountsIdx = np.argsort(counts)[::-1]

        categories = categories[sortCountsIdx]
        counts = counts[sortCountsIdx]
        # non mono-modal case: return Nan

        if len(counts) == 1:
            if stat == 'mode':
                stat_out[n] = categories[0]
            elif stat == 'std_categorical':
                stat_out[n] = 0
            elif stat == 'non_mode_proportion':
                stat_out[n] = 0
        elif counts[0] == counts[1]:
            continue
        else:
            if stat == 'mode':
                stat_out[n] = categories[0]
            elif stat == 'std_categorical':
                stat_out[n] = np.sqrt(np.sum(counts*(np.arange(len(counts))**2)) / np.sum(counts))
            elif stat == 'non_mode_proportion':
                stat_out[n] = 100*np.sum(counts[1:])/np.sum(counts)

    return stat_out

def statsArray(data,mask=False,axis=(1,2),stats_set=['mean', 'std', 'cv'],outliercond=None,ignore_nan=True):
    '''
    Purpose of this function: Compute statistics listed in 'stats_set' over 'data'.
    Masked data ('mask') will be excluded, as well as outliers detected by 'outliercond'

    :param data: a numpy.array. These data will be flattened (i.e. the result will be independent on the shape of 'data')
    :param mask: optional, a numpy array of booleans. Pixels/elements marked as True (1) won't be considered for the statistics. default: False
    :param stats_set: optional, a list of strings, containing the statistics that you wish to calculate. default: ['mean','std','cv']
        Default stats are mean, standard deviation and coefficient of variation.
    :param outliercond: optional, a list of strings, indicating a criterion to exclude outliers. If None, no criterion is applied. Default: None
        e.g. outliercond = ['below_q1_1.5_iqr','above_q3_1.5_iqr']
    :param ignore_nan: optional, a boolean (default True).
        If True, NaNs won't be considered in the statistics calculation.
        If False, statistics will retrieve NaN in case a NaN is found among the non-masked set of data.
    :return:
        stats: a dictionary, containing the values of the desired stats (specified in 'stats_set').
            Additionally, it retrieves:
                i)   N ----------> Number of elements in 'data'.
                ii)  N_flagged --> Number of 'flagged' or non-valid elements in 'data'
                iii) N_outliers -> Number of outliers detected

        outlierFlag: a numpy array of booleans, the same shape as 'data', indicating where outliers where detected.
    '''

    if ignore_nan:
        nanCond = 'ignore-nan'
    else:
        nanCond = 'keep-nan'

    # nanpercentile fails with np.masked arrays
    data_masked_BOR = np.copy(data)
    data_masked_BOR[mask] = np.nan

    # BOR: Before Outlier Removal
    stats_BOR = {key:val(data_masked_BOR,axis) for key,val in op[nanCond].items() if key in stats_set}

    # Outlier removal, only if outliercond=True
    outlierFlag = np.zeros(np.shape(data),dtype=bool)
    if not outliercond:
        pass
    else:
        for outC in outliercond:
            outlierFlagCond = np.zeros(np.shape(data))
            # e.g. outC = above_mean_1.5_std
            cond0 = outC.split('_')
            assert(len(cond0) == 4)
            # NB: performed over "data", i.e., not masked... then outlier mask is corrected for this.
            if cond0[0] == 'above':
                outlierFlagCond = np.greater(data, np.expand_dims(stats_BOR[cond0[1]] + float(cond0[2])*stats_BOR[cond0[3]], axis=axis))
            elif cond0[0] == 'below':
                outlierFlagCond = np.less(data, np.expand_dims(stats_BOR[cond0[1]] - float(cond0[2])*stats_BOR[cond0[3]], axis=axis))

            outlierFlagCond = (outlierFlagCond) & (~ mask)

            outlierFlag = (outlierFlag) | (outlierFlagCond)

    data_masked_final = np.copy(data)
    data_masked_final[(mask) | (outlierFlag)] = np.nan

    stats = {key:val(data_masked_final, axis) for key,val in op[nanCond].items() if key in stats_set}

    stats['N'] = np.sum(np.ones(data.shape),axis=axis)
    if np.all(~mask):
        stats['N_flagged' ] = np.sum(np.zeros(data.shape),axis=axis)
    else:
        stats['N_flagged' ] = np.sum(mask,axis=axis)
    stats['N_outliers'] = np.sum(outlierFlag,axis=axis)

    return stats, outlierFlag

def differenceStat(insitu,satell,central,log10scale,absolute,percentual):
    '''
    Purpose: Calculate the following comparison metrics:
        (Log) Mean/Median (Absolute) (Percentual) Difference
    for insitu vs. satellite. An acronym for each of these metrics is retrieved.

    Some examples
    i)   Mean Difference (MD) = sum(insitu-satell)/N [N = number of data points]
    ii)  Median Difference (MdD) = median(insitu-satell)
    iii) Median Absolute Difference (MdAD) = median(|insitu-satell|)
    iv)  Log10-transformed Mean Absolute Difference (LogMAD) = 10^sum(log_10(|satell|)-log_10(|insitu|))/N
    v)   Median Absolute Percentual Difference = 100*median(|(insitu-satell)/insitu|)

    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param central: a string, either 'mean' or 'median' (see examples above)
    :param log10scale: a boolean, if True, apply log10-transform (see examples above)
    :param absolute: a boolean, if True, take absolute value (see examples above)
    :param percentual: a boolean, if True, take percentual value (see examples above)
    :return:
    stat: a float, the value of the requested metric, according to the input parameters
    acronym: a string, the acronym of the requested metric (see examples above)
    '''

    if not log10scale:
        mag = satell-insitu
    else:
        mag = np.log10(satell)-np.log10(insitu)

    if percentual:
        mag = mag/insitu

    if absolute:
        mag = np.abs(mag)

    if central == 'mean':
        stat = np.mean(mag)
    elif central == 'median':
        stat = np.median(mag)
    else:
        raise ValueError('%s must be either "mean" or "median"' % central)

    if log10scale:
        stat = 10**stat

    if percentual:
        stat = 100*stat

    acronym = ''

    if log10scale:
        acronym = 'Log'

    if central == 'mean':
        acronym += 'M'
    elif central == 'median':
        acronym += 'Md'

    if absolute:
        acronym += 'A'

    if percentual:
        acronym += 'P'

    acronym += 'D'

    return stat,acronym

def statsMetrics1D(insitu,satell,prod,stats_prod_singleBand):
    '''
    Purpose: Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param prod: a string, representing the name of the comparison product.
    :param stats_prod_singleBand: a list, specifying the subset of statistic parameters of interest
    :return:
    statistics, a pandas dataframe, with the requested statistics
    '''
    # Initial check, dimensions of inputted insitu and satell arrays
    try:
        assert(np.shape(insitu) == np.shape(satell))
        assert(np.squeeze(insitu).ndim  == np.squeeze(satell).ndim <= 1)
    except:
        raise ValueError('both "insitu" and "satell" shoud be arrays of the same shape and with dimensions <=1.')

    # Eliminate NaNs to compute statistics.
    notNans = ~(np.isnan(insitu) | np.isnan(satell))
    insitu = insitu[notNans,...]
    satell = satell[notNans,...]

    # Initialise output dataframe
    statistics = pd.DataFrame()
    statistics.index.name = 'product_singleband'
    statistics.loc[prod,'N'] = len(insitu)
    statistics['N'] = statistics['N'].astype(int)

    # Perform linear regression
    try:
        assert(statistics.loc[prod,'N'] >= 3)
        gradient, intercept, r_value, p_value, std_err = scipy_stats.linregress(insitu, satell)
    except:
        print('%s: cannot perform linear regression with less than 3 points' % prod)
        gradient, intercept, r_value, p_value, std_err = (np.nan,np.nan,np.nan,np.nan,np.nan)
    statistics.loc[prod,'slope'] = gradient
    statistics.loc[prod,'intercept'] = intercept
    statistics.loc[prod,'R2'] = r_value

    # Compute deviation metrics (e.g MAD = Mean Absolute Deviation)
    for central in ['mean', 'median']:
        for log10scale in [False,True]:
            for absolute in [False,True]:
                for percentual in [False, True]:
                    # NB: Log percentual deviation statistics are avoided
                    if not (percentual and log10scale):
                        value,acronym = differenceStat(insitu,satell,central,log10scale,absolute,percentual)
                        statistics.loc[prod,acronym] = value

    # Set to NaN all columns not specified in stats_prod_singleBand
    statistics[statistics.columns.difference(stats_prod_singleBand)] = np.nan
    return statistics

def statsMetrics2D(insitu,satell,prod_bands,prod_chi2_band,stats_prod_spectral,prod):
    '''
    Purpose: Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, (N,Nbands) with the insitu data.
    :param satell: np.array, (N,Nbands) with the satellite data, all bands.
    :param prod_bands: np.array (Nbands) bands where prod is reported, in nm.
    :param prod: a string, representing the name of the comparison product.
    :return:
    statistics: a pandas dataframe, containing the requested statistical parameters.
    '''

    # Initial check: shape of insitu and satell
    try:
        assert(np.shape(insitu) == np.shape(satell))
    except:
        raise ValueError('Input arrays "insitu" and "satell" should be of the same shape.')

    # Eliminate scans with all NaNs.
    notNansScans = ~(np.all(np.isnan(insitu),axis=1) | np.all(np.isnan(satell),axis=1))
    insitu = insitu[notNansScans,:]
    satell = satell[notNansScans,:]

    # Eliminate bands with all NaNs.
    notNansBands = ~(np.any(np.isnan(insitu),axis=0) | np.any(np.isnan(satell),axis=0))
    insitu = insitu[:,notNansBands]
    satell = satell[:,notNansBands]
    prod_bands = prod_bands[notNansBands]

    # Initialise output
    statistics = pd.DataFrame()
    statistics.index.name = 'product_spectral'
    statistics.loc[prod,'N'] = insitu.shape[0]
    statistics['N'] = statistics['N'].astype(int)
    statistics.loc[prod,'Nbands'] = insitu.shape[1]
    statistics['Nbands'] = statistics['Nbands'].astype(int)

    # Compute SAM: Spectral Angle Mapper
    scalarProd = np.sum(insitu * satell, axis=1)
    insitu_norm = np.linalg.norm(insitu, axis=1)
    satell_norm = np.linalg.norm(satell, axis=1)
    statistics.loc[prod,'SAM'] = np.mean(180/np.pi*np.arccos(scalarProd/(insitu_norm * satell_norm)))

    # Compute chi2
    try:
        prod_chi2_band_index = np.where(prod_bands == prod_chi2_band)[0][0]
    except:
        print('%s not valid to estimate chi_2' % prod_chi2_band)
    else:
        insitu_Y = (insitu.T/insitu[:,prod_chi2_band_index]).T
        satell_Y = (satell.T/satell[:,prod_chi2_band_index]).T
        statistics.loc[prod,'chi2'] = np.mean(np.sum((insitu_Y-satell_Y)**2/insitu_Y,axis=1))

    # Set to NaN all columns not specified in stats_prod_spectral
    statistics[statistics.columns.difference(stats_prod_spectral)] = np.nan
    return statistics

# import xarray as xr
# import matplotlib.pyplot as plt

# path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/HyperCP_outputs/IDB/IDB_ThoMaS_HyperCP.nc'
#
# IDB = xr.open_dataset(path0, engine='netcdf4')
#
# print('Wait')
#
# x = IDB['Rrs'].Rrs_bands
# y = IDB['Rrs'].values.T[:,0]
# yunc = IDB['Rrs_unc'].values.T[:,0]
#
# xC = IDB['Rrs_S3A_OLCI'].Rrs_S3A_OLCI_bands
# yC = IDB['Rrs_S3A_OLCI'].values.T[:,0]
# yuncC = IDB['Rrs_unc_S3A_OLCI'].values.T[:,0]
#
# plt.figure()
#
# plt.subplot(2,2,1)
# plt.fill_between(x,y-yunc/2, y+yunc/2, alpha=0.5)
# plt.plot(x,y)
# plt.xlim(350,750)
# plt.ylim(0,0.015)
#
# plt.subplot(2,2,2)
# plt.fill_between(xC,yC-yuncC/2, yC+yuncC/2, alpha=0.5)
# plt.plot(xC,yC)
# plt.xlim(350,750)
# plt.ylim(0,0.015)
#
# plt.subplot(2,2,3)
# plt.plot(x,y)
# plt.plot(xC,yC)
# plt.xlim(350,750)
# plt.ylim(0,0.015)
#
# plt.subplot(2,2,4)
# plt.plot(x,yunc)
# plt.plot(xC,yuncC)
# plt.xlim(350,750)
# # plt.ylim(0,0.015)
#
# plt.show()

# import numpy as np
# import matplotlib.pyplot as plt
# from scipy.stats import linregress
#
# # Generate sample data with uncertainties
# np.random.seed(0)
# x = np.linspace(0, 10, 50)
# y = 2 * x + 1 + np.random.normal(0, 0.1, size=len(x))
# x_err = np.random.uniform(0.1, 0.2, size=len(x))
# y_err = np.random.uniform(0.1, 0.2, size=len(x))
#
# # Number of Monte Carlo simulations
# num_simulations = 1000
#
# # Perform linear regression with uncertainties using Monte Carlo simulation
# slopes = []
# intercepts = []
# for _ in range(num_simulations):
#     # Generate synthetic datasets
#     synthetic_x = np.random.normal(x, x_err)
#     synthetic_y = np.random.normal(y, y_err)
#
#     # Perform linear regression on the synthetic dataset
#     slope, intercept, _, _, _ = linregress(synthetic_x, synthetic_y)
#     slopes.append(slope)
#     intercepts.append(intercept)
#
# # Calculate mean and standard deviation of slopes and intercepts
# mean_slope = np.mean(slopes)
# std_slope = np.std(slopes)
# mean_intercept = np.mean(intercepts)
# std_intercept = np.std(intercepts)
#
# # Plot the results
# plt.hist(slopes, bins=30, alpha=0.5, color='blue', label='Slope')
# plt.hist(intercepts, bins=30, alpha=0.5, color='red', label='Intercept')
# plt.axvline(x=mean_slope, color='blue', linestyle='--', label='Mean Slope')
# plt.axvline(x=mean_intercept, color='red', linestyle='--', label='Mean Intercept')
# plt.xlabel('Value')
# plt.ylabel('Frequency')
# plt.title('Distribution of Slope and Intercept')
# plt.legend()
# plt.show()
#
# print("Mean Slope:", mean_slope, "+/-", std_slope)
# print("Mean Intercept:", mean_intercept, "+/-", std_intercept)
# print('Done')
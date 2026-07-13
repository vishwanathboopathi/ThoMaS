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

    # Slice the array along the generic axis
    try:
        nonContractedAxes = int([ax for ax in range(data.ndim) if ax not in axis][0])
    except:
        raise ValueError('Check data shape and axis.')

    N = np.shape(data)[nonContractedAxes]

    stat_out = np.full((N,), np.nan)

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

def differenceStat(insitu,satell,central='mean',log10scale=False,absolute=False,percentual=False):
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


def medSymmAcc(insitu,satell):
    '''
    Purpose: Calculate the following comparison metric:
        - median symmetric accuracy (MdSA)
        see https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2017SW001669
    for insitu vs. satellite. An acronym for the metric is returned too.
         MdSA = 100*(exp(median(|log(insitu/satellite)|))-1)

    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :return:
    stat: a float, the value of the requested metric, according to the input parameters
    acronym: a string, the acronym of the requested metric (see examples above)
    '''
    
    accuracy = satell / insitu # if satellite is negative... then NaN
    stat = 100 * (np.exp(np.nanmedian(np.abs(np.log(accuracy))))-1)
    acronym = 'MdSA'
    
    return stat,acronym


def symmSignPercBias(insitu,satell):
    '''
    Purpose: Calculate the following comparison metric:
        - symmetric signed percentage bias (SSPB)
        see https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2017SW001669
    for insitu vs. satellite. An acronym of the metric is returned too.

        SSPB = 100*sgn(median(log(insitu/satellit)))*(exp(|median(log(insitu/satellite))|)-1)

    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :return:
    stat: a float, the value of the requested metric, according to the input parameters
    acronym: a string, the acronym of the requested metric (see examples above)
    '''
    
    accuracy = satell / insitu
    stat = 100 * np.sign(np.nanmedian(np.log(accuracy))) * (np.exp(np.abs(np.median(np.log(accuracy)))) - 1)
    acronym = 'SSPB'
    
    return stat,acronym


def statsMetrics1D(insitu,satell,insitu_unc,satell_unc,prod,stats_prod_singleBand,MC=1):
    '''
    Purpose: Compute several comparison metrics, see functions: differenceStat, medSymmAcc, symmSignPercBias
    :param insitu: np.array, 1D array with the insitu data.
    :param satell: np.array, 1D array with the satellite data.
    :param insitu_unc: np.array, 1D array with the insitu uncertainty data (set to 0 if undefined in MDB).
    :param satell_unc: np.array, 1D array with the satellite uncertainty data (set to 0 if undefined in MDB).
    :param prod: a string, representing the name of the comparison product.
    :param stats_prod_singleBand: a list, specifying the subset of statistic parameters of interest
    :param stats_prod_spectral: a list, the requested performance metrics
    :param MC: a positive integer (default 1). Number of MonteCarlo samplings (if 1, no sampling)
    :return:
    statistics, a pandas dataframe, with the requested statistics
    '''
    # Initial check, dimensions of inputted insitu and satell arrays
    try:
        assert(np.shape(insitu) == np.shape(satell) == np.shape(insitu_unc) == np.shape(satell_unc))
        assert(np.squeeze(insitu).ndim == np.squeeze(satell).ndim == np.squeeze(insitu_unc).ndim == np.squeeze(satell_unc).ndim <= 1)
    except:
        raise ValueError('both "insitu" and "satell" shoud be arrays of the same shape and with dimensions <=1.')

    # Eliminate NaNs to compute statistics.
    notNans = ~(np.isnan(insitu) | np.isnan(satell))
    insitu = insitu[notNans,...]
    satell = satell[notNans,...]

    insitu_unc = insitu_unc[notNans,...]
    satell_unc = satell_unc[notNans,...]

    # Replace NaN or negative uncertainties with 0...
    insitu_unc[(np.isnan(insitu_unc)) | (insitu_unc<0)] = 0
    satell_unc[(np.isnan(satell_unc)) | (satell_unc<0)] = 0

    # Initialise output dataframe
    statistics = pd.DataFrame()
    statistics.index.name = 'product_singleband'
    statistics.loc[prod,'N'] = len(insitu)
    statistics['N'] = statistics['N'].astype(int)

    # Initialize MonteCarlo
    slope_sampled = np.zeros((MC,))
    intercept_sampled = np.zeros((MC,))
    slope_TS_sampled = np.zeros((MC,))
    intercept_TS_sampled = np.zeros((MC,))
    R2_sampled = np.zeros((MC,))
    LogMD_sampled = np.zeros((MC,))
    LogMAD_sampled = np.zeros((MC,))
    MD_sampled = np.zeros((MC,))
    MAD_sampled = np.zeros((MC,))
    MPD_sampled = np.zeros((MC,))
    MAPD_sampled = np.zeros((MC,))
    LogMdD_sampled = np.zeros((MC,))
    LogMdAD_sampled = np.zeros((MC,))
    MdD_sampled = np.zeros((MC,))
    MdAD_sampled = np.zeros((MC,))
    MdPD_sampled = np.zeros((MC,))
    MdAPD_sampled = np.zeros((MC,))
    MdSA_sampled = np.zeros((MC,))
    SSPB_sampled = np.zeros((MC,))

    if statistics.loc[prod, 'N'] < 3:
        LinRegressFlag = False
        slope_sampled[:] = np.nan
        intercept_sampled[:] = np.nan
        R2_sampled[:] = np.nan
        slope_TS_sampled[:] = np.nan
        intercept_TS_sampled[:] = np.nan
        # print('%s: cannot perform linear regression with less than 3 points' % prod)
    else:
        LinRegressFlag = True

    # Monte-Carlo samplings
    for i in range(MC):
        # if MC is 1, then don't consider uncertainties...
        if MC == 1:
            insitu_sampled = insitu
            satell_sampled = satell
        else:
            # Sample insitu and satell values with uncertainty
            insitu_sampled = np.random.normal(insitu, insitu_unc)
            satell_sampled = np.random.normal(satell, satell_unc)

        if LinRegressFlag:
            # Perform linear regression (least squares)
            try:
                slope_sampled[i], intercept_sampled[i], R2_sampled[i], _, _ = scipy_stats.linregress(insitu_sampled, satell_sampled)
            except:
                slope_sampled[i], intercept_sampled[i], R2_sampled[i] = (np.nan,np.nan,np.nan)
            # Perform linear regression (Theil Sen)
            try:
                slope_TS_sampled[i], intercept_TS_sampled[i], _, _ = scipy_stats.theilslopes(satell_sampled, insitu_sampled)
            except:
                slope_TS_sampled[i], intercept_TS_sampled[i] = (np.nan,np.nan)

        # Compute deviation metrics (e.g MAD = Mean Absolute Deviation)
        LogMD_sampled[i],_   = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=True ,absolute=False,percentual=False)
        LogMAD_sampled[i],_  = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=True ,absolute=True ,percentual=False)
        MD_sampled[i],_      = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=False,absolute=False,percentual=False)
        MAD_sampled[i],_     = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=False,absolute=True ,percentual=False)
        MPD_sampled[i],_     = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=False,absolute=False,percentual=True )
        MAPD_sampled[i],_    = differenceStat(insitu_sampled,satell_sampled,central='mean'  ,log10scale=False,absolute=True ,percentual=True )
        LogMdD_sampled[i],_  = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=True ,absolute=False,percentual=False)
        LogMdAD_sampled[i],_ = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=True ,absolute=True ,percentual=False)
        MdD_sampled[i],_     = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=False,absolute=False,percentual=False)
        MdAD_sampled[i],_    = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=False,absolute=True ,percentual=False)
        MdPD_sampled[i],_    = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=False,absolute=False,percentual=True )
        MdAPD_sampled[i],_   = differenceStat(insitu_sampled,satell_sampled,central='median',log10scale=False,absolute=True ,percentual=True )
        MdSA_sampled[i],_    = medSymmAcc(insitu_sampled,satell_sampled)
        SSPB_sampled[i],_    = symmSignPercBias(insitu_sampled,satell_sampled)


    statistics.loc[prod,'slope'] = np.nanmean(slope_sampled)
    statistics.loc[prod,'intercept'] = np.nanmean(intercept_sampled)
    statistics.loc[prod,'slope_TS'] = np.nanmean(slope_TS_sampled)
    statistics.loc[prod,'intercept_TS'] = np.nanmean(intercept_TS_sampled)
    statistics.loc[prod,'R2'] = np.nanmean(R2_sampled)
    statistics.loc[prod,'LogMD'] = np.nanmean(LogMD_sampled)
    statistics.loc[prod,'LogMAD'] = np.nanmean(LogMAD_sampled)
    statistics.loc[prod,'MD'] = np.nanmean(MD_sampled)
    statistics.loc[prod,'MAD'] = np.nanmean(MAD_sampled)
    statistics.loc[prod,'MPD'] = np.nanmean(MPD_sampled)
    statistics.loc[prod,'MAPD'] = np.nanmean(MAPD_sampled)
    statistics.loc[prod,'LogMdD'] = np.nanmean(LogMdD_sampled)
    statistics.loc[prod,'LogMdAD'] = np.nanmean(LogMdAD_sampled)
    statistics.loc[prod,'MdD'] = np.nanmean(MdD_sampled)
    statistics.loc[prod,'MdAD'] = np.nanmean(MdAD_sampled)
    statistics.loc[prod,'MdPD'] = np.nanmean(MdPD_sampled)
    statistics.loc[prod,'MdAPD'] = np.nanmean(MdAPD_sampled)
    statistics.loc[prod,'MdSA'] = np.nanmean(MdSA_sampled)
    statistics.loc[prod,'SSPB'] = np.nanmean(SSPB_sampled)

    if MC>1:
        statistics.loc[prod, 'slope_std'] = np.nanstd(slope_sampled)
        statistics.loc[prod, 'intercept_std'] = np.nanstd(intercept_sampled)
        statistics.loc[prod, 'slope_TS_std'] = np.nanstd(slope_TS_sampled)
        statistics.loc[prod, 'intercept_TS_std'] = np.nanstd(intercept_TS_sampled)
        statistics.loc[prod, 'R2_std'] = np.nanstd(R2_sampled)
        statistics.loc[prod, 'LogMD_std'] = np.nanstd(LogMD_sampled)
        statistics.loc[prod, 'LogMAD_std'] = np.nanstd(LogMAD_sampled)
        statistics.loc[prod, 'MD_std'] = np.nanstd(MD_sampled)
        statistics.loc[prod, 'MAD_std'] = np.nanstd(MAD_sampled)
        statistics.loc[prod, 'MPD_std'] = np.nanstd(MPD_sampled)
        statistics.loc[prod, 'MAPD_std'] = np.nanstd(MAPD_sampled)
        statistics.loc[prod, 'LogMdD_std'] = np.nanstd(LogMdD_sampled)
        statistics.loc[prod, 'LogMdAD_std'] = np.nanstd(LogMdAD_sampled)
        statistics.loc[prod, 'MdD_std'] = np.nanstd(MdD_sampled)
        statistics.loc[prod, 'MdAD_std'] = np.nanstd(MdAD_sampled)
        statistics.loc[prod, 'MdPD_std'] = np.nanstd(MdPD_sampled)
        statistics.loc[prod, 'MdAPD_std'] = np.nanstd(MdAPD_sampled)
        statistics.loc[prod, 'MdSA_std'] = np.nanstd(MdSA_sampled)
        statistics.loc[prod, 'SSPB_std'] = np.nanstd(SSPB_sampled)

    # Compute MCF
    for k in range(3):
        if statistics.loc[prod,'N']>0:
            statistics.loc[prod, 'MCFk%i' % (k+1)] = np.nansum(np.abs(insitu - satell) < (k+1)*(insitu_unc + satell_unc))/statistics.loc[prod,'N']
        else:
            statistics.loc[prod, 'MCFk%i' % (k + 1)] = np.nan

    # Set to NaN all columns not specified in stats_prod_singleBand
    statistics[statistics.columns.difference(stats_prod_singleBand)] = np.nan
    return statistics

def statsMetrics2D(insitu,satell,insitu_unc,satell_unc,prod_bands,prod_chi2_band,prod,stats_prod_spectral,MC=1):
    '''
    Purpose: Compute several comparison metrics, see function: differenceStat
    :param insitu: np.array, (N,Nbands) with the insitu data.
    :param satell: np.array, (N,Nbands) with the satellite data, all bands.
    :param insitu_unc: np.array, 1D array with the insitu uncertainty data (set to 0 if undefined in MDB).
    :param satell_unc: np.array, 1D array with the satellite uncertainty data (set to 0 if undefined in MDB).
    :param prod_bands: np.array (Nbands) bands where prod is reported, in nm.
    :param prod_chi2_band: the band that will be used for the chi2 ratio.
    :param prod: a string, representing the name of the comparison product.
    :param stats_prod_spectral: a list, the requested performance metrics
    :param MC: a positive integer (default 1). Number of MonteCarlo samplings (if 1, no sampling)
    :return:
    statistics: a pandas dataframe, containing the requested statistical parameters.
    '''

    # Initial check: shape of insitu and satell
    try:
        assert(np.shape(insitu) == np.shape(satell) == np.shape(insitu_unc) == np.shape(satell_unc))
    except:
        raise ValueError('Input arrays "insitu" and "satell" should be of the same shape.')

    # Eliminate scans with all NaNs.
    notNansScans = ~(np.all(np.isnan(insitu),axis=1) | np.all(np.isnan(satell),axis=1))
    insitu = insitu[notNansScans,:]
    satell = satell[notNansScans,:]
    insitu_unc = insitu_unc[notNansScans,:]
    satell_unc = satell_unc[notNansScans,:]

    # Eliminate bands with all NaNs.
    notNansBands = ~(np.any(np.isnan(insitu),axis=0) | np.any(np.isnan(satell),axis=0))
    insitu = insitu[:,notNansBands]
    satell = satell[:,notNansBands]
    insitu_unc = insitu_unc[:,notNansBands]
    satell_unc = satell_unc[:,notNansBands]
    prod_bands = prod_bands[notNansBands]

    # Initialise output
    statistics = pd.DataFrame()
    statistics.index.name = 'product_spectral'
    statistics.loc[prod,'N'] = insitu.shape[0]
    statistics['N'] = statistics['N'].astype(int)
    statistics.loc[prod,'Nbands'] = insitu.shape[1]
    statistics['Nbands'] = statistics['Nbands'].astype(int)

    # Initialize MonteCarlo
    SAM_sampled = np.zeros((MC,))
    chi2_sampled = np.zeros((MC,))

    try:
        prod_chi2_band_index = np.argmin(np.abs(prod_bands - prod_chi2_band))
    except:
        print('%s not valid to estimate chi_2' % prod_chi2_band)
        chi2_flag = False
        chi2_sampled[:] = np.nan
    else:
        chi2_flag = True

    # Monte Carlo samplings
    for i in range(MC):
        # if MC is 1, then don't consider uncertainties...
        if MC == 1:
            insitu_sampled = insitu
            satell_sampled = satell
        else:
            # Sample insitu and satell values with uncertainty
            insitu_sampled = np.random.normal(insitu, insitu_unc)
            satell_sampled = np.random.normal(satell, satell_unc)

        # Compute SAM: Spectral Angle Mapper
        scalarProd = np.sum(insitu_sampled * satell_sampled, axis=1)
        insitu_norm = np.linalg.norm(insitu_sampled, axis=1)
        satell_norm = np.linalg.norm(satell_sampled, axis=1)
        SAM_sampled[i] = np.mean(180/np.pi*np.arccos(scalarProd/(insitu_norm * satell_norm)))

        if chi2_flag:
            # Compute chi2
            insitu_Y = (insitu_sampled.T/insitu_sampled[:,prod_chi2_band_index]).T
            satell_Y = (satell_sampled.T/satell_sampled[:,prod_chi2_band_index]).T
            chi2_sampled[i] = np.mean(np.sum((insitu_Y-satell_Y)**2/insitu_Y,axis=1))

    statistics.loc[prod,'SAM'] = np.nanmean(SAM_sampled)
    statistics.loc[prod,'chi2'] = np.nanmean(chi2_sampled)

    if MC>1:
        statistics.loc[prod,'SAM_std'] = np.nanstd(SAM_sampled)
        statistics.loc[prod,'chi2_std'] = np.nanstd(chi2_sampled)

    # Set to NaN all columns not specified in stats_prod_spectral
    statistics[statistics.columns.difference(stats_prod_spectral)] = np.nan
    return statistics

# import xarray as xr
# import matplotlib.pyplot as plt

# path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/HyperCP_outputs/IDB/IDB_ThoMaS_HyperCP.nc'
#
# IDB = xr.open_dataset(path0, engine='netcdf4')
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

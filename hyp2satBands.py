import pandas as pd
import xarray as xr
from scipy import interpolate
import numpy as np
import os
import insitu2latLonTime as I2L

#%% weightedAverage
def weightedAverage(magnitude,weight):
    '''
    Compute weighted average

    Parameters
    ----------
    magnitude : array dimension N1x...xNnxM
        Magnitude that will be averaged using weights defined in weight
    weight : array dimension M
        weights (must be >0)

    Returns
    -------
    weightedAvg : array dimension N1x...xNn
        Weighted average
    '''
    S = np.dot((~ np.isnan(magnitude)),weight)
    weightedAvg = np.nansum(magnitude*weight,axis=-1)/S
    return weightedAvg
#%% hyp2satBands
def hyp2satBands(waveInp,spectraInp,platform,sensor,pathSRF):
    '''
    Converts hyperspectral magnitude RHOINP (dim=Mx...xL) defined at wavelengths WAVEINP (dim=L) to multispectral RHOOUT (dim=Mx...xLs) at bands from SENSOR, specified at SRFs files, found in PATHSRFS.
    OUTPUTS:
    WAVEBANDNOMINAL: Nominal wavelengths of bands (according to SRF files), dim=Ls
    WAVEBANDMEAN: Mean wavelength of SRF functions, dim=Ls
    RHOBAND: multispectral, dim=Mx...xLs
    '''

    # Sample inputs:

    # pathSRF = ''
    # sensor  = 'OLCI'
    # Wtest   = 2101
    # N       = 7
    # M       = 1
    # waveInp = np.linspace(400,2500,Wtest)
    # spectraInp = np.zeros((N,M,Wtest))
    # for n in range(N):
    #     for m in range(M):
    #         spectraInp[n,m,:]  = ((n/N)**2+M)*(np.sin(waveInp/1000))**2

    SRF = pd.read_csv(os.path.join(pathSRF,'SpectralResponse_%s_%s.csv' % (platform,sensor)),index_col='lambdas')

    waveSRF = np.array(SRF.index)
    waveInp = waveInp.flatten()

    # Assign zeros outside the range of input wavelengths within the range [200 - 5000]
    waveInp = np.insert(waveInp, 0,2*waveInp[ 0] - waveInp[ 1])
    waveInp = np.insert(waveInp, 0,200)
    waveInp = np.append(waveInp,2*waveInp[-1] - waveInp[-2])
    waveInp = np.append(waveInp,5000)
    spectraInp = np.insert(spectraInp,0,np.nan,axis=1)
    spectraInp = np.insert(spectraInp,0,np.nan,axis=1)
    spectraInp = np.insert(spectraInp,np.shape(spectraInp)[-1],np.nan,axis=-1)
    spectraInp = np.insert(spectraInp,np.shape(spectraInp)[-1],np.nan,axis=-1)

    intF = interpolate.interp1d(waveInp, spectraInp,fill_value=np.nan,axis=-1)
    spectraSRF = intF(waveSRF)

    B = len(SRF.columns)

    satBandNominal = np.array([float(w) for w in SRF.columns])
    satBandMean = np.zeros((B,1))

    spectraBandShape = [list(np.shape(spectraInp[...,0])),[B]]
    spectraBandShape = tuple([item for sublist in spectraBandShape for item in sublist])

    spectraSatBand = np.zeros(spectraBandShape)

    for bandNum, band in enumerate(SRF.columns, start=0):
        satBandMean[bandNum] = weightedAverage(waveSRF,SRF[band].values)
        spectraSatBand[...,bandNum ] = weightedAverage( spectraSRF,SRF[band].values)

    satBandNominal = satBandNominal.flatten()
    satBandMean = satBandMean.flatten()

    outOfRange = np.all(np.isnan(spectraSatBand),axis=0)
    satBandNominal = satBandNominal[~outOfRange]
    satBandMean    = satBandMean[~outOfRange]
    spectraSatBand = spectraSatBand[...,~outOfRange]

    return satBandNominal,satBandMean,spectraSatBand

def convolutionSpectralProds(DB,options,IDB_config):

    satellite_datasets = pd.read_csv(os.path.join(options['path_output'],'satellite_datasets.csv'))
    pathSRF = os.path.join(options['path_CODE_HOME'],'ANC','SRF')

    fields = list(DB.variables)

    for satSet,satVal in satellite_datasets.iterrows():
        platform = satVal['Platform']
        sensor   = satVal['Sensor']
        for field in fields:
            fieldRoot,_,_ = I2L.field2RootWaveSuffix(field,IDB_config)
            fieldConv = '%s_%s_%s' % (field, platform, sensor)
            fieldConvBands = '%s_%s_%s_bands' % (fieldRoot, platform, sensor)
            if (fieldRoot + '_bands' not in DB[field].dims) or (fieldConv in DB.variables):
                continue
            spectraBands = DB[fieldRoot + '_bands'].values
            spectra      = DB[field].values

            spectraBandsSatNominal, _, spectraConvoluted = hyp2satBands(spectraBands,spectra,platform,sensor,pathSRF)

            DB[fieldConv] = xr.DataArray(spectraConvoluted,
                                         dims = ('stations',fieldConvBands),
                                         coords = {'stations':DB.stations.values,
                                                   fieldConvBands :spectraBandsSatNominal})
            DB[fieldConv].attrs['units']     = DB[field].attrs['units']
            DB[fieldConv].attrs['long_name'] = DB[field].attrs['long_name'] + ' (convolution to %s/%s bands)' % (platform,sensor)
    return DB
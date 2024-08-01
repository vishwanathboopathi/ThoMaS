from scipy import interpolate
import xarray as xr
import numpy as np
import pandas as pd
import os
import configparser

import insitu2latLonTime as I2L
import workflow_common as wfc

'''
ThoMaS, step insitu, perform spectral matching steps (band shifting/convolution)

author: Juan Ignacio Gossn (EUMETSAT)
'''

def get_spectral_type(DB, hyper_thresh=8):
    '''
    For all spectral magnitudes inside DB, check whether hyper- or multispectral based on simple - questionable - test...
    Test:
    If maximum delta_lambda < hyper_thresh nm then hyperspectral
    :param DB: an xarray.DataArray, containing spectral quantities e.g. 'Rrs' with wavelengths reported in coordinates
               with suffix '_bands', e.g. 'Rrs_bands'.
    :param hyper_thresh: a number (optional, default=8 [nm]), indicating the threshold in [nm] used for the test.
    :return:
        spectral_quantities_type : dictionary. keys: detected spectral quantities inside DB. values: 'hyperspectral' or 'multispectral'
    '''

    # Initialize output
    spectral_quantities_type = {}

    # Detect all spectral quantities inside DB
    quantities_bands = {'_'.join(coord.split('_')[:-1]):DB[coord].values for coord in DB.coords if coord.endswith('_bands')}

    if 'Exact_Wavelength' in quantities_bands:
        del quantities_bands['Exact_Wavelength']

    # Perform multispectral vs. hyperspectral test for these quantities
    for quantity, quantity_bands in quantities_bands.items():
        # Very basic test to check whether hyperspectral, else multispectral:
        # if maximum wavelength difference between consecutive bands < hyper_thresh then hyperspectral...
        try:
            max_delta_lambda = np.max(np.abs(quantity_bands - np.roll(quantity_bands,1))[1:-1])
        except:
            max_delta_lambda = np.inf
        if max_delta_lambda < hyper_thresh:
            spectral_quantities_type[quantity] = 'hyperspectral'
        else:
            spectral_quantities_type[quantity] = 'multispectral'

    return spectral_quantities_type


def weightedAverage(magnitude,weight,OOBtolerance=0.05):
    '''
    Purpose: Compute weighted average
    :param magnitude: array dimension N1x...xNnxM. Magnitude that will be averaged using weights defined in weight
    :param weight: array dimension M, weights (must be >0)
    :param OOBtolerance: optional, a float, out-of-band tolerance. If weight (SRF) falls outside magnitude' domain
     by more than OOBtolerance, then retrieve NaN. default=0.05 (5%)
    :return:
        weightedAvg : array dimension N1x...xNn, Weighted average
    '''

    S0 = np.sum(weight)
    S  = np.dot((~ np.isnan(magnitude)),weight)

    weightedAvg = np.nansum(magnitude*weight,axis=-1)/S

    if weightedAvg.ndim ==  0:
        weightedAvg = np.array([weightedAvg])

    OOB = S < (1 - OOBtolerance) * S0
    weightedAvg[OOB] = np.nan

    if np.size(weightedAvg) == 1:
        weightedAvg = np.float64(weightedAvg)

    return weightedAvg

def hyp2satBands(waveInp,spectraInp,platform,sensor,pathANC,uncFlag=False):
    '''
    Purpose: Converts hyperspectral magnitude spectraInp (dim=Mx...xL) defined at wavelengths waveInp (dim=L) to
    multispectral spectraSatBand (dim=Mx...xLs) at bands from platform/sensor, specified at SRFs files, found in pathANC.
    :param waveInp: a numpy array, dim=L, input wavelengths.
    :param spectraInp: a numpy array, dim=Mx...xL, input spectra
    :param platform: a string, a platform tag (e.g. 'S3A')
    :param sensor: a string, a sensor tag (e.g. 'OLCI')
    :param pathANC: a string, path to SRFs
    :param uncFlag: a boolean (optional, default = False). If True, it will convolute systematic + random uncertainty as follows

    :return:
    satBandNominal: Nominal wavelengths of bands (according to SRF files), dim=Ls
    spectraSatBand: multispectral, dim=Mx...xLs
    convolution_fail: a np.array (dim N), flag-to-bit mapping
        e.g. of convolution_fail flags:
            outOfInsituRange_400.0: satellite nominal band 400 falls out of the insitu spectral range.
    convolution_fail_masks: bits associated to each flag
    convolution_fail_meanings: meanings associated to each flag
    '''

    # Read SRF
    SRFfile = os.path.join(pathANC,'SRF','SpectralResponse_%s_%s.csv' % (platform,sensor))
    try:
        SRF = pd.read_csv(SRFfile,index_col='lambdas')
    except:
        raise IOError('Problem reading SRFs from %s. Check path and SRF file format.' % SRFfile)

    # Nominal wavelengths
    waveSRF = np.array(SRF.index)

    # Check that waveInp is either (N,) or (N,1) np.array, Transform (N,1) to (N,) if needed
    if not ((type(waveInp)==np.ndarray) and np.all(waveInp == waveInp.flatten())):
        raise ValueError('waveInp should be a 1D numpy array vector')
    waveInp = waveInp.flatten()

    # Check that spectraInp is np.array with same first dimension as waveInp, Transform (N,) to (N,1) if needed
    if not ((type(spectraInp) == np.ndarray) and (np.shape(spectraInp)[-1] == len(waveInp))):
        raise ValueError('waveInp should be a (Mx%i) numpy array vector' % len(spectraInp))
    if spectraInp.ndim == 1:
        spectraInp = spectraInp.reshape(1,-1)

    # Assign zeros outside the range of input wavelengths within the range [200 - 5000]
    waveInp = np.insert(waveInp, 0,2*waveInp[ 0] - waveInp[ 1])
    waveInp = np.insert(waveInp, 0,200)
    waveInp = np.append(waveInp,2*waveInp[-1] - waveInp[-2])
    waveInp = np.append(waveInp,5000)
    spectraInp = np.insert(spectraInp,0,np.nan,axis=-1)
    spectraInp = np.insert(spectraInp,0,np.nan,axis=-1)
    spectraInp = np.insert(spectraInp,np.shape(spectraInp)[-1],np.nan,axis=-1)
    spectraInp = np.insert(spectraInp,np.shape(spectraInp)[-1],np.nan,axis=-1)

    # Interpolate
    intF = interpolate.interp1d(waveInp, spectraInp,fill_value=np.nan,axis=-1)
    spectraSRF = intF(waveSRF)

    # Initialise outputs
    B = len(SRF.columns)

    satBandNominal = np.array([float(w) for w in SRF.columns])
    satBandMean = np.zeros((B,1))

    spectraBandShape = [list(np.shape(spectraInp[...,0])),[B]]
    spectraBandShape = tuple([item for sublist in spectraBandShape for item in sublist])

    spectraSatBand = np.zeros(spectraBandShape)

    for bandNum, band in enumerate(SRF.columns, start=0):
        satBandMean[bandNum] = weightedAverage(waveSRF,SRF[band].values)
        # Standard convolution.
        # NB: if dealing with uncertainties, this is equivalent to the pure systematic case (discussed w/ NPL)
        spectraSatBand[..., bandNum] = weightedAverage(spectraSRF, SRF[band].values)
        # if uncFlag:
        #     # add random component to systematic (above) in quadrature
        #     unc_random = np.sqrt(weightedAverage( spectraSRF**2,SRF[band].values**2))
        #     # Addition in quadrature
        #     spectraSatBand[..., bandNum] = np.sqrt(spectraSatBand[..., bandNum]**2 + unc_random**2)

    satBandNominal = satBandNominal.flatten()
    # satBandMean = satBandMean.flatten()

    # If too many bands (>=64), skip this step... (PACE)
    if len(satBandNominal) >= 64:
        convolution_fail = None
        convolution_fail_masks = None
        convolution_fail_meanings = None
    else:
        # Flags to be raised if weightedAverage retrieves NaN, i.e. SRF or weight fucntion falls out of input (spectral)
        # range by more than OOBtolerance (default 5%)
        OOB = np.isnan(spectraSatBand)
        convolution_fail = np.zeros(spectraSatBand.shape[0],dtype='int64')
        convolution_fail_masks = []
        convolution_fail_meanings = ''
    
        for band_idx,band_wave in enumerate(satBandNominal):
            bit = 2**band_idx
            convolution_fail += bit*OOB[:,band_idx]
            convolution_fail_masks.append(bit)
            convolution_fail_meanings += 'outOfInsituRange_%s ' % band_wave
        convolution_fail_meanings = convolution_fail_meanings.strip()

    outOfRange = np.all(np.isnan(spectraSatBand),axis=0)
    satBandNominal = satBandNominal[~outOfRange]
    # satBandMean    = satBandMean[~outOfRange]
    spectraSatBand = spectraSatBand[...,~outOfRange]

    if not uncFlag:
        desc = 'convoluted'
    else:
        desc = 'convoluted - assuming systematic effects -'

    return satBandNominal,spectraSatBand, desc, convolution_fail, convolution_fail_masks, convolution_fail_meanings

def SRF2satBandMean(platform,sensor,pathANC):
    '''
    Purpose: Estimate mean wavelength of satellite band based on SRFs
    :param platform: a string, a platform tag (e.g. 'S3A')
    :param sensor: a string, a sensor tag (e.g. 'OLCI')
    :param pathANC: a string, path to SRFs
    :return:
    satBandNominal, numpy array, nominal wavelengths (columns in SRF file)
    satBandMean, numpy array, mean wavelengths (weighted by SRFs)
    '''

    # Read SRF file
    SRF = pd.read_csv(os.path.join(pathANC,'SRF','SpectralResponse_%s_%s.csv' % (platform,sensor)),index_col='lambdas')
    waveSRF = np.array(SRF.index)

    B = len(SRF.columns)

    satBandNominal = np.array([float(w) for w in SRF.columns])
    satBandMean = np.zeros((B, 1))
    for bandNum, band in enumerate(SRF.columns, start=0):
        satBandMean[bandNum] = weightedAverage(waveSRF,SRF[band].values)

    return satBandNominal,satBandMean

########################################################################################################################

def QAAv6(Rrs_bands_input,Rrs_input,params,pathWaterIOP):
    '''
    Purpose: Return IOPs following Quasi Analytic Algorithm, version 6 (Lee et. al 2002).
    :param Rrs_bands_input: a numpy array, input bands (dim L)
    :param Rrs_input: a numpy array, input Rrs (dim N1x...xNnxxL)
    :param params: parameters from Bricaud for inversion (see CODE_HOME/ANC)
    :param pathWaterIOP: path to ancillary pure water absorption and backscattering.
    :return:
    agRef: gelbstoff absorption at reference wavelength (dim N1x...xNn)
    aphRef: Phytoplankton at reference wavelength (dim N1x...xNn)
    bbpRef: Particle backscattering at reference wavelength (dim N1x...xNn)
    lambdaRef: Reference wavelength (dim N1x...xNn)
    S.values: ag spectral exponential decay (dim N1x...xNn)
    eta.values: bbp spectral potential/Angstrom decay (dim N1x...xNn)
    QAAv6_fail: True if any of the IOPs at lambdaRef is NaN,
        or if ag > a - aw (i.e. gelbstoff exceeds total - pure water absorption) at any band
    '''

    # Params to float
    for key, val in params.items():
        try:
            params[key] = float(val)
        except:
            pass

    # Extract required bands (the wave of these tags are specified ANC/QAAv6_aphBricaud.ini)
    bands = ['violet', 'blue', 'cyan', 'green', 'red']

    # Rrs: Taken from Rrs_input at the needed bands for inversion (violet, blue...)
    Rrs = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)

    # Rrs_bands: the bands from Rrs_bands_input that better fit the wavelengths associated to 'bands' (violet, blue...)
    Rrs_bands = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands,dtype='float64')

    # Populate Rrs and Rrs_bands before proceeding to inversion
    for band in bands:
        relatedWavelength = np.nanargmin(np.abs(Rrs_bands_input - params['lambda_' + band]),axis=1)
        relatedWavelength = [el+r*np.shape(Rrs_bands_input)[1] for r,el in enumerate(relatedWavelength)]
        Rrs_bands[band]  = np.take(Rrs_bands_input,relatedWavelength)
        waveDiff = np.abs(Rrs_bands[band] - params['lambda_' + band])
        bandLacking  = (waveDiff > params['waveDiffThresh']).values
        if 1 > np.sum(bandLacking)/len(bandLacking) > 0.10:
            print('WARNING: Inputted data lack needed %s band to calculate IOP inversion in more than 10% of the '
                  'inputted spectra: Maximum acceptable spectral distance to QAA %s band (%s nm) = %s nm.'
                          % (band, band, params['lambda_' + band], params['waveDiffThresh']))

        elif np.sum(bandLacking)/len(bandLacking) == 1:
            raise ValueError('Inputted data lack needed %s band to calculate IOP inversion for all spectra!' % band)

        # If band is "lacking", Rrs at that band is set to NaN
        Rrs.loc[~bandLacking,band] = np.take(Rrs_input,[rW for (bNotL,rW) in zip(~bandLacking,relatedWavelength) if bNotL])
        Rrs.loc[bandLacking,band]  = np.nan

        # If non-positive Rrs, then NaN
        Rrs[Rrs<=0] = np.nan

    # TEST
    # Rrs.loc[3,'red'] = np.nan
    # Rrs.loc[4,'red'] = 0.0016
    # Rrs.loc[5,'red'] = 0.0016

    #### Inversion: Steps followed from https://www.ioccg.org/groups/Software_OCA/QAA_v6_2014209.pdf

    # Step 1: Compute u and rrs from Rrs
    rrs = (Rrs/(params['Rrs2rrs0'] + params['Rrs2rrs1']*Rrs)).astype(float)

    u = (-params['g0'] + np.sqrt(params['g0']**2 + 4*params['g1']*rrs))/(2*params['g1'])

    # Steps 2 & 3: Deteremine a(lambda0) and bbp(lambda0)
    a   = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)
    bbp = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)
    lambda0 = pd.Series(index=range(Rrs_input.shape[0]),dtype='float64')

    # Read pure water IOPs and interpolate
    awLUT  = pd.read_csv(os.path.join(pathWaterIOP,'a_water.csv' ))
    bbwLUT = pd.read_csv(os.path.join(pathWaterIOP,'bb_water.csv')) # TBD

    aw  = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)
    bbw = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)

    for band in bands:
        aw[band]  = np.interp(Rrs_bands[band],awLUT[ 'Wavelength[nm]'],awLUT['a_w[m-1]'  ])
        bbw[band] = np.interp(Rrs_bands[band],bbwLUT['Wavelength[nm]'],bbwLUT['bb_w[m-1]'])

    lowRed  = (Rrs['red'] < params['Rrs_red_thresh']).values
    highRed = (Rrs['red'] >= params['Rrs_red_thresh']).values
    lambda0.loc[lowRed] = 'green'
    lambda0.loc[highRed] = 'red'

    # Low red branch
    chi = np.log10((rrs.loc[lowRed,'blue'] + rrs.loc[lowRed,'cyan'])/(rrs.loc[lowRed,'green'] + params['chi0']*(rrs.loc[lowRed,'red']/rrs.loc[lowRed,'cyan']*rrs.loc[lowRed,'red'])))
    a.loc[  lowRed,'green'] = aw.loc[ lowRed,'green'] + 10 ** (params['h0'] + params['h1']*chi + params['h2']*(chi**2))
    bbp.loc[lowRed,'green'] = u.loc[lowRed,'green']*a.loc[lowRed,'green']/(1-u.loc[lowRed,'green']) - bbw.loc[lowRed,'green']

    # High red branch
    a.loc[  highRed,'red'] = aw.loc[highRed,'red'] + params['a_highRed0'] * ((Rrs.loc[highRed,'red']/(Rrs.loc[highRed,'blue']+Rrs.loc[highRed,'cyan'])) ** params['a_highRed1'])
    bbp.loc[highRed,'red'] =  u.loc[highRed,'red']*a.loc[highRed,'red']/(1-u.loc[highRed,'red']) - bbw.loc[highRed,'red']

    # Step 4: determine eta (Angstrom exponent of bbp)
    eta = params['eta0']*(1 - params['eta1'] * np.exp(-params['eta2']*rrs['blue']/rrs['green']))

    # Step 5: get bbp at other bands
    bbp.loc[lowRed ,:] = (bbp.loc[lowRed ,'green'].values.flatten() * (Rrs_bands.loc[lowRed  ,'green'].values/Rrs_bands.loc[lowRed  ,:].values.T) ** eta.loc[lowRed ].values).T
    bbp.loc[highRed,:] = (bbp.loc[highRed,'red'  ].values.flatten() * (Rrs_bands.loc[highRed ,'red'  ].values/Rrs_bands.loc[highRed ,:].values.T) ** eta.loc[highRed].values).T

    # Step 6: get absorption at other bands
    a = (1-u)*(bbw+bbp)/u

    # Step 7&8: zeta, xi (a transformation of S), and S (spectral slope of adg)
    zeta = params['zeta0'] + params['zeta1']/(params['zeta2']+rrs['blue']/rrs['green'])
    S    = params['S0'   ] + params['S1'   ]/(params['S2'   ]+rrs['blue']/rrs['green'])
    xi = np.exp(S*(Rrs_bands['blue']-Rrs_bands['violet']))

    # Step 9 & 10: retreive components of absorption
    ag = pd.DataFrame(index=range(Rrs_input.shape[0]),columns=bands)
    ag['blue'] = ((a['violet'] - aw['violet']) - zeta*(a['blue'] - aw['blue']))/(xi-zeta)
    ag.loc[:,:] = (ag['blue'].values * np.exp(-(S.values)*(Rrs_bands.values.T - Rrs_bands['blue'].values))).T

    # Detect cases where gelbstoff + pure water absorption exceed total in any of the bands
    # (violet, blue, cyan, green, red), if this occurs set ag = a - aw
    ag_fail = (ag>a-aw).any(axis=1)
    ag[ag>a-aw] = (a-aw)[ag>a-aw]

    # Absorption of phytoplankton
    aph = a - ag - aw

    # Set "infinitesimal" negative values to 0
    # NB: This may arise as a consequence of catastrophic cancellation when ag is forced to match a-aw
    aph[aph<0] = 0

    # Output: Values ar reference wavelength
    agRef = ag[params['lambda_ref']].values.astype('float64')
    aphRef = aph[params['lambda_ref']].values.astype('float64')
    bbpRef = bbp[params['lambda_ref']].values.astype('float64')
    lambdaRef = Rrs_bands[params['lambda_ref']].values.astype('float64')

    QAAv6_fail = ag_fail | np.any(np.isnan(np.array([agRef, aphRef, bbpRef, lambdaRef])),axis=0)

    # TEST
    # agRef[QAAv6_fail] = np.nan
    # aphRef[QAAv6_fail] = np.nan

    return agRef,aphRef,bbpRef,lambdaRef,S.values,eta.values,QAAv6_fail

def IOPlambdaRef2RrsInpOut(spectraBandsInp,spectraBandsOut,agRef,aphRef,bbpRef,lambdaRef,S,eta,params,pathANC):
    '''
    Purpose: Get modelled Rrs (QAAv6) at input and output spectra

    :param spectraBandsInp: a numpy array, input spectral wavelengths (dim L1)
    :param spectraBandsOut: a numpy array, output spectral wavelengths (dim L2)
    :param agRef: a numpy array, gelbstoff absorption at reference wavelength (dim N)
    :param aphRef: a numpy array, phtyoplankton absorption at reference wavelength (dim N)
    :param bbpRef: a numpy array, particle backscattering at reference wavelength (dim N)
    :param lambdaRef: a numpy array, reference wavelength, (dim L)
    :param S: a numpy array, (dim N)
    :param eta: a numpy array, (dim N)
    :param params: a dictionary, parameters needed for model (from ANC/QAAv6_aphBricaud.ini)
    :param pathANC: a string, /full/path/to/ANC
    :return:
    RrsModelledInp: a numpy array, modelled Rrs from input bands, (dim NxL1)
    RrsModelledOut: a numpy array, modelled Rrs from output bands, (dim NxL2)
    '''

    # Number of stations
    Nstations = np.shape(spectraBandsInp)[0]
    spectraBandsOut = np.tile(spectraBandsOut.flatten(),(Nstations,1))

    # Read ancillary input aspectra (pure water IOPs + Bricaud's A & B coefficients)
    awLUT      = pd.read_csv(os.path.join(pathANC,'a_water.csv'))
    bbwLUT     = pd.read_csv(os.path.join(pathANC,'bb_water.csv'))
    AB_Bricaud = pd.read_csv(os.path.join(pathANC,'Bricaud_A_B.csv'))

    # Define inputted IOPs as functions of wavelength
    ag  = lambda agRef, S, l: (agRef * np.exp(-S * (l.T - lambdaRef))).T
    bbp = lambda bbpRef, eta, l: (bbpRef * ((lambdaRef/l.T) ** eta)).T
    aw  = lambda l: np.interp(l,awLUT['Wavelength[nm]'],awLUT['a_w[m-1]'])
    bbw = lambda l: np.interp(l,bbwLUT['Wavelength[nm]'],bbwLUT['bb_w[m-1]'])
    A_Bricaud = lambda l: np.interp(l,AB_Bricaud['Wavelength[nm]'],AB_Bricaud['A_Bricaud'])
    B_Bricaud = lambda l: np.interp(l,AB_Bricaud['Wavelength[nm]'],AB_Bricaud['B_Bricaud'])
    aph = lambda aphRef, l: A_Bricaud(l)*(((aphRef/A_Bricaud(lambdaRef)) ** ((1-B_Bricaud(l).T)/(1-B_Bricaud(lambdaRef)))).T)

    # single scattering albedo as a function of wavelength
    u = lambda agRef,S,bbpRef,eta,aphRef,l: (bbp(bbpRef,eta,l) + bbw(l))/(aw(l) + ag(agRef,S,l) + aph(aphRef,l) + bbp(bbpRef,eta,l) + bbw(l))

    # in water Rrs as a function of wavelength
    rrs = lambda agRef,S,bbpRef,eta,aphRef,g0,g1,l: g0*u(agRef,S,bbpRef,eta,aphRef,l) + g1*(u(agRef,S,bbpRef,eta,aphRef,l)**2)

    # Rrs as a function of wavelength
    Rrs = lambda agRef,S,bbpRef,eta,aphRef,g0,g1,Rrs2rrs0,Rrs2rrs1,l: Rrs2rrs0*rrs(agRef,S,bbpRef,eta,aphRef,g0,g1,l)/(1-Rrs2rrs1*rrs(agRef,S,bbpRef,eta,aphRef,g0,g1,l))

    # Rrs specified in the queried input and output bands
    RrsModelledInp = Rrs(agRef,S,bbpRef,eta,aphRef,params['g0'],params['g1'],params['Rrs2rrs0'],params['Rrs2rrs1'],spectraBandsInp)
    RrsModelledOut = Rrs(agRef,S,bbpRef,eta,aphRef,params['g0'],params['g1'],params['Rrs2rrs0'],params['Rrs2rrs1'],spectraBandsOut)

    return RrsModelledInp,RrsModelledOut

def bandShifting_main(RrsBandsExact,Rrs,platform,sensor,pathANC,bandShifting):
    '''
    Apply band shifting correction factors

    :param RrsBandsExact: a numpy array, reported input bands for Rrs (dim L)
    :param Rrs: a numpy array, inputted Rrs (dim NxL)
    :param platform: a string, a platform tag (e.g. S3A)
    :param sensor: a string, a sensor tag (e.g. OLCI)
    :param pathANC: a string, /full/path/to/ANC
    :param bandShifting: a string, tag associated to a particular bandShifting method
    :return:
    bandsSatNominal: a numpy array, nominal wavelengths of satellite (given by platform/sensor)
    RrsMatched: a numpy array, band-shifted Rrs (dim NxL)
    desc: a string, describing the band shifting procedure applied.
    bandShifting_fail: a np.array (dim N), flag-to-bit mapping:
        e.g. of band-shifting_fail flags:
            1) QAAv6_fail,
            2) sat band out of insitu range
    bandShifting_fail_masks: bits associated to each flag
    bandShifting_fail_meanings: meanings associated to each flag
    '''

    bandsSatNominal, bandsSatMean = SRF2satBandMean(platform, sensor, pathANC)

    if bandShifting == 'MelinSclep2015':
        params = wfc.config2options(os.path.join(pathANC, 'QAAv6_aphBricaud.ini'), sections=False)
        agRef,aphRef,bbpRef,lambdaRef,S,eta,QAAv6_fail = QAAv6(RrsBandsExact,Rrs,params,pathANC)
        RrsModelledInp,RrsModelledOut = IOPlambdaRef2RrsInpOut(RrsBandsExact,bandsSatMean,agRef,aphRef,bbpRef,lambdaRef,S,eta,params,pathANC)

        params['deltaBandsThresh0'] = 2
        params['deltaBandsThresh1'] = 20

        # Compute deltaBands (difference in nm between exact insitu and satellite mean bands) to check which are the
        # matching bands to perform band-shifting
        deltaBands = np.swapaxes(np.abs(np.subtract.outer(RrsBandsExact,bandsSatMean.flatten())),1,2)

        #  Matching bands
        match = np.empty(np.shape(deltaBands))
        match[:] = np.nan
        # If output band is closer than 'deltaBandsThresh0' to other band, then use that band
        match[deltaBands <= params['deltaBandsThresh0']] = 0
        # If output band is closer than 'deltaBandsThresh1' but farther than 'deltaBandsThresh0' to a set of bands, then choose those bands and interpolate
        match[(deltaBands <= params['deltaBandsThresh1']) & (deltaBands > params['deltaBandsThresh0'])] = 1

        # Initialise output
        Nstations = match.shape[0]
        NsatBands = match.shape[1]

        RrsMatched = np.empty((Nstations,NsatBands)); RrsMatched[:] = np.nan
        RrsOOB = np.zeros((Nstations,NsatBands),dtype=bool)

        # cond0: bands closer than 'deltaBandsThresh0' to other band
        # cond1: bands closer than 'deltaBandsThresh1' but farther than 'deltaBandsThresh0' to other band(s)
        cond0 = match == 0
        cond1 = match == 1

        # Loop instead of giant matrix operation to avoid large memory allocation crash!
        for station in range(Nstations):
            for satBand in range(NsatBands):
                bandShiftingFactorAllBands = np.divide.outer(RrsModelledOut[station,satBand], RrsModelledInp[station,:])
                # Set band-shifting factors to 1 if QAAv6 failed (only when not-NaN...)
                if QAAv6_fail[station]:
                    bandShiftingFactorAllBands[~np.isnan(bandShiftingFactorAllBands)] = 1
                x0 = bandsSatMean[satBand].astype('float64')
                xp0 = RrsBandsExact[station,cond0[station,satBand,:]].astype('float64')
                fp0 = bandShiftingFactorAllBands[cond0[station,satBand,:]].astype('float64') * Rrs[station,cond0[station,satBand,:]]
                try:
                    RrsMatched[station,satBand] = np.interp(x0,xp0,fp0)
                except:
                    try:
                        xp1 = RrsBandsExact[station, cond1[station, satBand, :]].astype('float64')
                        fp1 = bandShiftingFactorAllBands[cond1[station, satBand, :]].astype('float64') * Rrs[station,cond1[station,satBand,:]]
                        RrsMatched[station,satBand] = np.interp(x0,xp1,fp1)
                    except:
                        RrsMatched[station, satBand] = np.nan
                        RrsOOB[station, satBand] = True


        desc = 'band-shifted using Melin & Sclep 2015 approach'

        if len(bandsSatNominal) >= 64:
            bandShifting_fail = None
            bandShifting_fail_masks = None
            bandShifting_fail_meanings = None
        else:

            # bandShifting flag
            bandShifting_fail = np.zeros((Nstations),dtype='int64')
            bandShifting_fail_masks = []
            bandShifting_fail_meanings = ''
    
            # QAAv6_fail
            bandShifting_fail_masks.append(1)
            bandShifting_fail_meanings += 'QAAv6_fail '
            bandShifting_fail = bandShifting_fail + QAAv6_fail
    
            # Satellite bands out of insitu spectral range
            for satBand,bandSatNominal in enumerate(bandsSatNominal):
                bit = 2**(satBand+1) # First bit is QAAv6_fail
                bandShifting_fail_masks.append(bit)
                bandShifting_fail_meanings += 'outOfInSituRange_%s ' % bandSatNominal
                bandShifting_fail = bandShifting_fail + bit*RrsOOB[:, satBand]
            bandShifting_fail_meanings = bandShifting_fail_meanings.strip()
    else:
        raise ValueError('Band shifting option %s not supported!' % bandShifting)

    return bandsSatNominal, RrsMatched, desc, bandShifting_fail, bandShifting_fail_masks, bandShifting_fail_meanings

#######################################################################################################################

def insitu2satellite_spectralMatching_main(DB,options):
    '''
    Purpose: Apply corresponding spectral matching procedure to make insitu comparable to satellite (convolution, band shifting)

    :param DB: an xarray dataset, containing all the relevant insitu information...
    :param options: dictionary, containing the info of config_file.ini.
    :return:
    DB, an xarray dataset, updated
    '''

    # IDB will be filled with all convoluted band shifted Rrs's from all the platform/sensors detailed in satellite_datasets.csv
    satellite_datasets = wfc.read_satellite_datasets(options['path_output'])

    # Read ancillary
    pathANC = os.path.join(options['path_CODE_HOME'],'ANC')

    # simple test to check whether hyperspectral or multispectral
    # if hyperspectral = standard convolution.
    # if multispectral = band-shifting
    spectral_quantities_type = get_spectral_type(DB)

    for quantity, type in spectral_quantities_type.items():

        # Avoid doing convolution of Rrs directly if hyperspectral Ed and Lw (or Lwex) are reported,
        # following recommendation by Burggraaff 2020. Division Lw/Ed will be done afteward, as well as propagation of
        # uncertainties.
        if quantity == 'Rrs' and type == 'hyperspectral' and 'Ed' in DB and ('Lw' in DB or 'Lwex' in DB):
            continue

        bandsNominalUnmatched = DB['%s_bands' % quantity].values
        quantityUnmatched = DB[quantity].values
        units = DB[quantity].attrs['units']
        long_name = DB[quantity].attrs['long_name']
        if '%s_unc' % quantity in DB:
            quantityUncUnmatched = DB['%s_unc' % quantity].values
            long_name_unc = DB['%s_unc' % quantity].attrs['long_name']
            uncReported = True
        else:
            uncReported = False

        # iterate over platforms/sensors
        for satSet,satVal in satellite_datasets.iterrows():
            platform = satVal['Platform']
            sensor   = satVal['Sensor']

            if type == 'hyperspectral':

                bandsSatNominal, quantityMatched, desc, specMatchFail, specMatchFail_masks, specMatchFail_meanings = hyp2satBands(bandsNominalUnmatched, quantityUnmatched, platform, sensor, pathANC)

                # Propagate uncertainty
                if uncReported:
                    _, quantityUncMatched, descUnc, _, _, _ = hyp2satBands(bandsNominalUnmatched, quantityUncUnmatched, platform, sensor, pathANC, uncFlag=True)
            elif type == 'multispectral' and quantity == 'Rrs':
                # --> quantityUnmatched = Rrs

                # Propagation of uncertainty through band-shifting not developed so far...
                descUnc = None

                bandShifting = options['insitu_bandShifting']

                if 'Exact_Wavelength' in DB:
                    RrsBandsExact = DB['Exact_Wavelength'].values
                else:
                    RrsBandsExact = bandsNominalUnmatched * np.ones(np.shape(DB[quantity].values))

                bandsSatNominal, quantityMatched, desc, specMatchFail, specMatchFail_masks, specMatchFail_meanings = bandShifting_main(RrsBandsExact, quantityUnmatched, platform,sensor, pathANC, bandShifting)

            else:
                print('Spectral matching not supported for %s %s, skipping...' % (type,quantity))
                desc = None

            # Writing spectrally-matched 'quantity' to DB

            # If no spectral matching performed, then skip
            if not desc:
                continue

            quantitySat = '%s_%s_%s' % (quantity, platform, sensor)
            quantitySatBands = quantitySat + '_bands'

            DB[quantitySat] = xr.DataArray(quantityMatched,
                                           dims = ('stations',quantitySatBands),
                                           coords = {'stations':DB.stations.values,quantitySatBands:bandsSatNominal})
            DB[quantitySat].attrs['units']     = units
            DB[quantitySat].attrs['long_name'] = '%s (%s to %s/%s bands)' % (long_name, desc,platform,sensor)

            if uncReported and descUnc:
                # Writing spectrally-matched uncertainty of 'quantity' to DB
                # NB: It is assumed that uncertainties are reported in the same spectral bands as the measurand
                #     and that they are absolute - same units as original measurand or "quantity" - concomitant with
                #     SeaBASS definition of '_unc' suffix.
                #     Additionally, spectral matching failure flag is assumed identical to the spectral matching failure
                #     flag of the original measurand or "quantity".
                quantityUncSat = '%s_unc_%s_%s' % (quantity, platform, sensor)

                DB[quantityUncSat] = xr.DataArray(quantityUncMatched,
                                               dims=('stations', quantitySatBands),
                                               coords={'stations': DB.stations.values, quantitySatBands: bandsSatNominal})
                DB[quantityUncSat].attrs['units'] = units
                DB[quantityUncSat].attrs['long_name'] = '%s (%s to %s/%s bands)' % (long_name_unc, descUnc, platform, sensor)

            if not specMatchFail is None:
                # Spectral matching fail flag
                DB['%s_spectralMatchingFail' % quantitySat] = xr.DataArray(specMatchFail,
                                                          dims=('stations'),
                                                          coords={'stations': DB.stations.values}).astype('uint64')
                DB['%s_spectralMatchingFail' % quantitySat].attrs['flags_masks'] = specMatchFail_masks
                DB['%s_spectralMatchingFail' % quantitySat].attrs['flags_meanings'] = specMatchFail_meanings

    # Obtaining Rrs from Ed and Lwex (or Lw) - in case these are explicitly reported. This follows recommendation by
    # Burggraaff 2020
    for satSet, satVal in satellite_datasets.iterrows():
        platform = satVal['Platform']
        sensor = satVal['Sensor']

        RrsSat  = 'Rrs_%s_%s'  % (platform, sensor)
        RrsSatBands = RrsSat + '_bands'

        LwexSat = 'Lwex_%s_%s' % (platform, sensor)
        LwSat   = 'Lw_%s_%s'   % (platform, sensor)
        EdSat   = 'Ed_%s_%s'   % (platform, sensor)

        if (RrsSat not in DB) and (EdSat in DB) and (LwexSat in DB or LwSat in DB):
            if LwexSat in DB:
                LwXSat = LwexSat
            elif LwSat in DB:
                LwXSat = LwSat
            Rrs = DB[LwXSat].values/DB[EdSat].values
            DB[RrsSat] = xr.DataArray(Rrs,
                                     dims=('stations', RrsSatBands),
                                     coords={'stations': DB.stations.values,
                                             RrsSatBands: DB[EdSat + '_bands'].values})
            DB[RrsSat].attrs['units'] = 'sr-1'
            DB[RrsSat].attrs['long_name'] = 'Remote-sensing reflectance (spectrally-matched to %s/%s bands)' % (platform,sensor)

            if not specMatchFail is None:
                # Rrs: spectral matching flag: all bits that are ON in LwXSat_spectralMatchingFail OR EdSat_spectralMatchingFail
                RrsSpecMatchFail = DB[LwXSat + '_spectralMatchingFail'].values | DB[LwXSat + '_spectralMatchingFail'].values
                DB['Rrs_spectralMatchingFail'] = xr.DataArray(RrsSpecMatchFail,
                                                              dims=('stations'),
                                                              coords={'stations': DB.stations.values}).astype('uint64')
                DB['Rrs_spectralMatchingFail'].attrs['flags_masks'] = specMatchFail_masks
                DB['Rrs_spectralMatchingFail'].attrs['flags_meanings'] = specMatchFail_meanings

            # Uncertainty (assuming no correlation between Ed and Lw...)
            RrsUncSat = 'Rrs_unc_%s_%s' % (platform, sensor)
            LwXUncSat = 'Lwex_unc_%s_%s' % (platform, sensor)
            EdUncSat = 'Ed_unc_%s_%s' % (platform, sensor)

            # TEST
            # DB[LwXUncSat] = DB[LwXSat]*0.1
            # DB[EdUncSat] = DB[EdSat]*0.1

            if EdUncSat in DB and LwXUncSat in DB:
                RrsUnc = DB[RrsSat].values*np.sqrt((DB[LwXUncSat].values/DB[LwXSat].values)**2 +
                                                      (DB[EdUncSat].values/DB[EdSat].values)**2)
                DB[RrsUncSat] = xr.DataArray(RrsUnc,
                                              dims=('stations'),
                                              coords={'stations': DB.stations.values}).astype('uint64')
                DB[RrsUncSat].attrs['units'] = 'sr-1'
                DB[RrsUncSat].attrs['long_name'] = 'Accumulated estimate of standard uncertainty (k=1) of Rrs'


    return DB

# # TEST
# pathWaterIOP = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC'
#
# path = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET/IDB/IDB_TestSet.nc'
#
# IDB = xr.open_dataset(path, engine='netcdf4')
#
# Rrs_input = IDB['Rrs'].values
# Rrs_bands_input = IDB['Rrs_bands'].values
#
# params = {}

#
#
# pathWaterIOP = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC'

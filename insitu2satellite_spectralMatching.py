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

def hyp2satBands(waveInp,spectraInp,platform,sensor,pathANC):
    '''
    Purpose: Converts hyperspectral magnitude spectraInp (dim=Mx...xL) defined at wavelengths waveInp (dim=L) to
    multispectral spectraSatBand (dim=Mx...xLs) at bands from platform/sensor, specified at SRFs files, found in pathANC.
    :param waveInp: a numpy array, dim=L, input wavelengths.
    :param spectraInp: a numpy array, dim=Mx...xL, input spectra
    :param platform: a string, a platform tag (e.g. 'S3A')
    :param sensor: a string, a sensor tag (e.g. 'OLCI')
    :param pathANC: a string, path to SRFs
    :return:
    satBandNominal: Nominal wavelengths of bands (according to SRF files), dim=Ls
    spectraSatBand: multispectral, dim=Mx...xLs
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
        spectraSatBand[...,bandNum ] = weightedAverage( spectraSRF,SRF[band].values)

    satBandNominal = satBandNominal.flatten()
    satBandMean = satBandMean.flatten()

    outOfRange = np.all(np.isnan(spectraSatBand),axis=0)
    satBandNominal = satBandNominal[~outOfRange]
    satBandMean    = satBandMean[~outOfRange]
    spectraSatBand = spectraSatBand[...,~outOfRange]

    desc = 'Convoluted'

    return satBandNominal,spectraSatBand, desc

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

    # Detect cases where gelbstoff + water absorption exceed total, then set to NaN
    ag[ag>a-aw] = np.nan

    # Absorption of phytoplankton
    aph = a - ag - aw

    # Output: Values ar reference wavelength
    agRef = ag[params['lambda_ref']].values
    aphRef = aph[params['lambda_ref']].values
    bbpRef = bbp[params['lambda_ref']].values
    lambdaRef = Rrs_bands[params['lambda_ref']].values

    return agRef,aphRef,bbpRef,lambdaRef,S.values,eta.values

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
    '''

    bandsSatNominal, bandsSatMean = SRF2satBandMean(platform, sensor, pathANC)

    if bandShifting == 'MelinSclep2015':
        params = wfc.config2options(os.path.join(pathANC, 'QAAv6_aphBricaud.ini'), sections=False)
        agRef,aphRef,bbpRef,lambdaRef,S,eta = QAAv6(RrsBandsExact,Rrs,params,pathANC)
        RrsModelledInp,RrsModelledOut = IOPlambdaRef2RrsInpOut(RrsBandsExact,bandsSatMean,agRef,aphRef,bbpRef,lambdaRef,S,eta,params,pathANC)

        params['deltaBandsThresh0'] = 2
        params['deltaBandsThresh1'] = 20

        deltaBands = np.swapaxes(np.abs(np.subtract.outer(RrsBandsExact,bandsSatMean.flatten())),1,2)

        #  Matching bands
        match = np.empty(np.shape(deltaBands))
        match[:] = np.nan
        # If output band is closer than 'deltaBandsThresh0' to other band, then use that band
        match[deltaBands <= params['deltaBandsThresh0']] = 0
        # If output band is closer than 'deltaBandsThresh1' but farther than 'deltaBandsThresh0' to a set of bands, then choose those bands and interpolate
        match[(deltaBands <= params['deltaBandsThresh1']) & (deltaBands > params['deltaBandsThresh0'])] = 1

        # Initialise otput
        Nstations = match.shape[0]
        NsatBands = match.shape[1]

        RrsMatched = np.empty((Nstations,NsatBands)); RrsMatched[:] = np.nan

        # cond0: bands closer than 'deltaBandsThresh0' to other band
        # cond1: bands closer than 'deltaBandsThresh1' but farther than 'deltaBandsThresh0' to other band(s)
        cond0 = match == 0
        cond1 = match == 1

        # Loop instead of giant matrix operation to avoid large memory allocation crash!
        for station in range(Nstations):
            for satBand in range(NsatBands):
                bandShiftingFactorAllBands = np.divide.outer(RrsModelledOut[station,satBand], RrsModelledInp[station,:])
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


        desc = 'Shifted (using Melin & Sclep 2015 approach)'
    else:
        raise ValueError('Band shifting option %s not supported!' % bandShifting)

    return bandsSatNominal, RrsMatched, desc

#######################################################################################################################

def insitu2satellite_spectralMatching_main(DB,options,wavelength_option):
    '''
    Purpose: Apply corresponding spectral matching procedure to make insitu comparable to satellite (convolution, band shifting)

    :param DB: an xarray dataset, containing all the relevant insitu information...
    :param options: dictionary, containing the info of config_file.ini.
    :param wavelength_option: a string, either multispectral or hyperspectral
    :return:
    DB, an xarray dataset, updated
    '''

    # IDB will be filled with all convoluted band shifted Rrs's from all the platform/sensors detailed in satellite_datasets.csv
    satellite_datasets = pd.read_csv(os.path.join(options['path_output'],'satellite_datasets.csv'))

    # Read ancillary
    pathANC = os.path.join(options['path_CODE_HOME'],'ANC')

    # fields from the inputted dataset
    fields = [field for field in list(DB.variables) if field not in list(DB.indexes)]

    # iterate over satellite dataset rows
    for satSet,satVal in satellite_datasets.iterrows():
        platform = satVal['Platform']
        sensor   = satVal['Sensor']

        RrsSat = 'Rrs_%s_%s' % (platform,sensor)
        RrsSatBands = RrsSat + '_bands'

        # if multispectral, go directly to band shifting
        if wavelength_option == 'multispectral':
            if 'Rrs' in fields:
                Rrs = DB['Rrs'].values
                RrsBandsNominal = DB['Rrs_bands'].values
                if 'Exact_Wavelength' in fields:
                    RrsBandsExact = DB['Exact_Wavelength'].values
                else:
                    raise ValueError('Still not supported.')

                if 'insitu_bandShifting' not in options:
                    options['insitu_bandShifting'] = 'MelinSclep2015'

                bandShifting = options['insitu_bandShifting']
                bandsSatNominal, RrsMatched, desc = bandShifting_main(RrsBandsExact, Rrs, platform,sensor, pathANC, bandShifting)
            else:
                raise ValueError('Rrs should be reported in the SeaBASS/OCDB file if wavelength_option=multispectral in header.')
        # if hyperspectral, convolution, then (TODO) band shifting from mean to nominal SRF
        elif wavelength_option == 'hyperspectral':
            if 'Rrs' not in fields:
                if 'Lwex' in fields:
                    LwXstr = 'Lwex'
                elif 'Lw' in fields:
                    LwXstr = 'Lw'
                else:
                    raise ValueError('Either Lw or Lwex should be reported in SeaBASS/OCDB file '
                                     'if wavelength_option=hyperspectral in header and Rrs is not reported')
                LwX = DB[LwXstr].values
                LwXbandsNominal = DB[LwXstr + '_bands'].values

                bandsSatNominal, LwXmatched, desc = hyp2satBands(LwXbandsNominal, LwX, platform, sensor, pathANC)

                if 'Ed' not in fields:
                    raise ValueError('Ed should be reported in SeaBASS/OCDB file '
                                     'if wavelength_option=hyperspectral in header and Rrs is not reported')
                Ed   = DB['Ed'].values
                EdBandsNominal = DB['Ed_bands'].values
                bandsSatNominal, EdMatched, desc = hyp2satBands(EdBandsNominal, Ed, platform, sensor, pathANC)

                RrsMatched = LwXmatched/EdMatched
            else:
                Rrs   = DB['Rrs'].values
                RrsBandsNominal = DB['Rrs_bands'].values
                bandsSatNominal, RrsMatched, desc = hyp2satBands(RrsBandsNominal, Rrs, platform, sensor, pathANC)
        else:
            raise ValueError('wavelength_option should be either multispectral or hyperspectral, %s instead' % wavelength_option)

        DB[RrsSat] = xr.DataArray(RrsMatched,dims = ('stations',RrsSatBands),
                                           coords = {'stations':DB.stations.values,RrsSatBands :bandsSatNominal})
        DB[RrsSat].attrs['units']     = 'sr-1'
        DB[RrsSat].attrs['long_name'] = 'Remote-sensing reflectance (%s to %s/%s bands)' % (desc,platform,sensor)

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

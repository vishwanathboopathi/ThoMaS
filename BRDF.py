import os
import glob
import xarray as xr
import numpy as np
from scipy.interpolate import RegularGridInterpolator
np.seterr(divide='ignore', invalid='ignore')

import workflow_common as wfc
'''
BRDF Correction module. Check description of function ApplyBRDF for details.

author: Juan Ignacio Gossn (EUMETSAT)
'''

def getPathADF(platform,sensor,path_CODE_HOME):
    '''
    Get path of ADF (Auxiliary Data File) that contains LUTs for BRDF inversion.

    :param platform: a string. Currently supported: 'S3A', 'S3B'
    :param sensor: a string. Currently supported: 'OLCI'
    :param path_CODE_HOME: a string: /full/path/to/code/home (where directory /ANC/ADF is placed storing the required ADF)
    :return:
    pathADF: a string, /full/path/to/requested/ADF
    '''

    if (platform in ['S3A','S3B']) and (sensor == 'OLCI'):
        OCPtag = 'OL_2_OCP_AX'
    else:
        raise ValueError('Platform "%s" not supported' % platform)

    pathADF = glob.glob(os.path.join(path_CODE_HOME,'ANC','ADF','%s_%s*' % (platform,OCPtag),OCPtag + '.nc'))
    if len(pathADF) != 1:
        raise IOError('Missing or multiple ADF file(s) for platform %s and sensor %s. Check %s/ANC/ADF' % (platform,sensor,path_CODE_HOME))
    pathADF = pathADF[0]

    return pathADF

def removeRedundantDimensions(inputParameterGrid,LUT):
    '''
    Remove redundant dimension from inputParameterGrid and LUT (see explanation after definition of input parameters).
    :param inputParameterGrid: tuple containing np.arrays sizes N1,N2,...,Nn of the dependencies of LUT
    :param LUT: np.array, size (N1xN2x...xNn)

    Suppose input parameter "5" is redundant, i.e. N5=1, then this parameter will be removed from inputParameterGrid
    (now size N1,N2,...,N4,N6,...,Nn) and also sliced from LUT (now size N1xN2x...xN4xN6...xNn)

    :return:
    inputParameterGrid, same as input inputParameterGrid but without redundant inputs
    LUT, same as input LUT, but sliced in redundant dimensions
    nonRedundantDims, a list of non-redundant dimensions (integer-indexed following original order in LUT and inputParameterGrid)
    '''

    # Check that everything is initially aligned in terms of dimensions:
    inputParameterGridDims = tuple([len(inpParam) for inpParam in inputParameterGrid])
    try:
        assert(np.shape(LUT) == inputParameterGridDims)
    except:
        raise ValueError('LUT dimensions %s should correpond with the inputParameterGrid dimensions %s' % (np.shape(LUT),inputParameterGridDims))

    nonRedundantDims = [idx for (idx,dim) in enumerate(inputParameterGrid) if len(dim) > 1]
    inputParameterGrid = tuple(parameter for p0,parameter in enumerate(inputParameterGrid) if p0 in nonRedundantDims)
    LUT = np.squeeze(LUT)

    return inputParameterGrid,LUT,nonRedundantDims

def Morel2002singleIteration(I, Rgoth, foq, OC4MEcoeff):
    '''
    Purpose: 1) Compute one iteration to get Morel (M02) BRDF factors by linear interpolation over gothic R and f/Q LUTs (obtained from ADF file).
    2) Update log10-chlorophyll using corrected remote-sensing reflectance and OC4ME.
    The outputted BRDF factors are intermediate since MO2 is an iterative process.

    :param I: a dictionary of input numpy arrays (see function ApplyBRDF).
    :param Rgoth: a dictionary with R gothic LUT.
        Dependencies of Rgoth:
            pza: point zenith angle (oza after application of Snell's law when propagating from air to water)
            wind: wind speed at surface (m/s)
    :param foq:
        Dependencies of foq:
        bands: in wavelengths (if wavelengths from input are missing, BRDF factors = 1 for that input band)
        sza
        pza
        raa: relative azimuth angle
        wind
        aot: aerosol optical thickness @ 865 nm TODO check wavelength
        log_chl: log_10(chl[mg.m-3])
    :param OC4MEcoeff:
        Coefficients for OC4ME inversion log_10(CHL) = sum_k=1..5 OC4MEcoeff[k]*log_10(R)^k, R = max(Rrs[blue,cyan,green])/Rrs[yellow]
    :return:
    I: Modified inputs (log_chl = OC4ME(Rrs*BRDF))
    BRDFfactors1Iter: M02 BRDF factors (same shape as I['Rrs'] = N1x...xNnxNlambda) for a single iteration
    TODO epsilon
    '''

    shapeInp = np.shape(I['sza'])

    # clip inputs I out-of-range for Rgoth to nearest neighbor in Rgoth dependency ranges
    for key in I.keys():
        if key in Rgoth:
            I[key] = np.clip(I[key], float(Rgoth[key].min()), float(Rgoth[key].max()))

    Rgoth['arg'] = np.stack((I['pza'], I['wind']), axis=-1)
    Rgoth['arg0'] = np.zeros(Rgoth['arg'].shape)

    # Remove redundant dimension (e.g. if Rgoth['wind'] only takes 1 value) to circumvent bug in RegularGridInterpolator
    RgothInput, RgothLUT, nonRedundantDims = removeRedundantDimensions((Rgoth['pza'], Rgoth['wind']),
                                                                             Rgoth['LUT'].values)
    Rgoth['int'] = RegularGridInterpolator(RgothInput, RgothLUT, method='linear', bounds_error=False,
                                           fill_value=None)
    Rgoth['coeff0'] = Rgoth['int'](Rgoth['arg0'][..., nonRedundantDims])
    Rgoth['coeff'] = Rgoth['int'](Rgoth['arg'][..., nonRedundantDims])

    # clip inputs I out-of-range for foq to nearest neighbor in foq dependency ranges
    for key in I.keys():
        if key in foq:
            I[key] = np.clip(I[key], float(foq[key].min()), float(foq[key].max()))

    # Stack all inputs
    foq['arg'] = np.stack((I['sza'], I['pza'], I['raa'], I['wind'], I['aot'], I['log_chl']), axis=-1) # Inputs, actual geometry
    foq['arg0'] = foq['arg'].copy()
    foq['arg0'][..., :3] = 0 # Inputs, normalised geometry, SZA=PZA=RAA=0
    foq['int'] = {}
    foq['coeff0'] = {}
    foq['coeff'] = {}

    # Remove redundant dimension (e.g. if foq['aot'] only takes 1 value) to circumvent bug in RegularGridInterpolatorf
    foqInput, foqLUT, nonRedundantDims = removeRedundantDimensions(
        (foq['bands'], foq['sza'], foq['pza'], foq['raa'], foq['wind'], foq['aot'], foq['log_chl']), foq['LUT'])

    # Obtain f/Q at both actual and normalised geometry for each band.
    foqInputWave = foqInput[1:] # Remove bands/wavelengths from dependencies
    nonRedundantDimsWave = [ndim - 1 for ndim in nonRedundantDims if ndim!=0] # Remove bands/wavelengths from non-redundant dimensions
    for wavelength in foq['bands']:
        foqLUTwave = foqLUT.sel({'wavelengths_FOQ': wavelength})[:].values # Slice LUT on wavelength dimension
        foq['int'][wavelength] = RegularGridInterpolator(foqInputWave, foqLUTwave, method='linear',
                                                         bounds_error=False, fill_value=None)
        foq['coeff0'][wavelength] = foq['int'][wavelength](foq['arg0'][..., nonRedundantDimsWave])
        foq['coeff'][wavelength] = foq['int'][wavelength](foq['arg'][..., nonRedundantDimsWave])

    # BRDF normalisation factor (=1 if band not appearing in f/Q LUT)
    BRDFfactors1Iter = np.ma.array(np.ones(np.shape(I['Rrs'])), mask=False)
    for w0, wavelength in enumerate(I['wavelengths']):
        if wavelength in foq['bands']:
            BRDFfactors1Iter[..., w0] = BRDFfactors1Iter[..., w0] * Rgoth['coeff0'] * foq['coeff0'][wavelength] / (Rgoth['coeff'] * foq['coeff'][wavelength])

    #  Update Rrs and compute new chlorophyll with OC4ME:
    Rrs_chlor = I['Rrs'] * BRDFfactors1Iter

    # Compute log10(CHL) using OC4ME:
    OC4MEwaveNominal = {'blue': 442.5,'cyan': 490,'green': 510,'yellow': 560}
    deltaLambdaTolerance = 2 # If not exactly coincidental with nominal wavelengths of sensor, will accept nominal
    # wavelengths within a range of 4 nm centred at the values in OC4MEwaveNominal for blue, cyan, green and yellow.

    OC4MEwaveNominalSensor = {}
    for color,wave in OC4MEwaveNominal.items():
        waveSat = np.abs(I['wavelengths'] - wave)<=deltaLambdaTolerance
        if np.sum(waveSat) < 1:
            raise ValueError('No nominal sensor wavelength found within [%s-%s;%s+%s] nm' % (wave,deltaLambdaTolerance,wave,deltaLambdaTolerance))
        if np.sum(waveSat) > 1:
            raise ValueError('Multiple sensor wavelengths found within [%s-%s;%s+%s] nm. Resolve which to chose before proceding?' % (wave,deltaLambdaTolerance,wave,deltaLambdaTolerance))
        OC4MEwaveNominalSensor[color] = I['wavelengths'][waveSat][0]

    # Negative values not useful for OC4ME: set to nan
    # I['Rrs'][I['Rrs']<0] = np.nan

    #  Cache necessary bands with generic tags (colours, given that nominal wavelengths may change between sensors)
    OC4ME_Rrs = {color:Rrs_chlor[..., np.where(I['wavelengths'] == OC4MEwaveNominalSensor[color])[0][0]] for color in OC4MEwaveNominalSensor}

    OC4MElog10R = np.log10(np.max([OC4ME_Rrs['blue'],OC4ME_Rrs['cyan'],OC4ME_Rrs['green']],axis=0)/OC4ME_Rrs['yellow'])

    # Apply OC4ME 5-degree polynomial
    I['log_chl'] = np.zeros(shapeInp)
    for k,Ak in enumerate(OC4MEcoeff):
         I['log_chl'] += Ak*(OC4MElog10R**k)

    return I,BRDFfactors1Iter

def ApplyBRDF(I,BRDF_correction,pathADF):
    '''
    Purpose: Apply BRDF over directional (non-BRDF-corrected) Rrs. This function takes look up tables for each BRDF scheme
    (by 15.02.2023 only Morel et al. 2002 "M02" supported) from ADF (Auxilliary Data Files) files (only available for
    S3OLCI A & B by 15.02.2023)
    :param I: a dictionary of numpy arrays. It shall contain at least:
        sza (solar zenith angle, degrees from zenith), any shape N1x...xNm
        oza (observing zenith angle, degrees from zenith), any shape N1x...xNm (same as sza)
        raa (relative azimuth angle, degrees), any shape N1x...xNm (same as sza) TODO confirm geometry definition!
            or alternatively saa (solar) and oaa (observing) azimuth angles --> raa will be computed from oaa and saa
        wind (wind speed at surface, m/s)
            or alternatively windx (zonal) and windy (meridional) wind speeds --> wind will be computed from wind
        aot (aerosol optical thickness @ 865 nm), any shape N1x...xNm (same as sza) TODO check wavelength!
        wavelength, vector of wavelengths (nm), shape Nlambdax1
        Rrs (Remote Sensing Reflectance), any shape N1x...xNmxNlambda (same as sza but with additional wavelength dimension)
    :param BRDF_correction: a string, indicating the BRDF scheme to be applied:
        Currently supported (by 15.02.2023):
            M02, Morel, Antoine and Gentili 2002 TODO, add additional specifications..
    :param pathADF: a string, /full/path/to/ADF file, sensor- and platform- specific.
        Currently supported (by 15.02.2023):
            platforms: S3A and S3B, sensor: OLCI.

    :return:
    I: a dictionary of numpy arrays. Same as before but modified after BRDF correction:
        1) I['Rrs'] --> I['Rrs']*BRDFfactors
        2) Other by-products yielded by the correction, e.g. for M02, I['log_chl'] after the pre-defined number of
        iterations (=3 in current ADF)
    BRDFfactors: a numpy array, size N1x...xNmxNlambda (same as I['Rrs']) with the resulting BRDF factors.
        NB: in the case of iterative processes (e.g. MO2), these are the cumulative factors, such that
        I['Rrs']/BRDFfactors retrieves the non-corrected Rrs.
    '''

    #  Open ADF file and BRDF-scheme-specific LUT:
    try:
        ADF = xr.open_dataset(pathADF, engine='netcdf4')
    except:
        raise IOError('Issue reading the ADF "%s"' % pathADF)

    try:
        BRDF_LUT = xr.open_dataset(pathADF, group='/BRDF/' + BRDF_correction[:3], engine='netcdf4')
    except:
        raise ValueError('ADF lacks BRDF group "/BRDF/%s"' % BRDF_correction[:3])

    # Check if mandatory inputs are contained in I

    wfc.checkrequiredFields(I,requiredFields=['sza','oza','aot','Rrs','wavelengths'],
                            message='%s should be inputted to calculate BRDF coefficients')

    # Obtain PZA (point zenith angle) from OZA (Apply Snell's Law to OZA after air-to-water transmission)
    # NB: This assumes a white index of refraction (!)
    n_w = ADF.variables['water_refraction_index'].values # NB: white refractive index used...
    I['pza'] = np.rad2deg(np.arcsin(np.sin(np.deg2rad(I['oza'])) / n_w))

    # If surface wind speed not inputted, obtain it from zonal and meridional components (Pythagoras).
    if 'wind' not in I:
        if ('windx' in I) and ('windy' in I):
            I['wind'] = np.sqrt(I['windx']**2 + I['windy']**2)
        else:
            raise ValueError('Either wind (surface wind speed) or both windx and windy (zonal and meridional wind speeds) should '
                             'be inputted to calculate BRDF coefficients.')

    # If relative azimuth angle not inputted, obtain it from solar and observing zenith angles.
    if 'raa' not in I:
        if ('saa' in I) and ('oaa' in I):
            # constrain RAA to effective range [0-180] = range of values of arc-cosine function.
            I['raa'] = np.rad2deg(np.arccos(np.cos(np.deg2rad(I['saa'][:]-I['oaa'][:]))))
        else:
            raise ValueError('Either raa (relative azimuth angle) or both saa and oaa (solar and viewing azimuth angles) should '
                             'be inputted to calculate BRDF coefficients.')

    shapeInp = np.shape(I['sza'])
    Nwavelengths = np.shape(I['wavelengths'])

    # Check adequate shape of inputs
    for varName,varValue in I.items():
        if varName == 'Rrs':
            try:
                assert(np.shape(varValue) == shapeInp + Nwavelengths)
            except:
                raise ValueError('Check shape of I["%s"]. Should be N1xN2x...xNmxNwavelengths, being N1xN2x...xNm the shape of I["sza"]' % varName)
        elif varName == 'wavelengths':
            pass
        else:
            try:
                assert(np.shape(varValue) == shapeInp)
            except:
                raise ValueError('Check shape of I["%s"], should be the same shape as I["sza"]' % varName)

    # BRDF Schemes
    if BRDF_correction.startswith('M02'):
        #  Initialize log_chl with value proposed in ADF (oc4me_chl0)
        I['log_chl'] = np.log10(float(BRDF_LUT['oc4me_chl0'])) * np.ones(shapeInp)

        # Initialize Rgoth, gothic R [Morel, Antoine and Gentili 2002]
        Rgoth = {}
        Rgoth['pza'] = BRDF_LUT['PZA_r_goth'][:].values  # as Refracted by water!!!!
        Rgoth['wind'] = BRDF_LUT['wind_speeds_r_goth'][:].values
        Rgoth['LUT'] = BRDF_LUT['r_goth_LUT']

        # Initialize foq, f/Q [Morel Antoine and Gentili 2002]
        foq = {}
        foq['bands'] = BRDF_LUT['wavelengths_FOQ'][:].values
        foq['pza'] = BRDF_LUT['PZA_FOQ'][:].values  # as Refracted by water!!!!
        foq['sza'] = BRDF_LUT['SZA_FOQ'][:].values
        foq['raa'] = BRDF_LUT['RAA_FOQ'][:].values
        foq['wind'] = BRDF_LUT['wind_speeds_FOQ'][:].values
        foq['aot'] = BRDF_LUT['tau_a_FOQ'][:].values
        foq['log_chl'] = BRDF_LUT['log_chl_FOQ'][:].values
        foq['LUT'] = BRDF_LUT['f_over_q_LUT']

        # OC4ME parameters to re-compute CHL
        if BRDF_correction == 'M02':
            OC4MEnIter = int(BRDF_LUT['oc4me_niter'].values) # Number of iterations (15.02.2023: 3)
            OC4MEepsilon = float(BRDF_LUT['oc4me_epsilon'].values)
        elif BRDF_correction.startswith('M02nIter'):
            try:
                OC4MEnIter = int(BRDF_correction[len('M02nIter'):])
            except:
                raise ValueError('BRDF option "M02nIter##" is valid only if ## is an integer!')
            OC4MEepsilon = np.nan
        else:
            raise ValueError('BRDF option %s not valid' % BRDF_correction)

        OC4MEcoeff = ADF['log10_coeff_LUT'].values # Coefficients to apply to the 5-degree OC4ME polynomial

        # Loop over the iterations, inputs "I" and BRDFfactors will be updated after each iteration.
        BRDFfactors = np.ones(np.shape(I['Rrs']))
        chlConvergeFlag = np.zeros(shapeInp).astype(bool) # Initially is not converged (obviously)
        for nIter in range(OC4MEnIter):
            chlPrevIter = 10**I['log_chl']
            I,BRDFfactors1Iter = Morel2002singleIteration(I, Rgoth, foq, OC4MEcoeff)

            #  Check if convergence is reached |chl_old-chl_new| < epsilon * chl_new
            chlNewIter = 10**I['log_chl']
            chlConvergeFlag = chlConvergeFlag | (np.abs(chlPrevIter-chlNewIter) < OC4MEepsilon * chlNewIter)

            if nIter == 1:
                BRDFfactors = BRDFfactors1Iter
            else:
                # Update only if convergence was not reached.
                BRDFfactors[~chlConvergeFlag,:] = BRDFfactors1Iter[~chlConvergeFlag,:]

        # Update Rrs with BRDF factors
        I['Rrs'] = I['Rrs']*BRDFfactors
    else:
        raise ValueError('BRDF method "%s" still not implemented' % BRDF_correction)

    return I, BRDFfactors


# TEST
# if __name__ == "__main__":
#     path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_newMDB/EDB/EDB_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_new_L2_5x5_MOBY.nc'
#
#     EDB = xr.open_dataset(path0, engine='netcdf4')
#
#     I = {}
#     I['wavelengths'] = EDB['Rrs_bands'].values
#     I['Rrs'] = EDB['Rrs'].values
#     I['sza'] = EDB['sza'].values
#     I['oza'] = EDB['oza'].values
#     I['saa'] = EDB['saa'].values
#     I['oaa'] = EDB['oaa'].values
#     I['chl'] = EDB['chl'].values
#     I['aot'] = EDB['aot'].values[...,0]
#     I['windx'] = 0*I['aot']
#     I['windy'] = 0*I['aot']
#
#     BRDF_correction = 'M02'
#     platform = 'S3A'
#     sensor = 'OLCI'
#     path_CODE_HOME = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB'
#
#     pathADF = getPathADF(platform, sensor, path_CODE_HOME)
#     I, BRDFfactors = ApplyBRDF(I,BRDF_correction,pathADF)
#     print('Done')

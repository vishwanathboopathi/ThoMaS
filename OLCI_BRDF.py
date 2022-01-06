#!/usr/bin/env python
# coding: utf-8
# %%
from netCDF4 import Dataset
from scipy.interpolate import RegularGridInterpolator, interp1d #, griddata
import numpy as np
import sys

'''
Compute BRDF factors for OLCI (IPF) L2 products, following specifications in ADF, according to Morel et al. 2002 and Wang et al. 2006

author: Juan Ignacio Gossn (EUMETSAT)
'''

def BRDF(pathADF, I):
    '''
    Purpose of this function: Computes the BRDF correction factors for OLCI (processor: IPF), according to Morel et al. 2002 and Wang et al. 2006

    :param pathADF: a string, path to ADF file
    :param I: a dictionary of numpy arrays, outputted from OLCIL2_2_BRDF_inputs
    :return:
        specBRDF: a numpy array of floats of shape (rows,columns,BRDF_bands), a set of BRDF factors to be applied over non-normalized water reflectances.
        BRDF_bands: a numpy array of integers, with the bands over which BRDF factors are computed.
    '''

    OLCI_ADF = Dataset(pathADF, 'r')
    # number of pixels we were called on
    n_w = OLCI_ADF.variables['water_refraction_index'][:] # NB: white refractive index used...
    I['OZA'] = np.rad2deg(np.arcsin(np.sin(np.deg2rad(I['OZA'])) / n_w))
    # foq = f/Q [Morel Antoine and Gentili 2002]
    foq = {}
    # foq, LUT
    foq['tab'] = OLCI_ADF.variables['f_over_q_LUT'    ][:]

    # dimensions of the foq LUT:
    foq['OZA'] = OLCI_ADF.variables['PZA_FOQ'][:]  # as Refracted by water!!!!
    foq['SZA'] = OLCI_ADF.variables['SZA_FOQ'         ][:]
    foq['RAA'] = OLCI_ADF.variables['RAA_FOQ'         ][:]
    foq['TAU'] = OLCI_ADF.variables['tau_a_FOQ'       ][:]
    foq['W']   = OLCI_ADF.variables['wind_speeds_FOQ' ][:]
    foq['CHL'] = OLCI_ADF.variables['chl_FOQ'         ][:]

    foq['bands']  = OLCI_ADF.variables['wavelengths_FOQ' ][:]
    foq['Nbands'] = foq['bands'].size

    BRDF_bands = np.array(foq['bands'])

    ### delete in case
    if foq['TAU'].size > 1:
        print('ADF has been changed and now LUT varies also for TAU. update interpolation!')
        sys.exit()
    ###

    # Rgoth = Gothic R [Morel Antoine and Gentili 2002]
    Rgoth = {}
    # Rgoth, LUT
    Rgoth['tab'] = OLCI_ADF.variables['r_goth_LUT'][:]

    # Rgoth, dimensions (dependencies)
    Rgoth['OZA'] = OLCI_ADF.variables['PZA_r_goth'][:] # as Refracted by water!!!!
    Rgoth['W'  ] = OLCI_ADF.variables['wind_speeds_r_goth'][:]

    OLCI_ADF.close()

    #########################################################################
    npixels = I['CHL'].size

    # test
    for key in I.keys():
        assert(I[key].size == npixels)
        I[key] = np.clip(I[key],foq[key].min(),foq[key].max())

    Rgoth['arg']  = np.stack((I['OZA'], I['W']), axis=-1)
    Rgoth['arg0'] = np.zeros(Rgoth['arg'].shape)


    # interpolate for R_goth and R_goth0
    Rgoth['int']  = RegularGridInterpolator((Rgoth['OZA'], Rgoth['W']), Rgoth['tab'],
                                             method='linear', bounds_error=False, fill_value=None)
    Rgoth['coeff0'] = Rgoth['int'](Rgoth['arg0'])
    Rgoth['coeff' ] = Rgoth['int'](Rgoth['arg' ])


    foq['arg' ] = np.stack((I['W'], I['SZA'], I['OZA'], I['RAA'], I['CHL']), axis=-1)
    foq['arg0'] = foq['arg'].copy()
    foq['arg0'][...,1:3] = 0
    foq['int'   ] = {}
    foq['coeff0'] = {}
    foq['coeff' ] = {}

    for widx, w in enumerate(foq['bands']):
        foq['int'][widx] = RegularGridInterpolator((foq['W'], foq['SZA'], foq['OZA'], foq['RAA'], foq['CHL']),foq['tab'][0, :, widx, :, :, :, :],
                                                    method='linear',bounds_error=False, fill_value=None)
        foq['coeff0'][widx] = foq['int'][widx](foq['arg0'])
        foq['coeff' ][widx] = foq['int'][widx](foq['arg' ])

    # initialize brdf normalisation factor
    specBRDF = np.ma.array(np.ones(Rgoth['coeff0'].shape + (foq['Nbands'],), dtype=np.float64), mask=False)
    for widx in range(foq['Nbands']):
        specBRDF[..., widx] *= np.ma.multiply(Rgoth['coeff0'], foq['coeff0'][widx])
        specBRDF[..., widx] /= np.ma.multiply(Rgoth['coeff' ], foq['coeff' ][widx])
        specBRDF.mask[..., widx] = I['TAU'].mask | I['CHL'].mask
    return specBRDF,BRDF_bands

def OLCIL2_2_BRDF_inputs(nc4File,L2type='minifile'):
    '''
    Purpose of this function:

    :param nc4File: a netCDF4 file (<class 'netCDF4._netCDF4.Dataset'>), e.g. a minifile
    :param L2type: a string indicating type of product (default='minifile')
    :return:
    '''
    BRDF_inputs = {}
    if L2type == 'minifile':
        try:
            BRDF_inputs['W'  ] = np.linalg.norm(nc4File['horizontal_wind'][:],axis=2) # Computes the wind speed magnitude ... Pythagoras
            BRDF_inputs['RAA'] = np.rad2deg(np.arccos(np.cos(np.deg2rad(nc4File['SAA' ][:]-nc4File['OAA' ][:])))) # RAA defined in [0,180]
            BRDF_inputs['CHL'] = 10**nc4File['CHL_OC4ME'][:]
            BRDF_inputs['SZA'] = nc4File['SZA' ][:]
            BRDF_inputs['OZA'] = nc4File['OZA' ][:]
            BRDF_inputs['TAU'] = nc4File['T865'][:]
        except:
            raise IOError('nc4File missing some of the required fields? Check')
    else:
        raise ValueError('Not implemented for this L2type!')
    return BRDF_inputs
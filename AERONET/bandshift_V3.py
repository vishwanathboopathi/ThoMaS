#! /usr/bin/env python
"""
    Author: Ilaria Cazzaniga, EUMETSAT
    Applies QAA to retrieve IOPs and applies bandshifting to AERONET-OC bands to obtain corresponding OLCI bands when difference 
    between OLCI central band and AERONET-OC Exact wavelength is more than params.delta_lambda. Excepted for 510 (retrueved from 
    490 and 530 if available) the other bands are obtained through bandshifting the closest band within 10 nm.
    If wavelegth distance < params.delta_lambda, Rrs = Lwn/E0_res*10.0  
    For AERONERT-OC version 3
"""
import netCDF4 as netcdf
import numpy as np
import math as m
import csv
from spectral import resampling
import sys
import argparse
import os
import pandas as pd
from MDB.MDB_builder import MDBs_config_class
def main():
    #Read config. file
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input",
                        action="store",
                        dest="AERONET_file", 
                        help="full path to netCDF AERONET file")
    parser.add_argument("-cd", "--csv_dir",
                        action = "store",
                        dest = "csv_dir", 
                        help = ("full path to directory containing water absorption and backscattering" 
                                "and Solar flux csv file"),
                        default = sys.path[0])
    parser.add_argument("-s", "--site",
                        action = "store",
                        dest = "site", 
                        help = "AERONET site name (case sensitive!)")
    parser.add_argument("-o", "--output",
                        action = "store",
                        dest = "file_output", 
                        help = "Full path to output csv file")
    
    options = parser.parse_args()
    if not options.AERONET_file:
        raise Exception("AERONET file path must be provided")
    ncdf_AERONET = netcdf.Dataset(options.AERONET_file)
    if not options.site:
        raise Exception("AERONET site name must be provided")
    site = options.site
    if not options.file_output:
        raise Exception("Output file name must be provided")
    filecsv = options.file_output
    module_path = options.csv_dir+'/bandshift_V3.py'
    [RRS_shifted,F0res] = bandshift_ncf(ncdf_AERONET,module_path,site)
    time = ncdf_AERONET.variables['time'][:]
    df = pd.DataFrame(np.append(time[:,np.newaxis],RRS_shifted[:,:,0],axis = 1))
    df.to_csv(filecsv,header = np.append(['time'],RRS_names),index = None)

def lambda_group (exact_lambda,lambda_olci,max_dist):
    lambda_olci_matr = np.full(exact_lambda.shape,lambda_olci)
    #group bands according to olci central wavelengths (-+max_dist nm)
    diff = np.ma.abs(np.ma.subtract(exact_lambda,lambda_olci_matr))
    diff = np.ma.masked_array(diff,diff>max_dist)
    index0 = np.ma.argmin(diff,axis = 1)
    index0 = np.ma.masked_array(index0,np.ma.count(diff,axis=1)==0)
    #ix = np.in1d(lambdaAERONET.ravel(), useful).reshape(lambdaAERONET.shape)
    #index0 = np.where(ix)
    lambda0 = exact_lambda[np.arange(len(exact_lambda)), index0]
    return lambda0,index0
        
def QAA_1_6 (rrs_i,lambda_i,rrs_group,params,RRS667): 
        """
        Performs QAA (Lee et al., 2002,2009,version 6) steps from 1 to 6 for the estimation of total absorption.
        Only for this code internal use. do not call it directly
        """
        rrs490    = rrs_group.rrs490
        rrs443    = rrs_group.rrs442
        rrs0      = rrs_group.rrs0
        rrs667    = rrs_group.rrs667
        lambda0   = rrs_group.lambda0
        lambda667 = rrs_group.lambda667
        lambda_matr = np.repeat(params.lambda4res[np.newaxis,:],rrs0.size,axis = 0)
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda0[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)          
        aw0 = params.aw[np.arange(len(params.aw)),ix]
        bbw0 =  params.bbw[np.arange(len(params.bbw)),ix] 
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda667[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)
        aw670 = params.aw[np.arange(len(params.aw)),ix]
        bbw670 = params.bbw[np.arange(len(params.bbw)),ix]
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda_i[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)
        bbw_i = params.bbw[np.arange(len(params.bbw)),ix]
        u_i = np.ma.divide((-params.g0 + np.ma.power(m.pow(params.g0,2.0) + 4 * params.g1 * rrs_i,0.5)),(2.0 * params.g1))
        u0 = np.ma.divide((-params.g0 + np.power(m.pow(params.g0,2.0) + 4 * params.g1 * rrs0,0.5)),(2.0 * params.g1))
        u0[np.where(RRS667 < 0.0015)] = np.ma.divide((-params.g0 + np.power(m.pow(params.g0,2.0) + 4 * params.g1 * rrs667[np.where(RRS667 < 0.0015)],0.5)),(2.0 * params.g1))
        chi_Den = np.ma.add(rrs0,5.0 * np.ma.multiply(np.ma.divide(rrs667,rrs490),rrs667))
        chi = np.ma.log10 (np.ma.divide(np.ma.add(rrs443,rrs490),chi_Den))
        chifunc = -1.1459 - 1.36583 * chi - 0.46927 * np.ma.power(chi,2.0)
        a0 = np.ma.add(aw0,np.ma.power(10.0,chifunc))
        a0[np.where(RRS667 < 0.0015)] = aw670[np.ma.where(RRS667 < 0.0015)] + 0.39 * (np.power(np.ma.divide(rrs667[np.ma.where(RRS667 < 0.0015)],np.ma.add(rrs443[np.where(RRS667 < 0.0015)],rrs490[np.where(RRS667 < 0.0015)])),1.14))
        bbp0 = np.ma.divide(np.ma.multiply(u0,a0),(1-u0))-bbw0
        bbp0[np.where(RRS667 < 0.0015)] = np.ma.divide(np.ma.multiply(u0[np.where(RRS667 < 0.0015)],a0[np.where(RRS667 < 0.0015)]),(1-u0[np.where(RRS667 < 0.0015)])) - bbw670[np.ma.where(RRS667 < 0.0015)]
        eta = 2.0 * (1.0 - 1.2 * np.ma.exp(-0.9 * np.ma.divide(rrs443,rrs0)))
        #estimating bbp and a for aeronet actual band i
        bbp_i = np.ma.multiply(bbp0,np.ma.power(np.ma.divide(lambda0,lambda_i),eta))
        bbp_i [np.where(RRS667 < 0.0015)] = np.ma.multiply(bbp0[np.where(RRS667 < 0.0015)],np.ma.power(np.ma.divide(lambda667[np.ma.where(RRS667 < 0.0015)],lambda_i[np.ma.where(RRS667 < 0.0015)]),eta[np.where(RRS667 < 0.0015)]))
        a_i = np.ma.divide(np.ma.multiply(1-u_i,(bbw_i + bbp_i)),u_i)
        return a_i, bbp_i
      
def estimate_IOP443 (rrs_group,params,RRS667):
        rrs411    = rrs_group.rrs412
        rrs443    = rrs_group.rrs442
        rrs0      = rrs_group.rrs0
        lambda411 = rrs_group.lambda412
        lambda443 = rrs_group.lambda442
        lambda_matr = np.repeat(params.lambda4res[np.newaxis,:],rrs0.size,axis = 0)
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda443[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)
        aw443 = params.aw[np.arange(len(params.aw)),ix]
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda411[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)
        aw411 = params.aw[np.arange(len(params.aw)),ix]
        [a443,bbp443] = QAA_1_6(rrs443,lambda443,rrs_group,params,RRS667)
        [a411,bbp411] = QAA_1_6(rrs411,lambda411,rrs_group,params,RRS667)
        teta = 0.74 + np.ma.divide(0.2,0.8 + np.ma.divide(rrs443,rrs0))
        S = 0.015 + np.ma.divide(0.002,0.6 + np.ma.divide(rrs443,rrs0))
        csi = np.ma.exp(np.ma.multiply((lambda443 - lambda411),S))
        Nadg443 = (a411 - np.ma.multiply(teta,a443)) - (aw411 - np.ma.multiply(teta,aw443))
        Dadg443 = csi - teta
        adg443 = np.ma.divide(Nadg443,Dadg443) 
        aph443 = a443 - aw443 - adg443
        adg443 [np.where(adg443 < 0.0)] = np.NaN
        aph443 [np.where(aph443 < 0.0)] = np.NaN
        return adg443,bbp443,aph443
    
def estimate_IOP (adg443,bbp443,aph443,rrs_group,lambdat,params):
        lambda_matr = np.repeat(params.lambda4res[np.newaxis,:],rrs_group.rrs0.size,axis = 0)
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambdat[:,np.newaxis],
                                                              params.lambda4res.size,axis = 1))),axis = 1)
        At = params.A[np.arange(len(params.A)),ix]
        Bt = params.B[np.arange(len(params.B)),ix]
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(rrs_group.lambda442[:,np.newaxis],
                                                              params.lambda4res.size,axis = 1))),axis = 1)
        A443 = params.A[np.arange(len(params.A)),ix]
        B443 = params.B[np.arange(len(params.B)),ix]
        #estimate bbp and aph at lambdat from known bbp and aph at 443
        eta = 2.0* (1.0 - 1.2 * np.ma.exp(-0.9 * np.ma.divide(rrs_group.rrs442,rrs_group.rrs0)))
        bbp = np.ma.multiply(bbp443,np.power(np.ma.divide(rrs_group.lambda442,lambdat),eta))
        pot = np.ma.divide(1 - Bt,1 - B443)
        aph = At * (np.ma.power(np.ma.divide(aph443,A443),pot))
        S   = 0.015 + np.ma.divide(0.002,0.6 + np.ma.divide(rrs_group.rrs442,rrs_group.rrs0))
        adg = np.ma.multiply(adg443,np.ma.exp(np.multiply(-S,(lambdat - rrs_group.lambda442))))
        adg [np.ma.where(adg < 0)] = np.NaN
        aph [np.ma.where(aph < 0)] = np.NaN
        return bbp,aph,adg

def band_shifting (adg443,bbp443,aph443,rrs_group,lambdat,lambda_i,params,rrsaeronet):
        """
        Args:
           adg443,bbp443,aph443 (1darays): IOP estimated by estimate_IOP443
           rrs_group: rrs_group class
           lambdat: target band
           lambda_i: band for which Rrs is already available but to be shifted
           rrsaeronet: rrs at band for which Rrs is already available but to be shifted
           params: params class
        """
        rrs0 = rrs_group.rrs0
        lambda_matr = np.repeat(params.lambda4res[np.newaxis,:],rrs0.size,axis = 0)
        [bbp_i,aph_i,adg_i] = estimate_IOP (adg443,bbp443,aph443,rrs_group,lambda_i,params)
        [bbp_t,aph_t,adg_t] = estimate_IOP (adg443,bbp443,aph443,rrs_group,lambdat,params)
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambdat[:,np.newaxis], params.lambda4res.size,axis = 1))),axis = 1)
        bbwt = params.bbw[np.arange(len(params.bbw)),ix] 
        aw_t =  params.aw[np.arange(len(params.aw)),ix]  
        ix = np.ma.argmin(np.ma.abs(np.ma.subtract(lambda_matr,np.ma.repeat(lambda_i[:,np.newaxis],params.lambda4res.size,axis = 1))),axis = 1)
        bbwi =  params.bbw[np.arange(len(params.bbw)),ix] 
        aw_i =  params.aw[np.arange(len(params.aw)),ix] 
        bbi = bbp_i + bbwi  
        bbt = bbp_t + bbwt
        a_i = aph_i + adg_i + aw_i  
        a_t = aph_t + adg_t + aw_t
        rrs_i = (params.g0 * np.ma.divide(bbi,bbi + a_i)) + (params.g1 * np.ma.power(np.ma.divide(bbi,(bbi + a_i)),2))                
        RRS_i = np.ma.divide(-0.52 * rrs_i,1.7 * rrs_i - 1)
        rrs_t = (params.g0 * np.ma.divide(bbt,bbt + a_t)) + (params.g1 * np.ma.power(np.ma.divide(bbt,(bbt + a_t)),2))
        RRS_t = np.ma.divide(-0.52 * rrs_t,1.7 * rrs_t - 1)  
        RRSaeronet = np.ma.divide(-0.52 * rrsaeronet,1.7 * rrsaeronet - 1)
        RRS_E = np.ma.multiply(RRS_t,np.ma.divide(RRSaeronet,RRS_i))
        return RRS_E
                 
def Lwn2Rrs(Lwn,lambda_AERONET,E0_res):
        Lwn = np.ma.masked_array(Lwn,np.isnan(Lwn))
        Rrs = np.ma.divide(Lwn,E0_res) * 10.0  
        return Rrs

class Rrs_group(object):
    def __init__():
        pass
class Rrs_group_aux(object):
    def __init__():
        pass
class rrs_group(object):
    def __init__():
        pass
class rrs_group_aux(object):
    def __init__():
        pass
class params(object):
    def __init__(self):
        #parameters for QAA
        params.g0 = 0.08945 #Melin&Sclep, 2015
        params.g1 = 0.1247   #Melin&Sclep, 2015 
        params.delta_lambda = 1 #nm: max distance for which bandshifting is not required
    
def bandshift_ncf(ncdf_AERONET,site,options):
    """
    bandshift_ncf
    Applies QAA to retrieve IOPs and applies bandshiting to AERONET bands to obtain corresponding OLCI bands.
    Args: 
        ncdf_AERONET (netcdf4.Dataset): dataset from AERONET netCDF file
        site (str): AERONET site name
    Returns:
        RRS_group: object which attribute are Rrs values after bandshifting for any band listed in  
                   MDBs_config_class.Rrs_aeronet_bands +  MDBs_config_class.bands_olci
        E0_matrix (ndarray): Thuillier extracterrestrial irradiance for each AERONET values resampled at band exact wavelength
    """
    #access to AERONET netcdf file 
    ncf = ncdf_AERONET
    timing = ncf.variables['time'][:]
    #look for bandshift module path
    module_path = os.path.join(os.path.dirname(__file__)) + "/"
    config = MDBs_config_class.MDBs_config(options)
    Rrs_aeronet_bands = config.Rrs_aeronet_bands
    #parameters for QAA 
    params()
    aw_list = np.genfromtxt(module_path + 'a_water.csv',delimiter = ',') # Pope, 1997
    bw_list = np.genfromtxt(module_path + 'bb_water.csv',delimiter = ',')
    if site in config.lakes:
        bw_list = np.genfromtxt(module_path + 'bb_water_sweet.csv', delimiter = ',')
    E0_list  = np.genfromtxt(module_path + 'Irradiance_thuillier.csv',delimiter = ',') #Thuillier 2003
    AB_param = np.genfromtxt(module_path + 'Bricaud_A_B.csv',delimiter = ',') #Bricaud 1995
   
    lambdawater = aw_list[:,0]
    aw = aw_list[:,1]
    lambdaBBwater = bw_list[:,0]
    bbw = bw_list[:,1]
    E0lambda = E0_list[:,0]
    E0 = E0_list[:,1]
    lambdaA = AB_param[:,0]
    A = AB_param[:,1]
    B = AB_param[:,2]

    Lwn = ncf.groups['Lwn_f'].variables['Q'][:]
    Lwn = np.ma.masked_array(Lwn,Lwn == -999.)
    try:
        exact_lambda = ncf.variables['ExactWavelength'][:]
    except KeyError:
        exact_lambda = ncf.variables['Exact_Wavelengths'][:]
    exact_lambda = np.ma.masked_array(exact_lambda,exact_lambda == -999.)
    if np.ma.all(exact_lambda < 2.0):
        exact_lambda = np.ma.multiply(exact_lambda,1000)
    Lwn [np.where(Lwn < -9)] = np.NaN
    lambda_AERONET = ncf.variables['wavelength'][:]
    try:
        index_empty = lambda_AERONET.mask[:]
        lambda_AERONET = lambda_AERONET[~index_empty]
        Lwn = Lwn [:,~index_empty]
        Lwn = np.ma.masked_array(Lwn,np.isnan(Lwn))
        exact_lambda = exact_lambda [:,~index_empty]
    except AttributeError:
        pass
    #empty_count = np.ma.count(Lwn, axis = 0)
    #index_empty = np.ma.array(empty_count == 0)
    #lambda_AERONET = lambda_AERONET[~index_empty]
    #Lwn = Lwn [:,~index_empty]
    #exact_lambda = exact_lambda [:,~index_empty]
    lambda4res = list(
        set().union(exact_lambda.data[~exact_lambda.mask],Rrs_aeronet_bands,config.sensor_bands,
                    np.array([412.0,442.0,490.0,667.0])))
    lambda_estended = list(
        set().union(lambda_AERONET,config.sensor_bands))
    params.lambda4res = np.array(lambda4res)
    params.lambda_estended = np.array(lambda_estended) 
    fwhm_AERONET = np.ones(np.size(params.lambda4res)) * 10.0

    sys.stdout = open(os.devnull, 'w') # disable printing (resampling.BandResampler is too verbose!)

    res_class_bbw = resampling.BandResampler(lambdaBBwater,params.lambda4res,fwhm1 = None,fwhm2 = fwhm_AERONET)
    res_class_aw = resampling.BandResampler(lambdawater,params.lambda4res,fwhm1 = None,fwhm2 = fwhm_AERONET)
    res_class_A = resampling.BandResampler(lambdaA,params.lambda4res,fwhm1 = None,fwhm2 = fwhm_AERONET)
    params.aw = np.ma.repeat(res_class_aw(aw)[np.newaxis,:],timing.size,axis = 0)
    params.bbw = np.ma.repeat(res_class_bbw(bbw)[np.newaxis,:],timing.size,axis = 0)
    params.A = np.ma.repeat(res_class_A (A)[np.newaxis,:],timing.size,axis = 0)
    params.B = np.ma.repeat(res_class_A (B)[np.newaxis,:],timing.size,axis = 0)
    
    #E0 resampling according to Aeronet Exact wavelength
    Rrs = np.ma.multiply(Lwn,0.0)
    E0_matrix = np.ma.empty((timing.size,0))
    for ll in range(0,lambda_AERONET.size):
        fwhm_ = np.ones(np.size(exact_lambda[:,ll])) * 10.0
        res_class = resampling.BandResampler(E0lambda,exact_lambda[:,ll],fwhm1 = None,fwhm2 = fwhm_)
        E0_res = res_class(E0)
        Rrs[:,ll] = np.ma.divide(np.ma.masked_array(Lwn[:,ll],np.isnan(Lwn[:,ll])),E0_res/10.0)
        E0_matrix = np.ma.append(E0_matrix,E0_res[:,np.newaxis],axis = 1)

    sys.stdout = sys.__stdout__ # reenable printing

    # conversion of Lwn into rrs for QAA
    # lambda_E0_res = lambda_AERONET
    rrs = np.divide(Rrs, (0.52 + 1.7 * Rrs))
    rrs = np.ma.masked_less(rrs,0)
    #grouping bands
    #total bands includes all possible aeronet bands, olci bands, and bands required for bandshfing
    for nb in config.sensor_bands: 
        if nb > 700:
            max_dist = 5
        else:
            max_dist = 1
        [lambdax,posx] = lambda_group(exact_lambda,nb,max_dist)           
        setattr(rrs_group,'lambda%s' %str(int(round(nb))),lambdax)
        setattr(rrs_group_aux,'lambda%s' %str(int(round(nb))),lambdax)
        if lambdax.size == 0:
            setattr(rrs_group,'lambda%s' %str(int(round(nb))),nb)
            setattr(rrs_group_aux,'lambda%s' %str(int(round(nb))),nb)
        
        Rrsx = np.ma.reshape(np.ma.masked_array(Rrs[np.arange(len(Rrs)),posx],np.isnan(Rrs[np.arange(len(Rrs)),posx])),timing.shape)
        rrsx = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(rrs)),posx],np.isnan(rrs[np.arange(len(Rrs)),posx])),timing.shape)
        Rrsx = np.ma.masked_array(Rrsx,posx.mask)
        rrsx = np.ma.masked_array(rrsx,posx.mask)
        rrsx = np.ma.masked_less_equal(rrsx,0.0)
        setattr(Rrs_group,'Rrs%s' %str(int(round(nb))),Rrsx)
        setattr(rrs_group,'rrs%s' %str(int(round(nb))),rrsx)
        # rrs is masked where no values within +-1 nm are provided, meaning that if available in the final MDB 
        #is thanks to bandshifting.
        setattr(Rrs_group,'Rrs%s_shift_mask' %str(int(round(nb))),Rrsx.mask.astype(int))

        #create a auxiliary group with estended number of bands usefu for bandshifting 
        setattr(Rrs_group_aux,'Rrs%s' %str(int(round(nb))),Rrsx)
        setattr(rrs_group_aux,'rrs%s' %str(int(round(nb))),rrsx)
        setattr(Rrs_group_aux,'Rrs%s_shift_mask' %str(int(round(nb))),Rrsx.mask.astype(int))
        
    rrs_tot = np.ma.empty((Lwn.shape[0],1))
    l_tot = np.ma.empty((Lwn.shape[0],1))
    for nb in (set().union(np.ma.append(lambda_estended,667.0))):
        max_dist = 3
        [lambdax,posx] = lambda_group(exact_lambda,nb,max_dist)
        setattr(rrs_group_aux,'lambda%s' %str(int(round(nb))),lambdax)
        if lambdax.size == 0:
            setattr(rrs_group_aux,'lambda%s' %str(int(round(nb))),nb)
        Rrsx = np.ma.reshape(np.ma.masked_array(Rrs[np.arange(len(Rrs)),posx],np.isnan(Rrs[np.arange(len(Rrs)),posx])),timing.shape)
        rrsx = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(rrs)),posx],np.isnan(rrs[np.arange(len(Rrs)),posx])),timing.shape)
        Rrsx = np.ma.masked_array(Rrsx,posx.mask)
        rrsx = np.ma.masked_array(rrsx,posx.mask)
        rrsx = np.ma.masked_less_equal(rrsx,0.0)
        #create a auxiliary group with estended number of bands useful for bandshifting 
        if nb in config.sensor_bands:
            Rrsx_prev = getattr(Rrs_group_aux,'Rrs%s' %str(int(round(nb))))
            Rrsx[~Rrsx_prev.mask] = Rrsx_prev[~Rrsx_prev.mask]
            rrsx_prev = getattr(rrs_group_aux,'rrs%s' %str(int(round(nb))))
            rrsx[~Rrsx_prev.mask] = rrsx_prev[~Rrsx_prev.mask]
            mask_prev = getattr(Rrs_group_aux,'Rrs%s_shift_mask' %str(int(round(nb))))
            Rrsx.mask[~Rrsx_prev.mask] = mask_prev[~Rrsx_prev.mask]
        setattr(Rrs_group_aux,'Rrs%s' %str(int(round(nb))),Rrsx)
        setattr(rrs_group_aux,'rrs%s' %str(int(round(nb))),rrsx)
        setattr(Rrs_group_aux,'Rrs%s_shift_mask' %str(int(round(nb))),Rrsx.mask.astype(int))
        rrs_tot = np.ma.append(rrs_tot,rrsx[:,np.newaxis],axis = 1)
        l_tot = np.ma.append(l_tot,getattr(rrs_group_aux,'lambda%s' %str(int(round(nb))))[:,np.newaxis], axis = 1)
    l_tot = np.ma.masked_array(l_tot,rrs_tot.mask)    
    #retrive rrs for bandshifting
    [lRrs0,pos0] = lambda_group (exact_lambda,555,max_dist = 5)
    try:
        rrs_group.lambda0 = exact_lambda[np.arange(len(exact_lambda)),pos0]
        rrs_group.rrs0 = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(exact_lambda)),pos0]),timing.shape)
        rrs_group_aux.lambda0 = exact_lambda[np.arange(len(exact_lambda)),pos0]
        rrs_group_aux.rrs0 = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(exact_lambda)),pos0]),timing.shape)
    except ValueError:
        rrs_group.rrs0 = np.ma.reshape(np.ma.masked_array(np.full(rrs[np.arange(len(exact_lambda)),pos0].shape,0.0)),timing.shape)
        rrs_group_aux.rrs0 = np.ma.reshape(np.ma.masked_array(np.full(rrs[np.arange(len(exact_lambda)),pos0].shape,0.0)),timing.shape)
    rrs_group.rrs0 = np.ma.masked_less_equal(rrs_group.rrs0,0.0)  
    rrs_group_aux.rrs0 = np.ma.masked_less_equal(rrs_group.rrs0,0.0)          
    
    #QAA for reference band
    [adg443,bbp443,aph443] = estimate_IOP443(rrs_group_aux,params,Rrs_group_aux.Rrs667)  

    #band shifting
    for nb in config.sensor_bands:
        if nb == 510.0: #weighted average for 510 (shifted from 490/500 and 530)
            
            [lambdax,posx] = lambda_group(np.ma.masked_greater(exact_lambda,510),510,25)
            rrs_minor_to_510 = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(rrs)),posx],np.isnan(rrs[np.arange(len(Rrs)),posx])),timing.shape)
            lambda_minor_to_510 = lambdax
            [lambdax,posx] = lambda_group(np.ma.masked_less(exact_lambda,510),510,25)
            rrs_major_to_510 = np.ma.reshape(np.ma.masked_array(rrs[np.arange(len(rrs)),posx],np.isnan(rrs[np.arange(len(Rrs)),posx])),timing.shape)
            lambda_major_to_510 = lambdax
            RRS510_up = band_shifting(adg443,bbp443,aph443,rrs_group_aux,np.full(timing.shape,510.0),lambda_major_to_510,params,rrs_major_to_510)
            RRS510_bottom = band_shifting(adg443,bbp443,aph443,rrs_group_aux,np.full(timing.shape,510.0),lambda_minor_to_510,params,rrs_minor_to_510)
            RRS510_merged = np.divide((510.0 - lambda_minor_to_510) * RRS510_up + (lambda_major_to_510 - 510.0) * RRS510_bottom, np.ma.subtract(lambda_major_to_510,lambda_minor_to_510))
            RRS510_merged[RRS510_up.mask] =  RRS510_bottom[RRS510_up.mask]
            RRS510_merged[RRS510_bottom.mask] = RRS510_up[RRS510_bottom.mask]
            RRS510 = RRS510_merged
            Rrs_group.Rrs510[Rrs_group.Rrs510.mask] = RRS510[Rrs_group.Rrs510.mask]
        
        elif nb < 800:
            closer = np.array(np.ma.argmin(np.ma.abs(np.ma.subtract(l_tot,nb)), axis = 1))
            
            #substitute Rrs with bandshifted results where difference is > params.delta_lambda
            if nb == 400:
                maximum_400 = 6
            else:
                maximum_400 = 10
            RRS_prec = getattr(Rrs_group,'Rrs%s' %str(int(round(nb))))
            diff = (np.ma.abs(np.ma.subtract(l_tot[np.arange(0,closer.size),np.array(closer)],nb)))
            getattr(Rrs_group,'Rrs%s_shift_mask' %str(int(round(nb))))
            l_closer = l_tot[np.arange(0,closer.size),np.array(closer)]
            rrs_closer = np.ma.masked_array(rrs_tot[np.arange(0,closer.size),np.array(closer)],diff>maximum_400)
            RRS_retrived = band_shifting(adg443,bbp443,aph443,rrs_group_aux,np.full(timing.shape,nb),l_closer,params,rrs_closer)
            #substitute values with band_shifted where delta lambda > set distance
            RRS_prec[RRS_prec.mask] = RRS_retrived[RRS_prec.mask]

            setattr(Rrs_group,'Rrs%s' %str(int(round(nb))),RRS_prec)      
    
    #set shif_mask to 1 if final Rrs value was retrieved from bandshifting
    for nb in np.array(config.sensor_bands):
        curr = getattr(Rrs_group,'Rrs%s' %str(int(round(nb))),Rrsx.mask)
        unmasked = getattr(Rrs_group,'Rrs%s_shift_mask' %str(int(round(nb))))
        unmasked = np.ma.masked_array(unmasked,curr.mask)
        setattr(Rrs_group,'Rrs%s_shift_mask' %str(int(round(nb))),unmasked)
    return Rrs_group, E0_matrix

if __name__ == '__main__':
    main()  


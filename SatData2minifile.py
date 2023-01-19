#!/usr/bin/env python
# coding: utf-8
#%%
from netCDF4 import Dataset
from scipy.interpolate import griddata
import os
import math
import numpy as np
import pandas as pd
import argparse

import workflow_common as wfc

import OLCI_BRDF


'''
Minifile creation from SatData (Satellite product)

Purpose of this script: create "Minifiles" from L2 products in their original format.
Currently operational for the following combinations of:

platform/sensors-processor-level:

S3x/OLCI-IPF-L1 [x=A,B,C,D]
S3x/OLCI-IPF-L2 [x=A,B,C,D]
Aqua/MODIS-SeaDAS-L2
x/VIIRS-SeaDAS-L2 [x=Suomi-NPP,NOAA20]

author: Juan Ignacio Gossn (EUMETSAT)
'''

############# AUXILIARY FUNCTIONS #############
# NB: To be used only as auxiliary functions to SatData2minifile_main

def unnest_netcdf4_variables(nc,ncVars={},varGroup=[]):
    '''
    Purpose of this function:
    Returns a dictionary (ncVars) containing all the variables nested in different group levels in the input netCDF4 file (nc).

    e.g. If a variable in nc is named X and belongs to group B nested in group A, unnest_netcdf4_variables will add an
        entry to ncVars of key '/A/B/X' and the 'value' of this variable (<class 'netCDF4._netCDF4.Variable'>).
    e.g. If a variable X is unnested (i.e. belongs to no group inside the nc file), then the key will be simply "X".

    ncVars and varGroup should NOT be specified, since they should be initialized empty by default
        NB: function may not work properly otherwise.

    :param nc: netCDF4 file as read by netCDF4.Dataset (<class 'netCDF4._netCDF4.Dataset'>), input netCDF4 file to be "unnested" (i.e.)
    :param ncVars: dictionary (optional, default: {}), leave DEFAULT value.
    :param varGroup: list (optional, default: []), leave DEFAULT value.
    :return: ncVars: dictionary, containing the nc variables as entries (see "Purpose of this function" for more detail.)

    '''
    variables = nc.variables
    for v0,v in variables.items():
        ncVars['/' + '/'.join(varGroup + [v0])] = v
    groups = list(nc.groups.keys())
    if groups:
        for group in groups:
            unnest_netcdf4_variables(nc[group],ncVars=ncVars,varGroup=varGroup + [group])
    return ncVars

def ld(self):
    """
    Purpose of this function:
    Abbreviated form of numpy.longdouble
    """
    return np.longdouble(self)

def locatePixel(lat, lon, latStation, lonStation):
    '''
    Purpose of this function:
    Locates the less distant pixel to the validation site (orthodromic angle minimization)

    WARNING: lat and lon rasters will be reoriented according to 'rasterOrientation' function
    centroid will be returned according to the reoriented lat lon rasters.

    :param lat: NxM numpy.array, Latitude raster (Decimal degrees North).
    :param lon: NxM numpy.array, Longitude raster (Decimal degrees East).
    :param latStation: float, Latitude at match-up site (Decimal degrees North).
    :param lonStation: float, Latitude at match-up site (Decimal degrees East).
    :return:
        centroid: 2x1 numpy.array, The row/column pair (i.e. in L1B/L2 geometry) of the closest pixel to the in situ location.
        Lat_centroid: float, Latitude  at centroid pixel
        Lon_centroid: float, Longitude at centroid pixel
    '''
    assert (lat.shape == lon.shape)
    assert (type(float(latStation)) == type(float(lonStation)) == float)

    lat = ld(lat) # NB: if ld not applied, precision of the orthodromic angle minimization may not suffice.
    lon = ld(lon)
    latStation = ld(latStation)
    lonStation = ld(lonStation)

    # Degree to radian conversion factor
    rd = ld(math.pi / 180)
    # Orthodromic distance
    dS = np.arccos(np.sin(ld(lat) * rd) * np.sin(latStation * rd) + \
                   np.cos(ld(lat) * rd) * np.cos(latStation * rd) * np.cos((ld(lon) - lonStation) * rd))

    # dS.argmin: given as linear index, must be tranformed to 2D index (done with np.unravel_index)
    centroid = np.unravel_index(dS.argmin(), np.shape(dS))

    Lat_centroid = lat[centroid[0], centroid[1]]
    Lon_centroid = lon[centroid[0], centroid[1]]

    # Out of scene test: if centroid is found at the edge of the raster (edgeCon = True), then the in situ location
    #   (latStation,lonStation) is assumed to be out of scene.
    edgeCon = (centroid[0] == 0) or (centroid[1] == 0) or (centroid[0] - 1 == np.shape(lat)[0]) or (
                centroid[1] - 1 == np.shape(lat)[1])
    if edgeCon:
        Lat_centroid = np.nan
        Lon_centroid = np.nan

    return centroid, Lat_centroid, Lon_centroid

def BRDF2MF(MF, setInfo, FS, options):
    '''
    Purpose of function:
    Add BRDF factors to minifile 'MF' if specified in format specifications 'FS'.
        These factors are taken from the corresponding ADF file (options['path_BRDF_ADF'])

    NB: Only supported for SatData comming from S3x/OLCI-IPF-L2 [x = A,B,C,D]
    NB: Leaves minifile MF unchanged if FS['minifiles_apply_BRDF'] is False.

    :param MF: netCDF4 file (<class 'netCDF4._netCDF4.Dataset'>), minifile
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main
    :return: (nothing)
    '''

    BRDF_scheme = options['satellite_BRDF']

    if (FS['SatData_BRDF'] == 'noBRDF') and (BRDF_scheme != 'noBRDF'):

        Processor = setInfo['Processor']
        Sensor    = setInfo['Sensor']

        if (Processor.split('-')[0] == 'IPF') and (Sensor == 'OLCI') and (BRDF_scheme == 'M02'):
            # BRDF
            BRDF_inputs = OLCI_BRDF.OLCIL2_2_BRDF_inputs(MF, L2type='minifile')

            path_BRDF_ADF = os.path.join(options['path_CODE_HOME'],'BRDF','OL_2_OCP_AX.nc')
            specBRDF, BRDF_Bands_wavelengths = OLCI_BRDF.BRDF(path_BRDF_ADF, BRDF_inputs)

            bands = [float(b) for b in wfc.splitS(FS['bands'])]
            BRDF_Bands = []
            for band in BRDF_Bands_wavelengths:
                BRDF_Bands += [i + 1 for i, x in enumerate(np.abs(bands - band) < 1) if x]

            MF.createDimension('BRDF_Bands', size=len(BRDF_Bands))

            MF.createVariable('BRDF_Bands',
                               'int8',
                               ('BRDF_Bands'),
                               zlib=True,
                               shuffle=True,
                               complevel=2)
            MF['BRDF_Bands'][:] = BRDF_Bands

            MF.createVariable('BRDF',
                               'double',
                               ('rows', 'columns', 'BRDF_Bands'),
                               zlib=True,
                               shuffle=True,
                               complevel=2)
            MF['BRDF'][:] = specBRDF
            # Apply BRDF to Rrs:
            for v in range(1,21):
                bandName = 'Oa%02d_reflectance' % v
                if bandName in MF.variables:
                    if v < 11:
                        MF[bandName][:] = MF[bandName][:]*MF['BRDF'][:][:,:,v]
        else:
            raise ValueError('Not implemented for scheme %s, processor %s and sensor %s' % (BRDF_scheme,Processor, Sensor))

def sliceTie2minifileWindow(SatData, dimCrop, setInfo, FS, options):
    '''
    Purpose of this function:
    If specified in FS (file structure) dictionary (FS['minifiles_apply_tie-point-regridding'] = True), then perform
    slicing of lat and lon rasters given in tie-point space (latTie and lonTie) to full grid in the horizontal
    extension of the minifile. Also specify how to slice products whose horizontal dimensions are in tie-point space.
    For standard OLCI L2, these are Solar/Viewing Zenith/Azimuth Angles, etc..

    In other words: selects the subset of tie-points relevant to the selected minifile window in order to reduce the
    interpolation time in the regridding process over products originally defined in tie-point space.

    NB: Only supported for SatData comming from S3x/OLCI-IPF-L2 [x = A,B,C,D].
    NB: Only executed if FS['minifiles_apply_tie-point-regridding'] = True (FS: dictionary, specifying File Structure
        of the input SatData, depending on platform, sensor, processor and level).
    NB: Slicing is only done if dimension is NOT subsampled in the "tie space", i.e. if subsampling factor
        (either along- or across-track) is 1 - i.e. no subsampling over this dimension -  then it slices in that
        dimension in the same way as the original lat and lon rasters.

    :param SatData: string, complete path to SatData file/directory.
    :param dimCrop: dictionary, containing list of horizontal spatial dimensions which must be sliced
        (e.g. 'rows' and 'columns'). keys: names of the dimensions. values: corresponding slices.
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main
    :return:
        latTie: NxM numpy.array, sliced-to-minifile-window latitude  raster in the tie-point space.
        lonTie: NxM numpy.array, sliced-to-minifile-window longitude raster in the tie-point space.
        dimCrop: the following keys are added: tie_rows and tie_columns.
    '''

    Processor = setInfo['Processor']
    Sensor    = setInfo['Sensor']

    if FS['minifiles_apply_tie-point-regridding']:
        if (Processor.split('-')[0] == 'IPF') and (Sensor == 'OLCI'):
            coordTie = Dataset(os.path.join(SatData, 'tie_geo_coordinates.nc'), 'r', format='NETCDF4')
            latTie = coordTie['latitude'][:, :]
            lonTie = coordTie['longitude'][:, :]
            ac_subsampling_factor = coordTie.ac_subsampling_factor
            al_subsampling_factor = coordTie.al_subsampling_factor

            # if subsampling factor (either along- or across-track) is 1 - i.e. no subsampling over this dimension -
            # then slice in that dimension in the same way as the original lat and lon rasters.

            if al_subsampling_factor == 1:
                alTie = [np.int(dimCrop['rows'][0]), np.int(dimCrop['rows'][1])]
            else:
                alTie = [None, None]

            if ac_subsampling_factor == 1:
                acTie = [np.int(dimCrop['columns'][0]), np.int(dimCrop['columns'][1])]
            else:
                acTie = [None, None]

            dimCrop['tie_rows'] = alTie
            dimCrop['tie_columns'] = acTie

            latTie = latTie[(slice(alTie[0], alTie[1]), slice(acTie[0], acTie[1]))]
            lonTie = lonTie[(slice(alTie[0], alTie[1]), slice(acTie[0], acTie[1]))]
        else:
            raise ValueError('Not implemented for %s and %s' % (Processor, Sensor))
    else:
        latTie = None
        lonTie = None

    return latTie, lonTie, dimCrop

def regridTie2Full(SatDataNcfile,variable,varRaster,lat,lon,latTie,lonTie,setInfo,FS,options,margin):
    '''
    Purpose of this function:
    Perform bilinear interpolation over variables defined in tie_grid points, otherwise, simply slice.

    NB: tie-point-to-full re-gridding only supported for SatData comming from S3x/OLCI-IPF-L2 [x = A,B,C,D].

    :param SatDataNcfile: string, full path to SatData netCDF4 file (for OLCI-IPF a file contained in the SatData directory).
    :param variable: netCDF4 variable (<class 'netCDF4._netCDF4.Variable'>), to be re-gridded from tie to full grid.
    :param varRaster: N_TIExM_TIExZ numpy.array, variable values in tie-point space.
    :param lat: NxN numpy.array (N=miniFile_winSize), latitude  in minifile window, in full grid.
    :param lon: NxN numpy.array (N=miniFile_winSize), longitude in minifile window, in full grid.
    :param latTie: N_TIExM_TIE numpy.array, latitude  in tie-point space (prev. sliced, see sliceTie2minifileWindow)
    :param lonTie: N_TIExM_TIE numpy.array, longitude in tie-point space (prev. sliced, see sliceTie2minifileWindow)
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main.
    :return:
        varRaster_regridded: NxMxZ numpy.array, variable values regridded to full-grid space (within minifile window).
    '''


    Processor = setInfo['Processor']
    Sensor    = setInfo['Sensor']

    if FS['minifiles_apply_tie-point-regridding']:
        miniFile_winSize = int(options['miniFile_winSize'])
        if (Processor.split('-')[0] == 'IPF') and (Sensor == 'OLCI'):
            if ('tie_rows' in variable.dimensions) and ('tie_columns' in variable.dimensions) and os.path.basename(SatDataNcfile).startswith('tie_'):
                if len(np.shape(varRaster))>2: # 3D variable (e.g. winds, tie_meteo.nc)
                    Z = np.shape(varRaster)[2]
                    #CH
                    # varRaster_regridded = np.ma.zeros((miniFile_winSize, miniFile_winSize, Z))
                    varRaster_regridded = np.ma.zeros((miniFile_winSize+2*margin, miniFile_winSize+2*margin, Z))
                    for z in range(Z):
                        varRaster_interp = griddata(np.transpose((latTie.ravel(), lonTie.ravel())), varRaster[:,:,z].ravel(),
                                           np.transpose((lat.ravel()   , lon.ravel())   ), method='linear')
                        varRaster_regridded[:,:,z] = np.reshape(varRaster_interp, np.shape(lat))
                else:
                    varRaster_interp = griddata(np.transpose((latTie.ravel(), lonTie.ravel())), varRaster.ravel(),
                                                np.transpose((lat.ravel()   , lon.ravel()   )), method='linear')
                    # if np.any(np.isnan(varRaster_interp)):
                    #     varRaster_interp_nearest = griddata(np.transpose((latTie.ravel(), lonTie.ravel())), varRaster.ravel(),
                    #                             np.transpose((lat.ravel()   , lon.ravel()   )), method='nearest')
                    #     varRaster_interp[np.isnan(varRaster_interp)] = varRaster_interp_nearest[np.isnan(varRaster_interp)]
                    varRaster_regridded = np.reshape(varRaster_interp, np.shape(lat))
            else:
                varRaster_regridded = varRaster.copy()
        else:
            raise ValueError('Not implemented for %s and %s' % (Processor, Sensor))
    else:
        varRaster_regridded = varRaster.copy()
    return varRaster_regridded

def MFspecifications(minifile, setInfo, FS, options):
    '''
    Purpose of this function:
    Specify descriptive attributes in the minifile: institution, title, centre and comment.
    Specify attributes to be copied in the 'source' group in the minifile

    :param minifile: string, /full/path/to/minifile.
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main.
    :return:
        MF_Global_attrs0: dictionary, specifying a subset of global attributes to be added to minifile.
        MF_Source_attrs0: dictionary, specifying a subset of        attributes to be added to minifile in group 'Source'.
    '''
    minifile_basename = os.path.basename(minifile)

    Platform   = setInfo['Platform']
    Sensor     = setInfo['Sensor']
    Level      = setInfo['Level']
    Resolution = setInfo['Resolution']
    Processor  = setInfo['Processor']

    MF_Global_attrs0 = {}

    MF_Global_attrs0['comment'    ] = FS['minifiles_comment']
    MF_Global_attrs0['institution'] = FS['minifiles_institution']
    MF_Global_attrs0['title'      ] = "%s %s %s %s, extraction subset data." % (Platform,Sensor,Level,Resolution)

    centre = FS['minifiles_centre']
    if centre.startswith('basename'):
        # e.g. basename:_-4, then centre = minifile_basename.split('_')[-4]
        centre = minifile_basename.split(centre.split(':')[1][0])[int(centre.split(':')[1][1:])]

    MF_Global_attrs0['centre'] = centre

    MF_Source_attrs0 = wfc.splitS(FS['minifiles_source-attribute-list'])

    return MF_Global_attrs0, MF_Source_attrs0

def minifileName(SatData,stationLat,stationLon,setInfo,options):
    '''
    Returns /full/path/to/minifile according to the inputs...

    :param SatData: a string, /full/path/to/SatData
    :param stationLat: a float, latitude of station, degrees North
    :param stationLon: a float, longitude of station, degrees East
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main.
    :return:
    minifile, a string, /full/path/to/minifile
    '''

    pathOut    = os.path.join(options['path_output'],'MINIFILES')

    # The name of the minifile follows the name of the original SatData, except that a suffix is added indicating the lat/lon of the centroid
    minifiles_suffix = wfc.minifileSuffix(stationLat,stationLon,int(options['miniFile_winSize']))
    minifile = os.path.basename(SatData) + minifiles_suffix

    minifile = os.path.join(pathOut,minifile)

    return minifile

############# MAIN FUNCTION #############

def SatData2minifile_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options):
    '''
    Purpose of this function:
    Generate minifile from SatData.

    Minifiles are netCDF files where a subset of selected relevant information from a SatData is gathered.
    These netCDFs are sliced according to a window of 'miniFile_winSize' size (typically 25x25 px^2, or 5x5 px^2),
    whose centroid is determined according to the pixel of minimum orthodromic distance to the pair
    (latStation,lonStation) associated to station stationID.

    In minifiles obtained from IPF OLCI products, the geometric variables such as solar and viewing angles are
    bi-linearly interpolated from the tie-point grid into the regular grid of the product.
    (i.e. the same lat-lon grid as water reflectances and other geophysical products).

    For IPF OLCI level 2 products, a set of BRDF normalisation factors are obtained over each pixel
    from the selected window, and assigned to specific bands.

    These BRDF factors are currently (05.01.2022) obtained from the R, f, Q tables obtained from OLCI's OCP_AX file,
    following Morel, Antoine and Gentili 2002 approach.
    These LUTs are indexed by:
        geometry (solar/viewing angles),
        wavelength,
        wind speed,
        aerosol optical thickness, and
        chlorohyll concentration.


    :param SatData: string, /path/to/input/SatData
    :param minifile: string, /path/to/output/minifile
    :param stationLat: float, Latitude of the station, decimal degrees North
    :param stationLon: float, Longitude of the station, decimal degrees East
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifile_main.
    :return:
        status: string, can be either:
            'OK' if processing is OK.
            'OutOfScene' if centroid falls in the edge of the product (see locatePixel)
            'AlreadyExists' if minifile already exists.
    '''
    # Initially, keep an extra edge of width MARGIN to avoid problems with interpolation from tie-points to full grid
    margin = 2

    # miniFile_winSize should be an odd number
    miniFile_winSize = int(options['miniFile_winSize'])
    try:
        assert(miniFile_winSize%2 == 1)
    except:
        raise IOError('miniFile_winSize should be an odd number, not %i' % miniFile_winSize)

    # Do not execute if minifile already exists
    if os.path.exists(minifile):
        print('Minifile already exists!')
        status = 'AlreadyExists'
        return status

    ## Find centroid
    latFile = os.path.sep.join([SatData] + FS['SatData_latitude'].split(':')[:-1])
    lat = Dataset(latFile, 'r', format='NETCDF4')[FS['SatData_latitude'].split(':')[-1]][:,:]

    lonFile = os.path.sep.join([SatData] + FS['SatData_longitude'].split(':')[:-1])
    lon = Dataset(lonFile, 'r', format='NETCDF4')[FS['SatData_longitude'].split(':')[-1]][:,:]

    # Check if lat and lon have the same shape (they should!)
    try:
        assert (lat.shape == lon.shape)
    except:
        raise ValueError('Latitude and Longitude rasters should have the same shape! Something wrong with SatData')

    rows0,columns0 = lat.shape

    centroid, Lat_centroid, Lon_centroid = locatePixel(lat, lon, stationLat, stationLon)

    Location0 = {'Site'     : setInfo['SetID'],
                 'Latitude' : stationLat,
                 'Longitude': stationLon}

    # CH
    # winSizeHalf = miniFile_winSize//2
    winSizeHalf = miniFile_winSize//2 + margin # Initially, keep an extra edge of width MARGIN to avoid problems with
    # interpolation from tie-points to full grid

    dimCrop = {}

    dimCrop['rows'   ] = [centroid[0] - winSizeHalf, centroid[0] + winSizeHalf + 1]
    dimCrop['columns'] = [centroid[1] - winSizeHalf, centroid[1] + winSizeHalf + 1]


    lon = lon[dimCrop['rows'][0]:dimCrop['rows'][1],dimCrop['columns'][0]:dimCrop['columns'][1]]
    lat = lat[dimCrop['rows'][0]:dimCrop['rows'][1],dimCrop['columns'][0]:dimCrop['columns'][1]]

    # if centroid of the window falls too close (less than miniFile_winSize//2) to the edge of the SatData raster, then the extraction is considered out of scene.
    # CH
    if np.shape(lat) != (miniFile_winSize+2*margin, miniFile_winSize+2*margin):
    # if np.shape(lat) != (miniFile_winSize,miniFile_winSize):
        status = 'outOfScene'
        print(status)
        return status

    MF = Dataset(minifile, 'w') # the output netCDF

    #################### Tie...##############################
    ###### Slice tie grid to the region spanned by the window
    # (to then reduce the time needed to perform the bilinear interpolation of the SAA, SZA, RAA to the proper grid)
    latTie, lonTie, dimCrop = sliceTie2minifileWindow(SatData, dimCrop, setInfo, FS, options)


    #################### END Tie ##############################

    # Specifications on SatData structure given in FS (taken from file structure config. file)
    if FS['SatData_single_netcdf']:
        SatDataNcfiles = [SatData]
    elif not FS['SatData_single_netcdf']:
        SatDataNcfiles = sorted([os.path.join(SatData,SatDataNcfile) for SatDataNcfile in os.listdir(SatData)])
        exceptFiles = wfc.splitS(FS['minifiles_except-files'])
        for exceptFile in exceptFiles:
            try:
                SatDataNcfiles.remove(os.path.join(SatData,exceptFile))
            except:
                raise IOError('%s not in SatData directory' % exceptFile)
    else:
        raise ValueError('SatData_single_netcdf in FS should be either "True" or "False"')


    Globals_Flag = True; Extraction_flag = True

    # Main iteration over the SatData netcdf file or netcdf files present in the SatData directory
    for SatDataNcfile in SatDataNcfiles:
        SatData0 = Dataset(SatDataNcfile, 'r', format='NETCDF4')

        # Copy global attributes only once (from first netCDF)
        if Globals_Flag:
            SatData0_Globals = SatData0.__dict__
            Globals_Flag = False

        dimensions_old_new = {}
        if 'minifile_dimension_replace' in FS:
            dimChanges = wfc.splitS(FS['minifile_dimension_replace'])
            for dimChange in dimChanges:
                dimensions_old_new[dimChange.split(':')[0]] = dimChange.split(':')[1]

        # Copy dimensions and re-define rows and columns according to miniFile_winSize
        for dim, dimension in SatData0.dimensions.items():
            if dim in dimensions_old_new:
                dim = dimensions_old_new[dim]
            else:
                dimensions_old_new[dim] = dim
            if dim in MF.dimensions:
                continue
            # dimCrop = rows and columns
            if dim not in dimCrop:
                sizeDim = len(dimension)
            else:
                sizeDim = miniFile_winSize
            MF.createDimension(dim, (sizeDim if not dimension.isunlimited() else None))

        # Iterate over all variables inside the netcdf (including those nested in groups)...
        ncVariables = unnest_netcdf4_variables(SatData0,ncVars={},varGroup=[])
        for name, variable in ncVariables.items():

            if name in wfc.splitS(FS['minifiles_except-variables']):
                continue

            nameDst = name.split('/')[-1]
            newdimensions = tuple([dimensions_old_new[dim] for dim in variable.dimensions])
            # print(SatDataNcfile,name,nameDst)
            # Create new variable in output netcdf (MF)
            MF.createVariable(nameDst,
                               variable.datatype,
                               newdimensions,
                               zlib=variable.filters()['zlib'],
                               shuffle=variable.filters()['shuffle'],
                               complevel=variable.filters()['complevel'])
            # copy variable attributes all at once via dictionary (no info on dimensions included in variable attributes)
            MF[nameDst].setncatts(SatData0[name].__dict__)
            varRaster = SatData0[name][:]
            slices = []

            # Slice accroding to rows and columns (or tie_rows, tie_columns if tie variable)
            for dim, dimname in enumerate(SatData0[name].dimensions):
                if dimname in dimCrop: # e.g. tie_rows, rows
                    slices += [slice(dimCrop[dimname][0], dimCrop[dimname][1])]
                elif dimensions_old_new[dimname] in dimCrop: # e.g. number of pixels
                    slices += [slice(dimCrop[dimensions_old_new[dimname]][0], dimCrop[dimensions_old_new[dimname]][1])]
                else:
                    slices += [slice(None,None,None)]

            varRaster = varRaster[tuple(slices)] # if slices not modified during above for loop, varRaster_regridded remains the same
            varRaster_regridded = regridTie2Full(SatDataNcfile,variable,varRaster,lat,lon,latTie,lonTie,setInfo, FS, options, margin)

            # Crop edge to recover the original size of the window:
            indx = [slice(None)] * variable[:].ndim
            for v0,varDim in enumerate(variable.dimensions):
                if varDim in dimCrop.keys():
                    indx[v0] = slice(margin,-margin)
            varRaster_regridded = varRaster_regridded[tuple(indx)]

            MF[nameDst][:] = varRaster_regridded
        # Create Extraction group with details of the slicing performed to obtain the minifile
        if Extraction_flag:
            Extraction = MF.createGroup("Extraction")

            Extraction_input = Extraction.createGroup("Input")
            Extraction_input_rows = Extraction_input.createGroup("rows")
            Extraction_input_rows.Start = 1
            Extraction_input_rows.Stop  = rows0
            Extraction_input_rows.Step  = 1
            Extraction_input_rows.Size  = rows0

            Extraction_input_columns = Extraction_input.createGroup("columns")
            Extraction_input_columns.Start = 1
            Extraction_input_columns.Stop  = columns0
            Extraction_input_columns.Step  = 1
            Extraction_input_columns.Size  = columns0

            Extraction_output = Extraction.createGroup("Output")

            Extraction_output_rows = Extraction_output.createGroup("rows")
            Extraction_output_rows.Start = dimCrop['rows'][0] + margin # 2022.05.06: extra pixel supressed (an edge of width "margin" px was added to avoid problems with tie2full re-gridding of SZA, OAA, etc)
            Extraction_output_rows.Stop  = dimCrop['rows'][1] - margin
            Extraction_output_rows.Step  = 1
            Extraction_output_rows.Size  = dimCrop['rows'][1] - dimCrop['rows'][0] - 2*margin

            Extraction_output_columns = Extraction_output.createGroup("columns")
            Extraction_output_columns.Start = dimCrop['columns'][0] + margin
            Extraction_output_columns.Stop  = dimCrop['columns'][1] - margin
            Extraction_output_columns.Step  = 1
            Extraction_output_columns.Size  = dimCrop['columns'][1] - dimCrop['columns'][0] - 2*margin

            Extraction_flag = False

    # Obtain BRDF factors (if specified in file structure parameters, FS)
    BRDF2MF(MF, setInfo, FS, options)

    #  Keep pixel-by-pixel central wavelength and FWHM (Full Width at Half Maximum) --> IPF/OLCI-specific.
    pass

    # Add Global and Source attributes

    MF_Global_attrs0, MF_Source_attrs0 = MFspecifications(minifile, setInfo, FS, options)

    MF_Global_attrs = {key: val for (key,val) in SatData0_Globals.items() if key not in MF_Source_attrs0}
    MF_Source_attrs = {key: val for (key,val) in SatData0_Globals.items() if key     in MF_Source_attrs0}

    MF_Global_attrs['comment'    ] = MF_Global_attrs0['comment'    ]
    MF_Global_attrs['institution'] = MF_Global_attrs0['institution']
    MF_Global_attrs['centre'     ] = MF_Global_attrs0['centre'     ]
    MF_Global_attrs['title'      ] = MF_Global_attrs0['title'      ]

    MF.setncatts(MF_Global_attrs)

    # Source group
    if len(MF_Source_attrs) > 0:
        Source = MF.createGroup("Source")
        Source.setncatts(MF_Source_attrs)

    # Location group
    Location = MF.createGroup("Location")
    for (key,val) in Location0.items():
        setattr(Location, key, val)

    MF.close()

    status = 'OK'
    return status

def SatData2minifile_batch(options):
    '''
    Purpose of this function:
    Create minifiles according to parameters specified in 'options'

    :param options: dictionary, obtained from parsing config.ini file.
        satellite_datasets: a CSV whose entries (rows) correspond to each of the sets of minifiles to be created.
            This CSV must contain the following fields (columns):
                SetID: a site name, e.g. 'Perth'
                Lat: a float, reported in situ latitude
                Lon: a float, reported in situ longitude
                Platform: Satellite platform (e.g. S3A, Aqua, Suomi-NPP)
                Sensor: Satellite sensor e.g. OLCI, MODIS, VIIRS
                Level: either L1 or L2
                Processor: Processor family (for the moment only 'IPF' and 'SeaDAS' supported)
                Resolution: e.g. FR (full resolution), RR (reduced resolution) or 1000 (resolution in meters)
                path_to_SatData: full path to SatData.
                path_to_minifiles: full path to minifiles.

                NB: could contain other additional fields, but not mandatory at this stage

    Additionally, two log files will be created in path_to_minifiles with the list of SatData (full path string) ...
        i.  not co-llocated with the desired Lat,Lon pair (outOfSceneLog), and
        ii. in which SatData2minifile_main function presented any other kind of error (errorSceneLog),

        If i. and ii. log files already exist, files listed in either log won't be re-run.
    :return: (nothing)
    '''
    satellite_datasets = pd.read_csv(os.path.join(options['path_output'],'satellite_datasets.csv'),header=0, dtype=str).fillna('NA').apply(lambda x: x.str.strip())
    path_to_SatDataLists   = os.path.join(options['path_output'],'SatDataLists')
    path_to_minifilesLists = os.path.join(options['path_output'],'minifilesLists')

    if not os.path.exists(path_to_minifilesLists):
        os.mkdir(path_to_minifilesLists)

    for _,setInfo in satellite_datasets.iterrows():
        FS = wfc.fileStruct(setInfo,options)

        pathOut = os.path.join(options['path_output'],'MINIFILES')
        if not os.path.exists(pathOut):
            os.makedirs(pathOut)

        setID = wfc.setInfo2setID(setInfo)

        path_to_SatDataList = os.path.join(path_to_SatDataLists,'SatDataList_' + setID)

        #############################################
        SatDatas = [SatData.replace('\n','') for SatData in open(path_to_SatDataList, 'r').readlines()]
        if not SatDatas:
            print('No SatData found for %s!' % setID)
        #############################################


        for SatData in SatDatas:
            if ('Lat' in setInfo) and ('Lon' in setInfo):
                stationLats = [float(setInfo['Lat'])]
                stationLons = [float(setInfo['Lon'])]
            elif 'path_to_latLonTimeRanges' in setInfo:
                path_to_latLonTimeRanges = path_to_SatDataList + '_latLonTimeRanges'
                try:
                    latLonTimeRanges = pd.read_csv(path_to_latLonTimeRanges)
                    # Stations to which the SatData is matched
                    SatDatasStation = latLonTimeRanges[setID].str.contains(os.path.basename(SatData)).fillna(False)
                    stationLats = latLonTimeRanges.loc[SatDatasStation,'Lat']
                    stationLons = latLonTimeRanges.loc[SatDatasStation,'Lon']
                except:
                    raise IOError('%s should exist! And it should at least contain columns "Lat", "Lon", and "%s"' % (path_to_latLonTimeRanges,setID))
            else:
                raise ValueError('Either "path_to_latLonTimeRanges" or both "Lat" and "Lon" fields must be determined in satellite_datasets.csv')

            for stationLat,stationLon in zip(stationLats,stationLons):
                minifile = minifileName(SatData,stationLat,stationLon,setInfo,options)

                print('Creating minifile: %s' % os.path.basename(minifile))
                outOfScene = wfc.listlog(path_to_minifilesLists, 'outOfSceneLog_' + setID, minifile)
                errorScene = wfc.listlog(path_to_minifilesLists, 'errorSceneLog_' + setID, minifile)

                # status = SatData2minifile_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options)

                if outOfScene:
                    print('minifile window falls partially/totally out of satellite product!')
                    continue
                if errorScene:
                    print('Problem processing minifile')
                    continue

                try:
                    status = SatData2minifile_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options)
                    if status == 'outOfScene':
                        print('minifile window falls partially/totally out of satellite product!')
                        wfc.append2listlog(path_to_minifilesLists, 'outOfSceneLog_' + setID, minifile)
                except:
                    print('Problem processing minifile')
                    wfc.append2listlog(path_to_minifilesLists, 'errorSceneLog_' + setID, minifile)
                    continue

                # if no error found, write to minifile list
                outOfScene  = wfc.listlog(path_to_minifilesLists, 'outOfSceneLog_' + setID, minifile)
                errorScene  = wfc.listlog(path_to_minifilesLists, 'errorSceneLog_' + setID, minifile)
                inListScene = wfc.listlog(path_to_minifilesLists, 'minifilesList_' + setID, minifile)

                if (not outOfScene) and (not errorScene) and (not inListScene):
                    wfc.append2listlog(path_to_minifilesLists, 'minifilesList_' + setID, minifile)


if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    # Config file must contain
    [global]
    path_CODE_HOME: path to EDB workflow code

    [satellite]
    satellite_datasets: /full/path/to/satellite_datasets.csv containing specifications on the sets of interest
    (SetID,Lat,Lon,Platform,Sensor,Level,Processor,Collection,Resolution,path_to_SatData,path_to_minifiles,path_to_EDB,path_to_timeRanges)

    [minifiles]
    path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    NB: could contain other additional fields, but not mandatory at this stage
    '''

    parser = argparse.ArgumentParser(description="Creation of OLCI Minifiles")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/path/to/config_file.ini'


    ####################################################################################################################

    options = wfc.config2options(config_file.config_file)

    SatData2minifile_batch(options)
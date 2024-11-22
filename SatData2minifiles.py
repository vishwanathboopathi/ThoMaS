#!/usr/bin/env python
# coding: utf-8
#%%
from netCDF4 import Dataset
from scipy.interpolate import griddata
import os
import shutil
import math
import numpy as np
import pandas as pd
import argparse
import latLonTime2SatData as L2S

import workflow_common as wfc


'''
Minifile creation from SatData (Satellite product)
Purpose of this script: create "Minifiles" from L2 products in their original format.

author: Juan Ignacio Gossn (EUMETSAT)
'''

############# AUXILIARY FUNCTIONS #############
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
    cos_phi = np.sin(ld(lat) * rd) * np.sin(latStation * rd) + \
                   np.cos(ld(lat) * rd) * np.cos(latStation * rd) * np.cos((ld(lon) - lonStation) * rd)

    # NB: np.clip is used because cos_phi may return values (very slightly, in the order of the np.longdouble precision)
    # higher than 1 in the exceptional case in which (lat,lon)_insitu coincides (in the order of the np.longdouble precision)
    # with the (lat,lon) of a given pixel, thus arcosine returns NaN.
    dS = np.arccos(np.clip(cos_phi,None,1))

    # Replace NaN by infinity to avoid problems in the minimization
    dS[np.isnan(dS)] = np.inf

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

def longitudeAntiGreenwichRedefine(lon,lonTie):
    '''
    Purpose: If scene contains the Anti-Greenwich meridian (test: delta_lon>180), transform longitude to Anti-Greenwich
    convention.

    :param lon: NxN numpy.array (N = minifiles_winSize), Longitude raster (Decimal degrees East).
    :param lonTie: MxK numpy.array, Longitude raster defined at tie-grid points (Decimal degrees East).
    '''

    lonMax = np.max(lon.ravel())
    lonMin = np.min(lon.ravel())

    lonTieMax = np.max(lonTie.ravel())
    lonTieMin = np.min(lonTie.ravel())

    if (lonMax - lonMin > 180) or (lonTieMax - lonTieMin > 180):# AntiGreenwich condition
        # Transform longitude to Anti-Greenwich convention to make the slicing of tie grid points more efficient.
        # NB: May not be more efficient if the North/South pole is included in SatData,
        # because in that case lonMax - lonMin = 360
        lonTie = lonTie + 180
        lon    = lon    + 180

        lonTie[lonTie>180] = lonTie[lonTie>180] - 360
        lon[lon>180] = lon[lon>180] - 360

    return lon, lonTie

def sliceTie2minifileWindow(SatData, lat, lon, dimCrop, setInfo, FS):
    '''
    Purpose of this function:
    If specified in FS (file structure) dictionary (FS['minifiles_apply_tie-point-regridding'] = True), then perform
    slicing of latTie and lonTie rasters (latitude and longitude given in tie-point space) to full grid in the horizontal
    extension of the minifile. Also specify how to slice products whose horizontal dimensions are in tie-point space.
    For standard OLCI L2, these are Solar/Viewing Zenith/Azimuth Angles, etc..

    In other words: selects the subset of tie-points relevant to the selected minifile window in order to reduce the
    interpolation time in the regridding process over products originally defined in tie-point space.

    NB: Only supported for SatData comming from S3x/OLCI-IPF-L2 [x = A,B,C,D].
    NB: Only executed if FS['minifiles_apply_tie-point-regridding'] = True (FS: dictionary, specifying File Structure
        of the input SatData, depending on platform, sensor, processor and level).

    :param SatData: string, complete path to SatData file/directory.
    :param dimCrop: dictionary, containing list of horizontal spatial dimensions which must be sliced
        (e.g. 'rows' and 'columns'). keys: names of the dimensions. values: corresponding slices.
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure
    :return:
        latTie: NxM numpy.array, Latitude in the tie-point space sliced to minifile window.
        lonTie: NxM numpy.array, Longitude in the tie-point space sliced to minifile window.
        dimCrop: the following keys are added: tie_rows and tie_columns.
    '''

    Processor = setInfo['Processor']
    Sensor    = setInfo['Sensor']

    if FS['minifiles_apply_tie-point-regridding']:
        if (Processor.split('-')[0] == 'IPF') and (Sensor == 'OLCI'):
            coordTie = Dataset(os.path.join(SatData, 'tie_geo_coordinates.nc'), 'r', format='NETCDF4')
            latTie = coordTie['latitude'][:, :]
            lonTie = coordTie['longitude'][:, :]

            # Re-define to Anti Greenwich convention in case PDU crosses Anti-Greenwich line before longitue @ Tie slicing.
            lon,lonTie = longitudeAntiGreenwichRedefine(lon,lonTie)

            # Use max of subsampling factor for tie grid slicing
            ac_subsampling_factor = coordTie.ac_subsampling_factor
            al_subsampling_factor = coordTie.al_subsampling_factor
            maxFactor = np.max([al_subsampling_factor,ac_subsampling_factor])

            coordTie.close()

            # Get lat and lon ranges within macropixel
            latMin = np.min(lat.ravel())
            latMax = np.max(lat.ravel())
            lonMin = np.min(lon.ravel())
            lonMax = np.max(lon.ravel())

            # bi linear interpolation in lat-lon space will fail in the poles...
            if np.abs(latMax) > 89.5:
                raise ValueError('ThoMaS still not implemented for close-to-Pole matchups!')

            # Effective winSize (to avoid underestimating dLat or dLon when pixels are "repeated")
            winSize = np.shape(lat)[0]
            for geo in [lat,lon]:
                for ax in range(2):
                    _, counts0 = np.unique(geo, axis=ax, return_counts=True)
                    winSize = np.max([np.min([winSize,len(counts0)]),1])

            # Define "tolerance" dLat and dLon to perform the tie grid slicing
            dLat = 1.5*(latMax - latMin)*maxFactor/winSize
            dLon = 1.5*(lonMax - lonMin)*maxFactor/winSize

            selectTie = (latTie <= latMax + dLat) & (latTie >= latMin - dLat) & (lonTie <= lonMax + dLon) & (lonTie >= lonMin - dLon)
            dimCrop['tie_rows'   ] = [np.min(np.where(np.any(selectTie,axis=1))),np.max(np.where(np.any(selectTie,axis=1))) + 1]
            dimCrop['tie_columns'] = [np.min(np.where(np.any(selectTie,axis=0))),np.max(np.where(np.any(selectTie,axis=0))) + 1]

            # TEST
            # import matplotlib
            # import matplotlib.pyplot as plt
            #
            # # matplotlib.use('TkAgg')
            # latTieSliced = latTie[dimCrop['tie_rows'][0]:dimCrop['tie_rows'][1],dimCrop['tie_columns'][0]:dimCrop['tie_columns'][1]]
            # lonTieSliced = lonTie[dimCrop['tie_rows'][0]:dimCrop['tie_rows'][1],dimCrop['tie_columns'][0]:dimCrop['tie_columns'][1]]
            #
            # plt.scatter(lonTie.ravel(),latTie.ravel(),s=2,c='m')
            # plt.scatter(lonTieSliced.ravel(),latTieSliced.ravel(),s=1,c='g')
            # plt.scatter(lon.ravel(),lat.ravel(),s=3,c='k')
            # plt.axhline(latMax + dLat,color='b',linestyle='--')
            # plt.axhline(latMin - dLat,color='b',linestyle='--')
            # plt.axvline(lonMax + dLon,color='b',linestyle='--')
            # plt.axvline(lonMin - dLon,color='b',linestyle='--')
            # # plt.xlim(12,13)
            # # plt.ylim(44.8,45.8)
            # plt.show()

            latTie = latTie[dimCrop['tie_rows'][0]:dimCrop['tie_rows'][1],dimCrop['tie_columns'][0]:dimCrop['tie_columns'][1]]
            lonTie = lonTie[dimCrop['tie_rows'][0]:dimCrop['tie_rows'][1],dimCrop['tie_columns'][0]:dimCrop['tie_columns'][1]]

        else:
            raise ValueError('Not implemented for %s and %s' % (Processor, Sensor))
    else:
        latTie = None
        lonTie = None

    return latTie, lonTie, lon, dimCrop

def regridTie2Full(SatDataNcfile,variable,varRaster,lat,lon,latTie,lonTie,setInfo,FS,options,margin):
    '''
    Purpose of this function:
    Perform bilinear interpolation over variables defined in tie_grid points, otherwise, simply slice.

    NB: tie-point-to-full re-gridding only supported for SatData comming from S3x/OLCI-IPF-L2 [x = A,B,C,D].

    :param SatDataNcfile: string, full path to SatData netCDF4 file (for OLCI-IPF a file contained in the SatData directory).
    :param variable: netCDF4 variable (<class 'netCDF4._netCDF4.Variable'>), to be re-gridded from tie to full grid.
    :param varRaster: N_TIExM_TIExZ numpy.array, variable values in tie-point space.
    :param lat: NxN numpy.array (N=minifiles_winSize), latitude  in minifile window, in full grid.
    :param lon: NxN numpy.array (N=minifiles_winSize), longitude in minifile window, in full grid.
    :param latTie: N_TIExM_TIE numpy.array, latitude  in tie-point space (prev. sliced, see sliceTie2minifileWindow)
    :param lonTie: N_TIExM_TIE numpy.array, longitude in tie-point space (prev. sliced, see sliceTie2minifileWindow)
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file.
    :param margin: an integer, an extra margin is taken to guarantee good interpolation to tie grid
    :return:
        varRaster_regridded: NxMxZ numpy.array, variable values regridded to full-grid space (within minifile window).
    '''


    Processor = setInfo['Processor']
    Sensor    = setInfo['Sensor']

    if FS['minifiles_apply_tie-point-regridding']:
        minifiles_winSize = int(options['minifiles_winSize'])
        if (Processor.split('-')[0] == 'IPF') and (Sensor == 'OLCI'):
            if ('tie_rows' in variable.dimensions) and ('tie_columns' in variable.dimensions) and os.path.basename(SatDataNcfile).startswith('tie_'):

                # Re-define to Anti Greenwich convention in case PDU crosses Anti-Greenwich line before performing bi-linear interpolation
                lon,lonTie = longitudeAntiGreenwichRedefine(lon,lonTie)

                if len(np.shape(varRaster))>2: # 3D variable (e.g. winds, tie_meteo.nc)
                    Z = np.shape(varRaster)[2]
                    varRaster_regridded = np.ma.zeros((minifiles_winSize+2*margin, minifiles_winSize+2*margin, Z))
                    for z in range(Z):
                        varRaster_interp = griddata(np.transpose((latTie.ravel(), lonTie.ravel())), varRaster[:,:,z].ravel(),
                                           np.transpose((lat.ravel()   , lon.ravel())   ), method='linear')
                        varRaster_regridded[:,:,z] = np.reshape(varRaster_interp, np.shape(lat))
                else:
                    varRaster_interp = griddata(np.transpose((latTie.ravel(), lonTie.ravel())), varRaster.ravel(),
                                                np.transpose((lat.ravel()   , lon.ravel()   )), method='linear')
                    varRaster_regridded = np.reshape(varRaster_interp, np.shape(lat))

                    if np.any(np.isnan(varRaster_regridded.flatten())) and not np.any(np.isnan(varRaster.flatten())):
                        raise ValueError('Problem with tie-point regridding.'
                                         '\nProduct=%s, Variable=%s\nAbort!' % (os.path.basename(SatDataNcfile),variable))

            else:
                varRaster_regridded = varRaster.copy()
        else:
            raise ValueError('Not implemented for %s and %s' % (Processor, Sensor))
    else:
        varRaster_regridded = varRaster.copy()
    return varRaster_regridded

def MFspecifications(minifile, setInfo, FS):
    '''
    Purpose of this function:
    Specify descriptive attributes in the minifile: institution, title, centre and comment.
    Specify attributes to be copied in the 'source' group in the minifile

    :param minifile: string, /full/path/to/minifile.
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :return:
        MF_Global_attrs0: dictionary, specifying a subset of global attributes to be added to minifile.
        MF_Source_attrs0: dictionary, specifying a subset of        attributes to be added to minifile in group 'Source'.
    '''
    minifile_basename = os.path.basename(minifile)

    Platform   = setInfo['Platform']
    Sensor     = setInfo['Sensor']
    Level      = setInfo['Level']
    Resolution = setInfo['Resolution']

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

def minifileName(SatData,stationLat,stationLon,options):
    '''
    Returns /full/path/to/minifile according to the inputs...

    :param SatData: a string, /full/path/to/SatData
    :param stationLat: a float, latitude of station, degrees North
    :param stationLon: a float, longitude of station, degrees East
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifiles_main.
    :return:
    minifile, a string, /full/path/to/minifile
    '''

    wfc.checkrequiredFields(options,requiredFields=['path_output','minifiles_winSize'],
                            message="if running step 'minifiles' then %s should be specified.")

    pathOut    = os.path.join(options['path_output'],'minifiles')

    # The name of the minifile follows the name of the original SatData, except that a suffix is added indicating the lat/lon of the centroid
    minifiles_prefix = os.path.basename(SatData)
    # remove .nc if present in the SatData name
    if minifiles_prefix.endswith('.nc'):
        minifiles_prefix = minifiles_prefix[:-len('.nc')]

    minifiles_suffix = wfc.minifileSuffix(stationLat,stationLon,int(options['minifiles_winSize']))
    minifile = minifiles_prefix + minifiles_suffix

    minifile = os.path.join(pathOut,minifile)

    return minifile

############# MAIN FUNCTION #############

def SatData2minifiles_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options):
    '''
    Purpose of this function:
    Generate minifile from SatData.

    Minifiles are netCDF files where a subset of selected relevant information from a SatData is gathered.
    These netCDFs are sliced according to a window of 'minifiles_winSize' size (typically 25x25 px^2, or 5x5 px^2),
    whose centroid is determined according to the pixel of minimum orthodromic distance to the pair
    (latStation,lonStation) associated to station stationID.

    In minifiles obtained from IPF OLCI products, the geometric variables such as solar and viewing angles are
    bi-linearly interpolated from the tie-point grid into the regular grid of the product.
    (i.e. the same lat-lon grid as water reflectances and other geophysical products).


    :param SatData: string, /path/to/input/SatData
    :param minifile: string, /path/to/output/minifile
    :param stationLat: float, Latitude of the station, decimal degrees North
    :param stationLon: float, Longitude of the station, decimal degrees East
    :param setInfo: dictionary, containing info (e.g. Processor, Sensor) on the input set of SatData.
    :param FS: dictionary, containing info on SatData and minifile file structure.
    :param options: dictionary, containing the info of the config file used to run SatData2minifiles_main.
    :return:
        status: string, can be either:
            'OK' if processing is OK.
            'OutOfScene' if centroid falls in the edge of the product (see locatePixel)
            'AlreadyExists' if minifile already exists.

        Creates minifiles
    '''
    # Margin no longer needed with new tie grid slicing method, but parameter left for further investigation.
    margin = 0

    # minifiles_winSize should be an odd number
    minifiles_winSize = int(options['minifiles_winSize'])
    try:
        assert(minifiles_winSize%2 == 1)
    except:
        raise ValueError('minifiles_winSize should be an odd number, not %i' % minifiles_winSize)

    minifile_exists = wfc.exists_remove_file(minifile, options['overwrite_minifiles'])

    # Do not execute if minifile already exists
    if minifile_exists:
        status = 'AlreadyExists'
        return status

    print('Creating minifile: %s' % os.path.basename(minifile))

    SatData_format_error = 'Unsupported SatData format "%s". Check in /%s/SatData_minifiles_config/%s_%s_%s_%s' % (
                                                                                                FS['SatData_format'],
                                                                                                options['path_CODE_HOME'],
                                                                                                setInfo['Processor'],
                                                                                                setInfo['Level'],
                                                                                                setInfo['Platform'],
                                                                                                setInfo['Sensor'])

    ## Find centroid
    if FS['SatData_format'] in ['single_netcdf','multiple_netcdf']:
        latFile = Dataset(os.path.sep.join([SatData] + FS['SatData_latitude'].split(':')[:-1]), 'r', format='NETCDF4')
        lonFile = Dataset(os.path.sep.join([SatData] + FS['SatData_longitude'].split(':')[:-1]), 'r', format='NETCDF4')
        lat = latFile[FS['SatData_latitude'].split(':')[-1]][:, :]
        lon = lonFile[FS['SatData_longitude'].split(':')[-1]][:, :]
        latFile.close()
        lonFile.close()
    else:
        raise ValueError(SatData_format_error)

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

    winSizeHalf = minifiles_winSize//2 + margin

    dimCrop = {}

    dimCrop['rows'   ] = [centroid[0] - winSizeHalf, centroid[0] + winSizeHalf + 1]
    dimCrop['columns'] = [centroid[1] - winSizeHalf, centroid[1] + winSizeHalf + 1]

    lon = lon[dimCrop['rows'][0]:dimCrop['rows'][1],dimCrop['columns'][0]:dimCrop['columns'][1]]
    lat = lat[dimCrop['rows'][0]:dimCrop['rows'][1],dimCrop['columns'][0]:dimCrop['columns'][1]]

    # if centroid of the window falls too close (less than minifiles_winSize//2) to the edge of the SatData raster, then
    # the extraction is considered out of scene.
    if np.shape(lat) != (minifiles_winSize+2*margin, minifiles_winSize+2*margin):
        status = 'outOfScene'
        print(status)
        return status

    MF = Dataset(minifile, 'w') # the output netCDF

    #################### Tie ##############################
    ###### Slice tie grid to the region spanned by the window to reduce time for bilinear interpolation of the
    # SAA, SZA, RAA to the full grid
    latTie, lonTie, lon, dimCrop = sliceTie2minifileWindow(SatData, lat, lon, dimCrop, setInfo, FS)
    #################### END Tie ##############################

    # Specifications on SatData structure given in FS (taken from file structure config. file)
    if FS['SatData_format'] == 'single_netcdf':
        SatDataNcfiles = [SatData]
    elif FS['SatData_format'] == 'multiple_netcdf':
        SatDataNcfiles = sorted([os.path.join(SatData,SatDataNcfile) for SatDataNcfile in os.listdir(SatData)])
        exceptFiles = wfc.splitS(FS['minifiles_except-files'])
        for exceptFile in exceptFiles:
            try:
                SatDataNcfiles.remove(os.path.join(SatData,exceptFile))
            except:
                raise IOError('%s not in SatData directory' % exceptFile)
    else:
        raise ValueError(SatData_format_error)

    Globals_Flag = True; Extraction_flag = True

    # Main iteration over the SatData netcdf file or netcdf files present in the SatData directory
    if FS['SatData_format'] in ['single_netcdf','multiple_netcdf']:
        for SatDataNcfile in SatDataNcfiles:
            SatData0 = Dataset(SatDataNcfile, 'r', format='NETCDF4')

            # Copy global attributes only once (from first netCDF)
            if Globals_Flag:
                SatData0_Globals = SatData0.__dict__
                Globals_Flag = False

            dimensions_old_new = {}

            # Replace horizontal dimension name to standard ones: (rows, columns)
            if 'minifile_dimension_replace' in FS:
                dimChanges = wfc.splitS(FS['minifile_dimension_replace'])
                for dimChange in dimChanges:
                    dimensions_old_new[dimChange.split(':')[0]] = dimChange.split(':')[1]

            # Copy dimensions and re-define rows and columns according to minifiles_winSize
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
                    sizeDim = minifiles_winSize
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

                # TEST
                # import matplotlib
                # import matplotlib.pyplot as plt
                #
                # # matplotlib.use('TkAgg')
                # plt.figure()
                # plt.scatter(lonTie.ravel(), latTie.ravel(), s=2, c='m')
                # plt.scatter(lon.ravel(), lat.ravel(), s=3, c='k')
                # plt.show()

                varRaster = varRaster[tuple(slices)] # if slices not modified during above for loop, varRaster_regridded remains the same
                varRaster_regridded = regridTie2Full(SatDataNcfile,variable,varRaster,lat,lon,latTie,lonTie,setInfo, FS, options, margin)

                # Crop edge to recover the original size of the window:
                indx = [slice(None)] * MF[nameDst][:].ndim
                for v0,varDim in enumerate(MF[nameDst].dimensions):
                    if varDim in dimCrop.keys() and (margin > 0):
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
            SatData0.close()
    else:
        raise ValueError(SatData_format_error)

    # Add Global and Source attributes

    MF_Global_attrs0, MF_Source_attrs0 = MFspecifications(minifile, setInfo, FS)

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

def SatData2minifiles_batch(options, prod_catalogue):
    '''
    Purpose of this function:
    Create minifiles according to parameters specified in 'options'

    :param options: dictionary, obtained from parsing config.ini file.
    :prod_catalogue:
        If satellite_download_option = 'download_extract_delete': a dictionary containing a product_catalogue

    :return: (nothing)
    '''
    path_to_SatDataLists   = os.path.join(options['path_output'],'SatDataLists')

    # Create minifilesLists directory if non-existent
    path_to_minifilesLists = os.path.join(options['path_output'],'minifilesLists')
    if not os.path.exists(path_to_minifilesLists):
        os.mkdir(path_to_minifilesLists)

    # Create minifiles directory if non-existent
    pathOut = os.path.join(options['path_output'],'minifiles')
    if not os.path.exists(pathOut):
        os.makedirs(pathOut)

    # Run for all satellite datasets
    satellite_datasets = pd.read_csv(os.path.join(options['path_output'],'satellite_datasets.csv'),header=0, dtype=str).fillna('NA').apply(lambda x: x.str.strip())
    for _,setInfo in satellite_datasets.iterrows():
        FS = wfc.fileStruct(setInfo,options)

        SatDataSetID = wfc.setInfo2setID(setInfo)

        # MinifileLists: Overwrite only if "list file" exists and either overwrite_minifilesLists or overwrite_minifiles are ON
        for mfList in ['outOfSceneLog','errorSceneLog','minifilesList']:
            mfListFile = os.path.join(path_to_minifilesLists, '%s_%s.txt' % (mfList,SatDataSetID))
            _ = wfc.exists_remove_file(mfListFile, options['overwrite_minifilesLists'] or options['overwrite_minifiles'])

        path_to_SatDataList = os.path.join(path_to_SatDataLists,'SatDataList_%s.txt' % SatDataSetID)

        #############################################
        SatDatas = [SatData.replace('\n','') for SatData in open(path_to_SatDataList, 'r').readlines()]
        if not SatDatas:
            print('No SatData found for %s!' % SatDataSetID)
        #############################################


        for SatData in SatDatas:
            if ('Lat' in setInfo) and ('Lon' in setInfo):
                stationLats = [float(setInfo['Lat'])]
                stationLons = [float(setInfo['Lon'])]
            elif 'path_to_latLonTimeRanges' in setInfo:
                path_to_SatDataList_llt = os.path.join(path_to_SatDataLists,'SatDataList_%s_latLonTimeRanges.csv' % SatDataSetID)
                try:
                    latLonTimeRanges = pd.read_csv(path_to_SatDataList_llt)
                    # Stations to which the SatData is matched
                    SatDatasStation = latLonTimeRanges[SatDataSetID].str.contains(os.path.basename(SatData)).fillna(False)
                    stationLats = latLonTimeRanges.loc[SatDatasStation,'Lat']
                    stationLons = latLonTimeRanges.loc[SatDatasStation,'Lon']
                except:
                    raise IOError('%s should exist! And it should at least contain columns "Lat", "Lon", and "%s"' % (path_to_SatDataList_llt,SatDataSetID))
            else:
                raise ValueError('Either "path_to_SatDataList_llt" or both "Lat" and "Lon" fields must be determined in satellite_datasets.csv')

            for stationLat,stationLon in zip(stationLats,stationLons):
                minifile = minifileName(SatData,stationLat,stationLon,options)

                outOfScene = wfc.listlog(path_to_minifilesLists, 'outOfSceneLog_%s.txt' % SatDataSetID, minifile)
                errorScene = wfc.listlog(path_to_minifilesLists, 'errorSceneLog_%s.txt' % SatDataSetID, minifile)

                # TEST
                # status = SatData2minifiles_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options)

                if outOfScene:
                    print('Minifile %s falls partially/totally out of satellite product!' % os.path.basename(minifile))
                    continue
                if errorScene:
                    print('Problem processing minifile %s' % os.path.basename(minifile))
                    continue

                # Download required SatData following specifications detailed in the prod_catalogue (carried from step "SatData")
                if options['satellite_download_option'] == 'download_extract_delete':

                    # Check whether SatData in prod_catalogue. Otherwise, something wrong!
                    SatDataFile = os.path.basename(SatData)
                    if SatDataFile not in prod_catalogue:
                        raise ValueError('%s missing from prod_catalogue! Check erasing outputs and re-running...' % SatDataFile)

                    # Download product if not existent
                    if not os.path.exists(SatData):
                        L2S.download_SatData(prod_catalogue[SatDataFile])

                    # Remove extraction (lat,lon) pair from pair list in catalogue.
                    # NB: Then, if no more remaining (lat,lon) pairs, delete file (see below...)
                    prod_catalogue[SatDataFile]['lat_lon'] = [ll for ll in prod_catalogue[SatDataFile]['lat_lon'] if ll != (stationLat, stationLon)]

                # Create minifile

                # # Test why minifile creation is failing (i.e. run out of try-except block).
                # # NB: If uncommented, do comment the try-except block
                # status = SatData2minifiles_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options)
                # if status == 'outOfScene':
                #     print('minifile window falls partially/totally out of satellite product!')
                #     wfc.append2listlog(path_to_minifilesLists, 'outOfSceneLog_%s.txt' % SatDataSetID, minifile)

                try:
                    status = SatData2minifiles_main(SatData, minifile, stationLat, stationLon, setInfo, FS, options)
                    if status == 'outOfScene':
                        print('minifile window falls partially/totally out of satellite product!')
                        wfc.append2listlog(path_to_minifilesLists, 'outOfSceneLog_%s.txt' % SatDataSetID, minifile)
                except:
                    print('Problem processing minifile %s' % minifile)
                    wfc.append2listlog(path_to_minifilesLists, 'errorSceneLog_%s.txt' % SatDataSetID, minifile)
                    if os.path.exists(minifile):
                        os.remove(minifile)
                    continue

                if options['satellite_download_option'] == 'download_extract_delete':
                    # If all necessary extractions were done for a given SatDaa, delete
                    # NB: Sometimes deletion is achieved imperfectly, e.g. "device busy"...
                    if not prod_catalogue[SatDataFile]['lat_lon']:
                        remaining = wfc.exists_remove_file(SatData, True)
                        if not remaining:
                            print('%s: Successfully deleted.' % SatDataFile)
                        else:
                            print('%s: Could not delete.' % SatDataFile)

                # if no error found, write to minifile list
                outOfScene  = wfc.listlog(path_to_minifilesLists, 'outOfSceneLog_%s.txt' % SatDataSetID, minifile)
                errorScene  = wfc.listlog(path_to_minifilesLists, 'errorSceneLog_%s.txt' % SatDataSetID, minifile)
                inListScene = wfc.listlog(path_to_minifilesLists, 'minifilesList_%s.txt' % SatDataSetID, minifile)

                if (not outOfScene) and (not errorScene) and (not inListScene):
                    wfc.append2listlog(path_to_minifilesLists, 'minifilesList_%s.txt' % SatDataSetID, minifile)

    # Once all extractions performed, delete product_catalogue (it may contain username and password ...)
    if options['satellite_download_option'] == 'download_extract_delete':
        del prod_catalogue

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################

    parser = argparse.ArgumentParser(description="Creation of OLCI minifiles")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/path/to/config_file.ini'

    ####################################################################################################################

    options = wfc.config2options(args.config_file)

    SatData2minifiles_batch(options)
import argparse
import xarray as xr
import numpy as np
import re
import glob
from urllib.request import Request
import pandas as pd
import datetime
import requests
import urllib.request
import os

import workflow_common as wfc

'''
Purpose of this script: Download hyperspectral MOBYref dataset and convert to SeaBASS/OCDB format

Author: Juan Ignacio Gossn
'''


def downloadMOBYref(pathNative, dateStart, dateEnd, URL='https://oceandata.sci.gsfc.nasa.gov/api/file_search'):
    '''
    Download MOBYref hyperspectral files with specified data quality.
    :param pathNative: path to the downloaded MOBYref hyperspectral files, a string.
    :param dateStart: a string, format yyyy-mm-ddThh:mm:ss, no data will be downloaded before this date
    :param dateEnd: a string, format yyyy-mm-ddThh:mm:ss, no data will be downloaded after this date
    :param URL: MOBYref URL, a string. optional. Default: 'https://oceandata.sci.gsfc.nasa.gov/api/file_search'
    :return: (nothing)
    MOBYref native data will be downloaded to pathNative
    '''

    # Create path to MOBYref native data if still not existing
    if not os.path.exists(pathNative):
        os.makedirs(pathNative)

    # Specify payload for download
    payload = {
        "results_as_file": "1",
        "sensor_id": "53",
        "sdate": dateStart.replace('T', ' '),
        "edate": dateEnd.replace('T', ' '),
        "subType": "1",
        "addurl": "1"
    }

    # Perform search
    native_files_search = requests.post(URL, data=payload)
    native_files = native_files_search.text.split('\n')

    # Flag to determine existence of MOBYref files within specifications
    zeroFiles = False

    # Print raw response text (same as wget -O -)
    for native_file in native_files:

        # Download if still not available locally
        pathSubmission = os.path.join(pathNative, os.path.basename(native_file))
        if os.path.exists(pathSubmission):
            wfc.printSpec('File already downloaded, skipping')
        else:
            wfc.printSpec('MOBYref: Downloading file: %s' % native_file)
            urllib.request.urlretrieve(native_file, pathSubmission)

            # Attempt download, otherwise skip.
            try:
                # Create a session to handle authentication cookies
                with requests.Session() as session:

                    # Download file
                    response = session.get(native_file, stream=True)
                    response.raise_for_status()

                    with open(pathSubmission, 'wb') as f:
                        for chunk in response.iter_content(chunk_size=8192):
                            f.write(chunk)
                    print("Downloaded successfully")

            except requests.exceptions.RequestException as e:
                print(f"Failed to download {native_file}: {e}")

    # Raise error if no good file was found
    if zeroFiles:
        raise ValueError('No MOBYref data for the selected data quality!')



def MOBYrefnativeExtractData(pathNative, dateStart, dateEnd, wavelengthMin=350, wavelengthMax=750, wavelengthStep=0.125,
                          armPreferences=[1, 2, 7], MOBYref_dataQuality=['Good', 'Questionable']):
    '''
    This function will take the available MOBYref "native" files downloaded from the official repository of hyperspectral files
    and compile them into a master SeaBASS file.

    :param pathNative: A string, full path to directory containing MOBYref files in native format
    :param dateStart: A string, format yyyy-mm-ddThh:mm:ss
    :param dateEnd: A string, format yyyy-mm-ddThh:mm:ss
    :param wavelengthMin:  Optional, a float or integer, minimum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 350 [nm]
    :param wavelengthMax:  Optional, a float or integer, maximum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 750 [nm]
    :param wavelengthStep: Optional, a float or integer, step [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 0.125 [nm]
    :param armPreferences: Optional, a list of Lw names, ordered from most to least priority, of MOBYref Lw products
        defined according to the different arms, and different means to compute K_Lu to extrapolate Lu to the surface.
        Default: armPreferences = [1, 2, 7] --> This prioritisation scheme follows the following logic:
            i. quality(Lw1)>quality(Lw2)>quality(Lw7) given that the extrapolation error increases with depth.
            ii. quality(Lw2x)>quality(Lwx), for all x, 1, 2, 7, being Lw2x virtually the same as Lwx except that Raman
                                        scattering is included, highest impact on lambda > 575 nm (the initial '2' in
                                        Lw2x stands for 'modelled')
                NB: These cases are still NOT present in the netCDF files (Stephanie Flora pers. comm, 25.08.2025)
        The code will choose the first Lwxy (e.g. Lw21) that is:
            i. defined as a variable in the MOBYref file (a particular product may be absent from the file, this depends on
                the MOBYref deployment and status of calibration).
            ii. not be reported as NaN in more than 95% of the selected spectral range [wavelengthMin; wavelengthMax]
        In case the code doesn't find a valid Lw, the file associated to this particular deployment won't be processed
        into the MOBYref SeaBASS/OCDB-like format.
    :param MOBYref_dataQuality: data quality tags indicating the subset of MOBYref submissions of interest, a list, optional. Default: ['Good','Questionable']
        e.g. if MOBYref_dataQuality=['Good','Questionable'], then only submissions tagged as 'Good' or 'Questionable' will be downloaded.
    :return:
    '''


    # Check MOBYref_dataQuality
    if type(MOBYref_dataQuality) == str:
        MOBYref_dataQuality = wfc.splitS(MOBYref_dataQuality)

    try:
        # Transform to lower case because MOBYref files may change case..
        MOBYref_dataQuality = [dq.lower() for dq in MOBYref_dataQuality]

        # At least one acceptable data quality
        assert ((type(MOBYref_dataQuality) == list) and len(MOBYref_dataQuality) > 0)

        # Check content of MOBYref_dataQuality
        MOBYref_dataQualityValid = ['bad and cloudy', 'bad', 'questionable', 'good']
        MOBYref_dataQuality = [dq for dq in MOBYref_dataQualityValid if dq in MOBYref_dataQuality]

        assert (len(MOBYref_dataQuality) > 0)

    except:
        raise ValueError('MOBYref_dataQuality must be a list with at least one element from the following list: %s, '
                         '%s provided instead' % (MOBYref_dataQualityValid, MOBYref_dataQuality))

    # Check armPreferences
    if type(armPreferences) == str:
        armPreferences = wfc.splitS(armPreferences)
    armPreferences = [int(arm) for arm in armPreferences]

    try:
        armPreferencesValid = [1, 2, 7]
        assert ((type(armPreferences) == list) and len(armPreferences) > 0)
        assert (np.all([arm in armPreferencesValid for arm in armPreferences]))
    except:
        raise ValueError('armPreferences must be a list with at least one element from the following list: %s, '
                         '%s provided instead' % (armPreferencesValid, armPreferences))

    # Check wavelength specifications
    try:
        wavelengthMin = float(wavelengthMin)
        wavelengthMax = float(wavelengthMax)
        wavelengthStep = float(wavelengthStep)
    except:
        raise ValueError('wavelengthMin, wavelengthMax, and wavelengthStep provided in config_file.ini should all be numbers, please check!')


    # MOBYref native file detection from name pattern
    MOBYrefnativeFileNamePattern = '[m][o][b][y][r][e][f][r][e][s][h][\.][h][a][w][m][o][\.][0-9]{8}[_][0-9]{6}[\.][L][1][B][\.][n][c]'
    MOBYrefnativeFiles = glob.glob(os.path.join(pathNative, 'mobyrefresh.*.L1B.nc'))
    MOBYrefnativeFiles = sorted([m for m in MOBYrefnativeFiles if (re.match(MOBYrefnativeFileNamePattern, os.path.basename(m)) is not None)])

    # Retrieve error if no file found
    if len(MOBYrefnativeFiles) == 0:
        raise ValueError('No MOBYref data for the specified selection!')

    # Slice according to date
    dateCond = np.ones((len(MOBYrefnativeFiles),), dtype=bool)
    for f0, filePath in enumerate(MOBYrefnativeFiles):
        acquisition_time0 = ''.join(os.path.basename(filePath).split('.')[2].split('_'))
        acquisition_time_datetime = datetime.datetime.strptime(acquisition_time0, "%Y%m%d%H%M%S")
        dateEnd_datetime = datetime.datetime.strptime(dateEnd, "%Y-%m-%dT%H:%M:%S")
        dateStart_datetime = datetime.datetime.strptime(dateStart, "%Y-%m-%dT%H:%M:%S")
        if (acquisition_time_datetime > dateEnd_datetime) or (acquisition_time_datetime < dateStart_datetime):
            dateCond[f0] = False

    # Reject thos files out of the specified dates
    MOBYrefnativeFiles = [f for (f, d) in zip(MOBYrefnativeFiles, dateCond) if d]

    # Error if no file found
    if len(MOBYrefnativeFiles) == 0:
        raise ValueError('No MOBYref data for the specified dates!')

    # Define wavelegth re-sampling
    wavelengthReSample = np.arange(wavelengthMin, wavelengthMax + wavelengthStep, wavelengthStep)
    wavelengthReSample = wavelengthReSample[(wavelengthReSample <= wavelengthMax) & (wavelengthReSample >= wavelengthMin)]

    # Temporary scan ame (then will be replaced once read from the respective netCDF file)
    MOBYrefscanIDs = ['Scan%02d' % fp for fp in range(len(MOBYrefnativeFiles))]
    MOBYrefscanIDs_actual = []

    # Initialise outputs
    metadata = pd.DataFrame(index=MOBYrefscanIDs,columns=['Lat', 'Lon', 'X-tilt', 'Y-tilt', 'ArmDir', 'timeStamp', 'status', 'chosenArm'])
    LwResampled = pd.DataFrame(index=MOBYrefscanIDs, columns=wavelengthReSample)
    EdResampled = pd.DataFrame(index=MOBYrefscanIDs, columns=wavelengthReSample)

    # Ingest into dataframes (initialised above)
    for MOBYrefnativeFile, MOBYrefscanID in zip(MOBYrefnativeFiles, MOBYrefscanIDs):

        # Read netCDF, skip if issues when reading
        try:
            fileGlobal = xr.open_dataset(MOBYrefnativeFile, engine='netcdf4')
            fileRed    = xr.open_dataset(MOBYrefnativeFile, engine='netcdf4', group = 'red' )
            fileBlue   = xr.open_dataset(MOBYrefnativeFile, engine='netcdf4', group = 'blue')
        except:
            print('Error reading: %s' % os.path.basename(MOBYrefnativeFile))
            LwResampled = LwResampled.drop(index=MOBYrefscanID)
            EdResampled = EdResampled.drop(index=MOBYrefscanID)
            metadata = metadata.drop(index=MOBYrefscanID)
            continue

        # Header comments: Read status (Good, Questionable, Bad, Bad and Cloudy)
        mainFlag = int(fileGlobal.GOODBADQUESTcode)
        status = 'bad' if mainFlag==0 else ('good' if mainFlag==1 else 'questionable')

        # Drop if status not following specifications in config
        if status not in MOBYref_dataQuality:
            LwResampled = LwResampled.drop(index=MOBYrefscanID)
            EdResampled = EdResampled.drop(index=MOBYrefscanID)
            metadata = metadata.drop(index=MOBYrefscanID)
            continue

        # Ed: Concat RED and BLUE channels
        Ed_wavelength_blue = fileBlue.Es_wavelength.values
        Ed_wavelength_red  = fileRed.Es_wavelength.values
        Ed_wavelengths = np.concat([Ed_wavelength_blue,Ed_wavelength_red])
        Ed = xr.concat([fileBlue.Es, fileRed.Es], dim="wavelength").assign_coords(wavelength=Ed_wavelengths)

        # Lw: Concat RED and BLUE channels
        Lw_wavelength_blue = fileBlue.Lw_wavelength.values
        Lw_wavelength_red  = fileRed.Lw_wavelength.values
        Lw_wavelengths0 = np.concat([Lw_wavelength_blue,Lw_wavelength_red], axis=1)
        Lw0 = np.concat([fileBlue.Lw.values, fileRed.Lw.values], axis=1)

        # Data: Choose arm according to armPreferences
        chosenArm = 0
        for arm in armPreferences:

            # Detect arm index
            armIdx = np.where(fileGlobal.lw_prod == arm)[0][0]

            # Discard arm if less than 30% valid values
            Lw_arm = Lw0[armIdx,:]
            if np.sum(np.isnan(Lw_arm)) / len(Lw_arm) > 0.3:
                continue
            else:
                chosenArm = arm
                Lw = Lw0[armIdx,:]
                Lw_wavelengths = Lw_wavelengths0[armIdx,:]
                break

        # Data: Skip file if no valid Lw found
        if chosenArm == 0:
            wfc.printSpec('No valid combination of Lw and Ed found in %s. Skipping.' % MOBYrefscanID)
            LwResampled = LwResampled.drop(index=MOBYrefscanID)
            EdResampled = EdResampled.drop(index=MOBYrefscanID)
            metadata = metadata.drop(index=MOBYrefscanID)
            continue

        # Re-sample to common spectral grid using linear interpolation:
        LwResampled.loc[MOBYrefscanID, :] = np.interp(wavelengthReSample, Lw_wavelengths, Lw,left=0, right=0)
        EdResampled.loc[MOBYrefscanID, :] = np.interp(wavelengthReSample, Ed_wavelengths, Ed,left=0, right=0)

        # Metadata: into a pd.dataframe, slight format changes, timestamp from year,month,...
        # Keep only Lw and Ed of associated arms, average associated metadata.
        metadata.loc[MOBYrefscanID,'Lat'] = wfc.arr2scalar(fileGlobal.lat.values)
        metadata.loc[MOBYrefscanID,'Lon'] = wfc.arr2scalar(fileGlobal.lon.values)
        metadata.loc[MOBYrefscanID,'X-tilt'] = np.nan # Information currently not required for the processing
        metadata.loc[MOBYrefscanID,'Y-tilt'] = np.nan # Information currently not required for the processing
        metadata.loc[MOBYrefscanID,'ArmDir'] = np.nan # Information currently not required for the processing
        metadata.loc[MOBYrefscanID,'status'] = status
        metadata.loc[MOBYrefscanID,'chosenArm'] = chosenArm

        # Ingest scan time as the centre of the scanning window
        scanTime_start = datetime.datetime.strptime(fileGlobal.attrs['time_coverage_start'], "%Y-%m-%dT%H:%M:%S")
        scanTime_end   = datetime.datetime.strptime(fileGlobal.attrs['time_coverage_end'  ], "%Y-%m-%dT%H:%M:%S")
        scanTime = (scanTime_start.timestamp() + scanTime_end.timestamp())/2
        scanTime = datetime.datetime.fromtimestamp(scanTime).strftime("%Y-%m-%dT%H:%M:%S")
        metadata.loc[MOBYrefscanID,'timeStamp'] = scanTime

        # Actual Scan ID
        scanTime_int = ''.join([c for c in scanTime if c.isdigit()])
        MOBYrefscanIDs_actual += ['MOBYref_%s_%i_%s' % (fileGlobal.attrs['site'],int(fileGlobal.attrs['deployment']),scanTime_int)]

    # Replace temporary scanIDs with actual ones.
    metadata    = metadata.rename({k:v for (k,v) in zip(list(metadata.index),MOBYrefscanIDs_actual)})
    LwResampled = LwResampled.rename({k:v for (k,v) in zip(list(LwResampled.index),MOBYrefscanIDs_actual)})
    EdResampled = EdResampled.rename({k:v for (k,v) in zip(list(EdResampled.index),MOBYrefscanIDs_actual)})

    return metadata, LwResampled, EdResampled


def MOBYref2OCDB(pathNative, pathOut, dateStart, dateEnd, wavelengthMin=350, wavelengthMax=750, wavelengthStep=0.125,
              armPreferences=[1, 2, 7], MOBYref_dataQuality=['Good','Questionable']):
    '''
    Purpose: Build the SeaBASS/OCDB-compatible MOBYref file.
    :param pathNative: a string, /full/path/to/the/MOBYref/data in native format
    :param pathOut: a string, /full/path/to/the/output/OCDB-transformed/MOBYref/data
    :param dateStart: A string, format yyyy-mm-ddThh:mm:ss
    :param dateEnd: A string, format yyyy-mm-ddThh:mm:ss
    :param wavelengthMin:  Optional, a float or integer, minimum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 350 [nm]
    :param wavelengthMax:  Optional, a float or integer, maximum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 750 [nm]
    :param wavelengthStep: Optional, a float or integer, step [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 0.125 [nm]
    :param armPreferences: Optional, a list of Lw names, ordered from most to least prioritary, of MOBYref Lw products
        defined according to the different arms, and different means to compute K_Lu to extrapolate Lu to the surface.
        Default: armPreferences = [21, 22, 1, 2, 27, 7] --> This prioritisation scheme follows the following logic:
            i. quality(Lw1)>quality(Lw2)>quality(Lw7) given that the extrapolation error increases with depth.
            ii. quality(Lw2x)>quality(Lwx), for all x, 1, 2, 7, being Lw2x virtually the same as Lwx except that Raman
                                        scattering is included, highest impact on lambda > 575 nm (the initial '2' in
                                        Lw2x stands for 'modelled')
        The code will choose the first Lwxy (e.g. Lw21) that is:
            i. defined as a column of the MOBYref file (a particular product may be absent from the file, this depends on
                the MOBYref deployment and status of calibration).
            ii. not be reported as NaN in more than 95% of the selected spectral range [wavelengthMin; wavelengthMax]
        In case the code doesn't find a valid Lw, the file associated to this particular deployment won't be processed
        into the MOBYref SeaBASS/OCDB-like format.
    :param MOBYref_dataQuality: data quality tags indicating the subset of MOBYref submissions of interest, a list, optional. Default: ['Good','Questionable']
        e.g. if MOBYref_dataQuality=['Good','Questionable'], then only submissions tagged as 'Good' or 'Questionable' will be downloaded.
    :return:
    Nothing.
    Stores output created SeaBASS/OCDB-like file into 'pathMOBYrefoutput'
    '''

    # Read Original MOBYref file.
    metadata, LwResampled, EdResampled = MOBYrefnativeExtractData(pathNative, dateStart, dateEnd,
                                                               wavelengthMin=wavelengthMin, wavelengthMax=wavelengthMax,
                                                               wavelengthStep=wavelengthStep,
                                                               armPreferences=armPreferences,
                                                               MOBYref_dataQuality=MOBYref_dataQuality)

    # Initialize 'MOBYref_OCDB' Dataframe...
    MOBYref_OCDB = pd.DataFrame(index=metadata.index)
    MOBYref_OCDB_units = {}

    # Station
    MOBYref_OCDB['station'] = metadata.index
    MOBYref_OCDB_units['station'] = 'none'

    # Date
    MOBYref_OCDB['date'] = metadata['timeStamp'].apply(lambda x: '%s%s%s' % (x[:4],x[5:7],x[8:10]))
    MOBYref_OCDB_units['date'] = 'yyyymmdd'

    # Time
    MOBYref_OCDB['time'] = metadata['timeStamp'].apply(lambda x: '%s:%s:%s' % (x[11:13],x[14:16],x[17:19]))
    MOBYref_OCDB_units['time'] = 'hh:mm:ss'

    # Status
    MOBYref_OCDB['status'] = metadata['status']
    MOBYref_OCDB_units['status'] = 'none'

    # chosenArm
    MOBYref_OCDB['comment'] = metadata['chosenArm'].apply(lambda x: 'Arm: %s' % x)
    MOBYref_OCDB_units['comment'] = 'none'

    # Lat/Lon/Alt
    MOBYref_OCDB['lat'] = metadata['Lat']
    MOBYref_OCDB['lon'] = metadata['Lon']
    MOBYref_OCDB['altitude'] = np.nan  # Not reported... assumed 0?
    MOBYref_OCDB_units['lat'] = 'degrees'
    MOBYref_OCDB_units['lon'] = 'degrees'
    MOBYref_OCDB_units['altitude'] = 'm'

    # SZA/OZA: SZA/SAZ
    for st, stMetadata in metadata.iterrows():
        MOBYref_OCDB.loc[st, 'SZA'], MOBYref_OCDB.loc[st, 'SAZ'], _, _ = wfc.solarPosition(stMetadata['Lat'],
                                                                                     stMetadata['Lon'],
                                                                                     stMetadata['timeStamp'])
    MOBYref_OCDB_units['SZA'] = 'degrees'
    MOBYref_OCDB_units['SAZ'] = 'degrees'

    # Sensor Zenith and Relative Azimuth
    MOBYref_OCDB['RelAz'] = 0  # Actually not the case, should be calculated from metadata['X-tilt] and metadata['Y-tilt]
    MOBYref_OCDB_units['RelAz'] = 'degrees'
    MOBYref_OCDB['SenZ'] = 0  # Actually not the case, should be calculated from metadata['X-tilt] and metadata['Y-tilt]
    MOBYref_OCDB_units['SenZ'] = 'degrees'

    # Lw (No BRDF/BRDF correction applied)
    columnNewNames = {LwResampled.columns[col]: 'Lw%s' % LwResampled.columns[col] for col in
                      range(len(LwResampled.columns))}
    MOBYref_OCDB = pd.concat([MOBYref_OCDB, LwResampled.rename(columns=columnNewNames)], axis=1)
    MOBYref_OCDB_units.update({col: 'uW/cm^2/nm/sr' for col in columnNewNames.values()})

    # Ed (No tilt/BRDF correction applied)
    columnNewNames = {EdResampled.columns[col]: 'Ed%s' % EdResampled.columns[col] for col in
                      range(len(EdResampled.columns))}
    MOBYref_OCDB = pd.concat([MOBYref_OCDB, EdResampled.rename(columns=columnNewNames)], axis=1)
    MOBYref_OCDB_units.update({col: 'uW/cm^2/nm' for col in columnNewNames.values()})

    # MOBYref HEADER: Hard-coded following the expected format of the MOBYref input file.

    headerLines_OCDB = ['/begin_header',
                        '/investigators=Kenneth J Voss, Stephanie Flora',
                        '/affiliations=University of Miami, Moss Landing Marine Marine Laboratories (MLML)',
                        '/contact=kvoss@miami.edu,twinsf2@gmail.com',
                        '/experiment=Marine Optical Buoy (MOBYref)',
                        '/cruise=MOBYref',
                        '! Comments: The data provided in this file were obtained from https://www.star.nesdis.noaa.gov/socd/MOBYref/filtered_spec/.',
                        '! A prioritisation scheme where quality(21)>quality(22)>quality(1)>quality(2)>quality(27)>quality(7) was assumed to extract Lw and Ed.',
                        '! Data are interpolated to the spectral grid %s:%s:%s' % (wavelengthMin, wavelengthStep,
                                                                                   wavelengthMax),
                        '/calibration_files=',
                        '/station=MOBYref',
                        '/documents=https://mlml.sjsu.edu/MOBYref/',
                        '/data_type=in_water',
                        '/wavelength_option=hyperspectral',
                        '/BRDF_correction=noBRDF',
                        '/start_date=%s' % MOBYref_OCDB['date'].min(),
                        '/end_date=%s'   % MOBYref_OCDB['date'].max(),
                        '/north_latitude=%s' % MOBYref_OCDB['lat'].max(),
                        '/south_latitude=%s' % MOBYref_OCDB['lat'].min(),
                        '/east_longitude=%s' % MOBYref_OCDB['lon'].max(),
                        '/west_longitude=%s' % MOBYref_OCDB['lon'].min(),
                        '/water_depth=NA',
                        '/missing=-999.0',
                        '/delimiter=comma',
                        '/fields=' + ','.join(MOBYref_OCDB_units.keys()),
                        '/units=' + ','.join(MOBYref_OCDB_units.values()),
                        '/end_header']

    # Write header into MOBYref_pathOut
    with open(pathOut, 'w') as f:
        for line in headerLines_OCDB:
            f.write(f"{line}\n")
    f.close()

    # Recover -999 as fill value
    MOBYref_OCDB = MOBYref_OCDB.fillna(-999)
    # Append dataframe to pathMOBYrefoutput
    MOBYref_OCDB.to_csv(pathOut, mode='a', header=False, index=False)


def MOBYref2OCDB_main(insitu_input, options):
    '''
    Purpose: Download MOBYref data and convert to SeaBASS/OCDB format/
    :param insitu_input: a string, /full/path/to/SeaBASS_file.sb
    :param options: dictionary, containing the info of the config file.
    :return:
    '''

    # Check required fields
    wfc.checkrequiredFields(options, requiredFields=['MOBYref_pathNative', 'insitu_input'],
                            message='Field %s should be specified in the inputted config_file.ini')

    # Assign time range if not specified
    if options['MOBYref_dateStart'] is None:
        options['MOBYref_dateStart'] = '1978-01-01T00:00:00'
    if options['MOBYref_dateEnd'] is None:
        options['MOBYref_dateEnd'] = str(datetime.datetime.now(datetime.UTC)).replace(' ', 'T')[:19]

    # Check date format
    datePattern = '[0-9]{4}[-][0-9]{2}[-][0-9]{2}[T][0-9]{2}[:][0-9]{2}[:][0-9]{2}'
    try:
        assert (re.match(datePattern, options['MOBYref_dateStart']) is not None)
        assert (re.match(datePattern, options['MOBYref_dateEnd']) is not None)
    except:
        raise ValueError('MOBYref_dateStart and MOBYref_dateEnd should have format yyyy-mm-ddThh:mm:ss!')

    downloadMOBYref(options['MOBYref_pathNative'],
                 options['MOBYref_dateStart'],
                 options['MOBYref_dateEnd'],
                 URL=options['MOBYref_URL'])

    MOBYref2OCDB(options['MOBYref_pathNative'],
              insitu_input,
              options['MOBYref_dateStart'],
              options['MOBYref_dateEnd'],
              wavelengthMin=options['MOBYref_wavelengthMin'],
              wavelengthMax=options['MOBYref_wavelengthMax'],
              wavelengthStep=options['MOBYref_wavelengthStep'],
              armPreferences=options['MOBYref_armPreferences'],
              MOBYref_dataQuality=options['MOBYref_dataQuality'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Download MOBYref data and convert to SeaBASS/OCDB format.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/full/path/to/config_file.ini'
    ####################################################################################################################

    options = wfc.config2options(args.config_file, import_defaults=True, overwrite_options=True)

    MOBYref2OCDB_main(options['insitu_input'], options)


























#
# response = requests.get(svc_file)
# if response.status_code == 200:
#     with open(pathout, 'wb') as f:
#         f.write(response.content)
#     print("Downloaded successfully")
# else:
#     print(f"Failed to download, status code: {response.status_code}")

# print('Wait')

# path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBYref/MOBYref.aus.20250525_022248.L1B.nc'
#
# MOBYref = xr.open_dataset(path0, engine='netcdf4')

# import os
# import requests
#
# svc_files = [
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022248.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022858.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250526_022249.L1B.nc'
# ]
#
# for svc_file in svc_files:
#     pathout = os.path.join('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBYref',os.path.basename(svc_file))
#     print(f'Downloading {svc_file} to {pathout}')
#
#     try:
#         response = requests.get(svc_file, stream=True)
#         response.raise_for_status()  # Raises an HTTPError for bad responses
#
#         with open(pathout, 'wb') as f:
#             for chunk in response.iter_content(chunk_size=8192):
#                 f.write(chunk)
#         print("Downloaded successfully")
#
#     except requests.exceptions.RequestException as e:
#         print(f"Failed to download {svc_file}: {e}")
#
# import os
# from urllib.request import urlretrieve
#
# svc_files = [
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022248.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022858.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250526_022249.L1B.nc'
# ]
#
# for svc_file in svc_files:
#     pathout = os.path.join('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBYref',os.path.basename(svc_file))
#     print(f'Downloading {svc_file} to {pathout}')
#
#     try:
#         urlretrieve(svc_file, pathout)
#         print("Downloaded successfully")
#     except Exception as e:
#         print(f"Failed to download {svc_file}: {e}")
#
# MOBYref = Dataset(path0, 'r')
#
# pathOut = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/MOBYref_blue.png'
#
# fig = plt.figure()
# plt.subplot(1,2,1)
# plt.plot(MOBYref['blue']['Es_wavelength'][:],MOBYref['blue']['Es'][:])
# plt.plot(MOBYref['blue']['Lw_wavelength'][:][0,...],MOBYref['blue']['Lw'][:][0,...])
#
# plt.subplot(1,2,2)
# plt.plot(MOBYref['red']['Es_wavelength'][:],MOBYref['red']['Es'][:])
# plt.plot(MOBYref['red']['Lw_wavelength'][:][0,...],MOBYref['red']['Lw'][:][0,...])
#
# plt.savefig(pathOut, dpi=300, bbox_inches='tight')

# import os
# import requests
# from requests.auth import HTTPBasicAuth
#
# responseIP = requests.get("https://api.ipify.org")
# print("My public IP is:", responseIP.text)
#
# pathOut = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBYref'
#
# # NASA Earthdata credentials
# username = 'juancho.gossn1'
# password = '.apicijig.1990'
#
# svc_files = [
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022248.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250525_022858.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/MOBYref.aus.20250526_022249.L1B.nc'
# ]
#
# for svc_file in svc_files:
#     pathout = os.path.join(pathOut, os.path.basename(svc_file))
#     print(f'Downloading {svc_file} to {pathOut}')
#
#     try:
#         # Create a session to handle authentication cookies
#         with requests.Session() as session:
#             session.auth = (username, password)
#
#             # First request to get the authentication cookie
#             auth_url = 'https://urs.earthdata.nasa.gov'
#             session.get(auth_url)
#
#             # Now download the file
#             response = session.get(svc_file, stream=True)
#             response.raise_for_status()
#
#             with open(pathout, 'wb') as f:
#                 for chunk in response.iter_content(chunk_size=8192):
#                     f.write(chunk)
#             print("Downloaded successfully")
#
#     except requests.exceptions.RequestException as e:
#         print(f"Failed to download {svc_file}: {e}")
import argparse
import os
import numpy as np
import re
import glob
from bs4 import BeautifulSoup
import requests
from urllib.request import Request, urlopen
import pandas as pd
import datetime

import workflow_common as wfc

'''
Purpose of this script: Download hyperspectral MOBY dataset and convert to SeaBASS/OCDB format

Author: Juan Ignacio Gossn
'''

def downloadMOBY(pathNative,dateStart,dateEnd,URL='https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/',MOBY_dataQuality=['Good','Questionable']):
    '''
    Download MOBY hyperspectral files with specified data quality.
    :param pathNative: path to the downloaded MOBY hyperspectral files, a string.
    :param dateStart: a string, format yyyy-mm-ddThh:mm:ss, no data will be downloaded before this date
    :param dateEnd: a string, format yyyy-mm-ddThh:mm:ss, no data will be downloaded after this date
    :param URL: MOBY URL, a string. optional. Default: 'https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/'
    :param MOBY_dataQuality: data quality tags indicating the subset of MOBY submissions of interest, a list, optional. Default: ['Good','Questionable']
        e.g. if MOBY_dataQuality=['Good','Questionable'], then only submissions tagged as 'Good' or 'Questionable' will be downloaded.
    :return: (nothing)
    MOBY native data will be downloaded to pathNative
    '''


    # Check MOBY_dataQuality
    if type(MOBY_dataQuality) == str:
        MOBY_dataQuality = wfc.splitS(MOBY_dataQuality)
    try:
        # Tranform to lower case because MOBY files may change case..
        MOBY_dataQuality = [dq.lower() for dq in MOBY_dataQuality]

        # At least one acceptable dta quality
        assert((type(MOBY_dataQuality) == list) and len(MOBY_dataQuality)>0)

        # Check content of MOBY_dataQuality
        MOBY_dataQualityValid = ['bad and cloudy', 'bad', 'questionable', 'good']
        MOBY_dataQuality = [dq for dq in MOBY_dataQualityValid if dq in MOBY_dataQuality]

        assert(len(MOBY_dataQuality) > 0)

    except:
        raise ValueError('MOBY_dataQuality must be a list with at least one element from the following list: %s, '
                         '%s provided instead' % (MOBY_dataQualityValid,MOBY_dataQuality))

    # Create path to MOBY native data if still not existing
    if not os.path.exists(pathNative):
        os.makedirs(pathNative)

    # read URL and parse it using html parser
    headers = {'User-Agent': 'Mozilla/5.0'}
    response = requests.get(URL, headers=headers)

    # Check if connection to MOBY source was successgul
    if response.status_code == 200:
        soup = BeautifulSoup(response.text, 'html.parser')
    else:
        raise ValueError('Failed to fetch MOBY data from %s. Status code: %s' % (URL,response.status_code))

    # Extract all hyperlinks (adjust selector if needed)
    try:
        MOBY_files_all = [a['href'] for a in soup.find_all('a') if a['href'].endswith('.txt')]
    except:
        raise ValueError('Issue reading MOBY databse. Maybe format of database changed? Check %s' % URL)
    
    # Pre-select according to submission date
    MOBY_files_preSelect = []
    for MOBY_file in MOBY_files_all:
        try:
            MOBY_file_tags = MOBY_file.split('.')[0].split('_')

            assert ('specialprc' not in MOBY_file_tags)

            submissionDate = int(''.join([ch for ch in MOBY_file_tags[1] if ch.isdigit()]))
            assert (submissionDate >= int(dateStart[:4] + dateStart[5:7] + dateStart[8:10] + dateStart[11:13]))
            assert (submissionDate <= int(dateEnd[:4]   + dateEnd[5:7]   + dateEnd[8:10]   + dateEnd[11:13]))
        except:
            continue
        MOBY_files_preSelect = MOBY_files_preSelect + [MOBY_file]

    # No MOBY data in the selected time range
    if len(MOBY_files_preSelect) == 0:
        raise ValueError('No MOBY data for the selected time range and data quality!')

    # Screen for quality and download if not available locally
    zeroFiles = True
    for file in MOBY_files_preSelect:

        file_url = URL + file
        wfc.printSpec('Checking MOBY file: %s' % file)

        # Fetch file content in memory
        response = requests.get(file_url)
        if response.status_code != 200:
            wfc.printSpec("Failed to fetch file, skipping ...")
            continue

        # Load all content of file
        content = response.text

        # Check if target line exists: "FhdS ... Day's data were marked ..."
        try:
            content_header_quality = [line for line in content.split('\n')[:20] if 'FhdS ' in line and "Day's data were marked " in line][0].lower()
        except:
            wfc.printSpec("Data quality could not be detected, skipping ...")
            continue

        # Detect data quality
        dq_file = 'unknown'
        for dq in MOBY_dataQualityValid:
            if len(content_header_quality.split(dq)) == 2:
                dq_file = dq
                break

        if dq_file not in MOBY_dataQuality:
            wfc.printSpec('Data quality is %s, skipping' % dq_file)
            continue

        # Set false if at least one good file found
        if zeroFiles:
            zeroFiles = False

        # Download is still not available locally
        pathSubmission = os.path.join(pathNative,file)
        if os.path.exists(pathSubmission):
            wfc.printSpec('File already downloaded, skipping')
        else:
            wfc.printSpec('Downloading file')
            with open(pathSubmission, 'wb') as f:
                f.write(response.content)

    # Raise error if no good file was found
    if zeroFiles:
        raise ValueError('No MOBY data for the selected data quality!')


def MOBYnativeExtractData(pathNative,dateStart,dateEnd,wavelengthMin=350,wavelengthMax=750,wavelengthStep=0.125,armPreferences=[21,22,1,2,27,7]):
    '''
    This function will take the available MOBY "native" files downloaded from the official repository of hyperspectral files
    and compile them into a master SeaBASS file.

    :param pathNative: A string, full path to directory containing MOBY files in native format
    :param dateStart: A string, format yyyy-mm-ddThh:mm:ss
    :param dateEnd: A string, format yyyy-mm-ddThh:mm:ss
    :param wavelengthMin:  Optional, a float or integer, minimum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 350 [nm]
    :param wavelengthMax:  Optional, a float or integer, maximum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 750 [nm]
    :param wavelengthStep: Optional, a float or integer, step [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 0.125 [nm]
    :param armPreferences: Optional, a list of Lw names, ordered from most to least prioritary, of MOBY Lw products
        defined according to the different arms, and different means to compute K_Lu to extrapolate Lu to the surface.
        Default: armPreferences = [21, 22, 1, 2, 27, 7] --> This prioritisation scheme follows the following logic:
            i. quality(Lw1)>quality(Lw2)>quality(Lw7) given that the extrapolation error increases with depth.
            ii. quality(Lw2x)>quality(Lwx), for all x, 1, 2, 7, being Lw2x virtually the same as Lwx except that Raman
                                        scattering is included, highest impact on lambda > 575 nm (the initial '2' in
                                        Lw2x stands for 'modelled')
        The code will choose the first Lwxy (e.g. Lw21) that is:
            i. defined as a column of the MOBY file (a particular product may be absent from the file, this depends on
                the MOBY deployment and status of calibration).
            ii. not be reported as NaN in more than 95% of the selected spectral range [wavelengthMin; wavelengthMax]
        In case the code doesn't find a valid Lw, the file associated to this particular deployment won't be processed
        into the MOBY SeaBASS/OCDB-like format.
    :return:
    '''

    # MOBY native file detection from name pattern
    # File name follows format: MDDD_YYMMDDHHd.txt:
    # M        = MOBY, '
    # DDD      = deployment number
    # YYMMDDHH = date as a 2 digit year, 2 digit month, 2 digit day and 2 digit GMT hour
    # d        = derived file with Kl and Lw data
    MOBYnativeFileNamePattern = '[M][0-9]{3}[_][2][0][0-9]{8}[d][\.][t][x][t]'
    MOBYnativeFiles = glob.glob(os.path.join(pathNative,'M*_*d.txt'))
    MOBYnativeFiles = sorted([m for m in MOBYnativeFiles if (re.match(MOBYnativeFileNamePattern,os.path.basename(m)) is not None)])


    # Slice according to date
    dateStart = int(dateStart[0:4] + dateStart[5:7] + dateStart[8:10] + dateStart[11:13])
    dateEnd = int(dateEnd[0:4] + dateEnd[5:7] + dateEnd[8:10] + dateEnd[11:13])
    dateCond = np.ones((len(MOBYnativeFiles),),dtype=bool)
    for f0,filePath in enumerate(MOBYnativeFiles):
        date = int(os.path.basename(filePath).split('_')[1][:10])
        if (date > dateEnd) or (date < dateStart):
            dateCond[f0] = False
    MOBYnativeFiles = [f for (f,d) in zip(MOBYnativeFiles,dateCond) if d]

    # Check armPreferences
    if type(armPreferences) == str:
        armPreferences = wfc.splitS(armPreferences)
    armPreferences = [str(arm) for arm in armPreferences]
    try:
        armPreferencesValid = ['21', '22', '1', '2', '27', '7']
        assert((type(armPreferences) == list) and len(armPreferences)>0)
        assert(np.all([arm in armPreferencesValid for arm in armPreferences]))
    except:
        raise ValueError('armPreferences must be a list with at least one element from the following list: %s, '
                         '%s provided instead' % (armPreferencesValid,armPreferences))

    MOBYscanIDs = [os.path.basename(fp)[:-4] for fp in MOBYnativeFiles]

    metadata = pd.DataFrame(index=MOBYscanIDs,
                           columns=['Lat','Lon','X-tilt','Y-tilt','ArmDir','timeStamp','status','chosenArm'])

    try:
        wavelengthMin = float(wavelengthMin)
        wavelengthMax = float(wavelengthMax)
        wavelengthStep = float(wavelengthStep)
    except:
        raise ValueError('wavelengthMin, wavelengthMax, and wavelengthStep provided in config_file.ini should all be numbers, please check!')

    wavelengthReSample = np.arange(wavelengthMin, wavelengthMax + wavelengthStep, wavelengthStep)

    LwResampled = pd.DataFrame(index=MOBYscanIDs,columns=wavelengthReSample)
    EdResampled = pd.DataFrame(index=MOBYscanIDs,columns=wavelengthReSample)

    for pathFile in MOBYnativeFiles:
        fileID = os.path.basename(pathFile)[:-4]

        # Try read the file
        try:
            with open(pathFile, "r", errors='ignore') as f:
                dataNative = f.readlines()
                dataNative = [d.replace('\n','').strip() for d in dataNative]
        except:
            wfc.printSpec('Error when reading file %s, skipping' % fileID)
            continue

        # Data sections
        sectionSep = np.where([s == '' for s in dataNative])[0]
        sectionSep = np.sort(np.unique(np.concatenate((sectionSep,np.array([0,len(dataNative)-1])))))
        sections = {'comments':'FhdS','metadata':'META DATA:','columnDesc':'DscS','data':'Xdat:'}
        if len(sectionSep) < len(sections):
            raise ValueError('MOBY file %s: incorrect format: Low number of sections (blank-line separated)' % fileID)

        for sectionName, identifier in sections.items():
            for s0, s in enumerate(sectionSep[:-1]):
                if identifier in dataNative[s+1]:
                    sections[sectionName] = [sectionSep[s0],sectionSep[s0+1]]
                    continue
            if not ((type(sections[sectionName]) == list) and (len(sections[sectionName]) ==2)):
                raise ValueError('MOBY file %s: incorrect format: Low number of sections (blank-line separated)' % fileID)

        # Header comments: Read status (Good, Questionable, Bad, Bad and Cloudy)
        comments = dataNative[(sections['comments'][0]+1):(sections['comments'][1])]
        status = ' '.join(comments).split('data were marked')[1].split(' ')[1]

        # Data (Lw, Ed Sfc spectra) --> constraint to spectral range (wavelengthMin,wavelengthMax)
        data0 = [d.replace(' ','').split(',') for d in dataNative[(sections['data'][0]+2):]]
        data = pd.DataFrame(data0[1:],columns=data0[0]).replace(to_replace='',value=np.nan).astype('float64')
        data = data.loc[(data['lambda']>wavelengthMin) & (data['lambda']<wavelengthMax) & (~ np.isnan(data['lambda'])),:]

        # Data, column descriptions --> Replace "Ed Sfc" by corresponding Ed: e.g. "Ed1" according to columns descriptions
        columnDesc = dataNative[(sections['columnDesc'][0]+1):(sections['columnDesc'][1])]
        columnNewNames = []
        for c0,col in enumerate(data.columns):
            if col == 'EdSfc':
                columnNewNames += ['Ed'+columnDesc[c0][-1]]
            else:
                columnNewNames += [col]
        data.columns = columnNewNames

        # Data: Choose column according to armPreferences
        chosenArm = ''
        for arm in armPreferences:
            if not (('Lw' + arm in data) and ('Ed' + arm[-1] in data)):
                continue
            if np.sum(np.isnan(data['Lw' + arm]))/len(data)>0.05 or np.sum(np.isnan(data['Ed' + arm[-1]]))/len(data)>0.05:
                continue
            chosenArm = arm
            break

        # Data: Skip file if no valid combination of Lw and Ed found
        if not chosenArm:
            wfc.printSpec('No valid combination of Lw and Ed found in %s. Skipping.' % fileID)
            LwResampled = LwResampled.drop(index=fileID)
            EdResampled = EdResampled.drop(index=fileID)
            metadata = metadata.drop(index=fileID)
            continue

        # Data: Store Lw and Ed according to chosenArm
        data['Lw'] = data['Lw' + chosenArm]
        data['Ed'] = data['Ed' + chosenArm[-1]]
        data = data[['lambda','Lw','Ed']]

        # Metadata: into a pd.dataframe, slight format changes, timestamp from year,month,...
        # Keep only Lw and Ed of associated arms, average associated metadata.
        metadata0 = dataNative[(sections['metadata'][0]+2):(sections['metadata'][1])]
        metadata0[0] = ('Magnitude    ' + metadata0[0]).replace('Arm dir','ArmDir')
        metadata0.pop(1)
        metadata0[1:] = [''.join(m.split(':')[0].replace(' ','') + m.split(':')[1]) for m in metadata0[1:]]
        metadata0 = [re.sub(' +', ' ', m.replace(':','')).split(' ') for m in metadata0]
        metadata0 = pd.DataFrame(metadata0[1:], columns=metadata0[0]).set_index('Magnitude').astype('float64')
        metadata0.index = [idx.replace('LW','Lw').replace('SforLw','d') for idx in metadata0.index]
        metadata0[['Year','Mon','Day','Hour','Min','Sec']] = metadata0[['Year','Mon','Day','Hour','Min','Sec']].astype('int').astype('str')
        metadata0['timeStamp'] = metadata0['Year'] + '-' + metadata0['Mon'] + '-' + metadata0['Day'] + ' ' + \
                                 metadata0['Hour'] + ':' + metadata0['Min'] + ':' + metadata0['Sec']
        try:
            metadata0['timeStamp'] = pd.to_datetime(metadata0['timeStamp'])
        except:
            LwResampled = LwResampled.drop(index=fileID)
            EdResampled = EdResampled.drop(index=fileID)
            metadata = metadata.drop(index=fileID)
            continue

        metadata0 = metadata0.drop(['Year','Mon','Day','Hour','Min','Sec'],axis=1)
        metadata0 = metadata0.loc[['Lw' + chosenArm[-1],'Ed' + chosenArm[-1]]]
        metadata0['timeStamp'] = metadata0['timeStamp'].astype('int') # to allow averaging of timestamps
        metadata0 = metadata0.mean(axis=0)
        metadata0['timeStamp'] = pd.to_datetime(metadata0['timeStamp']) # re-establish time format

        # Metadata: transform Lat and Lon from DD.MMmm to DD.dddd (MMmm means minutes (MM) and decimals of minutes (mm)).
        # e.g. 45.5589 (DD.MMmm) is 45 + 55.89/60 (DD.dddd)
        latDecimals = str(100*(metadata0['Lat'] - int(metadata0['Lat']))/60).split('.')[1]
        metadata0['Lat'] = float('%i.%s' % (int(metadata0['Lat']),latDecimals))
        lonDecimals = str(100*(metadata0['Lon'] - int(metadata0['Lon']))/60).split('.')[1]
        metadata0['Lon'] = float('%i.%s' % (int(metadata0['Lon']),lonDecimals))

        # Re-sample to common spectral grid using linear interpolation, step 0.25 nm:
        LwResampled.loc[fileID,:] = np.interp(wavelengthReSample, data['lambda'].to_numpy(), data['Lw'].to_numpy(),left=0,right=0)
        EdResampled.loc[fileID,:] = np.interp(wavelengthReSample, data['lambda'].to_numpy(), data['Ed'].to_numpy(),left=0,right=0)


        metadata.loc[fileID,['Lat', 'Lon', 'X-tilt', 'Y-tilt', 'ArmDir', 'timeStamp']] = metadata0
        metadata.loc[fileID,'status'   ] = status
        metadata.loc[fileID,'chosenArm'] = chosenArm

    metadata['timeStamp'] = pd.to_datetime(metadata['timeStamp'])

    return metadata,LwResampled,EdResampled

def MOBY2OCDB(pathNative,pathOut,dateStart,dateEnd,wavelengthMin=350,wavelengthMax=750,wavelengthStep=0.125,armPreferences=[21,22,1,2,27,7]):
    '''
    Purpose: Build the SeaBASS/OCDB-compatible MOBY file.
        This includes calculating Rrs from Lwn_IOP or Lwn_f/Q (depending on the inputted BRDF_correction)
    :param pathNative: a string, /full/path/to/the/MOBY/data in native format
    :param pathOut: a string, /full/path/to/the/output/OCDB-transformed/MOBY/data
    :param dateStart: A string, format yyyy-mm-ddThh:mm:ss
    :param dateEnd: A string, format yyyy-mm-ddThh:mm:ss
    :param wavelengthMin:  Optional, a float or integer, minimum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 350 [nm]
    :param wavelengthMax:  Optional, a float or integer, maximum [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 750 [nm]
    :param wavelengthStep: Optional, a float or integer, step [nm] of spectral range to be used for re-sampling into SeaBASS
        Default: 0.125 [nm]
    :param armPreferences: Optional, a list of Lw names, ordered from most to least prioritary, of MOBY Lw products
        defined according to the different arms, and different means to compute K_Lu to extrapolate Lu to the surface.
        Default: armPreferences = [21, 22, 1, 2, 27, 7] --> This prioritisation scheme follows the following logic:
            i. quality(Lw1)>quality(Lw2)>quality(Lw7) given that the extrapolation error increases with depth.
            ii. quality(Lw2x)>quality(Lwx), for all x, 1, 2, 7, being Lw2x virtually the same as Lwx except that Raman
                                        scattering is included, highest impact on lambda > 575 nm (the initial '2' in
                                        Lw2x stands for 'modelled')
        The code will choose the first Lwxy (e.g. Lw21) that is:
            i. defined as a column of the MOBY file (a particular product may be absent from the file, this depends on
                the MOBY deployment and status of calibration).
            ii. not be reported as NaN in more than 95% of the selected spectral range [wavelengthMin; wavelengthMax]
        In case the code doesn't find a valid Lw, the file associated to this particular deployment won't be processed
        into the MOBY SeaBASS/OCDB-like format.
    :return:
    Nothing.
    Stores output created SeaBASS/OCDB-like file into 'pathMOBYoutput'
    '''

    # Read Original MOBY file.
    metadata, LwResampled, EdResampled = MOBYnativeExtractData(pathNative,dateStart,dateEnd,
                                                            wavelengthMin=wavelengthMin,wavelengthMax=wavelengthMax,
                                                            wavelengthStep=wavelengthStep,armPreferences=armPreferences)

    # Initialize 'MOBY_OCDB' Dataframe...
    MOBY_OCDB = pd.DataFrame(index=metadata.index)
    MOBY_OCDB_units = {}

    # Station
    MOBY_OCDB['station'] = metadata.index
    MOBY_OCDB_units['station'] = 'none'

    # Date
    MOBY_OCDB['date'] = metadata['timeStamp'].apply(lambda x: '%i%02d%02d' % (x.year,x.month,x.day))
    MOBY_OCDB_units['date'] = 'yyyymmdd'

    # Time
    MOBY_OCDB['time'] = metadata['timeStamp'].apply(lambda x: '%02d:%02d:%02d' % (x.hour,x.minute,x.second))
    MOBY_OCDB_units['time'] = 'hh:mm:ss'

    # Status
    MOBY_OCDB['status'] = metadata['status']
    MOBY_OCDB_units['status'] = 'none'

    # chosenArm
    MOBY_OCDB['comment'] = metadata['chosenArm'].apply(lambda x: 'Arm: %s' % x)
    MOBY_OCDB_units['comment'] = 'none'

    # Lat/Lon/Alt
    MOBY_OCDB['lat'] = metadata['Lat']
    MOBY_OCDB['lon'] = metadata['Lon']
    MOBY_OCDB['altitude'] = np.nan # Not reported... assumed 0?
    MOBY_OCDB_units['lat'] = 'degrees'
    MOBY_OCDB_units['lon'] = 'degrees'
    MOBY_OCDB_units['altitude'] = 'm'

    # SZA/OZA: SZA/SAZ
    for st,stMetadata in metadata.iterrows():
        MOBY_OCDB.loc[st,'SZA'],MOBY_OCDB.loc[st,'SAZ'],_,_ = wfc.solarPosition(stMetadata['Lat'],stMetadata['Lon'],stMetadata['timeStamp'])
    MOBY_OCDB_units['SZA'] = 'degrees'
    MOBY_OCDB_units['SAZ'] = 'degrees'

    #Sensor Zenith and Relative Azimuth
    MOBY_OCDB['RelAz'] = 0 # Actually not the case, should be calculated from metadata['X-tilt] and metadata['Y-tilt]
    MOBY_OCDB_units['RelAz'] = 'degrees'
    MOBY_OCDB['SenZ' ] = 0 # Actually not the case, should be calculated from metadata['X-tilt] and metadata['Y-tilt]
    MOBY_OCDB_units['SenZ'] = 'degrees'

    #Lw (No BRDF/BRDF correction applied)
    columnNewNames = {LwResampled.columns[col]: 'Lw%s' % LwResampled.columns[col] for col in range(len(LwResampled.columns))}
    MOBY_OCDB = pd.concat([MOBY_OCDB,LwResampled.rename(columns=columnNewNames)],axis=1)
    MOBY_OCDB_units.update({col: 'uW/cm^2/nm/sr' for col in columnNewNames.values()})

    #Ed (No tilt/BRDF correction applied)
    columnNewNames = {EdResampled.columns[col]: 'Ed%s' % EdResampled.columns[col] for col in range(len(EdResampled.columns))}
    MOBY_OCDB = pd.concat([MOBY_OCDB,EdResampled.rename(columns=columnNewNames)],axis=1)
    MOBY_OCDB_units.update({col: 'uW/cm^2/nm' for col in columnNewNames.values()})

    # MOBY HEADER: Hard-coded following the expected format of the MOBY input file.

    headerLines_OCDB = ['/begin_header',
                        '/investigators=Kenneth J Voss, Stephanie Flora',
                        '/affiliations=University of Miami, Moss Landing Marine Marine Laboratories (MLML)',
                        '/contact=kvoss@miami.edu,twinsf2@gmail.com',
                        '/experiment=Marine Optical Buoy (MOBY)',
                        '/cruise=MOBY',
                        '! Comments: The data provided in this file were obtained from https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/.',
                        '! A prioritisation scheme where quality(21)>quality(22)>quality(1)>quality(2)>quality(27)>quality(7) was assumed to extract Lw and Ed.',
                        '! Data are interpolated to the spectral grid %s:%s:%s' % (wavelengthMin,wavelengthStep,wavelengthMax),
                        '/calibration_files=',
                        '/station=MOBY',
                        '/documents=https://mlml.sjsu.edu/moby/',
                        '/data_type=in_water',
                        '/wavelength_option=hyperspectral',
                        '/BRDF_correction=noBRDF',
                        '/start_date=' + MOBY_OCDB['date'].min(),
                        '/end_date='   + MOBY_OCDB['date'].max(),
                        '/north_latitude=%s' % MOBY_OCDB['lat'].max(),
                        '/south_latitude=%s' % MOBY_OCDB['lat'].min(),
                        '/east_longitude=%s' % MOBY_OCDB['lon'].max(),
                        '/west_longitude=%s' % MOBY_OCDB['lon'].min(),
                        '/water_depth=NA',
                        '/missing=-999.0',
                        '/delimiter=comma',
                        '/fields=' + ','.join(MOBY_OCDB_units.keys()),
                        '/units=' + ','.join(MOBY_OCDB_units.values()),
                        '/end_header']

    # Write header into MOBY_pathOut
    with open(pathOut, 'w') as f:
        for line in headerLines_OCDB:
            f.write(f"{line}\n")
    f.close()

    # Recover -999 as fill value
    MOBY_OCDB = MOBY_OCDB.fillna(-999)
    # Append dataframe to pathMOBYoutput
    MOBY_OCDB.to_csv(pathOut, mode='a',header=False,index=False)

def MOBY2OCDB_main(insitu_input,options):
    '''
    Purpose: Download MOBY data and convert to SeaBASS/OCDB format/
    :param insitu_input: a string, /full/path/to/SeaBASS_file.sb
    :param options: dictionary, containing the info of the config file.
    :return:
    '''

    # Check required fields
    wfc.checkrequiredFields(options, requiredFields=['MOBY_pathNative','insitu_input'],
                                     message='Field %s should be specified in the inputted config_file.ini')

    # Assign time range if not specified
    if options['MOBY_dateStart'] is None:
        options['MOBY_dateStart'] = '1978-01-01T00:00:00'
    if options['MOBY_dateEnd'] is None:
        options['MOBY_dateEnd'] = str(datetime.datetime.utcnow()).replace(' ', 'T')

    # Check date format
    datePattern = '[0-9]{4}[-][0-9]{2}[-][0-9]{2}[T][0-9]{2}[:][0-9]{2}[:][0-9]{2}'
    try:
        assert(re.match(datePattern, options['MOBY_dateStart']) is not None)
        assert(re.match(datePattern, options['MOBY_dateEnd']) is not None)
    except:
        raise ValueError('MOBY_dateStart and MOBY_dateEnd should have format yyyy-mm-ddThh:mm:ss!')

    downloadMOBY(options['MOBY_pathNative'],
                 options['MOBY_dateStart'],
                 options['MOBY_dateEnd'],
                 URL=options['MOBY_URL'],
                 MOBY_dataQuality=options['MOBY_dataQuality'])

    MOBY2OCDB(options['MOBY_pathNative'],
              insitu_input,
              options['MOBY_dateStart'],
              options['MOBY_dateEnd'],
              wavelengthMin=options['MOBY_wavelengthMin'],
              wavelengthMax=options['MOBY_wavelengthMax'],
              wavelengthStep=options['MOBY_wavelengthStep'],
              armPreferences=options['MOBY_armPreferences'])

if __name__== '__main__':

    parser = argparse.ArgumentParser(description="Download MOBY data and convert to SeaBASS/OCDB format.")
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

    MOBY2OCDB_main(options['insitu_input'],options)
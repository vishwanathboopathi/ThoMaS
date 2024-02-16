#Import the necessary libraries
import pandas as pd
import numpy as np
import re
import os
import glob
import argparse
import tarfile
import requests
import datetime

import workflow_common as wfc

'''
Purpose of this script: Transform AERONET-OC files to SeaBASS/OCDB-compatible files (see https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html)

author: Juan Ignacio Gossn (EUMETSAT)
'''

def dataLevelCheck(dataLevel):
    '''
    Check correct data level
    :param dataLevel: a float
    :return:
    '''
    dataLevelErrorStr = 'dataLevel must be 1.5 or 2, %s provided instead!' % dataLevel

    if type(dataLevel) == str:
        try:
            dataLevel = float(dataLevel)
        except:
            raise ValueError(dataLevelErrorStr)

    if dataLevel not in [1.5, 2]:
        raise ValueError(dataLevelErrorStr)

    dataLevelStr = str(int(10*dataLevel))

    return dataLevel,dataLevelStr

def downloadFile(url,local_filename):
    '''
    Download AERONET-OC files.
    :param url: a string, input URL
    :param local_filename: a string full local path where file will be stored
    :return:
    '''
    r = requests.get(url)

    pathLocalFile = os.path.abspath(os.path.join(local_filename, '..'))

    if not os.path.exists(pathLocalFile):
        os.makedirs(pathLocalFile)

    f = open(local_filename, 'wb')
    for chunk in r.iter_content(chunk_size=512 * 1024):
        if chunk: # filter out keep-alive new chunks
            f.write(chunk)
    f.close()
    return

def downloadAERONETOC(pathOut,
                      URL='https://aeronet.gsfc.nasa.gov/data_push/V3/LWN/LWN_Level%s_All_Points_V3.tar.gz',
                      dataLevel=2):
    '''
    Download AERONETOC files with specified data quality.
    :param pathOut: path to the downloaded AERONETOC files, a string.
    :param URL: AERONETOC URL, a string. optional. Default: 'https://aeronet.gsfc.nasa.gov/data_push/V3/LWN/LWN_Level%s_All_Points_V3.tar.gz' --> dataLevel must replace the '%s'
    :param dataLevel: data quality tags indicating the subset of AERONETOC submissions of interest, a list, optional.
    :return:
    '''

    dataLevel,dataLevelStr = dataLevelCheck(dataLevel)

    try:
        dataLevelURL = URL.replace('%%s', '%s') % dataLevelStr
    except:
        raise ValueError('URL must leave a single placeholder "%s" ("%%s" in config_file.ini) to indicate the level')

    pathOut = os.path.join(pathOut,os.path.basename(dataLevelURL))
    downloadFile(dataLevelURL,pathOut)

    file = tarfile.open(pathOut)
    file.extractall(pathOut[:-len('.tar.gz')])
    file.close()

def AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,field_original,field_OCDB,units_OCDB,suffix=None):
    '''
    Purpose: Append spectral data from a given measurand (e.g. Lwn) to the AERONETOC_OCDB dataframe (i.e. intended to satisfy SeaBASS/OCDB format)
    :param AERONETOC_original: a pandas DataFrame, created from the original data file.
    :param AERONETOC_OCDB: a pandas DataFrame, intended to satisfy SeaBASS/OCDB format (obtained directly from inputted AERONETOC file).
    :param AERONETOC_OCDB_units: a dictionary, the units of each of the columns of the AERONETOC_OCDB pandas DataFrame (obtained directly from inputted AERONETOC file).
    :param field_original: a string, the name of the spectral magnitude in the original format (column in AERONETOC_original)
        e.g. 'Aerosol_Optical_Depth'
    :param field_OCDB: a string, the intended name of the spectral magnitude, in pple. compatible with SeaBASS/OCDB format.
        e.g. 'AOT'
    :param units_OCDB: a string, the units of the spectral magnitude
        e.g. 'unitless' (as is the case for AOT)
    :param suffix: a sting, optional, initiated with '_': Add to new field names (field_OCDB) after wavelength.
        e.g. if suffix = '_something' >> Rrs675 --> Rrs675_something
    :return:
    :param AERONETOC_OCDB, a pandas DataFrame, updated from input AERONETOC_OCDB with new spectral field, as many columns as nominal wavelengths
    :param AERONETOC_OCDB_units, a dictionary, updated from input AERONETOC_OCDB_units with entries associated to new columns in AERONETOC_OCDB
        (i.e. one new entry per wavelength of field_original (or equivalently, field_OCDB)
    '''

    col_original = [col for col in AERONETOC_original if ((col.split('[')[0] == field_original) and ('[Empty]' not in col))]
    col_OCDB = [field_OCDB + ''.join(re.findall('\d', col)) for col in col_original]

    if suffix:
        col_OCDB = ['%s_%s' % (col,suffix) for col in col_OCDB]

    AERONETOC_OCDB = pd.concat([AERONETOC_OCDB,AERONETOC_original[col_original].rename(columns={col_original[col]:col_OCDB[col] for col in range(len(col_OCDB))})],axis=1)
    AERONETOC_OCDB_units.update({col: units_OCDB for col in col_OCDB})

    return AERONETOC_OCDB,AERONETOC_OCDB_units

def AERONETOC_SRF_Gaussian(x, mu, FWHM=10):
    '''
    Purpose: Calculate SRF of each AERONETOC band (done by broadcasting to minimize processing time) at the wavelengths
    in which the extraatmospheric irradiances are reported. This SRF satisfies:
        i)   Gaussian shape within [-5*sigma; 5*sigma]. Sigma obtained from inputted FWHM (Full Width at Half Maximum).
        ii)  Null value outside [-5*sigma; 5*sigma].
        iii) Mean value: 'Exact wavelength' (reported in the AERONETOC data files).
        iv)  FWHM = 10 nm (pers.comm Giuseppe Zibordi, AERONETOC PI).
        v)   It's normalised to 1 -> sum_i(SRF)=1. (lambda_i= query wavelength, i=1,...,Q)

    :param x: a np.array (Qx1), Q = number of query wavelengths.
    :param mu: a np.array (MxN), M=number of entries/stations, N=Number of nominal wavelengths. x contains the "exact
        wavelengths" of the channels, which typically drift slightly from the nominal wavelengths.
    :param FWHM: a float, optional (default = 10 nm)
    :return:
    SRF: a np.array (MxNxQ), with the values taken by the different SRF corresponding to the MxN exact central wwavelengths,
        at each of the Q query wavelengths.
    '''
    sigma = FWHM/np.sqrt(8*np.log(2)) # sigma <--> FWHM Equivalence for Gaussian distributions
    subt_exp = np.subtract.outer(x, mu)
    cond = (subt_exp>5*sigma) | (subt_exp<-5*sigma)
    SRF = np.zeros(shape=np.shape(subt_exp))
    SRF[ cond] = 0
    SRF[~cond] = np.exp(-np.power(subt_exp[~cond], 2.) / (2 * np.power(sigma, 2.)))
    SRF = SRF/np.sum(SRF,axis=0)
    return SRF

def AERONETOC2OCDB(pathRaw,pathOutput,station,solarSpectrumFile,dateStart=None,dateEnd=None,dataLevel=2,BRDF_correction='noBRDF'):
    '''
    Purpose: Build the SeaBASS/OCDB-compatible AERONETOC file.
        This includes calculating Rrs from Lwn_IOP or Lwn_f/Q (depending on the inputted BRDF_correction)
    :param pathRaw: a string, /full/path/to/the/original/AERONETOC/data
    :param pathOutput: a string, /full/path/to/the/output/OCDB-transformed/AERONETOC/data
    station
    :param solarSpectrumFile: a string, fill path to solar extraterrestrial irradiance file (e.g. Thuillier)
    :param dateStart: a string, format yyyy-mm-ddThh:mm:dd, data before this time won't be stored in SeaBASS file that will be used as input to step IDB (default: None)
    :param dateEnd: a string, format yyyy-mm-ddThh:mm:dd, data after this time won't be stored in SeaBASS file that will be used as input to step IDB (default: None)
    :param dataLevel: a float, quality level (default: 2)
    :param BRDF_correction: a string, a tag indicating the BRDF correction (default: 'noBRDF', other options: 'M02', 'L11')
    :return:
    Nothing.
    Stores output created SeaBASS/OCDB-like file into 'pathOutput'
    '''

    # Read Original AERONETOC file.
    dataLevel,dataLevelStr = dataLevelCheck(dataLevel)
    pathInput = os.path.join(pathRaw, 'LWN_Level%s_All_Points_V3' % dataLevelStr, 'LWN', 'LWN%s' % dataLevelStr,'ALL_POINTS')
    inputFiles = glob.glob(os.path.join(pathInput,'*_*_%s.LWN_lev%s' % (station,dataLevelStr)))
    if len(inputFiles) == 0:
        raise ValueError('Station %s missing from %s' % (station, pathInput))
    else:
        inputFilesDateEnd = np.array([int(os.path.basename(file).split('_')[1]) for file in inputFiles])
        newestFile = np.argmax(inputFilesDateEnd)
        inputFile = inputFiles[newestFile]

    AERONETOC_original = pd.read_csv(inputFile,skiprows=6)
    AERONETOC_original = AERONETOC_original.replace(-999,np.nan)

    # Initialize 'AERONETOC_OCDB' Dataframe...
    AERONETOC_OCDB = pd.DataFrame()
    AERONETOC_OCDB_units = {}

    # Filter according to dateStart and dateEnd
    timeStamp = pd.to_datetime(AERONETOC_original['Date(dd-mm-yyyy)'].str[6:10] + '-'
                             + AERONETOC_original['Date(dd-mm-yyyy)'].str[3:5 ] + '-'
                             + AERONETOC_original['Date(dd-mm-yyyy)'].str[0:2 ] + 'T'
                             + AERONETOC_original['Time(hh:mm:ss)'].str[:])

    if dateStart is None:
        dateStart = '1978-01-01T00:00:00'
    if dateEnd is None:
        dateEnd = str(datetime.datetime.utcnow()).replace(' ', 'T')

    timeStampFilter = ((timeStamp >= pd.Timestamp(dateStart)) & (timeStamp <= pd.Timestamp(dateEnd)))

    timeStamp = timeStamp[timeStampFilter]
    AERONETOC_original = AERONETOC_original[timeStampFilter]

    # Date
    AERONETOC_OCDB['date'] = timeStamp.apply(lambda x: '%04d%02d%02d' % (x.year,x.month,x.day))
    AERONETOC_OCDB_units['date'] = 'yyyymmdd'

    # Time
    AERONETOC_OCDB['time'] = timeStamp.apply(lambda x: '%02d:%02d:%02d' % (x.hour,x.minute,x.second))
    AERONETOC_OCDB_units['time'] = 'hh:mm:ss'

    # Lat/Lon/Alt
    AERONETOC_OCDB['lat'] = AERONETOC_original['Site_Latitude(Degrees)']
    AERONETOC_OCDB['lon'] = AERONETOC_original['Site_Longitude(Degrees)']
    AERONETOC_OCDB['altitude'] = AERONETOC_original['Site_Elevation(m)']
    AERONETOC_OCDB_units['lat'] = 'degrees'
    AERONETOC_OCDB_units['lon'] = 'degrees'
    AERONETOC_OCDB_units['altitude'] = 'm'

    # SZA/OZA: SZA/SAZ at all the wavelengths...
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Solar_Zenith_Angle','SZA','degrees')
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Solar_Azimuth_Angle','SAZ','degrees')

    #Sensor Zenith and Relative Azimuth
    AERONETOC_OCDB['RelAz'] = AERONETOC_original['ASea(Degrees)']
    AERONETOC_OCDB_units['RelAz'] = 'degrees'
    AERONETOC_OCDB['SenZ' ] = AERONETOC_original['ZSea(Degrees)']
    AERONETOC_OCDB_units['SenZ'] = 'degrees'

    #AOT, other spectral quantities..
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Lt_mean','Lt','uW/cm^2/nm/sr')
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Li_mean','Lsky','uW/cm^2/nm/sr')
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Rho','Rho','unitless') # Missing OCDB fields
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Aerosol_Optical_Depth','AOT','unitless')
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Ozone_Optical_Depth','o3ot','unitless') # Missing OCDB fields
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Rayleigh_Optical_Depth','rot','unitless') # Missing OCDB fields
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'NO2_Optical_Depth','no2ot','unitless') # Missing OCDB fields
    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Water_Vapor_Optical_Depth','wvot','unitless') # Missing OCDB fields

    AERONETOC_OCDB['Oz'] = AERONETOC_original['Total_Ozone(Du)']
    AERONETOC_OCDB_units['Oz'] = 'dobson'
    AERONETOC_OCDB['total_no2'] = AERONETOC_original['Total_NO2(DU)'] # Missing OCDB fields
    AERONETOC_OCDB_units['total_no2'] = 'dobson'
    AERONETOC_OCDB['total_precipitable_water'] = AERONETOC_original['Total_Precipitable_Water(cm)'] # Missing OCDB fields
    AERONETOC_OCDB_units['total_precipitable_water'] = 'cm'
    AERONETOC_OCDB['Chl-a'] = AERONETOC_original['Chlorophyll-a']
    AERONETOC_OCDB_units['Chl-a'] = 'mg/m^3'
    AERONETOC_OCDB['wind'] = AERONETOC_original['Wind_Speed(m/s)']
    AERONETOC_OCDB_units['wind'] = 'm/s'
    AERONETOC_OCDB['pressure_atm'] = AERONETOC_original['Pressure(hPa)'] # 1 hPa = 1 mbar
    AERONETOC_OCDB_units['pressure_atm'] = 'mbar'

    AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Lw','Lw','uW/cm^2/nm/sr')
    if BRDF_correction == 'noBRDF':
        AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Lwn','Lwn','uW/cm^2/nm/sr')
    elif BRDF_correction == 'M02':
        AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Lwn_f/Q','Lwnex','uW/cm^2/nm/sr')
    elif BRDF_correction == 'L11':
        AERONETOC_OCDB,AERONETOC_OCDB_units = AERONETOC2OCDBspectral(AERONETOC_original,AERONETOC_OCDB,AERONETOC_OCDB_units,'Lwn_IOP','Lwnex','uW/cm^2/nm/sr')
    else:
        raise ValueError('BRDF option "%s" still not supported!' % BRDF_correction)

    # Store exact central wavelengths in nm.
    waveExact = 1000*AERONETOC_original[[col for col in AERONETOC_original.columns if (col.startswith('Exact_Wavelengths') and 'Empty' not in col)]]
    waveExact = waveExact.rename(columns={col: col.replace('Exact_Wavelengths(um)_','Exact_Wavelength') for col in waveExact.columns})
    AERONETOC_OCDB = pd.concat([AERONETOC_OCDB,waveExact],axis=1) # Missing OCDB fields
    AERONETOC_OCDB_units.update({col:'nm' for col in waveExact.columns})

    # Compute Rrs from Lwn_IOP or Lwn_f/Q (according to BRDF_correction) from input extraterrestial solar irradiance (Thuillier et al. 2003)
    waveNominal = [col[len('Exact_Wavelength'):] for col in waveExact.columns]

    # Read Thuillier
    F0 = pd.read_csv(solarSpectrumFile)
    # Change units
    F0 = F0.rename(columns={'F0[mW.m-2.nm]':'F0[mW.cm-2.um]'})
    F0['F0[mW.cm-2.um]'] = F0['F0[mW.cm-2.um]']/10

    # Obtain SRF for each "exact wavelength" (FWHM=10nm: Giuseppe Zibordi, pers. comm.)
    AERONETOC_SRF = AERONETOC_SRF_Gaussian(F0['Wavelength[nm]'].values, waveExact.values, FWHM=10)
    F0_AERONETOC = np.sum(AERONETOC_SRF * F0['F0[mW.cm-2.um]'].values[:, None, None],axis=0)

    # Obtain Rrs = Lwnex/F0_AERONETOC
    if BRDF_correction == 'noBRDF':
        LwMagnitude = 'Lwn'
    elif BRDF_correction in ['M02','L11']:
        LwMagnitude = 'Lwnex'
    else:
        raise ValueError('Script still does not support BRDF_correction: %s' % BRDF_correction)

    Rrs = (AERONETOC_OCDB[[col for col in AERONETOC_OCDB.columns if col.startswith(LwMagnitude)]] / F0_AERONETOC).rename(
            columns={(LwMagnitude + wave): ('Rrs' + wave) for wave in waveNominal})

    # Add to data frame
    AERONETOC_OCDB = pd.concat([AERONETOC_OCDB,Rrs],axis=1)
    AERONETOC_OCDB_units.update({col:'1/sr' for col in Rrs.columns})


    # AERONETOC HEADER: Hard-coded following the expected format of the AERONETOC input file.

    headerLines_Original = []
    a_file = open(inputFile)
    for i in range(6):
        headerLines_Original.append(a_file.readline().strip())

    headerLines_OCDB = ['/begin_header',
                        '/investigators=%s' % headerLines_Original[4].split(';')[0].split('=')[1].strip(),
                        '/affiliations=NA',
                        '/contact=%s' % headerLines_Original[4].split(';')[1].split('=')[1].strip(),
                        '/experiment=AErosol-RObotic-NETwork',
                        '/cruise=%s' % headerLines_Original[1],
                        '/data_file_name=%s' % os.path.basename(inputFile),
                        '! Comments:']

    comments_original = headerLines_Original[2].split('. ')

    for comment in comments_original:
        headerLines_OCDB.append('! ' + comment)

    headerLines_OCDB = headerLines_OCDB + [
                        '! Calibration file:See https://aeronet.gsfc.nasa.gov/new_web/system_descriptions_calibration.html',
                        '/calibration_files=system_descriptions_calibration.html',
                        '/station=' + headerLines_Original[1],
                        '/documents=' + headerLines_Original[1] + '.html',
                        '/data_type=above_water',
                        '/wavelength_option=multispectral',
                        '/BRDF_correction=%s' % BRDF_correction,
                        '/start_date=' + AERONETOC_OCDB['date'].min(),
                        '/end_date='   + AERONETOC_OCDB['date'].max(),
                        '/north_latitude=%s' % AERONETOC_OCDB['lat'].max(),
                        '/south_latitude=%s' % AERONETOC_OCDB['lat'].min(),
                        '/east_longitude=%s' % AERONETOC_OCDB['lon'].max(),
                        '/west_longitude=%s' % AERONETOC_OCDB['lon'].min(),
                        '/water_depth=NA',
                        '/missing=-999.0',
                        '/delimiter=comma',
                        '/fields=' + ','.join(AERONETOC_OCDB_units.keys()),
                        '/units=' + ','.join(AERONETOC_OCDB_units.values()),
                        '/end_header']

    # Write header into pathOutput
    with open(pathOutput, 'w') as f:
        for line in headerLines_OCDB:
            f.write(f"{line}\n")
    f.close()

    # Recover -999 as fill value
    AERONETOC_OCDB = AERONETOC_OCDB.fillna(-999)
    # Append dataframe to pathOutput
    AERONETOC_OCDB.to_csv(pathOutput, mode='a',header=False,index=False)

def AERONETOC2OCDB_main(options):
    '''
    Download AERONET-OC data from official URL and convert to SeaBASS/OCDB format.
    :param options: dictionary, containing the info of the config file.
    :return:
    '''

    optionsAll = {}

    fields_mandatory = ['AERONETOC_pathRaw','insitu_input','AERONETOC_station']

    fields_optional = {}
    fields_optional['AERONETOC_URL'] = 'https://aeronet.gsfc.nasa.gov/data_push/V3/LWN/LWN_Level%%s_All_Points_V3.tar.gz'
    fields_optional['AERONETOC_dateStart'] = None
    fields_optional['AERONETOC_dateEnd'] = None
    fields_optional['AERONETOC_dataLevel'] = '2'
    fields_optional['AERONETOC_F0'] = 'Thuillier'
    fields_optional['insitu_BRDF'] = 'noBRDF'

    for field in fields_mandatory:
        if field in options:
            optionsAll[field] = options[field]
        else:
            raise ValueError('field %s should be contained in AERONETOC section of config_file.ini if insitu_data2OCDBfile=AERONETOC!' % field)

    for field,value in fields_optional.items():
        if field in options:
            optionsAll[field] = options[field]
        else:
            optionsAll[field] = value

    # Check date format
    datePattern = '[0-9]{4}[-][0-9]{2}[-][0-9]{2}[T][0-9]{2}[:][0-9]{2}[:][0-9]{2}'
    try:
        assert(re.match(datePattern, optionsAll['AERONETOC_dateStart']) is not None)
        assert(re.match(datePattern, optionsAll['AERONETOC_dateEnd']) is not None)
    except:
        ValueError('AERONETOC_dateStart and AERONETOC_dateEnd should have format yyyy-mm-ddThh:mm:ss!')

    downloadAERONETOC(optionsAll['AERONETOC_pathRaw'],
                 URL=optionsAll['AERONETOC_URL'],
                 dataLevel=optionsAll['AERONETOC_dataLevel'])

    solarSpectrumFile = os.path.join(options['path_CODE_HOME'],'ANC','Irradiance_%s.csv' % optionsAll['AERONETOC_F0'])
    if not os.path.exists(solarSpectrumFile):
        raise ValueError('Check inputted "AERONETOC_F0" in config_file.ini: File %s does not exist!')

    AERONETOC2OCDB(optionsAll['AERONETOC_pathRaw'],
                    optionsAll['insitu_input'],
                    optionsAll['AERONETOC_station'],
                    solarSpectrumFile,
                    dateStart=optionsAll['AERONETOC_dateStart'],
                    dateEnd=optionsAll['AERONETOC_dateEnd'],
                    dataLevel=optionsAll['AERONETOC_dataLevel'],
                    BRDF_correction=optionsAll['insitu_BRDF'])

if __name__== '__main__':

    parser = argparse.ArgumentParser(description="Download AERONET-OC data and convert to SeaBASS/OCDB format.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    args = parser.parse_args()

    # Manual test
    # args.config_file = '/full/path/to/config_file.ini'
    #
    ####################################################################################################################

    options = wfc.config2options(args.config_file)
    options = wfc.set_path_CODE_HOME(options)

    AERONETOC2OCDB_main(options)
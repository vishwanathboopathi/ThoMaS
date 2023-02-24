import pandas as pd
import numpy as np
import re
import os
from bs4 import BeautifulSoup
from urllib.request import urlopen

'''
Adaptation of standard AERONET-OC files to SeaBASS-compatible files.

Purpose of this script: Transform AERONET-OC files to SeaBASS/OCDB-compatible files (see https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html)

author: Juan Ignacio Gossn (EUMETSAT)
'''

def downloadAERONETOC(pathOut,AERONETOC_URL='https://aeronet.gsfc.nasa.gov/cgi-bin/draw_map_display_seaprism_v3?long1=-180&long2=180&lat1=-90&lat2=90&multiplier=2&what_map=4&nachal=1&formatter=0&level=3&place_code=10&place_limit=0',data_quality_requested=['2.0']):
    '''
    Download MOBY hyperspectral files qith specified data quality.
    :param pathOut: path to the downloaded MOBY hyperspectral files, a string.
    :param MOBY_URL: MOBY URL, a string. optional. Default: 'https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/'
    :param data_quality_requested: data quality tags indicating the subset of MOBY submissions of interest, a list, optional. Default: ['Good','Questionable']
        e.g. if data_quality_requested=['Good','Questionable'], then only submissions tagged as 'Good' or 'Questionable' will be downloaded.
    :return:
    '''

    # read URL and parse it using html parser
    AERONETspectralListing = BeautifulSoup(urlopen(AERONETOC_URL).read(), "html.parser")


    # Each link is coloured to its associated data quality tag (Good, Bad, Questionable, Bad and Cloudy)
    data_quality_colors = MOBYspectralListing.find('body').find('p').find_all('font')

    data_quality_colors = {col.attrs['color']:col.string for col in data_quality_colors}

    # List all links in the main webpage (each corresponding to a MOBY hyperspectral submission)
    links = MOBYspectralListing.find_all('li')

    MOBYsubmissionsURLs = []

    for link in links:
        MOBYsubmissionName = link.find('a').attrs['href']
        qTag = data_quality_colors[link.find('font').attrs['color']]

        # Only keep those whose tag is in the requested tag list
        if qTag in data_quality_requested:
            MOBYsubmissionsURLs += [MOBY_URL + MOBYsubmissionName]

    # Access each submission and print the 'soup' to a file in pahOut
    for URL in MOBYsubmissionsURLs:
        submissionID = os.path.basename(URL)
        pathSubmission = os.path.join(pathOut,submissionID)
        if os.path.exists(pathSubmission):
            print('%s already exists, skipping' % URL)
        else:
            print('Downloading %s' % submissionID)
            MOBYsubmission = BeautifulSoup(urlopen(URL).read(), "html.parser")
            with open(pathSubmission, 'w') as f:
                print(MOBYsubmission, file=f)

def AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,field_original,field_OCDB,units_OCDB,suffix=None):
    '''
    Purpose: Append spectral data from a given measurand (e.g. Lwn) to the AERONET_OCDB dataframe (i.e. intended to satisfy SeaBASS/OCDB format)
    :param AERONET_original: a pandas DataFrame, created from the original data file.
    :param AERONET_OCDB: a pandas DataFrame, intended to satisfy SeaBASS/OCDB format (obtained directly from inputted AERONET file).
    :param AERONET_OCDB_units: a dictionary, the units of each of the columns of the AERONET_OCDB pandas DataFrame (obtained directly from inputted AERONET file).
    :param field_original: a string, the name of the spectral magnitude in the original format (column in AERONET_original)
        e.g. 'Aerosol_Optical_Depth'
    :param field_OCDB: a string, the intended name of the spectral magnitude, in pple. compatible with SeaBASS/OCDB format.
        e.g. 'AOT'
    :param units_OCDB: a string, the units of the spectral magnitude
        e.g. 'unitless' (as is the case for AOT)
    :param suffix: a sting, optional, initiated with '_': Add to new field names (field_OCDB) after wavelength.
        e.g. if suffix = '_something' >> Rrs675 --> Rrs675_something
    :return:
    :param AERONET_OCDB, a pandas DataFrame, updated from input AERONET_OCDB with new spectral field, as many columns as nominal wavelengths
    :param AERONET_OCDB_units, a dictionary, updated from input AERONET_OCDB_units with entries associated to new columns in AERONET_OCDB
        (i.e. one new entry per wavelength of field_original (or equivalently, field_OCDB)
    '''

    col_original = [col for col in AERONET_original if ((col.split('[')[0] == field_original) and ('[Empty]' not in col))]
    col_OCDB = [field_OCDB + ''.join(re.findall('\d', col)) for col in col_original]

    if suffix:
        col_OCDB = ['%s_%s' % (col,suffix) for col in col_OCDB]

    AERONET_OCDB = pd.concat([AERONET_OCDB,AERONET_original[col_original].rename(columns={col_original[col]:col_OCDB[col] for col in range(len(col_OCDB))})],axis=1)
    AERONET_OCDB_units.update({col: units_OCDB for col in col_OCDB})

    return AERONET_OCDB,AERONET_OCDB_units

def AERONET_SRF_Gaussian(x, mu, FWHM=10):
    '''
    Purpose: Calculate SRF of each AERONET band (done by broadcasting to minimize processing time) at the wavelengths
    in which the extraatmospheric irradiances are reported. This SRF satisfies:
        i)   Gaussian shape within [-5*sigma; 5*sigma]. Sigma obtained from inputted FWHM (Full Width at Half Maximum).
        ii)  Null value outside [-5*sigma; 5*sigma].
        iii) Mean value: 'Exact wavelength' (reported in the AERONET-OC data files).
        iv)  FWHM = 10 nm (pers.comm Giuseppe Zibordi, AERONET-OC PI).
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

def AERONETv3_main(pathAERONETinput,pathAERONEToutput,pathThuillier,BRDF_option):
    '''
    Purpose: Build the SeaBASS/OCDB-compatible AERONET file.
        This includes calculating Rrs from Lwn_IOP or Lwn_f/Q (depending on the inputted BRDF_option)
    :param pathAERONETinput: a string, /full/path/to/the/original/AERONET/data
    :param pathAERONEToutput: a string, /full/path/to/the/output/OCDB-transformed/AERONET/data
    :param pathThuillier: a string, /full/path/to/the/SRF
    :param BRDF_option: a string, indicating which BRDF correction to consider for the calculation of Rrs.'
        Three options are currently supported:
            i)   BRDF_option = 'None' --> Take Lwn as input, i.e. non-BRDF corrected.
            ii)  BRDF_option = 'MO2' --> Take Lwn_f/Q as input, following approach by Morel, Antoine and Gentili 2002
            iii) BRDF_option = 'L11' --> Tale Lwn_IOP as input, following approach by Lee et al. 2011.
    :return:
    Nothing.
    Stores output created SeaBASS/OCDB-like file into 'pathAERONEToutput'
    '''

    # Read Original AERONET file.
    AERONET_original = pd.read_csv(pathAERONETinput,skiprows=6)
    AERONET_original = AERONET_original.replace(-999,np.nan)

    # Initialize 'AERONET_OCDB' Dataframe...
    AERONET_OCDB = pd.DataFrame()
    AERONET_OCDB_units = {}

    # Date
    AERONET_OCDB['date'] = AERONET_original['Date(dd-mm-yyyy)'].str.replace(':','')
    AERONET_OCDB['date'] = AERONET_OCDB['date'].str[4:] + AERONET_OCDB['date'].str[2:4] + AERONET_OCDB['date'].str[:2]
    AERONET_OCDB_units['date'] = 'yyyymmdd'

    # Time
    AERONET_OCDB['time'] = AERONET_original['Time(hh:mm:ss)']
    AERONET_OCDB_units['time'] = 'hh:mm:ss'

    # Lat/Lon/Alt
    AERONET_OCDB['lat'] = AERONET_original['Site_Latitude(Degrees)']
    AERONET_OCDB['lon'] = AERONET_original['Site_Longitude(Degrees)']
    AERONET_OCDB['altitude'] = AERONET_original['Site_Elevation(m)']
    AERONET_OCDB_units['lat'] = 'degrees'
    AERONET_OCDB_units['lon'] = 'degrees'
    AERONET_OCDB_units['altitude'] = 'm'

    # SZA/OZA: SZA/SAZ at all the wavelengths...
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Solar_Zenith_Angle','SZA','degrees')
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Solar_Azimuth_Angle','SAZ','degrees')

    #Sensor Zenith and Relative Azimuth
    AERONET_OCDB['RelAz'] = AERONET_original['ASea(Degrees)']
    AERONET_OCDB_units['RelAz'] = 'degrees'
    AERONET_OCDB['SenZ' ] = AERONET_original['ZSea(Degrees)']
    AERONET_OCDB_units['SenZ'] = 'degrees'

    #AOT, other spectral quantities..
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lt_mean','Lt','uW/cm^2/nm/sr')
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Li_mean','Lsky','uW/cm^2/nm/sr')
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Rho','Rho','unitless') # Missing OCDB fields
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Aerosol_Optical_Depth','AOT','unitless')
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Ozone_Optical_Depth','o3ot','unitless') # Missing OCDB fields
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Rayleigh_Optical_Depth','rot','unitless') # Missing OCDB fields
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'NO2_Optical_Depth','total_no2','unitless') # Missing OCDB fields
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Water_Vapor_Optical_Depth','wvot','unitless') # Missing OCDB fields

    AERONET_OCDB['Oz'] = AERONET_original['Total_Ozone(Du)']
    AERONET_OCDB_units['Oz'] = 'dobson'
    AERONET_OCDB['total_no2'] = AERONET_original['Total_NO2(DU)'] # Missing OCDB fields
    AERONET_OCDB_units['total_no2'] = 'dobson'
    AERONET_OCDB['total_precipitable_water'] = AERONET_original['Total_Precipitable_Water(cm)'] # Missing OCDB fields
    AERONET_OCDB_units['total_precipitable_water'] = 'cm'
    AERONET_OCDB['Chl-a'] = AERONET_original['Chlorophyll-a']
    AERONET_OCDB_units['Chl-a'] = 'mg/m^3'
    AERONET_OCDB['wind'] = AERONET_original['Wind_Speed(m/s)']
    AERONET_OCDB_units['wind'] = 'm/s'
    AERONET_OCDB['pressure_atm'] = AERONET_original['Pressure(hPa)'] # 1 hPa = 1 mbar
    AERONET_OCDB_units['pressure_atm'] = 'mbar'

    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lw','Lw','uW/cm^2/nm/sr')
    AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lwn','Lwn','uW/cm^2/nm/sr')
    if BRDF_option == 'noBRDF':
        AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lwn','Lwnex','uW/cm^2/nm/sr')
    elif BRDF_option == 'M02':
        AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lwn_f/Q','Lwnex','uW/cm^2/nm/sr')
    elif BRDF_option == 'L11':
        AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lwn_IOP','Lwnex','uW/cm^2/nm/sr')
    else:
        raise ValueError('Script still does not support BRDF_option: %s' % BRDF_option)

    # Store exact central wavelengths in nm.
    waveExact = 1000*AERONET_original[[col for col in AERONET_original.columns if (col.startswith('Exact_Wavelengths') and 'Empty' not in col)]]
    waveExact = waveExact.rename(columns={col: col.replace('Exact_Wavelengths(um)_','Exact_Wavelength') for col in waveExact.columns})
    AERONET_OCDB = pd.concat([AERONET_OCDB,waveExact],axis=1) # Missing OCDB fields
    AERONET_OCDB_units.update({col:'nm' for col in waveExact.columns})

    # Compute Rrs from Lwn_IOP or Lwn_f/Q (according to BRDF_option) from input extraterrestial solar irradiance (Thuillier et al. 2003)
    waveNominal = [col[len('Exact_Wavelength'):] for col in waveExact.columns]

    # Read Thuillier
    F0 = pd.read_csv(pathThuillier)
    # Change units
    F0 = F0.rename(columns={'F0[mW.m-2.nm]':'F0[mW.cm-2.um]'})
    F0['F0[mW.cm-2.um]'] = F0['F0[mW.cm-2.um]']/10

    # Obtain SRF for each "exact wavelength" (Giuseppe Zibordi, pers. comm.)
    AERONET_SRF = AERONET_SRF_Gaussian(F0['Wavelength[nm]'].values, waveExact.values, FWHM=10)
    F0_AERONET = np.sum(AERONET_SRF * F0['F0[mW.cm-2.um]'].values[:, None, None],axis=0)

    # Obtain Rrs = Lwnex/F0_AERONET
    if BRDF_option in ['noBRDF','M02','L11']:
        Rrs = (AERONET_OCDB[[col for col in AERONET_OCDB.columns if col.startswith('Lwnex')]]/F0_AERONET).rename(columns={('Lwnex' + wave):('Rrs' + wave) for wave in waveNominal})
    else:
        raise ValueError('Script still does not support BRDF_option: %s' % BRDF_option)

    # Add to data frame
    AERONET_OCDB = pd.concat([AERONET_OCDB,Rrs],axis=1)
    AERONET_OCDB_units.update({col:'1/sr' for col in Rrs.columns})


    # AERONET HEADER: Hard-coded following the expected format of the AERONET input file.

    headerLines_Original = []
    a_file = open(pathAERONETinput)
    for i in range(6):
        headerLines_Original.append(a_file.readline().strip())

    headerLines_OCDB = ['/begin_header',
                        '/investigators=%s' % headerLines_Original[4].split(';')[0].split('=')[1].strip(),
                        '/affiliations=NA',
                        '/contact=%s' % headerLines_Original[4].split(';')[1].split('=')[1].strip(),
                        '/experiment=AErosol-RObotic-NETwork',
                        '/cruise=%s' % headerLines_Original[1],
                        '/data_file_name=%s' % os.path.basename(pathAERONETinput),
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
                        '/BRDF_option=%s' % BRDF_option,
                        '/start_date=' + AERONET_OCDB['date'].min(),
                        '/end_date='   + AERONET_OCDB['date'].max(),
                        '/north_latitude=%s' % AERONET_OCDB['lat'].max(),
                        '/south_latitude=%s' % AERONET_OCDB['lat'].min(),
                        '/east_longitude=%s' % AERONET_OCDB['lon'].max(),
                        '/west_longitude=%s' % AERONET_OCDB['lon'].min(),
                        '/water_depth=NA',
                        '/missing=-999.0',
                        '/delimiter=comma',
                        '/fields=' + ','.join(AERONET_OCDB_units.keys()),
                        '/units=' + ','.join(AERONET_OCDB_units.values()),
                        '/end_header']

    # Write header into pathAERONEToutput
    with open(pathAERONEToutput, 'w') as f:
        for line in headerLines_OCDB:
            f.write(f"{line}\n")
    f.close()

    # Recover -999 as fill value
    AERONET_OCDB = AERONET_OCDB.fillna(-999)
    # Append dataframe to pathAERONEToutput
    AERONET_OCDB.to_csv(pathAERONEToutput, mode='a',header=False,index=False)
######################################
# TEST
# pathAERONETinput = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET_20220926/20020101_20220903_Helsinki_Lighthouse.LWN_lev20'
# pathAERONEToutput = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET_20220926/20020101_20220903_Helsinki_Lighthouse_OCDB.csv'
# pathThuillier = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/Irradiance_thuillier.csv'
# BRDF_option = 'M02'
# AERONET_OCDB = AERONETv3_main(pathAERONETinput,pathAERONEToutput,pathThuillier,BRDF_option)

if __name__== '__main__':

    parser = argparse.ArgumentParser(description="")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_file.ini'
    config_file.config_file = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/AERONETOC2OCDB_config'
    #
    ####################################################################################################################

    options = wfc.config2options(config_file.config_file)


    AERONETOC2SeaBASS(options['pathMOBYraw'], options['pathOut'], options['dateStart'], options['dateEnd'])
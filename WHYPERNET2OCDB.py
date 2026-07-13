import numpy as np
import zipfile
import os
import pandas as pd
import xarray as xr
import re
import datetime

import workflow_common as wfc

def WHYPERNET2OCDB(pathNative,pathOutput,station,dateStart,dateEnd,NIRsimilaritySpectrum):


    pathNative_unzipped = pathNative[:-len('.zip')]

    if not os.path.exists(pathNative_unzipped):
        with zipfile.ZipFile(pathNative, 'r') as zip_ref:
            zip_ref.extractall(pathNative_unzipped)

    # Identify station
    unzipped_stations = [st for st in os.listdir(pathNative_unzipped) if np.all(st.split('_')[:2] == station.split('_')[:2])]

    if len(unzipped_stations) == 0:
        raise ValueError('Your WHYPERNET station %s is not included in the provided native zip file' % station)
    elif len(unzipped_stations) > 1:
        raise ValueError('Your WHYPERNET station %s is multiply defined in the provided native zip file: %s' % (station, ', '.join(unzipped_stations)))

    path_station = os.path.join(pathNative_unzipped,unzipped_stations[0])

    # HyperNets files
    HNfiles = wfc.list_files_in_directory(path_station)
    HNfiles = sorted([file for file in HNfiles if file.endswith('.nc')])

    # Filter by date
    HNfiles_dates = []
    for file in HNfiles:
        date0 = [s for s in os.path.basename(file).split('_') if re.match('[0-9]{8}[T][0-9]{4}', s) is not None][0]
        date0 = datetime.datetime.strptime(date0, '%Y%m%dT%H%M%S')

        HNfiles_dates.append(date0)

    HNfiles = [file for (file,fileDate) in zip(HNfiles, HNfiles_dates) if ((fileDate >= pd.Timestamp(dateStart)) & (fileDate <= pd.Timestamp(dateEnd)))]

    WHYPERNET_sensor_type = station.split('_')[-1]
    file0 = xr.open_dataset(HNfiles[0], engine='netcdf4')

    if WHYPERNET_sensor_type == 'H':
        SetID = file0.attrs['site_id']
        wavelengthReSample = np.arange(350, 1101, 0.5)
        wavelengthTolerance = 0.25
    elif WHYPERNET_sensor_type == 'P':
        SetID = file0.attrs['platform_id']
        wavelengthReSample = np.arange(355, 947.5, 2.5)
        wavelengthTolerance = 1

    stations = ['%s_%04d' % (SetID, i) for i in range(len(HNfiles))]

    RrsColumns = ['Rrs%.1f' % band for band in wavelengthReSample]
    RrsUncColumns = ['Rrs%.1f_unc' % band for band in wavelengthReSample]

    RrsColumnsUnits = ['1/sr' % band for band in wavelengthReSample]
    RrsUncColumnsUnits = ['1/sr' % band for band in wavelengthReSample]

    outputColumns = ['station', 'date', 'time', 'lat', 'lon', 'SZA', 'RelAz', 'SenZ'] + RrsColumns + RrsUncColumns
    outputColumnsUnits = ['none', 'yyyymmdd', 'hh:mm:ss', 'degrees', 'degrees', 'degrees', 'degrees',
                          'degrees'] + RrsColumnsUnits + RrsUncColumnsUnits

    df = pd.DataFrame(index=stations, columns=outputColumns)

    N = len(HNfiles)

    for n, (station, file) in enumerate(zip(stations, HNfiles)):

        print('WHYPERNET station "%s", file reading: %.1f%%' % (station, 100 * n / N))

        fileName = os.path.basename(file)

        try:
            dset = xr.open_dataset(file, engine='netcdf4')
        except:
            raise ValueError('Issue opening file %s' % fileName)

        bands_input = dset.wavelength.values
        matching_bands = [band for band in wavelengthReSample if np.min(np.abs(bands_input-band))<wavelengthTolerance]
        RrsColumns_OOB =    ['Rrs%.1f'     % band for band in wavelengthReSample if band not in matching_bands]
        RrsUncColumns_OOB = ['Rrs%.1f_unc' % band for band in wavelengthReSample if band not in matching_bands]

        date0 = [s for s in fileName.split('_') if re.match('[0-9]{8}[T][0-9]{4}', s) is not None][0]

        df.loc[station, 'station'] = station
        df.loc[station, 'date'] = date0.split('T')[0]
        df.loc[station, 'time'] = '%s:%s:00' % (date0.split('T')[1][:2], date0.split('T')[1][2:4])
        if WHYPERNET_sensor_type == 'P':
            df.loc[station, 'lat'] = file0.attrs['latitude_maximum']
            df.loc[station, 'lon'] = file0.attrs['longitude_maximum']
            df.loc[station, 'SZA'] = dset.solar_zenith_angle.values[0]
            df.loc[station, 'RelAz'] = 90  # BUG: SAA is set to NAN report to WHYPERNET
            df.loc[station, 'SenZ'] = 40
        else:
            df.loc[station, 'lat'] = file0.attrs['site_latitude']
            df.loc[station, 'lon'] = file0.attrs['site_longitude']
            df.loc[station, 'SZA'] = dset.solar_zenith_angle.values[0]
            df.loc[station, 'RelAz'] = (dset.solar_azimuth_angle - dset.pointing_azimuth_angle).values[0]
            df.loc[station, 'SenZ'] = dset.viewing_zenith_angle.values[0]

        # Screen by quality flag
        if dset.quality_flag.values[0] > 0:
            print('Quality flag(s) ON, Rrs set to NaN ...')
            continue

        if NIRsimilaritySpectrum:
            if WHYPERNET_sensor_type == 'P':
                Rrs_input = dset.reflectance.values.flatten() / np.pi
                RrsUnc_input = dset.reflectance_std.values.flatten() / np.pi
            else:
                Rrs_input = dset.reflectance.values.flatten() / np.pi
                RrsUnc_input = dset.std_reflectance.values.flatten() / np.pi
        else:
            if WHYPERNET_sensor_type == 'P':
                Rrs_input = dset.reflectance_nosc.values.flatten() / np.pi
                RrsUnc_input = dset.reflectance_nosc_std.values.flatten() / np.pi
            else:
                Rrs_input = dset.reflectance_nosc.values.flatten() / np.pi
                RrsUnc_input = dset.std_reflectance_nosc.values.flatten() / np.pi

        df.loc[station, RrsColumns   ] = np.interp(wavelengthReSample, bands_input, Rrs_input   , left=np.nan, right=np.nan)
        df.loc[station, RrsUncColumns] = np.interp(wavelengthReSample, bands_input, RrsUnc_input, left=np.nan, right=np.nan)

        df.loc[station, RrsColumns_OOB   ] = np.nan
        df.loc[station, RrsUncColumns_OOB] = np.nan

    if WHYPERNET_sensor_type == 'H':
        headerLines_OCDB = ['/begin_header',
                            '/investigators=' + file0.attrs['site_pi'].split(' (')[0],
                            '/affiliations=' + file0.attrs['site_pi'].split(' (')[1][:-1],
                            '/contact=' + file0.attrs['creator_email'],
                            '/experiment=WATER HYPERNETS',
                            '/cruise=' + SetID,
                            '! Comments: ' + file0.attrs['title'],
                            '! ' + file0.attrs['abstract'],
                            '! ' + file0.attrs['acknowledgement'],
                            '/calibration_files=%s, %s' % (file0.attrs['instrument_calibration_file_rad'],file0.attrs['instrument_calibration_file_irr']),
                            '/documents=' + file0.attrs['references'],
                            '/data_type=above_water',
                            '/wavelength_option=hyperspectral',
                            '/BRDF_correction=noBRDF',
                            '/rho_correction=M99',
                            '/start_date=%s' % df['date'].max(),
                            '/end_date=%s' % df['date'].min(),
                            '/north_latitude=%s' % df['lat'].max(),
                            '/south_latitude=%s' % df['lat'].min(),
                            '/east_longitude=%s' % df['lon'].max(),
                            '/west_longitude=%s' % df['lon'].min(),
                            '/water_depth=NA',
                            '/missing=-999.0',
                            '/delimiter=comma',
                            '/fields=' + ','.join(outputColumns),
                            '/units=' + ','.join(outputColumnsUnits),
                            '/end_header']

    if WHYPERNET_sensor_type == 'P':
        headerLines_OCDB = ['/begin_header',
                            '/investigators=unknown (ask Water HYPERNET team)',
                            '/affiliations=unknown',
                            '/contact=unknown',
                            '/experiment=WATER HYPERNETS',
                            '/cruise=' + SetID,
                            '/data_type=above_water',
                            '/wavelength_option=hyperspectral',
                            '/BRDF_correction=noBRDF',
                            '/rho_correction=M99',
                            '/start_date=%s' % df['date'].max(),
                            '/end_date=%s' % df['date'].min(),
                            '/north_latitude=%s' % df['lat'].max(),
                            '/south_latitude=%s' % df['lat'].min(),
                            '/east_longitude=%s' % df['lon'].max(),
                            '/west_longitude=%s' % df['lon'].min(),
                            '/water_depth=NA',
                            '/missing=-999.0',
                            '/delimiter=comma',
                            '/fields=' + ','.join(outputColumns),
                            '/units=' + ','.join(outputColumnsUnits),
                            '/end_header']

    # Write header into MOBY_pathOut
    with open(pathOutput, 'w') as f:
        for line in headerLines_OCDB:
            f.write(f"{line}\n")
    f.close()

    # Recover -999 as fill value
    df = df.fillna(-999)
    # Append dataframe to pathMOBYoutput
    df.to_csv(pathOutput, mode='a', header=False, index=False)

def WHYPERNET2OCDB_main(insitu_input,options):

    # Check required fields
    wfc.checkrequiredFields(options, requiredFields=['WHYPERNET_pathNative','insitu_input','WHYPERNET_station'],
                                     message='Field %s should be specified in the inputted config_file.ini')

    # Assign time range if not specified
    if options['WHYPERNET_dateStart'] is None:
        options['WHYPERNET_dateStart'] = '2020-01-01T00:00:00'
    if options['WHYPERNET_dateEnd'] is None:
        options['WHYPERNET_dateEnd'] = str(datetime.datetime.now(datetime.UTC)).replace(' ', 'T')[:19]
    if options.get('WHYPERNET_pathNative') == '':
        raise ValueError('Please specify WHYPERNET_pathNative in your config file')

    if options.get('WHYPERNET_station') == '':
        raise ValueError('Please specify WHYPERNET_station in your config file')

    # Check date format
    datePattern = '[0-9]{4}[-][0-9]{2}[-][0-9]{2}[T][0-9]{2}[:][0-9]{2}[:][0-9]{2}'
    try:
        assert(re.match(datePattern, options['WHYPERNET_dateStart']) is not None)
        assert(re.match(datePattern, options['WHYPERNET_dateEnd']) is not None)
    except:
        raise ValueError('WHYPERNET_dateStart and WHYPERNET_dateEnd should have format yyyy-mm-ddThh:mm:ss!')


    WHYPERNET2OCDB(options['WHYPERNET_pathNative'],
                    insitu_input,
                    options['WHYPERNET_station'],
                    options['WHYPERNET_dateStart'],
                    options['WHYPERNET_dateEnd'],
                    options['WHYPERNET_NIR_similarity_spectrum'])
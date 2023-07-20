import xarray as xr
import numpy as np
import datetime

'''
Draft script to transform new L1 MDB to old L1 MDB 
'''

def insitu_transform(insitu_vars, M0,fill=9.969210e+36):
    Mshape = np.zeros(np.shape(insitu_vars))
    Mshape[:] = fill

    dims = ['satellite_id', 'insitu_id']

    M = xr.DataArray(Mshape, dims=dims)
    for s in range(Mshape.shape[0]):
        for i in range(Mshape.shape[1]):
            mu = insitu_vars[s, i]
            if mu:
                M.loc[{'satellite_id': s, 'insitu_id': i}] = M0.sel({'matchup_id': mu}).values
            else:
                continue

    return M

def insitu_transform_bands(insitu_vars, M0,bandsStr,bands,fill=9.969210e+36):
    Mshape = np.zeros((np.shape(insitu_vars)[0],len(bands),np.shape(insitu_vars)[1]))
    Mshape[:] = fill

    dims = ['satellite_id', 'insitu_bands', 'insitu_id']

    M = xr.DataArray(Mshape, dims=dims, coords={'insitu_bands':bands})
    for s in range(Mshape.shape[0]):
        for b0,b in enumerate(bands):
            for i in range(Mshape.shape[1]):
                mu = insitu_vars[s, i]
                if mu:
                    try:
                        M.loc[{'satellite_id': s, 'insitu_bands': b, 'insitu_id': i}] = M0.sel({'matchup_id': mu, bandsStr:b}).values
                    except:
                        M.loc[{'satellite_id': s, 'insitu_bands': b, 'insitu_id': i}] = -9999
                else:
                    continue

    return M

def MDB2MDB_old_format_main(inputFile,outputDir,platform):



    MDB_in = xr.open_dataset(inputFile,engine='netcdf4')

    MDB_out = xr.Dataset()

    # 0. Re-shape satellite products: Define satellite_id as before
    mu_ids = MDB_in['matchup_id'].values
    mu_ids_sel = []
    sat_ids = []

    for mu_id in mu_ids:
        sat_id = int(mu_id.split('_')[1][1:])
        if sat_id not in sat_ids:
            sat_ids.append(sat_id)
            mu_ids_sel.append(mu_id)

    # 1. 'satellite_time' from 'satellite_acquisition_time'

    M = MDB_in['satellite_acquisition_time'].sel({'matchup_id':mu_ids_sel})
    M_val = np.zeros(np.shape(M))

    for m0,m in enumerate(M.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M_val[m0] = (dt - datetime.datetime(1970, 1, 1)).total_seconds()

    M[:] = M_val
    M = M.astype(np.float64)
    M = M.rename({'matchup_id':'satellite_id'})
    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})

    M.attrs['long_name'] = 'Index with acquisition time (central pixel)'
    M.attrs['units'] = 'Seconds since 1970-1-1'

    MDB_out['satellite_time'] = M


    # 2. 'satellite_PDU' from 'satellite_SatData_name',

    M = MDB_in['satellite_SatData_name'].sel({'matchup_id':mu_ids_sel})

    M = M.rename({'matchup_id':'satellite_id'})
    M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})
    M = M.drop('satellite_id',dim=None)

    M.attrs['long_name'] = 'OLCI source PDU name'
    M.attrs['units'] = '-'

    M = M.astype('str')

    MDB_out['satellite_PDU'] = M

    # 3. 'satellite_bands' from 'satellite_ltoa_bands'

    M = MDB_in['satellite_ltoa_bands']

    M = M.rename({'satellite_ltoa_bands':'satellite_bands'})
    M.attrs['long_name'] = 'Sensor nominal central bands'
    M.attrs['units'] = 'nm'

    MDB_out['satellite_bands'] = M

    # 4. 'satellite_Oa01_radiance' from 'satellite_ltoa',
    for b in range(21):

        b0 = '%02d' % (b+1)

        band = MDB_in['satellite_ltoa_bands'].values[int(b0)-1]
        M = MDB_in['satellite_ltoa'].sel({'matchup_id':mu_ids_sel, 'satellite_ltoa_bands': band}).drop_vars('satellite_ltoa_bands')

        M = M.astype(np.float64)
        M = M.rename({'matchup_id':'satellite_id','satellite_rows':'rows','satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id':('satellite_id',sat_ids)})

        del M.attrs['standard-name']
        M.attrs['standard_name'] = 'toa_upwelling_spectral_radiance'
        M.attrs['long_name'] = 'TOA radiance for OLCI acquisition band Oa'
        M.attrs['units'] = 'mW.m-2.sr-1.nm-1'
        M.attrs['valid_min'] = 0.0
        M.attrs['valid_max'] = 65534.0
        M.attrs['ancillary_variables'] = 'Oa%s_radiance_err' % b0

        MDB_out['satellite_Oa%s_radiance' % b0] = M

    # 5. 'satellite_quality_flags' from 'satellite_flags',
    M = MDB_in['satellite_flags'].sel({'matchup_id':mu_ids_sel})
    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M.attrs['long_name'] = 'Classification and quality flags'
    del M.attrs['standard-name']
    del M.attrs['units']

    M = M.astype('uint32')

    MDB_out['satellite_quality_flags'] = M

    # 6. 'satellite_atmospheric_temperature_profile' from 'satellite_atmospheric_temperature_profile',

    M = MDB_in['satellite_atmospheric_temperature_profile'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_tie_pressure_levels':'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    del M.attrs['standard-name']
    M.attrs['standard_name'] = 'air_temperature'
    M.attrs['long_name'] = 'Air temperature profile'
    M.attrs['units'] = 'K'
    M.attrs['valid_min'] = 0.0
    M.attrs['valid_max'] = 400.0
    M.attrs['ancillary_variables'] = 'reference_pressure_level'

    MDB_out['satellite_atmospheric_temperature_profile'] = M

    # 7. 'satellite_horizontal_wind' from 'satellite_wind',

    M = MDB_in['satellite_wind'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns',
                  'satellite_wind_vectors':'wind_vectors'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']
    M.attrs['long_name'] = 'Horizontal wind vector at 10m altitude'
    M.attrs['units'] = 'm.s-1'
    M.attrs['valid_min'] = -100.0
    M.attrs['valid_max'] = 100.0

    MDB_out['satellite_horizontal_wind'] = M

    # 8. 'satellite_humidity' from 'satellite_humidity'

    M = MDB_in['satellite_humidity'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']

    M.attrs['standard_name'] = 'relative_humidity'
    M.attrs['long_name'] = 'Relative humidity'
    M.attrs['units'] = '%'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0

    MDB_out['satellite_humidity'] = M

    # 9. 'satellite_reference_pressure_level' from 'satellite_reference_pressure_level'

    M = MDB_in['satellite_reference_pressure_level'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_tie_pressure_levels': 'tie_pressure_levels'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']

    M.attrs['standard_name'] = 'air_pressure'
    M.attrs['long_name'] = 'Reference pressure level'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0

    MDB_out['satellite_reference_pressure_level'] = M

    # 10. 'satellite_sea_level_pressure' from 'satellite_sea_level_pressure'

    M = MDB_in['satellite_sea_level_pressure'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']

    M.attrs['standard_name'] = 'air_pressure_at_sea_level'
    M.attrs['long_name'] = 'Mean sea level pressure'
    M.attrs['units'] = 'hPa'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  1500.0

    MDB_out['satellite_sea_level_pressure'] = M

    # 11. 'satellite_total_columnar_water_vapour' from 'satellite_total_columnar_water_vapour'

    M = MDB_in['satellite_total_columnar_water_vapour'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']

    M.attrs['standard_name'] = 'atmosphere_water_vapor_content'
    M.attrs['long_name'] = 'Total column water vapour'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0

    MDB_out['satellite_total_columnar_water_vapour'] = M

    # 12. 'satellite_total_ozone', 'satellite_Oz',

    M = MDB_in['satellite_Oz'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('float32')

    del M.attrs['standard-name']

    M.attrs['standard_name'] = 'atmosphere_mass_content_of_ozone'
    M.attrs['long_name'] = 'Total columnar ozone'
    M.attrs['units'] = 'Kg.m-2'
    M.attrs['valid_min'] =  0.0
    M.attrs['valid_max'] =  100.0

    MDB_out['satellite_total_ozone'] = M

    # 13. geometry variables

    geometries = ['saa','oaa','sza','oza']
    descriptions = ['Sun Azimuth Angle',
                    'Observation (Viewing) Azimuth Angle',
                    'Sun Zenith Angle',
                    'Observation (Viewing) Zenith Angle']
    ranges = [[-180000000.0,180000000.0],
              [-180000000.0,180000000.0],
              [0.0,180000000.0],
              [0.0,180000000.0]]

    for g,d,r in zip(geometries,descriptions,ranges):
        M = MDB_in['satellite_%s' % g].sel({'matchup_id': mu_ids_sel})

        M = M.rename({'matchup_id': 'satellite_id', 'satellite_rows': 'rows', 'satellite_columns': 'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype('float32')

        del M.attrs['standard-name']

        M.attrs['long_name'] = d
        M.attrs['units'] = 'degrees'
        M.attrs['valid_min'] = r[0]
        M.attrs['valid_max'] = r[-1]

        MDB_out['satellite_%s' % g.upper()] = M

    # 14. 'satellite_frame_offset' from 'satellite_frame_offset'

    M = MDB_in['satellite_frame_offset'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('int16')

    del M.attrs['units']
    del M.attrs['standard-name']

    M.attrs['long_name'] = 'Re-sampling along-track frame offset'
    M.attrs['valid_min'] = -15
    M.attrs['valid_max'] = 15
    M.attrs['ancillary_variables'] = 'detector_index'

    MDB_out['satellite_frame_offset'] = M

    # 15. 'satellite_detector_index' from 'satellite_detector_index',

    M = MDB_in['satellite_detector_index'].sel({'matchup_id': mu_ids_sel})

    M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
    M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

    M = M.astype('int16')

    del M.attrs['units']
    del M.attrs['standard-name']

    M.attrs['long_name'] = 'Detector index'
    M.attrs['valid_min'] = 0
    M.attrs['valid_max'] = 3699

    MDB_out['satellite_detector_index'] = M

    # 16. 'central_latitude' and 'central_longitude'
    for n,n0 in {'central_latitude':'satellite_lat','central_longitude':'satellite_lon'}.items():

        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})

        winSize = len(M.satellite_rows.values)
        M = M.sel({'satellite_rows': winSize//2, 'satellite_columns': winSize//2})

        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype(np.float64)

        del M.attrs['standard-name']

        M.attrs['long_name'] = 'Central pixel latitude'
        M.attrs['units'] = 'degrees_north'

        MDB_out[n] = M

    # 17. latitude, longitude, altitude

    lla = {'satellite_lat':{
                'old_name': 'satellite_latitude',
                'long_name': 'DEM corrected latitude',
                'units': 'degrees_north'},
           'satellite_lon':{
                'old_name':'satellite_longitude',
                'long_name': 'DEM corrected longitude',
                'units': 'degrees_east'},
           'satellite_alt': {
                'old_name':'satellite_altitude',
                'long_name': 'DEM corrected altitude',
                'units': 'm'}}

    for n0,n in lla.items():

        M = MDB_in[n0].sel({'matchup_id': mu_ids_sel})

        M = M.rename({'matchup_id': 'satellite_id',
                      'satellite_rows':'rows',
                      'satellite_columns':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype(np.float64)

        del M.attrs['standard-name']

        M.attrs['long_name'] = n['long_name']
        M.attrs['units'] = n['units']

        MDB_out[n['old_name']] = M

    # 18. solar_flux FWHM lambda0

    detector_vars = ['satellite_solar_flux',
                     'satellite_FWHM',
                     'satellite_lambda0']
    detector_vars_long_names = ['In-band solar irradiance, seasonally corrected',
                                'OLCI bandwidth (Full Widths at Half Maximum)',
                                'OLCI characterised central wavelength']
    detector_vars_long_units = ['mW.m-2.nm-1','nm','nm']

    for v,n,u in zip(detector_vars,detector_vars_long_names,detector_vars_long_units):
        M = MDB_in[v].sel({'matchup_id': mu_ids_sel,
                           'satellite_detectors':range(len(MDB_in['satellite_rows']))})

        M0 = MDB_in[v].sel({'matchup_id': mu_ids_sel})
        Mval = np.zeros(M.values.shape)
        detectors = MDB_out['satellite_detectors'].values

        for mu0,mu in enumerate(mu_ids_sel):
            detectors_mu = MDB_out['satellite_detector_index'].values[mu0,0,:]
            Mval[mu0,:,:] = M0.sel({'matchup_id':mu,'satellite_detectors':detectors_mu}).values

        M[:] = Mval

        M = M.rename({'matchup_id': 'satellite_id','satellite_detectors':'columns'})
        M = M.assign_coords({'satellite_id': ('satellite_id', sat_ids)})

        M = M.astype('float64')

        del M.attrs['standard-name']
        M.attrs['long_name'] = n
        M.attrs['units'] = u

        MDB_out[v] = M

    insitu_vars = np.zeros((len(sat_ids),60))
    insitu_vars = insitu_vars.astype(str)
    insitu_vars[:] = ''


    mu_ids = MDB_in['matchup_id']
    for s0,s in enumerate(sat_ids):
        mu0 = [mu for mu in mu_ids.values if (mu.split('_')[1] == 'S%04d' % s)]
        times_0 = np.abs(MDB_in['time_difference'].sel({'matchup_id': mu0}))
        mu0 = times_0.sortby(times_0).matchup_id.values
        for m0,m in enumerate(mu0):
            insitu_vars[s0,m0] = m


    # 19. 'insitu_time', 'insitu_acquisition_time',

    M0 = MDB_in['insitu_acquisition_time'].copy()
    M1 = np.zeros(np.shape(M0))

    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = (dt - datetime.datetime(1971, 1, 1)).total_seconds()

    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = 'Seconds since 1970-1-1'
    M.attrs['long_name'] = 'Observation MOBY time'

    MDB_out['insitu_time'] = M

    # 20. 'time_difference' from 'time_difference'
    M0 = -(10**-9)*MDB_in['time_difference'].astype(np.float64)
    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['long_name'] = 'Absolute time difference between satellite acquisition and MOBY'
    M.attrs['units'] = 'seconds'
    MDB_out['time_difference'] = M

    # 21.'insitu_bands',
    MDB_out = MDB_out.assign_coords({"insitu_bands": MDB_in['insitu_Rrs_S3A_OLCI_bands'].values})
    MDB_out['insitu_bands'].attrs['long_name'] = 'Sensor nominal central bands'
    MDB_out['insitu_bands'].attrs['units'] = 'nm'

    # 22. 'insitu_Es_bands' from 'insitu_Ed_S3A_OLCI_bands'
    MDB_out = MDB_out.assign_coords({"insitu_Es_bands": MDB_in['insitu_Ed_S3A_OLCI_bands'].values})
    MDB_out['insitu_Es_bands'].attrs['long_name'] = 'MOBY bands central wavelengths for Es'
    MDB_out['insitu_Es_bands'].attrs['units'] = 'nm'

    # 23. insitu_Rrs

    insitu_bands0 = 'insitu_Rrs_%s_OLCI_bands' % platform

    bands = MDB_out['satellite_bands'].values

    for b0,b in enumerate(bands):

        bStr = '%02d' % (b0+1)
        try:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: b}).drop_vars(insitu_bands0)
        except:
            M0 = MDB_in['insitu_Rrs_%s_OLCI' % platform].sel({insitu_bands0: 400.0}).drop_vars(insitu_bands0)
            M0[:] = -9999
        M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

        M.attrs['long_name'] = 'Remote Sensing Reflectance at %s nm' % b
        M.attrs['units'] = 'sr-1'
        MDB_out['insitu_Oa%s_Rrs' % bStr] = M

    # 24. 'insitu_Lwn'

    # 25. 'insitu_Lw' from 'insitu_Lw',
    bandsStr = 'insitu_Lw_%s_OLCI_bands' % platform
    bands = MDB_out['satellite_bands'].values
    M0 = MDB_in['insitu_Lw_%s_OLCI' % platform]
    M = insitu_transform_bands(insitu_vars, M0,bandsStr,bands)
    M.attrs['long_name'] = 'Water Leaving Radiance'
    M.attrs['units'] = 'uW.cm-2.sr-1.nm-1'

    MDB_out['insitu_Lw'] = M

    # 26. 'insitu_Es'
    bandsStr = 'insitu_Ed_%s_OLCI_bands' % platform
    bands = MDB_out['satellite_bands'].values
    M0 = MDB_in['insitu_Ed_%s_OLCI' % platform]
    M = insitu_transform_bands(insitu_vars, M0,bandsStr,bands)
    M.attrs['long_name'] = 'Surface Irradiance'
    M.attrs['units'] = 'uW.cm-2.nm-1'

    MDB_out['insitu_Es'] = M

    # 27. 'insitu_available_measurements',
    insitu_num = np.zeros(len(sat_ids),dtype=int)
    for s in range(insitu_vars.shape[0]):
        insitu_num[s] = 0
        for m in range(insitu_vars.shape[1]):
            if insitu_vars[s,m]:
                insitu_num[s] += 1
            else:
                continue

    MDB_out['insitu_available_measurements'] = xr.DataArray(insitu_num,dims='satellite_id')
    MDB_out['insitu_available_measurements'].attrs['long_name'] = 'Number of MOBY available measurements within +/- 24 hours from satellite overpassing time'
    MDB_out['insitu_available_measurements'].attrs['units'] = '-'

    # 28. 'insitu_Year' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy()
    M1 = np.zeros(np.shape(M0))

    for m0,m in enumerate(M0.values):
        dt = datetime.datetime.fromisoformat(str(m))
        M1[m0] = dt.year

    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = 'years'
    M.attrs['long_name'] = 'Year of the corresponding MOBY acquisition'

    MDB_out['insitu_Year'] = M

    # 29. 'insitu_JDay' from 'insitu_acquisition_time'
    M0 = MDB_in['insitu_acquisition_time'].copy()
    M1 = np.zeros(np.shape(M0))

    for m0,m in enumerate(M0.values):
        M1[m0] = datetime.datetime.fromisoformat(str(m)).toordinal() + 1721424

    M0[:] = 0
    M0 = M0.astype(int)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = 'years'
    M.attrs['long_name'] = 'Year of the corresponding MOBY acquisition'

    MDB_out['insitu_Year'] = M

    #  'insitu_Deploy', MDB_in['insitu_stations']
    M0 = MDB_in['insitu_stations'].copy()
    M1 = np.zeros(np.shape(M0))

    for m0,m in enumerate(M0.values):
        M1[m0] = float(m.split('_')[0].split('-')[1][1:])

    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'MOBY deployment identification number'

    MDB_out['insitu_Deploy'] = M

    #  'insitu_latitude','insitu_lat',
    M0 = MDB_in['insitu_lat'].copy()
    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = 'degrees_north'
    M.attrs['long_name'] = 'Latitude for MOBY buoy'

    MDB_out['insitu_latitude'] = M

    #  'insitu_longitude','insitu_lon',
    M0 = MDB_in['insitu_lon'].copy()
    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = 'degrees_east'
    M.attrs['long_name'] = 'Longitude for MOBY buoy'

    MDB_out['insitu_longitude'] = M

    #  'insitu_status', 'insitu_status',
    M0 = MDB_in['insitu_status'].copy()
    M1 = np.zeros(np.shape(M0),dtype=np.float64)
    for m0,m in enumerate(M0.values):
        if m == 'Good':
            M1[m0] = 1
        elif m == 'Questionable':
            M1[m0] = 2

    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'MOBY data status (1 = Good and 2 = Questionable)'

    MDB_out['insitu_status'] = M


    #  'insitu_arm', 'insitu_comment',
    M0 = MDB_in['insitu_comment'].copy()
    M1 = np.zeros(np.shape(M0),dtype=np.float64)
    for m0,m in enumerate(M0.values):
        M1[m0] = float(m.split(': ')[1])

    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'MOBY arms used: 1 = LuTop-LuMid, 2 = LuTop-LuBot, 7 = LuMid-LuBot'

    MDB_out['insitu_arm'] = M

    #  'insitu_process_status',????????????????????????????]
    M0 = MDB_in['insitu_comment'].copy()
    M1 = np.zeros(np.shape(M0),dtype=np.float64)
    for m0,m in enumerate(M0.values):
        M1[m0] = 1 # Discuss with Constant...

    M0[:] = 0
    M0 = M0.astype(np.float64)
    M0[:] = M1

    M = insitu_transform(insitu_vars, M0,fill=9.969210e+36)

    M.attrs['units'] = '-'
    M.attrs['long_name'] = 'MOBY data reprocessing status: pre (0) or post (1) deployment calibration'

    MDB_out['insitu_process_status'] = M

    MDB_out = MDB_out.drop('satellite_id',dim=None)
    MDB_out = MDB_out.drop('rows',dim=None)
    MDB_out = MDB_out.drop('columns',dim=None)

    MDB_out = MDB_out.drop('tie_pressure_levels',dim=None)
    MDB_out = MDB_out.drop('wind_vectors',dim=None)
    MDB_out = MDB_out.drop('satellite_detectors',dim=None)

    MDB_out['creation_time']   =  '2020-09-18T06:58:35.926618'
    MDB_out['MDB_version']     = '4'
    MDB_out['satellite']       = 'A'
    MDB_out['sensor']          = 'olci'
    MDB_out['description']     =  '%s OLCI EFR L1 - MOBY Matchups Data Base' % platform
    MDB_out['moby_processing'] =  'Oct 2016'
    MDB_out['data_policy']     =  'MOBY data have been downloaded from https://www.star.nesdis.noaa.gov/sod/moby/gold/. We acknowledge NOAA CoastWatch/OceanWatch for them. The applicable data policies must be followed. Please check at https://www.mlml.calstate.edu/moby/ about data usage policy.
    MDB_out['configuration_time'] =  '2016-04-01 - 2020-09-18'
    MDB_out['site'] = 'MOBY'

    MDB_out.to_netcdf(path=outputDir,mode='w',engine='netcdf4')

    return

if __name__ == "__main__":

    # inputFile = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_L1_format_change_test/MDB/MDB_S3A_OLCI_L1_IPF_OL__L1_.002_FR_test_protocol_L1_3x3_MOBY.nc'
    # outputDir = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_L1_format_change_test/MDB_S3A_OLCI_L1_MOBY_for_CM_to_test.nc'
    # platform = 'S3A'

    # Compare with sample old MDB
    # MDB_sample = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_L1_format_change_test/MDB_S3A_OLCI_L1_MOBY.nc'
    # MDB_sample = xr.open_dataset(MDB_sample,engine='netcdf4',decode_times=False)

    MDB2MDB_old_format_main(inputFile,outputDir,platform)
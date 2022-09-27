import pandas as pd
import numpy as np
import re

def AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,field_original,field_OCDB,units_OCDB):
    col_original = [col for col in AERONET_original if (col.startswith(field_original) and ('[Empty]' not in col))]
    col_OCDB = [field_OCDB + ''.join(re.findall('\d', col)) for col in col_original]

    AERONET_OCDB[col_OCDB] = AERONET_original[col_original]
    AERONET_OCDB_units.update({col: units_OCDB for col in col_OCDB})

    return AERONET_OCDB,AERONET_OCDB_units

path = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/TestAERONET_20220926/20020101_20220903_Helsinki_Lighthouse.LWN_lev20'

AERONET_original = pd.read_csv(path,skiprows=6)
AERONET_original = AERONET_original.replace(-999,np.nan)

AERONET_OCDB = pd.DataFrame()
AERONET_OCDB_units = {}

# Date
AERONET_OCDB['date'] = AERONET_original['Date(dd-mm-yyyy)'].str.replace(':','')
AERONET_OCDB['date'] = AERONET_OCDB['date'].str[4:] + AERONET_OCDB['date'].str[2:4] + AERONET_OCDB['date'].str[:2]
AERONET_OCDB_units['date'] = 'yyyymmdd'

# Time
AERONET_OCDB['time'] = AERONET_original['Time(hh:mm:ss)']
AERONET_OCDB_units['time'] = 'hh:mm:ss'

# Lat/Lon
AERONET_OCDB['lat'] = AERONET_original['Site_Latitude(Degrees)']
AERONET_OCDB['lon'] = AERONET_original['Site_Longitude(Degrees)']
AERONET_OCDB['altitude'] = AERONET_original['Site_Elevation(m)']
AERONET_OCDB_units['lat'] = 'degrees'
AERONET_OCDB_units['lon'] = 'degrees'
AERONET_OCDB_units['altitude'] = 'degrees'

# SZA/OZA: Average of SZA/SAZ at all the wavelengths...
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Solar_Zenith_Angle','SZA','degrees')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Solar_Zenith_Angle','SZA','degrees')


#Sensor Zenith and Relative Azimuth
AERONET_OCDB['RelAz'] = AERONET_original['ASea(Degrees)']
AERONET_OCDB_units['RelAz'] = 'degrees'
AERONET_OCDB['SenZ' ] = AERONET_original['ZSea(Degrees)']
AERONET_OCDB_units['SenZ'] = 'degrees'

#AOT, other spectral quantities..
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Lt_mean','Lw','uW/cm^2/nm/sr')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Li_mean','Lsky','uW/cm^2/nm/sr')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Rho','Rho','unitless')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Aerosol_Optical_Depth','AOT','unitless')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Ozone_Optical_Depth','O3OT','unitless')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Rayleigh_Optical_Depth','ROT','unitless')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'NO2_Optical_Depth','ROT','unitless')
AERONET_OCDB,AERONET_OCDB_units = AERONET2OCDBspectral(AERONET_original,AERONET_OCDB,AERONET_OCDB_units,'Water_Vapor_Optical_Depth','WvpOT','unitless')

AERONET_OCDB[''] = AERONET_original['Total_Ozone(Du)']
AERONET_OCDB_units[''] = ''
AERONET_OCDB[''] = AERONET_original['Total_NO2(DU)']
AERONET_OCDB_units[''] = ''
AERONET_OCDB['TPW'] = AERONET_original['Total_Precipitable_Water(cm)']
AERONET_OCDB_units['TPW'] = 'cm'
AERONET_OCDB['Chl-a'] = AERONET_original['Chlorophyll-a']
AERONET_OCDB_units['Chl-a'] = 'mg.m-3'
AERONET_OCDB['wind'] = AERONET_original['Wind_Speed(m/s)']
AERONET_OCDB_units['wind'] = 'm.s-1'
AERONET_OCDB['pressure_atm'] = AERONET_original['Pressure(hPa)']/100 # 1 hPa = 0.01 dbar
AERONET_OCDB_units['pressure_atm'] = 'dbar' #
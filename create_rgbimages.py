'''
Purpose of this script: Create RGB images from SatData (Satellite  L2 Data)
author: Eleni '''

#import the necessary libraries
import xarray as xr
import numpy as np
import glob
import matplotlib as plt
import matplotlib.ticker as mticker
import os
import warnings
warnings.filterwarnings('ignore')

#Path to the Satellite Data files

directory_path  = '../SatData'

# Function to process Sentinel 3 Data
def process_sentinel3(file_path):
    band_vars = xr.open_mfdataset(file_path)

    #Natural color single band
    red = band_vars['Oa8_reflectance']
    green = band_vars['Oa06_reflectance']
    blue = band_vars['Oa2_reflectance']

    return red, green, blue

#Function to process MODIS Aqua data
def process_modis_aqua(file_path):
    dt = datatree.open_datatree(file_path):
    dt_fixed = dt.map_over_subtree(fix_dimension_names)
    all_dsets = [subtree.ds for node, subtree in dt_fixed.items()]
    ds = xr.merge(all_dsets, combine_attrs = "drop_conflicts")
    ds = ds.set_coords(['latitude','longitude'])
    red = ds['Rrs_645']
    green = ds['Rrs_547']
    blue = ds['Rrs_443']
    return red, green, blue

#Function to process Suomi_NPP Data

def process_suomi_npp(file_path):
    dt = datatree.open_datatree(file_path):
    dt_fixed = dt.map_over_subtree(fix_dimension_names)
    all_dsets = [subtree.ds for node, subtree in dt_fixed.items()]
    ds = xr.merge(all_dsets, combine_attrs="drop_conflicts")
    ds = ds.set_coords(['latitude', 'longitude'])
    red = ds['Rrs_671']
    green = ds['Rrs_551']
    blue = ds['Rrs_443']
    return red, green, blue

#Function to process NOAA-20 Data
def process_NOAA_20(file_path):
    dt = datatree.open_datatree(file_path):
    dt_fixed = dt.map_over_subtree(fix_dimension_names)
    all_dsets = [subtree.ds for node, subtree in dt_fixed.items()]
    ds = xr.merge(all_dsets, combine_attrs="drop_conflicts")
    ds = ds.set_coords(['latitude', 'longitude'])
    red = ds['Rrs_667']
    green = ds['Rrs_556']
    blue = ds['Rrs_445']
    return red, green, blue

#Function to process SeaHawk Data
def process_SeaHawk(file_path):
    dt = datatree.open_datatree(file_path):
    dt_fixed = dt.map_over_subtree(fix_dimension_names)
    all_dsets = [subtree.ds for node, subtree in dt_fixed.items()]
    ds = xr.merge(all_dsets, combine_attrs="drop_conflicts")
    ds = ds.set_coords(['latitude', 'longitude'])
    red = ds['Rrs_670']
    green = ds['Rrs_556']
    blue = ds['Rrs_447']
    return red, green, blue


#Read all .nc files and process based on satellite data type
for nc_file in glob.glob(os.path.join(directory_path,"*.nc")):
    file_name = os.path.basename(nc_file)
    if file_name.startswith('Oa'):
        red, green, blue = process_sentinel3(nc_file)
    elif file_name.startswith('AQUA_MODIS'):
        red, green, blue = process_modis_aqua(nc_file)
    elif file_name.startswith('JPSS1_VIIRS'):
        red, green, blue = process_NOAA_20()
    elif file_name.startswith('SNPP_VIIRS'):
        red, green, blue = process_suomi_npp(nc_file)
    elif file_name.startswith('SEAHAWK'):
        red, green, blue = process_SeaHawk(nc_file)

    else
        print(f"Uknown satellite data type for file: {file_name}")


# Create np arrays of the bands

red_compute = red.compute()

green_compute = green.compute()

blue_compute = blue.compute()


# Define a function to replace NaNs and negative values with 0

def preprocess_band(band):

    band = np.nan_to_num(band, nan= 0) #setting the nan values to 0

    band[band < 0 ] = 0 #setting the negative values to 0

    return band


# Defining the function to calculate the 5th and 95th percentiles of the band's data

def clip_and_normalize_band(band):

    band_min, band_max = np.percentile(band,5),np.percentile(band,95) #setting the min and max of the band


    #Only keep the data between the min and max - keeping the values within the 5th and 95th percentile range

    band_clipped = np.clip(band,band_min,band_max)


    #Normalize the clipped band, Xnorm = (X - Xmin) / (Xmax - Xmin)

    normalized_band = (band_clipped - band_min) / (band_max - band_min)

    return normalized_band


#Applying the functions to the bands

#Setting the NaNs and negative values to 0

red_processed = preprocess_band(red_compute) #For the red band

green_processed =preprocess_band(green_compute) #For the green band

blue_processed = preprocess_band(blue_compute) #For the blue band

#Normalizing the bands

red_normalized = clip_and_normalize_band(red_processed)

green_normalized = clip_and_normalize_band(green_processed)

blue_normalized = clip_and_normalize_band(blue_processed)

# Stack the normalized bands together

rgb_normalized = np.stack(red_normalized, green_normalized, blue_normalized)

#Plotting the image

plt.figure( figsize = (10,10))
plt.imshow(rgb_normalized)
plt.axis('off')
plt.show()























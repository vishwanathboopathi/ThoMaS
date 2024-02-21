'''
Purpose of this script: Create RGB images from SatData (Satellite  L2 Data)
This is only for the Sentinel 3 Data for the time being
author: Eleni '''

#import the necessary libraries
import xarray as xr
import pandas as pd
import numpy as np
import cartopy.crs as ccrs
import glob
import matplotlib as plt
import matplotlib.ticker as mticker
import os
import dask.array as da
import warnings
warnings.filterwarnings('ignore')

#Path to the Satellite Data files

directory_path = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/examples/example3/Gironde/SatData/S3B_OL_2_WFR____20210904T100348_20210904T100648_20210905T223750_0179_056_293_2160_MAR_O_NT_003.SEN3'

# Read the reflectance files
# Each file represents a different spectral band of the satellite data

bands = xr.open_mfdataset(glob.glob(os.path.join(directory_path,'Oa*.nc')))



# Define the bands needed for the RGB , red, green and blue bands

red = bands['Oa08_reflectance']

green = bands['Oa06_reflectance']

blue = bands['Oa02_reflectance']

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























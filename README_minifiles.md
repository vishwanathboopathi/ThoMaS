# Step "minifiles"

**Minifiles** are netCDF files where a subset of selected relevant information from a SatData in a location 
(station) of interest is gathered and stored in a universal standard format. These netCDFs are sliced in the horizontal
 dimensions to a window of a given size (typically 25x25 px^2, or 5x5 px^2), whose centroid is determined according 
 to the pixel of minimum orthodromic distance to a queried (lat,lon) pair.

When executing step **minifiles**, ThoMaS will extract minifiles from the listed files in SatDataLists 
(see [here](README_SatData.md/step-satdata-expected-outputs)):

- centred at the location of interest,

- following the same resolution, level and collection of the associated SatData file,

- with a given user-defined window size in pixels (must be an odd number: 3px, 5px...).

## minifile naming convention

```SatData_name.latLonTag_minifiles_winSizexminifiles_winSize.nc```

e.g. 

```S3B_OL_2_WFR____20210308T092958_20210308T093258_20210901T045653_0179_050_036______MAR_R_NT_003.SEN3.E01250830N4531390_5x5.nc```

where 

- ```SatData_name``` = ```S3B_OL_2_WFR____20210308T092958_20210308T093258_20210901T045653_0179_050_036______MAR_R_NT_003.SEN3```

- ```latLonTag``` = ```E01250830N4531390``` means that the query location was (45.31390N,12.50830E), 

- ```minifiles_winSizexminifiles_winSize``` =  ```5x5``` is the size - in px. - of the minifile 
(```minifiles_winSize```=5)

## minifiles section in config file

```config_file.ini``` must contain a ```[minifiles]``` section if running this step:

```
[minifiles]
minifiles_winSize: 5
```

...where ```minifiles_winSize``` is and odd number (1, 3, 5, ...) indicating the requested size of the window.


## Step minifiles: expected inputs

To execute step ```minifiles```, [step ```SatData```](README_SatData.md) should have been run first. 
The following inputs are required:

- ```satellite_datasets.csv``` file 

- SatData must already be stored under the directories specified in ```satellite_datasets.csv```

- SatDataLists directory and its content should have been created under ```path_output``` defined in ```config_file.ini```.

## Step minifiles: expected outputs

- "minifiles" directory, stored under ```path_output```, containing all the processed minifiles.

- "minifilesLists" directory, stored under ```path_output```, containing lists of minifiles.

- Find an example minifile in ```examples/example_files```.

## Additional information

- In minifiles obtained from standard EUMETSAT S3/OLCI products, the geometric variables such as 
solar and viewing angles are bi-linearly interpolated from the tie-point grid into 
the regular grid of the product (i.e. the same lat-lon grid as water reflectance and other geophysical products).

dd# Step "EDB"

EDB (Extraction Data Base) files are netCDF files stacking all the [minifiles](README_minifiles.md) relevant to a 
particular user request (i.e. a particular row in ```satellite_datasets.csv```, read [here](README_SatData.md)) into a 
single netCDF, additionally containing all the relevant statistical information (pixel-by-pixel flagging, outlier 
removal, central and dispersion values before/after outlier/mask removal, etc.) following a user-specified 
extraction protocol.

During the step EDB, ThoMaS will

- Apply transformations to satellite data before storing into the EDB file to make them comparable to in situ:

   - standardisation of names and units of variables
   
   - application of gain, offset and scale transformation, e.g. 
   
        - log10-to-linear conversion for tsm - total suspended matter - over OLCI standard TSM_NN product

- Apply BRDF correction over Remote-sensing reflectance (if specified by user under ```satellite_BRDF```, 
read [here](README_SatData.md)).
    
- Calculate statistics of macropixels (extraction windows) under user-requested extraction protocols 
(read [here](README_EDB.md/#create-your-own-extraction-protocols)).

## EDB section in config file

```
[EDB]
EDB_winSizes: 3, 5
EDB_protocols_L1: test_protocol_L1
EDB_protocols_L2: EUMETSAT_standard_L2
```

... where

- ```EDB_winSizes``` is the requested macropixel size or list of macropixel sizes
(separated by COMMA+SPACE as in the example).

    - NB: This value (or list of values) must be odd integer(s) (e.g. 1, 3, 5) 
    all smaller or equal than ```minifiles_winSize``` (read [here](README_minifiles.md))

- ```EDB_protocols_L1``` is the requested extraction protocol or list of extraction protocols
(separated by COMMA+SPACE as in the example) for level L1 products. If not interested in L1 products, you can leave this
option blank or not define it.

- ```EDB_protocols_L2``` is the requested extraction protocol or list of extraction protocols
(separated by COMMA+SPACE as in the example) for level L1 products. If not interested in L2 products, you can leave this
option blank or not define it.

    - See which ```protocols``` are currently implemented on ThoMaS or customize your own extraction protocol, 
    read [here](README_EDB.md/#create-your-own-extraction-protocols)

## Step EDB: expected inputs

To execute step ```EDB```, [step ```minifiles```](README_minifiles.md) should have been run first.
The following inputs are required:

- ```satellite_datasets.csv``` file 

- minifiles must already be stored under ```path_output/minifiles```,  ```path_output``` defined in ```config_file.ini```

- ```minifilesLists``` directory and its content should have been created under ```path_output```.

## Step EDB: expected outputs

- "EDB" directory, stored under ```path_output```, containing all the processed EDB files.

    - An EDB file is obtained per:

        - Each extraction set (each row entry in the ```satellite_datasets.csv``` file)
        
        - Each extraction protocol (of the corresponding product level, L1 or L2), specified in ```config_file.ini```.
        
        - Each window size, specified in ```config_file.ini```.

- Find an example of EDB file in ```examples/example_files```.

## EDB file naming convention

```EDB_(Satellite_Platform)_(Satellite_Sensor)_(Level)_(Processor)_(Collection)_(Resolution)_(ExtractionProtocol)_(WinSizexWinSize)_(SiteID).nc```

e.g.

```EDB_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_3x3_Helsinki_Lighthouse.nc```

...where

-```Satellite_Platform``` = ```S3A```

-```Satellite_Sensor``` = ```OLCI```

-```Level``` = ```L2```

-```Processor``` = ```IPF```

-```Collection``` = ```OL__L2M.003```

-```Resolution``` = ```FR```

-```Estraction_protocol``` = ```EUMETSAT_standard_L2```

-```WinSizexWinSize``` = ```3x3```

-```SiteID``` = ```Helsinki_Lighthouse```

## Additional information

### Create your own extraction protocols

NB: The currently existing protocols can be found under the ```./protocols``` directory.
These are further organised into subdirectories according to processor, level, sensor and platform.

We will take the "EUMETSAT_standard protocol file" (under ```/protocols/IPF_L2_S3A_OLCI```) 
as an example, which follows [EUMETSAT matchup protocol](https://www.eumetsat.int/media/44087), section 3.
 Clarifications will be given below a given row - if required - by an arrow "-->"

```
[products_bands]
rhow_bands: 400, 412, 443, 490, 510, 560, 620, 665, 674, 681, 709, 754, 779, 865, 885, 1016
aot_bands: 865

[pixel-by-pixel-screening]
global_flags-exclude: nonOp_sza_>_70, nonOp_oza_>_60, LAND, CLOUD, CLOUD_AMBIGUOUS, CLOUD_MARGIN, INVALID, COSMETIC, SATURATED, SUSPECT, HISOLZEN, HIGHGLINT, SNOW_ICE
--> These flags will be considered to screen all the products. 
--> Non-operational "nonOp" flags can be defined by setting thresholds of any of the products listed in the product section.
--> e.g. nonOp_tsm_>_10 creates a non-operational flag to screen high-TSM values.
rhow_flags-exclude: AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8 --> These are additional flags to use over the rhow product.
--> These flags will only apply over rhow products (all bands).
chl_flags-exclude: AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8, OC4ME_FAIL
tsm_flags-exclude: OCNN_FAIL
par_flags-exclude: PAR_FAIL
global_outliers: above_mean_1.5_std, below_mean_1.5_std
--> above_mean_1.5_std = Detect outlier if pixel is above mean + 1.5*std
--> below_mean_1.5_std = Detect outlier if pixel is below mean - 1.5*std
--> NB: mean/std can be replaced by any other statistic (see table above), same for the tolerance coefficient 1.5
--> "global" means it applies to all products. If left empty, no outliers are detected.

[stats]
global_stats: mean, median, std, iqr, cv, qcd, N, N_flagged, N_outliers
--> These stats will be computed over all the products mentioned in the products section
global_stats_central: median
global_stats_dispersion: std
global_stats_percentual-dispersion: cv

[macropixel-screening]
macropixel-screening: rhow:flag-free-fraction:<_0.5, rhow:cv:560:>_15
--> These are given by: PROD:STAT(or CRITERION):BAND(if spectral):comparisonOperator_Threshold
--> e.g. "rhow:flag-free-fraction:<_0.5" means "discard window if flag-free fraction is less than 0.5" (i.e. flag-free fraction must be MORE or EQUAL than 0.5)
--> e.g. "rhow:cv:560:>_15" means "discard window if CV(rho_w(560)) is more than 15%"
--> e.g. "chl:median:>_0.1" means "discard window if median(chl) is more than 0.1 mg.m-3"
```


### Statistics in EDB file

The statistics in an EDB file are presented at three stages (```stats_stages``` dimension):
    
1. Before flag and outlier removal ("BFOR"). This is equivalent to the full window.

2. Before outlier removal ("BOR"), but after flag removal.

3. After flag and outlier removal ("final").
    

 **[IMPORTANT]** The EDB netCDF file will keep all the extractions, regardless if a particular extraction window 
suprassed or not the "macro-pixel" screening criteria of a given protocol. To see which macro-pixel criteria were 
surpassed by each extraction see variable ```flags_macropixel``` in the EDB netCDF. A given extraction is valid only if
this flag equals **0**.


### Definition of some standard products present in an EDB file

Name  | Type                    | Description
---   | ---                     | --- 
ltoa  | L1 spectral product     | Top-of-atmoshpere upwelling spectral radiance (mW.m-2.sr-1.nm-1)
Rrs   | L2 spectral product     | Remote-sensing reflectance (sr-1, Rrs = rhow/pi, rhow=water-leaving radiance reflectance)
aot   | L2 spectral product     | Aerosol optical thickness
ang   | L2 spectral product     | Aerosol Angstrom exponent
tsm   | L2 non-spectral product | Total Suspended Matter (g.m-3)
chl   | L2 non-spectral product | Chlorophyll-a concentration (mg.m-3)
par   | L2 non-spectral product | Photosynthetically-active radiation (microeinstein.m-2.s-1)
lat   | L1/2 ancillary product  | Latitude (degrees North)
lon   | L1/2 ancillary product  | Longitude (degrees East)
alt   | L1/2 ancillary product  | DEM-corrected altitude (meters)
sza   | L1/2 ancillary product  | Solar Zenith Angle (degrees from zenith)
oza   | L1/2 ancillary product  | Observation Zenith Angle (degrees from zenith)
saa   | L1/2 ancillary product  | Solar Azimuth Angle (degrees from local North)
oaa   | L1/2 ancillary product  | Observation Azimuth Angle (degrees from local North)
flags | L1/2 ancillary product  | Quality flags

### Definition of standard statistics over products present in an EDB file
    
Name       | Type      | Description 
---        | ---       | --- 
mean       | statistic | Arithmetic mean
std        | statistic | Standard deviation 
cv         | statistic | Coefficient of variation (100.std/mean)
median     | statistic | Median ( = 2nd quartile)
q1         | statistic | First quartile of sample
q3         | statistic | Third quartile of sample
iqr        | statistic | Inter-quartile range (q3-q1)
qcd        | statistic | Quartile coefficient of dispersion (q3-q1)/(q3+q1)
N          | statistic | Number of pixels inside window (=EDB_winSize^2)
N_flagged  | statistic | Number of flagged pixels
N_outliers | statistic | Number of detected outliers


### Global attributes in the EDB file

All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.
    
e.g.

```ncdump -h EDB_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_3x3_Helsinki_Lighthouse.nc```

will retrieve...

```
...
// global attributes:

:description = "Extraction database file (EDB) for set Helsinki_Lighthouse, satellite platform S3A, satellite sensor OLCI, product level L2, processor IPF, collection OL__L2M.003, resolution FR, extraction protocol EUMETSAT_standard_L2 and window size 3" ;
:institution = "European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)" ;
:contact = "Juan Ignacio Gossn, ops@eumetsat.int" ;
:creation_time = "2023-03-10T13:21:01.633327" ;
:EDB_protocol = "EUMETSAT_standard_L2" ;
:EDB_winSize = 3LL ;
:products_spectral = "Rrs, aot, ang" ;
:products_nonSpectral = "chl, tsm, par" ;
:products_ancillary = "lat, lon, sza, oza, saa, oaa, wind, sea_level_pressure, atmospheric_temperature_profile, total_columnar_water_vapour, Oz, humidity, reference_pressure_level, detector_index, lambda0, FWHM, solar_flux, flags" ;
:global_flags-exclude = "nonOp_sza_>_70, nonOp_oza_>_60, LAND, CLOUD, CLOUD_AMBIGUOUS, CLOUD_MARGIN, INVALID, COSMETIC, SATURATED, SUSPECT, HISOLZEN, HIGHGLINT, SNOW_ICE" ;
:Rrs_flags-exclude = "AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8" ;
:chl_flags-exclude = "AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8, OC4ME_FAIL" ;
:tsm_flags-exclude = "OCNN_FAIL" ;
:par_flags-exclude = "PAR_FAIL" ;
:global_outliers = "above_mean_1.5_std, below_mean_1.5_std" ;
:global_stats = "mean, median, std, iqr, cv, qcd, N, N_flagged, N_outliers" ;
:global_stats_central = "median" ;
:global_stats_dispersion = "std" ;
:global_stats_percentual-dispersion = "cv" ;
:macropixel-screening = "Rrs:flag-free-fraction:<_0.5, Rrs:cv:560.0:>_20" ;
:Rrs_central = "median" ;
:Rrs_dispersion = "std" ;
:Rrs_percentual-dispersion = "cv" ;
:aot_central = "median" ;
:aot_dispersion = "std" ;
:aot_percentual-dispersion = "cv" ;
:ang_central = "median" ;
:ang_dispersion = "std" ;
:ang_percentual-dispersion = "cv" ;
:chl_central = "median" ;
:chl_dispersion = "std" ;
:chl_percentual-dispersion = "cv" ;
:tsm_central = "median" ;
:tsm_dispersion = "std" ;
:tsm_percentual-dispersion = "cv" ;
:par_central = "median" ;
:par_dispersion = "std" ;
:par_percentual-dispersion = "cv" ;
:SetID = "Helsinki_Lighthouse" ;
:Platform = "S3A" ;
:Sensor = "OLCI" ;
:Level = "L2" ;
:Processor = "IPF" ;
:Collection = "OL__L2M.003" ;
:Resolution = "FR" ;
:path_to_latLonTimeRanges = "/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/TestAERONET/latLonTimeRanges.csv" ;
:path_to_SatData = "EUMETSATdataStore:/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/TestAERONET/SatData" ;
:BRDF = "noBRDF" ;

```


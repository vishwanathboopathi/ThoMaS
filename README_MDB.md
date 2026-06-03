# Step "MDB"


Combine insitu (IDB) and satellite (EDB) information indexed into insitu-satellite matchup pairs, 
interpolate in time, calculate matchup statistics and store into a standard netCDF file (Matchup Data Base, MDB). 
Perform plots with the results of the matchups.

During this step, ThoMaS will:

- merge the information contained in the insitu and extraction data base files created in the
steps [IDB](README_insitu.md) and [EDB](README_EDB.md) and 

- re-index this information according to matchup pairs (according to ```insitu_satellite_time_tolerance_seconds```).

- Optionally, time interpolation can be applied (only nearest neighbour interpolation currently supported)
   
- Optionally, statistics of the matchups will be stored in MDB, defined according to the chosen MDB statistics protocol.

- Optionally, standardised plots will be generated:
   
   - Scatter plots of all matched spectral bands and non-spectral products (e.g. total suspended matter)
   
   - Spectral plots of Rrs and all available insitu-satellite matched products
   
   - Spectral plots of performance metrics (e.g. MAD).

## MDB section in config file

If you wish to process MDB data with ThoMaS, your ```config_file.ini``` should contain an ```MDB``` section, although 
there are no mandatory inputs for this section.

### MDB section in config file: optional inputs

```
[MDB]
MDB_time-interpolation: insitu2satellite_NN
MDB_stats_plots: False
MDB_stats_MonteCarlo: 100
MDB_stats_protocol: EUMETSAT_standard_L2
MDB_plots_Rrs_range: 0, 0.001
```

... where

- ```MDB_time-interpolation``` indicates the time interpolation method.
    
    - Default is ```noInterp```, i.e. keep all matchup pairs as they are, i.e. complying with the requested time window.
    
    - Other options shall be of the form ```insitu2satellite_interpMethod``` or ```satellite2insitu_interpMethod```, 
    where
    
        - ```insitu2satellite``` means that the insitu acquisition times are interpolated to the satellite acquisition 
        times, and viceversa for ```satellite2insitu```.
        
        - ```interpMethod``` is the interpolation method (currently only ```NN``` - nearest neighbour or "closest" - supported).

    - In total, the possible inputs are ```noInterp```, ```insitu2satellite_NN```, and ```satellite2insitu_NN```.

- ```MDB_stats_plots``` = ```True``` means that stats will be stored in the generated MDB files and plots will be created.
    
    - Default is ```True```. If ```False```, the remaining options become dummy.

- ```MDB_stats_MonteCarlo``` = ```100``` means that performance metrics will be calculated based on 100 random resamplings
of the respective insitu and satellite data using the assigned uncertainties. Then mean and standard deviation of the yielded
distribution will be taken as value and uncertainty of the given performance metric. 

    - Default is ```1```, i.e. uncertainties are not propagated to the performance metrics.
    
- ```MDB_stats_protocol``` is the matchup statistics protocol, defining which statistics will be computed for each 
specified product, read [here](README_MDB.md/#mdb-statistics-protocols).

- ```MDB_plots_Rrs_range``` can be indicated if you wish to fix the range of Rrs, this could be any other product, such 
as tsm, the list of product names is [here](README_EDB.md/#definition-of-some-standard-products-present-in-an-edb-file).
 The input must be a pair of numbers in ascending order separated by COMMA+SPACE, as provided in the example, indicating
 the minimum and maximum of the plot range.

    - If not specified, the plot range will be determined as **[Xmin - 10%(Xmax-Xmin); Xmax + 10%(Xmax-Xmin)]**,
    where **Xmin** is the minimum of that product at that band for the combined insitu+satellite set. 

## Step MDB: merging several runs

- Please see optional parameters related to ThoMaS batch runs and merging MDB results of different sets in
[example 11](README_examples.md/#case-11-summary).

## Step MDB: expected inputs

To execute step ```MDB```, [step ```IDB```](README_IDB.md) and [step ```EDB```](README_EDB.md) should have been run first.
The following inputs are required:

- An "IDB" directory under ```path_output``` containing:
 
   - an IDB netCDF file named e.g. ```IDB_SetID.nc```, where ```SetID``` was indicated in your ```config_file.ini```.
   Find an example IDB file in the ```examples/example_files``` directory.

- an "EDB" directory, stored under ```path_output```, containing all the processed EDB files.


## Step MDB: expected outputs

- an "MDB" directory, stored under ```path_output```, containing 

    - all the processed MDB files. An MDB file is created per each EDB file contained in the EDB directory

    - all the MDB plots

You will find an example of MDB netCDF file in the ```examples/example_files``` folder.

## MDB file naming convention

The MDB file name is the same as the corresponding EDB file but with the prefix "MDB" instead of "EDB":

```MDB_(Satellite_Platform)_(Satellite_Sensor)_(Level)_(Processor)_(Collection)_(Resolution)_(ExtractionProtocol)_(WinSizexWinSize)_(SiteID).nc```

Read [here](README_EDB.md/#edb-file-naming-convention) for more detail.

## Global attributes in the MDB file

All the details of the merged IDB and EDB information and statistics is provided as global attributes in the MDB file.
    
e.g.

```ncdump -h MDB_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_3x3_MOBY.nc```

```
...
// global attributes:

:description = "Matchup Data Base (MDB) file from In situ Data Base (IDB) file IDB_OCIMP.nc and Extraction Data Base (EDB) file EDB_S3A_OLCI_L2_IPF-IOP_OL__L2M.003-IOP_FR_EUMETSAT_standard_L2_IOP_3x3_OCIMP.nc" ;
		:institution = "European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)" ;
		:contact = "Juan Ignacio Gossn, ops@eumetsat.int" ;
		:creation_time = "2023-08-16T13:21:32.667523" ;
		:insitu_investigators = "AstridBracher" ;
		:insitu_affiliations = "AlfredWegenerInstitute" ;
		:insitu_experiment = "PS113a" ;
		:insitu_cruise = "PS113a" ;
		:insitu_BRDF = "noBRDF" ;
		:satellite_products_spectral = "Rrs, aot, ang" ;
		:satellite_products_nonSpectral = "chl, tsm, par" ;
		:satellite_products_ancillary = "lat, lon, sza, oza, saa, oaa, wind, sea_level_pressure, atmospheric_temperature_profile, total_columnar_water_vapour, Oz, humidity, reference_pressure_level, detector_index, lambda0, FWHM, solar_flux, flags" ;
		:satellite_global_flags-exclude = "sza>70, oza>60, !(WATER|INLAND_WATER), CLOUD, CLOUD_AMBIGUOUS, CLOUD_MARGIN, INVALID, COSMETIC, SATURATED, SUSPECT, HISOLZEN, HIGHGLINT, SNOW_ICE" ;
		:satellite_Rrs_flags-exclude = "AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8" ;
		:satellite_chl_flags-exclude = "AC_FAIL, WHITECAPS, ADJAC, RWNEG_O2, RWNEG_O3, RWNEG_O4, RWNEG_O5, RWNEG_O6, RWNEG_O7, RWNEG_O8, OC4ME_FAIL" ;
		:satellite_tsm_flags-exclude = "OCNN_FAIL" ;
		:satellite_par_flags-exclude = "PAR_FAIL" ;
		:satellite_global_outliers = "above_mean_1.5_std, below_mean_1.5_std" ;
		:satellite_global_stats = "mean, median, std, cv, N_flagged, N_outliers" ;
		:satellite_global_stats_central = "median" ;
		:satellite_global_stats_dispersion = "std" ;
		:satellite_global_stats_percentual-dispersion = "cv" ;
		:satellite_macropixel-screening = "Rrs:flag_free_fraction<0.5, Rrs:cv{560.0}>20" ;
		:satellite_Rrs_central = "median" ;
		:satellite_Rrs_dispersion = "std" ;
		:satellite_Rrs_percentual-dispersion = "cv" ;
		:satellite_aot_central = "median" ;
		:satellite_aot_dispersion = "std" ;
		:satellite_aot_percentual-dispersion = "cv" ;
		:satellite_ang_central = "median" ;
		:satellite_ang_dispersion = "std" ;
		:satellite_ang_percentual-dispersion = "cv" ;
		:satellite_chl_central = "median" ;
		:satellite_chl_dispersion = "std" ;
		:satellite_chl_percentual-dispersion = "cv" ;
		:satellite_tsm_central = "median" ;
		:satellite_tsm_dispersion = "std" ;
		:satellite_tsm_percentual-dispersion = "cv" ;
		:satellite_par_central = "median" ;
		:satellite_par_dispersion = "std" ;
		:satellite_par_percentual-dispersion = "cv" ;
		:satellite_SetID = "OCIMP" ;
		:satellite_Platform = "S3A" ;
		:satellite_Sensor = "OLCI" ;
		:satellite_Level = "L2" ;
		:satellite_Processor = "IPF" ;
		:satellite_Collection = "OL__L2M.003" ;
		:satellite_Resolution = "FR" ;
		:satellite_path_to_latLonTimeRanges = "/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/OC_IMP/PS113a/latLonTimeRanges_OCIMP.csv" ;
		:satellite_path_to_SatData = "local:/tcenas/s3optcal/workdata/ocean_colour/oc-imp/iop_astrid/LSD" ;
		:satellite_BRDF = "M02" ;
		:satellite_stats_stages = "final" ;
		:satellite_winSize = 3LL ;
		:insitu_satellite_time_tolerance_seconds = "43200" ;
		:MDB_time_interpolation = "insitu2satellite_NN" ;
		:MDB_stats_plots = "True" ;

```


## MDB statistics protocols

These protocols will indicate for the products contained in MDB, which are the relevant statistics to store in MDB.
The valid protocls are under ```ThoMaS/MDB_stats_protocols```.
An example protocol is the  ```EUMETSAT_standard_L2```, which follows 
[EUMETSAT matchup protocol](https://www.eumetsat.int/media/44087), section 5:

```
[MDB_stats_singleBand]
Rrs_singleBand: N, slope, intercept, R2, MdD, MdAD, MdPD, MdAPD, MdSA, SSPB
aot_singleBand: N, slope, intercept, R2, LogMdD, LogMdAD, MdSA, SSPB, MdPD, MdAPD
ang_singleBand: N, slope, intercept, R2, LogMdD, LogMdAD, MdSA, SSPB, MdPD, MdAPD
chl_singleBand: N, slope, intercept, R2, LogMdD, LogMdAD, MdSA, SSPB, MdPD, MdAPD
tsm_singleBand: N, slope, intercept, R2, LogMdD, LogMdAD, MdSA, SSPB, MdPD, MdAPD
par_singleBand: N, slope, intercept, R2, LogMdD, LogMdAD, MdSA, SSPB, MdPD, MdAPD

[MDB_stats_spectral]
Rrs_spectral: N, Nbands, SAM, chi2
Rrs_bandChi2: 560.0
aot_spectral: N, Nbands, SAM, chi2
aot_bandChi2: 560.0
ang_spectral: N, Nbands, SAM, chi2
ang_bandChi2: 560.0
```

You can create your own MDB statistics protocol following this same format.

Some definitions:

| Name          | Description                                           |
|---------------|-------------------------------------------------------|
 | N             | Number of valid insitu/satellite pairs                |
 | Nbands        | Number of insitu-satellite matched bands              |
 | slope         | Slope of linear regression (Scipy Least-Squares)      |
 | intercept     | Intercept of linear regression (Scipy Least-Squares)  |
 | R2            | R2 of linear regression (Scipy Least-Squares)         |
 | slope_TS      | Slope of linear regression (Theil-Sen)                |
 | intercept_TS  | Intercept of linear regression (Theil-Sen)            |
 | MdD           | Median Deviation                                      |
 | MdAD          | Median Absolute Deviation                             |
 | MdPD          | Median Percentual Deviation                           |
 | MdAPD         | Median Absolute Percentual Deviation                  |
 | MdSA          | Median Symmetric Accuracy                             |
 | SSPB          | Symmetric Signed Percentage Bias                      |
 | LogMdD        | Log Median Deviation                                  |
 | LogMdAD       | Log Median Deviation                                  |
 | MCFk1         | Metrologically-Compatible fraction (k=1)              |
 | MCFk2         | Metrologically-Compatible fraction (k=2)              |
 | MCFk3         | Metrologically-Compatible fraction (k=3)              |
 | MD            | Mean Deviation                                        |
 | MAD           | Mean Absolute Deviation                               |
 | MPD           | Mean Percentual Deviation                             |
 | MAPD          | Mean Absolute Percentual Deviation                    |
 | LogMD         | Log Mean Deviation                                    |
 | LogMAD        | Log Mean Deviation                                    |
 | SAM           | Spectral Angle Mapper                                 |
 | chi2          | Chi-squared                                           |
 | bandChi2      | Band where chi-squared is normalised                  |

See [EUMETSAT matchup protocol](https://www.eumetsat.int/media/44087), section 5, for more information.

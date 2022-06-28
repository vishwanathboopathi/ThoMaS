# Extraction Data Base workflow (EDB)

Purpose: Designed to download satellite OC products (only standard S3x/OLCI), extract "minifiles" (defined below) at the desired locations and time periods and calculate statistics under various extraction protocols, with S3x/OLCI (IPF), Aqua/MODIS (SeaDAS-l2gen), and Suomi-NPP/VIIRS (SeaDAS-l2gen).

All the statistical information (pixel-by-pixel flagging, outlier removal, central and dispersion values before/after outlier/mask removal, etc., details of the extraction protocol) is stored for all the extractions in one single netCDF file per extraction set (as defined in the sets_info.csv file, see below).

## Run the code

1. You need a Linux environment (not tested on Mac or Windows, though it should be easily adaptable)

2. You need the following modules installed in your Python/conda environment: 

	a. os [should be installed by default]

	b. sys [should be installed by default]

	c. glob [should be installed by default]

	d. datetime [should be installed by default]

	e. math [should be installed by default]

	f. argparse [should be installed by default]

	g. confiparser [should be installed by default]

	h. shutil [should be installed by default]

	i. pathlib [should be installed by default]

	j. zipfile [should be installed by default]

	k. numpy

	l. scipy

	m. netCDF4

	n. pandas

	o. xarray

	p. eumdac [EUMETSAT Data Store repository, available online]

3. Clone the repo to a local directory.

4. Set the paths in sets_info.csv (e.g. in /EDB/examples):

	a. PDUs: where the original L2 files are located for each set (they should be placed in principle in different locations for each set you are interested in running). 			
		
	i. Alternative: the option "eumdac:/path/to/PDU/directory" will perform a search accodring to the queried lat,lon and time ranges (see d.) in EUMETSAT's Data Store using eumdac functionality.

	ii. Alternative (only valid at EUMETSAT Offline Infrastructure): the option "query_local_DB" will perform a search accodring to the queried lat,lon and time ranges (see d.)
	
	b. Minifiles: where you wish to place the minifiles (these are intermediate products, they can be located in a unique directory or in separate directories according to the different sites).
	
	c. EDBs: where you wish to place the EDB netcdf files  the final output of the code, where all the statistics are computed. Same as b.
    
	d. time_ranges: /full/path/to/time_ranges.csv, a file containing the time ranges you are interested in (only works if option "query_local_DB" is put instead of a.)
    
5. Set the paths in the config_extractions.ini (path to the local repo, path to the sets_info.csv, path to BRDF ADF for OLCI e.g. in /EDB/examples).
**NB**: If you wish, the minifiles window size can be set as small as the window size used to compute the statistics (typically 5).

6. To execute the code:

```bash
cd /path/to/EDB/local/repo
conda activate your_environment (or similar)
python main.py -cf /path/to/config_file.ini
```

## Workflow steps

The EDB workflow is divided into four main steps:

1. latLonTime ---> PDUs
2. PDUs ---> minifiles 
3. minifiles ---> EDBs
4. EDBs ---> plots (still not fully operational)

**PDU**: Product Dissemination Unit: Standard Level 1 or Level 2 product.
Obtained from a specific remote sensor (e.g. OLCI) with a specific processor (e.g. IPF)

Depending on the processor used and the platform/sensor system, PDUs are structured differently.

e.g. Standard OLCI products (processed with EUMETSAT's IPF) are distributed in directories with many netCDF4 files inside, while standard Aqua/MODIS products processed with l2gen/SeaDAS are distributed in single netCDF4 files. Many other format differences exist between these two examples.

## Step 1: Generate PDUlist from queried lat, lon and time ranges (or, directly from the PDUs that are stored under a given directory, under path_to_PDUs in )
Selects PDUs that overpass the queried "lat", "lon" and whose acquisition times fall within what is specified in time_ranges.csv.
This PDUlist will be build up according to what is given in the field path_to_PDUs in setsCSV (see below):

1. A path pointing at a directory where the PDUs to be used are contained, this list will point to the PDUs under that path

2. If inserting eumdac:/path/to/PDUdirectory, the code will search for the requested PDUs in EUMETSAT's Data Store using eumdac. The retrieved PDUs will be saved at /path/to/PDUdirectory.

To do this, you must have an EO Portal user, and find out your API keys (consumer_key,consumer_secret). These are the fix for each user. 

You can get them by login at https://data.eumetsat.int/, under user icon --> API key

These credentials must then be stored in a single-line ASCII file containing your EDL's consumer_key and consumer_secret
e.g. of file: ~/.eumdac/credentials:
		sar6lgwqpcF_ArsoFc_LQan0QxEa,D1g1Lx9aIqKv7HtZzyjeoeWW7s4x [fake credentials]

The link between your requested set and the corresponding EUMETSAT Data Store Collection ID can be found at /path/to/EDBcode/collections_EDL.csv

3. (Only for internal use at EUMETSAT) Alternatively, if 'query_local_DB' is introduced, a search on the local database (organised into trees of the form /yyyy/mm/dd) will occur to match the queried lat/lon and time range (see below).

The file containing the necessary paths according to the set of PDUs queried in each row of setsCSV is: ./latlontime_config.csv

This file contains the paths both to the corresponding DBs of PDUs and to the "vertices" of these PDUs (over which the geographical query is performed, using a linear algebra procedure)

### Determination of the time range(s)

This time range can be determined by the additional fields "time_start" and "time_stop", where time ranges in UTC must be indicated using the format yyyy-mm-dd hh:mm:ss

Alternatively, if you wish to choose a set of time ranges per set instead of one, these fields can be replaced by the field path_to_timeRanges in the setsCSV file.
In this field, the /path/to/timeRanges.csv must be specified.

The "timeRanges.csv" file must contain a set of time ranges, following the format:
time_start,time_stop
yyyy1-mm1-dd1 hh1:mm1:ss1,yyyy2-mm2-dd2 hh2:mm2:ss2
yyyy3-mm3-dd3 hh3:mm3:ss3,yyyy4-mm4-dd4 hh4:mm4:ss4
...,...

(see ./examples directory)

This step can be executed with your python interpreter as follows:

```bash
python ./latLonTime2PDU.py -cf /full/path/to/config_file.ini
```

## Step 2: Generate minifile from PDU

Minifiles are netCDF files where a subset of selected relevant information from a PDU in a location (station) of interest is gathered and stored in a universal standard format.
These netCDFs are sliced according to a window of size (typically 25x25 px^2, or 5x5 px^2),
whose centroid is determined according to the pixel of minimum orthodromic distance to the pair
(latStation,lonStation) associated to a station.

In minifiles obtained from IPF OLCI products, the geometric variables such as solar and viewing angles are
bi-linearly interpolated from the tie-point grid into the regular grid of the product.
(i.e. the same lat-lon grid as water reflectances and other geophysical products).

For IPF OLCI level 2 products, a set of BRDF normalisation factors are obtained over each pixel
from the selected window, and assigned to specific bands.

These BRDF factors are currently (28.06.2022) obtained from the R, f, Q tables obtained from OLCI's OCP_AX file,
following _Morel, Antoine and Gentili 2002_ approach.
These LUTs are indexed by:
1. geometry (solar/viewing angles),
2. wavelength,
3. wind speed,
4. aerosol optical thickness, and
5. chlorohyll concentration.

The current ADF file used is under the examples directory (in this repo directory)

This step can be executed with your python interpreter as follows:

```bash
python ./PDU2minifile.py -cf /full/path/to/config_file.ini
```

An example of the config file appears under the examples folder

Config file must contain:

```bash
[global]
path_CODE_HOME: path to EDB workflow code (this repository)

[sets]
setsCSV: /full/path/to/CSVfile containing all the required filed for each of the set entries.

[minifiles]
path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
miniFile_winSize: odd integer specifying the miniFile_winSize.
```

NB: could contain other additional fields, but not mandatory at this stage

## Step 3: Generate EDB file(s) from minifile sets

Generates **EDB** (Extraction Data Base) files.
These are netCDF files containing the statistics obtained from the extractions of a set of minifiles (specified in 'setsCSV' in config file). An EDB file is obtained per:
1. Each extraction set (each entry in the setsCSV file specified in the config file)
2. Each extraction protocol (of the corresponding product level, either L1 or L2), specified in config file
3. Each window size specified in config file (not minifile window size!).

All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.

An example:

```bash
Global attributes

Eprotocol: SVC_VIS_PP
winSize: 3
products_level: L2
products_spectral: rhow, aot
products_nonSpectral: chl
products_ancillary: lat, lon, sza, oza, flags
rhow_bands: 400, 412, 443, 490, 510, 560, 620, 665, 674, 681, 709, 754, 779, 865, 885, 1016
aot_bands: 865
global_flags-exclude: nonOp_sza_>_70, nonOp_oza_>_56, CLOUD, CLOUD_AMBIGUOUS, CLOUD_MARGIN, INVALID, COSMETIC, SATURATED, SUSPECT, HISOLZEN, MEGLINT, HIGHGLINT, SNOW_ICE, WHITECAPS, ANNOT_ABSO_D, ANNOT_MIXR1, ANNOT_TAU06
chl_flags-exclude: OC4ME_FAIL
global_outliers: above_mean_1.5_std, below_mean_1.5_std
global_stats: mean, median, std, iqr, cv, qcd, N, N_flagged, N_outliers
global_stats_central: median
global_stats_dispersion: std
global_stats_percentual-dispersion: cv
macropixel-screening: rhow:flag-free-fraction:<_1, rhow:cv:412:>_15, rhow:cv:443:>_15, rhow:cv:490:>_15, rhow:cv:510:>_15, rhow:cv:560:>_15, chl:median:>_0.2, aot:median:865:>_0.15
rhow_central: median
rhow_dispersion: std
rhow_percentual-dispersion: cv
aot_central: median
aot_dispersion: std
aot_percentual-dispersion: cv
chl_central: median
chl_dispersion: std
chl_percentual-dispersion: cv

Dimensions

dimensions(sizes): extractions(116), ancillary_set(7), rows(3), columns(3), rhow_bands(16), stats_stages(3), aot_bands(1)

Variables

variables(dimensions): <class 'str'> extractions(extractions), <class 'str'> ancillary_set(ancillary_set), float64 ancillary_info(extractions, ancillary_set), <class 'str'> acquisition_time(extractions), uint32 flags_macropixel(extractions), int64 rows(rows), int64 columns(columns), <class 'str'> rhow_bands(rhow_bands), float64 rhow(extractions, rows, columns, rhow_bands), <class 'str'> stats_stages(stats_stages), float64 rhow_mean(extractions, stats_stages, rhow_bands), float64 rhow_median(extractions, stats_stages, rhow_bands), float64 rhow_std(extractions, stats_stages, rhow_bands), float64 rhow_iqr(extractions, stats_stages, rhow_bands), float64 rhow_cv(extractions, stats_stages, rhow_bands), float64 rhow_qcd(extractions, stats_stages, rhow_bands), float64 rhow_N(extractions, stats_stages, rhow_bands), float64 rhow_N_flagged(extractions, stats_stages, rhow_bands), uint32 rhow_N_outliers(extractions, stats_stages, rhow_bands), uint32 rhow_flags(extractions, rows, columns), uint32 rhow_outliers(extractions, rows, columns, rhow_bands), <class 'str'> aot_bands(aot_bands), float64 aot(extractions, rows, columns, aot_bands), float64 aot_mean(extractions, stats_stages, aot_bands), float64 aot_median(extractions, stats_stages, aot_bands), float64 aot_std(extractions, stats_stages, aot_bands), float64 aot_iqr(extractions, stats_stages, aot_bands), float64 aot_cv(extractions, stats_stages, aot_bands), float64 aot_qcd(extractions, stats_stages, aot_bands), float64 aot_N(extractions, stats_stages, aot_bands), float64 aot_N_flagged(extractions, stats_stages, aot_bands), uint32 aot_N_outliers(extractions, stats_stages, aot_bands), uint32 aot_flags(extractions, rows, columns), uint32 aot_outliers(extractions, rows, columns, aot_bands), float64 chl(extractions, rows, columns), float64 chl_mean(extractions, stats_stages), float64 chl_median(extractions, stats_stages), float64 chl_std(extractions, stats_stages), float64 chl_iqr(extractions, stats_stages), float64 chl_cv(extractions, stats_stages), float64 chl_qcd(extractions, stats_stages), float64 chl_N(extractions, stats_stages), float64 chl_N_flagged(extractions, stats_stages), uint32 chl_N_outliers(extractions, stats_stages), uint32 chl_flags(extractions, rows, columns), uint32 chl_outliers(extractions, rows, columns), float64 lat(extractions, rows, columns), float64 lon(extractions, rows, columns), float64 sza(extractions, rows, columns), float64 oza(extractions, rows, columns), uint32 flags(extractions, rows, columns)
```

### EDB file naming convention:

EDB_(Satellite)Platform_(Satellite)Sensor_Level_Processor_ProcessorVersion_Collection_Resolution_ExtractionProtocol_WinSizexWinSize_SiteID.nc

e.g.
EDB_S3A_OLCI_L2_IPF_07.01_OL_L2M.003.01_RR_SVC_VIS_PP_3x3_Perth.nc

This step can be executed with your python interpreter as follows:

```bash
python ./minifile2EDB.py -cf /full/path/to/config_file.ini
```

An example of the config file appears under the ./examples folder

Config file must contain, in addition to fields mentioned in 1:

```bash
[EDB]
Eprotocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
Eprotocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
winSizes:      a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)
```

NB: could contain other additional fields, but not mandatory at this stage.

## Step 4: Plots

This step will create several plots based on the created EDBs (not fully developed, several hard-coded parameters)
Plots and CSV files will be stored under the same directory as the EDBs.

This step can be executed with your python interpreter as follows:

```bash
python ./EDB2plots.py -cf /full/path/to/config_file.ini
```

## Multi step script:

Can be executed with your python interpreter as follows:

```bash
python ./main.py -cf /full/path/to/config_file.ini
```

An example of the config file appears under the examples folder

Config file must contain, in addition to fields mentioned in 1, 2, 3 and 4:

```bash
[workflow]
workflow: a list of ', ' (COMMA+SPACE) separated steps of the EDB worflow
```

## Workflow: some examples:

1. Only step 1 will be executed

```bash
[workflow]
workflow: PDUlist
```

2. Only step 2 will be executed, assumes PDU list was already created

```bash
[workflow]
workflow: minifiles (only step 2 will be executed, assumes PDU list was already created)
```

3. Only step 3 will be executed, assumes minifiles were already created

```bash
[workflow]
workflow: EDB (only step 3 will be executed, assumes minifiles were already created)
```

4. Only step 4 will be executed, assumes EDBs were already created

```bash
[workflow]
workflow: plots (only step 4 will be executed, assumes EDBs were already created)
```

5. Only steps 1 and 2 will be executed

```bash
[workflow]
workflow: PDUlist, minifiles (only steps 1 and 2 will be executed)
```

6. All steps 1-4 will be executed

```bash
[workflow]
workflow: PDUlist, minifiles, EDB, plots (all steps 1-4 will be executed)
```
...

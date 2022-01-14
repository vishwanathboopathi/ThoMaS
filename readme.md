EDB

Extraction Data Base workflow

Designed to calculate statistics to compare performance of various potential SVC location sites under various extraction protocols, with S3x/OLCI (IPF), Aqua/MODIS (SeaDAS-l2gen), and Suomi-NPP/VIIRS (SeaDAS-l2gen).

################################ RUN THE CODE #################################################

1) You need a Linux environment likely (it should work for Mac or Windows, but I haven’t checked)
2) You need the following modules installed in your Python/conda environment: 
	a. os [should be installed by default]
	b. sys [should be installed by default]
	c. glob [should be installed by default]
	d. datetime [should be installed by default]
	e. math [should be installed by default]
	f. argparse [should be installed by default]
	g. confiparser [should be installed by default]
	h. numpy
	i. scipy
	j. netCDF4
	k. pandas
	l. xarray
3) Clone the repo to a local directory.
4) Set the paths in sets_info.csv (e.g. in /EDB/examples):
	a. PDUs: where the original L2 files are located for each set (they should be placed in principle in different locations for each set you are interested in running).
	b. Minifiles: where you wish to place the minifiles (these are intermediate products, they can be located in a unique directory or in separate directories according to the different sites).
	c. EDBs: where you wish to place the EDB netcdf files  the final output of the code, where all the statistics are computed. Same as b.
5) Set the paths in the config_extractions.ini (path to the local repo, path to the sets_info.csv, path to BRDF ADF for OLCI e.g. in /EDB/examples).
	NB: If you wish, the minifiles window size can be set to 5 pixels, this should make it run faster, but not smaller than that.
6) To execute the code:
	cd /path/to/EDB/local/repo
	conda activate your_environment (or similar)
	python main.py -cf /path/to/config_file.ini

################################################################################################

The EDB workflow is divided into two main steps:

     (1)            (2)
PDUs ---> minifiles ---> EDBs

PDU: Product Dissemination Unit: Standard Level 1 or Level 2 product.
     Obtained from a specific remote sensor (e.g. OLCI)
     with a specific processor (e.g. IPF)

Depending on the processor used and the platform/sensor system, PDUs are structured differently.

e.g. Standard OLCI products (processed with EUMETSAT's IPF) are distributed in directories with many netCDF4 files inside, while standard Aqua/MODIS products processed with l2gen/SeaDAS are distributed in single netCDF4 files. Many other format differences exist between these two examples.

######################################## STEP 1 ########################################
Step 1: Generate minifile from PDU (Product )

Minifiles are netCDF files where a subset of selected relevant information from a PDU in a location (station) of interest is gathered and stored in a universal standard format.
These netCDFs are sliced according to a window of size (typically 25x25 px^2, or 5x5 px^2),
whose centroid is determined according to the pixel of minimum orthodromic distance to the pair
(latStation,lonStation) associated to a station.

In minifiles obtained from IPF OLCI products, the geometric variables such as solar and viewing angles are
bi-linearly interpolated from the tie-point grid into the regular grid of the product.
(i.e. the same lat-lon grid as water reflectances and other geophysical products).

For IPF OLCI level 2 products, a set of BRDF normalisation factors are obtained over each pixel
from the selected window, and assigned to specific bands.

These BRDF factors are currently (05.01.2022) obtained from the R, f, Q tables obtained from OLCI's OCP_AX file,
following Morel, Antoine and Gentili 2002 approach.
These LUTs are indexed by:
    geometry (solar/viewing angles),
    wavelength,
    wind speed,
    aerosol optical thickness, and
    chlorohyll concentration.

The current ADF file used is under the examples directory (in this repo directory)

This step can be executed with your python interpreter as follows:

python ./PDU2minifile.py -cf /full/path/to/config_file.ini

An example of the config file appears under the examples folder

Config file must contain

################################## CONFIG FILE #########################################

[global]
path_CODE_HOME: path to EDB workflow code (this repository)

[sets]
setsCSV: /full/path/to/CSVfile containing all the required filed for each of the set entries.

[minifiles]
path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
miniFile_winSize: odd integer specifying the miniFile_winSize.


###################################### END #############################################

NB: could contain other additional fields, but not mandatory at this stage

######################################## STEP 2 ########################################
Step 2: Generate EDB file(s) from minifile sets

Generates EDB (Extraction Data Base) files.
    These are netCDF files containing the statistics obtained from the extractions of a set of minifiles
    (specified in 'setsCSV' in config file). An EDB file is obtained per:
        i)   Each extraction set (each entry in the setsCSV file specified in the config file)
        ii)  Each extraction protocol (of the corresponding product level, either L1 or L2), specified in config file
        iii) Each window size specified in config file (not minifile window size!).

All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.

An example:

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

EDB file naming convention:

EDB_(Satellite)Platform_(Satellite)Sensor_Level_Processor_ProcessorVersion_Collection_Resolution_ExtractionProtocol_WinSizexWinSize_SiteID.nc

e.g.
EDB_S3A_OLCI_L2_IPF_07.01_OL_L2M.003.01_RR_SVC_VIS_PP_3x3_Perth.nc

This step can be executed with your python interpreter as follows:

python ./PDU2minifile.py -cf /full/path/to/config_file.ini

An example of the config file appears under the examples folder

Config file must contain, in addition to fields mentioned in 1:

################################## CONFIG FILE #########################################

[EDB]
Eprotocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
Eprotocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
winSizes:      a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)

###################################### END #############################################

NB: could contain other additional fields, but not mandatory at this stage.

######################################## RUN FROM MAIN ########################################
Steps 1 and 2 combined:

Can be executed with your python interpreter as follows:

python ./main.py -cf /full/path/to/config_file.ini

An example of the config file appears under the examples folder

Config file must contain, in addition to fields mentioned in 1 and 2:

[workflow]
workflow: a list of ', ' (COMMA+SPACE) separated steps of the EDB worflow
    workflow can either of the 3 following:
        1) workflow: minfiles (only step 1 will be executed)
        2) workflow: EDB (only step 2 will be executed)
        3) workflow: minfiles, EDB (both 1 and 2 will be executed)

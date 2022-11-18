# **T**h**oMaS** - a **To**ol to generate **Ma**tchups of OC products with **S**entinel-3/OLCI

These scripts are developed to

 i. Access EUMETSAT S3 OC products from EUMETSAT's Data Store (via eumdac) and perform extractions at queried lat/lon/times, and

ii. Create matchups of bio-geophysical insitu data (in SeaBASS/OCDB-like format, see ```examples``` directory) 
with satellite S3 OC products.

From the inputted insitu time stamps and geographic location, the tool will 

i. ingest the necessary ancillary information (from ECMWF reanalysis datasets),

ii. download the matching satellite products (from EUMETSAT's Data Store) -  these can alternatively be stored in your 
local system.

iii. extract "minifiles" from the satellite products at the desired locations and time periods, and calculate the 
statistics of the insitu-satellite comparison under various extraction protocols. This tool can currently provide 
satellite extractions and insitu-satellite matchups for S3/OLCI, MODIS and VIIRS standard products. Downloading capabilities are only available for S3/OLCI. For MODIS and VIIRS, the user should have an image
repository in their local system.

This tool can also be executed in the absence of in situ data in case the user is interested in studying satellite-borne
time series at desired lat/lon points, see step EDB.

**Author**: Juan Ignacio Gossn (EUMETSAT)

**Contact**: JuanIgnacio.Gossn@eumetsat.int

## Related online sources:

**EUMETSAT Ocean Colour Services**: https://www.eumetsat.int/ocean-colour-services 

**Sentinel-3 OLCI Collection-3 Report**: https://www.eumetsat.int/media/47794 

**Sentinel-3 OLCI reprocessed datasets**: https://www.eumetsat.int/new-release-olci-l2-reprocessed-datasets

**Data Store Knowledge Base**: https://eumetsatspace.atlassian.net/wiki/spaces/DSDS/overview

**Learn OLCI Module**: https://gitlab.eumetsat.int/eumetlab/oceans/ocean-training/sensors/learn-olci

**EUMDAC**: https://eumetsatspace.atlassian.net/wiki/spaces/EUMDAC/overview

**Ocean Colour Data Base**: https://www.ocdb.eumetsat.int

**SeaBASS**: https://seabass.gsfc.nasa.gov/

**AERONET-OC**: https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html

**Recommendations for Sentinel-3 OLCI Ocean Colour Product Validations in comparison with in situ measurements -
 Matchup Protocols**: https://www.eumetsat.int/media/44087

## Description of the steps:

The following steps can be executed sequentially or independently if the result of previous step exists.

0. Step **insitu**: Read the - SeaBASS/OCDB-compatible - inputted insitu data, ingest the co-located ancillary information
from ECMWF reanalysis data sets, and do the pertinent processes to the data (BRDF, band-shifting, convolution, format 
adaptation) to make it directly comparable with satellite products. This step will:

    a. read the SeaBASS/OCDB submission (See OCDB and SeaBASS webpages to check formats or the examples directory),

    b. standardise the fields to a common format to establish comparison with satellite data,

    c. ingest ancillary information of meteorological and atmospheric composition variables from ECMWF re-analysis 
    datasets, associated to the time-space coordinates of the in situ measurements,

    d. in case the spectral measurements are hyperspectral, convolve them to the queried satellite bands 
    (according to sensor - e.g. OLCI - and platform - e.g. Sentinel 3A),
    
    e. in case the spectral measurements are multispectral, shift bands to match satellite bands, following a 
    user-specified method (currently, only Melin & Sclep 2015 supported),
    
    f. provide BRDF correction factors following the user-requested  (currently under development)

    g. store all the insitu-related information into a standardised netCDF file, the "IDB" (In situ Data Base).

	h. You will find an example of minifile netCDF file in the ```examples``` folder.

NB: The remote-sensing reflectance (Rrs) is the spectral magnitude used for the comparison with satellite. If other 
matching products exist (e.g. Chlorophyll-a, Total Suspended Matter), they will also be compared.

1. Step **SatData**: Create lists of the available satellite products that match the time-space coordinates of the in situ data.
These lists can be created from a local repository of images or in the case of S3/OLCI L1 and L2 OC standard products,
the lists are obtained from querying/downloading products from EUMESTAT's Data Store. The lists are created based on:
	
	a. a requested location (currently a single lat-lon pair),

	b. a requested time period (defined by a time start and time stop or series of time starts and stops),

	c. a requested resolution (```FR``` or ```RR```),

	d. a requested level (```L1``` or ```L2```),

	e. a requested collection. Currently, for S3/OLCI L1: ```OL__L1_.002```, for L2: ```OL__L2M.003```.

2. Step **minifiles**: Extract minifiles (defined below) from the retrieved/downloaded files in step SatData

	a. centred at the location of interest,

	b. following the same resolution, level and collection of the associated SatData file,

	c. with a given user-defined window size in pixels (must be an odd number: 3px, 5px...).
	
	c. BRDF normalisation factors are applied if the SatData are not corrected for BRDF effects (under development, 
	currently only Morel, Antoine and Gentili 2002 supported)
	
	d. You will find an example of minifile netCDF file in the ```examples``` folder.


3. Step **EDB**: Calculate statistics inside the window for a predefined set of satellite data

    a. from the minifiles produced in step **minifiles**,
    
    b. with varying window sizes (odd numbers, smaller or equal to minifile window size),
    	
	d. following an extraction protocol to obtain the window statistics (e.g. EUMETSAT standard protocol for L2, see
	 directory ```protocols```).

	e. These statistics will be stored in a netCDF file (EDB) with all the details of the statistics and the extraction 
	protocol.
	
	f. You will find an example of EDB netCDF file in the ```examples``` folder.

4. Step **MDB**: Ingest both insitu (IDB) and satellite (EDB) data into a common file, re-index by match-up occurrence,
and calculate the statistics and plots of the comparison. 

    a. For each EDB (i.e. for each queried satellite sensor, platform, resolution, level, extraction protocol, and 
    extraction window size), a new MDB (Match-up Data Base) file will be created by matching to the corresponding IDB
    (insitu) file.
    
    b. Associated to this MDB file, comparison statistics will be calculated, both in 
        
        i. a band-by-band basis e.g. Mean Absolute Percentual Difference (MAPD) for Remote-sensing reflectance at 400 nm (Rrs_412.5),
        and also non-spectral products, e.g. MAPD of Total Suspended Matter Concentration (tsm).
        
        ii. a spectral basis e.g. Spectral Angle Mapper (SAM) for Remote-sensing reflectance.

	c. You will find an example of MDB netCDF file in the ```examples``` folder.

    NB: The statistics correspond to the selected matchup protocol. See, e.g. https://www.eumetsat.int/media/44087

## Some definitions:

**SatData**: We will use "SatData" to refer to an image file/directory. In the case of standard L1/L2 OLCI products, it 
is composed of a directory containing several netCDF files, each containing one/several products + a manifest.xml file 
(see OLCI User Manual at https://earth.esa.int/eogateway/documents/20142/1564943/Sentinel-3-OLCI-Marine-User-Handbook.pdf).

**IDB netCDF file**: All the information related to the inputted insitu data (+ ancillary information from ECMWF
reanalysis datasets at the insitu geographic location and time stamp, see below).

**Minifile**: A single netCDF file containing all the relevant L1/L2 products from a single SatData, but only at the
required location (and with a predefined window size, see below).

**EDB netCDF file**: All the statistical information (pixel-by-pixel flagging, outlier removal, central and dispersion
values before/after outlier/mask removal, etc., details of the extraction protocol) is stored for all the extractions in
one single netCDF file per extraction set (as defined in the ```satellite_datasets.csv``` file, see below).

**MDB netCDF file**: All the information from IDB and EDB combined and re-indexed according to matchup pairs + matchup
statistics (see below).

## Run the code

1. You need a Linux environment (not tested on Mac or Windows, though it should be easily adaptable), and have conda and
git installed in it.

2. Clone the repo to a local directory. Open a terminal and...
	
	a. Set a working directory for the repo.
	
	```bash
	mkdir ThoMaS
	cd ThoMaS
	```

	b. Clone the repo
	```bash
	git clone https://github.com/juanchossn/ThoMaS.git .
	```
   
	NB: ``` .``` in the above command will avoid an unnecessary extra nesting of the ThoMaS code directory.

3. You can create the needed conda environment by using the environment.yml file given in the repository:
	
	```bash
	conda env create -f environment.yml -n thomas
	```

4. Once this is created, simply activate this environment:

	```bash
	conda activate thomas
	```

5. Obtain EUMETSAT's consumer key and secret, only if downloading products from EUMETSAT's Data Store, 
https://data.eumetsat.int/. To do this, you must have an EO Portal user, and find out your API keys 
(consumer_key,consumer_secret). These are fix for each user.
    
    a. Go to https://data.eumetsat.int/. If you can login, then you already have a EO Portal user :).
    
    b. In case you can't, create an EO Portal account by clicking at "NEW USER - CREATE NEW ACCOUNT"
    
    c. Once you created an account, go back to https://data.eumetsat.int/ and login. You will find you credentials by 
    clicking at the user icon --> API key
    
    d. Copy your EUMETSAT Data Store's consumer secret and key and store them in a plain text file using the format 
    consumer_key,consumer_secret under ```~/.eumdac/credentials``` (```~``` stands for your home directory, to know
     which is your home directory, type ```cd``` in your terminal)
    
    e.g. of file: ```~/.eumdac/credentials```:
    
    ```sar6lgwqpcF_ArsoFc_LQan0QxEa,D1g1Lx9aIqKv7HtZzyjeoeWW7s4x``` [fake credentials for the purpose of this example]

6. Obtain ECMWF url and keys, both for "ads" and "cds" datasets, only if processing in situ data:
    
    a. Obtain your cds url and key at: https://cds.climate.copernicus.eu/api-how-to. [Register and log in first]

    b. Obtain your ads url and key at: https://ads.atmosphere.copernicus.eu/api-how-to. [Register and log in first]

    c. Store this information in a file your HOME directory: ```~/.ecmwf_api_config``` (```~``` stands for your home 
    directory, type ```cd``` in your terminal to go to your HOME directory), with the following structure:
    
    ```
    [cds]
    cds_url: CDS_UR
    cds_key: YOUR_CDS_KEY

    [ads]
    ads_url: ADS_URL
    ads_key: YOUR_ADS_KEY
    ```

7. Define the configuration of your run in a configuration file and save it somewhere in your local system.
(see ```config_file.ini``` under directory ```examples```). The file structure must be as follows

```bash
[global]
path_CODE_HOME: /full/path/to/EDB workflow code [the directory where this repository is contained, e.g. where main.py is contained]
path_output: /full/path/to/output_dir
SetID: Your_set_name

[insitu] [only needed if intending to start from an inputted dataset of insitu measurements]
insitu_input: /full/path/to/yourSubmission.txt
insitu_convert_OCDB: AERONET-OC
insitu_satelliteTimeToleranceSeconds: 3600
insitu_BandShifting: MelinSclep2015
insitu_BRDF: M02

[satellite] [only needed if executing the satellite option in the workflow]
satellite_source: EUMETSATdataStore
satellite_collections: OL__L2M.003
satellite_platforms: S3A, S3B
satellite_resolutions: FR
satellite_path-to-SatData: /full/path/to/SatData_directory
satellite_BRDF: M02

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB [a list of ', ' (COMMA+SPACE) separated strings indicating which steps you intend to perform, see section "Workflow Steps"]

[minifiles] [only needed if intending to produce minifiles]
path_BRDF_ADF: /full/path/to/BRDF_ADF file [this file is contained in the examples directory, named "OL_2_OCP_AX.nc".]
miniFile_winSize: 25 [or any other odd integer (1, 3, 5, ...) specifying the miniFile window size, in pixels.]

[EDB] [only needed if intending to produce Extraction Data Base (EDB) files, with several extractions (minifiles) concatenated into a single netCDF, and the statistics following the chosen extraction protocol]
EDB_protocols_L1: test_protocol_L1 [a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols, see section on protocols below). Keep undefined or empty if not necessary.]
EDB_protocols_L2: EUMETSAT_standard_L2, test_protocol_L2 [a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols, see section on protocols below). Keep undefined or empty if not necessary.]
EDB_winSizes: 3, 5 [a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize) representing the window sizes over which you intend to calculate the statistics.]

[MDB] [Only needed if intending to generate the matchup statistics, by concatenating IDB and EDB files and re-indexing according to matchup_pair]
MDB_time-interpolation: noTimeInterp
MDB_stats_protocol: EUMETSAT_standard_L2
```

9. Define your requests in a CSV file (e.g. in examples directory, ```satellite_datasets.csv```).
Save this file in your local system.
For each entry you must specify:
    
    Example of ```satellite_datasets.csv``` file:
    
    SetID        | Region | Country  | Lat       | Lon        | time_start          | time_stop           | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---          | ---    | ---      | ---       | ---        | ---                 | ---                 | ---      | ---    | ---   | ---       | ---         | ---        | --- 
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | 2022-06-20T00:00:00 | 2022-06-30T23:59:59 | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(1)
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | 2022-06-20T00:00:00 | 2022-06-30T23:59:59 | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(2)
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | 2022-06-20T12:00:00 | 2022-06-30T15:00:00 | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(3)
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | 2022-06-20T12:00:00 | 2022-06-30T15:00:00 | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(4)

        NB: You can set a unique path for SatData, minifiles, EDB. All these directories will be created automatically if non-existent.

    a. **SetID**: e.g. mySite, my_site, mySite1, ar all valid site IDs (just in case avoid spaces or special characters except for "_")
    
    b. **Region**: a region (not required, 
    will be added to EDB netCDF as global attribute, as well as any field in ```satellite_datasets.csv```).
    
    c. **Country**: a country (not required)
    
    d. **Lat**: latitude (DECIMAL degrees North from Equator)
    
    e. **Lon**: longitude (DECIMAL degrees East from Greenwich)
    
    f. **time_start**: format must be ```yyyy-mm-ddThh:MM:ss```, e.g. ```2022-01-10T00:00:00```
    
        NB: Always use UTC time zone!

        NB: If using Excel to compose file, Excel may change the format of time_start and time_stop and processing may fail! Check after saving with simple text editor.
    
    g. **time_stop**: format must be ```yyyy-mm-ddThh:MM:ss```, e.g. ```2022-01-12T23:59:59```
    
        NB: Always use UTC time zone!

        NB: If using Excel to compose file, Excel may change the format of time_start and time_stop and processing may fail! Check after saving with simple text editor.
    
    h. **Platform**: either ```S3A``` or ```S3B``` (other platforms - ```Aqua```, ```SuomiNPP``` - partially supported).
    
        NB You have to create separate rows in the file for S3A and S3B!
    
    i. **Sensor**: ```OLCI``` (other sensors - ```MODIS```, ```VIIRS``` - partially supported).
    
    j. **Level**: Either ```L1``` or ```L2```.
    
    k. **Processor**: ```IPF``` for standard OLCI products (```SeaDAS``` partially supported - for ```MODIS``` and ```VIIRS```).
    
    l. **Collection**: Currently, for L1: ```OL__L1_.002```, for L2: ```OL__L2M.003```.
    
    m. **Resolution**: Either ```FR``` (full) or ```RR``` (reduced).
    
    n. **path_to_SatData**: where you wish the downloaded L1/L2 files to be stored.
    The **standard option** ```EUMETSATdataStore:/path/to/SatData/directory``` will perform a search accodring to the queried lat,lon and time ranges in EUMETSAT's Data Store using eumdac functionality and store the SatData at ```/path/to/SatData/directory```.

        **Alternative 1**: if just inserting ```/path/to/SatData/directory``` (i.e. without ```EUMETSATdataStore:```), the code will assume that the SatData are already located in that directory (eumdac won't be executed).
    
        **Alternative 2** [only for internal use at EUMETSAT]: the option ```query_local_DB``` will perform a search according to the queried lat, lon and time ranges using the "SatData vertices" method.

        NB: If non-existent, this directory will be created automatically by the code.
    
        NB: Products won't be downloaded if the products already exist under the given path.

8. To execute the code (from ```ThoMaS``` directory, with ```thomas``` environment activated):

```bash
python main.py -cf /path/to/config_file.ini
```

## Workflow steps

The ThoMaS workflow is divided into several steps which can be run sequentially or independently:

0. Step "insitu": This step ingests insitu data (stored in SeaBASS/OCDB-compatible format) as well as ECMWF reanalysis data 
1. Step "SatData": This step downloads the co-located S3 satellite data (L1/L2, FR/RR)
2. Step "minifiles": This step performs the extractions of the satellite data centered at the requested location 
3. Step "EDB": This step performs the statistics of the selected satellite macropixel
4. Step "MDB": This step merges IDB and EDB into single netCDF, with all the netCDF variables re-indexed according to matchup pairs.

## Workflow: some examples of "workflow" section in "config_file.ini":

1. Full workflow (steps won't be repeated if associated by-products already existing in ```path_output``` defined in ```config_file.ini```)
    ```bash
    [workflow]
    workflow: insitu, SatData, minifiles, EDB, MDB
    ```

2. Full workflow if not working with insitu data: execute all steps
    ```bash
    [workflow]
    workflow: SatData, minifiles, EDB
    ```

3. Only step ```minifiles``` will be executed, assumes SatData list was already created:
    ```bash
    [workflow]
    workflow: minifiles
    ```

4. Only step ```EDB``` will be executed, assumes minifiles were already created:
    ```bash
    [workflow]
    workflow: EDB
    ```

## Further comments on each of the steps (```SatData```, ```minifiles```, ```EDB```) [Advanced] [TODO: ```insitu``` and ```MDB```]

**Step "SatData"**

1. The link between your requested set and the corresponding EUMETSAT Data Store Collection ID can be found at ```/path/to/EDBcode/collections_EUMETSATdataStore.csv```

2. [Only for internal use at EUMETSAT] Alternatively, if ```query_local_DB``` is introduced, a search on 
the local database (organised into trees of the form /yyyy/mm/dd) will occur to match the queried 
lat/lon and time range (see below). The file containing the necessary paths according to the set 
of SatData queried in each row of satellite_datasets is: ```/path/to/EDBcode/collections_DSNNAS.csv```
This file contains the paths both to the corresponding DBs of SatData and to the "vertices" of these SatData 
(over which the geographical query is performed, using a linear algebra procedure)

3. Determination of composed time range(s) for a single run (row in ```satellite_datasets.csv```):
Alternative (to fields ```time_start``` and ```time_stop``` in ```satellite_datasets.csv```).
    
    i. Define an extra table ```timeRanges.csv``` and save it somewhere. 

    time_start          | time_stop
    ---                 | ---
    2017-09-15T00:00:00 | 2017-11-23T23:59:59
    2018-02-16T00:00:00 | 2018-05-21T23:59:59
    2020-03-05T00:00:00 | 2020-03-27T23:59:59
    2020-11-23T00:00:00 | 2020-12-14T23:59:59
    2020-02-17T00:00:00 | 2020-02-24T23:59:59
    
    (see ```./examples``` directory)
    
    ii. Then in ```satellite_datasets.csv``` replace fields ```time_start``` and ```time_stop``` 
    by field ```path_to_timeRanges```, where ```/full/path/to/timeRanges.csv``` must be given.

    SetID        | Region | Country  | Lat       | Lon        | path_to_timeRanges           | ...
    ---          | ---    | ---      | ---       | ---        | ---                          | --- 
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | /full/path/to/timeRanges.csv | ...
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | /full/path/to/timeRanges.csv | ...

    (see ```./examples``` directory)

4. Determination of composed lat/lon and time range(s) for a single run (row in ```satellite_datasets.csv```):
Alternative (to fields ```Lat```, ```Lon```, ```time_start``` and ```time_stop``` in ```satellite_datasets.csv```).
    
    i. Define an extra table ```latLonTimeRanges.csv``` and save it somewhere.

    Lat   | Lon    | time_start          | time_stop
    ---   | ---    | ---                 | --- 
    39.61 | -27.78 | 2022-03-21T12:00:00 | 2022-03-21T14:00:00
    39.62 | -27.78 | 2022-03-21T14:00:00 | 2022-03-21T16:00:00
    39.63 | -27.78 | 2022-03-21T16:00:00 | 2022-03-21T18:00:00
    39.64 | -27.78 | 2022-03-21T18:00:00 | 2022-03-21T20:00:00
    39.65 | -27.78 | 2022-03-21T20:00:00 | 2022-03-21T22:00:00
    
    (see ```./examples``` directory)
    
    ii. Then in ```satellite_datasets.csv``` replace fields ```time_start``` and ```time_stop``` 
    by field ```path_to_timeRanges```, where ```/full/path/to/timeRanges.csv``` must be given.

    SetID                 | Region | Country  | path_to_latLonTimeRanges           | ...
    ---                   | ---    | ---      | ---                                | --- 
    North_Azores_Transect | Azores | Portugal | /full/path/to/latLonTimeRanges.csv | ...
    North_Azores_Transect | Azores | Portugal | /full/path/to/latLonTimeRanges.csv | ...

    (see ```./examples``` directory)

**Step "minifiles"**

1. Minifiles are netCDF files where a subset of selected relevant information from a SatData in a location 
(station) of interest is gathered and stored in a universal standard format.
These netCDFs are sliced according to a window of size (typically 25x25 px^2, or 5x5 px^2),
whose centroid is determined according to the pixel of minimum orthodromic distance to the pair
(latStation,lonStation) associated to a station.

2. In minifiles obtained from IPF OLCI products, the geometric variables such as solar and viewing angles 
are bi-linearly interpolated from the tie-point grid into the regular grid of the product.
(i.e. the same lat-lon grid as water reflectances and other geophysical products).

3. For IPF OLCI level 2 products, a set of BRDF normalisation factors are obtained over each pixel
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

4. minifile naming convention:

    SatData_name.latLonTag_minifile_winSizexminifile_winSize.nc

    e.g. 

    ```S3B_OL_2_WFR____20210308T092958_20210308T093258_20210901T045653_0179_050_036______MAR_R_NT_003.SEN3.E01250830N4531390_5x5.nc```

    Here latLonTag = ```E01250830N4531390``` means that the query location was (45.31390N,125.0830E), and ```5x5``` is the size - in px. - of minifile (```minifile_winSize```=5)

**Step EDB**

1. An EDB file is obtained per:

    1. Each extraction set (each entry in the satellite_datasets file specified in the config file)
    
    2. Each extraction protocol (of the corresponding product level, either L1 or L2), specified in config file
    
    3. Each window size specified in config file (not minifile window size!).

2. The statistics in an EDB are presented at three stages (```stats_stages``` dimension):
    
    1. Before flag and outlier removal ("BFOR"). This is equivalent to the full window.
    
    2. Before outlier removal ("BOR"), but after flag removal.
    
    3. After flag and outlier removal ("final").
    
3. **[IMPORTANT]** The EDB netCDF file will keep all the extractions, regardless if a particular extraction window 
suprassed or not the "macro-pixel" screening criteria of a given protocol. To see which macro-pixel criteria were 
surpassed by each extraction see variable ```flags_macropixel``` in the EDB netCDF. A given extraction is valid only if
this flag equals **0**.

4. All the details of the protocol, window size, etc., are provided as global attributes in the EDB file.
    
    An example of the global attributes contained in an EDB file:
    
    ```bash
    Global attributes
    
    :description = "Extraction database file (EDB) for set Venise, satellite platform S3B, satellite sensor OLCI, product level L2, processor IPF, collection OL__L2M.003, resolution FR, extraction protocol EUMETSAT_standard_L2 and window size 5" ;
    :institution = "European Agency for the Exploitation of Meteorological Satellites (EUMETSAT)" ;
    :contact = "Juan Ignacio Gossn, juanignacio.gossn@eumetsat.int" ;
    :creation_time = "2022-10-15T16:34:04.715783" ;
    :BRDF = "M02" ;
    :EDB_protocol = "EUMETSAT_standard_L2" ;
    :EDB_winSize = 5LL ;
    :products_level = "L2" ;
    :products_spectral = "Rrs, aot" ;
    :products_nonSpectral = "chl, tsm, par" ;
    :products_ancillary = "lat, lon, sza, oza, flags" ;
    :Rrs_bands = "400.0, 412.5, 442.5, 490.0, 510.0, 560.0, 620.0, 665.0, 673.75, 681.25, 708.75, 753.75, 778.75, 865.0, 885.0, 1020.0" ;
    :aot_bands = "865.0" ;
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
    :chl_central = "median" ;
    :chl_dispersion = "std" ;
    :chl_percentual-dispersion = "cv" ;
    :tsm_central = "median" ;
    :tsm_dispersion = "std" ;
    :tsm_percentual-dispersion = "cv" ;
    :par_central = "median" ;
    :par_dispersion = "std" ;
    :par_percentual-dispersion = "cv" ;
    :SetID = "Venise" ;
    :Platform = "S3B" ;
    :Sensor = "OLCI" ;
    :Level = "L2" ;
    :Processor = "IPF" ;
    :Collection = "OL__L2M.003" ;
    :Resolution = "FR" ;
    :path_to_latLonTimeRanges = "/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Venise/latLonTimeRanges.csv" ;
    :path_to_SatData = "EUMETSATdataStore:/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/Specific_requests/Venise/SatData" ;
    :path_to_minifiles = "NA" ;
    :path_to_EDB = "NA" ;


    
    Dimensions
    
	extractions = 85 ;
	rows = 5 ;
	columns = 5 ;
	Rrs_bands = 16 ;
	stats_stages = 3 ;
	aot_bands = 1 ;

    ```

5. EDB file naming convention:

    EDB_(Satellite)Platform_(Satellite)Sensor_Level_Processor_Collection_Resolution_ExtractionProtocol_WinSizexWinSize_SiteID.nc

    e.g.

    ```EDB_S3B_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_5x5_Venise.nc```

5. Definition of products and statistics present in an EDB file:

    Name  | Type                    | Description 
    ---   | ---                     | --- 
    ltoa  | L1 spectral product     | Top-of-atmoshpere upwelling spectral radiance (mW.m-2.sr-1.nm-1)
    rhow  | L2 spectral product     | Water-leaving radiance reflectance (unitless, rhow = pi.Rrs, Rrs = Remote-sensing reflectance)
    aot   | L2 spectral product     | Aerosol optical thickness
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

## Create your own extraction protocols [only useful if running the EDB step]

NB: The currently existing protocols can be found under the "protocols" directory.
These are further organised into subdirectories according to processor, level, sensor and platform.

We will take the "EUMETSAT_standard protocol file" (under ```/protocols/IPF_L2_S3A_OLCI```) 
as an example. Clarifications will be given below a given row - if required - by an arrow "-->"

```bash
[products]
products_level: L2
products_spectral: rhow, aot
products_nonSpectral: chl, tsm, par
products_ancillary: lat, lon, sza, oza, flags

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

## Examples

### Example case 1 (see ```examples/readme_case1```):

1. I want to download Sen-3 data from the outer Gironde estuary at location (45.6N, 1.6W), where I deployed an 
in situ instrument measuring continuously during the first 5 days of September 2021.

2. I want data from both S3A and S3B, and both L1 and L2 of the recent collection. Only full resolution (FR).

3. I just want to obtain the S3 files (SatData), since I am not interested in obtaining minifiles and I have my own way of computing statistics of the extractions.

4. I already cloned successfully the code into ```/home/myName/ThoMaS```

5. I already created successfully the thomas conda environment from the provided environment.yml, and activated this environment (```conda activate ThoMaS```).

6. My EUMETSAT Data Store credentials are already stored at ```~/.eumdac/credentials```

7. I want everything related to the run to be stored at ```/home/myName/Gironde```


**Solution**:

1. Create ```satellite_datasets.csv```. Store it at ```/home/myName/Gironde``` for convenience.
Your file must look like:

    SetID         | Region  | Country | Lat  | Lon  | time_start          | time_stop           | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---           | ---     | ---     | ---  | ---  | ---                 | ---                 | ---      | ---    | ---   | ---       | ---         | ---        | --- 
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3A      | OLCI   | L1    | IPF       | OL__L1_.002 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3B      | OLCI   | L1    | IPF       | OL__L1_.002 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData

2. Create configuration file ```config_file.ini```. Store it at ```/home/myName/Gironde```.

    ```bash
    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/Gironde
        
    [workflow]
    workflow: SatData
    ```

3. Run the code

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

### Example case 2 (see ```examples/readme_case2```):

1. I want to repeat the run from case 1 but I am now interested in obtaining 
the statistics of the extractions with this code. I am no longer interested in L1.

2. In particular, I want to test EUMETSAT's standard protocol, but I want to test several window sizes: 3x3, 5x5, 7x7.

**Solution**

1. Your ```satellite_datasets.csv``` file must now look like:

    SetID         | Region  | Country | Lat  | Lon  | time_start          | time_stop           | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---           | ---     | ---     | ---  | ---  | ---                 | ---                 | ---      | ---    | ---   | ---       | ---         | ---        | --- 
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData

2. Your configuration file ```config_file.ini``` must now look like:

    ```bash
     ../readme_case2/config_file.ini    Modified  

    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/Gironde
    
    [workflow]
    workflow: SatData, minifiles, EDB
    
    [minifiles]
    miniFile_winSize: 7
    
    [EDB]
    EDB_protocols_L2: EUMETSAT_standard_L2
    EDB_winSizes: 3, 5, 7
    ```

3. Run the code in the exact same way as in Case 1:

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

### Example case 3 (see ```examples/readme_case3```):

1. I want to do the same as case 2, but now I want to additionally test another extraction protocol.

2. My protocol will be as EUMETSAT standard protocol, but:

    i. I want to keep extractions only with 100% valid pixels inside the extraction window.
    
    ii. I want to discard extractions with median chlorophyll-a greater than 0.1 mg.m-3

**Solution**

1. Create the new protocol config file, e.g. "myProtocol", and store it under 
    
    i. ```/home/myName/EDB/protocols/IPF_L2_S3A_OLCI```, and

    ii. ```/home/myName/EDB/protocols/IPF_L2_S3B_OLCI```

    The protocol file will look exactly the same as EUMETSAT's standard protocol 
    (see ```/home/myName/EDB/protocols/IPF_L2_S3A_OLCI/EUMETSAT_standard_L2```), except for:
    
    ```bash
    [macropixel-screening]
    macropixel-screening: rhow:flag-free-fraction:<_1, rhow:cv:560:>_15, chl:median:>_0.1
    ```

2. Your ```satellite_datasets.csv``` file must look exactly the same as in case 2.

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2,
 except that now:
 
    ```bash
    [EDB]
    EDB_protocols_L2: EUMETSAT_standard_L2, myProtocol
    ```

4. Run the code in the exact same way as in Cases 1 and 2:

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

### Example case 4 (see ```examples/readme_case4```):

I have another hypothetical in situ instrument measuring only at 10:30 UTC, again during the first five days of September 2021,
 so I am only interested in data acquired around this time (with a tolerance of +/- 3 hours) on each day.

**Solution**

1. Create a separate file ```timeRanges.csv``` and store it under ```/home/myName/Gironde```:

    time_start          | time_stop
    ---                 | ---
    2021-09-01T07:30:00 | 2021-09-01T13:30:00
    2021-09-02T07:30:00 | 2021-09-02T13:30:00
    2021-09-03T07:30:00 | 2021-09-03T13:30:00
    2021-09-04T07:30:00 | 2021-09-04T13:30:00
    2021-09-05T07:30:00 | 2021-09-05T13:30:00

2. Your ```satellite_datasets.csv``` file must now look like:

    SetID         | Region  | Country | Lat  | Lon  | path_to_timeRanges                  | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---           | ---     | ---     | ---  | ---  | ---                                 | ---      | ---    | ---   | ---       | ---         | ---        | --- 
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | /home/myName/Gironde/timeRanges.csv | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | 45.6 | -1.6 | /home/myName/Gironde/timeRanges.csv | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData

        NB: path_to_timeRanges replaces time_start and time_stop

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2:
 
4. Run the code in the exact same way as previous cases:

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

### Example case 5 (see ```examples/readme_case5```):

Same as case 4, but now your instrument is on a buoy that is drifting North-West.

**Solution**

1. Create a separate file ```latLonTimeRanges.csv``` and store it under ```/home/myName/Gironde```:

    StationID       | Lat  | Lon  | time_start          | time_stop
    ---             | ---  | ---  | ---                 | ---
    Gironde_outer01 | 45.6 | -1.6 | 2021-09-01T07:30:00 | 2021-09-01T13:30:00
    Gironde_outer01 | 45.7 | -1.7 | 2021-09-02T07:30:00 | 2021-09-02T13:30:00
    Gironde_outer01 | 45.8 | -1.8 | 2021-09-03T07:30:00 | 2021-09-03T13:30:00
    Gironde_outer01 | 45.9 | -1.9 | 2021-09-04T07:30:00 | 2021-09-04T13:30:00
    Gironde_outer01 | 46.0 | -2.0 | 2021-09-05T07:30:00 | 2021-09-05T13:30:00
    
2. Your ```satellite_datasets.csv``` file must now look like:

    SetID         | Region  | Country | path_to_latLonTimeRanges                  | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---           | ---     | ---     | ---                                       | ---      | ---    | ---   | ---       | ---         | ---        | --- 
    Gironde_outer | Gironde | France  | /home/myName/Gironde/latLonTimeRanges.csv | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData
    Gironde_outer | Gironde | France  | /home/myName/Gironde/latLonTimeRanges.csv | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/home/myName/Gironde/SatData

        NB: path_to_latLonTimeRanges replaces Lat, Lon, time_start and time_stop

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2:
 
4. Run the code in the exact same way as previous cases:

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

### Example case 6 (see ```examples/readme_case6```):

You want matchups from the AERONET-OC station "Venise" (PI Giuseppe Zibordi) of quality level 2.0 and compare them with the available Sentinel-3
operational OC products in the current collection 3, full resolution (FR). You wish to use a window size of 5x5 and EUMETSAT's 
standard extraction protocol. You wish to apply the Morel Antoine and Gentili 2002 BRDF normalisation factors, both to 
AERONET-OC data (already given by provider) and to S3 OLCI data.

**Solution**

1. You have downloaded the AERONET-OC data from Venise from the official website (see ```examples``` directory).

2. Your ```config_file.ini``` should look like:

    ```bash
    [global]
    path_CODE_HOME: /myHome/myName/ThoMaS
    path_output: /myHome/myName/Venise/
    SetID: Venise
    
    [insitu]
    insitu_input: /myHome/myName/Venise/20200101_20221008_Venise.LWN_lev20
    insitu_convert_OCDB: AERONET-OC
    insitu_satelliteTimeToleranceSeconds: 3600
    insitu_bandShifting: MelinSclep2015
    insitu_BRDF: M02
    
    [satellite]
    satellite_path-to-SatData: /myHome/myName/Venise/SatData
    satellite_source: EUMETSATdataStore
    satellite_collections: OL__L2M.003
    satellite_platforms: S3A, S3B
    satellite_resolutions: FR
    satellite_BRDF: M02
    
    [workflow]
    workflow: insitu, SatData, minifiles, EDB, MDB
    
    [minifiles]
    miniFile_winSize: 5
    
    [EDB]
    EDB_protocols_L1:
    EDB_protocols_L2: EUMETSAT_standard_L2
    EDB_winSizes: 5
    
    [MDB]
    MDB_time-interpolation: noTimeInterp
    MDB_stats_protocol: EUMETSAT_standard_L2

    ```

3. Run the code in the exact same way as previous cases:

    ```bash
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```
# **T**h**oMaS** - a **To**ol to generate **Ma**tchups of OC products with **S**entinel-3/OLCI

This toolkit is developed to create matchups of bio-geophysical insitu data (in SeaBASS/OCDB-like format) with satellite ocean colour products from Sentinel-3 OLCI (S3/OLCI) from the EUMETSAT Data Store. The enclosed scripts will;

i. Access EUMETSAT S3/OLCI products from the EUMETSAT Data Store (via eumdac) and perform extractions at queried lat/lon/times, and

ii. Create matchups of bio-geophysical *in situ* data (in SeaBASS/OCDB-like format, see ```examples``` directory) with satellite S3/OLCI products.

**Author**: Juan Ignacio Gossn (EUMETSAT)
## License
 
This code is licensed under an MIT license. See file LICENSE.txt for details on 
the usage and distribution terms. No dependencies are distributed as part of this 
package. Copyright EUMETSAT 2023.

All product names, logos, and brands are property of their respective owners. 
All company, product and service names used in this website are for identification 
purposes only.

## Authors

* [**Juan Ignacio Gossn**](mailto://ops@eumetsat.int) - [EUMETSAT](http://www.eumetsat.int)

Please see the AUTHORS.txt file for more information.

## Prerequisites

We recommend that you install the latest [Anaconda Python distribution](https://www.anaconda.com/products/distribution/) for your operating system.

## Dependencies

|item|version|licence|package info|
|---|---|---|---|
|BeautifulSoup|4.6.0|MIT|https://anaconda.org/conda-forge/beautifulsoup4|
|cdsapi|0.1.6|Apache-2.0|https://anaconda.org/conda-forge/cdsapi|
|ephem|4.1.3|MIT|https://pypi.org/project/ephem/|
|eumdac|1.1.0|MIT|https://anaconda.org/eumetsat/eumdac|
|matplotlib|3.5.2|PSF-based|https://anaconda.org/conda-forge/matplotlib|
|netcdf4|1.5.8|MIT|https://anaconda.org/anaconda/conda-forge/netcdf4|
|numpy|1.23.0|BSD-3-Clause|https://anaconda.org/conda-forge/numpy|
|pandas|1.4.3|BSD-3-Clause|https://anaconda.org/conda-forge/pandas|
|python|3.9.13|PSF|https://docs.python.org/3/license.html|
|scipy|1.8.1|BSD-3-Clause|https://anaconda.org/conda-forge/scipy|
|xarray|2022.3.0|Apache-2.0|https://anaconda.org/conda-forge/xarray|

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

**MOBY**: https://mlml.sjsu.edu/moby/

**Recommendations for Sentinel-3 OLCI Ocean Colour Product Validations in comparison with in situ measurements -
 Matchup Protocols**: https://www.eumetsat.int/media/44087


## Usage:

The following steps can be executed sequentially or independently if the result of previous step exists.

1. Step **insitu**: Ingest provided insitu data and apply several transformations to make insitu comparable to 
satellite data (e.g. spectral matching with satellite) and store them into standard netCDF4 file (In situ database, IDB).

2. Step **SatData**: Obtain/list the satellite products matching spatially-temporally your insitu data. 

3. Step **minifiles**: Select satellite products falling within the queried time windows and containing the queried 
lat/lon and extract 'minifiles'(SatData sliced in horizontal dimensions, centred at the desired (in situ) locations).

4. Step **EDB**. Apply transformations to satellite data to make them comparable to in situ and store into a standard 
netCDF4 file (Extraction Data Base, EDB).

5. Step **MDB**. Combine insitu (IDB) and satellite (EDB) information indexed into insitu-satellite matchup pairs and 
store into a standard netCDF file (Matchup Data Base, MDB).

### Some definitions:

**SatData**: We will use "SatData" to refer to an image file/directory. In the case of standard L1/L2 OLCI products, it 
is composed of a directory containing several netCDF files, each containing one/several products + a manifest.xml file 
(see [OLCI User Manual](https://earth.esa.int/eogateway/documents/20142/1564943/Sentinel-3-OLCI-Marine-User-Handbook.pdf)).

**IDB** (In situ Data Base): a netCDF file containng all the information related to the inputted insitu data 
+ (if requested) ancillary information from [ECMWF reanalysis datasets](https://www.ecmwf.int/en/forecasts/datasets) 
at the insitu geographic location and time stamp. 
An example IDB file in the ```examples``` directory.

**Minifile**: A single netCDF file containing all the relevant L1/L2 products from a single SatData, but only at the
required location (and with a predefined window size, see [here](readme_minifiles.md)). 
An example minifile file in the ```examples``` directory.

**EDB** (Extraction Data Base): All the statistical information (pixel-by-pixel flagging, outlier removal,
 central and dispersion values before/after outlier/mask removal, etc., details of the extraction protocol) is stored
  for all the extractions in one single netCDF file per extraction set 
  (as defined in the ```satellite_datasets.csv``` file, see [Run the code](readme.md/#run-the-code). 
An example EDB file in the ```examples``` directory.

**MDB** (Match-up Data Base): All the information from IDB and EDB combined and re-indexed according to matchup pairs
 + matchup statistics (see [here](readme_MDB.md)).
An example MDB file in the ```examples``` directory.

### Running the code

1. You need a Linux, Mac or Windows environment, and have 
[conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html) and 
[git](https://github.com/git-guides/install-git) installed in it.

2. Clone this repo to a local directory. Open a terminal and...
	
	a. Set a working directory for the repo.
	
	```
	mkdir ThoMaS
	cd ThoMaS
	```

	b. Clone the repo
	```
	git clone https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS.git .
	```
   
	NB: ``` .``` in the above command will avoid an unnecessary extra nesting of the ThoMaS code directory.

3. You can create the needed conda environment by using the environment.yml TODO (update yml) file given in the repository:
	
	```
	conda env create -f environment.yml -n thomas
	```

4. Once this is created, simply activate this environment:

	```
	conda activate thomas
	```

5. [Only if downloading products from [EUMETSAT's Data Store](https://data.eumetsat.int/)] 
Obtain EUMETSAT's consumer key and secret.
To do this, you must have an EO Portal user, and find out your API keys (consumer_key,consumer_secret).
These are fix for each user.
    
    a. Go to https://data.eumetsat.int/. If you can login, then you already have a EO Portal user :).
    
    b. In case you can't, create an EO Portal account by clicking at "NEW USER - CREATE NEW ACCOUNT"
    
    c. Once you created an account, go back to https://data.eumetsat.int/ and login. You will find you credentials by 
    clicking at the user icon --> API key
    
    d. Copy your EUMETSAT Data Store's consumer secret and key and store them in a plain text file using the format 
    consumer_key,consumer_secret under ```~/.eumdac/credentials``` (```~``` stands for your home directory, to know
     which is your home directory, type ```cd``` in your terminal)
    
    e.g. of file: ```~/.eumdac/credentials```:
    
    ```sar6lgwqpcF_ArsoFc_LQan0QxEa,D1g1Lx9aIqKv7HtZzyjeoeWW7s4x``` [fake credentials for the purpose of this example]

6. [Only if processing in situ data and ingesting ancillary information, as detailed [here](readme_insitu.md)]
Obtain ECMWF url and keys, both for "ads" and "cds" datasets:
    
    a. Obtain your cds url and key at: https://cds.climate.copernicus.eu/api-how-to. [Register and log in first]

    b. Obtain your ads url and key at: https://ads.atmosphere.copernicus.eu/api-how-to. [Register and log in first]

    c. Store this information in a file in your HOME directory: ```~/.ecmwf_api_config``` (```~``` stands for your home 
    directory, type ```cd``` in your terminal to go to your HOME directory), with the following structure:
    
    ```
    [cds]
    cds_url: CDS_UR
    cds_key: YOUR_CDS_KEY

    [ads]
    ads_url: ADS_URL
    ads_key: YOUR_ADS_KEY
    ```

7. Define the configuration of your run in a configuration file ```config_file.ini``` and save it somewhere 
in your local system (see ```config_file.ini``` under directory ```examples```). The file structure must contain 
the mandatory sections ```[global]``` and ```[workflow]```:

    ```
    [global]
    path_CODE_HOME: /full/path/to/EDB workflow code
    path_output: /full/path/to/output_dir
    SetID: Your_set_name
    
    [workflow]
    workflow: insitu, SatData, minifiles, EDB, MDB
    ```

    ... where
    
     - ```path_CODE_HOME``` is the directory where this repository is contained, e.g. where main.py is contained
     
     - ```workflow``` is a list of strings separated by ', ' (COMMA+SPACE) indicating which steps you intend to perform.
    
    In this example all the possible steps supported in ThoMaS are listed in the ```workflow```.

8. Optional: if ingesting insitu data into your ThoMaS run (alternatively, you may be interested in getting only satellite 
extractions and statistics at queried lat-lon/time windows), add an ```[insitu]``` section to your ```config_file.ini``` 
as specified [here](readme_insitu.md).

9. Define the ```[satellite]``` section in ```config_file.ini``` to run step ```SatData```
as specified [here](readme_SatData.md).

10. Optional: If interested in extracting minifiles from the listed/downloaded SatData centred at the queried 
lat/lon pairs, include the ```[minifiles]``` section in ```config_file.ini```
as specified [here](readme_minifiles.md).

    - [Outputs from step ```SatData```](readme_SatData.md/#step-satdata-expected-outputs) must be available 
    before executing step ```minifiles```.

11. Optional: If interested in generating an Extraction Data Base (EDB) file compiling all extractions and statistics, 
define the ```[EDB]``` section in ```config_file.ini```
as specified [here](readme_EDB.md).

    - [Outputs from step ```minifiles```](readme_minifiles.md/#step-minifiles-expected-outputs) must be available 
    before executing step ```EDB```.
    
12. Optional: If interested in generating a Matchups Data Base (MDB) file compiling all insitu-satellite matchup
 pairs and statistics, define the ```[MDB]``` section in ```config_file.ini```
 as specified [here](readme_MDB.md).

    - [Outputs from step ```EDB```](readme_EDBinifiles.md/#step-edb-expected-outputs) and 
    [from step ```insitu```](readme_insitu.md/#step-insitu-expected-outputs) must be available 
    before executing step ```MDB```.

13. To execute the code (from ```ThoMaS``` directory, with ```thomas``` environment activated):

```
python main.py -cf /path/to/config_file.ini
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

    ```
    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/Gironde
        
    [workflow]
    workflow: SatData
    ```

3. Run the code

    ```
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

    ```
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

    ```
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
    
    ```
    [macropixel-screening]
    macropixel-screening: rhow:flag-free-fraction:<_1, rhow:cv:560:>_15, chl:median:>_0.1
    ```

2. Your ```satellite_datasets.csv``` file must look exactly the same as in case 2.

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2,
 except that now:
 
    ```
    [EDB]
    EDB_protocols_L2: EUMETSAT_standard_L2, myProtocol
    ```

4. Run the code in the exact same way as in Cases 1 and 2:

    ```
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

    ```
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

    ```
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

    ```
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

    ```
    python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
    ```

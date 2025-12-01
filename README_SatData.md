# Step "SatData"

Download and list the satellite products ("SatData") matching the user requests:
 
 - Download is only supported via EUMETSAT's Data Store for S3/OLCI (Levels 1 and 2).

 - SatData can alternatively be read and listed from a local directory.

## satellite section in config file

```config_file.ini``` shall always contain a ```[satellite]``` section containing at least the following:

```
[satellite]
satellite_path-to-SatData: /full/path/to/SatData
satellite_source: EUMETSATdataStore
```

...where

- ```satellite_path-to-SatData``` is the full path to where your SatData are stored (or will be downloaded)

- ```satellite_source``` indicates de source: three options are currently possible:

    - ```EUMETSATdataStore```: data will be downloaded from [EUMETSAT Data Store](https://www.eumetsat.int/eumetsat-data-store)
    according to the specified collections, platforms and resolutions (supported missions at ```CODE_HOME/collections.csv```).

    - ```EUMETSATdataLake```: *only for internal use at EUMETSAT*. Will not work outside EUMETSAT environment, check 
    documentation [here](https://eumetsat.atlassian.net/wiki/spaces/EDLUS/pages/38830690/Access+EDL+from+your+Python+scripts)
    
    - ```NASA_OBPG```: data will be downloaded from [NASA's OB.DAAC](https://oceandata.sci.gsfc.nasa.gov/)
    according to the specified collections, platforms and resolutions (supported missions at ```CODE_HOME/collections.csv```).
    
    - ```local```: data are already available (unzipped) in your local system, under ```satellite_path-to-SatData```.


### satellite section in config file: optional inputs

- Specify the following fields in the ```[satellite]``` section of ```config_file.ini```, or alternatively, define a 
```satellite_datasets.csv``` file manually
 (read [here](README_SatData.md/#step-satdata-expected-inputs)).

    ```
    [satellite]
    satellite_download_option: download_extract_delete
    satellite_collections: operational
    satellite_levels: L1, L2
    satellite_platforms: S3A, S3B
    satellite_resolutions: FR, RR
    ```
    
    ... where
    
    - ```satellite_download_option```: three possibilities:
        
        - ```standard``` (default): SatData will be downloaded and stored locally initially based on all queried 
        lat/lon and times. Once this is concluded, extractions will run. Everything will be stored. This could fill 
        large space from your local system.

        - ```download_extract_delete```: SatData will be downloaded only immediately before extraction needs to be 
        performed, and  immediately after all necessary extractions are obtained from a given SatData, SatData will be
         deleted. User will keep only the extractions (also called ```minifiles```, read [here](README_minifiles.md)).

        - ```list_only```: matching SatData will be listed but not downloaded.
        
        - if ```satellite_source: local```, ```satellite_download_option``` becomes dummy and will be set to ```list_only```.
    
    - ```satellite_collections```: an identifier of the processing baseline of the products.
    
        - The alias ```operational``` indicates the currently standard products:

            - ```OL__L2M.003``` for currently standard L2 S3/OLCI products.
            
            - ```OL__L1_.002``` for currenlty standard L1 S3/OLCI products.
            
            - ```OBPG``` for standard L2 products as available in [NASA's OBPG webpage](https://oceancolor.gsfc.nasa.gov/cgi/browse.pl)
            (L1 not supported).

        - A list of collections (separated by ', ' (COMMA+SPACE)) can be provided.
        
        - If ```satellite_collections``` not specified, it will be set to 'operational' by default.
    
    - ```satellite_levels```: L1 or L2. If not specified, it will be set to 'L2' by default.
    
    - ```satellite_platforms```: a tag identifying the satellite platform (e.g. ```S3A```, ```S3B```)

        - A list of platforms (separated by ', ' (COMMA+SPACE)) can be provided, as in the example.

    - ```satellite_resolutions```: either ```FR``` (full) or ```RR``` (reduced) resolution.

        - A list of resolutions (separated by ', ' (COMMA+SPACE)) can be provided, as in the example.

    - NB: see ```collections.csv``` for possible supported combinations of collections, platforms, levels and resolutions.



- Addtionally, if willing to apply a 
[bi-directional reflectance distribution function](https://www.oceanopticsbook.info/view/surfaces/the-brdf) 
correction over Rrs (remote sensing reflectance, only for L2 products), please provide 
 
    ```
    [satellite]
    ...
    satellite_BRDF: M02
    ```
    ... where the supported inputs for ```satellite_BRDF``` are 

    - ```noBRDF``` and 

    - ```M02```, following
[Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/), and

    - ```L11```, i.e., following
[Lee et al. 2011](https://opg.optica.org/ao/fulltext.cfm?uri=ao-50-19-3155&id=219080).

    - NB: ThoMaS will apply this correction only at the [EDB](README_EDB.md) level and only if the SatData are not already
    BRDF corrected (e.g. it won't apply BRDF over standard OBPG products, since these are already BRDF corrected).

    - NB: If ```satellite_BRDF``` is not specified, ThoMaS will take the Rrs as provided in the SatData as they are
    (e.g. ```M02``` for MODIS standard ```OBPG``` products from NASA,
     ```noBRDF``` for OLCI standard ```OL__L2M.003``` products from EUMETSAT).

## Step SatData: expected inputs

-  **lat/lon/time range file**: This file indicates your query lat/lon pairs and query time windows.

   - _Not_ needed if running step [insitu](README_insitu.md/#step-insitu-expected-outputs), this file will be created 
   automatically before running the ```SatData``` step, based on the lat/lon pairs and time stamps provided in your 
   ```insitu_input``` file, specified in ```config_file.ini``` and time windows given by these time stamps and the 
   parameter ```insitu_satellite_time_tolerance_seconds```.

   - If _not_ running the step ```insitu```, create a a CSV file ```latLonTimeRanges_SetID.csv``` and store it under 
   ```path_output``` specified in  ```config_file.ini```.
   
   e.g.

   Lat   | Lon    | time_start          | time_stop
   ---   | ---    | ---                 | --- 
   39.61 | -27.78 | 2022-03-21T12:00:00 | 2022-03-21T14:00:00
   39.62 | -27.78 | 2022-03-21T14:00:00 | 2022-03-21T16:00:00
   39.63 | -27.78 | 2022-03-21T16:00:00 | 2022-03-21T18:00:00
   39.64 | -27.78 | 2022-03-21T18:00:00 | 2022-03-21T20:00:00
   39.65 | -27.78 | 2022-03-21T20:00:00 | 2022-03-21T22:00:00
   
   Please notice that:
   
   - **Lat**: latitude (DECIMAL degrees North from Equator)
   
   - **Lon**: longitude (DECIMAL degrees East from Greenwich)

   - **time_start** and **time_stop**: format must be ```yyyy-mm-ddThh:MM:ss```, e.g. ```2022-01-10T00:00:00```. 

   - NB: Always use UTC time zone! (also in your insitu files!)
   
   - NB: If using Excel to compose file, Excel may change the format of time_start/stop and processing may fail!
    Check after saving with simple text editor.

   
- **satellite datasets file**: ThoMaS will create this file automatically if not existent before running the 
step "SatData" - ```satellite_datasets.csv``` under ```path_output``` specified in ```config_file.ini```.

    - To allow ThoMaS to create this file automatically, please specify the fields ```satellite_collections```, 
    ```satellite_platforms```, and ```satellite_resolutions``` as detailed 
    [above](README_SatData.md/#satellite-section-in-config-file-optional-inputs).

    - If willing to create this file manually, create a CSV file ```satellite_datasets.csv``` and store under 
    ```path_output``` specified in ```config_file.ini```.

    Example of possible content of ```satellite_datasets.csv``` file:
    
    SetID        | Region | Country  | path_to_latLonTimeRanges                        | Platform | Sensor | Level | Processor | Collection  | Resolution | path_to_SatData
    ---          | ---    | ---      |-------------------------------------------------| ---      | ---    | ---   | ---       | ---         | ---        | --- 
    North_Azores | Azores | Portugal | /full/path/to/latLonTimeRanges_North_Azores.csv | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(1)
    North_Azores | Azores | Portugal | /full/path/to/latLonTimeRanges_North_Azores.csv | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(2)
    South_Azores | Azores | Portugal | /full/path/to/latLonTimeRanges_North_Azores.csv | S3A      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(3)
    South_Azores | Azores | Portugal | /full/path/to/latLonTimeRanges_North_Azores.csv | S3B      | OLCI   | L2    | IPF       | OL__L2M.003 | FR         | EUMETSATdataStore:/path/to/SatDataDirectory(4)

    where
    
    - **SetID**: e.g. mySite, my_site, mySite1. Avoid spaces or special characters except for "_".

    - **Region**: a region (not required, will be added to [EDB](#README_EDB.md) netCDF as global attribute, as well as 
    any field in  ```satellite_datasets.csv```).
     
    - **Country**: a country (not required)

    - **Platform**: either ```S3A``` or ```S3B``` (other platforms - ```Aqua```, ```SuomiNPP``` - partially supported).
    NB You have to create separate rows in the file for S3A and S3B!

    - **Sensor**: ```OLCI``` (other sensors - ```MODIS```, ```VIIRS```, ```SeaHawk``` - supported).

    - **Level**: Either ```L1``` or ```L2```.

    - **Processor**: 
    
        - ```IPF``` for standard OLCI products.
        
        - ```l2gen``` partially supported - for ```MODIS``` and ```VIIRS```.

    - **Collection**: Currently the operational EUMETSAT collection IDs (see ```collections.csv```) are:

        - S3/OLCI, L1: ```OL__L1_.002```
        
        - S3/OLCI, L2: ```OL__L2M.003```

    - **Resolution**: Either ```FR``` (full) or ```RR``` (reduced).

    - **path_to_SatData**: where SatData L1/L2 files are contained - or where you wish to download them.

        - If specifying ```EUMETSATdataStore:/path/to/SatData/directory```, ThoMaS will perform a search according to 
        the queried lat,lon and time ranges in EUMETSAT's Data Store using eumdac functionality and store the SatData
         at ```/path/to/SatData/directory```.

        - If specifying ```NASA_OBPG:/path/to/SatData/directory```, ThoMaS will perform a search according to 
        the queried lat,lon and time ranges in OBPG data store and store the SatData
         at ```/path/to/SatData/directory```.
        
        - If specifying ```local:/path/to/SatData/directory``` will assume your files are already stored at local
        ```/path/to/SatData/directory```.

- Alternative manual definition of ```satellite_datasets.csv``` (simple lat/lon and time_windows, step ```insitu``` not runned):

    e.g.
    
    SetID        | Region | Country  | Lat       | Lon        | time_start          | time_stop           | Platform | ...
    ---          | ---    | ---      | ---       | ---        | ---                 | ---                 | ---      | --- 
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | 2022-06-20T00:00:00 | 2022-06-30T23:59:59 | S3A      | ...
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | 2022-06-20T00:00:00 | 2022-06-30T23:59:59 | S3B      | ...
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | 2022-06-20T12:00:00 | 2022-06-30T15:00:00 | S3A      | ...
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | 2022-06-20T12:00:00 | 2022-06-30T15:00:00 | S3B      | ...

    In this case, ```latLonTimeRanges_SetID.csv``` is not required.

- Alternative manual definition of ```satellite_datasets.csv``` (simple lat/lon but composite time_windows, step ```insitu``` not runned):

    SetID        | Region | Country  | Lat       | Lon        | path_to_timeRanges.csv        | Platform | ...
    ---          | ---    | ---      | ---       | ---        | ---                           | ---      | --- 
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | /full/path/to/timeRanges.csv  | S3A      | ...
    North_Azores | Azores | Portugal | 39.694584 | -27.783415 | /full/path/to/timeRanges.csv  | S3B      | ...
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | /full/path/to/timeRanges.csv  | S3A      | ...
    South_Azores | Azores | Portugal | 37.012345 | -27.783415 | /full/path/to/timeRanges.csv  | S3B      | ...
    
    In this case, ```timeRanges.csv``` is required instead of ```latLonTimeRanges_SetID.csv```:
    
    time_start          | time_stop
    ---                 | ---
    2017-09-15T00:00:00 | 2017-11-23T23:59:59
    2018-02-16T00:00:00 | 2018-05-21T23:59:59
    2020-03-05T00:00:00 | 2020-03-27T23:59:59
    2020-11-23T00:00:00 | 2020-12-14T23:59:59
    2020-02-17T00:00:00 | 2020-02-24T23:59:59


## Step SatData: expected outputs

After running through the step **SatData** the expected outputs are:
 
- The queried SatData products stored under the provided path(s).

- A directory called ```SatDataLists``` under ```path_output```, containing lists of SatData matching 
the queried lat/lon time windows.

- In case of downloading data from EUMETSAT data store, then a file ```eumdacSearchInventory``` will be created
listing all the ```eumdac``` searches done to perform this step.

- In case of downloading data from NASA's OBPG, then a file ```OBPGsearchInventory``` will be created
listing all the searches done to perform this step.

- Examples of these outputs can be found in ```examples/example_files```.

<!-- Alternative [only supported for internal use at EUMETSAT]: the option ```query_local_DB_vertices``` will perform a  search 
according to the queried lat, lon and time ranges using the "SatData vertices" method. -->
<!-- [Only for internal use at EUMETSAT] Alternatively, if ```query_local_DB_vertices``` is introduced, a search on 
the local database (organised into trees of the form /yyyy/mm/dd) will occur to match the queried 
lat/lon and time range (see below). The file containing the necessary paths according to the set 
of SatData queried in each row of satellite_datasets is: ```/path/to/EDBcode/collections_DSNNAS.csv```
This file contains the paths both to the corresponding DBs of SatData and to the "vertices" of these SatData 
(over which the geographical query is performed, using a linear algebra procedure) -->

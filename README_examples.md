# Examples

### Example case 1 (see ```examples/01_only_satellite_downloads_EUMETSATdataStore```)

#### Case 1 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Only satellite downloads

#### Case 1 description:

1. I want to download Sen-3 data from the outer Gironde estuary at location (45.6N, 1.6W), where I deployed an 
in situ instrument measuring continuously during the first 5 days of September 2021.

2. I want data from both S3A and S3B, and both L1 and L2 of the current operational collection. Only full resolution (FR).
NB: The names of the L1 and L2 operational "collections" for Sen3 are ```OL__L2M.003``` and ```OL__L1_.002```, respectively.
You don't need to know this names, if collection not specified, ThoMaS will assume I am interested in the operational collections.
See the complete list of currently supported satellite "collections" under ```collections.csv```.

3. I just want to obtain the S3 files (SatData), I am not interested in obtaining minifiles and 
I have my own scripts to compute the statistics of the extractions and the comparison with insitu.

4. I already cloned successfully the code into ```/home/myName/ThoMaS```

5. I already created successfully the thomas conda environment from the provided environment.yml, 
and activated this environment (```conda activate thomas```).

6. My EUMETSAT Data Store credentials are already stored at ```~/.eumdac_credentials.json```

7. I want everything related to the run to be stored at ```/home/myName/Gironde```

**Solution**:

1. Create the file ```latLonTimeRanges.csv``` containing my query lot/lon/times.
My file must look like:

Lat  | Lon  | time_start          | time_stop           
---  | ---  | ---                 | ---                  
45.6 | -1.6 | 2021-09-01T00:00:00 | 2021-09-05T23:59:59 

Store it at ```/home/myName/Gironde``` for convenience.

2. Create configuration file ```config_file.ini```. Store it at ```/home/myName/Gironde```.

```
[global]
path_output: /home/myName/Gironde
SetID: Gironde

[workflow]
workflow: SatData

[satellite]
satellite_path-to-SatData: /home/myName/Gironde/SatData
satellite_source: EUMETSATdataStore
satellite_collections: operational
satellite_levels: L1, L2
satellite_platforms: S3A, S3B
satellite_resolutions: FR
```

3. Run the code:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 2 (see ```examples/02_satellite_download_extraction_statistics_NASA_OBPG```):

#### Case 2 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Satellite extractions + minifiles + extraction statistics

- OBPG Aqua L2 products

- Run in mode "download_extract_delete" to save disk space

#### Case 2 description:

1. I want to repeat the run from case 1 but I am now interested in running the code for Aqua/MODIS 
(obtaining the matching data from OB.DAAC - OBPG, read [here](README.md/#running-the-code)).

2. I am short in disck space, so I want to run ThoMaS in download mode "download_extract_delete", as described 
[here](README_SatData.md)

3. I want to obtain the statistics of the extractions with this code. I am no longer interested in L1.

4. In particular, I want to test [EUMETSAT's standard](protocols/l2gen_L2_Aqua_MODIS/EUMETSAT_standard_L2) protocol
 and [Bailey and Werdell 2006](protocols/l2gen_L2_Aqua_MODIS/Bailey_and_Werdell_2006) protocol,
and I want to test several window sizes: 3x3, 5x5, 7x7.

**Solution**

1. My ```latLonTimeRanges.csv``` file is the same as before (naturally).

2. My configuration file ```config_file.ini``` must now look have some additional sections:

```
[global]
path_output: /home/myName/Gironde
SetID: Gironde

[workflow]
workflow: SatData, minifiles, EDB

[satellite]
satellite_path-to-SatData: /home/myName/Gironde/SatData
satellite_source: NASA_OBPG
satellite_download_option: download_extract_delete
satellite_platforms: Aqua
satellite_resolutions: FR

[minifiles]
minifiles_winSize: 7

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2, Bailey_and_Werdell_2006
EDB_winSizes: 3, 5, 7
```

NB: Since ```satellite_levels``` not specified in this example, ```L2``` will be taken by default.
Since ```satellite_collections``` not specified, ```operational``` will be taken by default.

3. Run the code in the exact same way as in Case 1:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 3 (see ```examples/03_custom_extraction_protocol```):

#### Case 3 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Satellite extractions + minifiles + extraction statistics

- Customized extraction protocol

#### Case 3 description:

1. I want to do the same as case 2 but for standard OLCI L2 products (EUMETSAT's standard processor is called "IPF"), 
but now I want to additionally test another extraction protocol.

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
    macropixel-screening: Rrs:flag_free_fraction<1, Rrs:cv{560.0}>15, chl:median>0.1
    ```

2. My configuration file ```config_file.ini``` must look exactly the same as in case 2,
 except that now:
 
```
[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2, myProtocol
```

4. Run the code in the exact same way as in Cases 1 and 2:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 4 (see ```examples/04_satellite_extractions_no_insitu_multiple_stations_1```):

#### Case 4 summary:

Run ThoMaS for:

- Single location

- Multiple time windows, same location

- Satellite extractions + minifiles + extraction statistics

- EUMETSAT standard protocol

#### Case 4 description:

1. I have another hypothetical in situ instrument measuring only at 10:30 UTC, again during the first five days of 
September 2021, so I am only interested in data acquired around this time (with a tolerance of +/- 3 hours) on each day.

2. I wish to acquire the satellite data, extract minifiles and run extractions with window sizes 3x3, 5x5 and 7x7, 
exactly the same as in case 2. I'm not interested in ingesting my insitu data in ThoMaS.

**Solution**

1. My ```latLonTimeRanges.csv``` file should now look like:

    Lat  | Lon  |      time_start    |      time_stop    
    ---  | ---  |         ---        |         ---
    45.6 | -1.6 |2021-09-01T07:30:00 | 2021-09-01T13:30:00
    45.6 | -1.6 |2021-09-02T07:30:00 | 2021-09-02T13:30:00
    45.6 | -1.6 |2021-09-03T07:30:00 | 2021-09-03T13:30:00
    45.6 | -1.6 |2021-09-04T07:30:00 | 2021-09-04T13:30:00
    45.6 | -1.6 |2021-09-05T07:30:00 | 2021-09-05T13:30:00

2. My configuration file ```config_file.ini``` must look exactly the same as in case 2:
 
3. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 5 (see ```examples/05_satellite_extractions_no_insitu_multiple_stations_2```):

#### Case 5 summary:

Run ThoMaS for:

- Single location

- Multiple time windows and location

- Satellite extractions + minifiles + extraction statistics

- EUMETSAT standard protocol

#### Case 5 description:

Same as case 4, but now my instrument is on a buoy that is drifting...

**Solution**

1. Create a separate file ```latLonTimeRanges.csv``` and store it under ```/home/myName/Gironde```:

    StationID  | Lat  | Lon  | time_start          | time_stop
    ---        | ---  | ---  | ---                 | ---
    Gironde1   | 45.6 | -1.6 | 2021-09-01T07:30:00 | 2021-09-01T13:30:00
    Gironde2   | 45.7 | -1.7 | 2021-09-02T07:30:00 | 2021-09-02T13:30:00
    Gironde3   | 45.8 | -1.8 | 2021-09-03T07:30:00 | 2021-09-03T13:30:00
    Gironde4   | 45.9 | -1.9 | 2021-09-04T07:30:00 | 2021-09-04T13:30:00
    Gironde5   | 46.0 | -2.0 | 2021-09-05T07:30:00 | 2021-09-05T13:30:00
    
2. My configuration file ```config_file.ini``` must look exactly the same as in case 2:

3. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 6 (see ```examples/06_full_matchup_workflow_MOBY_SeaBASS```):

#### Case 6 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 6 description:

1. I have prepared a set of hyperspectral Rrs insitu measurements from [MOBY](https://mlml.sjsu.edu/moby/)
 in SeaBASS format not corrected for BRDF effects. It is stored under ```/examples/example6/MOBY/MOBY_OCDB.csv```.
 
2. I wish to get matchups between this MOBY subset and S3A/OLCI standard FR Level 2 SatData, 

    - using the standard extraction protocol from EUMETSAT, 
    
    - an extraction window of 3x3,
    
    - an insitu-satellite time difference threshold of 1 hour (3600 seconds).
    
    - to propagate - if existent - "uncertainties" in insitu and/or satellite data to the performance metrics by
    running Monte-Carlo simulations.
    
        - NB: For the moment, the "uncertainty" in the satellite data is usually taken as the standard deviation of the 
        set of valid macropixels.
    
3. I am not interested in getting ancillary data from ECMWF corresponding to the insitu data.
    
4. I want to apply the Morel, Antoine and Gentili 2002 BRDF correction to both satellite and insitu. 
    
5. I may have several insitu measurements corresponding to one single SatData within the time window that
        I selected, but I wish to keep only the closest in time with the satellite overpass.

6. I wish:

- SatData to be stored at ```/home/myName/MOBY/SatData```

- all the other outputs (IDB, minifiles, EDB, MDB, etc.) to be stored at ```/home/myName/MOBY```

**Solution**

1. My ```config_file.ini``` must be as follows:

```
[global]
path_output: /home/myName/MOBY
SetID: MOBY

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[insitu]
insitu_input: home/myName/MOBY/MOBY_OCDB.csv
insitu_satelliteTimeToleranceSeconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/MOBY/SatData
satellite_source: EUMETSATdataStore
satellite_platforms: S3A
satellite_resolutions: FR
satellite_BRDF: M02

[minifiles]
minifiles_winSize: 5

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2
EDB_winSizes: 5

[MDB]
MDB_time-interpolation: insitu2satellite_NN
MDB_stats_plots: True
MDB_stats_MonteCarlo: 100
MDB_stats_protocol: EUMETSAT_standard_L2

```

NB: When running the ```insitu``` step, ThoMaS will determine the lat-lon and time ranges
consistent with my insitu input and create the ```latLonTimeRanges.csv``` file automatically.

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/MOBY/config_file.ini
```

### Example case 7 (see ```examples/07_full_matchup_workflow_AERONETOC_SeaBASS```):

#### Case 7 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 7 description:

1. Run ThoMaS using the same conditions of case 6 but now with a subset of AERONET-OC data belonging to the Venise 
station (PI Giuseppe Zibordi), stored in a OCDB/SeaBASS-compatible file in my local system.

**Solution**

1. My ```config_file.ini``` must look exactly the same as in case 6, but now I should change the ```SetID``` 
and the paths to give them a more meaningful name, e.g.

```
[global]
path_output: /home/myName/Venise
SetID: Venise

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[insitu]
insitu_input: home/myName/Venise/Venise_OCDB.csv

...
```

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Venise/config_file.ini
```

### Example case 8 (see ```examples/08_full_matchup_workflow_AERONETOC_from_source```):

#### Case 8 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- download insitu data from AERONET-OC station Venise and convert to SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 8 description:

1. Run ThoMaS using the same conditions of case 7 but now with a subset of AERONET-OC data belonging to the Soceongcho 
station (PI Young-Je Park) during March 2021, but

2. I wish to download and convert it to SeaBASS file using ThoMaS' 'AERONET-OC to OCDB converter'.

3. I am interested only in using AERONET-OC data of quality level 2.0, and belonging to the year 2021 onwards.

**Solution**

1. My ```config_file.ini``` shall look the same as in Case 7 but now and ```[AERONETOC]```
section must be added to specify the required dataset that I wish to download and convert.
Please read [this](README_insitu.md/#aeronet-oc-converter) for more details.

```
[global]
path_output: /home/myName/Socheongcho
SetID: Socheongcho

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[AERONETOC]
AERONETOC_pathNative: /home/myName/Socheongcho/AERONETOC_native
AERONETOC_dateStart: 2021-03-01T00:00:00
AERONETOC_dateEnd: 2021-04-01T00:00:00
AERONETOC_dataLevel: 2
AERONETOC_station: Socheongcho

[insitu]
insitu_data2OCDBfile: AERONETOC
insitu_input: /home/myName/Socheongcho/Socheongcho_OCDB.csv
insitu_satelliteTimeToleranceSeconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

...
```

2. Now run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Socheongcho/config_file.ini
```

#### Case 9 description:

1. Run ThoMaS using the same conditions of case 8 but now with a subset of AERONET-OC data belonging to the Casablanca_Platform 
station (PI Marco Talone and Frederic Melin) during March-July 2024, and matching with l2gen-processed NOAA-20/VIIRS and PACE/OCI data.

2. I am interested only in using AERONET-OC data of quality level 1.5.

**Solution**

1. My ```config_file.ini``` shall look very similar to Case 8, try to understand if you understand the differences

```
[global]
path_output: /home/myName/Casablanca_Platform
SetID: Casablanca_Platform

[worflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[AERONETOC]
AERONETOC_pathNative: /home/myName/Casablanca_Platform/AERONETOC_native
AERONETOC_dateStart: 2024-03-01T00:00:00
AERONETOC_dateEnd: 2024-08-01T00:00:00
AERONETOC_dataLevel: 1.5
AERONETOC_station: Casablanca_Platform

[insitu]
insitu_data2OCDBfile: AERONETOC
insitu_input: /home/myName/Casablanca_Platform/Casablanca_Platform.sb
insitu_satelliteTimeToleranceSeconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/Casablanca_Platform/SatData
satellite_source: NASA_OBPG
satellite_platforms: PACE, NOAA-20
satellite_resolutions: FR
satellite_BRDF: M02

[minifiles]
minifiles_winSize: 5

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2, Bailey_and_Werdell_2006
EDB_winSizes: 3, 5

[MDB]
MDB_time-interpolation: insitu2satellite_NN
MDB_stats_plots: True
MDB_stats_protocol: EUMETSAT_standard_L2
```

2. Now run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Casablanca_Platform/config_file.ini
```
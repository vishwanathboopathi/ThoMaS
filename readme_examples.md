# Examples

### Example case 1 (see ```examples/readme_case1```)

#### Case 1 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Only satellite extractions

#### Case 1 description:

1. I want to download Sen-3 data from the outer Gironde estuary at location (45.6N, 1.6W), where I deployed an 
in situ instrument measuring continuously during the first 5 days of September 2021.

2. I want data from both S3A and S3B, and both L1 and L2 of the recent collection. Only full resolution (FR).

3. I just want to obtain the S3 files (SatData), I am not interested in obtaining minifiles and 
I have my own scripts to compute the statistics of the extractions and the comparison with insitu.

4. I already cloned successfully the code into ```/home/myName/ThoMaS```

5. I already created successfully the thomas conda environment from the provided environment.yml, 
and activated this environment (```conda activate ThoMaS```).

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

3. Run the code:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 2 (see ```examples/readme_case2```):

#### Case 2 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Satellite extractions + minifiles + extraction statistics

#### Case description:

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
    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/Gironde
    
    [workflow]
    workflow: SatData, minifiles, EDB
    
    [minifiles]
    minifiles_winSize: 7
    
    [EDB]
    EDB_protocols_L2: EUMETSAT_standard_L2
    EDB_winSizes: 3, 5, 7
    ```

3. Run the code in the exact same way as in Case 1:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 3 (see ```examples/readme_case3```):

#### Case 3 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Satellite extractions + minifiles + extraction statistics

- Customized extraction protocol

#### Case 3 description:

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

        NB: ```path_to_timeRanges``` replaces ```time_start``` and ```time_stop```

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2:
 
4. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 5 (see ```examples/readme_case5```):

#### Case 5 summary:

Run ThoMaS for:

- Single location

- Multiple time windows and location

- Satellite extractions + minifiles + extraction statistics

- EUMETSAT standard protocol

#### Case 5 description:

Same as case 4, but now your instrument is on a buoy that is drifting North-West...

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

        NB: ```path_to_latLonTimeRanges``` replaces 
        ```Lat```, ```Lon```, ```time_start``` and ```time_stop```

3. Your configuration file ```config_file.ini``` must look exactly the same as in case 2:

4. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 6 (see ```examples/readme_case6```):

#### Case 6 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 6 description:

1. You have a prepared a set of hyperspectral Rrs insitu measurements from [MOBY](https://mlml.sjsu.edu/moby/)
 in SeaBASS format not corrected for BRDF effects.
 
2. You wish to get matchups between this MOBY subset and S3A/OLCI standard FR Level 2 SatData, 

    - from the current collection ```OL__L2M.003```

    - using the standard extraction protocol from EUMETSAT, 
    
    - an extraction window of 3x3,
    
    - an insitu-satellite time difference threshold of 1 hour (3600 seconds).
    
3. You are not interested in getting ancillary data from ECMWF corresponding to the insitu data.
    
4. You want to apply the Morel, Antoine and Gentili 2002 BRDF correction to both satellite and insitu. 
    
5. You may have several insitu measurements corresponding to one single SatData within the time window that
        you selected, but you wish to keep only the closest in time with the satellite overpass.


**Solution**

1. Your ```config_file.ini``` must be as follows:

    ```
    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/MOBY
    SetID: MOBY
    
    [insitu]
    insitu_input: home/myName/MOBY/MOBY_OCDB.csv
    insitu_satelliteTimeToleranceSeconds: 3600
    insitu_getAncillary: False
    insitu_BRDF: M02
    
    [satellite]
    satellite_path-to-SatData: /home/myName/MOBY/SatData
    satellite_source: EUMETSATdataStore
    satellite_collections: OL__L2M.003
    satellite_platforms: S3A
    satellite_resolutions: FR
    satellite_BRDF: M02
    
    [workflow]
    workflow: insitu, SatData, minifiles, EDB, MDB
    
    [minifiles]
    minifiles_winSize: 5
    
    [EDB]
    EDB_protocols_L2: EUMETSAT_standard_L2
    EDB_winSizes: 5
    
    [MDB]
    MDB_time-interpolation: insitu2satellite_NN
    MDB_stats_plots: True
    MDB_stats_protocol: EUMETSAT_standard_L2
    
    ```

    NB: When running the ```insitu``` step, ThoMaS will determine the lat-lon and time ranges
    consistent with your insitu input and create the ```satellite_datasets.csv``` file automatically
    based on your inputs in the ```[satellite]``` section.

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/MOBY/config_file.ini
```

### Example case 7 (see ```examples/readme_case7```):

#### Case 7 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 7 description:

1. Run ThoMaS using the same conditions of case 6 but now with a subset of AERONET-OC data belonging to the Venise 
station (PI Giuseppe Zibordi), stored in a OCDB/SeaBASS-compatible file in your local system.

**Solution**

1. Your ```config_file.ini``` must look exactly the same as in case 6, but now you should change the ```SetID```, e.g.

    ```
    [global]
    path_CODE_HOME: /home/myName/ThoMaS
    path_output: /home/myName/Venise
    SetID: Venise
    
    [insitu]
    insitu_input: home/myName/Venise/Venise_OCDB.csv
    
    ...
    ```

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Venise/config_file.ini
```

### Example case 8 (see ```examples/readme_case8```):

#### Case 8 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- download insitu data from AERONET-OC station Venise and convert to SeaBASS/OCDB format

- apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/)

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 8 description:

1. Run ThoMaS using the same conditions of case 7 but now with a subset of AERONET-OC data belonging to the Venise 
station (PI Giuseppe Zibordi), but

2. downloaded and converted to SeaBASS file using ThoMaS 'AERONET-OC to OCDB converter'.

3. You are interested only in using AERONET-OC data of quality level 2.0, and belonging to the year 2021 onwards.

**Solution**

1. Your ```config_file.ini``` shall look the same as in Case 7 but now and ```[AERONETOC]```
section must be added to specify the required dataset that you wish to download and convert.
Please read [this](readme_insitu.md/#aeronet-oc-converter) for more details.

```
[global]
path_CODE_HOME: /home/myName/EDB
path_output: /home/myName/Venise
SetID: Venise

[AERONETOC]
AERONETOC_pathRaw: /home/myName/AERONETOC_raw
AERONETOC_dateStart: 2021-01-01T00:00:00
AERONETOC_dataQuality: 2
AERONETOC_station: Venise

[insitu]
insitu_data2OCDBfile: AERONETOC
insitu_input: /home/myName/Venise/Venise_OCDB.csv
insitu_satelliteTimeToleranceSeconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

...
```

2. Now run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Venise/config_file.ini
```
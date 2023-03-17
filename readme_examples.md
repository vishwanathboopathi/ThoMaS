# Examples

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

# Examples

### Example case 1 (see ```examples/01_only_satellite_downloads```)

#### Case 1 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Only satellite downloads

#### Case 1 description:

1. I want to download Sen-3/OLCI and Aqua/MODIS data from the outer Gironde
estuary at location (45.6N, 1.6W), where I deployed an in situ instrument
measuring continuously during the first 5 days of September 2021.

2. I want EUMETSAT Sen-3/OLCI data from both platforms A and B, and both L1 and L2 and l2gen MODIS/Aqua of the current 
operational processing. Only full resolution (FR).

3. I just want to obtain the S3 and Aqua files (SatData), I am not interested in obtaining minifiles and 
I have my own scripts to compute the statistics of the extractions and the comparison with insitu.

4. I already cloned successfully the code into ```/home/myName/ThoMaS```

5. I already created successfully the thomas conda environment from the provided ```environment.yml```, 
and activated this environment (```conda activate thomas```).

6. My EUMETSAT Data Store credentials are already stored at ```~/.eumdac/credentials``` and my Earth Data Access
credentials stored at ```~/.netrc```.

8. I want everything related to the run to be stored at ```/home/myName/Gironde```

**Solution**:

1. Create the file ```latLonTimeRanges_Gironde.csv``` containing my query lot/lon/times.
My file must look like:

| Lat   | Lon   | time_start          | time_stop            |
|-------|-------|---------------------|----------------------|
|  45.6 | -1.6  | 2021-09-01T00:00:00 | 2021-09-05T23:59:59  |

Store it at ```/home/myName/Gironde``` for convenience.

- The file ```latLonTimeRanges_Gironde.csv``` must be created only because this example skips the ```insitu``` step. 
If ```insitu``` step were executed, this file will be an output of this step, taking the Lat/Lon values reported in the
inputted SeaBASS insitu file, and ```time_start``` and ```time_stop``` taken from ```date``` and ```time``` in SeaBASS 
&plusmn; the time difference tolerance defined in the ThoMaS' configuration file 
(see [example 06](README_examples.md/#case-6-summary)).

2. Create configuration file ```config_file.ini```. Store it at ```/home/myName/Gironde```.

```
[global]
path_output: /home/myName/Gironde
SetID: Gironde

[workflow]
workflow: SatData

[satellite]
satellite_path-to-SatData: /home/myName/Gironde/SatData
satellite_source: online
satellite_collections: operational
satellite_levels: L1, L2
satellite_platforms: S3A, S3B, Aqua
satellite_resolutions: FR
```

3. Run the code:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 2 (see ```examples/02_satellite_download_extraction_statistics```):

#### Case 2 summary: 

Run ThoMaS for:

- Single location

- Single time window

- Satellite extractions + minifiles + extraction statistics

- EUMETSAT OLCI and OBPG MODIS/Aqua L2 products

- Run in mode "download_extract_delete" to save disk space, i.e. deleting the full satellite image files once 
mathing windows are extracted.

#### Case 2 description:

1. I want to repeat the run from case 1, but I am short in disk space, so I want to run ThoMaS in download mode 

2. "download_extract_delete", as described [here](README_SatData.md)

3. I want to obtain the statistics of the extractions with this code. I am no longer interested in L1.

4. In particular, I want to test [EUMETSAT's standard](protocols/IPF_L2_S3A_OLCI/EUMETSAT_standard_L2) protocol
 and [Bailey and Werdell 2006](protocols/IPF_L2_S3A_OLCI/Bailey_and_Werdell_2006) protocol,
and I want to test several window sizes: 3x3, 5x5, 7x7.

**Solution**

1. My ```latLonTimeRanges_Gironde.csv``` file is the same as before (naturally, since this hasn't changed).

2. My configuration file ```config_file.ini``` must now have some additional sections:

```
[global]
path_output: /home/myName/Gironde
SetID: Gironde

[workflow]
workflow: SatData, minifiles, EDB

[satellite]
satellite_path-to-SatData: /home/myName/Gironde/SatData
satellite_source: online
satellite_download_option: download_extract_delete
satellite_platforms: S3A, S3B, Aqua
satellite_resolutions: FR

[minifiles]
minifiles_winSize: 7

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2, Bailey_and_Werdell_2006
EDB_winSizes: 3, 5, 7
```

- Comments:

  - Since ```satellite_levels``` not specified in this example, ```L2``` will be taken by default.

  - Since ```satellite_collections``` not specified, ```operational``` will be taken by default.

  - Remember that the pixel window over which the extractions statistics are computed is determined by ```EDB_winSizes```,
  and not ```minifiles_winSize```. In the above configuration statistics will be derived for windows of sizes
  3x3, 5x5 and 7x7.

  - ```minifiles_winSize``` is set to 7 because it must contain at least all the queried window sizes in the Extration 
    Data Base step. 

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

1. I want to do the same as case 2 but for standard OLCI L2 products, but now I want to additionally test a custom 
extraction protocol.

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
...
[satellite]
satellite_platforms: S3A, S3B

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2, myProtocol
...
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
exactly the same as in case 2. I'm not interested in processing my insitu data with ThoMaS.

**Solution**

1. My ```latLonTimeRanges_Gironde.csv``` file should now look like:

    Lat  | Lon  |      time_start    |      time_stop    
    ---  | ---  |         ---        |         ---
    45.6 | -1.6 |2021-09-01T07:30:00 | 2021-09-01T13:30:00
    45.6 | -1.6 |2021-09-02T07:30:00 | 2021-09-02T13:30:00
    45.6 | -1.6 |2021-09-03T07:30:00 | 2021-09-03T13:30:00
    45.6 | -1.6 |2021-09-04T07:30:00 | 2021-09-04T13:30:00
    45.6 | -1.6 |2021-09-05T07:30:00 | 2021-09-05T13:30:00

2. My configuration file ```config_file.ini``` must look exactly the same as in case 3, excluding the extraction 
protocol ```myProtocol```.
 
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

1. Create a separate file ```latLonTimeRanges_Gironde.csv``` and store it under ```/home/myName/Gironde```:

| StationID  | Lat  | Lon  | time_start          | time_stop           |
|------------|------|------|---------------------|---------------------| 
| Gironde1   | 45.6 | -1.6 | 2021-09-01T07:30:00 | 2021-09-01T13:30:00 |
| Gironde2   | 45.7 | -1.7 | 2021-09-02T07:30:00 | 2021-09-02T13:30:00 |
| Gironde3   | 45.8 | -1.8 | 2021-09-03T07:30:00 | 2021-09-03T13:30:00 |
| Gironde4   | 45.9 | -1.9 | 2021-09-04T07:30:00 | 2021-09-04T13:30:00 |
| Gironde5   | 46.0 | -2.0 | 2021-09-05T07:30:00 | 2021-09-05T13:30:00 |
    
2. My configuration file ```config_file.ini``` must look exactly the same as in case 4:

3. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Gironde/config_file.ini
```

### Example case 6 (see ```examples/06_full_matchup_workflow_MOBY_SeaBASS```):

#### Case 6 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + match-up statistics

- insitu data already available in SeaBASS/OCDB format

- EUMETSAT standard protocol for extractions and for insitu-satellite matchups

#### Case 6 description:

1. I have prepared a set of hyperspectral Rrs insitu measurements from [MOBY](https://mlml.sjsu.edu/moby/)
 in SeaBASS format not corrected for BRDF effects. It is stored under ```/examples/example6/MOBY/MOBY_OCDB.sb```.
 
2. I wish to get matchups between this MOBY subset and S3A/OLCI standard FR Level 2 SatData, 

    - using the standard extraction protocol from EUMETSAT, 
    
    - an extraction window of 3x3,
    
    - an insitu-satellite time difference threshold of 1 hour (3600 seconds).
    
    - to propagate - if existent - "uncertainties" in insitu and/or satellite data to the performance metrics by
    running Monte-Carlo simulations.
    
        - NB: For the moment, the "uncertainty" in the satellite data is usually taken as the standard deviation of the 
        set of valid macropixels.
    
3. I am not interested in getting ancillary data from ECMWF corresponding to the insitu data.
    
4. I want to apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/) BRDF correction to both satellite and insitu.
    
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
insitu_input: home/myName/MOBY/MOBY_OCDB.sb
insitu_satellite_time_tolerance_seconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/MOBY/SatData
satellite_source: online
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
consistent with my insitu input and create the ```latLonTimeRanges_MOBY.csv``` file as an intermediate output of the insitu step.

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/MOBY/config_file.ini
```

### Example case 7 (see ```examples/07_full_matchup_workflow_AERONET_OC_SeaBASS```):

#### Case 7 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in SeaBASS/OCDB format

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
insitu_input: home/myName/Venise/Venise_OCDB.sb

...
```

2. Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Venise/config_file.ini
```

### Example case 8 (see ```examples/08_full_matchup_workflow_AERONET_OC_from_source```):

#### Case 8 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- download insitu data from AERONET-OC station Soceongcho and convert to SeaBASS/OCDB format

- EUMETSAT standard protocol for extractions and for insitu-extraction comparison.

#### Case 8 description:

1. Run ThoMaS using the same conditions of case 7 but now with a subset of AERONET-OC data belonging to the Soceongcho 
station (PI Young-Je Park) during March 2021, but

2. I wish to download and convert it to SeaBASS/OCDB file using ThoMaS' 'AERONET-OC to OCDB converter'.

3. I am interested only in using AERONET-OC data of quality level 2.0, and belonging to the year 2021 onwards.

**Solution**

1. My ```config_file.ini``` shall look the same as in Case 7 but now an ```[AERONETOC]```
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
insitu_input: /home/myName/Socheongcho/Socheongcho_OCDB.sb
insitu_satellite_time_tolerance_seconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

...
```

2. Now run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Socheongcho/config_file.ini
```
### Example case 9 (see ```examples/09_full_matchup_workflow_AERONET_OC_Casablanca_PACE_VIIRS```):

#### Case 9 description:

1. Run ThoMaS using the same conditions of case 8 but now with a subset of AERONET-OC data belonging to the Casablanca_Platform 
station (PI Marco Talone and Frederic Melin) during March-July 2024, and matching with EUMETSAT-processed OLCI A&B and
l2gen-processed NOAA-20/VIIRS and PACE/OCI data.

2. I am interested in using AERONET-OC data of quality level 1.5.

3. I want to test the impact on matchups by using window sizes 3x3 and 5x5 and by using different extraction protocols:
[EUMETSAT's standard](protocols/l2gen_L2_PACE_OCI/EUMETSAT_standard_L2) protocol
 and [Bailey and Werdell 2006](protocols/l2gen_L2_PACE_OCI/Bailey_and_Werdell_2006) protocol.

**Solution**

1. My ```config_file.ini``` shall look very similar to Case 8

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
insitu_satellite_time_tolerance_seconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/Casablanca_Platform/SatData
satellite_source: online
satellite_platforms: S3A, S3B, PACE, NOAA-20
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
MDB_stats_MonteCarlo: 100
MDB_stats_protocol: EUMETSAT_standard_L2
```

2. Now run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Casablanca_Platform/config_file.ini
```

### Example case 10 (see ```examples/10_full_matchup_workflow_merge_SeaBASS_files```):

#### Case 10 summary:

Run ThoMaS for:

- full matchup exercise: satellite extractions + minifiles + extraction statistics + matchup statistics

- insitu data already available in several SeaBASS files. I wish to assess the statistics of the merged insitu dataset.

- EUMETSAT standard protocol for extractions and for insitu-satellite matchups.

#### Case 10 description:

1. I have 3 separate SeaBASS files of Rrs insitu measurement datasets from the 3 AERONET-OC sites of examples 7, 8 and 9, 
corresponding to AERONET-OC stations Venise, Socheongcho and Casablanca Platform.
I want to derive the matchup statistic of a merged dataset. In this case I will combine the differet SeaBASS files into 
a single Insitu Data Base (IDB) file (described [here](README_insitu.md/#step-insitu-expected-outputs))) and derive the
statistics for this single merged set (see next example to get site-by-site statistics and plots as well).

- The files for this example are those SeaBASS files provided in (or derived from) examples 7, 8 and 9.
 
3. I wish to get matchups between the merged insitu dataset and S3A/OLCI standard FR Level 2 SatData, 

    - using the standard extraction protocol from EUMETSAT, 
    
    - an extraction window of 3x3,
    
    - an insitu-satellite time difference threshold of 1 hour (3600 seconds).
    
    - to propagate - if existent - "uncertainties" in insitu and/or satellite data to the performance metrics by
    running Monte-Carlo simulations.
    
        - NB: For the moment, the "uncertainty" in the satellite data is usually taken as the standard deviation of the 
        set of valid macropixels.
    
4. I am not interested in getting ancillary data from ECMWF corresponding to the insitu data.
    
5. I want to apply [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/) BRDF correction to both satellite and insitu.
    
6. I may have several insitu measurements corresponding to one single SatData within the time window that
        I selected, but I wish to keep only the closest in time with the satellite overpass.

7. I wish:

- SatData to be stored at ```/home/myName/Venise_Socheongcho_Casablanca/SatData```

- all the other outputs (IDB, minifiles, EDB, MDB, etc.) to be stored at ```/home/myName/Venise_Socheongcho_Casablanca```

**Solution**

1. My ```config_file.ini``` must be as follows:

```
[global]
path_output: /home/myName/Venise_Socheongcho_Casablanca
SetID: V_S_C

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[insitu]
insitu_input: Venise_OCDB.sb, Socheongcho_OCDB.sb, Casablanca_Platform_OCDB.sb
insitu_satellite_time_tolerance_seconds: 3600
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/Merged_AERONETOC/SatData
satellite_source: online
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

Comments:
- Full path must be provided only if file stored out of path_output (this example assumes that these
- Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Venise_Socheongcho_Casablanca/config_file.ini
```

### Example case 11 (see ```examples/11_batch_run_group_and_global_statistics```):

#### Case 11 summary:

Run ThoMaS for:

- full matchup exercise for different in situ files from single configuration file (with both global and site-specific configuration parameters).
- matchup results both produced globally and by user-defined groups.

#### Case 11 description:

1. I am considering to reproduce the match-up dataset used for the 
[Zibordi et al. 2022](https://www.sciencedirect.com/science/article/pii/S0034425722000256#f0010) paper  
"Assessment of OLCI-A and OLCI-B radiometric data products across European Seas".
2. In this paper, the authors considered several AERONET-OC stations grouped into three optical classes:
   1. **Oligotrophic-mesotrophic**: Data from the Casablanca Platform (CPL) were considered.
   2. **Optically-complex**: Data from Acqua Alta Oceanographic Tower (AAOT), Gloria (GLR), Galata (GLT) and Section-7 (ST7) were considered.
   3. **Optically-complex-CDOM-dominated**: Data from Gustav Dalen (GDLT), Irbe Lighthouse (ILT), Helsinki Lighthouse (HLT) were considered.
3. The considered remote sensors are OLCI-A, OLCI-B in the operational Collection-3 and VIIRS-SuomiNPP.
4. The time ranges, data quality, and other sources are detailed in Table 1 of Zibordi et al. 2021, reproduced here:

**Table 1, reproduced from [Zibordi et al. 2022](https://www.sciencedirect.com/science/article/pii/S0034425722000256#f0010)**.

| In-situ/Remote Sensor  | AERONET-OC official name | Water type               | Start      | Stop       | Level | Version          | Source             |
|------------------------|--------------------------|--------------------------|------------|------------|-------|------------------| -------------------|
| CPL                    | Casablanca_Platform      | Oligotrophic-mesotrophic | 02-04-2019 | 15-04-2021 | 1.5   | Version-3        | NASA/AERONET-OC    |
| AAOT                   | AAOT                     | Optically-complex        | 04-10-2017 | 15-09-2020 | 2.0   | Version-3        | NASA/AERONET-OC    |
| GLR                    | Gloria                   | Optically-complex        | 16-03-2018 | 06-08-2019 | 2.0   | Version-3        | NASA/AERONET-OC    |
| GLT                    | Galata_Platform          | Optically-complex        | 10-11-2018 | 21-10-2020 | 2.0   | Version-3        | NASA/AERONET-OC    |
| ST7                    | Section-7_Platform       | Optically-complex        | 27-08-2019 | 15-03-2021 | 1.5   | Version-3        | NASA/AERONET-OC    |
| GDLT                   | Gustav_Dalen_Tower       | CDOM-dominated           | 04-05-2018 | 11-09-2020 | 2.0   | Version-3        | NASA/AERONET-OC    |
| HLT                    | Helsinki_Lighthouse      | CDOM-dominated           | 18-06-2019 | 04-09-2019 | 2.0   | Version-3        | NASA/AERONET-OC    |
| ILT                    | Irbe_Lighthouse          | CDOM-dominated           | 24-07-2018 | 20-07-2020 | 2.0   | Version-3        | NASA/AERONET-OC    |
| OLCI-A                 | -                        | -                        | 26-04-2016 | 15-03-2021 | 2     | OL_L2M.003.01    | EUMETSAT           |
| OLCI-B                 | -                        | -                        | 15-05-2018 | 15-03-2021 | 2     | OL_L2M.003.01    | EUMETSAT           |
| VIIRS-S                | -                        | -                        | 06-01-2012 | 30-06-2020 | 2     | R2018            | NASA/OB.DAAC       |

6. The authors applied [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/) BRDF correction to both satellite and insitu.
7. The authors used a window size of 3x3 and a time tolerance of 2 hours.
8. I wish to apply the [EUMETSAT's standard](protocols/IPF_L2_S3A_OLCI/EUMETSAT_standard_L2) protocol (different from the protocol applied by the authors).
9. I want to consider the L2 remote sensing data "operational at the time of my run", i.e. not necessarily
for the processing baseline considered in the paper. I want to consider the full available time range of the space missions.

**Solution**

My ```config_file.ini``` will look a bit different from the previous ones:

```
[global]
path_output: /home/myName/Merged_AERONETOC

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[AERONETOC]
AERONETOC_pathNative: /home/myName/Merged_AERONETOC/AERONET_OC_Native

[insitu]
insitu_data2OCDBfile: AERONETOC
insitu_satellite_time_tolerance_seconds: 7200
insitu_getAncillary: False
insitu_BRDF: M02

[satellite]
satellite_path-to-SatData: /home/myName/Merged_AERONETOC/SatData
satellite_source: online
satellite_platforms: S3A, S3B
satellite_resolutions: FR
satellite_BRDF: M02

[minifiles]
minifiles_winSize: 3

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2
EDB_winSizes: 3

[MDB]
MDB_time-interpolation: insitu2satellite_NN
MDB_stats_plots: True
MDB_stats_MonteCarlo: 100
MDB_stats_protocol: EUMETSAT_standard_L2
MDB_merge_path: /home/myName/Merged_AERONETOC/MDB_merged

##################### Group: Oligotrophic-mesotrophic #########################

[SetID:CPL]
AERONETOC_station: Casablanca_Platform
AERONETOC_dateStart: 02-04-2019T00:00:00
AERONETOC_dateEnd: 15-04-2021T23:59:59
AERONETOC_dataLevel: 1.5
insitu_input: Casablanca_Platform.sb
MDB_merge_group: Oligotrophic_Mesotrophic

##################### Group: Optically-complex ################################

[SetID:AAOT]
AERONETOC_station: AAOT
AERONETOC_dateStart: 04-10-2017T00:00:00
AERONETOC_dateEnd: 15-09-2020T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: AAOT.sb
MDB_merge_group: Optically_Complex

[SetID:GLR]
AERONETOC_station: Gloria
AERONETOC_dateStart: 16-03-2018T00:00:00
AERONETOC_dateEnd: 06-08-2019T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: Gloria.sb
MDB_merge_group: Optically_Complex

[SetID:GLT]
AERONETOC_station: Galata_Platform
AERONETOC_dateStart: 10-11-2018T00:00:00
AERONETOC_dateEnd: 21-10-2020T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: Galata_Platform.sb
MDB_merge_group: Optically_Complex

[SetID:ST7]
AERONETOC_station: Section-7_Platform
AERONETOC_dateStart: 27-08-2019T00:00:00
AERONETOC_dateEnd: 15-03-2021T23:59:59
AERONETOC_dataLevel: 1.5
insitu_input: Section-7_Platform.sb
MDB_merge_group: Optically_Complex

##################### Group: Optically-complex-CDOM-dominated #################

[SetID:GDLT]
AERONETOC_station: Gustav_Dalen_Tower
AERONETOC_dateStart: 04-05-2018T00:00:00
AERONETOC_dateEnd: 11-09-2020T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: Gustav_Dalen_Tower.sb
MDB_merge_group: CDOM_dominated

[SetID:HLT]
AERONETOC_station: Helsinki_Lighthouse
AERONETOC_dateStart: 18-06-2019T00:00:00
AERONETOC_dateEnd: 04-09-2019T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: Helsinki_Lighthouse.sb
MDB_merge_group: CDOM_dominated

[SetID:ILT]
AERONETOC_station: Irbe_Lighthouse
AERONETOC_dateStart: 24-07-2018T00:00:00
AERONETOC_dateEnd: 20-07-2020T23:59:59
AERONETOC_dataLevel: 2.0
insitu_input: Irbe_Lighthouse.sb
MDB_merge_group: CDOM_dominated
```

Comments:
- All parameters that are shared among the runs must by defined in the standard config sections. The set-specific parameters
must be defined in dedicated sections entitled ```[SetID:<Name od the set>]```.
- The parameters in the set-specific sections overwrite those defined in the globally-applicable sections.
- ThoMaS will define a separate run for each set. a final merge step will be determined according to the "MBD_merge" parameters:
  - The parameter ```MDB_merge_group``` indicate how to combine the different sets.
  - The parameter ```MDB_merge_path``` 
  indicates where the tables, netCDFs and plots summarising the results will be stored.
- Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/Sites_A_and_B/config_file.ini
```


### Example case 12 (see ```examples/12_batch_run_AAOT_AERONET_HYPERNETS```):

#### Case 12 summary:

Run ThoMaS for:

- The three radiometric systems operating at Acqua Alta Oceanographic Tower: WATER-HYPERNET HYPSTAR, WATER-HYPERNET PANTHYR and AERONET-OC. 
- full matchup exercise with Sentinel 3 A, B, VIIRS NOAA-20, VIIRS Suomi-NPP, PACE OCI (operational atmospheric corrections)

#### Case 12 description:

- Please note: HYPERNETS Dataset must be downloaded manually to your local environment.
  - Create an account and log in to the [WATERHYPERNET official SFTP](https://ftp.waterhypernet.org/web/client/login?next=%2Fweb%2Fclient%2Ffiles%3Fpath%3D%252Fwaterhypernet%26_%3D1763542849).
  - Select your stations of interest and download. ThoMaS will unzip the file and transform the insitu data to a SeaBASS format readable to ThoMaS.

- The following config file can be used to run your three sets:

```
[global]
path_output: /home/myName/WATERHYPERNET_VEIT

[workflow]
workflow: insitu, SatData, minifiles, EDB, MDB

[AERONETOC]
AERONETOC_pathNative: /home/myName/AERONET_NATIVE
AERONETOC_dataLevel: 2

[WHYPERNET]
WHYPERNET_pathNative: /home/myName/WATERHYPERNET_VEIT/datauserXY-download.zip
WHYPERNET_NIR_similarity_spectrum: False

[insitu]
insitu_satellite_time_tolerance_seconds: 7200
insitu_BRDF: O25

[satellite]
satellite_source: online
satellite_collections: operational
satellite_path-to-SatData: /home/myName/WATERHYPERNET_VEIT/SatData/
satellite_levels: L2
satellite_platforms: S3A, S3B, Suomi-NPP, NOAA-20, PACE
satellite_resolutions: FR
satellite_BRDF: O25

[minifiles]
minifiles_winSize: 3

[EDB]
EDB_protocols_L2: EUMETSAT_standard_L2
EDB_winSizes: 3

[MDB]
MDB_time-interpolation: insitu2satellite_NN
MDB_stats_plots: True
MDB_stats_MonteCarlo: 100
MDB_stats_protocol: EUMETSAT_standard_L2
MDB_plots_same_ranges: True
MDB_matchup_by_matchup_plots: False

[SetID:AERONETOC_AAOT]
insitu_data2OCDBfile: AERONETOC
AERONETOC_station: AAOT
insitu_input: AAOT.sb

[SetID:Venice_HYPSTAR]
insitu_data2OCDBfile: WHYPERNET
WHYPERNET_station: VEIT_H
insitu_input: VEIT_H.sb

[SetID:Venice_PANTHYR]
insitu_data2OCDBfile: WHYPERNET
WHYPERNET_station: VEIT_P
insitu_input: VEIT_P.sb
```

- Run the code in the exact same way as previous cases:

```
python /home/myName/ThoMaS/main.py -cf /home/myName/WATERHYPERNET_VEIT/config_file.ini
```
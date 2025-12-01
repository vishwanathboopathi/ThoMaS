# Step "insitu"

Read the - SeaBASS/OCDB-compatible - inputted insitu data, ingest the co-located ancillary information 
from ECMWF reanalysis data sets, and do the pertinent processes to the data 
(e.g. spectral convolution) to make it directly comparable with satellite products. This step will:

1. Ingest insitu data into a standardised IDB (In situ Data Base) netCDF4 file.

   - In situ data have to be inputted following the [SeaBASS/OCDB format](https://seabass.gsfc.nasa.gov/) - 
   example files are provided under ```examples```.

   - ThoMaS has some converters from the original source to SeaBASS/OCDB format: 
   [MOBY](https://mlml.sjsu.edu/moby/) and 
   [AERONET-OC](https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html). - read [below](README_insitu.md/#moby-converter).

2. standardisation of names and units of variables (including scale transformations) to a common format with satellite data.

3. (optional) download relevant ancillary information e.g. surface wind speed, from ECMWF ERA5 and EAC4 re-analysis datasets

   - these datasets have a latency of 3 days.
   
   - read about how to obtain access to ECMWF datasets [here](README.md/#running-the-code).

4. spectral matching conversions (remote-sensing reflectance (Rrs) is the spectral magnitude used for the comparison with satellite): 

   - convolution of hyperspectral radiometric data to the queried satellite multispectral bands.
   
     - NB: If e.g. both Lw (water-leaving radiance) and Ed (downwelling irradiance) are provided within your isitu 
     SeaBASS/OCDB file then they will be convoluted independently and then Rrs (remote-sensing reflectance) will be
     obtained as suggested in [Burggraaff 2020](https://opg.optica.org/oe/fulltext.cfm?uri=oe-28-9-13801&id=431131). 
     Otherwise, if only hperspectral Rrs is provided in SeaBASS/OCDB file, the convolution will be done over Rrs.

   - band-shifting of multispectral in situ data to match nominal wavelengths of queried satellite multispectral bands,
   following a  user-specified method (currently, only 
   [Melin & Sclep 2015](https://ioccg.org/bibliography/melin-f-and-sclep-g-2015/) supported).

5. [Bi-directional reflectance distribution function](https://www.oceanopticsbook.info/view/surfaces/the-brdf) (BRDF)
 correction of Remote-sensing reflectance (if requested by user). 

   - only [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/) scheme 
   is currently supported.


## insitu section in config file

If you wish to process insitu data with ThoMaS, your ```config_file.ini``` should contain an ```insitu``` section with
the following mandatory inputs:

```
[insitu]
insitu_input: /full/path/to/insitu_file.sb
insitu_satellite_time_tolerance_seconds: 3600
```

... where

- ```insitu_input``` indicates the full path where your SeaBASS/OCDB insitu file is stored in your local system.
  - NB: in case you are using a format converter (e.g. [MOBY converter](README_insitu.md/#moby-converter)) 
     ```insitu_input``` will indicate the output of this converter.
  - If you intend to merge several SeaBASS files into a single run, simply enumerate them using ', ' (COMMA+SPACE) and 
  ThoMaS will attempt to merge them into a unique IDB file - see [example 10](README_examples.md/#case-10-summary).
 
- ```insitu_satellite_time_tolerance_seconds``` indicates the maximum time tolerance between insitu and satellite time stamps.
 
   - typical is a maximum time window of 1 hour (=3600 as in the example) or 3 hours (=10800), as recommended in the 
    [EUMETSAT Matchup Protocols](https://www.eumetsat.int/media/44087).

### insitu section in config file: optional inputs

Some other optional inputs to this section are:

```
[insitu]
...
insitu_getAncillary: False
insitu_BRDF: noBRDF
```

... where

- ```insitu_getAncillary``` indicates whether the user wishes to ingest (```True```) or not (```False```) this data into
 the outputted IDB file. 
 If not indicated, default value is ```False```.

- ```insitu_BRDF``` indicates which 
[bi-directional reflectance distribution function](https://www.oceanopticsbook.info/view/surfaces/the-brdf) correction 
the user wishes to apply over Rrs (remote sensing reflectance). The supported inputs for these parameter are 

    - ```noBRDF```, 

    - ```M02```, i.e., following
[Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/), and

    - ```L11```, i.e., following
[Lee et al. 2011](https://opg.optica.org/ao/fulltext.cfm?uri=ao-50-19-3155&id=219080).
    
    If ```insitu_BRDF``` not indicated, no "new" BRDF correction will be applied over the insitu data, meaning that:
    
    - data could be already BRDF corrected when inputted, this may be indicated in the 
    SeaBASS header in your insitu file: e.g. ```/BRDF_correction=noBRDF```

    - If SeaBASS header in your insitu file does not contain ```/BRDF_correction```, ThoMaS will assume that no BRDF correction
    was applied to this data.

## Step insitu: expected inputs

- a ```config_file.ini``` as discussed above.

- ```satellite_datasets.csv``` (to apply spectral matching to the requested satellite sensors). This file will be 
generated automatically by ThoMaS following the ```[satellite]``` section in ```config_file.ini```, 
or you may create it manually,
read [here](README_SatData.md/#define-the-satellite-datasets-file).

- an input SeaBASS/OCDB file (unless you are using a converter, e.g. 
[AERONET-OC converter](README_insitu.md/#aeronet-oc-converter)).

## Step insitu: expected outputs

After running through the step **insitu** the expected outputs under ```path_output``` are:

- An "IDB" directory under ```path_output``` containing:
 
   - an IDB netCDF file named e.g. ```IDB_SetID.nc```, where ```SetID``` was indicated in your ```config_file.ini```.
   
   - subdirectories contained in the IDB directory with ECMWF datasets (data also included in IDB), 
   only if ```insitu_getAncillary: True```.

- a file ```latLonTimeRanges_SetID.csv``` containing details of geographic location of each inputted "station" in the 
SeaBASS/OCDB file and time window to be considered for the matchup, centred at the given in situ time stamp and of
duration _double_ of ```insitu_satellite_time_tolerance_seconds```. See example in the ```examples``` directory.

- Examples of these files can be found in ```examples/example_files```.

## Spectral matching of in situ: Convolution, Band-shifting and Spectral Reconstruction techniques

- If in situ data are hyperspectral (e.g. TriOS, MOBY), then they will be convoluted using the satellite sensors SRFs (under ```/ANC```).

    - Convolution method: Convolution is implemented following [Burggraaff's recommendation](https://opg.optica.org/oe/fulltext.cfm?uri=oe-28-9-13801&id=431131) (whenever possible). 

- If in situ data are multispectral (e.g. AERONET-OC), then

    - If satellite sensor is multispectral (e.g. S3/OLCI), a band-shift is attempted following [Melin & Sclep 2015](https://opg.optica.org/oe/fulltext.cfm?uri=oe-23-3-2262&id=310866)

    - If satellite sensor is hyerspectral (e.g. PACE/OCI), a spectral reconstruction is attempted following [Talone, M., G. Zibordi, and J. Pitarch (2024)](https://ieeexplore.ieee.org/document/10382628)

## MOBY converter

In case you wish to produce matchups with MOBY using ThoMaS, there is already a routine in ThoMaS to download this data 
from the [MOBY URL](https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/) and convert it to SeaBASS/OCDB format. 
Please add the following section to your ```config_file.ini```:

```
[MOBY]
MOBY_pathNative: /full/path/to/native
MOBY_dateStart: yyyy-mm-ddThh:mm:ss
MOBY_dateEnd: yyyy-mm-ddThh:mm:ss
```

... where

- ```MOBY_pathNative``` indicates where you would like to store the downlodaded native files.

- an e.g. of ```MOBY_dateStart``` = ```2016-05-01T00:00:00``` (UTC)

- an e.g. of ```MOBY_dateEnd``` = ```2021-05-01T00:00:00``` (UTC)

    - no MOBY data will be downloaded falling out of the time range between ```MOBY_dateStart``` and ```MOBY_dateEnd```.

For ThoMaS to run the download and do the conversion, you should 
indicate it in the ```insitu``` section of your ```config_file.ini```:

```
[insitu]
insitu_data2OCDBfile: MOBY
insitu_input: /full/path/to/MOBY_OCDB.csv
```

...in addition to the other parameters in the ```[insitu]``` section.

- NB: ThoMaS will store the SeaBASS/OCDB file into ```insitu_input```.
If this file already exists, it will not run neither the MOBY download nor the conversion.

- NB: If the ```insitu_input``` is not provided in the ```config_file.ini``` and the insitu file does not exist, 
ThoMaS will store the SeaBASS converted MOBY data into ```/path/to/output/MOBY_OCDB.csv```.

Additionally, in the ```[MOBY]``` section, you can add the following optional parameters 
[the defaults values are provided here, do not change them unless necessary]:

```
MOBY_wavelengthMin: 350
MOBY_wavelengthMax: 750
MOBY_wavelengthStep: 0.125
MOBY_armPreferences: 21, 22, 1, 2, 27, 7
MOBY_dataQuality: Good, Questionable
```

...where 

 - ```MOBY_wavelengthMin``` in nm, will drop all wavelengths below this reported value
 
 - ```MOBY_wavelengthMax``` in nm, will drop all wavelengths above this reported value
 
 - ```MOBY_wavelengthStep``` in nm, will be used as step to interpolate the hyperspectral MOBY values 
 to a standard spectral grid.
 
 - ```MOBY_armPreferences``` a list of preferential MOBY arms separated by COMMA+SPACE (, ) in order 
 to compute the remote-sensing reflectance.
 
 - ```MOBY_dataQuality``` a list of acceptable quality tags separated by COMMA+SPACE (, )
 

## AERONET-OC converter

An AERONET-OC file download and converter is available with a similar logic as the MOBY.
In case you wish to produce matchups with AERONET-OC using ThoMaS, there is already a routine in ThoMas to download this
 data from the [AERONET-OC URL](https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html) and convert it to SeaBASS/OCDB format. 
 Please add the following section to your ```config_file.ini```:

```
[AERONETOC]
AERONETOC_pathNative: /full/path/to/native
AERONETOC_station: Helsinki_Lighthouse
```

... where

- ```AERONETOC_pathNative``` indicates where you would like to store the downlodaded native files.

- ```AERONETOC_station``` is one of the AERONET-OC stations, named exactly as below (following
the exact official names):

    - AAOT (45.314N, 12.508E)
    
    - Abu_Al_Bukhoosh (25.495N, 53.146E)
    
    - ARIAKE_TOWER (33.104N,130.272E)
    
    - Bahia_Blanca (39.148S, 61.722W)
    
    - Banana_River (28.367N, 80.633W)
    
    - Bari_Waterfront (41.117N, 16.893E)
    
    - Blyth_NOAH (55.146N, 1.421W)
    
    - Casablanca_Platform (40.717N, 1.358E)
    
    - Chesapeake_Bay (39.124N, 76.349W)
    
    - COVE_SEAPRISM (36.900N, 75.710W)
    
    - Gageocho_Station (33.942N,124.593E)
    
    - Galata_Platform (43.045N, 28.193E)
    
    - Gloria (44.600N, 29.360E)
    
    - Gotland (57.917N, 18.950E)
    
    - GOT_Seaprism (9.286N,101.412E)
    
    - Grizzly_Bay (38.108N,122.056W)
    
    - Gustav_Dalen_Tower (58.594N, 17.467E)
    
    - HBOI (27.534N, 80.357W)
    
    - Helsinki_Lighthouse (59.949N, 24.926E)
    
    - Ieodo_Station (32.123N,125.182E)
    
    - Irbe_Lighthouse (57.751N, 21.723E)
    
    - KAUST_Campus (22.305N, 39.103E)
    
    - Kemigawa_Offshore (35.611N,140.023E)
    
    - Lake_Erie (41.826N, 83.194W)
    
    - Lake_Okeechobee (26.902N, 80.789W)
    
    - Lake_Okeechobee_N (27.139N, 80.789W)
    
    - LISCO (40.955N, 73.342W)
    
    - Lucinda (18.520S,146.386E)
    
    - MVCO (41.325N, 70.567W)
    
    - Palgrunden (58.755N, 13.152E)
    
    - PLOCAN_Tower (28.041N, 15.385W)
    
    - RdP-EsNM (34.818S, 57.896W)
    
    - Sacramento_River (38.050N,121.888W)
    
    - San_Marco_Platform (2.942S, 40.215E)
    
    - Section-7_Platform (44.546N, 29.447E)
    
    - Socheongcho (37.423N,124.738E)
    
    - South_Greenbay (44.596N, 87.951W)
    
    - Thornton_C-power (51.532N, 2.955E)
    
    - USC_SEAPRISM (33.564N,118.118W)
    
    - USC_SEAPRISM_2 (33.564N,118.118W)
    
    - Venise (45.314N, 12.508E)
    
    - WaveCIS_Site_CSI_6 (28.867N, 90.483W)
    
    - Zeebrugge-MOW1 (51.362N, 3.120E)
    

For ThoMaS to run the download and do the conversion, you should 
indicate it in the ```insitu``` section of your ```config_file.ini```:

```
[insitu]
insitu_data2OCDBfile: AERONETOC
insitu_input: /full/path/to/AERONETOC_OCDB.csv
```

...in addition to the other parameters in the ```[insitu]``` section.

- NB: ThoMaS will store the SeaBASS/OCDB file into ```insitu_input```.
If this file already exists, it will not run neither the AERONET-OC download nor the conversion.

- NB: If the ```insitu_input``` is not provided in the ```config_file.ini``` and the insitu file does not exist, 
ThoMaS will store the SeaBASS converted MOBY data into ```/path/to/output/<AERONETOC_station>_OCDB.csv```.

Additionally, in the ```[AERONETOC]``` section, you can add the following optional parameters [the defaults values are provided here]:

```
AERONETOC_dateStart: yyyy-mm-ddThh:mm:ss
AERONETOC_dateEnd: yyyy-mm-ddThh:mm:ss
AERONETOC_dataLevel: 2
```

...where 

- e.g. of ```AERONETOC_dateStart``` = ```2016-05-01T00:00:00``` (UTC)

- e.g. of ```AERONETOC_dateEnd``` = ```2021-05-01T00:00:00``` (UTC)

    - no AERONET-OC data will be downloaded/converted falling out of the time range 
    between ```AERONETOC_dateStart``` and ```AERONETOC_dateEnd```.
    
    - if not provided, the default for ```AERONETOC_dateStart``` will be ```1978-01-01T00:00:00``` and 
    ```AERONETOC_dateStart``` will be set to the UTC time corresponding to the code execution.

- ```AERONETOC_dataLevel``` is the requested data level which can be either 1.5 or 2. Default is 2.
 Read more about this in the official 
 [AERONET-OC webpage](https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html).

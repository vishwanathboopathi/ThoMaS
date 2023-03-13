# Step "insitu"

Read the - SeaBASS/OCDB-compatible - inputted insitu data, ingest the co-located ancillary information 
from ECMWF reanalysis data sets, and do the pertinent processes to the data 
(e.g. spectral convolution) to make it directly comparable with satellite products. This step will:

1. Ingest insitu data into standardised netCDF4 file

   - In situ data have to be inputted following the [SeaBASS/OCDB format](https://seabass.gsfc.nasa.gov/)) - example files are provided under TODO.

   - ThoMaS has some converters from the original source to SeaBASS/OCDB format: 
   [MOBY](https://mlml.sjsu.edu/moby/) and 
   [AERONET-OC](https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html). - see below.

2. standardisation of names and units of variables (including scale transformations) to a common format with satellite data.

3. (optional) download relevant ancillary information e.g. surface wind speed, from ECMWF ERA5 and EAC4 re-analysis datasets

   - these datasets have a latency of 3 days.
   
   - read about how to obtain access to ECMWF datasets [here](readme.md/#run-the-code)

4. spectral matching conversions (remote-sensing reflectance (Rrs) is the spectral magnitude used for the comparison with satellite): 

   - convolution of hyperspectral radiometric data to the queried satellite multispectral bands,
   
     - NB: If e.g. both Lw (water-leaving radiance) and Ed (downwelling irradiance) are provided in isitu input,
      then they will be convoluted independently and then Rrs (remote-sensing reflectance) will be obtained as suggested
       in [Burggraaff 2020](https://opg.optica.org/oe/fulltext.cfm?uri=oe-28-9-13801&id=431131). Otherwise, if only
       hperspectral Rrs is provided in SeaBASS/OCDB file, the convolution will be done over Rrs.

   - band-shifting of multispectral in situ data to match nominal wavelengths of queried satellite multispectral bands,
 following a  user-specified method (currently, only 
 [Melin & Sclep 2015](https://ioccg.org/bibliography/melin-f-and-sclep-g-2015/) supported.)

5. [Bi-directional reflectance distribution function](https://www.oceanopticsbook.info/view/surfaces/the-brdf) (BRDF)
 correction of Remote-sensing reflectance (if requested by user and not already applied). 

   - only [Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/) scheme 
   is currently supported.


## insitu section in config file

If you wish to process insitu data with ThoMaS, your ```config_file.ini``` should contain an ```insitu``` section with
the following mandatory inputs:

```
[insitu]
insitu_input: /full/path/to/insitu_file.csv
insitu_satelliteTimeToleranceSeconds: 3600
```

... where

 - ```insitu_input``` indicates the full path where your SeaBASS/OCDB insitu file is stored in your local file.
 NB: in case you are using a format converter (e.g. [MOBY](readme_insitu.md/#moby-converter)) ```insitu_input``` will indicate
 the output of this converter.
 
 - ```insitu_satelliteTimeToleranceSeconds``` indicates the maximum time tolerance between insitu and satellite time stamps
 (typical is a maximum time window of 1 hour (3600 as in the example), as recommended in the 
 [EUMETSAT Matchup Protocols](https://www.eumetsat.int/media/44087))

### insitu section in config file: optional inputs

Some other optional inputs to this section are:

```
[insitu]
...
insitu_bandShifting: MelinSclep2015
insitu_getAncillary: False
insitu_BRDF: noBRDF
```

... where

- ```insitu_bandShifting``` indicates the method to apply band-shifting 
(only relevant for multispectral data: SeaBASS header in your insitu file should contain ```/wavelength_option=multispectral```).
If not indicated, default value is ```MelinSclep2015```, i.e. following 
[Melin & Sclep 2015](https://ioccg.org/bibliography/melin-f-and-sclep-g-2015/) approach.

- ```insitu_getAncillary``` indicates whether the user wishes to ingest (```True```) or not (```False```) this data into
 the outputted IDB file. 
 If not indicated, default value is ```False```.

- ```insitu_BRDF``` indicates which 
[bi-directional reflectance distribution function](https://www.oceanopticsbook.info/view/surfaces/the-brdf) correction 
the user wishes to apply over Rrs (remote sensing reflectance). The supported inputs for these parameter are 
    - ```noBRDF``` and 
    - ```M02```, i.e., following
[Morel, Antoine and Gentili 2002](https://ioccg.org/bibliography/morel-a-antoine-d-and-b-gentili-2002/).
    
    If not indicated, no "new" BRDF correction will be applied over the insitu data, meaning that:
    
    - data could be already BRDF corrected when inputted, this may be indicated in the 
    SeaBASS header in your insitu file: e.g. ```/BRDF_option=noBRDF```

    - If SeaBASS header in your insitu file does not contain ```/BRDF_option```, ThoMaS will assume that no BRDF correction
    was applied to this data.

## Step insitu: expected inputs

- ```config_file.ini``` with ```[global]``` and ```[insitu]``` sections.

- ```satellite_datasets.csv``` (to apply spectral matching to the requested satellite sensors). This file can be generated
manually or automatically from ```config_file.ini```, read [here](readme_SatData.md/#define-the-satellite-datasets-file)

## Step insitu: expected outputs

After running through the step **insitu** the expected outputs under ```path_output``` are:

- An "IDB" directory containing:
 
   - an IDB netCDF file named e.g. ```IDB_SetID.nc```, where ```SetID``` was indicated in your ```config_file.ini```.
   Find an example IDB file here TODO.
   
   - subdirectories within IDB with ECMWF datasets (data also included in IDB), only if ```insitu_getAncillary: True```

- a file ```latLonTimeRanges.csv``` containing details of geographic location of each inputted "station" in the 
SeaBASS/OCDB file and time window to be considered for the matchup, centred at the given in situ time stamp and of
duration _double_ of ```insitu_satelliteTimeToleranceSeconds```. See example file here TODO.

## MOBY converter

In case you wish to ingest MOBY data to ThoMaS, there is already a routine to download this data and convert it to SeaBASS/OCDB
format. Please add the following section to your ```config_file.ini```

```
[MOBY]
MOBY_pathRaw: /full/path/to/raw
MOBY_dateStart: yyyy-mm-ddThh:mm:ss
MOBY_dateEnd: yyyy-mm-ddThh:mm:ss
```

where: ```MOBY_pathRaw``` indicates where you would like to store the raw files downlodaded from the [MOBY URL](https://www.star.nesdis.noaa.gov/socd/moby/filtered_spec/).
(this URL is set by default in ThoMaS, can be updated in the future with optional parameter ```MOBY_URL: https://someNewURL.noaa.gov```),
and no MOBY data will be downloaded falling out of the time range between ```MOBY_dateStart``` and ```MOBY_dateEnd```.

For ThoMaS to run the download and do the conversion, you should indicate it in the ```insitu``` section of your ```config_file.ini```:

```
[insitu]
insitu_data2OCDBfile: MOBY
insitu_input: /full/path/to/MOBY_OCDB.csv
```

...in addition to the other parameters in the ```[insitu]``` section. NB: ThoMaS will store the SeaBASS/OCDB file into ```insitu_input```.
If this file already exists, it will not run neither the MOBY download nor the conversion.

Additionally, in the ```[MOBY]``` section, you can add the following optional parameters [the defaults values are provided here]:

```
MOBY_wavelengthMin: 350
MOBY_wavelengthMax: 700
MOBY_wavelengthStep: 0.125
MOBY_armPreferences: 21, 22, 1, 2, 27, 7
MOBY_dataQuality: Good, Questionable
```

...where 

 - ```MOBY_wavelengthMin``` in nm, will drop all wavelengths below this reported value
 - ```MOBY_wavelengthMax``` in nm, will drop all wavelengths above this reported value
 - ```MOBY_wavelengthStep``` in nm, will be used as step to interpolate the hyperspectral MOBY values to a standard spectral grid.
 - ```MOBY_armPreferences``` a COMMA+SPACE (, ) separated list of preferential MOBY arms in order to compute the remote-sensing reflectance.
 Refer to TODO to obtain more detailed information on MOBY arms.
 - ```MOBY_dataQuality``` a COMMA+SPACE (, )  separated list of acceptable quality tags (e.g. ig "Bad" is not in this list, then MOBY data marked as "Bad" won't be part of your SeaBASS/OCDB-like MOBY file.)

## AERONET-OC converter

An AERONET-OC file download and converter is available with a similar logic as the MOBY one TODO
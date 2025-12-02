# **T**h**oMaS** - a **To**ol to generate **Ma**tchups of OC products with **S**entinel-3/OLCI

This toolkit is developed to create matchups of bio-geophysical insitu data (in SeaBASS/OCDB-like format) with satellite
 ocean colour products from Sentinel-3 OLCI (S3/OLCI) from the EUMETSAT Data Store. The enclosed scripts will;

i. Access EUMETSAT S3/OLCI products from the EUMETSAT Data Store (via eumdac) and perform extractions at queried lat/lon/times, and

ii. Create matchups of bio-geophysical *in situ* data (in SeaBASS/OCDB-like format, see ```examples``` directory) with satellite S3/OLCI products.

## License
 
This code is licensed under an MIT license. See file LICENSE.txt for details on 
the usage and distribution terms. No dependencies are distributed as part of this 
package. Copyright EUMETSAT 2023.

All product names, logos, and brands are property of their respective owners. 
All company, product and service names used in this website are for identification 
purposes only.

## Authors

* [**Juan Ignacio Gossn**](mailto://JuanIgnacio.Gossn@eumetsat.int) - [EUMETSAT](http://www.eumetsat.int)

## Contributory Authors

* **Eleni Kalogeraki** - EUMETSAT

* **Ilaria Cazzaniga** - EUMETSAT

* **Malcolm Taberner** - EUMETSAT

* **Ewa Kwiatkowska** - EUMETSAT

* **Ben Loveday** - EUMETSAT

* **Hayley Evers-King** - EUMETSAT

* **David Dessailly** - EUMETSAT

* **Anna E. Wyndle di Paola** - NASA

* **James G. Allen** - NASA

* **Dirk Aurin** - NASA

## Testers

* **Pietro Sciuto** - JRC

* **The trainees of [Copernicus FICE 2024](https://frm4soc2.eumetsat.int/copernicus-frm4soc-2024-training)**

* **The trainees of [Copernicus FICE 2025](https://frm4soc2.eumetsat.int/post/copernicus-frm4soc-2025-training-above-water-radiometry)**

Please see the AUTHORS.txt file for more information.

## Prerequisites

We recommend that you install the latest [Anaconda Python distribution](https://www.anaconda.com/download) for your operating system.

## Dependencies

| item          | version  | licence      | package info                                    |
|---------------|----------|--------------|-------------------------------------------------|
| BeautifulSoup | 4.13.4   | MIT          | https://anaconda.org/conda-forge/beautifulsoup4 |
| cdsapi        | 0.7.6    | Apache-2.0   | https://anaconda.org/conda-forge/cdsapi         |
| earthaccess   | 0.14.0   | MIT          | https://anaconda.org/conda-forge/earthaccess    |
| ephem         | 4.2      | MIT          | https://pypi.org/project/ephem/                 |
| eumdac        | 3.0.0    | MIT          | https://anaconda.org/eumetsat/eumdac            |
| jupyter       | 1.1.1    | Unspecified  | https://anaconda.org/anaconda/jupyter           |
| matplotlib    | 3.10.3   | PSF-based    | https://anaconda.org/conda-forge/matplotlib     |
| netcdf4       | 1.7.2    | MIT          | https://anaconda.org/conda-forge/netcdf4        |
| numpy         | 2.3.1    | BSD-3-Clause | https://anaconda.org/conda-forge/numpy          |
| pandas        | 2.3.0    | BSD-3-Clause | https://anaconda.org/conda-forge/pandas         |
| python        | 3.13.15  | PSF          | https://docs.python.org/3/license.html          |
| scipy         | 1.16.0   | BSD-3-Clause | https://anaconda.org/conda-forge/scipy          |
| xarray        | 2025.6.1 | Apache-2.0   | https://anaconda.org/conda-forge/xarray         |

## Related online sources

**EUMETSAT Ocean Colour Services**: https://user.eumetsat.int/data/satellites/sentinel-3/ocean-colour-service

**EUMETSAT OLCI user guide (level-2): https://user.eumetsat.int/resources/user-guides/sentinel-3-ocean-colour-level-2-data-guide 

**Sentinel-3 OLCI Collection-3 Report**: https://user.eumetsat.int/s3/eup-strapi-media/Sentinel_3_OLCI_L2_report_for_baseline_collection_OL_L2_M_003_2_B_c8bbc6d986.pdf

**Data Store Knowledge Base**: https://user.eumetsat.int/data-access/data-store

**Learn OLCI Module**: https://gitlab.eumetsat.int/eumetlab/oceans/ocean-training/sensors/learn-olci

**EUMDAC**: https://user.eumetsat.int/resources/user-guides/eumetsat-data-access-client-eumdac-guide

**Ocean Colour Data Base**: https://www.ocdb.eumetsat.int

**SeaBASS**: https://seabass.gsfc.nasa.gov/

**AERONET-OC**: https://aeronet.gsfc.nasa.gov/new_web/ocean_color.html

**MOBY**: https://mlml.sjsu.edu/moby/

**Recommendations for Sentinel-3 OLCI Ocean Colour Product Validations in comparison with in situ measurements - Matchup Protocols**:
 https://user.eumetsat.int/s3/eup-strapi-media/Recommendations_for_Sentinel_3_OLCI_Ocean_Colour_product_validations_in_comparison_with_in_situ_measurements_Matchup_Protocols_V8_B_e6c62ce677.pdf


## ThoMaS: Try the new Graphical User Interface!

![ThoMaS_GUI](ThoMaS_GUI_mainWindow.png)

Run the GUI with the following command:

```
(thomas) python /path/to/ThoMaS/main.py
```

## Usage

The following steps can be executed sequentially or independently 
in case the needed outputs of the previous steps are available.

1. Step **insitu**: Ingest insitu data from SeaBASS/OCDB input file and apply several transformations to make insitu 
comparable to satellite data (e.g. spectral matching with satellite, BRDF correction) and store them into standard 
IDB (In situ Data Base) netCDF4 file. This step can optionally include the acquisition of ancillary information 
from ECMWF at the lat-lon-times of your insitu measurements.

2. Step **SatData**: Download (or list those files available locally) the satellite products (L1B and/or L2) matching spatially-temporally your insitu data.

3. Step **minifiles**: SatData are grouped/unnested into single netCDF4 files (one per image), sliced in horizontal dimensions, centred at 
the desired (in situ) location.

4. Step **EDB**. Stack minifiles, apply transformations to SatData to make them comparable to in situ (e.g. scale/unit 
conversion, BRDF correction) and store into standard EDB (Extraction Data Base) netCDF4 and CSV files. 
This step includes calculating statistics over the extraction window following EUMETSAT’s or any user-defined matchup protocol.

5. Step **MDB**. Combine insitu (IDB) and satellite (EDB) information indexed into insitu-satellite matchup pairs, 
optionally apply time interpolation, calculate matchup statistics, and store into standard MDB 
(Matchup Data Base) netCDF4 and CSV files. Plot match-up results (spectra, scatterplots, individual matchup RGBs, etc.).

### Some file definitions

**SatData**: We will use "SatData" to refer to an image file/directory. In the case of standard L1/L2 S3/OLCI products, 
it is composed of a directory containing several netCDF files, each containing one/several products + a manifest.xml file 
(see [OLCI User Manual](https://user.eumetsat.int/resources/user-guides/sentinel-3-ocean-colour-level-2-data-guide)).

**IDB** (In situ Data Base): a netCDF file containng all the information related to the inputted insitu data.
+ (if requested) ancillary information can be retrieved from 
[ECMWF reanalysis datasets](https://www.ecmwf.int/en/forecasts/datasets) at the insitu geographic location and time stamp.

**Minifile**: A single netCDF file containing all the relevant L1/L2 products from a single SatData, but only at the
required location (and with a predefined window size, see [here](README_minifiles.md)). 

**EDB** (Extraction Data Base): All the statistical information (pixel-by-pixel flagging, outlier removal,
 central and dispersion values before/after outlier/mask removal, etc., details of the extraction protocol) is stored
  for all the extractions in one single netCDF file per extraction set.

**MDB** (Match-up Data Base): All the information from IDB and EDB combined and re-indexed according to matchup pairs + 
matchup statistics (see [here](README_MDB.md)). 

## Running the code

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
    git clone --depth 1 https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS.git .
    ```
   
    NB: ``` .``` in the above command will avoid an unnecessary extra nesting of the ThoMaS code directory.

3. You can create the needed conda environment by using the environment.yml file given in the repository:
	
    ```
    conda env create -f environment.yml
    ```

    NB: If this step gets stuck at 'Solving Environment' try using libmamba!

4. Once this is created, simply activate this environment:

    ```
    conda activate thomas
    ```

5. [Only if downloading products from [EUMETSAT's Data Store](https://data.eumetsat.int/)]
Obtain EUMETSAT's consumer key and secret.
To do this, you must have an EO Portal user, and find out your API keys (consumer_key,consumer_secret).
These are fix for each user.
    
    a. Go to [https://data.eumetsat.int/](https://data.eumetsat.int/). If you can login, then you already have a EO Portal user :).
    
    b. In case you can't, create an EO Portal account by clicking at "NEW USER - CREATE NEW ACCOUNT"
    
    c. Once you created an account, go back to https://data.eumetsat.int/ and login. You will find you credentials by 
    clicking at the user icon --> API key
    
    d. [Recommendation: Use the GUI instead of doing this manually] Copy your EUMETSAT Data Store's consumer secret and key and store them in a text file at 
    ```~/.eumdac/credentials``` (```~``` stands for your home directory, to know
     which is your home directory, type ```cd``` in your terminal)
    
    e.g. of file content: ```~/.eumdac/credentials```:

    ```sar6lgwqpcF_ArsoFc_LQan0QxEa,D1g1Lx9aIqKv7HtZzyjeoeWW7s4x```

     [fake consumerkey,consumer_secret for the purpose of this example]

6. [Only if downloading products from [NASA's Ocean Biology Processing Group repository](https://oceancolor.gsfc.nasa.gov/)] 
Obtain Earthdata login credentials. To do this:
    
    a. Go to [Earthdata](https://urs.earthdata.nasa.gov/). If you can login, then you already have a Earthdata user :).
    
    b. In case you don't have an account, create it clicking on "REGISTER".
    
    c. [Recommendation: Use the GUI instead of doing this manually] Copy your username and password and store them in a netrc file under 
    ```~/.netrc``` (```~``` stands for your home directory, to know which is your home directory, type ```cd``` in your terminal)
    
    e.g. of file: ```~/.netrc```:

    ```machine urs.earthdata.nasa.gov login <<YOUR_USER>> password <<YOUR_PASSWORD>>```

    NB: In Windows this file is ```_netrc``` and not ```.netrc```.

[//]: # (7. [Only if interested in ingesting concurrent ancillary information from ECMWF when processing insitu data, as detailed [here]&#40;README_insitu.md&#41;])

[//]: # (Obtain ECMWF url and keys, both for "ads" and "cds" datasets:)

[//]: # ()
[//]: # (    a. Obtain your cds url, ads url and API key, please read)

[//]: # (    [here]&#40;https://confluence.ecmwf.int/display/CKB/Please+read%3A+CDS+and+ADS+migrating+to+new+infrastructure%3A+Common+Data+Store+%28CDS%29+Engine&#41;. )

[//]: # (    NB: The cds/ads API was recently updated, including an udpate in the authentication process.)

[//]: # ()
[//]: # (    b. Store this information in a file in your HOME directory: ```~/.ecmwf_api_config.txt``` &#40;```~``` stands for your home )

[//]: # (    directory, type ```cd``` in your terminal to go to your HOME directory&#41;, with the following structure:)

[//]: # (    )
[//]: # (    ```)

[//]: # (    [cds])

[//]: # (    cds_url: CDS_URL)

[//]: # (    cds_key: YOUR_API_KEY)

[//]: # ()
[//]: # (    [ads])

[//]: # (    ads_url: ADS_URL)

[//]: # (    ads_key: YOUR_API_KEY)

[//]: # (    ```)

[//]: # ()
[//]: # (    NB: This step does not currently affect any of the further processing, it is temporarily kept as a placeholder for when )

[//]: # (    new functionalities relying on meteorological ancillary information become supported.)

[//]: # (9. Define the configuration of your run in a configuration file ```config_file.ini``` and save it somewhere )

[//]: # (in your local system &#40;read the [examples]&#40;README_examples.md&#41;&#41;. The file structure must contain )

[//]: # (the mandatory sections ```[global]``` and ```[workflow]```:)

[//]: # ()
[//]: # (    ```)

[//]: # (    [global])

[//]: # (    path_output: /full/path/to/output_dir)

[//]: # (    SetID: Your_set_name)

[//]: # (    overwrite: all_except_SatData_minfiles)

[//]: # ()
[//]: # (    [workflow])

[//]: # (    workflow: insitu, SatData, minifiles, EDB, MDB)

[//]: # (    ```)

[//]: # ()
[//]: # (    ... where)

[//]: # ()
[//]: # (    - ```workflow``` is a list of strings separated by ', ' &#40;COMMA+SPACE&#41; indicating which steps you intend to perform. this example all the possible steps supported in ThoMaS are listed in the ```workflow```.)

[//]: # (    - ```overwrite: all_except_SatData_minfiles``` determines that all ThoMaS outputs will be overwritten except for SatData and minifiles if a run is repeated in the same ```path_output``` as a previous one.)

[//]: # ()
[//]: # (9. If ingesting insitu data into your ThoMaS run &#40;alternatively, you may be interested in getting only satellite )

[//]: # (extractions and statistics at queried lat-lon/time windows&#41;, add an ```[insitu]``` section to your ```config_file.ini``` )

[//]: # (as specified [here]&#40;README_insitu.md&#41;.)

[//]: # ()
[//]: # (10. Define the ```[satellite]``` section in ```config_file.ini``` to run step ```SatData```)

[//]: # (as specified [here]&#40;README_SatData.md&#41;.)

[//]: # ()
[//]: # (11. If interested in extracting minifiles from the listed/downloaded SatData centred at the queried )

[//]: # (lat/lon pairs, include the ```[minifiles]``` section in ```config_file.ini```)

[//]: # (as specified [here]&#40;README_minifiles.md&#41;.)

[//]: # ()
[//]: # (    - [Outputs from step ```SatData```]&#40;README_SatData.md/#step-satdata-expected-outputs&#41; must be available )

[//]: # (    before executing step ```minifiles```.)

[//]: # ()
[//]: # (12. If interested in generating an Extraction Data Base &#40;EDB&#41; file compiling all extractions and statistics, )

[//]: # (define the ```[EDB]``` section in ```config_file.ini```)

[//]: # (as specified [here]&#40;README_EDB.md&#41;.)

[//]: # ()
[//]: # (    - [Outputs from step ```minifiles```]&#40;README_minifiles.md/#step-minifiles-expected-outputs&#41; must be available )

[//]: # (    before executing step ```EDB```.)

[//]: # (    )
[//]: # (13. If interested in generating a Matchups Data Base &#40;MDB&#41; file compiling all insitu-satellite matchup)

[//]: # ( pairs and statistics, define the ```[MDB]``` section in ```config_file.ini```)

[//]: # ( as specified [here]&#40;README_MDB.md&#41;.)

[//]: # ()
[//]: # (    - [Outputs from step ```EDB```]&#40;README_EDB.md/#step-edb-expected-outputs&#41; and )

[//]: # (    [from step ```insitu```]&#40;README_insitu.md/#step-insitu-expected-outputs&#41; must be available )

[//]: # (    before executing step ```MDB```.)

[//]: # ()

10. Define the configuration of your run in a configuration file ```config_file.ini``` and save it somewhere.
See several examples of how to run the code [here](README_examples.md), example 6 is an interesting case to start with.

11. To execute the code from the command line (from ```ThoMaS``` directory, with ```thomas``` environment activated):

```
python main.py -cf /path/to/config_file.ini
```

If no config file is specified, ThoMaS will run in GUI mode:

```
python main.py -cf /path/to/config_file.ini
```

## ThoMaS: configure batch runs for several insitu sources using different match-up configurations

Please see how to build a batch configuration file (not supported in GUI) and how to obtain statistics by merging match-up
results of different sets in [example 11](README_examples.md/#case-11-summary).

[//]: # (## ThoMaS: Training tutorial)

[//]: # ()
[//]: # ([![ThoMaS_tutorial]&#40;ThoMaS_EUMETSAT_training_20230329.JPG&#41;]&#40;https://www.youtube.com/watch?v=OJ0JdH7ujUI&t=1s&#41;)

[//]: # ()
[//]: # (NB: This video is partially *out of date*.)
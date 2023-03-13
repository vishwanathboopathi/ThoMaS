# Step "insitu"
## insitu section in config file
### insitu section in config file: optional inputs
## Step insitu: expected inputs
## Step insitu: expected outputs

## Step "MDB" (Matchup Data Base)

5. Combine insitu (IDB) and satellite (EDB) information indexed into insitu-satellite matchup pairs and store 
into a standard netCDF file (Matchup Data Base, MDB).

   5.1 MDB indexed according to matchup pair.
   
   - Optionally, time interpolation can be applied. TODO. 
   
   5.2 Statistics of the comparison optionally TODO stored under MDB (e.g. Mean Absolute Deviation).

   5.2 Standardised plots
   
   - Scatter plots of all matched spectral bands and non-spectral products (e.g. total suspended matter)
   
   - Spectral plots of Rrs and all available insitu-satellite matched products
   
   - Spectral plots of performance metrics (e.g. MAD)
   
   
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

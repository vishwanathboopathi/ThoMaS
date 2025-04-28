import xarray as xr
import os
import numpy as np

import IE2MDB
import workflow_common as wfc

def MDB_adapt_to_group(MDBfile,SetID,groupID):
    '''
    Purpose: Adapt set MDB to make it easily mergeable with other sets.
    Steps:
        - Add SetID variable
        - Change matchup_id to contain SetID
            e.g. Venise_I#####_S#####
        - Change statistics variables and coordinates to contain a SetID tag
            e.g. Venise_matchup_statistics_singleBand
    MDBfile: a string, /full/path/to/MDB/file
    returns:
    MDB, a xr.Dataset, transformed according to what is described above.
    '''

    # Read input MDBfile
    MDB = xr.open_dataset(MDBfile, engine='netcdf4', decode_times=False, decode_timedelta=False)

    # Fix xarray bug
    for variable in list(MDB.variables.keys()):
        spare = MDB[variable].values

    # Define SetID variable
    MDB['SetID'] = 0*MDB['insitu_stations'].astype(object) + SetID
    MDB.attrs['satellite_SetID'] = groupID

    # Change matchup ids to contain the SetID tag
    MDB['matchup_id'    ] = SetID + '_' + MDB['matchup_id'    ]
    MDB['matchup_id_all'] = SetID + '_' + MDB['matchup_id_all']

    # Change statistics variables and coordinates to contain the SetID tag
    for var in ['matchup_statistics_singleBand','products_singleBand','statistics_singleBand',
                'matchup_statistics_spectral'  ,'products_spectral'  ,'statistics_spectral'  ,
                'satellite_flags_prevalence', 'satellite_macropixel_screening_prevalence']:
        if var in MDB:
            MDB = MDB.rename({var:'%s_%s' % (var,SetID)})

    return MDB

def MDB_merge_main(options_batch):
    '''
    Purpose:
    Merge MDBs outcomes from each individual run (associated with specific SetIDs) specified at options_batch
    inputs:
    options_batch: a dict: containing the options for each for the sets in the batch run.
    MDBs associated to a given set will be concatenated with those of the same "family" assigned to the same group
        Same family = same platform, sensor, level, resolution, extraction protocol, and window size

    Associated to each individual set in the batch run the option "MDB_merge_group" should be assigned

    e.g.
    [SetID:MOBY]
    ...
    path_output: ...
    insitu_input: ...
    satellite_path-to-SatData: ...
    MDB_merge_group: Oligotrophic

    Additionally, MDB_merge_path should be defined globally in the batch run (i.e. out of the SetID sections)

    e.g.
    [MDB]
    ...
    MDB_merge_path: /path/to/MDB_merge

    Then set "MOBY" will be copied and merged into the MDB "Oligotrophic" and saved under /path/to/MDB_merge.

    input:
    options_batch: a dictionary, with the options of the batch run
        - options_batch is outputted by workflow_common.py/options2batch

    returns: (nothing)
    Saves merged MDBs (both NetCDFs and CSV) and creates plots as in IE2MDB.py under path specified at 'MDB_merge_path'
    Scatter points and individual match-up spectra are coloured according to the different sets composing the merged MDB.
    '''

    # Initialize path to merged MDBs (this is to check that MDB_merge_path is defined universally in the batch run)
    pathMDBgroupFiles = None

    # Initialise the MDB group files
    MDBgroupFiles = {}

    # Define groups according to 'MDB_merge_group' option define under each [SetID:###] section (default: None, not defined)
    # Iterate on SetIDs defined in the batch run.
    for SetID in sorted(options_batch.keys()):

        options = options_batch[SetID]

        # if SetID not belonging to any group, skip
        groupID = options['MDB_merge_group']
        if not groupID:
            continue
        elif groupID not in MDBgroupFiles:
            MDBgroupFiles[groupID] = {}

        # Check path to merged MDBs:
        # If multiply defined or not defined when at least one MDB_group is defined raise an error.
        pathMDBgroup = options['MDB_merge_path']
        if pathMDBgroup:
            if not pathMDBgroupFiles:
                pathMDBgroupFiles = pathMDBgroup
            elif pathMDBgroupFiles != pathMDBgroup:
                raise ValueError('config: "MDB_merge_path" should be the same for the whole batch run, but at least '
                                 'two different paths defined: %s and %s' % (pathMDBgroupFiles,pathMDBgroup))
        else:
            raise ValueError('%s: Group specified ("%s") but MDB_merge_path is not!' % (SetID,groupID))

        # Create pathMDBgroupFiles is not existing
        if not os.path.exists(os.path.join(pathMDBgroupFiles,'MDB')):
            os.makedirs(os.path.join(pathMDBgroupFiles,'MDB'))

        # List available MDBs
        print('MDB merge set "%s" into group "%s"' %  (SetID, groupID))
        MDBfiles = wfc.listxDBfiles(options, 'MDB')

        # List MDBs belonging to a given Set to be concatenated into the given group
        for MDBfile in MDBfiles:
            # name of the group MDB
            MDBgroupFileName = os.path.basename(MDBfile).replace('_%s.nc' % SetID,'_%s.nc' % groupID)

            # Full path of the MDB group file
            MDBgroupFile = os.path.join(options['MDB_merge_path'], 'MDB', MDBgroupFileName)

            # Skip the MDB listing if file exists (and overwrite = False)
            MDBgroupFile_exists = wfc.exists_remove_file(MDBgroupFile, options['overwrite_MDB'])

            # Store into list of MDBs (then list will be merged ...)
            if MDBgroupFile_exists:
                MDBgroupFiles[groupID][MDBgroupFileName] = []
            elif MDBgroupFileName not in MDBgroupFiles[groupID]:
                MDBgroupFiles[groupID][MDBgroupFileName] = [MDB_adapt_to_group(MDBfile, SetID, groupID)]
            else:
                MDBgroupFiles[groupID][MDBgroupFileName].append(MDB_adapt_to_group(MDBfile, SetID, groupID))

    # If no group identified, then skip
    if not MDBgroupFiles:
        return

    # Force some MDB_merge options
    # NB: other options here correspond to the last set in options_batch, but do not interfere with this...
    options['path_output'] = options['MDB_merge_path']

    # Merge MDBs for each identified group
    for groupID in sorted(MDBgroupFiles.keys()):
        options['SetID'] = groupID
        for MDBgroupFileName in sorted(MDBgroupFiles[groupID].keys()):

            # Skip merge if file already exists
            MDBgroupFile = os.path.join(options['path_output'],'MDB',MDBgroupFileName)
            MDBgroupFile_exists = wfc.exists_remove_file(MDBgroupFile, options['overwrite_MDB'])
            if MDBgroupFile_exists:
                continue

            print('Creating merged MDB for group "%s"' % groupID)

            # Merge list of MDBs, e.g. [MDB1,MDB2,MDB3]
            MDB = xr.merge(MDBgroupFiles[groupID][MDBgroupFileName])

            # xarray: solve dtype issues:
            varList = []
            for mdb in MDBgroupFiles[groupID][MDBgroupFileName]:
                for mdb_var in mdb.variables.keys():
                    if mdb_var not in varList:
                        MDB[mdb_var] = MDB[mdb_var].astype(mdb[mdb_var].dtype)
                        varList.append(mdb_var)

            # Fix issues with mixture of arrays and strings (bug produced when merging)
            for v in list(MDB.variables.keys()):
                if MDB[v].dtype == "O":
                    try:
                        MDB[v].values = np.array([str(d.item() if isinstance(d, np.ndarray) else d) for d in MDB[v].values])
                    except:
                        pass

            # Compute statistics
            MDB = IE2MDB.MDBstatistics(MDB, options)

            # Add quality flag prevalence metrics
            MDB = IE2MDB.MDBqualityFlags(MDB)

            # Define global attributes
            MDB.attrs['description'] = 'Matchup Data Base (MDB) file for group "%s" (merged)' % groupID
            MDB.attrs = wfc.DB_general_attributes(MDB.attrs)
            attrs = list(MDB.attrs.keys())

            # Delete insitu- and MDB-specific attributes
            for attr in attrs:
                if attr.startswith('insitu_') or attr.startswith('MDB_'):
                    del MDB.attrs[attr]

            # Save to netCDF
            wfc.store_netcdf(MDB,MDBgroupFile)

            # CSV containing set-by-set and group statistics
            if options['MDB_stats_plots']:
                IE2MDB.MDB2CSV(MDBgroupFile)

    # MDB: Merged plots
    # Plots scatter points and scatter spectra are coloured according to the different sets composing the merged MDB.
    for groupID in sorted(MDBgroupFiles.keys()):
        options['SetID'] = groupID
        for MDBgroupFileName in sorted(MDBgroupFiles[groupID].keys()):

            MDBgroupFile = os.path.join(options['path_output'],'MDB',MDBgroupFileName)

            P = IE2MDB.MDB_plot_specs(MDBgroupFile, options)
            IE2MDB.MDB_plot_spectral_main2(P, options)
            IE2MDB.MDB_plot_nonSpectral_main2(P, options)
            # IE2MDB.MDB_plot_spectral_main(MDBgroupFile,options)
            # IE2MDB.MDB_plot_nonSpectral_main(MDBgroupFile,options)
            IE2MDB.MDB_plot_quality_flags_main(MDBgroupFile,options)

    # Compare collections...
    if options['compare_collections']:
        import compare_collections as cc
        for groupID in sorted(MDBgroupFiles.keys()):
            options['SetID'] = groupID
            cc.compare_collections_batch(options)
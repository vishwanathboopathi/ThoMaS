import xarray as xr
import os
import numpy as np

import IE2MDB
import workflow_common as wfc

def MDB_adapt_to_group(MDBfile,SetNum,SetID,groupID):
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

    # Change matchup ids to contain the SetID tag:
    # This is done like this because MDB merging causes trimming of string variables to a common length
    MDB['matchup_id'    ] = ('Set%02d_' % SetNum) + MDB['matchup_id'    ]
    MDB['matchup_id_all'] = ('Set%02d_' % SetNum) + MDB['matchup_id_all']

    # Change statistics variables and coordinates to contain the SetID tag
    for var in ['matchup_statistics_singleBand','products_singleBand','statistics_singleBand',
                'matchup_statistics_spectral'  ,'products_spectral'  ,'statistics_spectral'  ,
                'satellite_flags_prevalence', 'satellite_macropixel_screening_prevalence']:

        # Keep SetID tag in the variable name
        if var in MDB:
            MDB = MDB.rename({var:'%s_%s' % (var,SetID)})

        # Remove statistics of the camera-by-camera sets (they will be recomputed once MDB is merged...)
        if MDB.attrs.get('matchups_decomposed_by_cameras') == 'True':
            # Should be set to np.arange(1, 5.1, 0.5) if commented section in function IE2MDB.MDB_decompose_by_camera is uncommented
            # i.e. if you report macropixels in camera boundaries as e.g. CAM 1.5 (macropixel falling between cameras 1 and 2)
            for camera in np.arange(1, 5.1, 1):
                camera_tag = ('_CAM_%s' % camera).replace('.0','')
                if var + camera_tag in MDB:
                    MDB = MDB.drop_vars(var + camera_tag)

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
    MDBgroupsFiles = {}

    # Define groups according to 'MDB_merge_group' option define under each [SetID:###] section (default: None, not defined)

    # Iterate on SetIDs defined in the batch run.
    for SetNum, SetID in enumerate(sorted(options_batch.keys())):

        options = options_batch[SetID]

        # if SetID not belonging to any group, skip
        groupID = options['MDB_merge_group']
        if not groupID:
            continue
        elif groupID not in MDBgroupsFiles:
            MDBgroupsFiles[groupID] = {}

        wfc.printSpec('\nMerging %s MDB into %s\n' % (SetID, groupID))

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
        wfc.printSpec('MDB merge set "%s" into group "%s"' %  (SetID, groupID))
        MDBfiles = wfc.listxDBfiles(options, 'MDB')

        # List MDBs belonging to a given Set to be concatenated into the given group
        for MDBfile in MDBfiles:
            # name of the group MDB
            # The different "types" here may be different sensors, protocols, window sizes, etc.
            MDBgroupFile_type = os.path.basename(MDBfile).replace('_%s.nc' % SetID,'_%s.nc' % groupID)

            # Full path of the MDB group file
            MDBgroupFile = os.path.join(options['MDB_merge_path'], 'MDB', MDBgroupFile_type)

            # Skip the MDB listing if file exists (and overwrite = False)
            MDBgroupFile_exists = wfc.exists_remove_file(MDBgroupFile, options['overwrite_MDB'])

            # Store into list of MDBs (then list will be merged ...)
            if MDBgroupFile_exists:
                MDBgroupsFiles[groupID][MDBgroupFile_type] = []
            elif MDBgroupFile_type not in MDBgroupsFiles[groupID]:
                MDBgroupsFiles[groupID][MDBgroupFile_type] = [MDB_adapt_to_group(MDBfile, SetNum, SetID, groupID)]
            else:
                MDBgroupsFiles[groupID][MDBgroupFile_type].append(MDB_adapt_to_group(MDBfile, SetNum, SetID, groupID))

    # If no group identified, then skip
    if not MDBgroupsFiles:
        return

    # Force some MDB_merge options
    # NB: other options here correspond to the last set in options_batch, but do not interfere with this...
    options['path_output'] = options['MDB_merge_path']

    # Establish merge cases:
    # - 'standard': sets and statistics are divided according to the original tags (original MDBs that are merged), is always ON
    # - 'cameras': sets and statistics are divided according to cameras (only supported for S3)
    #              will be ON only if MDB_decompose_by_camera = True
    merge_cases = ['standard']
    if options['MDB_decompose_by_camera']:
        merge_cases = merge_cases + ['cameras']

    # Create merging for the given merge cases...
    for merge_case in merge_cases:

        # For the "cameras" case, the tag "_CAMERAS" is appended to the group ID...
        if merge_case == 'cameras':
            MDBgroupsFiles = {(groupID + '_CAMERAS'): {(MDBgroupFile_type.replace('_%s.nc' % groupID,'_%s.nc' % (groupID + '_CAMERAS'))):MDB_list for MDBgroupFile_type,MDB_list in MDBgroupFile_types.items()} for groupID,MDBgroupFile_types in MDBgroupsFiles.items()}

        # Merge MDBs for each identified group
        for groupID in sorted(MDBgroupsFiles.keys()):
            options['SetID'] = groupID

            #
            for MDBgroupFile_type in sorted(MDBgroupsFiles[groupID].keys()):

                # Skip the merging according to cameras if satellite platform is not Sentinel 3...
                if merge_case == 'cameras':
                    platform = MDBgroupFile_type.split('_')[1]
                    if platform not in ['S3A','S3B']:
                        raise ValueError('camera-by-camera decomposition not supported for platform %s' % platform)

                # Skip merge if file already exists
                MDBgroupFile = os.path.join(options['path_output'],'MDB',MDBgroupFile_type)
                MDBgroupFile_exists = wfc.exists_remove_file(MDBgroupFile, options['overwrite_MDB'])

                if not MDBgroupFile_exists:

                    wfc.printSpec('Creating merged MDB for group "%s"' % groupID)

                    # Merge list of MDBs, e.g. [MDB1,MDB2,MDB3]
                    MDB = xr.merge(MDBgroupsFiles[groupID][MDBgroupFile_type])

                    # xarray: solve dtype issues:
                    varList = []
                    for mdb in MDBgroupsFiles[groupID][MDBgroupFile_type]:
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

                    # Decompose MDB by camera...
                    if merge_case == 'cameras':
                        MDB = IE2MDB.MDB_decompose_by_camera(MDB, options)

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

                if options['MDB_old_format'] and os.path.exists(MDBgroupFile) and merge_case == 'standard':
                    IE2MDB.MDBold_build(MDBgroupFile,options)

            # Do not plot if compare_collections = True (it will be done for the CBQ and IBQ cases)
            # Exception: if MDB_plots_uncompared_sets = True
            if not options['compare_collections'] or options['MDB_plots_merged_uncompared_sets']:
                # MDB: Merged plots
                # Plots scatter points and scatter spectra are coloured according to the different sets composing the merged MDB.
                MDBfiles = [os.path.join(options['path_output'],'MDB',MDBfile) for MDBfile in sorted(MDBgroupsFiles[groupID].keys())]
                IE2MDB.MDB_plot_batch(options,MDBfiles=MDBfiles)

        # Trigger compare collections
        if options['compare_collections']:
            import compare_collections as cc
            for groupID in sorted(MDBgroupsFiles.keys()):
                options['SetID'] = groupID
                cc.compare_collections_batch(options,merge_case=merge_case)
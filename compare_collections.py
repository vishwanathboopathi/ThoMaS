import xarray as xr
import os
import numpy as np
import seaborn as sns
import networkx as nx
from itertools import combinations
import pandas as pd
import matplotlib.pyplot as plt
import datetime

import IE2MDB
import buildSatelliteDatasets
import workflow_common as wfc


def compare_collections_get_matching_tuples(sets, platforms, options):
    '''
    Get matching tuples when comparing N collections.
    - lat-lon-time coordinates from a given point match another one if thresholds are not exceeded. Then an "edge" is established
    - A tuple of matching points (each belonging to a different set) is found when they form a "clique", i.e. they all match within the given thresholds.
        e.g. Let A be a lat-lon-time point for Collection A, B be a lat-lon-time point for Collection B, same for C and D
            Then (A,B,C,D) is a matching tuple if A<->B, A<->C, A<->D, B<->C, B<->D, C<->D
    - If a given tuple shares any point with another tuple, then only the one with less "dispersion" (standard deviation) is kept.
        e.g. Let (A1,B1,C1,D1), and (A1,B2,C2,D2) be two matching tuples, for which
            std(A1,B1,C1,D1) = 1
            std(A1,B2,C2,D2) = 2
            Then, as they share D1, only (A1,B1,C1,D1) is kept (they are "closest" as std is lower).
    '''

    #### Define graph edges
    # Number of sets
    N = len(sets)

    # Combinations of sets
    set_combinations = list(combinations(range(N), 2))

    # Define graph "edges" for each set pair
    matching_pairs = []
    for (s0,s1) in set_combinations:
        # Read thresholds to establish which matchups are concurrent between sets and which aren't.
        thresholds = np.zeros((6,))  # 6 = (lat+lon+time) * (insitu+satellite). In principle, threshold are the same for both satellite and insitu
        thresholds[3:] = wfc.compare_collections_thresholds(platforms[s0], platforms[s1], options)
        thresholds[:3] = thresholds[3:]

        # matching pairs between set s0 and set s1
        matching_pairs0 = np.atleast_2d(wfc.get_matching_pairs(sets[s0], sets[s1], thresholds, unique=False))

        # If no edges found for a given combination, then cliques won't exist, i.e. no matching tuples
        if np.size(matching_pairs0) == 0:
            return np.array([])

        # Transform to distinctive strings before composing graph
        matching_pairs = matching_pairs + [['Coll%s_Node%s' % (s0, i), 'Coll%s_Node%s' % (s1, j)] for (i, j) in matching_pairs0]

    # Create graph from the edges found.
    G = nx.Graph(matching_pairs)

    # Find all cliques and keep those with size N (larger should not exist, smaller are not relevant)
    cliques_size_N = [sorted(clique) for clique in list(nx.find_cliques(G)) if len(clique) == N]
    cliques_size_N = np.atleast_2d(np.array([[int(n.split('_Node')[1]) for n in clique] for clique in cliques_size_N]))

    # Find dispersion
    cliques_dispersion = np.atleast_2d(np.array([np.array([sets[s][node] for s, node in enumerate(clique)]) for clique in cliques_size_N]))
    cliques_dispersion = np.linalg.norm(np.std(cliques_dispersion, axis=1), axis=-1)

    # Transform to dataframe
    cliques_df = pd.DataFrame(cliques_size_N)
    cliques_df['norm'] = cliques_dispersion

    # When two or more cliques share a node, then keep only the clique with lowest norm
    for s in range(N):
        cliques_df = cliques_df.loc[cliques_df.groupby(s)['norm'].idxmin(),:]

    # Sort by first collection, transform to np.array
    matching_tuples = cliques_df[list(range(N))].sort_values(by=0, inplace=False).to_numpy()

    return matching_tuples


def compare_collections_MDB(setsInfo, path_compare, options, merge_case='standard'):
    '''
    Create MDBs for all concurrent and mutually exclusive matchups of sets contained in setsInfo.
    setsInfo: a tuple, each element containing a dict, containing the information of each set
    path_compare: a string, /full/path/to/compare/collections/path
    options: a dict, the options.

    Output:
    D, a dictionary, with everything cached for the comparison.
    If no concurrent matchups, return None

    # Name convention for the subsets of the collections:
    # o = original (e.g. the original MDB of the collection)
    # a = all concurrent (i.e. sub-setted for the concurrent matchups, also IBQ Individual Based Quality)
    # e = mutually excluded (i.e. sub-setted for the mutually valid matchups, also CBQ Common Based Quality)

    # Name convention for the iteration variables
    # d0: 0, 1, ...
    # d: 'set00', 'set01', ...
    # dv: values of D['set00'], D['set01'], ...
    '''

    # Define output paths for sets a and e
    path_all_concurrent = os.path.join(path_compare, 'all_concurrent_matchups_IBQ')
    path_mutually_valid = os.path.join(path_compare, 'mutually_valid_matchups_CBQ')

    # Initialise output dictionary
    D = {('set%02d' % d0): {'filename_o':setInfo['MDBfile'],'setInfo':setInfo, 'filestruct':wfc.fileStruct(setInfo, options)} for d0,setInfo in enumerate(setsInfo)}

    # Check if MDBs A/B o/a/e exist...
    for d,dv in D.items():
        for mdb_type,mdb_type_path in zip(['a','e'],[path_all_concurrent,path_mutually_valid]):
            D[d]['filename_%s'    % mdb_type] = os.path.join(mdb_type_path, 'MDB', '%s_%s.nc' % (os.path.basename(dv['filename_o'])[:-len('.nc')],mdb_type_path.split('_')[-1]))
            D[d]['file_exists_%s' % mdb_type] = wfc.exists_remove_file(dv['filename_%s' % mdb_type], options['overwrite_MDB'], verbose=False)

    MDB_a_exists_all = np.all([v['file_exists_a'] for v in D.values()])

    # If both MDB_a exist, read them into D, otherwise create them
    if MDB_a_exists_all:
        # Read MDBs "a"
        for d, dv in D.items():
            D[d]['mdb_a'] = xr.open_dataset(dv['filename_a'], engine='netcdf4', decode_times=False, decode_timedelta=False)
    else:
        # Create MDBs "a" from MDBs "o"
        for d,dv in D.items():
            #
            D[d]['mdb_o'] = xr.open_dataset(dv['filename_o'], engine='netcdf4', decode_times=False, decode_timedelta=False)

            # To avoid lazy reading issues from xarray
            for variable in list(D[d]['mdb_o'].variables.keys()):
                spare = D[d]['mdb_o'][variable].values

            # Convert times to seconds since epoch.
            insitu_times    = np.array([datetime.datetime.strptime(t, "%Y-%m-%dT%H:%M:%S").timestamp() for t in D[d]['mdb_o'][   'insitu_acquisition_time'].values])
            satellite_times = np.array([datetime.datetime.strptime(t, "%Y-%m-%dT%H:%M:%S").timestamp() for t in D[d]['mdb_o']['satellite_acquisition_time'].values])

            # Get lat-lon-time tuples
            D[d]['llt'] = np.array([D[d]['mdb_o'][            'insitu_lat'].values,D[d]['mdb_o'][            'insitu_lon'].values,insitu_times,
                                    D[d]['mdb_o']['satellite_centroid_lat'].values,D[d]['mdb_o']['satellite_centroid_lon'].values,satellite_times]).T


        sets = tuple([D[d]['llt'] for d in D.keys()])
        platforms = tuple([D[d]['setInfo']['Platform'] for d in D.keys()])

        # Get list of concurrent matchups
        MU = compare_collections_get_matching_tuples(sets,platforms, options)

        # Skipping the whole comparison if no concurrent matchups found
        if len(MU) == 0:
            print('No concurrent matchups found, skipping comparison..')
            return
        else:

            # Create MDB "a" by subsetting MDB "o"
            for d0, d in enumerate(D.keys()):
                mu_all = D[d]['mdb_o'].matchup_id_all.values[MU[:, d0]]
                mu_only_valid = np.array([mu for mu in mu_all if mu in D[d]['mdb_o'].matchup_id], dtype='object')
                D[d]['mdb_a'] = D[d]['mdb_o'].sel({'matchup_id_all': mu_all, 'matchup_id': mu_only_valid})
                D[d]['mdb_a'].attrs['Subsetting'] = 'IBQ'

            # Create directories if non-existent
            if not os.path.exists(path_all_concurrent):
                os.makedirs(os.path.join(path_all_concurrent,'MDB'))
            if not os.path.exists(path_mutually_valid):
                os.makedirs(os.path.join(path_mutually_valid,'MDB'))

    # Build MDB for mutually valid matchups (MDB "e")

    # If existing, read them, otherwise find mutually valid sets with "satellite_flags_macropixel"
    MDB_e_exists_all = np.all([v['file_exists_e'] for v in D.values()])
    if MDB_e_exists_all:
        # Read MDBs "e"
        for d, dv in D.items():
            D[d]['mdb_e'] = xr.open_dataset(dv['filename_e'], engine='netcdf4', decode_times=False, decode_timedelta=False)
    else:
        # Mutually valid matchups from the "a" subset...
        mutually_valid_0 = np.all(np.atleast_2d(np.array([(D[d]['mdb_a']['satellite_flags_macropixel'] == 0).values for d in D.keys()])), axis=0)
        for d0, d in enumerate(D.keys()):
            mu_all = D[d]['mdb_a'].matchup_id_all[mutually_valid_0]
            mu_only_valid = np.array([mu for mu in mu_all.values if mu in D[d]['mdb_a'].matchup_id.values], dtype='object')
            D[d]['mdb_e'] = D[d]['mdb_a'].sel({'matchup_id_all': mu_all, 'matchup_id': mu_only_valid})
            D[d]['mdb_e'].attrs['Subsetting'] = 'CBQ'

    # Re-compute statistics for subsets , save netCDFs, CSVs, and do plots
    for d, dv in D.items():
        for mdb_type_path, mdb_type in zip([path_all_concurrent,path_mutually_valid],['a','e']):
            # If empty, skip
            if len(dv['mdb_%s' % mdb_type].matchup_id_all) == 0:
                continue
            # Re-compute the statistics for the subsetted MDBs (statistics will be skipped if options['MDB_stats_plots'] = False
            if not dv['file_exists_%s' % mdb_type]:
                if merge_case == 'cameras':
                    dv['mdb_%s' % mdb_type] = IE2MDB.MDB_decompose_by_camera(dv['mdb_%s' % mdb_type], options)
                dv['mdb_%s' % mdb_type] = IE2MDB.MDBstatistics(dv['mdb_%s' % mdb_type],options).sortby(dv['mdb_%s' % mdb_type]['satellite_SatData_name'])
                dv['mdb_%s' % mdb_type] = IE2MDB.MDBqualityFlags(dv['mdb_%s' % mdb_type])

                # Save to netCDF
                wfc.store_netcdf(dv['mdb_%s' % mdb_type], dv['filename_%s' % mdb_type])

            # Do not plot nor store CSVs if options['MDB_stats_plots'] = False
            if not options['MDB_stats_plots']:
                continue

            # Save CSV, only if still not existing
            if not dv['file_exists_%s' % mdb_type]:
                # CSV containing set-by-set and group statistics
                IE2MDB.MDB2CSV(dv['filename_%s' % mdb_type])

    # Close MDBs ... otherwise issues when trying to re-open them...
    for d, dv in D.items():
        for mdb_type in ['a','e','o']:
            if dv.get('mdb_%s' % mdb_type):
                dv['mdb_%s' % mdb_type].close()

    # Plots
    MDBfiles = []
    paths_output = []
    for d, dv in D.items():
        for mdb_type_path, mdb_type in zip([path_all_concurrent, path_mutually_valid], ['a', 'e']):
            MDBfiles.append(D[d]['filename_%s' % mdb_type])
            paths_output.append(mdb_type_path)
    IE2MDB.MDB_plot_batch(options,MDBfiles=MDBfiles, paths_output=paths_output)

    return D

def compare_collections_flags(D,path_compare, SetID, Resolution, protocol, winSize, options):
    '''
    Create confusion matrices for the various quality flags in the "all concurrent" (IBQ) sub-setted MDBs to understand
    the prevalence of flags for each of the two collections "cached" in D.
    D: a dictionary, cached output of compare_collections_MDB
    path_compare: a string, /full/path/to/comparison/directory
    SetID: a string, the MDB set ID
    Resolution: a string, the satellite resolution
    protocol: a string, the extraction protocol
    winSize: a string, the extraction window size
    options: a dictionary, the options
    '''

    # tags to define file names and titles
    output_tag0 = '%s_%s_%s_%sx%s' % (SetID, Resolution, protocol, winSize, winSize)
    output_tag = '%s__%s__VS__%s' % (output_tag0,D['set00']['setInfo']['collection_tag'],D['set01']['setInfo']['collection_tag'])

    # Define paths
    path_compare_flags = os.path.join(path_compare,'compare_flags_and_screening',output_tag0)
    pathCSV = os.path.join(path_compare_flags, 'flags_screening_comparison.csv')
    pathCSV_exists = wfc.exists_remove_file(pathCSV,options['overwrite_MDB'] or options['overwrite_PNG'])

    # If CSV summarising all confusion matrices exists, skip the comparison.
    if pathCSV_exists:
        print('Skipping flag comparison')
        return

    # Create output directory
    if not os.path.exists(path_compare_flags):
        os.makedirs(os.path.join(path_compare_flags))

    # Extract number of concurrent matchups
    N = len(D['set00']['mdb_a'].matchup_id_all)

    # Compile flag prevalence into D for both collections
    for d, dv in D.items():
        # flag rasters for pix-by-pix flags and macropixel
        D[d]['flags_raster'] = D[d]['mdb_a']['satellite_flags_protocol']
        D[d]['flags_raster_macropixel'] = D[d]['mdb_a']['satellite_flags_macropixel']

        # Initialise flag "types" ad their corresponding bitmaps
        #      1. flags_protocol = pix by pix flags according to extraction protocol
        #      2. flags_macropixel_screening = flags indicating screening criteria
        #      3. flags_protocol_groups = e.g. CLOUD = CLOUD + CLOUD_MARGIN + CLOUD_AMBIGUOS, as defined in ThoMaS/SatData_minifiles_config

        # 1. flags_protocol
        D[d]['flags_protocol'] = {} # pix by pix flags according to extraction protocol
        D[d]['flags_protocol']['bitmap'] = {f:b for f,b in zip(D[d]['flags_raster'].flag_meanings.split(' '),D[d]['flags_raster'].flag_masks)}

        # 2. flags_macropixel_screening
        D[d]['flags_macropixel_screening'] = {} # flags indicating screening criteria
        D[d]['flags_macropixel_screening']['bitmap'] = {f:b for f,b in zip(D[d]['flags_raster_macropixel'].flag_meanings.split(' '),D[d]['flags_raster_macropixel'].flag_masks)}
        D[d]['flags_macropixel_screening']['bitmap']['Valid'] = np.uint64(0)

        # 3. flags_protocol_groups

        D[d]['flags_protocol_groups'] = {} # e.g. CLOUD = CLOUD + CLOUD_MARGIN + CLOUD_AMBIGUOS, as defined in ThoMaS/SatData_minifiles_config

        # Initial set of flag groups according to fileStruct
        flags_protocol_groups_0 = {f:wfc.splitS(fs) for f,fs in D[d]['filestruct'].items() if f.startswith('flags_groups_')}

        # Re-define flag groups according to the flags considered in the extraction protocol, disregard other flags
        # Determine bit of flag group as the sum of bits of flags belonging to the group
        D[d]['flags_groups'] = {'bitmap':{}, 'flags_in_group':{}}
        for flag_group0,flags0 in flags_protocol_groups_0.items():
            flags = []
            bit_out = np.uint64(0)
            for flag in flags0:
                if flag in D[d]['flags_protocol']['bitmap']:
                    bit_out += D[d]['flags_protocol']['bitmap'][flag]
                    flags.append(flag)
                else:
                    flag_family = {f:b for f,b in D[d]['flags_protocol']['bitmap'].items() if f.startswith(flag)}
                    flags = flags + list(flag_family.keys())
                    bit_out += np.uint64(np.sum(list(flag_family.values())))

            # Only keep flag group if at least one of the flags in the group belongs to the protocol flags
            if len(flags) > 0:
                D[d]['flags_groups']['bitmap'][flag_group0[len('flags_groups_'):]] = bit_out
                D[d]['flags_groups']['flags_in_group'][flag_group0[len('flags_groups_'):]] = flags

    #### Flag comparison: Flag confusion matrices: quantify concurrent matchups according to a given flag being switched on/off for both collections
    flag_confusion_matrices = {'flags_protocol': {}, 'flags_groups': {}, 'flags_macropixel_screening': {}}

    # Loop for the different flag types
    for flag_type in flag_confusion_matrices.keys():

        # Initialise confusion matrices only for those flags which are common to both collections
        flag_confusion_matrices[flag_type] = {f:pd.DataFrame(index=['YES/ON', 'NO/OFF'], columns=['YES/ON', 'NO/OFF'],dtype=int) for f in D['set00'][flag_type]['bitmap'].keys() if f in D['set01'][flag_type]['bitmap'].keys()}

        # Loop for each flag in the given flag group
        for flag in flag_confusion_matrices[flag_type].keys():

            # Establish if flag is "ON" or "OFF" for the concurrent matchups according to flag type and collection d
            flagON = np.array([None,None])
            for d0, d in enumerate(D.keys()):

                # Flag bit depends on the set!!
                flag_bit = D[d][flag_type]['bitmap'][flag]; print(flag_bit)

                if flag_type in ['flags_protocol', 'flags_groups']:
                    flagON[d0] = (np.sum(D[d]['flags_raster'] & flag_bit > 0, axis=(1,2))>(int(winSize)**2)//2).values
                elif flag_type == 'flags_macropixel_screening':
                    if flag_bit == 0:
                        flagON[d0] = (D[d]['flags_raster_macropixel'] == 0).values
                    else:
                        flagON[d0] = (D[d]['flags_raster_macropixel'] & flag_bit > 0).values

            # Build confusion matrix
            confusion_matrix = np.zeros((2,2), dtype=int)
            for a0,a in enumerate([np.copy, np.logical_not]):
                for b0,b in enumerate([np.copy, np.logical_not]):
                    confusion_matrix[a0,b0] = np.sum(a(flagON[0]) & b(flagON[1]))

            # Store in data frame
            flag_confusion_matrices[flag_type][flag].loc[:] = confusion_matrix
            flag_confusion_matrices[flag_type][flag] = flag_confusion_matrices[flag_type][flag].astype(int)

    # CSV
    print('Compare collections: Creating CSV for flag/screening comparison: %s' % pathCSV)

    # Initialise CSV with global information
    with open(pathCSV, 'w') as f:
        f.write('GLOBAL INFO\n\n')
        f.write('%s,%s\n' % ('Comparison ID', output_tag))
        f.write('%s,%s\n' % ('SetID', SetID))
        f.write('%s,%s\n' % ('Resolution', Resolution))
        f.write('%s,%s\n' % ('Protocol', protocol))
        f.write('%s,%s\n' % ('Window size', winSize))
        f.write('%s,%s\n' % ('Nr. concurrent matchups', N))

        f.write('\n\nCOLLECTIONS INFO\n\n')
        f.write('%s,%s,%s\n' % ('Collection Nr.', '1 (rows)'                         , '2 (columns)'                      ))
        f.write('%s,%s,%s\n' % ('Collection Tag', D['set00']['setInfo']['collection_tag'], D['set01']['setInfo']['collection_tag']))
        f.write('%s,%s,%s\n' % ('Platform'      , D['set00']['setInfo']['Platform'      ], D['set01']['setInfo']['Platform'      ]))
        f.write('%s,%s,%s\n' % ('Sensor'        , D['set00']['setInfo']['Sensor'        ], D['set01']['setInfo']['Sensor'        ]))
        f.write('%s,%s,%s\n' % ('Level'         , D['set00']['setInfo']['Level'         ], D['set01']['setInfo']['Level'         ]))
        f.write('%s,%s,%s\n' % ('Processor'     , D['set00']['setInfo']['Processor'     ], D['set01']['setInfo']['Processor'     ]))
        f.write('%s,%s,%s\n' % ('Collection'    , D['set00']['setInfo']['Collection'    ], D['set01']['setInfo']['Collection'    ]))

        f.write('\n\nCONFUSION MATRICES\nCollection %s in rows\nCollection %s in columns\n\n' % (D['set00']['setInfo']['collection_tag'],
                                                                                                 D['set01']['setInfo']['collection_tag']))
    f.close()

    # Append each confusion matrix to CSV
    for flag_type, flags in flag_confusion_matrices.items():
        with open(pathCSV, 'a') as f:
            f.write('\n\n%s\n\n' % flag_type.upper().replace('_', ' '))
        f.close()

        for flag, flag_matrix in flags.items():
            with open(pathCSV, 'a') as f:
                f.write('\nConfusion matrix: %s\n' % flag)
            f.close()
            flag_matrix.to_csv(pathCSV, mode='a')

    # Plot Confusion matrices
    for flag_type, flags in flag_confusion_matrices.items():
        for flag, flag_matrix0 in flags.items():

            # Avoid special characters in file names
            flagStr = wfc.flag2file_name(flag)

            # output path
            pathPlot = os.path.join(path_compare_flags, '%s_%s.png' % (flag_type,flagStr))
            plot_exists = wfc.exists_remove_file(pathPlot,options['overwrite_MDB'] or options['overwrite_PNG'])

            if not plot_exists:

                print('Compare collections: Creating flag/screening comparison plot: %s' % pathPlot)

                # Add arrows and partial sums to labels...
                flag_matrix = flag_matrix0.rename(
                    index={d: '%s%s(%i)%s' % (r'$\downarrow$', d, s, r'$\downarrow$') for d, s in
                           zip(flag_matrix0.index, flag_matrix0.sum(axis=1))},
                    columns={d: '%s%s(%i)%s' % (r'$\downarrow$', d, s, r'$\downarrow$') for d, s in
                             zip(flag_matrix0.columns, flag_matrix0.sum(axis=0))})

                # Add collection labels to plots
                if flag_type in ['flags_protocol', 'flags_macropixel_screening']:
                    flagStr_A =  '%s (N=%s)' % (flag, N)
                    flagStr_B =  '%s (N=%s)' % (flag, N)
                elif flag_type  == 'flags_groups':
                    flagStr_A = '%s (N=%s)\n[=%s]' % (flag, N, ' + '.join(D['set00']['flags_groups']['flags_in_group'][flag]))
                    flagStr_B = '%s (N=%s)\n[=%s]' % (flag, N, ' + '.join(D['set01']['flags_groups']['flags_in_group'][flag]))
                ax_label_A = '%s\n%s' % (D['set00']['setInfo']['collection_tag'], flagStr_A)
                ax_label_B = '%s\n%s' % (D['set01']['setInfo']['collection_tag'], flagStr_B)

                # Plot...
                fig, ax = plt.subplots(figsize=(10, 10), dpi=300)
                sns.heatmap(flag_matrix, annot=True, fmt='.0f', cmap="Blues", cbar=False, annot_kws={"size":30}, ax=ax)
                ax.tick_params(axis='x', labelsize=30)
                ax.tick_params(axis='y', labelsize=30)
                ax.set_title(output_tag0 + '\n', fontsize=30)
                ax.set_xlabel(ax_label_B, fontsize=30, labelpad=20)
                ax.set_ylabel(ax_label_A, fontsize=30, labelpad=20)
                ax.xaxis.set_label_position("top")
                ax.xaxis.tick_top()
                plt.savefig(pathPlot, bbox_inches='tight', dpi=fig.dpi)
                plt.close('all')

def compare_collections_batch(options,merge_case='standard'):
    '''
    Call compare collections function in batch mode, i.e.
        - for each pair of comparable collections,
        - each inputted protocol,
        - each inputted window size

    param: options, a dict, the inputted options.
    merge_case: either 'standard' or 'cameras' (default='standard')
        if 'cameras', avoid plotting the confusion matrices (since they will be a repetition of the 'standard' case...)
        'cameras' is only activated under the MDB_merge when options['MDB_decompose_by_camera'] = True
    '''

    # Get satellite datasets (either from file or directly re-compute them)
    if os.path.exists(os.path.join(options['path_output'],'satellite_datasets.csv')):
        satellite_datasets = wfc.read_satellite_datasets(options['path_output'])
    else:
        satellite_datasets = buildSatelliteDatasets.buildSatelliteDatasets(options, save_flag=False)

    # Get pairs of comparable collections, extraction protocols and window sizes.
    comparable_pairs  = wfc.get_collection_tuples(satellite_datasets, options, mode='pairs')
    comparable_tuples = wfc.get_collection_tuples(satellite_datasets, options, mode='tuples')

    protocols = wfc.splitS(options['EDB_protocols_L2'])
    EDB_winSizes = wfc.splitS(options['EDB_winSizes'])

    # Compare collections for each requested extraction protocol and window size.
    for protocol in protocols:
        for winSize in EDB_winSizes:
            for setsInfo in comparable_pairs + comparable_tuples:

                # Define a collection tag for each of the two collections, and check whether the required MDBs exist
                MDBfiles_exist = True
                for setInfo in setsInfo:
                    setInfo['collection_tag'] = '%s_%s_%s_%s_%s' % (setInfo['Platform'], setInfo['Sensor'], setInfo['Level'],
                                                         setInfo['Processor'], setInfo['Collection'])

                    MDBfile = os.path.join(options['path_output'], 'MDB', 'MDB_%s_%s_%s_%sx%s_%s.nc' % (setInfo['collection_tag'],
                                            setInfo['Resolution'],protocol, winSize, winSize, setInfo['SetID']))

                    if os.path.exists(MDBfile):
                        setInfo['MDBfile'] = MDBfile
                    else:
                        MDBfiles_exist = False

                # If source MDB does not exist for any of the two collections, skip comparison
                if MDBfiles_exist:

                    collections_tag0 = ' vs. '.join([setsInfo[i]['collection_tag'] for i in range(len(setsInfo))])
                    collections_tag1 = '_VS_'.join(['%s_%s' % (setsInfo[i]['Platform'],setsInfo[i]['CollectionHash']) for i in range(len(setsInfo))])

                    print('compare collections: Protocol: %s, Window size: %s. Collections: %s' % (protocol, winSize, collections_tag0))
                    print('compare collections: Collection hashes: %s' % collections_tag1)

                    # Path for all the comparison outputs
                    path_compare = os.path.join(options['path_output'], 'compare_collections', collections_tag1)

                    # Compute the subsetted MDBs (all concurrent matchups - or IBQ, Individual Base Quality - and mutually exclusive - or CBQ, Common Base Quality)
                    D = compare_collections_MDB(setsInfo, path_compare, options, merge_case=merge_case)

                    if (D is not None) and (merge_case == 'standard') and (len(setsInfo) ==  2):
                        compare_collections_flags(D, path_compare, setsInfo[0]['SetID'], setsInfo[0]['Resolution'], protocol, winSize, options)
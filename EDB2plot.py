import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd
from scipy.stats import kurtosis
from scipy.stats import skew
import xarray as xr
import argparse
import workflow_common as wfc

'''
This script is still not in fully developed status
'''

def daysPeriod():
    daysMonths  = {'Jan':31, 'Feb':28.25, 'Mar':31, 'Apr':30, 'May':31, 'Jun':30, 'Jul':31, 'Aug':31, 'Sep':30, 'Oct':31, 'Nov':30, 'Dec':31}
    daysSeasons = {'DJF':90.25,'MAM':92,'JJA':92,'SON':91}
    daysYear    = 365.25
    return daysMonths, daysSeasons, daysYear

def sarlesCoefficient(data, axis=None):
    N     = len(data)
    if N<4:
        sarle = np.nan
    else:
        kurt  = kurtosis(data, bias=True, fisher=True, axis=axis) # Excess kurtosis
        skw   = skew(data, bias=True, axis=axis)
        sarle = (skw**2+1)/(kurt+(3*(N-1)**2)/((N-2)*(N-3)))
    return sarle

def radarGraph(pathOut,data,title,vertexLabel,dataLabel,colors,markers):
    # pathOut = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB'
    # data = np.array([[3, 3, 1, 3, 4], [-3, 12, 10, 0, 1], [3, 2, 0, 5, -1]])
    # title = 'a'
    # vertexLabel = np.array(list('ABCDE'))
    # dataLabel = np.array(['a', 'b', 'c'])
    # colors = np.array(['r', 'g', 'b'])
    # markers = np.array(['.', 'o', '*'])
    assert(data.shape[0] == dataLabel.shape[0] == colors.shape[0] == markers.shape[0])
    assert(data.shape[1] == vertexLabel.shape[0])

    L = np.max(data.flatten()) - np.min(data.flatten())
    margin = 0.01*L

    dataT = data - np.min(data.flatten()) + 0.05*L

    M = np.max(dataT.flatten())*1.02

    Ncircles = 3
    circlesR = np.linspace(np.min(data.flatten()),np.max(data.flatten()),Ncircles)
    circlesT = np.linspace(np.min(dataT.flatten()),np.max(dataT.flatten()),Ncircles)

    N = data.shape[1]
    angles = np.linspace(0,2*np.pi,N+1)[:-1]


    fig = plt.figure(figsize=(12, 12),dpi=300)
    ax = plt.gca()

    anglesCircle = np.linspace(0,2*np.pi,200)
    for circleT,circleR in zip(circlesT,circlesR):
        xc = [circleT * np.cos(anglesCircle[i]) for i in range(len(anglesCircle))]
        yc = [circleT * np.sin(anglesCircle[i]) for i in range(len(anglesCircle))]
        plt.plot(xc, yc,'--k',lw=0.1,label='_')
        # plt.text(xc[20], yc[20],str(np.round(100*circleR)/100),fontsize=12)

    for angle in angles:
        plt.plot([0,circlesT[-1]*np.cos(angle)],[0,circlesT[-1]*np.sin(angle)],'--k',lw=0.1,label='_')

    for vertex,angle in zip(vertexLabel,angles):
        xv = circlesT[-1]*np.cos(angle)
        yv = circlesT[-1]*np.sin(angle)

        if xv>0:
            ha = 'left'
        elif xv==0:
            ha = 'center'
        elif xv < 0:
            ha = 'right'
        else:
            raise ValueError('xv must be numeric!')

        if yv>=0:
            va = 'bottom'
        elif yv == 0:
            va = 'center'
        elif yv < 0:
            va = 'top'
        else:
            raise ValueError('yv must be numeric!')

        plt.text(xv,yv,vertex,horizontalalignment=ha,verticalalignment=va,fontsize=18)

    plt.plot(0,0,'.k',markersize=1,label='_')

    for d in range(data.shape[0]):
        xa = [dataT[d,i]*np.cos(angles[i]) for i in range(data.shape[1])]
        ya = [dataT[d,i]*np.sin(angles[i]) for i in range(data.shape[1])]

        xa.append(xa[0])
        ya.append(ya[0])

        plt.plot(xa,ya,label=dataLabel[d],color=colors[d],marker=markers[d],lw=2,markersize=12)

    plt.legend(fontsize=12,loc=(1.04,0))
    plt.title(title,fontsize=20)
    plt.axis('off')
    plt.xlim(-M,M)
    plt.ylim(-M,M)
    plt.savefig(pathOut, dpi=fig.dpi, bbox_inches='tight')
    plt.close('all')

def venn_3(title,sets,FS=30,complement='Other',fraction=True,specialAnnot=''):
    # pathOut = '/tcenas/s3optcal/workdata/ocean_colour/SVC_sites_extractions/EDB/PNG/venn.png'
    # FS = 30
    # title = 'titulo'
    #
    # sets = {}
    # sets['A'] = {'tit': 'Ahora', 'val': np.array([1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 0], dtype=bool)}
    # sets['B'] = {'tit': 'Si', 'val': np.array([1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1], dtype=bool)}
    # sets['C'] = {'tit': 'Amen', 'val': np.array([0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1], dtype=bool)}

    A = sets['A']['val']
    B = sets['B']['val']
    C = sets['C']['val']

    assert(len(A) == len(B) == len(C))
    N = len(A)

    combs = {}
    combs['A'  ] = {'angle': 0/6*np.pi,'rad':1.6,'N':np.sum( A & ~B & ~C)}; combs['A'  ]['frac'] = int(np.round(100*combs['A'  ]['N']/N))
    combs['B'  ] = {'angle': 4/6*np.pi,'rad':1.6,'N':np.sum(~A &  B & ~C)}; combs['B'  ]['frac'] = int(np.round(100*combs['B'  ]['N']/N))
    combs['C'  ] = {'angle': 8/6*np.pi,'rad':1.6,'N':np.sum(~A & ~B &  C)}; combs['C'  ]['frac'] = int(np.round(100*combs['C'  ]['N']/N))

    combs['AB' ] = {'angle': 2/6*np.pi,'rad':1.1,'N':np.sum( A &  B & ~C)}; combs['AB' ]['frac'] = int(np.round(100*combs['AB' ]['N']/N))
    combs['BC' ] = {'angle': 6/6*np.pi,'rad':1.1,'N':np.sum(~A &  B &  C)}; combs['BC' ]['frac'] = int(np.round(100*combs['BC' ]['N']/N))
    combs['AC' ] = {'angle':10/6*np.pi,'rad':1.1,'N':np.sum( A & ~B &  C)}; combs['AC' ]['frac'] = int(np.round(100*combs['AC' ]['N']/N))

    combs['ABC'] = {'angle': 0/6*np.pi,'rad':  0,'N':np.sum( A &  B &  C)}; combs['ABC']['frac'] = int(np.round(100*combs['ABC']['N']/N))

    combs['0'  ] = {'angle': 1/6*np.pi,'rad':3.0,'N':np.sum(~A & ~B & ~C)}; combs['0'  ]['frac'] = int(np.round(100*combs['0'  ]['N']/N))


    ax = plt.gca()

    circleA = plt.Circle((1                ,0                ),radius=1.7,facecolor='r',alpha=0.4)
    circleB = plt.Circle((np.cos(2*np.pi/3),np.sin(2*np.pi/3)),radius=1.7,facecolor='g',alpha=0.4)
    circleC = plt.Circle((np.cos(4*np.pi/3),np.sin(4*np.pi/3)),radius=1.7,facecolor='b',alpha=0.4)

    plt.text(2.7 * np.cos(0), 2.7 * np.sin(0), sets['A']['tit'], fontsize=FS, ha='left',va='center')
    plt.text(2.7 * np.cos(5/6*np.pi), 2.7 * np.sin(5/6*np.pi), sets['B']['tit'], fontsize=FS, ha='right',va='bottom')
    plt.text(2.7 * np.cos(7/6*np.pi), 2.7 * np.sin(7/6*np.pi), sets['C']['tit'], fontsize=FS, ha='right',va='top')

    ax.add_patch(circleA)
    ax.add_patch(circleB)
    ax.add_patch(circleC)

    FS2 = int(np.round(FS*0.9))
    for c0,c in combs.items():
        if fraction:
            if c0 == '0':
                plt.text(0.8*c['rad'] * np.cos(c['angle']+np.pi/6), 0.8*c['rad'] * np.sin(c['angle']+np.pi/6), '%s=%s%%' % (complement,str(c['frac'])),fontsize=FS2, ha='left', va='center')
            else:
                plt.text(c['rad'] * np.cos(c['angle']), c['rad'] * np.sin(c['angle']), '%s%%' % str(c['frac']),fontsize=FS2, ha='center', va='center')
        else:
            if c0 == '0':
                plt.text(0.8*c['rad'] * np.cos(c['angle']+np.pi/6), 0.8*c['rad'] * np.sin(c['angle']+np.pi/6), '%s=%s' % (complement,str(c['N'])),fontsize=FS2, ha='left', va='center')
            else:
                plt.text(c['rad'] * np.cos(c['angle']), c['rad'] * np.sin(c['angle']), str(c['N']),fontsize=FS2, ha='center', va='center')

    ax = plt.gca()
    ax.set_aspect('equal')

    plt.xlim(-2.7,2.7)
    plt.ylim(-2.7,2.7)
    plt.title('%s (N%s=%i)' % (title,specialAnnot,N),fontsize=FS)
    plt.axis('off')

def seasons_months(timeStamps):
    # timeStamps = np.array(DF.index)
    quarters = {1: 'DJF', 2: 'DJF', 3: 'MAM', 4: 'MAM', 5: 'MAM', 6: 'JJA', 7: 'JJA', 8: 'JJA', 9: 'SON', 10: 'SON',
               11: 'SON', 12: 'DJF'}
    seasons      = np.array([quarters[int(ts.split('-')[1])] for ts in timeStamps])
    months       = np.array(['%s-%s' % (ts.split('-')[0],ts.split('-')[1]) for ts in timeStamps])
    monthsNoYear = np.array([ts.split('-')[1] for ts in timeStamps])
    return seasons,months,monthsNoYear

def macropixelFlagGroups(flagMeanings):
    prodName = {'rhow':'Rhow',
                'aot' :'AOT' ,
                'ang' :'ANG',
                'chl' :'CHL',
                'tsm' :'TSM',
                'sza' :'SZA',
                'oza' :'OZA',
                'lat' :'Lat',
                'lon' :'Lon',
                'alt' :'Alt'}
    mathCompInverse = {'>': '<', '<': '>'}

    flagGroups = {'rhow:flag-free-fraction':[],
                   'rhow:cv':[],
                   'aot:median':[],
                   'ang:median':[],
                   'chl:median':[]}
    for flag in flagMeanings:
        for fg in flagGroups.keys():
            if flag.startswith(fg):
                flagGroups[fg].append(flag)
    FFF = flagGroups['rhow:flag-free-fraction'][0]
    for fg in list(flagGroups):
        if len(flagGroups[fg]) == 0:
            flagName = fg
        elif fg == 'rhow:flag-free-fraction':
            flagThresh = str(int(100 * float(FFF.split(':')[-1].split('_')[-1])))
            FFF_thresh = flagThresh
            if flagThresh == '100':
                sign = '='
            else:
                sign = '>'
            flagName = 'Valid Pixels%s%s%%' % (sign, flagThresh)
        elif fg in ['aot:median','ang:median','chl:median']:
            flag0 = flagGroups[fg][0].split(':')
            flagProd = prodName[flag0[0]]
            flagMag = flag0[1]
            bandSpec = len(flag0) == 4
            if bandSpec:
                flagBand = flag0[2]
            flagComp = flag0[2 + bandSpec].split('_')[0]
            sign = mathCompInverse[flagComp]
            flagThresh = flag0[2 + bandSpec].split('_')[1]
            if bandSpec:
                bandStr = '[%s]' % flagBand
            else:
                bandStr = ''
            flagName = '%s%s%s%s' % (flagProd, bandStr, sign, flagThresh)
            flagGroups[fg].append(FFF)
        elif fg == 'rhow:cv':
            flags0 = flagGroups[fg]
            bandThreshs = {}
            for flag0 in flags0:
                band = int(flag0.split(':')[2].split('_')[-1])
                thresh = int(flag0.split('_')[-1])
                bandThreshs[band] = thresh
            bandMin = np.min(np.array(list(bandThreshs.keys())))
            bandMax = np.max(np.array(list(bandThreshs.keys())))
            thresh0 = list(set(list(bandThreshs.values())))
            if len(thresh0) != 1:
                raise ValueError('Only supported for single threshold between bands!')
            thresh = thresh0[0]
            flagName = 'CV[%i-%i]<%i%%' % (bandMin, bandMax, thresh)
            flagGroups[fg].append(FFF)
        else:
            raise IOError('Not supported for this flag group: %s' % fg)
        flagGroups[flagName] = flagGroups[fg]
        del flagGroups[fg]
    return flagGroups,FFF_thresh

def EDB2DF(EDB,FS):
    timeStamps  = EDB['acquisition_time'][:]
    DF = pd.DataFrame(index=timeStamps)
    DF.index.name = 'timeStamp'
    pd.to_datetime(DF.index)
    spectral    = wfc.splitS(EDB.products_spectral)
    nonSpectral = wfc.splitS(EDB.products_nonSpectral)

    for prod in spectral + nonSpectral:
        statsSet = [EDB.attrs['%s_central' % prod],EDB.attrs['%s_dispersion' % prod],EDB.attrs['%s_percentual-dispersion' % prod]]
        if prod in spectral:
            bandsProd = list(EDB['%s_bands' % prod][:].values)
        for stat in statsSet:
            if prod in spectral:
                prodStatColumns = ['_'.join([prod, stat, band]) for band in bandsProd]
            elif prod in nonSpectral:
                prodStatColumns = '_'.join([prod, stat])
            DF[prodStatColumns] = EDB['_'.join([prod, stat])].sel({'stats_stages':'final'})[:].values

    # FLAGS
    flagsMacroPixel = EDB['flags_macropixel']
    flagsMacroPixelMeanings,FFF_thresh = macropixelFlagGroups(flagsMacroPixel.flag_meanings.split(' '))

    # FLAGS PbyP (flag groups)
    flag_groups = {('not ' + flag.split('_')[-1]):wfc.splitS(flags) for flag,flags in FS.items() if flag.startswith('flags_groups')}
    try:
        flags = EDB['chl_flags']
        flag_meanings = flags.flag_meanings.split(' ')
        for flag_group,flagset in flag_groups.items():
            flags1 = []
            for flag in flagset:
                if flag.startswith('nonOp'):
                    flags1 += [f for f in flag_meanings if f.startswith(flag)]
                else:
                    flags1 += [flag]
            flag_groups[flag_group] = flags1
    except:
        raise ValueError('Not implemented for EDBs without chl product')
    for flag_group,flagset in flag_groups.items():
        flagged, _ = wfc.flag_data(flags,flagset,ignore_flag_missing=True)
        flagged = np.sum(flagged,axis=(1,2))/np.shape(flagged)[1]/np.shape(flagged)[2] > 1-float(FFF_thresh)/100
        DF[flag_group] = (~ flagged).astype(int)

    # FLAGS MACROPIXEL
    flagsMacroPixelMeanings,_ = macropixelFlagGroups(flagsMacroPixel.flag_meanings.split(' '))
    for flag, flags0 in flagsMacroPixelMeanings.items():
        DF[flag], _ = wfc.flag_data(flagsMacroPixel, flags0)
        DF[flag] = (~ DF[flag]).astype(int)
    DF['Valid Extraction (all crit.)'] = (flagsMacroPixel[:] == 0).astype(int)
    DF = DF.sort_index()
    return DF

def EDBsDFs(options):
    print('Reading EDBs')
    satellite_datasets = pd.read_csv(options['satellite_datasets'],header=0, dtype=str).fillna('NA')

    EDBsMeta = pd.DataFrame(columns=list(satellite_datasets.columns)+['EDB_winSize','EDB_protocol'])

    miniFile_winSize = int(options['miniFile_winSize'])
    EDB_winSizes   = wfc.splitS(options['EDB_winSizes'])

    EDBidx = -1
    EDBs = {}
    DFs = {}
    for _,setInfo in satellite_datasets.iterrows():
        pathEDBs = setInfo['path_to_EDB']

        EDB_protocols = wfc.splitS(options['EDB_protocols_%s' % setInfo['Level']])

        FS = wfc.fileStruct(setInfo, options)

        for EDB_protocol in EDB_protocols:
            for EDB_winSize in EDB_winSizes:
                EDBidx += 1
                EDBsMeta = EDBsMeta.append(pd.Series(), ignore_index = True)
                EDBsMeta.loc[EDBidx,satellite_datasets.columns] = pd.Series(setInfo)
                EDBsMeta.loc[EDBidx, 'EDB_winSize'  ] = EDB_winSize
                EDBsMeta.loc[EDBidx, 'EDB_protocol'] = EDB_protocol
                EDB_ID,_  = wfc.imgSeries(setInfo, None, options, EDB_winSize=EDB_winSize, product_stage='EDB',EDB_protocol=EDB_protocol)

                EDBsMeta.loc[EDBidx, 'EDB_ID'] = EDB_ID

                EDBs[EDBidx] = xr.open_dataset(os.path.join(pathEDBs,EDB_ID) + '.nc', engine='netcdf4')
                DFs[EDBidx] = EDB2DF(EDBs[EDBidx], FS)
    return DFs,EDBsMeta

def DFs2groups(DFs, EDBsMeta, grouping, index):
    groups0 = list(EDBsMeta.groupby(grouping))

    groupsDF = {}
    for group0 in groups0:
        idx = '_'.join(group0[0])
        groupsDF[idx] = {}
        for EDBidx, EDBMeta in group0[1].iterrows():
            if type(index) == str:
                groupIndex = EDBMeta[index]
            elif type(index) == list:
                groupIndex = '_'.join(EDBMeta[index].to_list())

            groupsDF[idx][groupIndex] = DFs[EDBidx]

    return groupsDF

def EDB2plot_main(options):
    colors = np.array([[178, 69, 124],
                       [155, 178, 64],
                       [186, 71, 88],
                       [71, 187, 138],
                       [90, 56, 138],
                       [99, 180, 97],
                       [109, 128, 216],
                       [186, 87, 56],
                       [51, 212, 209],
                       [202, 146, 54],
                       [199, 114, 197],
                       [129, 130, 55]]) / 255

    filled_markers = ('o', 'v', '^', '<', '>', '8', 's', 'p', '*', 'h', 'H', 'D', 'd', 'P', 'X')
    seasonsLabels = {'DJF':'r', 'MAM':'g', 'JJA':'b', 'SON':'m', 'Combined':'k'}
    PlatformNums = {'S3A':1,'S3B':2,'Aqua':3,'Suomi-NPP':4}

    pathOut = options['plots_outdir']
    plotOptions = wfc.splitS(options['plots_options'])

    if not os.path.exists(pathOut):
        os.mkdir(pathOut)
    for r in ['CSV','PNG']:
        dir0 = os.path.join(pathOut,r)
        if not os.path.exists(dir0):
            os.mkdir(dir0)

    #
    DFs,EDBsMeta = EDBsDFs(options)

    if ('CSV' in plotOptions) or ('all' in plotOptions):
        # Store DFs with main information from EDBs, but in CSV format
        print('Storing main statistics in %s' % os.path.join(pathOut,'CSV'))
        for idx,DF in DFs.items():
            DF.to_csv(os.path.join(pathOut,'CSV','%s.csv' % EDBsMeta.loc[idx,'EDB_ID']))

    if ('overall_barplots' in plotOptions) or ('all' in plotOptions):
        # OVERALL RESULTS: TABLES and BARPLOTS
        print('Overall results: barplots and tables')

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution', 'EDB_winSize', 'EDB_protocol']
        index    = 'Site ID'
        groupsDF = DFs2groups(DFs,EDBsMeta,grouping,index)

        for groupIdx, groupDF in groupsDF.items():
            tableFlag = True
            for siteID,DF in groupDF.items():
                if tableFlag:
                    flags_exclude = ['not CLOUD', 'not HI-OZA', 'not GLINT', 'not CHL-FAIL', 'not ABS-AER']
                    prods_exclude = ['rhow_','chl_','aot_','ang_']
                    columns0 = DF.columns
                    columns = ['Total Overpasses']
                    for column0 in columns0:
                        if column0.startswith(tuple(flags_exclude + prods_exclude)):
                            continue
                        else:
                            columns += [column0]
                    table = pd.DataFrame(index=groupDF.keys(),columns=columns)
                    table.index.name = 'SiteID'
                    tableFlag = False
                years = (np.max(pd.to_datetime(DF.index))-np.min(pd.to_datetime(DF.index)))/np.timedelta64(1, 'Y')
                for column in columns:
                    if column == 'Total Overpasses':
                        table.loc[siteID,column] = len(DF.index)
                    else:
                        table.loc[siteID, column] = np.sum(DF[column])
                table.loc[siteID,:] = table.loc[siteID,:]/years
            table['Ranking'] = table['Valid Extraction (all crit.)'].rank(ascending=False).astype(int)

            # Save Overall results
            table.to_csv(os.path.join(pathOut,'CSV','Overall_Results_%s.csv' % groupIdx))

            fig = plt.figure(figsize=(10, 6), dpi=300)
            table.loc[:,table.columns != 'Ranking'].T.plot.barh(color=colors)
            plt.gca().invert_yaxis()
            plt.xlabel('Number of extractions per year')
            plt.title(groupIdx)
            plt.savefig(os.path.join(pathOut,'PNG','Overall_Results_%s.png' % groupIdx),dpi=fig.dpi,bbox_inches='tight')
            plt.close('all')

    if ('overall_radar' in plotOptions) or ('all' in plotOptions):
        # OVERALL RESULTS: RADAR GRAPHS

        print('Overall results: radar graphs')

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution', 'EDB_winSize']
        index    = ['Site ID','EDB_protocol']
        groupsDF = DFs2groups(DFs,EDBsMeta,grouping,index)

        for groupIdx, groupDF in groupsDF.items():

            rows_columns = groupDF.keys()
            sitesID = sorted(list(set([rc.split('_')[0] for rc in rows_columns])),key=str.casefold)
            protocols = sorted(list(set(['_'.join(rc.split('_')[1:]) for rc in rows_columns])),key=str.casefold)
            table = pd.DataFrame(index=sitesID, columns=protocols)
            table.index.name = 'SiteID'

            for siteID in sitesID:
                for protocol in protocols:
                    DFkey = '_'.join([siteID,protocol])
                    table.loc[siteID, protocol] = np.sum(groupsDF[groupIdx][DFkey]['Valid Extraction (all crit.)'])
            for protocol in table.columns:
                table[protocol] = table[protocol].rank(ascending=False).astype(int)

            # Save Overall results
            table.to_csv(os.path.join(pathOut,'CSV','Rankings_%s.csv' % groupIdx))

            pathRadar = os.path.join(pathOut,'PNG','Radar_%s.png' % groupIdx)


            radarGraph(pathRadar,
                       table.apply(lambda x: 1 - (x -1) / len(sitesID)).values,
                       ', '.join(groupIdx.split('_')[:2]),
                       np.array(table.columns),
                       np.array(table.index),
                       colors[:len(sitesID)],
                       np.array(filled_markers)[:len(sitesID)])

    if ('seasons_tables' in plotOptions) or ('all' in plotOptions):
        # SEASONS: TABLES
        print('Seasons, tables')

        seasonsLabels = {'DJF':'r', 'MAM':'g', 'JJA':'b', 'SON':'m', 'Combined':'k'}

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution', 'EDB_winSize', 'EDB_protocol']
        index    = 'Site ID'
        groupsDF = DFs2groups(DFs,EDBsMeta,grouping,index)


        for groupIdx, groupDF in groupsDF.items():
            tableFlag = True
            sitesID = groupDF.keys()
            for siteID,DF in groupDF.items():
                seasons,_,_ = seasons_months(np.array(DF.index))
                DF['Seasons'] = seasons
                if tableFlag:
                    table = pd.DataFrame(index=sitesID,columns=list(seasonsLabels.keys()))
                    table.index.name = 'SiteID'
                    tableFlag = False
                years = (np.max(pd.to_datetime(DF.index))-np.min(pd.to_datetime(DF.index)))/np.timedelta64(1, 'Y')
                for season in table.columns:
                    if season == 'Combined':
                        table.loc[siteID,season] = np.sum(DF['Valid Extraction (all crit.)'])
                    else:
                        table.loc[siteID,season] = np.sum(DF.loc[DF['Seasons'] == season,'Valid Extraction (all crit.)'])
                table.loc[siteID,:] = table.loc[siteID,:]/years
            # Save Overall results
            table.to_csv(os.path.join(pathOut,'CSV','Seasons_Results_%s.csv' % groupIdx))

    if ('seasons_histograms' in plotOptions) or ('all' in plotOptions):

        rgb2bands = {'MODIS': {'b': 443, 'g': 555, 'r': 645},
                     'VIIRS': {'b': 443, 'g': 551, 'r': 671},
                     'OLCI' : {'b': 443, 'g': 560, 'r': 620}}

        bandsHistogram = {'rhow_median_b': {'min': -0.00200, 'max': 0.04400, 'N': 40},
                          'rhow_median_g': {'min': -0.00500, 'max': 0.01000, 'N': 40},
                          'rhow_median_r': {'min': -0.00220, 'max': 0.00210, 'N': 40},
                          'chl_median'   : {'min':  0.00000, 'max': 1.00000, 'N': 40}}

        # SEASONS: Histograms
        print('Seasons, histograms')

        fontSize = 8
        font = {'size': fontSize}
        matplotlib.rc('font', **font)


        for idx,DF in DFs.items():
            Platform = EDBsMeta.loc[idx,'Platform']
            PlatformNum = PlatformNums[Platform]
            siteID = EDBsMeta.loc[idx,'Site ID']
            if EDBsMeta.loc[idx,'EDB_protocol'] != 'SVC_VIS_PP':
                continue
            seasons,_,_ = seasons_months(np.array(DF.index))
            DF['Seasons'] = seasons
            DF['Extraction'] = True

            for screenset in ['screened','screened_unscreened']:
                if screenset == 'screened':
                    screen0 = [True]
                else:
                    screen0 = [False, True]
                fig = plt.figure(figsize=(10, 6), dpi=300)
                c0 = 0
                Sensor = EDBsMeta.loc[idx,'Sensor']
                titStr = '%s, %s/%s (Protocol: %s)' % tuple(EDBsMeta.loc[idx,['Site ID','Platform','Sensor','EDB_protocol']].values)
                for season, color in seasonsLabels.items():
                    for prod, bandProp in bandsHistogram.items():
                        binEdges = np.linspace(bandProp['min'], bandProp['max'], bandProp['N'])
                        binWidth = binEdges[1] - binEdges[0]
                        bins = binEdges[:-1] + binWidth / 2
                        c0 += 1
                        plt.subplot(5, len(bandsHistogram), c0)
                        for q0, QC in enumerate(screen0):
                            if QC:
                                condQC = DF['Valid Extraction (all crit.)']
                                labelStr = 'Valid extractions'
                                markerStyle = '.-'
                            else:
                                condQC = DF['Extraction']
                                labelStr = 'Number of extractions'
                                markerStyle = '-.'

                            if season == 'Combined':
                                condSeason = True
                            else:
                                condSeason = DF['Seasons'] == season

                            cond = condSeason & condQC

                            if prod.startswith('rhow_'):
                                bandTag = prod.split('_')[2]
                                band = rgb2bands[Sensor][bandTag]
                                prodID = prod.replace('_%s' % bandTag,'_%s' % band)
                            else:
                                prodID = prod

                            data = DF.loc[cond, prodID].copy()

                            # Eliminate Nans in the case the whole set of SatData is used
                            data = data[~ data.isna()]

                            N = len(data)
                            if N == 0:
                                mdn = np.nan; IQR = np.nan; sarle = np.nan
                            else:
                                mdn = np.median(data)
                                IQR = np.quantile(data, 0.75) - np.quantile(data, 0.25)
                                sarle = sarlesCoefficient(data)

                            counts, _ = np.histogram(data, bins=binEdges)
                            ax = plt.plot(bins, counts, markerStyle,
                                          markersize=6,
                                          linewidth=1,
                                          color=color,
                                          label='S=%.2f, N=%i' % (sarle, N))
                        if prod == 'chl_median':
                            plt.axvline(0.1,color=[1  ,1  ,0],linewidth=0.5)
                            plt.axvline(0.2,color=[0.8,0.8,0],linewidth=0.5)
                            plt.axvline(0.3,color=[0.6,0.6,0],linewidth=0.5)
                            plt.legend(fontsize=6, edgecolor=None,loc='upper right')
                        else:
                            plt.legend(fontsize=6, edgecolor=None,loc='upper left')

                        plt.xticks(rotation=20)

                        if prod == 'rhow_median_b':
                            plt.ylabel(season)
                        if season == 'Combined':
                            if prod.startswith('rhow'):
                                plt.xlabel(r'$\rho_{w}(%i)$' % band)
                            elif prod.startswith('chl'):
                                plt.xlabel(r'$CHL[mg/m^3]$')
                        else:
                            plt.gca().axes.xaxis.set_ticklabels([])
                plt.suptitle(titStr)
                plt.savefig(os.path.join(pathOut, 'PNG','Hist_%s_%s_%s_%s_%s.png' % (screenset,siteID,PlatformNum,Platform,EDBsMeta.loc[idx,'EDB_ID'])), dpi=fig.dpi,bbox_inches='tight')
                plt.close('all')

    if ('seasons_spectra' in plotOptions) or ('all' in plotOptions):

        # SEASONS: Spectra
        print('Seasons, spectra')

        fontSize = 24
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        grey = 0.3

        for idx,DF in DFs.items():
            Platform = EDBsMeta.loc[idx,'Platform']
            PlatformNum = PlatformNums[Platform]
            siteID = EDBsMeta.loc[idx,'Site ID']
            if EDBsMeta.loc[idx,'EDB_protocol'] != 'SVC_VIS_PP':
                continue
            seasons,_,_ = seasons_months(np.array(DF.index))
            DF['Seasons'] = seasons
            DF['Extraction'] = True

            rhowCols = [col for col in DF.columns if col.startswith('rhow_median')]
            bands = [int(col.split('_')[-1]) for col in rhowCols]

            visnirWave = [b for b in bands if b < 700]
            rhowCols = [r for r in rhowCols if int(r.split('_')[-1]) < 700]


            for screenset in ['screened_unscreened']:
                if screenset == 'screened':
                    screen0 = [True]
                else:
                    screen0 = [False, True]

                fig = plt.figure(figsize=(14, 14), dpi=300)
                c0 = 0
                ylim = [np.nan, np.nan]
                titStr = '%s, %s/%s (Protocol: %s)' % tuple(EDBsMeta.loc[idx, ['Site ID', 'Platform', 'Sensor', 'EDB_protocol']].values)
                for season, color in seasonsLabels.items():
                    for q0, QC in enumerate(screen0):
                        c0 += 1
                        plt.subplot(5, 2, c0)
                        if QC:
                            condQC = DF['Valid Extraction (all crit.)']
                            labelStr = 'Valid extractions'
                        else:
                            condQC = DF['Extraction']
                            labelStr = 'Number of extractions'

                        if season == 'Combined':
                            condSeason = True
                        else:
                            condSeason = DF['Seasons'] == season

                        cond = condSeason & condQC
                        data = DF.loc[cond, rhowCols].copy()

                        # Eliminate Nans in the case the whole set of SatData is used
                        data = data.loc[~ data.isna().any(axis=1), :]

                        N = len(data.index)
                        if N != 0:
                            mdn = np.median(data, axis=0)
                            Q1 = np.quantile(data, 0.25, axis=0)
                            Q3 = np.quantile(data, 0.75, axis=0)
                            Sarle = sarlesCoefficient(data, axis=0)

                            plt.plot(visnirWave, data.T, '-',
                                     markersize=6,
                                     linewidth=1,
                                     alpha=0.4,
                                     color=color,
                                     label='_')

                            if QC:
                                str0 = 'Screened'
                            else:
                                str0 = 'All spectra'
                            plt.plot(np.nan, np.nan, '-',
                                     markersize=6,
                                     linewidth=0.5,
                                     color=color,
                                     label='Spectra')

                            plt.plot(visnirWave, mdn, '--',
                                     markersize=3,
                                     linewidth=2,
                                     color=grey*np.array([1,1,1]),
                                     label='Percentiles 25/50/75')
                            plt.plot(visnirWave, Q1, '--',
                                     markersize=3,
                                     linewidth=2,
                                     color=grey*np.array([1,1,1]),
                                     label='_')
                            plt.plot(visnirWave, Q3, '--',
                                     markersize=3,
                                     linewidth=2,
                                     color=grey*np.array([1,1,1]),
                                     label='_')
                            if season == 'Combined':
                                plt.plot(visnirWave, Sarle / 10, '--.',
                                         markersize=3,
                                         linewidth=1,
                                         color=[0.1, 0.8, 0.3],
                                         label=r'0.1 $\times$ Sarle')
                                plt.axhline(0.055, color=[0.1, 0.9, 0.3])
                        plt.xticks(rotation=20)
                        plt.text(1,1,'N=%i' % N,ha='right',va='top',fontsize=fontSize,transform = plt.gca().transAxes)
                        # plt.ylim(0,70)
                        if season == 'Combined' and QC:
                            plt.legend(fontsize=fontSize, edgecolor=None, loc=(1.04, 0))
                        if season == 'DJF':
                            plt.title(str0, fontsize=fontSize)
                        ylim[0] = np.nanmin([ylim[0], plt.gca().axes.get_ylim()[0]])
                        ylim[1] = np.nanmax([ylim[1], plt.gca().axes.get_ylim()[1]])
                        if not QC:
                            plt.ylabel(season,fontsize=fontSize)
                        if season == 'Combined':
                            plt.xlabel('Wavelength [nm]',fontsize=fontSize)
                        else:
                            plt.gca().axes.xaxis.set_ticklabels([])
                c0 = 0
                ylim[0] = np.max([ylim[0], -.005])
                for s0, season in enumerate(seasonsLabels.keys()):
                    for q0, QC in enumerate([False, True]):
                        c0 += 1
                        plt.subplot(5, 2, c0)
                        plt.ylim([-.005, 0.07])
                plt.suptitle(titStr,fontsize=fontSize)
                plt.savefig(os.path.join(pathOut, 'PNG', 'Spectra_%s_%s_%s_%s_%s.png' % (screenset,siteID,PlatformNum,Platform,EDBsMeta.loc[idx,'EDB_ID'])), bbox_inches='tight', dpi=fig.dpi)
                plt.close('all')

    if ('monthly_fractions' in plotOptions) or ('all' in plotOptions):
        # MONTHLY, ALL PLATFORMS, one site, multiple criteria (in two sets)

        fontSize = 12
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        print('Monthly series, ALL PLATFORMS, one site, multiple criteria')

        group0 = ['not CLOUD', 'not GLINT', 'not HI-SZA']

        sitesID = sorted(list(set(EDBsMeta['Site ID'])), key=str.casefold)
        for siteID in sitesID:
            for g0,group in enumerate(['Pix_by_Pix', 'MacroPixel']):
                yMax = 0
                fig = plt.figure(figsize=(12, 6), dpi=300)
                for platform, platNum in PlatformNums.items():
                    plt.subplot(2, 2, platNum)
                    cond = (EDBsMeta['Site ID'] == siteID) & (EDBsMeta['EDB_protocol'] == 'SVC_VIS_PP') & (
                                EDBsMeta['Platform'] == platform)
                    idx = EDBsMeta.loc[cond, :].index[0]

                    DF = DFs[idx]

                    if group == 'Pix_by_Pix':
                        DF = DF[group0 + ['Valid Pixels=100%', 'Valid Extraction (all crit.)']]
                    elif group == 'MacroPixel':
                        products_exclude = ('rhow_', 'ang_', 'chl_', 'aot_')
                        products_exclude = [col for col in DF.columns if (
                                    col.startswith(products_exclude) or (col in group0) or (
                                        col in ['not ABS-AER', 'not CHL-FAIL', 'not HI-OZA']))]
                        # cond0 = DF['Valid Pixels=100%'].values.astype(bool)
                        DF = DF[[col for col in DF.columns if col not in products_exclude]]

                    _, _, DF['Months'] = seasons_months(DF.index)
                    DF = DF.groupby('Months').mean()
                    yMax = np.max([yMax, np.max(DF.values.flatten())])
                    flags = DF.columns
                    for c0, flag in enumerate(flags):
                        if flag == 'Valid Pixels=100%':
                            c0 = -1
                        elif flag == 'Valid Extraction (all crit.)':
                            c0 = -2
                        plt.plot(DF.index, DF[flag], marker=filled_markers[c0], color=colors[c0, :], linewidth=1,
                                 label=flag)
                        # yMax = np.max(yMax,np.max(DF[flag].values.flatten()))
                    if platNum > 2:
                        plt.xlabel('Month', fontsize=16)
                    else:
                        plt.gca().axes.xaxis.set_ticklabels([])
                    if platNum % 2 == 1:
                        plt.ylabel('Fraction of \n valid overpasses', fontsize=16)
                    if platNum == 4:
                        plt.legend(fontsize=16, loc=(1.04, 0))
                    plt.title(platform, fontsize=16)
                for platform, platNum in PlatformNums.items():
                    plt.subplot(2, 2, platNum)
                    plt.ylim(0, yMax * 1.05)
                plt.suptitle(siteID, fontsize=16)
                plt.savefig(os.path.join(pathOut, 'PNG', 'MonthlyAllPlatforms_%s_%s_%s.png' % (siteID, g0, group)),
                            dpi=fig.dpi, bbox_inches='tight')
                plt.close('all')

    if ('monthly_fractions_per-criterion' in plotOptions) or ('all' in plotOptions):
        # MONTHLY, ALL PLATFORMS, all sites, one criterion
        print('Monthly series, per screening criterion')

        fontSize = 12
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        group0 = ['not CLOUD', 'not GLINT', 'not HI-SZA', 'Valid Pixels=100%', 'CV<15%', 'AOT[NIR]<0.15', 'CHL<0.2',
                  'Valid Extraction (all crit.)']
        sitesID = sorted(list(set(EDBsMeta['Site ID'])), key=str.casefold)
        for flag in group0:
            yMax = 0
            fig = plt.figure(flag, figsize=(12, 6), dpi=300)

            for sp, siteID in enumerate(sitesID):

                plt.subplot(4, 3, sp + 1)

                for platform, platNum in PlatformNums.items():

                    cond = (EDBsMeta['Site ID'] == siteID) & (EDBsMeta['EDB_protocol'] == 'SVC_VIS_PP') & (
                            EDBsMeta['Platform'] == platform)
                    idx = EDBsMeta.loc[cond, :].index[0]
                    DF = DFs[idx]
                    _, _, DF['Months'] = seasons_months(DF.index)
                    DF = DF.groupby('Months').mean()
                    flags = list(DF.columns)
                    if flag == 'CV<15%':
                        flag0 = [f for f in flags if f.startswith('CV[')][0]
                    elif flag == 'AOT[NIR]<0.15':
                        flag0 = [f for f in flags if f.startswith('AOT[')][0]
                    else:
                        flag0 = flag
                    flagValues = DF[flag0].values
                    yMax = np.max([yMax, np.max(flagValues)])

                    plt.plot(DF.index, flagValues, marker=filled_markers[platNum], color=colors[platNum, :],
                             markersize=3,linewidth=1, label=platform)
                    # yMax = np.max(yMax,np.max(DF[flag].values.flatten()))
                if sp > 8:
                    plt.xlabel('Month', fontsize=16)
                else:
                    plt.gca().axes.xaxis.set_ticklabels([])

                # if sp % 3 != 0:
                #     plt.gca().axes.yaxis.set_ticklabels([])

                if sp == 6:
                    plt.ylabel('Fraction of valid overpasses', fontsize=16)
                if sp == 11:
                    plt.legend(fontsize=16, loc=(1.04, 0))
                plt.title(siteID, fontsize=12)
            for sp, siteID in enumerate(sitesID):
                plt.subplot(4, 3, sp + 1)
                plt.ylim(0, yMax * 1.05)
                plt.grid(True, linewidth=0.1)
            plt.suptitle(flag.replace('Valid Extraction (all crit.)','Valid Extraction (all criteria cumulatively)'), fontsize=16)
            plt.savefig(os.path.join(pathOut, 'PNG', 'MonthlyAllPlatformsAllSites_%s.png' % (flag)), dpi=fig.dpi,
                        bbox_inches='tight')
            plt.close('all')

    if ('monthly_average' in plotOptions) or ('all' in plotOptions):
        # MONTHLY, ALL PLATFORMS, all sites, one criterion
        print('Monthly series, per screening criterion')

        fontSize = 12
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        sitesID = sorted(list(set(EDBsMeta['Site ID'])), key=str.casefold)
        yMax = 0
        fig = plt.figure(figsize=(12, 6), dpi=300)

        for sp, siteID in enumerate(sitesID):

            plt.subplot(4, 3, sp + 1)

            for platform, platNum in PlatformNums.items():

                cond = (EDBsMeta['Site ID'] == siteID) & (EDBsMeta['EDB_protocol'] == 'SVC_VIS_PP') & (
                        EDBsMeta['Platform'] == platform)
                idx = EDBsMeta.loc[cond, :].index[0]
                DF = DFs[idx]
                years = (np.max(pd.to_datetime(DF.index)) - np.min(pd.to_datetime(DF.index))) / np.timedelta64(1, 'Y')
                _, _, DF['Months'] = seasons_months(DF.index)
                DF = DF.groupby('Months').sum()
                # Average number of extractions per month: multiply by num of days in the month
                daysMonths,_,_ = daysPeriod()
                flagValues = DF['Valid Extraction (all crit.)'].values / years
                yMax = np.max([yMax, np.max(flagValues)])

                plt.plot(DF.index, flagValues, marker=filled_markers[platNum], markersize=3, color=colors[platNum, :],
                         linewidth=1, label=platform)
            if sp > 8:
                plt.xlabel('Month', fontsize=16)
            else:
                plt.gca().axes.xaxis.set_ticklabels([])
            # if sp % 3 != 0:
            #     plt.gca().axes.yaxis.set_ticklabels([])

            if sp == 6:
                plt.ylabel('Average valid extractions per month', fontsize=16)
            if sp == 11:
                plt.legend(fontsize=16, loc=(1.04, 0))
            plt.title(siteID, fontsize=12)
        for sp, siteID in enumerate(sitesID):
            plt.subplot(4, 3, sp + 1)
            plt.ylim(0, 12.3)
            plt.yticks(np.array([0,3,6,9,12]))
            plt.grid(True,linewidth=0.1)
        plt.suptitle('Valid Extraction (all criteria cumulatively)', fontsize=16)
        plt.savefig(os.path.join(pathOut, 'PNG', 'MonthlyAllPlatformsAllSitesAverage.png'), dpi=fig.dpi,
                    bbox_inches='tight')
        plt.close('all')

    if ('venn' in plotOptions) or ('all' in plotOptions):
        # VENN: Flags
        print('Venn diagrams: Flags and screening criteria')

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution',
                    'EDB_winSize', 'EDB_protocol']
        index = 'Site ID'
        groupsDF = DFs2groups(DFs, EDBsMeta, grouping, index)

        for groupIdx, groupDF in groupsDF.items():
            protocol = groupIdx[groupIdx.index('SVC_VIS_PP'):]
            if protocol != 'SVC_VIS_PP':
                continue

            sitesID = list(groupDF.keys())

            pathVenn = os.path.join(pathOut, 'PNG', 'Venn_Cloud_Glint_AbsAer_%s.png' % groupIdx)

            fig = plt.figure(figsize=(10, 8), dpi=300)

            for s0,siteID in enumerate(sitesID):
                DF = groupDF[siteID]

                title = siteID

                sets = {}
                sets['A'] = {'tit': 'With glint'        , 'val': ~ DF['not GLINT'  ].values.astype(bool)}
                sets['B'] = {'tit': 'Cloudy'            , 'val': ~ DF['not CLOUD'  ].values.astype(bool)}
                sets['C'] = {'tit': 'Absorbing aerosols', 'val': ~ DF['not ABS-AER'].values.astype(bool)}


                plt.subplot(4,3,s0+1)
                venn_3(title, sets, FS=9,complement='Other',fraction=True)

            plt.savefig(pathVenn,dpi=fig.dpi, bbox_inches='tight')
            plt.close('all')

            ####################################

            pathVenn = os.path.join(pathOut, 'PNG', 'Venn_CV_CHL_AOT_%s.png' % groupIdx)

            fig = plt.figure(figsize=(10, 8), dpi=300)

            flagsVenn = {}; flag0 = []; flag1 = []
            flagIdentifiers = ['CV','AOT','CHL']

            for flagId in flagIdentifiers:
                flag0 = [flag for flag in list(DF.keys()) if flag.startswith(flagId)][0]
                flag1 = flag0.replace('<','>')
                flagsVenn[flag0] = flag1

            for s0,siteID in enumerate(sitesID):
                DF = groupDF[siteID]
                FFF = [flag for flag in list(DF.keys()) if flag.startswith('Valid Pixels')][0]
                title = siteID

                sets = {}
                for set0,tit,flagSet in zip(list('ABC'),flagsVenn.values(),flagsVenn.keys()):
                    sets[set0] = {'tit': tit, 'val': ~ DF.loc[DF[FFF].values.astype(bool),flagSet].values.astype(bool)}


                plt.subplot(4,3,s0+1)
                venn_3(title, sets, FS=9,complement='Valid',fraction=False,specialAnnot='*')

            plt.savefig(pathVenn,dpi=fig.dpi,bbox_inches='tight')
            plt.close('all')

    if ('summary_spectra' in plotOptions) or ('all' in plotOptions):
        ############ Spectra: Summary
        print('Spectra: Summary')

        fontSize = 12
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        grey = 0.5

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution',
                    'EDB_winSize', 'EDB_protocol']
        index = 'Site ID'
        groupsDF = DFs2groups(DFs, EDBsMeta, grouping, index)

        for groupIdx, groupDF in groupsDF.items():
            protocol = groupIdx[groupIdx.index('SVC_VIS_PP'):]
            if protocol != 'SVC_VIS_PP':
                continue
            sitesID = list(groupDF.keys())

            pathSpectraSummary = os.path.join(pathOut, 'PNG', 'SpectraSummary_%s.png' % groupIdx)

            fig = plt.figure(figsize=(10, 8), dpi=300)


            for s0,siteID in enumerate(sitesID):
                DF = groupDF[siteID]

                rhowCols = [col for col in DF.columns if col.startswith('rhow_median')]
                bands = [int(col.split('_')[-1]) for col in rhowCols]

                visnirWave = [b for b in bands if b < 700]
                rhowCols = [r for r in rhowCols if int(r.split('_')[-1]) < 700]

                plt.subplot(4,3,s0+1)

                condQC = DF['Valid Extraction (all crit.)']

                data = DF.loc[condQC.values.astype(bool), rhowCols].copy()

                # Eliminate Nans in the case the whole set of SatData is used
                data = data.loc[~ data.isna().any(axis=1), :]

                N = len(data.index)
                if N != 0:
                    mdn = np.median(data, axis=0)
                    Q1 = np.quantile(data, 0.25, axis=0)
                    Q3 = np.quantile(data, 0.75, axis=0)
                    Sarle = sarlesCoefficient(data, axis=0)

                    plt.plot(visnirWave, data.T, '-',
                             markersize=6,
                             linewidth=1,
                             alpha=0.4,
                             color='k',
                             label='_')

                    str0 = 'Screened'

                    plt.plot(np.nan, np.nan, '-',
                             markersize=6,
                             linewidth=0.5,
                             color='k',
                             label='Spectra')

                    plt.plot(visnirWave, mdn, '--',
                             markersize=3,
                             linewidth=2,
                             color=grey*np.array([1,1,1]),
                             label='Percentiles 25/50/75')
                    plt.plot(visnirWave, Q1, '--',
                             markersize=3,
                             linewidth=2,
                             color=grey*np.array([1,1,1]),
                             label='_')
                    plt.plot(visnirWave, Q3, '--',
                             markersize=3,
                             linewidth=2,
                             color=grey*np.array([1,1,1]),
                             label='_')
                    plt.plot(visnirWave, Sarle / 10, '--.',
                             markersize=3,
                             linewidth=1,
                             color=[0.1, 0.8, 0.3],
                             label=r'0.1 $\times$ Sarle')
                    plt.axhline(0.055, color=[0.1, 0.9, 0.3])
                plt.xticks(rotation=20)
                plt.text(1,1,'%s, N=%i' % (siteID,N),ha='right',va='top',fontsize=fontSize,transform = plt.gca().transAxes)
                # plt.ylim(0,70)
                if s0 == 11:
                    plt.legend(fontsize=fontSize, edgecolor=None, loc=(1.04, 0))
                plt.ylim([-.005, 0.07])
                if s0%3==0:
                    plt.ylabel(r'$\rho_{w}$',fontsize=fontSize)
                else:
                    plt.gca().axes.yaxis.set_ticklabels([])
                if s0>8:
                    plt.xlabel('Wavelength [nm]',fontsize=fontSize)
                else:
                    plt.gca().axes.xaxis.set_ticklabels([])

            plt.suptitle(groupIdx,fontsize=fontSize)
            plt.savefig(os.path.join(pathOut, 'PNG', 'SpectraSummary_%s.png' % (groupIdx)), bbox_inches='tight', dpi=fig.dpi)
            plt.close('all')

    if ('summary_histograms' in plotOptions) or ('all' in plotOptions):
        ############# Histograms: Summary
        print('Histograms: Summary')


        rgb2bands = {'MODIS':{'b':443,'g':555,'r':645},
                     'VIIRS':{'b':443,'g':551,'r':671},
                     'OLCI' :{'b':443,'g':560,'r':620}}

        bandsHistogram = {'rhow_median_b': {'min': -0.00200, 'max': 0.04400, 'N': 40},
                          'rhow_median_g': {'min': -0.00500, 'max': 0.01000, 'N': 40},
                          'rhow_median_r': {'min': -0.00220, 'max': 0.00210, 'N': 40},
                          'chl_median'   : {'min':  0.00000, 'max': 1.00000, 'N': 40}}

        grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution',
                    'EDB_winSize', 'EDB_protocol']
        index = 'Site ID'
        groupsDF = DFs2groups(DFs, EDBsMeta, grouping, index)

        fontSize = 12
        font = {'size': fontSize}
        matplotlib.rc('font', **font)

        for groupIdx, groupDF in groupsDF.items():
            protocol = groupIdx[groupIdx.index('SVC_VIS_PP'):]
            if protocol != 'SVC_VIS_PP':
                continue

            Sensor = groupIdx.split('_')[1]
            Platform = groupIdx.split('_')[0]

            sitesID = list(groupDF.keys())

            for prod in bandsHistogram.keys():
                fig = plt.figure(figsize=(10, 8), dpi=300)

                binEdges = np.linspace(bandsHistogram[prod]['min'], bandsHistogram[prod]['max'], bandsHistogram[prod]['N'])
                binWidth = binEdges[1] - binEdges[0]
                bins = binEdges[:-1] + binWidth / 2
                for s0,siteID in enumerate(sitesID):
                    DF = groupDF[siteID]

                    plt.subplot(4, 3, s0 + 1)

                    labelStr = 'Valid extractions'
                    markerStyle = '.-'
                    if prod.startswith('rhow_'):
                        bandTag = prod.split('_')[2]
                        band = rgb2bands[Sensor][bandTag]
                        prodID = prod.replace('_%s' % bandTag,'_%s' % band)
                    else:
                        prodID = prod

                    condQC = DF['Valid Extraction (all crit.)'].values.astype(bool)
                    data = DF.loc[condQC, prodID].copy()

                    # Eliminate Nans in the case the whole set of SatData is used
                    data = data[~ data.isna()]

                    N = len(data)
                    if N == 0:
                        mdn = np.nan; IQR = np.nan; sarle = np.nan
                    else:
                        mdn = np.median(data)
                        IQR = np.quantile(data, 0.75) - np.quantile(data, 0.25)
                        sarle = sarlesCoefficient(data)

                    counts, _ = np.histogram(data, bins=binEdges)
                    ax = plt.plot(bins, counts, markerStyle,
                                  markersize=6,
                                  linewidth=1,
                                  color='k',
                                  label='_')
                    plt.title(siteID,fontsize=fontSize)
                    plt.xticks(rotation=20)
                    if prod.startswith('rhow_'):
                        plt.text(0,1,'mdn=%.3f\nIQR=%.3f\nS=%.2f\nN=%i' % (mdn, IQR, sarle, N),ha='left',va='top',transform = plt.gca().transAxes)
                    else:
                        plt.text(1,1,'mdn=%.3f\nIQR=%.3f\nS=%.2f\nN=%i' % (mdn, IQR, sarle, N),ha='right',va='top',transform = plt.gca().transAxes)
                    # plt.legend(fontsize=int(np.round(fontSize*0.75)), edgecolor=None,loc='upper left')

                    if s0%3 == 0:
                        plt.ylabel('Occurrences',fontsize=fontSize)
                    # else:
                        # plt.gca().axes.yaxis.set_ticklabels([])

                    if s0>8:
                        if prod.startswith('rhow_'):
                            plt.xlabel(r'$\rho_{w}(%i)$' % band,fontsize=fontSize)
                        elif prod.startswith('chl_'):
                            plt.xlabel(r'$CHL[mg/m^3]$',fontsize=fontSize)
                    else:
                        plt.gca().axes.xaxis.set_ticklabels([])
                plt.suptitle('%s_%s_%s' % (Platform,Sensor,protocol),fontsize=fontSize)
                plt.savefig(os.path.join(pathOut, 'PNG','HistSummary_%s_%s.png' % (prod,groupIdx)), dpi=fig.dpi, bbox_inches='tight')
                plt.close('all')

    '''
    # MONTHLY

    print('Monthly series, per screening criterion')

    grouping = ['Platform', 'Sensor', 'Level', 'Processor', 'Collection', 'Resolution', 'EDB_winSize', 'EDB_protocol']
    index    = 'Site ID'
    groupsDF = DFs2groups(DFs,EDBsMeta,grouping,index)

    for groupIdx, groupDF in groupsDF.items():
        protocol = groupIdx[groupIdx.index('SVC_VIS_PP'):]
        if protocol != 'SVC_VIS_PP':
            continue
        tableFlag = True
        M = {}
        for siteID,DF in groupDF.items():
            _,DF['Months'],_ = seasons_months(DF.index)
            products_exclude = ('rhow_','ang_','chl_','aot_')
            products_exclude = [col for col in DF.columns if col.startswith(products_exclude)]

            M[siteID] = DF.drop(products_exclude,axis=1).groupby('Months').sum()

        flags = M[siteID].columns

        for flag in flags:
            fig = plt.figure(figsize=(12, 6), dpi=300)
            c0 = -1
            for siteID in groupDF.keys():
                c0+=1
                plt.plot(M[siteID].index,M[siteID][flag],marker=filled_markers[c0],color=colors[c0,:],linewidth=1,label=siteID)
            ax = plt.gca()

            xticksLabels = [m if int(m.split('-')[1])%2 == 1 else '' for m in M[siteID].index]
            plt.xticks(M[siteID].index,labels=xticksLabels,rotation=90)
            plt.xlabel('Month',fontsize=16)
            plt.ylabel('Number of Extractions',fontsize=16)
            # plt.ylim(-0.5,30)
            plt.legend(fontsize=16, loc=(1.04,0))
            plt.title('%s: %s' % (flag, groupIdx),fontsize=16)
            # Issues with names of files for Windows...
            flagStr = flag.replace('<', '-').replace('>', '-').replace('=', '-').replace('%', '').replace('.', '').replace(' ', '_')
            plt.savefig(os.path.join(pathOut,'PNG','Monthly_%s_%s.png' % (groupIdx, flagStr)),dpi=fig.dpi,bbox_inches='tight')
            plt.close('all')
    '''

if __name__ == '__main__':
    ############################################# CONFIG FILE #################################################
    '''
    # Config file must contain
    [global]
    path_CODE_HOME: path to EDB workflow code

    [satellite_datasets]
    satellite_datasets: /full/path/to/satellite_datasets.csv containing specifications on the sets of interest
    (Site ID,Lat,Lon,Platform,Sensor,Level,Processor,Collection,Resolution,path_to_SatData,path_to_minifiles,path_to_EDB,path_to_timeRanges)

    [workflow]
    workflow: minifiles, EDB

    [minifiles]
    path_BRDF_ADF: /full/path/to/BRDF_ADF file (in case of IPF_OLCI)
    miniFile_winSize: odd integer specifying the miniFile_winSize.

    [EDB]
    EDB_protocols_L1: a list of ', ' (COMMA+SPACE) separated protocol names for L1 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_protocols_L2: a list of ', ' (COMMA+SPACE) separated protocol names for L2 (whose attributes are detailed in path_CODE_HOME/protocols)
    EDB_winSizes:      a list of ', ' (COMMA+SPACE) separated odd integers (smaller or equal than miniFile_winSize)

    '''

    parser = argparse.ArgumentParser(description="Perform plots and provide statistics from set of EDBs.")
    parser.add_argument('-cf', '--config_file',
                        action='store',
                        dest='config_file',
                        metavar='CONFIG_FILE',
                        help='full path to config file')

    config_file = parser.parse_args()

    # Manual test
    # config_file.config_file = '/full/path/to/config_file.ini'

    ####################################################################################################################

    options = wfc.config2options(config_file.config_file)

    EDB2plot_main(options)

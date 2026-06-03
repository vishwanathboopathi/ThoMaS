import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

path_OLCIA = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SpectralResponse_S3A_OLCI.csv'
path_OLCIB = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SpectralResponse_S3B_OLCI.csv'
pathS5 = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SRF_S5.txt'
pathS6 = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SRF_S6.txt'

path_SYNSWIRA = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SpectralResponse_S3A_OLCI-SLSTR.csv'
path_SYNSWIRB = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/ANC/SRF/SpectralResponse_S3B_OLCI-SLSTR.csv'


s5 = pd.read_csv(pathS5, sep=r'\s+',skiprows=1,names=['wavenum','response'])
wl5 = 1/s5['wavenum']*10000000
s5['lambda'] = wl5
s5['lambda'] = np.round(s5['lambda']*1000)/1000
s5 = s5.sort_values(by='lambda',ignore_index=True)
s5 = s5[['lambda','response']]



s6 = pd.read_csv(pathS6, sep=r'\s+',skiprows=1,names=['wavenum','response'])
wl6 = 1/s6['wavenum']*10000000
s6['lambda'] = wl6
s6['lambda'] = np.round(s6['lambda']*1000)/1000
s6 = s6.sort_values(by='lambda',ignore_index=True)
s6 = s6[['lambda','response']]

fig = plt.figure()
ax1 = plt.subplot(1, 2, 1)
ax1.plot(s5['lambda'],s5['response'])
ax1 = plt.subplot(1, 2, 2)
ax1.plot(s6['lambda'],s6['response'])
plt.show()
plt.close('all')

s5d = s5['lambda'].values[0] - (s5['lambda'].values[1]-s5['lambda'].values[0])
s5u = s5['lambda'].values[-1] + (s5['lambda'].values[-1]-s5['lambda'].values[-2])

s5_cumsum = np.cumsum(s5['response'].values)
s5_median_idx = np.searchsorted(s5_cumsum, s5_cumsum[-1] / 2)
s5_weighted_median = s5['lambda'].values[s5_median_idx]

s6d = s5['lambda'].values[0] - (s6['lambda'].values[1]-s5['lambda'].values[0])
s6u = s5['lambda'].values[-1] + (s6['lambda'].values[-1]-s5['lambda'].values[-2])

s6_cumsum = np.cumsum(s6['response'].values)
s6_median_idx = np.searchsorted(s6_cumsum, s6_cumsum[-1] / 2)
s6_weighted_median = s6['lambda'].values[s6_median_idx]

oa = pd.read_csv(path_OLCIA,dtype='float')


s5_nominal = '%i.0' % s5_weighted_median
oa[s5_nominal] = 0.0

s6_nominal = '%i.0' % s6_weighted_median
oa[s6_nominal] = 0.0

oa = oa.iloc[:-1,:]

oa.loc[len(oa),'lambdas'] = s5d
oa = pd.concat(
    [oa, pd.DataFrame(0, index=range(len(s5)), columns=oa.columns)],
    ignore_index=True
)
oa.loc[(len(oa)-len(s5)):(len(oa)),['lambdas',s5_nominal]] = s5.values
oa.loc[len(oa),'lambdas'] = s5u


oa.loc[len(oa),'lambdas'] = s6d
oa = pd.concat(
    [oa, pd.DataFrame(0, index=range(len(s6)), columns=oa.columns)],
    ignore_index=True
)
oa.loc[(len(oa)-len(s6)):(len(oa)),['lambdas',s6_nominal]] = s6.values
oa.loc[len(oa),'lambdas'] = s6u
oa.loc[len(oa),'lambdas'] = 5000

oa = oa.fillna(0.0)

oa.to_csv(path_SYNSWIRA,index=False)
oa.to_csv(path_SYNSWIRB,index=False)

print('Wait')
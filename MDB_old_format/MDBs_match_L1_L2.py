import xarray as xr
import os
import workflow_common as wfc

def MDBs_match_L1_L2(paths0,site_IDs,platforms):
    for path0 in paths0:
        for site_ID in site_IDs:
            for platform in platforms:

                print(path0,site_ID,platform)

                pathL1 = path0 + '/MDB_%s_OLCI_L1_%s.nc' % (platform,site_ID)
                pathL2 = path0 + '/MDB_%s_OLCI_L2_%s.nc' % (platform,site_ID)

                MDB_L1 = xr.open_dataset(pathL1,engine='netcdf4',decode_times=False, decode_timedelta=False)
                MDB_L2 = xr.open_dataset(pathL2,engine='netcdf4',decode_times=False, decode_timedelta=False)

                PDUlist_L1 = [pdu.split('_')[7] for pdu in MDB_L1['satellite_PDU'].values]
                PDUlist_L2 = [pdu.split('_')[7] for pdu in MDB_L2['satellite_PDU'].values]

                PDU_inL1_in_L2 = [pdu for pdu in list(set(PDUlist_L1 + PDUlist_L2)) if (pdu in PDUlist_L1) and (pdu in PDUlist_L2)]

                PDUlist_L1 = [pdu for pdu in MDB_L1['satellite_PDU'].values if pdu.split('_')[7] in PDU_inL1_in_L2]
                PDUlist_L2 = [pdu for pdu in MDB_L2['satellite_PDU'].values if pdu.split('_')[7] in PDU_inL1_in_L2]

                s_id_L1 = [s_id for s_id in MDB_L1['satellite_id'].values if str(MDB_L1['satellite_PDU'].sel({'satellite_id':s_id}).values) in PDUlist_L1]
                s_id_L2 = [s_id for s_id in MDB_L2['satellite_id'].values if str(MDB_L2['satellite_PDU'].sel({'satellite_id':s_id}).values) in PDUlist_L2]

                MDB_L1 = MDB_L1.sel({'satellite_id':s_id_L1})
                MDB_L2 = MDB_L2.sel({'satellite_id':s_id_L2})

                os.remove(pathL1)
                os.remove(pathL2)

                wfc.store_netcdf(MDB_L1,pathL1)
                wfc.store_netcdf(MDB_L2,pathL2)

if __name__ == '__main__':

    # paths0    = ['/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_newMDB/MDB']
    # site_IDs  = ['MOBY']
    # platforms = ['S3A','S3B']
    # MDBs_match_L1_L2(paths0, site_IDs, platforms)
from main import ThoMaS_main
import os
import shutil

# 'Casablanca_Platform':'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Casablanca_Platform/config_file.ini',

config_files = {'Casablanca_Platform':'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Casablanca_Platform/config_file_L1.ini',
                'Galata_Platform'    :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Galata_Platform/config_file_L1.ini',
                'Gloria'             :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Gloria/config_file_L1.ini',
                'Gustav_Dalen_Tower' :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Gustav_Dalen_Tower/config_file_L1.ini',
                'Helsinki_Lighthouse':'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Helsinki_Lighthouse/config_file_L1.ini',
                'Lake_Erie'          :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Lake_Erie/config_file_L1.ini',
                'LISCO'              :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/LISCO/config_file_L1.ini',
                'Lucinda'            :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Lucinda/config_file_L1.ini',
                'Palgrunden'         :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Palgrunden/config_file_L1.ini',
                'Section-7_Platform' :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Section-7_Platform/config_file_L1.ini',
                'Socheongcho'        :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Socheongcho/config_file_L1.ini',
                'USC_SEAPRISM'       :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/USC_SEAPRISM/config_file_L1.ini',
                'Venise'             :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/AERONET_newMDB/Venise/config_file_L1.ini',
                'MOBY'               :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MOBY_newMDB/config_file_L1.ini',
                'BOUSSOLE'           :'/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/BOUSSOLE/config_file_L1.ini'}


# run ThoMaS for all config_files
for site,config_file in config_files.items():
    print("Running ThoMaS for site %s" % site)

    path0 = os.path.dirname(config_file)

    for dir in ['IDB']:
        if os.path.exists(os.path.join(path0,dir + '_M02')) and not os.path.exists(os.path.join(path0,dir)):
            os.rename(os.path.join(path0,dir + '_M02'),os.path.join(path0,dir))

    if os.path.exists(os.path.join(path0, 'satellite_datasets.csv')):
        os.remove(os.path.join(path0,'satellite_datasets.csv'))

    ThoMaS_main(config_file)

    # for dir in ['IDB', 'EDB', 'MDB']:
    #     os.rename(os.path.join(path0,dir),os.path.join(path0,dir + '_L1'))

# # run ThoMaS for all config_files
# for site,config_file in config_files.items():
#     path0 = os.path.dirname(config_file)
#     for dir in ['IDB','EDB','MDB',
#                  'IDB_M02','EDB_M02','MDB_M02',
#                  'IDB_noBRDF','EDB_noBRDF','MDB_noBRDF']:
#         if os.path.exists(os.path.join(path0,dir)):
#             shutil.rmtree(os.path.join(path0,dir))

# Copy all MDBs to common location
# for BRDF in ['noBRDF', 'M02']:
#     pathOut = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MDB_ALL/MDB_%s' % BRDF
#     for site,config_file in config_files.items():
#         pathInp = os.path.join(os.path.dirname(config_file),'MDB_%s' % BRDF)
#         filesInp = [os.path.join(pathInp,file) for file in os.listdir(pathInp)]
#         filesOut = [os.path.join(pathOut,file) for file in os.listdir(pathInp)]
#         print(BRDF,site)
#         for fileInp,fileOut in zip(filesInp,filesOut):
#             shutil.copy(fileInp,fileOut)

# pathInp = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MDB_ALL/MDB_%s'
# pathOut = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/MDB_ALL/MDB_plots'
# pltNum = -1
#
# plotsSetA = ['Rrs_AllBands_1_Spectra_1_satellite_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png',
#              'Rrs_AllBands_1_Spectra_2_insitu_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png',
#              'Rrs_AllBands_1_Spectra_3_difference_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png']
#
# plotsSetB = ['Rrs_AllBands_2_Scatter_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png',
#              'Rrs_AllBands_3_Absolute_Deviations_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png',
#              'Rrs_AllBands_4_Percentual_Deviations_S3A_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_%s_L2_3x3_%s.png']
#
# plotNum = -1
# for site,config_file in config_files.items():
#     print(site)
#     for BRDF in ['noBRDF', 'M02']:
#         for plot in plotsSetA:
#             plotNum += 1
#             src_file = os.path.join(pathInp % BRDF, plot % (protocol[site],site))
#             dst_file = os.path.join(pathOut, ('P%03d' % plotNum) + (plot % (protocol[site],site)) )
#             # print(src_file,dst_file)
#             shutil.copy(src_file, dst_file)
#
#     for BRDF in ['noBRDF', 'M02']:
#         for plot in plotsSetB:
#             plotNum += 1
#             src_file = os.path.join(pathInp % BRDF, plot % (protocol[site],site))
#             dst_file = os.path.join(pathOut, ('P%03d' % plotNum) + (plot % (protocol[site],site)) )
#             # print(src_file,dst_file)
#             shutil.copy(src_file, dst_file)
print('Done')
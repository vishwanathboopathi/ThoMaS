# import necessary packages
from datetime import datetime, timedelta
import os
import glob
from pathlib import Path
import pandas as pd

import SatData2vertices as S2V
import workflow_common as wfc


file_path = os.path.realpath(__file__)
dhusget = os.path.join(os.path.dirname(file_path),'dhusget_tmp')
if os.path.exists(dhusget):
    errStr = 'Please remove the following directory and re-run: %s' % dhusget
    raise ValueError(dhusget)

path_CODE_HOME = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB'

llt_sets = pd.read_csv(os.path.join(path_CODE_HOME,'latlontime_config.csv'),header=0, dtype=str).fillna('NA')

pathOut = '/tcenas/s3optcal/workdata/ocean_colour/mdb/SatDataVertices/tmp'

# if os.path.exists(pathOut):
#     shutil.rmtree(pathOut)

platforms = ['S3A','S3B']

# date initialisation
# startDate = datetime(2021, 4, 27)
# endDate   = datetime(2022, 3, 1)

startDate = datetime(2022, 1, 26)
endDate   = datetime(2022, 2, 15)

# stores 31 days that can be added
addDays = timedelta(days=1)

while startDate <= endDate:
    year  = startDate.year
    month = startDate.month
    day   = startDate.day

    date = '%i%02d%02d' % (year,month,day)

    for eighths in range(8):
        startTime = startDate+timedelta(days= eighths/8   )
        endTime   = startDate+timedelta(days=(eighths+1)/8)

        startTime = '%i-%02d-%02dT%02d:00:00.000Z' % (startTime.year,startTime.month,startTime.day,startTime.hour)
        endTime   = '%i-%02d-%02dT%02d:00:00.000Z' % (endTime.year  ,endTime.month  ,endTime.day  ,endTime.hour  )

        os.system('bash /tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/latlontime2SatData_tests/coda2SatDataVertices.sh -s %s -e %s -o %s' % (startTime,endTime,pathOut))

    for platform in ['S3A','S3B']:
        pathDay   = os.path.join(pathOut, platform, str(year), '%02d' % month, '%02d' % day)
        if not os.path.exists(pathDay):
            Path(pathDay).mkdir(parents=True, exist_ok=False)

        prods = glob.glob(os.path.join(pathOut,platform + '_*'))
        for prod in prods:
            print(os.path.basename(prod))
            newPath = os.path.join(pathDay,os.path.basename(prod))
            os.rename(prod,newPath)

        setInfo = {}
        setInfo['Platform'] = platform
        setInfo['Sensor'] = 'OLCI'
        setInfo['Processor'] = 'IPF'
        setInfo['Level'] = 'L2'
        setInfo['Resolution'] = 'FR'

        options = {}
        options['miniFile_winSize'] = '25'
        options['path_CODE_HOME']   = path_CODE_HOME

        FS = wfc.fileStruct(setInfo,options)

        llt_set = llt_sets.loc[llt_sets.Platform == platform,:].squeeze()
        llt_set['path_to_lltdir'] = os.path.join(pathOut,platform)
        S2V.SatDataVertices_date(FS, llt_set, date=date)

    # add a month
    startDate += addDays

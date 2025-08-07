import requests
import urllib.request
import os
import xarray as xr
import matplotlib.pyplot as plt
from netCDF4 import Dataset

# url = 'https://oceandata.sci.gsfc.nasa.gov/api/file_search'
#
# payload = {
#     "results_as_file": "1",
#     "sensor_id": "51",
#     "sdate": "2025-05-25 00:00:00",
#     "edate": "2025-05-26 11:14:32",
#     "subType": "1",
#     "addurl": "1"
# }
#
# svc_files_search = requests.post(url, data=payload)
#
# svc_files = svc_files_search.text.split('\n')
#
# # Print raw response text (same as wget -O -)
# for svc_file in svc_files[0:3]:
#     pathout = os.path.join('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/maronet',os.path.basename(svc_file))
#     # print('Saving to %s' % pathout)
#     # urllib.request.urlretrieve(svc_file, pathout)
#
#     response = requests.get(svc_file)
#     if response.status_code == 200:
#         with open(pathout, 'wb') as f:
#             f.write(response.content)
#         print("Downloaded successfully")
#     else:
#         print(f"Failed to download, status code: {response.status_code}")
#
# path0 = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/maronet/maronet.aus.20250525_022248.L1B.nc'
#
# maronet = xr.open_dataset(path0, engine='netcdf4')

# import os
# import requests
#
# svc_files = [
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022248.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022858.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250526_022249.L1B.nc'
# ]
#
# for svc_file in svc_files:
#     pathout = os.path.join('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/maronet',os.path.basename(svc_file))
#     print(f'Downloading {svc_file} to {pathout}')
#
#     try:
#         response = requests.get(svc_file, stream=True)
#         response.raise_for_status()  # Raises an HTTPError for bad responses
#
#         with open(pathout, 'wb') as f:
#             for chunk in response.iter_content(chunk_size=8192):
#                 f.write(chunk)
#         print("Downloaded successfully")
#
#     except requests.exceptions.RequestException as e:
#         print(f"Failed to download {svc_file}: {e}")
#
# import os
# from urllib.request import urlretrieve
#
# svc_files = [
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022248.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022858.L1B.nc',
#     'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250526_022249.L1B.nc'
# ]
#
# for svc_file in svc_files:
#     pathout = os.path.join('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/maronet',os.path.basename(svc_file))
#     print(f'Downloading {svc_file} to {pathout}')
#
#     try:
#         urlretrieve(svc_file, pathout)
#         print("Downloaded successfully")
#     except Exception as e:
#         print(f"Failed to download {svc_file}: {e}")
#
# maronet = Dataset(path0, 'r')
#
# pathOut = '/tcenas/s3optcal/workdata/ocean_colour/mdb/MDBOCDB_tools/EDB/maronet_blue.png'
#
# fig = plt.figure()
# plt.subplot(1,2,1)
# plt.plot(maronet['blue']['Es_wavelength'][:],maronet['blue']['Es'][:])
# plt.plot(maronet['blue']['Lw_wavelength'][:][0,...],maronet['blue']['Lw'][:][0,...])
#
# plt.subplot(1,2,2)
# plt.plot(maronet['red']['Es_wavelength'][:],maronet['red']['Es'][:])
# plt.plot(maronet['red']['Lw_wavelength'][:][0,...],maronet['red']['Lw'][:][0,...])
#
# plt.savefig(pathOut, dpi=300, bbox_inches='tight')

import os
import requests
from requests.auth import HTTPBasicAuth

responseIP = requests.get("https://api.ipify.org")
print("My public IP is:", responseIP.text)

pathOut = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/maronet'

# NASA Earthdata credentials
username = 'juancho.gossn1'
password = '.apicijig.1990'

svc_files = [
    'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022248.L1B.nc',
    'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250525_022858.L1B.nc',
    'https://oceandata.sci.gsfc.nasa.gov/getfile/maronet.aus.20250526_022249.L1B.nc'
]

for svc_file in svc_files:
    pathout = os.path.join(pathOut, os.path.basename(svc_file))
    print(f'Downloading {svc_file} to {pathOut}')

    try:
        # Create a session to handle authentication cookies
        with requests.Session() as session:
            session.auth = (username, password)

            # First request to get the authentication cookie
            auth_url = 'https://urs.earthdata.nasa.gov'
            session.get(auth_url)

            # Now download the file
            response = session.get(svc_file, stream=True)
            response.raise_for_status()

            with open(pathout, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
            print("Downloaded successfully")

    except requests.exceptions.RequestException as e:
        print(f"Failed to download {svc_file}: {e}")
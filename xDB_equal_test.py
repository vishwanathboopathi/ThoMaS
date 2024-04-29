from netCDF4 import Dataset
import numpy as np


def are_xDB_files_equal(file1_path, file2_path):
    # Open the NetCDF files
    file1 = Dataset(file1_path, 'r')
    file2 = Dataset(file2_path, 'r')

    out = True

    # Check if dimensions are equal
    if list(file1.dimensions) != list(file2.dimensions):
        print('Dimensions list is different')
        out = False
    else:
        for d in list(file1.dimensions):
            if file1.dimensions[d].size != file2.dimensions[d].size:
                print('Dimension "%s" size is different' % d)
                out = False

    # Check if variables are equal
    for var_name in sorted(list(set(list(file1.variables) + list(file1.variables)))):
        if var_name not in file2.variables:
            print('%s present in %s but not in %s' % (var_name, file1, file2))
            out = False
        elif var_name not in file1.variables:
            print('%s present in %s but not in %s' % (var_name, file2, file1))
            out = False
        else:
            var1 = file1.variables[var_name]
            var2 = file2.variables[var_name]
            try:
                if not np.all(var1[:].mask == var2[:].mask):
                    print('variable "%s" is different' % var_name)
                    out = False
                elif not np.allclose(var1[:].data, var2[:].data, rtol=1e-05, atol=1e-08, equal_nan=True):
                    print('variable "%s" is different' % var_name)
                    out = False
            except:
                if not np.all(var1[:] == var2[:]):
                    print('variable "%s" is different' % var_name)
                    out = False
    # Check if global attributes are equal
    for att in sorted(list(set(list(file1.__dict__) + list(file1.__dict__)))):
        if att not in file2.__dict__:
            print('%s present in %s but not in %s' % (att, file1, file2))
            out = False
        elif att not in file1.__dict__:
            print('%s present in %s but not in %s' % (att, file2, file1))
            out = False
        elif file1.__dict__[att] != file2.__dict__[att]:
            if att != 'creation_time':
                print('Attribute "%s" is different' % att)
                out = False


    # Close the NetCDF files
    file1.close()
    file2.close()

    if out:
        print("xDB files are EQUAL:\n%s\n%s" % (file1_path, file2_path))
    else:
        print("xDB files are NOT EQUAL:\n%s\n%s" % (file1_path, file2_path))

    return out

# TEST
# file1_path = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/HyperCP_outputs/EDB/EDB_S3B_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_5x5_ThoMaS_HyperCP.nc'
# file2_path = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/HyperCP_outputs/EDB_0/EDB_S3B_OLCI_L2_IPF_OL__L2M.003_FR_EUMETSAT_standard_L2_5x5_ThoMaS_HyperCP.nc'
# result = are_xDB_files_equal(file1_path, file2_path)
import numpy as np

import workflow_common as wfc

class tsm_algorithms:

    class Han2016_LUTs:
        # LUT coefficients
        AL = { 'SEAWIFS':391.161,  'OLCI':396.005,  'MERIS':396.005,  'MODIS':404.400,  'VIIRS':389.471,  'VIIRS_NIR':389.471, 'OLI':346.353}
        BL = { 'SEAWIFS':0.5,      'OLCI':0.5,      'MERIS':0.5,      'MODIS':0.5,      'VIIRS':0.5,      'VIIRS_NIR':0.5,     'OLI':0.5}
        AH = { 'SEAWIFS':1336.584, 'OLCI':1208.481, 'MERIS':1208.481, 'MODIS':1214.669, 'VIIRS':1234.599, 'VIIRS_NIR':198.675, 'OLI':1221.390}
        BH = { 'SEAWIFS':0.3864,   'OLCI':0.3375,   'MERIS':0.3375,   'MODIS':0.3394,   'VIIRS':0.3439,   'VIIRS_NIR':0.3951,  'OLI':0.3329}
        HT = { 'SEAWIFS':0.04,     'OLCI':0.04 ,    'MERIS':0.04,     'MODIS':0.04,     'VIIRS':0.04,     'VIIRS_NIR':0.04,    'OLI':0.045}

    ###
    # SPM computation, negative values are ignored
    ##
    # INPUTS
    # rrs670 : rrs = Rw/ PI
    # idCap  : Sensor ID, see above, [idSEAWIFS, idMODIS, idVIIRS, idVIIRSNIR...]
    # rrsNIR : Set this value if you want to use VIIRS NIR wavelength, else this must be initilaise with a negative value
    @staticmethod
    def Han2016(EDB, NIR_flag=False):

        LUT = tsm_algorithms.Han2016_LUTs

        sensor = EDB.attrs['Sensor']

        sensor_branch = sensor
        if NIR_flag:
            sensor_branch += '_NIR'

        if sensor_branch not in LUT.AL:

            errorStr = 'Han et al. 2016 TSM algorithm not implemented for sensor %s' % sensor

            if NIR_flag:
                errorStr += ' using a NIR band.'

            raise ValueError(errorStr)

        red_band = EDB['Rrs_bands'].values[(np.abs(EDB['Rrs_bands'].values - 670)).argmin()]
        rrs670 = EDB['Rrs'].sel({'Rrs_bands': red_band}).values

        tsm = 0 * rrs670

        if NIR_flag:
            NIR_band = EDB['Rrs_bands'].values[(np.abs(EDB['Rrs_bands'].values - 750)).argmin()]
            rrsNIR = EDB['Rrs'].sel({'Rrs_bands': NIR_band}).values
        else:
            rrsNIR = rrs670

        SH = LUT.HT[sensor_branch]

        SPML = LUT.AL[sensor_branch] * ( (np.pi*rrs670) / (1. - (np.pi*rrs670) / LUT.BL[sensor_branch]))
        SPMH = LUT.AH[sensor_branch] * ( (np.pi*rrsNIR) / (1. - (np.pi*rrsNIR) / LUT.BH[sensor_branch]))

        WL = np.log10(.04) - np.log10(rrs670)
        WH = np.log10(rrs670) - np.log10(.03)

        condL = rrs670 < 0.030
        condM = (rrs670 >= 0.030) & (rrs670 <= SH)
        condH = (rrs670 >= 0.030) & (rrs670 >  SH)

        tsm[condL] = SPML[condL]
        tsm[condM] = ((WL*SPML + WH*SPMH) / (WL+WH))[condM]
        tsm[condH] = SPMH[condH]

        return tsm

    @staticmethod
    def main(EDB, algorithm):
        if algorithm == 'Han2016':
            tsm = tsm_algorithms.Han2016(EDB, NIR_flag=False)
        elif algorithm == 'Han2016-NIR':
            tsm = tsm_algorithms.Han2016(EDB, NIR_flag=True)
        else:
            raise ValueError('Alternative TSM algorithm "%s" not implemented' % algorithm)

        EDB['tsm'] = (('extractions', 'rows', 'columns'), tsm)
        EDB['tsm'].attrs['units'] = 'g.m-3'
        EDB['tsm'].attrs['standard-name'] = 'Total suspended matter mass-to-volume concentration'

        return EDB


def EDB_add_products_main(EDB, options):

    for coll in ['CollectionAlias', 'CollectionHash', 'Collection']:
        EDB_add_products_list = options.get('EDB_add_products_%s' % EDB.attrs[coll])
        if EDB_add_products_list is not None:
            break

    if EDB_add_products_list is None:
        EDB_add_products_list = options.get('EDB_add_products')

    EDB_add_products_list = wfc.splitS(EDB_add_products_list)

    if EDB_add_products_list is None:
        EDB_add_products_list = []

    for prod_algorithm in EDB_add_products_list:

        prod, algorithm = '_'.join(prod_algorithm.split('_')[:-1]), prod_algorithm.split('_')[-1]

        if prod == 'tsm':
            if 'tsm' in EDB:
                del EDB['tsm']
                wfc.printSpec('Replacing "%s" by new algorithm: %s' % (prod, algorithm))
            else:
                wfc.printSpec('Adding "%s" following algorithm: %s' % (prod, algorithm))
            EDB = tsm_algorithms.main(EDB, algorithm)
        else:
            raise ValueError('Alternative algorithms for %s not supported' % prod)

    return EDB
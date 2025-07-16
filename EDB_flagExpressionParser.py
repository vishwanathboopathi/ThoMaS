import numpy as np
import xarray as xr
import inspect
import operator
from collections import OrderedDict

import workflow_common as wfc

class operatorsContainer:
    '''Purpose: contains the operator dictionaries.'''
    def __init__(self):
        # ops: An ordered dictionary with basic logical and math operations (hardcoded in this script).
        # The order follows the priority that will be given in case the expression lacks parentheses.
        # e.g. A+B*C --> A+(B*C)
        self.ops = OrderedDict({
                    '&' : lambda x,y: np.logical_and(x,y),
                    '|' : lambda x,y: np.logical_or(x,y),
                    '>=': operator.ge, '>': operator.gt,
                    '<=': operator.le, '<': operator.lt,
                    '!=': operator.ne, '=': operator.eq,
                    '+' : operator.add,'-' : operator.sub,
                    '*' : operator.mul,'/' : operator.truediv,
                    '!' : lambda x: np.logical_not(x)
                    })

        # ops_arrays: An array with basic operators that will apply over numpy.arrays.
        # The synthax to include arrays in the non-operational flag definitions is,
        # e.g. as in Bailey et al. 2006 for SeaWIFS:
        # median[Rrs:cv{412};Rrs:cv{443};Rrs:cv{490};Rrs:cv{510};Rrs:cv{555}]>15
        self.ops_arrays = {}
        self.ops_arrays['mean']      = lambda x: np.mean(x, axis=-1)
        self.ops_arrays['max']       = lambda x: np.max(x, axis=-1)
        self.ops_arrays['min']       = lambda x: np.min(x, axis=-1)
        self.ops_arrays['median']    = lambda x: np.median(x, axis=-1)
        self.ops_arrays['sum']       = lambda x: np.sum(x, axis=-1)
        self.ops_arrays['nanmean']   = lambda x: np.nanmean(x, axis=-1)
        self.ops_arrays['nanmax']    = lambda x: np.nanmax(x, axis=-1)
        self.ops_arrays['nanmin']    = lambda x: np.nanmin(x, axis=-1)
        self.ops_arrays['nanmedian'] = lambda x: np.nanmedian(x, axis=-1)
        self.ops_arrays['nansum']    = lambda x: np.nansum(x, axis=-1)

        def flag_free_fraction(product_flags=None,winSize=None):
            '''
            Purpose: Retrieve the number of non-flagged pixels.
            product: a np.array of size winSize x winSize, unused.
            product_flags: a np.array of Booleans of size winSize x winSize.
            winSize: an integer, odd.
            '''

            if product_flags is None:
                raise ValueError('flag_free_fraction should always be referred to a specific product, e.g. Rrs:flag_free_fraction')

            try:
                winSize   = int(winSize)
            except:
                raise ValueError('winSize must be an integer!')

            fff = np.sum(product_flags==0,axis=tuple(range(1, product_flags.ndim)))/(winSize**2)

            return fff


        def Ilori_2019_central(product_flags=None,winSize=None):
            '''
            Purpose: Retrieve boolean numpy array of size winSize x winSize, False everywhere except in the middle
            square of size "half" (rounded to nearest odd number, 2.5-->3) of the original array, following Ilori et al. 2019 protocol.
            product: a np.array of size winSize x winSize, unused.
            product_flags: a np.array of Booleans of size winSize x winSize, unused.
            winSize: an integer, odd.
            '''

            if product_flags is None:
                raise ValueError('Ilori_2019_central takes EDB shape as input')

            try:
                winSize = int(winSize)
            except:
                raise ValueError('winSize must be an integer!')

            # Half the window size, rounded to the nearest odd number.
            winSizeIn = int((winSize/2) // 2 * 2 + 1)

            extractions_number = np.shape(product_flags)[0]

            Ilori_flagged = np.zeros((extractions_number,winSize,winSize),dtype=bool)
            Ilori_flagged[:,(winSize-winSizeIn)//2:(winSize+winSizeIn)//2,(winSize-winSizeIn)//2:(winSize+winSizeIn)//2] = True
            return Ilori_flagged

        def central_pixel(product_flags=None,winSize=None):
            '''
            Purpose: Retrieve boolean numpy array of size winSize x winSize, True everywhere except in the central pixel.
            product: a np.array of size winSize x winSize, unused.
            product_flags: a np.array of Booleans of size winSize x winSize, unused.
            winSize: an integer, odd.
            '''

            if product_flags is None:
                raise ValueError('central_pixel takes EDB shape as input')

            try:
                winSize = int(winSize)
            except:
                raise ValueError('winSize must be an integer!')

            # Get centroid position.
            centroid_position = int(winSize//2)

            extractions_number = np.shape(product_flags)[0]

            central_flagged = np.ones((extractions_number,winSize,winSize),dtype=bool)
            central_flagged[:,centroid_position,centroid_position] = False
            return central_flagged

        self.ops_special = {}
        self.ops_special['flag_free_fraction'] = flag_free_fraction
        self.ops_special['Ilori_2019_central'] = Ilori_2019_central
        self.ops_special['central_pixel'     ] = central_pixel

def add_missing_braces(flagCond,brace_type='()'):
    '''
    Purpose: Add explicitly braces that were assumed implicitly in the flagCond string.
    flagCond: A string indicating a boolean condition mixing operational flags and operational products.
        This string should at least contain one operator, otherwise an error wll be raised.
    brace_type: a string indicating the brace type, can be '()', '[]' or '{}'

    returns
    flagCond: Now with all the parentheses co-located explicitly.
    '''

    ops = operatorsContainer().ops

    # Find all the operators (keys) in ops that are present in flagCond:
    try:
        opFlag = [op for op in ops.keys() if op in flagCond][0]
    except:
        raise ValueError('Invalid expression %s' % ''.join(flagCond))

    # Last one in opsInInput has 'priority'
    # e.g. A+B+C --> (A+B)+C
    # e.g. A/B/C --> (A/B)/C
    opFlagIdx = np.where(np.array(flagCond) == opFlag)[0][-1]

    # The main operator in term should not be neither at the end nor at the beginning.
    # OBS: an initial "~" should never be the main operator:
    #     1. A term like "~ A" should not be inputted in this function, since it's trivial.
    #     2. Any other term where operators from "ops" were detected should always have
    #        non-null left_element and a right_element terms sorrounding the detected main operator:
    #        e.g. "A + B > 9*C + D" makes sense: (A + B) > (9*C + D)
    #             but "A + B >" doesn't.
    if (opFlagIdx == 0) or (opFlagIdx == len(flagCond)):
        raise ValueError('The inputted term (%s) is not in a good format for this function. '
                         'Check syntax of the flag condition' % ''.join(flagCond))

    flagCond = ['%s%s%s' % (brace_type[0],el,brace_type[1]) if ' ' in el else el for el in flagCond]
    flagCond = '%s%s%s %s %s%s%s' % (brace_type[0],
                                    ''.join(flagCond[:opFlagIdx]),
                                     brace_type[1],
                                     opFlag,
                                     brace_type[0],
                                     ''.join(flagCond[opFlagIdx+1:]),
                                     brace_type[1])

    return flagCond

def flagCond_accomodate_spaces(flagCond):
    '''
    Purpose: put spaces around math/logical operators and remove other spaces...
    flagCond: A string indicating a boolean condition mixing operational flags and operational products.

    Returns:
        flagCond, but with the proper spaces.
    '''

    ops = operatorsContainer().ops

    if '@' in flagCond:
        raise ValueError('The @ sign is forbidden in non-operational flag definitions! Check %s' % flagCond)

    # Eliminate all spaces initially
    flagCond = flagCond.replace(' ','')
    # Put spaces around operators
    for op in ops:
        flagCond = flagCond.replace(op,' %s ' % op)
    # Check issue with operators of two characters (>=, <=, !=)
    for op in ops:
        if len(op) == 2:
            opChar = (op[0],op[1])
            flagCond = flagCond.replace(' %s  %s ' % opChar, '%s%s' % opChar)

    # If term ends with space, it means that it ended with an operator: ERROR
    if flagCond[-1] == ' ':
        raise ValueError('Check the validity of the flag condition, term ending with operator: %s' % flagCond)

    return flagCond

def parse_braces(flagCond,brace_type='()',parse_char=' ',binary_op_flag=True):
    '''
    Purpose: parse flag condition string according to main braces of type 'brace_type' '()', '{}', or '[]' and parse_char ' '.
    Retrieves a list.
        e.g. '(A + B) * (B + C / (D + E))' is parsed as ['A + B', '*', 'B + C / (D + E)']

    flagCond: a string, the flag condition.
    brace_type: a string indicating the brace type, can be '()', '[]' or '{}'. Default is '()'
        e.g. if brace_type = '()', then
            'A + (B / C)' --> ['A', '+', 'B / C']
        e.g. if brace_type = '[]', then
            'median[Rrs:cv{410};Rrs:cv{560}]' --> ['median','Rrs:cv{410};Rrs:cv{560}']
    parse_char: a string, used to parse the expression (outside of main braces!). Default is ' '.
    binary_op_flag: a Boolean. Indicates whether this is parsing a unary/binary (True) or an array operation (False).
        Default is True
    Returns:
        flagParsed, a list of strings coming from flagCond parsed according to the description above.
    '''

    # "level" stands for the brace "layer".
    level = 0
    flagParsed0 = list(flagCond)
    errorFlag =  False

    for c0,c in enumerate(flagCond):
        # Find whether character
        if c == brace_type[0]:
            # Identify main starting brace
            if level == 0:
                # Tag it with special character @
                flagParsed0[c0] = '@'
            level += 1
        elif c == brace_type[1]:
            level -= 1
            # Identify main ending brace
            if level == 0:
                # Tag it with special character @
                flagParsed0[c0] = '@'
        # Level should never be negative (would be the case for e.g. ")A + B("
        if level < 0:
            errorFlag = True
    # Final level should be always 0 (otherwise unbalanced braces!)
    if level != 0:
        errorFlag = True
    if errorFlag:
        raise ValueError('Check braces "%s" and "%s" in the expression "%s"' % (brace_type[0],brace_type[1],flagCond))

    # Parse according to main braces (replacement chracter @) and split according to spaces out of main braces
    flagParsed0 = (''.join(flagParsed0)).split('@')
    flagParsed = []
    for s0,s in enumerate(flagParsed0):
        # if s0 is even, then outside main parentheses: split according to spaces
        if s0 % 2 == 0:
            flagParsed = flagParsed + s.split(parse_char)
        else:
            flagParsed = flagParsed + [s]

    # Remove extra spaces and empty strings.
    flagParsed = [c.strip() for c in flagParsed if c]

    if (len(flagParsed) == 1) and flagParsed[0].startswith(brace_type[0]) and flagParsed[0].endswith(brace_type[1]):
        # If single element and has braces, remove the - unnecessary braces -
        flagParsed = parse_braces(flagParsed[0])
    elif (len(flagParsed) > 3) and binary_op_flag:
        # If more than 3 elements and this is suppsed to be a binary or unary operation, then braces are missing!
        flagParsed = parse_braces(add_missing_braces(flagParsed, brace_type=brace_type))

    if binary_op_flag:
        ops = operatorsContainer().ops
        # Acommodate spaces for each element
        flagParsed = [flagCond_accomodate_spaces(c) if c not in ops else c for c in flagParsed]

    return flagParsed

def evaluate_flag_or_product(flagProdStr,EDB,inputType='EDB'):
    '''
    Purpose: Evaluate "elementary" i. number, ii. flag, ii. product, or iii. product statistic
        Examples:
            0) '60', a number
            1) 'WATER', an elementary operational flag
            2) 'sza', an elementary (ancillary) product
            3) 'Rrs{1020}' an elementary spectral product specified at single band - nominal wavelength 1020 nm.
            3) 'Rrs{400...700}' an elementary spectral product specified at a wavelength range [400 - 700] nm.
                NB: Bands whose nominal wavelength fall out of [400 - 700] nm will not be selected.
            4) 'Rrs{...700}' same as 3, but in this case all bands up to 700 nm.
            5) 'Rrs{400...}' same as 3, but in this case all bands from 400 nm on.
            6) 'Rrs{...}' all available bands.
            7) 'Rrs:cv{400...700}', a product statistic (cv: coefficient of variation) at the range [400 - 700] nm.

    flagProdStr: a string, as in the examples above.
    EDB: Extraction Data Base file, an xarray Dataset.
    inputType: a string, the option in which this function operates... Default: 'EDB'

    Returns:
    values: an array of Booleans, or a single Boolean, the value corresponding to the elementary product expression.
    singleBand: a flag, either True or False. If array corresponds to a single band, then True. This is the case
                for examples 0 to 3 above.
    '''

    # By default, 'singleBand' is True
    singleBand = True

    # Only 'EDB' option currently supported.
    if inputType != 'EDB':
        raise ValueError('Input type %s still not implemented' % inputType)

    # Import special operators, e.g. "flag_free_fraction"
    ops_special = operatorsContainer().ops_special

    # Parse to assess whether wavelengths are specified in flagProdStr, in the form prod{wavelength(s)}
    flagProdParsed = parse_braces(flagProdStr,brace_type='{}',binary_op_flag=False)

    # Parse to assess whether it's a product (e.g. 'Rrs'), or
    # a product statistic/special operation (e.g. "Rrs:cv", "Rrs:flag_free_fraction")
    flagProdParsed[0] = flagProdParsed[0].split(':')

    prod_stat = flagProdParsed[0]
    prod = prod_stat[0]

    if len(prod_stat) == 1: # No specification of statistic (e.g. "Rrs", "Rrs{560.0}")
        try: # a float
            values = float(prod)
        except:
            if prod in EDB.variables:
                values = EDB[prod]
            else: # a flag or a "special operator" (e.g. flag_free_fraction, Ilori_2019_central)
                if prod in EDB['flags'].flag_meanings.split(' '):
                    values, _ = wfc.flag_data(EDB['flags'], [prod])
                else:
                    if prod in ops_special:
                        values = ops_special[prod](winSize=EDB.attrs['EDB_winSize'],
                                                   product_flags=wfc.flag_data(EDB['flags'],(EDB['flags'].flag_meanings).split(' '))[0])
                    else:
                        raise ValueError('%s should be either an operational flag, a product or a "special flag" '
                                         '(e.g. "flag_free_fraction", "Ilori_2019_central")! '
                                         'Check definition of non-operational flag in extraction protocol.' % flagProdStr)
    elif len(prod_stat) == 2: # Statistic or special operations over a product
        if prod_stat[-1] not in ops_special:
            try:
                values = EDB['_'.join(prod_stat)].sel({'stats_stages':'final'})
            except:
                raise ValueError('Unable to read %s and/or extract the stats in stage "final"' % '_'.join(prod_stat))
        else:
            values = ops_special[prod_stat[-1]](winSize=EDB.attrs['EDB_winSize'],
                                            product_flags=wfc.flag_data(EDB['flags_protocol'],(EDB[prod].flags_protocol).split(' '))[0])
    else:
        raise ValueError('Invalid expression %s, check flag definition!' % flagProdStr)

    # Wavelength(s) specified
    if len(flagProdParsed) == 2:
        # Check whether product is actually spectral
        if prod + '_bands' not in EDB[prod].dims:
            raise ValueError('%s is not a spectral product! Check flag expression "%s"' % (prod,flagProdStr))

        # Select queried bands
        prodBands = EDB[prod + '_bands'].values
        prodBandsIdx = np.zeros(np.shape(prodBands),dtype=bool)
        errorStr = 'Check expression {%s}' % flagProdParsed[1]
        bands = flagProdParsed[1].split(';')
        for band in bands:
            try:# Single band
                prodBandsIdx[prodBands == float(band)] = True
            except:
                bandRange = band.split('...')
                try:
                    assert(len(bandRange) == 2)

                    if not bandRange[0]:
                        bandRange[0] = float('-inf')
                    if not bandRange[1]:
                        bandRange[1] = float('inf')

                    bandRange = [float(b) for b in bandRange]
                except:
                    raise ValueError(errorStr)
                prodBandsIdx[(prodBands>=bandRange[0]) & (prodBands<=bandRange[1])] = True
        prodBands = prodBands[prodBandsIdx]
        values = values.sel({prod + '_bands':prodBands})

        # multiple bands?
        if len(prodBands) > 1:
            singleBand = False

    elif len(flagProdParsed) > 2:
        raise ValueError('Invalid expression %s, check flag definition!' % flagProdStr)

    # Squeeze if single band of spectral product is outputted and transform to numpy if still an xarray:
    try:
        if (prod + '_bands' in values.dims) and (len(values[prod + '_bands']) == 1):
            values = values.squeeze(dim=prod + '_bands')
        values = values.values
    except:
        pass

    # Transform to float if 1D array
    try:
        assert(np.issubdtype(values.dtype, np.number))
        values = float(values)
    except:
        pass

    return values,singleBand

def solve_elementary_term(inputTerm,EDB):
    '''
    Purpose: Solve (give values) to inputTerm.

    inputTerm: a string. inputTerm should be either
        1) an "element" (flag or product or product statistic),
            a) product, e.g. 'sza'
            b) product{band}, e.g. 'Rrs{560.0}'
            c) product:stat, e.g. 'Rrs:cv'
            f) product:stat{band}, e.g. 'Rrs:cv{560.0}', or
        2) an operator-array pair with the syntax 'operator[array]'. Each element of the array can be
                an element or
                an operator-array pair itself:
            e.g.
            a) 'median[Rrs:cv{412};Rrs:cv{443};Rrs:cv{490};Rrs:cv{510};Rrs:cv{555}]' (as in Bailey and Werdell 2006)
                --> in this example, the array is composed of "elements"
            b) 'median[Rrs:cv{412};mean[Rrs:cv{443};Rrs:cv{490}]]' (just a cumbersome example...)
                --> in this example, the array is composed of an element and an operator-array pair,
                    whose array is composed by two elements
    EDB: Extraction Data Base file, an xarray Dataset.

    Returns:
        outputValues: A numpy array with the values - extracted from EDB - corresponding to inputTerm
    '''

    # If True, the band dimension will be added so that numpy does not crash
    singleBand = True

    # Import array operators
    ops_arrays = operatorsContainer().ops_arrays

    # Is it elementary or contains array operation?
    parsedTerm = parse_braces(inputTerm,brace_type='[]',parse_char=';',binary_op_flag=False)

    if len(parsedTerm) == 1: # elementary: a flag or a product or a product statistic (e.g. mean)
        outputValues,singleBand = evaluate_flag_or_product(parsedTerm[0],EDB)
    elif len(parsedTerm) == 2: # Then array operation
        # arrayOp
        try:
            arrayOp = ops_arrays[parsedTerm[0]]
        except:
            raise ValueError(('Check flag condition: "%s" not a valid array operator.'
                              ' Valid array operators are: %s' % (parsedTerm[0],', '.join(ops_arrays.keys()))))

        arrayParsed0 = parse_braces(parsedTerm[1],brace_type='[]',parse_char=';',binary_op_flag=False)

        # Fix to keep subordinate operator-array pairs together.
        #   e.g. if array is [A;mean[B;C]] then
        #       parsedTerm[1] = 'A;mean[B;C]'
        #       arrayParsed0  = ['A','mean','B;C']
        #       arrayParsed   = ['A','mean[A;B]']
        arrayParsed = []
        for e0,el in enumerate(arrayParsed0):
            if el in ops_arrays:
                if e0 == len(arrayParsed0):
                    raise ValueError('Check flag condition: %s not a valid array operator.' % inputTerm)
                arrayParsed = arrayParsed + ['%s[%s]' % (arrayParsed0[e0],arrayParsed0[e0+1])]
            elif arrayParsed0[e0-1] in ops_arrays:
                pass
            else:
                arrayParsed = arrayParsed + [el]

        if len(arrayParsed) == 0:
            raise ValueError('Check flag condition: [%s] not a valid array' % parsedTerm[1])

        # Populate array list
        arrayList = []
        for el in arrayParsed:
            arrayElement,singleBand = solve_elementary_term(el,EDB)
            # If singleBand, then append trivial dimension so that numpy doesn't crash
            if singleBand:
                if type(arrayElement) == float: # only one extraction
                    arrayElement = np.array([arrayElement])
                arrayElement = arrayElement[...,np.newaxis]
            arrayList += [arrayElement]

        # Transform arrayList to numpy array
        try:
            arrayFlag = np.concatenate(arrayList, axis = -1)
        except:
            raise ValueError('Check array syntax: [%s]. Are all the elements of adequate size?' % ';'.join(arrayParsed))

        # Perform array operation
        outputValues = arrayOp(arrayFlag)
        # Switch singleBand to True everytime operator[array] is solved!
        singleBand = True
    else:
        raise ValueError('Check expression %s in non-operational flag defintion' % inputTerm)

    return outputValues,singleBand

def solve_elementary_op(inputTerm,EDB):
    '''
    Purpose: solve elementary operation recursively.
    inputTerm: a string or a list of strings, holding the basic logic expression to be parsed and solved.
    EDB: Extraction Data Base file, an xarray Dataset.

    Returns:
        flagVal: a numpy array of Booleans, following the inputTerm
    '''

    # Define a generic error string in case anything fails...
    errorStr = 'Error solving %s' % ''.join(inputTerm)

    # Basic accepted logic operations imported
    ops = operatorsContainer().ops

    # If string, already parse according to braces - default brace type: ()
    if type(inputTerm) == str:
        inputTerm = parse_braces(inputTerm)

    # Fix for negative sign!
    if (len(inputTerm) == 2) and inputTerm[0].strip() == '-':
        inputTerm = ['0'] + inputTerm

    # Binary operation: [element,operator,element] (e.g. ['A','+','B']
    if len(inputTerm) == 3:
        left_element  = parse_braces(inputTerm[0])
        op    = inputTerm[1]
        right_element = parse_braces(inputTerm[2])

        # Check both that operator exists and that it is binary
        if op not in ops and (len(inspect.signature(ops[op]).parameters) != 3):
            raise(errorStr)

        # Solve left_element term recursively
        if len(left_element)>1:
            left_element = solve_elementary_op(left_element,EDB)
        elif len(left_element)==1:
            left_element,_ = solve_elementary_term(left_element[0],EDB)
        else:
            raise ValueError(errorStr)

        # Solve right_element term recursively
        if len(right_element)>1:
            right_element = solve_elementary_op(right_element,EDB)
        elif len(right_element)==1:
            right_element,_ = solve_elementary_term(right_element[0],EDB)
        else:
            raise ValueError(errorStr)

        # Evaluate binary operation
        try:
            flagVal = ops[op](left_element,right_element)
        except:
            raise ValueError(errorStr)

    # Unary operation: [operator,element] (e.g. ['!','A'], i.e. not A)
    elif len(inputTerm) == 2:
        op    = inputTerm[0]
        element = parse_braces(inputTerm[1])

        # Check both that operator exists and it is unary.
        if op not in ops and (len(inspect.signature(ops[op]).parameters) != 1):
            raise ValueError(errorStr)

        # Solve element recursively
        if len(element) > 1:
            element = solve_elementary_op(element, EDB)
        elif len(element) == 1:
            element,_ = solve_elementary_term(element[0],EDB)
        else:
            raise ValueError(errorStr)

        # Evaluate unary operation
        try:
            flagVal = ops[op](element)
        except:
            raise ValueError(errorStr)

    # Element
    elif len(inputTerm) == 1:
        flagVal,_ = solve_elementary_term(inputTerm[0], EDB)
    else:
        raise ValueError(errorStr)

    return flagVal

def solve_flag_expression(flagCond,EDB,expected_size=None):
    '''
    Purpose: Solve expression for non-operational flag
    flagCond: A string indicating a boolean condition mixing operational flags and operational products.
    EDB: Extraction Data Base file, an xarray Dataset.
    expected_size: A tuple, indicating the expected size of the outputted flag.
        typically, either (E,W,W) or (E,), where
            E is the number of extractions composing the EDB file, and
            W is the EDB window size.

    Returns:
        flagVal: A numpy.array of Booleans with True if flag is activated and False otherwise.
    '''

    # Accomodate syntax: put spaces around math/logical operators and remove other spaces...
    flagCond = flagCond_accomodate_spaces(flagCond)
    flagVal  = solve_elementary_op(flagCond,EDB)

    # Check that output flag is composed of Booleans
    if (not isinstance(flagVal,bool)) and (flagVal.dtype != bool):
        raise ValueError('Flag condition "%s" yields non-boolean results! Check flag expression.' % flagCond)

    if expected_size:
        # If flagVal is Boolean, tranform it to np.array
        if expected_size == (1,) and not np.shape(flagVal) == (1,):
            flagVal = np.array([flagVal])
        if np.shape(flagVal) != expected_size:
            # Exception with the (1,1,1) case
            if not np.shape(np.array([flagVal]))[0] == int(np.prod(expected_size)) == 1:
                raise ValueError(('Flag condition "%s" yields a flag matrix of size %s, while it should be of size %s. Check flag expression.' % (flagCond,str(np.shape(flagVal)),str(expected_size))))

    return flagVal

# TESTS with EDB file
# import xarray as xr
# EDB = xr.open_dataset('/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/OC_IMP/PS113a/EDB/EDB_S3A_OLCI_L2_IPF-IOP_OL__L2M.003-IOP_FR_EUMETSAT_standard_L2_IOP_5x5_OCIMP.nc')
#
# testCases = range(-1,14)
# allPassed = True
# for testCase in testCases:
#     if testCase == -1:
#         flagCond = '1<-2'
#         xarrayExpression = 1<-2
#     if testCase == 0:
#         flagCond = 'chl>0.1'
#         xarrayExpression = EDB['chl'].values > 0.1
#     elif testCase == 1:
#         flagCond = 'sza>60'
#         xarrayExpression = EDB['sza'].values > 60
#     elif testCase == 2:
#         flagCond = '! (WATER | INLAND_WATER)'
#         waterBit = EDB['flags'].flag_masks[np.where(np.array(EDB['flags'].flag_meanings.split(' ')) == 'WATER')[0][0]]
#         inlandWaterBit = EDB['flags'].flag_masks[np.where(np.array(EDB['flags'].flag_meanings.split(' ')) == 'INLAND_WATER')[0][0]]
#         xarrayExpression = ~ ((EDB['flags'].values & waterBit > 0) | (EDB['flags'].values & inlandWaterBit > 0))
#     elif testCase == 3:
#         flagCond = '!WATER & !INLAND_WATER'
#         waterBit = EDB['flags'].flag_masks[np.where(np.array(EDB['flags'].flag_meanings.split(' ')) == 'WATER')[0][0]]
#         inlandWaterBit = EDB['flags'].flag_masks[np.where(np.array(EDB['flags'].flag_meanings.split(' ')) == 'INLAND_WATER')[0][0]]
#         xarrayExpression = (~ (EDB['flags'].values & waterBit > 0)) & (~ (EDB['flags'].values & inlandWaterBit > 0))
#     elif testCase == 4:
#         flagCond = 'Rrs{1020.0}>0.1'
#         xarrayExpression = EDB['Rrs'].sel({'Rrs_bands': 1020.0}).values>0.1
#     elif testCase == 5:
#         flagCond = 'Rrs{560.0}+Rrs{400.0}>0.1'
#         xarrayExpression = EDB['Rrs'].sel({'Rrs_bands': 560.0}).values + EDB['Rrs'].sel({'Rrs_bands': 400.0}).values > 0.1
#     elif testCase == 6:
#         flagCond = 'median[Rrs{560.0};Rrs{400.0}]>0.1'
#         xarrayExpression = np.median(np.concatenate([EDB['Rrs'].sel({'Rrs_bands': 560.0}).values[...,np.newaxis],\
#                                          EDB['Rrs'].sel({'Rrs_bands': 400.0}).values[...,np.newaxis]],axis=-1),axis=-1) > 0.1
#     elif testCase == 7:
#         flagCond = '(Rrs{865.0}-Rrs{620.0})/(Rrs{865.0}+Rrs{620.0})>-0.1'
#         xarrayExpression =  (EDB['Rrs'].sel({'Rrs_bands': 865.0}).values  -
#                              EDB['Rrs'].sel({'Rrs_bands': 620.0}).values) / (
#                              EDB['Rrs'].sel({'Rrs_bands': 865.0}).values  +
#                              EDB['Rrs'].sel({'Rrs_bands': 620.0}).values) > -0.1
#
#     elif testCase == 8:
#         flagCond = 'median[Rrs:cv{412...555}]>15'
#         xarrayExpression = np.median(EDB['Rrs_cv'].sel({'stats_stages':'final','Rrs_bands':[412.5, 442.5 , 490, 510]}).values,axis=-1) > 15
#     elif testCase == 9:
#         flagCond = 'Rrs:flag_free_fraction<0.50'
#         xarrayExpression = np.sum(EDB['Rrs_flags']==0,axis=(1,2))/(EDB.attrs['EDB_winSize']**2) < 0.5
#     elif testCase == 10:
#         flagCond = 'Ilori_2019_central'
#         ilori = np.zeros(EDB['flags'].shape,dtype=bool)
#         winSize = EDB.attrs['EDB_winSize']
#         winSizeIn = int((winSize / 2) // 2 * 2 + 1)
#         lower = (winSize - winSizeIn) // 2
#         upper = (winSize + winSizeIn) // 2
#         ilori[...,lower:upper,lower:upper] = True
#         xarrayExpression = ilori
#     elif testCase == 11:
#         flagCond = 'median[Rrs:cv{412...555};max[chl:cv;Rrs:cv{412...560};aot:cv]]>15'
#         a = EDB['Rrs_cv'].sel({'stats_stages':'final','Rrs_bands':np.array([412.5, 442.5 , 490.0, 510.0],dtype=float)}).values
#         b = EDB['chl_cv'].sel({'stats_stages':'final'}).values[...,np.newaxis]
#         c = EDB['aot_cv'].sel({'stats_stages':'final','aot_bands':865}).values[...,np.newaxis]
#         d = EDB['Rrs_cv'].sel({'stats_stages':'final','Rrs_bands':np.array([412.5, 442.5 , 490.0, 510.0, 560.0],dtype=float)}).values
#         xarrayExpression = np.median(np.concatenate([a,np.max(np.concatenate([b,d,c],axis=-1),axis=-1)[...,np.newaxis]],axis=-1),axis=-1) > 15
#     elif testCase == 12:
#         flagCond = 'median[Rrs:cv{412...555};max[chl:cv;aot:cv;Rrs:cv{412...560}]]>15'
#         a = EDB['Rrs_cv'].sel(
#             {'stats_stages': 'final', 'Rrs_bands': np.array([412.5, 442.5, 490.0, 510.0], dtype=float)}).values
#         b = EDB['chl_cv'].sel({'stats_stages': 'final'}).values[..., np.newaxis]
#         c = EDB['aot_cv'].sel({'stats_stages': 'final', 'aot_bands': 865}).values[..., np.newaxis]
#         d = EDB['Rrs_cv'].sel(
#             {'stats_stages': 'final', 'Rrs_bands': np.array([412.5, 442.5, 490.0, 510.0, 560.0], dtype=float)}).values
#         xarrayExpression = np.median(
#             np.concatenate([a, np.max(np.concatenate([b, c, d], axis=-1), axis=-1)[..., np.newaxis]], axis=-1),
#             axis=-1) > 15
#     elif testCase == 13:
#         flagCond = 'median[Rrs:cv{412...555}]>max[chl:cv;aot:cv;Rrs:cv{412...560}] + 15'
#         a = EDB['Rrs_cv'].sel({'stats_stages':'final','Rrs_bands':np.array([412.5, 442.5 , 490.0, 510.0],dtype=float)}).values
#         b = EDB['chl_cv'].sel({'stats_stages':'final'}).values[...,np.newaxis]
#         c = EDB['aot_cv'].sel({'stats_stages':'final','aot_bands':865}).values[...,np.newaxis]
#         d = EDB['Rrs_cv'].sel({'stats_stages':'final','Rrs_bands':np.array([412.5, 442.5 , 490.0, 510.0, 560.0],dtype=float)}).values
#         xarrayExpression = np.median([a], axis=-1)[..., np.newaxis] > np.max(np.concatenate([b, c, d], axis=-1), axis=-1)[..., np.newaxis] + 15
#
#     flagVal = solve_flag_expression(flagCond,EDB)
#     if not isinstance(flagVal,bool):
#         flagVal[np.isnan(flagVal)] = np.pi
#         xarrayExpression[np.isnan(xarrayExpression)] = np.pi
#     if np.all(flagVal == xarrayExpression):
#         print('PASSED: test case %s, flag condition: %s' % (testCase,flagCond))
#     else:
#         print('FAILED: test case %s, flag condition: %s' % (testCase,flagCond))
#         allPassed = False
# if allPassed:
#     print('All tests PASSED!')
# else:
#     print('Some tests FAILED!')


import os
import argparse

def SeaBASS_revert_Excel_changes(inputFile, outputFile=None):
    ''' Purpose: This function erases extra commas and empty lines typically added by Excel when saving SeaBASS file
    as CSV.
    If the function detects that the file was not "corrupted" when being edited by Excel, then no new file is created.
    param inputFile: /full/path/to/input_SeaBASS_file.csv (or SeaBASS_file.sb)
    param outputFile: optional (default: None).
        If None, then outputFile is directed to /full/path/to/input_SeaBASS_file_sanitised.csv,
            e.g. if inputFile = '/home/JohnDoe/ASeaBASSfile.csv', then
            outputFile = '/home/JohnDoe/ASeaBASSfile_sanitised.csv'
        Otherwise, outputFile = '/full/path/to/output_SeaBASS_file.csv'
    returns:
    sanitFlag: a boolean, True if sanitised file is successfully created and saved to outputFile
    outputFile: a string
        If sanitFlag is True
            outputFile as defined above
        If False
            outputFile is set equal to inputFile
    '''

    # If sanitiser fails at any point, it's set to False..
    sanitFlag = True

    # Read input file line by line.
    with open(inputFile, "r", encoding="utf-8", errors="ignore") as file:
        input_lines = file.readlines()
        input_lines = [line.replace('\n', '') for line in input_lines]

    # Find /fields header to define proper number of columns in body of SeaBASS submission
    fieldsLine = [line for line in input_lines if line.startswith('/fields=')]

    # If fieldsLine is not there, then SeaBASS submission is not good. Cannot sanitise.
    if not fieldsLine:
        print('/fields is missing from header, cannot sanitise. Abort.')
        sanitFlag = False
    else:
        numFields = len([l for l in fieldsLine[0].split(',') if l])

    # Remove extra commas, remove extra lines...
    if sanitFlag:
        try:
            header = True
            output_lines = []

            for line0 in input_lines:
                line = line0.replace('"','')
                # Skip empty lines
                if not line.replace(',',''):
                    continue
                if header:
                    # Remove all unnecessary commas from header..
                    output_lines += [','.join([l for l in line.split(',') if l])]
                else:
                    # Remove all commas that exceed the number of fields from body of submission
                    output_lines += [','.join([l for l0,l in enumerate(line.split(',')) if (l or l0<numFields)])]
                if line.startswith('/end_header'):
                    header = False

            # Test whether input file and output are equal.
            if input_lines == output_lines:
                print('File not altered by sanitiser, skipping')
                sanitFlag = False
        except:
            print('File could not be sanitised, skipping')
            sanitFlag = False

    if not sanitFlag:
        # Assign outputFile as inputFile
        outputFile = inputFile
    else:
        # Add suffix "_sanitised" to output file.
        outputFile0 = os.path.basename(inputFile).split('.')
        outputFile0[0] += '_sanitised'
        outputFile = os.path.join(os.path.dirname(inputFile),'.'.join(outputFile0))

        # Save output file
        try:
            with open(outputFile, 'w') as file:
                file.write('\n'.join(output_lines))
            print('Sanitised file successfully saved: %s' % outputFile)
        except:
            print('Could not save sanitised SeaBASS file, skipping...')
            sanitFlag = False
            outputFile = inputFile


    return sanitFlag, outputFile

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="This function erases extra commas and empty lines typically added by Excel when saving SeaBASS file as CSV.")
    parser.add_argument('-i', '--input_file',
                        action='store',
                        dest='inputFile',
                        metavar='INPUT_FILE',
                        help='full path to input SeaBASS file')

    parser.add_argument('-o', '--output_file',
                        action='store',
                        dest='outputFile',
                        metavar='OUTPUT_FILE',
                        default=None,
                        help='full path to output SeaBASS file. If not specified, output name will be the same as the'
                             ' input but with the suffix "_sanitised".')

    # Read options from config_file.ini
    args = parser.parse_args()

    # Manually test the workflow:
    # args.inputFile = '/tcenas/s3optcal/workdata/ocean_colour/EXTRACTIONS/examples/example7/Venise/Venise_OCDB.csv'
    # args.outputFile = None

    SeaBASS_revert_Excel_changes(args.inputFile, outputFile=args.outputFile)
"""
Convert in situ ocean colour measurements from the DOORS Zenodo dataset
to SeaBASS (.sb) format.

The script reads a CSV file containing station-based measurements and
writes a SeaBASS-compliant output file preserving station identifier,
date, time, position, sampling depth, and the selected geophysical
variable.

Supported products include:
    - Chlorophyll-a (Chla)
    - Colored Dissolved Organic Matter (CDOM)
    - Particulate Absorption (PABS)
    - Remote-Sensing Reflectance (Rrs)
    - Aerosol Optical Thickness (AOT)

For spectral products such as Rrs, all wavelength-dependent fields
present in the input file are automatically detected and exported.

-----------------
Examples of usage
-----------------
python doorsZenodo2sb.py --csv-file DOORS_May2023_Chla_HPLC.csv --output-file DOORS_May2023_Chla.test.sb --variable-column Chla --seabass-name Chl_a --seabass-unit mg/m^3
python doorsZenodo2sb.py --csv-file DOORS_May2023_AOT.csv --output-file DOORS_May2023_AOT440.test.sb --variable-column AOT_440 --seabass-name AOT --seabass-unit unitless
python doorsZenodo2sb.py --csv-file DOORS_May2023_Rrs.csv --output-file DOORS_May2023_Rrs.test.sb --variable-column Rrs --seabass-name Rrs --seabass-unit 1/sr
python doorsZenodo2sb.py --csv-file DOORS_May2023_CDOM.csv --output-file DOORS_May2023_CDOM.sb --variable-column aCDOM --seabass-name ag --seabass-unit 1/m
python doorsZenodo2sb.py --csv-file DOORS_May2023_CDOM.csv --output-file DOORS_May2023_CDOM.sb --variable-column aCDOM --seabass-name ag --seabass-unit 1/m
python doorsZenodo2sb.py --csv-file DOORS_May2023_PABS.csv --output-file DOORS_May2023_ap.sb --variable-column ap --seabass-name ap --seabass-unit 1/m
python doorsZenodo2sb.py --csv-file DOORS_May2023_PABS.csv --output-file DOORS_May2023_ad.sb --variable-column aNAP --seabass-name ad --seabass-unit 1/m

"""

import pandas as pd
from pathlib import Path
import argparse


def format_date(date_str):
    return pd.to_datetime(date_str, dayfirst=True).strftime("%Y%m%d")


def write_seabass(csv_file, output_file, variable_column, seabass_field, seabass_unit):

    df = pd.read_csv(csv_file)

    actual_variable_column = next(col for col in df.columns if col.startswith(variable_column))
    
    fields_with_depth = 'f"/station,date,time,lat,lon,depth,{seabass_field}"'
    #fields = 'f"/station,date,time,lat,lon,{seabass_field}"'
    contains_depth = False

    if 'Rrs' in csv_file:
        rrs_fields = [col for col in df.columns if col.startswith('Rrs')]
        fields = 'fields=station,date,time,lat,lon,' + ','.join(rrs for rrs in rrs_fields)
        fields = fields.replace('Rrs_', 'Rrs')

    if 'AOT' in csv_file:
        aot_fields = [col for col in df.columns if col.startswith('AOT')]
        fields = 'station,date,time,lat,lon,' + ','.join(aot for aot in aot_fields)
        fields = fields.replace('AOT_', 'AOT')
    
    if 'CDOM' in csv_file:
        acdom_fields = [col for col in df.columns if col.startswith('aCDOM')]
        fields = 'station,date,time,lat,lon,depth,' + ','.join(acdom for acdom in acdom_fields)
        fields = fields.replace('aCDOM_', seabass_field)
        contains_depth = True
        df = df[df['Sampling_depth[m]'] == 0]

    if 'PABS' in csv_file:
        if seabass_field == 'ap':
            pabs_fields = [col for col in df.columns if col.startswith('ap_')]
            fields = 'station,date,time,lat,lon,depth,' + ','.join(ap for ap in pabs_fields)
            fields = fields.replace('ap_', seabass_field)
        if seabass_field == 'ad':
            pabs_fields = [col for col in df.columns if col.startswith('aNAP')]
            fields = 'station,date,time,lat,lon,depth,' + ','.join(ad for ad in pabs_fields)
            fields = fields.replace('aNAP_', seabass_field)
        if seabass_field == 'aph':
            pabs_fields = [col for col in df.columns if col.startswith('aph')]
            fields = 'station,date,time,lat,lon,depth,' + ','.join(aph for aph in pabs_fields)
            fields = fields.replace('aph_', seabass_field)
        contains_depth = True
        df = df[df['Sampling_depth[m]'] == 0]

    if 'Chla' in csv_file:
        fields = 'station,date,time,lat,lon,depth,'+seabass_field
        contains_depth = True
        df = df[df['Sampling_depth[m]'] == 0]

    header = [
        "/begin_header",
        "/investigators=DOORS_project",
        "/experiment=DOORS_May2023",
        f"/data_file_name={output_file.name}",
        "/delimiter=comma",
        "/missing=-999",
        f"/fields={fields}",
        f"/units=none,yyyymmdd,hh:mm:ss,degrees,degrees,m,{seabass_unit}",
        "/end_header",
        ""
    ]

    with open(output_file, "w") as f:

        f.write("\n".join(header))

        for _, row in df.iterrows():

            station = row['Station']
            date = format_date(row['Date'])
            time = row['Time[UTC]']
            lat = row['Latitude']
            lon = row['Longitude']
            if contains_depth:
                depth = row['Sampling_depth[m]']
            
            if 'Rrs' in csv_file:
                field_value_list = [row[rrsxx] for rrsxx in rrs_fields]
            if 'AOT' in csv_file:
                field_value_list = [row[aotxx] for aotxx in aot_fields]
            if 'CDOM' in csv_file:
                field_value_list = [row[acdomxx] for acdomxx in acdom_fields]
            else:
                field_value = row[actual_variable_column]
            
            sb_line = []
            sb_line.append(station)
            sb_line.append(date)
            sb_line.append(time)
            sb_line.append(lat)
            sb_line.append(lon)
            if contains_depth:
                sb_line.append(depth)
            if 'Rrs' in csv_file or 'AOT' in csv_file or 'CDOM' in csv_file:
                sb_line += field_value_list
            else:
                sb_line.append(field_value)

            f.write(','.join(str(el) for el in sb_line) + '\n')


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description="Convert a DOORS CSV file to SeaBASS format.")

    parser.add_argument("--csv-file", required=True, help="Input CSV file")
    parser.add_argument("--output-file", required=True, help="Output SeaBASS (.sb) file")
    parser.add_argument("--variable-column", required=True, help="Name of the CSV column containing the variable of interest")
    parser.add_argument("--seabass-name", required=True, help="SeaBASS field name (e.g. chlor_a)")
    parser.add_argument("--seabass-unit", required=True, help="SeaBASS unit (e.g. mg m^-3)")

    args = parser.parse_args()

    write_seabass(
        	csv_file=args.csv_file,
        	output_file=Path(args.output_file),
        	variable_column=args.variable_column,
        	seabass_field=args.seabass_name,
        	seabass_unit=args.seabass_unit,
    		)		    

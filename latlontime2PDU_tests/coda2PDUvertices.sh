#!/usr/bin/env bash
while getopts s:e:o: flag
do
    case "${flag}" in
        s) START=${OPTARG};;
        e) END=${OPTARG};;
        o) OUTPUT=${OPTARG};;
    esac
done

./dhusget.sh -m Sentinel-3 -i OLCI -u juanchit -p toletole -S $START -E $END -l 100 -T OL_2_WFR___ -o product -O $OUTPUT
cd $OUTPUT
for d in *.zip
do
    d1="${d/zip/SEN3}/tie_geo_coordinates.nc"
    unzip $d $d1
done

rm *.zip
#for d in *
#do
#	find ./$d ! -name 'tie_geo_coordinates.nc' -type f -exec rm -f {} +
#done
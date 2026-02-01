#! /bin/bash

for incl in 0{1..9} {10..90};
do
   echo -n "incl = ${incl}.0 deg: "
   ./best-j2-fc 1 30 7000.0 ${incl}.0 10 ${incl}-j2.csv
done

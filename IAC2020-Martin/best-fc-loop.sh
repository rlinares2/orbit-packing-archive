#! /bin/bash

for incl in 0{1..9} {10..90};
do
   echo -n "incl = ${incl}.0 deg: "
   ./best-fc-opencl 1 2000 ${incl}.0 ${incl}.csv "GeForce MX330"
done

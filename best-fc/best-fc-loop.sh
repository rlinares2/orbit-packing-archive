#! /bin/bash

for incl in 0{1..9} {10..90};
do
   echo -n "incl = ${incl}.0 deg: "
   ./best-fc-opencl 1 10000 ${incl}.0 10 ${incl}.csv "GeForce RTX 2080 Ti"
done

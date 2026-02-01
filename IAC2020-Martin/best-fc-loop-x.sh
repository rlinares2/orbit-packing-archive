#! /bin/bash

for incl in 0{91..99} {100..180};
do
   echo -n "incl = ${incl}.0 deg: "
   ./best-fc-opencl 1 2000 ${incl}.0 ${incl}.csv "Tesla K20m"
done

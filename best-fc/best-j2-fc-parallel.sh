#! /bin/bash

(for incl in 0{1..9} {10..90}; do echo ./best-j2-fc 1 300 7000.0 ${incl}.0 10 ${incl}-j2.csv; done) | parallel -P 20

#!/usr/bin/env bash
# Reproduces everything in out/. Run from the repo root. Part (i) is the slow step (~5e9 distance pairs).
set -e
python fly_assignment2.py --conn data/connections.csv.gz --coords data/coordinates.csv.gz   # parts d,e,f,g,h,i
python knn2.py                                                                              # part h (final knn figure/table)
python part_i.py data/coordinates.csv.gz                                                    # part i numbers
python mkreport.py                                                                          # out/report.pdf

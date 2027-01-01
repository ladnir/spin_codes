#!/bin/bash
source ../shared/guard.sh > band.info
python3 -B stream.py
g++-15 -std=gnu++20 -O3 -mtune=znver4 -mavx512f -I../shared band.cpp band.S -o band
sha256sum band.S band.h band > band.sha256
timeout 120 ./band > band.log
wc -l band.log

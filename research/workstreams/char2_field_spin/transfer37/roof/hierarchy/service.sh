#!/bin/bash
source ../shared/guard.sh > service.info
sed '/^int main()/,$d' band.cpp > service-full.cpp
cat service.cpp >> service-full.cpp
g++-15 -std=gnu++20 -O3 -mtune=znver4 -mavx512f -I../shared service-full.cpp band.S -o service
sha256sum service service-full.cpp > service.sha256
timeout 90 ./service > service.log
wc -l service.log

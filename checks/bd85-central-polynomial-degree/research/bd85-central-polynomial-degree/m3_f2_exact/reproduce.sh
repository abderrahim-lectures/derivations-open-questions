#!/bin/sh
set -eu
c++ -O3 -std=c++17 -Wall -Wextra -pedantic verify_f2_m3.cpp -o verify_f2_m3
{
    sha256sum -c SHA256SUMS
    ./verify_f2_m3
} | tee exact-output.txt

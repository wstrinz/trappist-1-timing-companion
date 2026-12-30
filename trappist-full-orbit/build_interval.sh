#!/bin/bash
set -eu
prefix="${FLINT_PREFIX:-$HOME/local}"
python3 -B field_graph.py
g++ -std=c++17 -O3 -I"$prefix/include" interval_flow.cpp -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -lflint -lmpfr -lgmp -o interval-flow

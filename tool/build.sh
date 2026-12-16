#!/bin/sh
# Build the Cadenza MSA executable.  Runs inside the copied align/ directory.
set -e
cd "$(dirname "$0")"

CXX=${CXX:-g++}
FLAGS="-O3 -std=c++17 -funroll-loops -fno-math-errno -pthread"

# Try the fastest ISA first; fall back to a portable build when the
# toolchain rejects it.
if $CXX $FLAGS -march=native -o cadenza src/cadenza.cpp 2>/dev/null; then
  :
elif $CXX $FLAGS -mavx2 -mfma -o cadenza src/cadenza.cpp 2>/dev/null; then
  :
else
  $CXX $FLAGS -o cadenza src/cadenza.cpp
fi

test -x ./cadenza

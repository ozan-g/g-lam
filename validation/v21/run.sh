#!/bin/bash
# g-lam 2.1: the C library against the reference sets in data/, data/val/ and data/scenarios/. About a minute.
#   bash validation/v21/run.sh [build folder]      default: build/v21 (made here); writes results/v21/accuracy.txt
# Speed against another version, on a quiet machine:
#   c++ -std=c++17 -O2 validation/v21/timing.cpp -o timing && ./timing 15 old/libglam.dylib build/v21/libglam.dylib data/time_*.bin
set -e
cd "$(dirname "$0")/../.."
B="${1:-build/v21}"; mkdir -p results/v21; CXX="${CXX:-c++}"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DGLAM_BUILD_EXAMPLES=OFF > /dev/null
cmake --build "$B" --parallel --target glam_c glam_tables > /dev/null
"$CXX" -std=c++17 -O2 -Iinclude validation/v21/accuracy.cpp -L"$B" -lglam -Wl,-rpath,"$(cd "$B" && pwd)" -o "$B/accuracy"
for f in data/*.ref.bin data/val/*.ref.bin data/scenarios/*.ref.bin; do [ -f "${f%.ref.bin}.cond.bin" ] && echo "${f%.ref.bin}"; done \
  | xargs -P 5 -n 1 "$B/accuracy" | sort > results/v21/accuracy.txt
cat results/v21/accuracy.txt
# the C++ headers with the tables return the bits of the C library
"$CXX" -std=c++17 -O2 -DGLAM_USE_TABLES -Iinclude validation/v21/headers.cpp "$B/libglam_tables.a" -L"$B" -lglam -Wl,-rpath,"$(cd "$B" && pwd)" -o "$B/headers"
for f in data/*.ref.bin data/val/*.ref.bin data/scenarios/*.ref.bin; do [ -f "${f%.ref.bin}.cond.bin" ] && echo "${f%.ref.bin}"; done \
  | xargs -P 5 -n 12 "$B/headers"

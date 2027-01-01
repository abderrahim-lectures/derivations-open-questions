#!/usr/bin/env bash
# BD-14 part 3 exact reproduction: all-field classes |S|<=8, size-9 kernel class,
# size 9..16 minimum-kernel/bridge class, and |S|>=79; exact integer arithmetic only.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== 1. all-field |S|<=6 and |S|=7 (m5 size67 package) ==="
cd "$HERE/size67"
python3 verify_size6.py
g++ -O3 -march=native -fopenmp -std=c++17 scan7.cpp -o scan7
OMP_NUM_THREADS=4 ./scan7 3 1000 ../../templates_m3_d5.tsv > scan7_exact.out 2> scan7_exact.err
cat scan7_exact.err
python3 verify_size7.py

echo "=== 2. all-field |S|=8 (m2 size8 package; full 6,207,536,148-case scan) ==="
cd "$HERE/size8"
g++ -O3 -fopenmp -std=c++17 scan8.cpp -o scan8_own
./scan8_own 4 20000 1 "$HERE/size8/templates_m3_d5.tsv" > scan8_own.out 2> scan8_own.err
head -n 1 scan8_own.out
python3 verify_size8_cut.py

echo "=== 3. all-field size-9 kernel/pair-conflict class (m11 size9_kernel package) ==="
cd "$HERE/size9_kernel"
python3 generate_size9.py
python3 verify_size9.py

echo "=== 4. all-field 2,785,950-support class sizes 9..16 (m6 size9_16 package) ==="
cd "$HERE/size9_16"
python3 verify_class9_16.py

echo "=== 5. all-field |S|>=79 support class and sharp pair-graph threshold 78 (m12 ge79 package) ==="
cd "$HERE/ge79"
python3 verify_connectedness.py

echo "=== ALL BD-14 PART-3 CONSOLIDATED CHECKS PASSED ==="

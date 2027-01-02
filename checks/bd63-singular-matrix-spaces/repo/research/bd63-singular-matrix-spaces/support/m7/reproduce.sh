#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
rm -rf .build
mkdir .build
trap 'rm -rf .build' EXIT
CXX=${CXX:-g++}
$CXX -O3 -std=c++17 skew_f2_search.cpp -o .build/skew_f2_search
$CXX -O3 -std=c++17 pare_f2_search.cpp -o .build/pare_f2_search
$CXX -O3 -std=c++17 draisma10_certificate.cpp -o .build/draisma10_certificate
$CXX -O3 -std=c++17 draisma28_certificate.cpp -o .build/draisma28_certificate

.build/skew_f2_search > .build/skew_f2_search.out
diff -u skew_f2_search.out .build/skew_f2_search.out
.build/pare_f2_search > .build/pare_f2_search.out
diff -u pare_f2_search.out .build/pare_f2_search.out
python3 pare5_certificate.py > .build/pare5_certificate.out
diff -u pare5_certificate.out .build/pare5_certificate.out
python3 pare_identity_check.py > .build/pare_identity_check.out
diff -u pare_identity_check.out .build/pare_identity_check.out

.build/draisma10_certificate .build/draisma10_points.txt > .build/draisma10_certificate.out
diff -u draisma10_certificate.out .build/draisma10_certificate.out
diff -u draisma10_points.txt .build/draisma10_points.txt
.build/draisma28_certificate .build/draisma28_points.txt > .build/draisma28_certificate.out
diff -u draisma28_certificate.out .build/draisma28_certificate.out
diff -u draisma28_points.txt .build/draisma28_points.txt

printf 'All BD-63 d5 exact checks passed; all regenerated outputs and certificates are byte-identical.\n'

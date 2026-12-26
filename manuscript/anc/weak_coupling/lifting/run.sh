#!/bin/sh
# Run from the top folder of the archive. Work is done in ./work
set -e
mkdir -p work logs; cp scripts/* work/; cd work
python3 exact_coeffs.py > ../logs/exact_coeffs.log
python3 trig_table.py 9
gcc -O2 -ffp-contract=off -o certr certr.c -lm
seq 1 13 | xargs -P2 -I{} ./certr Pex{}.txt 0.015 > ../logs/certify.log
python3 coeffs_iv.py > ../logs/coeffs_iv.log
g++ -O2 -frounding-math -ffp-contract=off -std=c++17 -o certiv certiv.cpp
(seq 1 13 | xargs -P2 -I{} ./certiv Piv{}.txt 0.015) > ../logs/certiv.log
./certiv Piv1.txt 0.2 > ../logs/certiv_control.log || true
python3 make_Ms.py > ../logs/make_Ms.log
python3 nltest.py > ../logs/nltest.log
python3 lift_test.py 3 > ../logs/lift_test.log
python3 holonomy_test.py > ../logs/holonomy_test.log
python3 lf_check.py > ../logs/lf_check.log
python3 identities_exact.py > ../logs/identities_exact.log
python3 cov_inverse_test.py > ../logs/cov_inverse_test.log

SU(2) measurement of D_n (Section 20.6). Build: gcc -O3 -march=native -ffast-math su2.c -o su2 -lm
Run: xargs -P2 -L1 ./su2 < jobs.txt >> out.txt ; then python3 analyze_cursor.py (needs numpy).
Columns of out.txt: Ns Nt beta <plaquette> error <|Polyakov loop|>. Arguments: Ns Nt beta thermalization measurements seed.

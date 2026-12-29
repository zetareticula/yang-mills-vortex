Programs for the sections on the box size, annealing, the flow criterion and the response identity (release r30).
su2.c       SU(2) Wilson simulation: ./su2 Ns Nt beta sweeps seed  (gcc -O3 -ffast-math -o su2 su2.c -lm)
jobs, out.txt, jobs2, out2.txt   parameters and raw output (Ns Nt beta plaquette error)
an.py       analysis of out.txt
z2.py, z2r.py   exact Z2 checks;  on.py, lf.py   O(N) saddle point;  audit.py   interval arithmetic for the box size
Run each program in this directory. Simulations are numerical evidence, not proofs.

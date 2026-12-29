Programs for the sections on the box size, annealing, the flow criterion and the response identity (release r30).
su2.c       SU(2) Wilson simulation: ./su2 Ns Nt beta sweeps seed  (gcc -O3 -ffast-math -o su2 su2.c -lm)
jobs, out.txt, jobs2, out2.txt   parameters and raw output (Ns Nt beta plaquette error)
an.py       analysis of out.txt
z2.py, z2r.py   exact Z2 checks;  on.py, lf.py   O(N) saddle point;  audit.py   interval arithmetic for the box size
Run each program in this directory. Simulations are numerical evidence, not proofs.
jobsA, jobsB, outA.txt, outB.txt, an6.py   L = 2 at large beta and L = 6 (release r31);  free.py   free lattice gluons;  u1.py   free photon benchmark
z2d.py, lev.py              more exact Z2 checks of the rate, and the O(N) form with log(1+x) (added in r32)
box-size-estimate.py        heuristic estimate of D_3 from a gas of glueballs and flux tubes (added in r32)
plaquette-sign-check.py     Z2 checks used for the annealing section (added in r32)

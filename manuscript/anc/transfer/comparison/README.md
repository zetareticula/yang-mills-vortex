Programs and data for Sections 20.51 to 20.53 (release r32). They are tests, not proofs.

| File | Content |
|---|---|
| check-r32.py | Exact enumeration tests of the two-geometry identity, the one-sided comparison and the rectangle inequality in small Z2 models; constants; the counterexample family |
| r1.c, jobs, out.txt, an.py | SU(2) simulation of D_3 on 2x4^3 and 4^4: program, parameters, raw output (Ns Nt beta plaquette error), analysis. Build: `gcc -O3 -march=native -ffast-math -DNO=1 -o hb r1.c -lm` and, for the Creutz ratios, `gcc -O3 -march=native -ffast-math -DLOOPS -DNO=2 -o lo r1.c -lm` |
| free_rg.py | Free scalar field: relative entropy per site of successive blocked actions. Takes a few minutes |

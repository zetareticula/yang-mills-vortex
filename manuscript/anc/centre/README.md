Checks for the section "Does infrared growth of the coupling give confinement?".
- area2d.py: exact 2D Z2 plaquette model, random couplings, 2000 cases (1980 with a bound below 1), no violation.
- area_check.py: exact enumeration of a small 3D box (the bound is above 1 there, so this tests only the code), and the Wilson threshold beta = 0.0072.
- u1.c: U(1) counterexample. Usage: u1 L sweeps. Results: L=4: 0.265, L=6: 0.246, L=8: 0.245 in plane; 0 transverse.

Revision 2:
- equiv.py: Q(F(t)U) = t Q(U) for arbitrary Z_2 shifts t (exact), and 9 flipped fine plaquettes per coarse one.
- canon.py: exact check of the centre criterion with random multi-loop terms, 80-digit arithmetic, 120 cases, no violation.
- su2b.c: SU(2) test. Usage: su2b L beta thermalization measurements seed. a.log, b.log: 27^4 results.

Section 20.13:
- slabcheck.py: slab two-point bound on small Z_2 slabs with random bond signs, the one-loop lower bound for SU(2), and the ring example for (P2). Tests, not proofs.

Section 20.14:
- slab.c: SU(2) slab with frozen slice fields (usage in the first lines); slab-scan.txt holds the runs quoted in the text. Numerical, small lattices.
- spancheck.py: exact test of the charged spanning theorem and the source bound on small Z_2 models. Tests, not proofs.

Section 20.15:
- perccheck.py: exact test of the percolation bound and of the exponential bound on 400 small Z_2 models. A test, not a proof.

Section 20.15, necessary test:
- blocktest.c: blocked SU(2) test (usage: L beta thermalization measurements seed); blocktest-results.txt holds the runs quoted in the text. Numerical.

Section 20.16:
- c1check.py: exact test of the source bound with a correlated reference, 2299 small Z_2 models. A test, not a proof.

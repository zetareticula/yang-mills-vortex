Checks for the section "Does infrared growth of the coupling give confinement?".
- area2d.py: exact 2D Z2 plaquette model, random couplings, 2000 cases (1980 with a bound below 1), no violation.
- area_check.py: exact enumeration of a small 3D box (the bound is above 1 there, so this tests only the code), and the Wilson threshold beta = 0.0072.
- u1.c: U(1) counterexample. Usage: u1 L sweeps. Results: L=4: 0.265, L=6: 0.246, L=8: 0.245 in plane; 0 transverse.

Revision 2:
- equiv.py: Q(F(t)U) = t Q(U) for arbitrary Z_2 shifts t (exact), and 9 flipped fine plaquettes per coarse one.
- canon.py: exact check of the centre criterion with random multi-loop terms, 80-digit arithmetic, 120 cases, no violation.
- su2b.c: SU(2) test. Usage: su2b L beta thermalization measurements seed. a.log, b.log: 27^4 results.

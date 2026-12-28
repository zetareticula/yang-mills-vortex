Programs for Sections 20.17-20.21. They are tests, not proofs.
- ir.py: exact test of the infrared bound on a chain, SU(2) and U(1).
- avg.c: SU(2) slab between two slices of a 4D simulation, two replicas. Usage: avg L beta n thermalization slices sweeps seed. Numerical, small lattices.
- exitchk.py: exact test of the doubled percolation bound on small Z_2 models.
- vmf_check.py: spectral gap, variance and transport constant for one SU(2) link.
- griffiths_check.py: exact test of the Ising comparison with random couplings.
- blocking-paths-check.py: independence of the 19 paths and the least surviving current.
- certificate.py: integer certificates for the path module and the minimal current (every Z_N); constants of the centre norm. Run it in this directory.
- route-A-checks.py: supports, two-step centre shift, joint percolation law. Run it in this directory; it reads blocking-paths-check.py.
- blocktest3.c, blocktest3-results.txt: blocked SU(2) test for up to three steps. Usage: L beta thermalization measurements seed. Numerical.

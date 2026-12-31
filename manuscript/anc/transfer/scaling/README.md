Tests for Sections 20.54 to 20.61 (releases r33 to r36). They are tests, not proofs.

- ising-scaling-test.py: the box and the exact mass of the two-dimensional Ising model near its critical point (Kaufman's formula, with a brute-force check).
- loop-variance-test.py: the loop identity and the pathwise inequality behind Theorem 20.319 for random SU(2) and SU(3) links, and the constants of Proposition 20.320.
- moebius-test.py: the inversion of Section 20.58 for a free boson spectrum, and its constants.
- balance-test.py: the rate b(q), the excited weight of a free lattice field as the lattice is refined, and the multiplicity bounds of Section 20.59 for random spectra.
- positivity-test.py, review-test.py: the inequalities of Section 20.60 and the example in 20.59, on random spectra.
- group-test.py: exact check of the rotation in Theorem 20.337 and of the group orders.
- wilson-su2.c: SU(2) Wilson theory with gradient flow (gcc -O3 -march=native -ffast-math -o w wilson-su2.c -lm). run2.sh gives the parameters. matched.py, volume.py and analyse.py read its output; step-check.py and tree.py need no data. su2-results.txt holds the results of Section 20.61. The raw runs are not included. The rotation test is inconclusive.
- projector-test.py: the fractional charge and the least energy of a rank-one projector in a twisted bundle (Section 20.62).
- one-link-test.py, projection-test.py: the one-link Poincare condition, and an exact check of the slice bound for loops of several shapes (Section 20.63).
- dichotomy-test.py: guards the inequalities of Section 20.64.
- refinement-test.py: guards the formulas of Section 20.65.
- common-sublattice-test.py: guards the algebra of Section 20.68.
- turned-torus-test.py: guards the shift lemma of Section 20.70 in the Ising model.
- free-rotation-defect.py: exact a^2 coefficients of the free theory and a numerical check, Section 20.76.
- continuum-loop-covariance.py: leading covariance of two square loops in the continuum, in position space and by the spectral formula, Section 20.87.
- two-dim-continuum-mass.py: spectral mass of the winding loop of SU(2) in two dimensions along two coupling laws, Section 20.88.
- colour-and-flux-constants.py: the constant c_N from explicit generators, and the admissible sizes in Theorem 20.444, Sections 20.87 and 20.89.
- mellin-and-truncation.py: examples for the truncation and pole criteria, Section 20.90.

One-loop coefficient of the 19-path step (Section "The one-loop coefficient of the 19-path step").
- symcheck.py: Fourier symbol against a walk along the paths; covariance; mode counts; Schur identity.
- test_forms.py: charged and neutral forms against the exact SU(3) action and map.
- run1.py: method 1, finite cells with one flux quantum (run1_nk6.log, fin10.log).
- moyal.py, deep.py, mpart.py: method 2, order f^2 with the Moyal product, any depth.
- resolve.py: both methods split into parts, plane (2,3).
- u1check.py: exact value -10/81 of the plaquette part.
Total at step k = M part (mpart.py, finest grid or alternating limit) + Schur part (deep.py).
deep01_n9L2.log used a 2^4 grid for the M part, which is too coarse; use only its Schur part and d.
The kernels (st_*.pkl) are not included; deep.py regenerates them.
Floating point. Truncation of the kernels at later steps is not bounded.

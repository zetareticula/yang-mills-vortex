# checks/

Replacements for the twelve check scripts named in the text (written December 28, 2026, by the AI system that helped draft the paper).
The original files were lost. These programs were written anew from the statements in the text; they are not the originals, and the original runs cannot be reproduced.
They support the proofs and are not part of them. Run each in this folder: `python3 <name>.py` (numpy; twod_limit.py also needs scipy). All twelve finish without error.

| Script | Checks | Kind |
|---|---|---|
| stencil_certificate.py | overlaps, matrix B, minors, multiplicities, L = 3..9 | exact |
| range_check.py | support size, diameter, plaquettes per site, L = 3, 4 | enumeration |
| audit_check.py | private links, tubes per plaquette, 14 neighbours, tube lemma, chord lemma | enumeration, random samples |
| dissem_check.py | reflection images of the 24 reference plaquettes | enumeration |
| dualpath_check.py | dual-path lemma, 300 random paths on a 6x5x4x3 torus | exact on random samples |
| marked_p2_cert.py | phases of the 19 paths under closed m; dim Z, B, H^1 over F_2, F_3 | exact |
| cp3_curvature.py | Ric = N g; curvature operator of CP^3 | numerical |
| chain_rule_check.py | tower identities on 400 random finite models | numerical |
| coarse_mismatch_check.py | both bounds of the coarse-curvature theorem | random samples |
| fcon_check.py | norms, polar map, D D*, cone Stokes, block constants | random samples, enumeration |
| twod_limit.py | table of the two-dimensional limit | numerical |
| ac_2d.py | entry depth in two dimensions | numerical |

stencil.py and sun.py are helpers.

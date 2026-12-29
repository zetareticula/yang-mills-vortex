# Scripts for Sections 19 and 20

| Folder | Used for | Role |
|---|---|---|
| `fibre/` | Gaussian fibre lemma | `fibre_cert.cpp` is part of the proof (interval arithmetic). The others are checks. |
| `relative/` | Coarse curls bounded by fine curls | `rel_cert.cpp` is part of the proof. `xrel.py` compares it with the path map. |
| `lifting/` | Uniform nonlinear lifting | `certiv.cpp` and `coeffs_iv.py` are part of the proof. `run.sh` expects the folders `scripts/` and `logs/` next to it and takes 25 to 40 minutes. |
| `jacobian/`, `local/`, `plaquette/` | Jacobian bounds, tree gauge, decoupling | Constants and numerical checks |
| `softmode/` | Soft mode of the coarse Hessian | Numerical |
| `second_step/` | A fixed number of blocking steps | Exact and numerical checks |

```bash
cd fibre    && g++ -O3 -march=native -ffp-contract=off -o fibre_cert fibre_cert.cpp && ./fibre_cert 0.5 0 1
cd relative && g++ -O3 -march=native -ffp-contract=off -o rel_cert rel_cert.cpp && ./rel_cert 2 0 1
```

Each takes a few minutes on one core and ends with `PROVED`. Controls that must fail: `./fibre_cert 0.6 0 1` and `./rel_cert 1.3 4095 4096`. To use `xcheck.py` or `xrel.py`, first compile the program with `-DDUMP -o dump` in the same folder.

`lifting/scripts/cert.py` (added in r32; about 15 seconds) covers three blocking levels of the linearized minimizer bound in Section 19. It uses floating point and no interval arithmetic. Run it in its own folder.

The programs have not been reproduced independently.

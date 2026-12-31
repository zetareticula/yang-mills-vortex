"""Section 20.104. (1) The number of flat Z_p gauge fields on periodic four-dimensional tori, by the rank of the
plaquette map over F_p, and the exact shift 3 log N of D_3 for a shadow theory. (2) The bounds on the witness W."""
import itertools, numpy as np
from math import log
def rank(rows, p):
    rows = [r % p for r in rows]; rk = 0; piv = {}
    for r in rows:
        while True:
            nz = np.flatnonzero(r)
            if len(nz) == 0: break
            c = nz[0]
            if c not in piv: piv[c] = r * pow(int(r[c]), -1, p) % p; rk += 1; break
            r = (r - r[c] * piv[c]) % p
    return rk
def exponent(s, p):
    """log_p of the normalized number of flat fields: (links - rank) - links"""
    V = int(np.prod(s)); site = lambda x: int(np.ravel_multi_index([a % b for a, b in zip(x, s)], s)); rows = []
    for x in itertools.product(*map(range, s)):
        for m in range(4):
            for n in range(m + 1, 4):
                r = np.zeros(4 * V, dtype=np.int64); y = list(x); y[m] += 1; z = list(x); z[n] += 1
                for q, d, sg in ((x, m, 1), (y, n, 1), (z, m, -1), (x, n, -1)): r[4 * site(q) + d] += sg
                rows.append(r)
    return -rank(rows, p), V
for p in (2, 3, 5):
    a, V = exponent((1, 2, 2, 2), p); b, W = exponent((2, 2, 2, 2), p); c, U = exponent((1, 1, 2, 3), p)
    print(f"Z_{p}: exponents {a},{b},{c}; formula {3-3*V},{3-3*W},{3-3*U}; shift of D_3 = {2*a-b} log N")
for j in range(7): print(f"W(beta_k; 2^(k+{j})) >= {1-(43/45)**(2**j-1):.4f}")

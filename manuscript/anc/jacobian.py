"""
Explicit constants for the Hessian of the log coarea density of the 19-path map
(Lemma w:lem:jacobian).  Exact rational/float arithmetic of closed-form bounds;
no numerics of the map itself.

Setting: A = (1/19) sum_a g_a with g_a in SU(N); on the good set s_min(A) >= 3/4,
and ||A||_op <= 1 (average of unitaries).  W = A (A*A)^(-1/2), Pi = W (det W)^(-1/N).
Norms: Frobenius on matrices, operator norm on multilinear maps.
"""
from fractions import Fraction as Fr
import math

m = Fr(9, 16)                         # spectrum of S = A*A lies in [9/16, 1]
def mpow(e2):                          # m^(e2/2) for integer e2, exact for these values
    return (Fr(4, 3)) ** (-e2)         # m^(1/2) = 3/4, so m^(e2/2) = (3/4)^e2

# derivatives of s -> s^(-1/2) at s >= m (resolvent integral gives the scalar values)
c0 = mpow(-1)                          # ||S^(-1/2)|| <= m^(-1/2)
c1 = Fr(1, 2) * mpow(-3)               # (1/2) m^(-3/2)
c2 = Fr(3, 4) * mpow(-5)               # (3/4) m^(-5/2)
c3 = Fr(15, 8) * mpow(-7)              # (15/8) m^(-7/2)

# F(A) = (A*A)^(-1/2): DS <= 2, D2S <= 2, D3S = 0
F1 = 2 * c1
F2 = 4 * c2 + 2 * c1
F3 = 8 * c3 + 12 * c2
# W = A F
w1 = c0 + F1
w2 = 2 * F1 + F2
w3 = 3 * F2 + F3

def consts(N):
    sN = math.sqrt(N)
    w1f, w2f, w3f = float(w1), float(w2), float(w3)
    # theta = arg det W:  |D theta| <= sqrt(N) w1, etc.
    t1 = sN * w1f
    t2 = w1f ** 2 + sN * w2f
    t3 = 2 * w1f ** 3 + 3 * w2f * w1f + sN * w3f
    # phi = exp(-i theta / N)
    p1 = t1 / N
    p2 = t2 / N + t1 ** 2 / N ** 2
    p3 = t3 / N + 3 * t1 * t2 / N ** 2 + t1 ** 3 / N ** 3
    # Pi = W phi, ||W||_F = sqrt(N)
    P1 = w1f + sN * p1
    P2 = w2f + 2 * w1f * p1 + sN * p2
    P3 = w3f + 3 * w2f * p1 + 3 * w1f * p2 + sN * p3
    # ambient derivatives of Q = Pi o A, ||DA|| <= 19^(-1/2), D2A = 0
    D1, D2, D3 = P1 / 19 ** 0.5, P2 / 19, P3 / 19 ** 1.5
    iM = iN = 1.0                       # ||II|| for SU(N) in M_N (and products); nabla II = 0
    a1 = 4 / (3 * math.sqrt(19))        # Proposition w:prop:gram
    a2 = D2 + D1 * iM
    a3 = D3 + 3 * D2 * iM + D1 * iM ** 2 + iN * (D2 + D1 * iM) * D1
    s2inv = 19.0                         # sigma^-2, Proposition w:prop:gram
    d = N * N - 1
    hess = d * (2 * a1 ** 2 * a2 ** 2 * s2inv ** 2 + (a1 * a3 + a2 ** 2) * s2inv)
    grad = d * a1 * a2 * s2inv
    return dict(P1=P1, P2=P2, P3=P3, a2=a2, a3=a3, grad=grad, hess=hess)

print("c0..c3 =", c0, c1, c2, c3)
print("w1,w2,w3 =", w1, w2, w3, "=", float(w1), float(w2), float(w3))
for N in (2, 3):
    r = consts(N)
    print("N=%d" % N, {k: round(v, 3) for k, v in r.items()})

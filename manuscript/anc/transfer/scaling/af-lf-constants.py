"""Constants of Section 20.103: the rise of log x_L over j doublings of the box (Theorem on (LF) in the mean),
and the linear law that is equivalent to a bounded box in asymptotically free units (SU(2) and SU(3))."""
from math import exp, log, pi, sqrt
def X(a):
    c = exp(a) - 1
    return c / (1 + sqrt(1 - c * c))
low = exp(1 / 90) - 1                       # x_L >= low at beta_k
bad = 0
for j in range(1, 9):
    D = (43 / 45) ** (2 ** j) / 43          # D_3(beta_{k-j}; 2^k) <= D
    rise, bound = log(low / X(D)), 0.045 * (2 ** j - 1) - 0.007
    bad += rise < bound
    if j < 7: print(f"j={j}: rise at least {rise:.4f}, bound in the text {bound:.4f}")
print("violations", bad)
for N in (2, 3):
    b0, b1 = 11 * N / (48 * pi ** 2), 34 * N ** 2 / (3 * (16 * pi ** 2) ** 2)
    b, p = 4 * N * b0, b1 / (2 * b0 ** 2)
    f = lambda x: x / b - p * log(x)
    out = []
    for k in (10, 100, 1000, 10000):        # solve log(2^k lambda(beta)) = 0
        lo, hi = max(b * p, 1e-9), 10 * k + 10
        for _ in range(200):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if f(m) < k * log(2) else (lo, m)
        out.append(lo - b * k * log(2) - 2 * N * b1 / b0 * log(k))
    print(f"SU({N}): step {b*log(2):.4f}, beta_k - b k log 2 - (2 N b1/b0) log k =", [round(x, 4) for x in out], "(bounded)")

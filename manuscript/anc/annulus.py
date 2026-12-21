"""
Verified-numerics check, part 2 of the proof of D = 4/(3 pi) (Lemma 5.162).

Claim: for every (a,b) with a >= 0, b >= 0 and 0.2 <= sqrt(a^2+b^2) <= 4,
    m(a,b) = E|X - E X| < 4/(3 pi),
where X has density proportional to q(x) = e^{a x} s_b(sqrt(1-x^2)) on [-1,1],
s_b(r) = sinh(b r)/b (s_0(r) = r).  [Lemma 5.162(i).]

Method. Cover the region by axis-parallel cells [a0,a1]x[b0,b1] with dyadic
endpoints, and split [-1,1] into N dyadic subintervals [x0,x1].  On a cell
times a subinterval, q is enclosed by its values at corners:
  * a*x is bilinear, so e^{a x} lies between its corner values;
  * s_b(r) is increasing in b and in r, and r = sqrt(1-x^2) is monotone on each
    half of [-1,1] (with maximum 1 on a subinterval containing 0).
For every (a,b) in the cell,
  s = S/Z >= S_lo/Z_hi  =: s_lo  (>= 0 since a >= 0),
  m = 2 int (x-s)_+ q / int q  <=  2 int (x - s_lo)_+ q_hi / Z_lo,
because int (x-s)_+ q is decreasing in s.  Integrals are enclosed by
sum over subintervals of (width) x (range of the integrand).

Floating point: all grid points are dyadic rationals (exact in binary64);
exp, sinh, sqrt are assumed accurate to a few ulp (true for glibc/numpy).
Every computed lower (upper) bound is multiplied by (1 -/+ PAD) with
PAD = 1e-9, far larger than the accumulated rounding error (< 1e-12 relative
for sums of at most 2^16 nonnegative terms).
"""
import numpy as np, math, sys
PAD = 1e-9
TARGET = 4.0 / (3.0 * 3.14159266) * (1 - 1e-12)   # < 4/(3 pi) since pi < 3.14159266
NX = 65536
xe = np.linspace(-1.0, 1.0, NX + 1)                  # dyadic endpoints
x0, x1 = xe[:-1], xe[1:]
w = x1 - x0
r0, r1 = np.sqrt(1 - x0 * x0), np.sqrt(1 - x1 * x1)
rmin = np.minimum(r0, r1)
rmax = np.where((x0 <= 0) & (x1 >= 0), 1.0, np.maximum(r0, r1))

def sb(b, r):
    return r if b == 0 else np.sinh(b * r) / b

def m_upper(a0, a1, b0, b1):
    ax = np.stack([a0 * x0, a0 * x1, a1 * x0, a1 * x1])
    elo, ehi = np.exp(ax.min(0)), np.exp(ax.max(0))
    qlo = elo * sb(b0, rmin) * (1 - PAD)
    qhi = ehi * sb(b1, rmax) * (1 + PAD)
    Zlo = (w * qlo).sum() * (1 - PAD)
    Zhi = (w * qhi).sum() * (1 + PAD)
    # x*q: on x>=0 subintervals range [x0*qlo, x1*qhi]; on x<=0, [x0*qhi, x1*qlo]
    xq_lo = np.where(x0 >= 0, x0 * qlo, x0 * qhi)
    Slo = (w * xq_lo).sum()
    Slo = Slo * (1 - PAD) if Slo > 0 else Slo * (1 + PAD)
    s_lo = max(Slo / Zhi, 0.0)            # s >= 0 because a >= 0 (tilt to the right)
    plus_hi = np.maximum(x1 - s_lo, 0.0)  # sup of (x - s_lo)_+ on [x0,x1]
    T_hi = (w * plus_hi * qhi).sum() * (1 + PAD)
    return 2 * T_hi / Zlo * (1 + PAD)

def in_region(a0, a1, b0, b1, R0=0.2, R1=4.0):
    dmin2 = (max(a0, 0) ** 2 if a0 > 0 else 0) + (b0 ** 2 if b0 > 0 else 0)
    dmax2 = a1 ** 2 + b1 ** 2
    return dmax2 >= R0 * R0 and dmin2 <= R1 * R1

def main():
    size0 = 0.25                      # dyadic
    stack = []
    n = int(round(4.0 / size0))
    for i in range(n):
        for j in range(n):
            c = (i * size0, (i + 1) * size0, j * size0, (j + 1) * size0)
            if in_region(*c): stack.append(c)
    done = 0; worst = 0.0; minsize = 1.0
    while stack:
        a0, a1, b0, b1 = stack.pop()
        ub = m_upper(a0, a1, b0, b1)
        if ub < TARGET:
            done += 1; worst = max(worst, ub); minsize = min(minsize, a1 - a0)
            continue
        h = (a1 - a0) / 2
        if h < 2 ** -16:
            print("FAILED at cell", (a0, a1, b0, b1), "upper bound", ub); sys.exit(1)
        for c in [(a0, a0 + h, b0, b0 + h), (a0 + h, a1, b0, b0 + h),
                  (a0, a0 + h, b0 + h, b1), (a0 + h, a1, b0 + h, b1)]:
            if in_region(*c): stack.append(c)
    print("verified cells:", done, " smallest cell side:", minsize)
    print("max upper bound of m on the region:", worst, " < target", TARGET)

if __name__ == "__main__":
    main()

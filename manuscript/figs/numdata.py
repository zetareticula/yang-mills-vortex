"""Load every Monte Carlo log of the v34 numerical record into plain Python structures."""
import json, glob, os, ast
import numpy as np

PROG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "numerics")
ASQRT = {2.3: 0.368, 2.4: 0.268, 2.5: 0.184}   # a*sqrt(sigma), SU(2) Wilson action (approx., literature)
GL_X, GL_W = np.polynomial.legendre.leggauss(10)
GL_LAM = (GL_X + 1) / 2


def _pyrows(f):
    out = []
    for line in open(os.path.join(PROG, f)):
        line = line.strip()
        if line.startswith("{"):
            out.append(ast.literal_eval(line.replace("np.float64", "")))
    return out


def _jsonrows(f):
    return [json.loads(l) for l in open(os.path.join(PROG, f)) if l.strip().startswith("{")]


def twist():
    """(beta, L) -> dict(lam, D, err, F, Ferr, z, p1, p1err, complete)."""
    pts = {}
    for f in glob.glob(os.path.join(PROG, "tf_*.json")):
        b, L = os.path.basename(f).split("_")[1:3]
        b, L = float(b), int(L)
        if L % 2:          # odd L invalid for the checkerboard update
            continue
        for r in json.load(open(f)):
            pts.setdefault((b, L), {})[round(r["lam"], 12)] = (r["D"], r["err"])
    out = {}
    for key, d in pts.items():
        lam = np.array(sorted(d)); D = np.array([d[l][0] for l in lam]); E = np.array([d[l][1] for l in lam])
        complete = len(lam) == 10
        rec = dict(lam=lam, D=D, err=E, complete=complete, n=len(lam))
        if complete:
            w = GL_W / 2
            F = float((w * D).sum()); Fe = float(np.sqrt(((w * E) ** 2).sum()))
            z = np.exp(-F)
            rec.update(F=F, Ferr=Fe, z=z, p1=(1 - z) / 2, p1err=z * Fe / 2)
        b, L = key
        rec["Lsig"] = L * ASQRT[b]
        out[key] = rec
    return out


def rhc():
    """Frozen-frame directional (RHC) runs. Returns list of frame dicts; beta=2.4 runs flagged invalid."""
    rows = []
    for f in ["log_rhc23.txt", "log_rhc23n.txt", "log_rhc24.txt", "log_rhc25.txt", "log_rhc25b.txt"]:
        for r in _jsonrows(f):
            r["valid"] = r["L"] % 2 == 0
            rows.append(r)
    return rows


def sumrule():
    return _pyrows("log_sum.txt")


def stiffness():
    return json.load(open(os.path.join(PROG, "res_stiff_2.3.json")))


def gaussian_toy():
    m, T = 1.0, 2.0
    a = np.array([0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005])
    # lattice massive free field: per-step transfer q(a)=exp(-a E(a)), E from lattice dispersion at p=0
    E = np.arccosh(1 + (m * a) ** 2 / 2) / a
    q = np.exp(-a * E)
    qT = q ** (T / a)
    return a, q, qT, E / m


def physblocks():
    return dict(p23=_pyrows("log_p23.txt"), p25=_pyrows("log_p25_d2.txt") + _pyrows("log_p25_d4.txt"),
                s23=_pyrows("log_s23.txt"), s25=_pyrows("log_s25a.txt") + _pyrows("log_s25b.txt"),
                c23=_pyrows("log_c23.txt"), c25=_pyrows("log_c25.txt"))

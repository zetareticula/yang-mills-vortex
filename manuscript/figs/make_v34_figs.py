"""Figures for the v34 numerical record (Section num). Run: python3 make_v34_figs.py"""
import itertools
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
import numdata as nd

# ---- palette (validated: blue / aqua / orange, all-pairs, light) and chrome ----
BLUE, AQUA, ORANGE = "#2a78d6", "#1baf7a", "#eb6834"
BLUE_L, ORANGE_L = "#9ec5f4", "#f6b89c"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
NULLC = "#b9b8b1"
BCOL = {2.3: BLUE, 2.5: ORANGE, 2.4: AQUA}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "mathtext.fontset": "dejavusans",
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight",
    "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left",
})


def save(fig, name):
    fig.savefig(name + ".pdf"); fig.savefig(name + ".png", dpi=200); plt.close(fig)


# =====================================================================
# Fig 1: isometric view of the 4D lattice slice and the two geometries
# =====================================================================
def cube_faces(o, s=1.0):
    x, y, z = o
    v = np.array([[x, y, z], [x+s, y, z], [x+s, y+s, z], [x, y+s, z],
                  [x, y, z+s], [x+s, y, z+s], [x+s, y+s, z+s], [x, y+s, z+s]])
    F = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 3, 7, 4]]
    return [v[f] for f in F]


def lattice_edges(n, shift=(0, 0, 0)):
    segs = []
    sx, sy, sz = shift
    for i, j in itertools.product(range(n + 1), repeat=2):
        segs.append([(0+sx, i+sy, j+sz), (n+sx, i+sy, j+sz)])
        segs.append([(i+sx, 0+sy, j+sz), (i+sx, n+sy, j+sz)])
        segs.append([(i+sx, j+sy, 0+sz), (i+sx, j+sy, n+sz)])
    return segs


def iso(ax):
    ax.set_proj_type("ortho"); ax.view_init(elev=30, azim=-58)
    ax.set_axis_off(); ax.set_box_aspect((1, 1, 1))


def fig_slice():
    fig = plt.figure(figsize=(7.0, 3.5))
    # (a) frozen-frame geometry: x3 = 0 slice, three frozen hypercubes A, B, C along x0
    ax = fig.add_subplot(1, 2, 1, projection="3d"); iso(ax)
    n = 6
    ax.add_collection3d(Line3DCollection(lattice_edges(n), colors=GRID, linewidths=0.35))
    for (o, lab) in [((0, 2, 2), "A"), ((2, 2, 2), "B"), ((4, 2, 2), "C")]:
        pc = Poly3DCollection(cube_faces(o), facecolor=BLUE, alpha=0.22, edgecolor=BLUE, linewidths=0.9)
        ax.add_collection3d(pc)
        ax.text(o[0] + 0.5, o[1] + 0.5, o[2] + 1.35, lab, color=INK, ha="center", fontsize=9, weight="bold")
    # relative holonomy paths, d = 1 (A->B) and d = 1 (B->C), along x0
    for x0 in (1, 3):
        ax.plot([x0, x0 + 1], [2, 2], [2, 2], color=ORANGE, lw=3.0, solid_capstyle="round")
    ax.text(1.5, 1.2, 1.55, r"$w_{AB}$", color=INK2, fontsize=8)
    ax.text(3.5, 1.2, 1.55, r"$w_{BC}$", color=INK2, fontsize=8)
    # ghost x3 = 1 slice, offset along a fourth screen direction
    sh = (0.9, -0.9, 0.9)
    ax.add_collection3d(Line3DCollection(lattice_edges(n, sh), colors=GRID, linewidths=0.2, alpha=0.35))
    for o in [(0, 2, 2), (2, 2, 2), (4, 2, 2)]:
        oo = tuple(np.add(o, sh))
        ax.add_collection3d(Poly3DCollection(cube_faces(oo), facecolor=BLUE, alpha=0.07, edgecolor=BLUE, linewidths=0.3))
    ax.set_xlim(0, n + 1); ax.set_ylim(-1, n); ax.set_zlim(0, n + 1)
    ax.text2D(0.02, 1.0, "(a) Frozen frames A, B, C\n     slice $x_3=0$; faint copy: $x_3=1$", transform=ax.transAxes,
              color=INK, fontsize=8.5, weight="bold", va="top")
    ax.text2D(0.0, 0.02, "axes $x_0\\to$, $x_1\\nearrow$, $x_2\\uparrow$", transform=ax.transAxes, color=MUTED, fontsize=7.5)

    # (b) twist sheet: plaquettes (0,1) at x0 = x1 = 0, every x2, x3 (stacked x3 slices)
    ax = fig.add_subplot(1, 2, 2, projection="3d"); iso(ax)
    n = 4
    for k, alpha in zip(range(3), [1.0, 0.45, 0.2]):
        sh = (2.8 * k, -0.4 * k, 1.3 * k)
        ax.add_collection3d(Line3DCollection(lattice_edges(n, sh), colors=GRID, linewidths=0.35 * alpha, alpha=alpha))
        quads = []
        for x2 in range(n):
            quads.append(np.array([[0, 0, x2], [1, 0, x2], [1, 1, x2], [0, 1, x2]]) + np.array(sh))
        ax.add_collection3d(Poly3DCollection(quads, facecolor=ORANGE, alpha=0.75 * alpha, edgecolor="white", linewidths=0.8))
    ax.set_xlim(0, n + 6); ax.set_ylim(-2, n + 1); ax.set_zlim(0, n + 4)
    ax.text2D(0.02, 1.0, "(b) Twist sheet $P_*$\n     plaquettes $(0,1)$ at $x_0=x_1=0$, all $x_2,x_3$", transform=ax.transAxes,
              color=INK, fontsize=8.5, weight="bold", va="top")
    ax.text2D(0.0, 0.02, "copies $x_3=0,1,2$ displaced along a fourth screen axis (fading)\n"
              r"weight $\beta\,(1-2\lambda)$ on $P_*$; $\lambda:0\to1$ inserts the flux",
              transform=ax.transAxes, color=MUTED, fontsize=7.5)
    fig.subplots_adjust(wspace=0.02)
    save(fig, "fig_v34_slice")


# =====================================================================
# Fig 2: twist integrand D(lambda) and its symmetric part
# =====================================================================
MARK = {4: "o", 6: "s", 8: "o", 10: "s", 12: "D"}


def fig_twist(tw):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
    ax = axs[0]
    for (b, L), r in sorted(tw.items()):
        norm = r["D"][0] if r["lam"][0] < 0.02 else np.abs(r["D"]).max()
        ax.plot(r["lam"], r["D"] / norm, marker=MARK[L], ms=4, lw=1.4, color=BCOL[b],
                mfc=BCOL[b] if L in (6, 12) else "white", mew=1.1,
                label=f"$\\beta={b}$, ${L}^4$  ($L\\sqrt{{\\sigma}}\\approx{r['Lsig']:.2f}$)")
    ax.axhline(0, color=AXIS, lw=0.8); ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$D(\lambda)/D(\lambda_1)$")
    ax.set_title("(a) Twist integrand, normalised")
    ax.legend(fontsize=6.6, loc="lower left", handlelength=2.2)
    ax = axs[1]
    for (b, L), r in sorted(tw.items()):
        if not r["complete"]:
            continue
        lam, D, E = r["lam"], r["D"], r["err"]
        S = D[:5] + D[::-1][:5]; Se = np.sqrt(E[:5] ** 2 + E[::-1][:5] ** 2)
        ax.errorbar(lam[:5], S, yerr=Se, marker=MARK[L], ms=4, lw=1.4, capsize=2, color=BCOL[b],
                    mfc=BCOL[b] if L in (6, 12) else "white", mew=1.1)
        ax.annotate(f"${L}^4$", (lam[4], S[4]), xytext=(4, 0), textcoords="offset points",
                    color=INK2, fontsize=7, va="center")
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xlabel(r"$\lambda\in[0,\frac{1}{2}]$"); ax.set_ylabel(r"$D(\lambda)+D(1-\lambda)$")
    ax.set_title("(b) Symmetric part: integrates to $2F$")
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig_v34_twist")


# =====================================================================
# Fig 3: collapse test, F and p(e=1) against L sqrt(sigma)
# =====================================================================
def fig_collapse(tw):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for b in (2.3, 2.5):
        pts = sorted([(r["Lsig"], r, L) for (bb, L), r in tw.items() if bb == b and r["complete"]], key=lambda t: t[0])
        if not pts:
            continue
        x = [p[0] + (0.025 if b == 2.5 else -0.025) for p in pts]
        for ax, key, ekey in [(axs[0], "F", "Ferr"), (axs[1], "p1", "p1err")]:
            y = [p[1][key] for p in pts]; e = [p[1][ekey] for p in pts]
            ax.errorbar(x, y, yerr=e, color=BCOL[b], marker="o", ms=5, lw=1.6, capsize=2.5, mec="white", mew=0.8,
                        label=f"$\\beta={b}$  ($a\\sqrt{{\\sigma}}\\approx{nd.ASQRT[b]}$)")
            for xi, yi, p in zip(x, y, pts):
                ax.annotate(f"${p[2]}^4$", (xi, yi), xytext=(6, 4), textcoords="offset points", color=INK2, fontsize=7)
    axs[0].set_ylabel(r"$F=-\log z$"); axs[0].set_title("(a) Twist free energy")
    axs[1].set_ylabel(r"$p(e{=}1)=(1-z)/2$"); axs[1].set_title("(b) Flux probability (Theorem H)")
    for ax, lo in zip(axs, (-0.22, -0.11)):
        ax.axhspan(lo, 0, color=GRID, alpha=0.6, lw=0)
        ax.axhline(0, color=AXIS, lw=0.9)
        ax.text(1.23, lo * 0.55, "excluded by Theorem H ($z\\leq1$)", color=MUTED, fontsize=6.8, va="center")
        ax.set_xlabel(r"box size $L\sqrt{\sigma}$"); ax.set_ylim(bottom=lo); ax.set_xlim(1.2, 2.5)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=7.5, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(w_pad=2.0, rect=(0, 0.07, 1, 1))
    save(fig, "fig_v34_collapse")


# =====================================================================
# Fig 4: directional test, lambda_min vs its sign-flip null, per frame
# =====================================================================
def fig_rhc(rows):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharex=True, sharey=True)
    for ax, kind in zip(axs, ["raw", "smeared"]):
        lim = 0.36
        ax.fill_between([0, lim], [0, lim], [lim, lim], color=BLUE_L, alpha=0.18, lw=0)
        ax.plot([0, lim], [0, lim], color=AXIS, lw=1.0, ls="--")
        ax.text(0.03, 0.33, "signal above 95% null", color=INK2, fontsize=7)
        for r in rows:
            if not r["valid"]:
                continue
            near = {2.3: "d1", 2.5: "d2"}[r["beta"]]; far = {2.3: "d2", 2.5: "d4"}[r["beta"]]
            for dk, filled in [(near, True), (far, False)]:
                v = r.get(f"{dk}_{kind}")
                if v is None:
                    continue
                c = BCOL[r["beta"]]
                ax.errorbar(v["lam_null95"], v["lam_min"], yerr=v["lam_err"], fmt="o", ms=5, color=c,
                            mfc=c if filled else "white", mew=1.1, elinewidth=0.6, alpha=0.95, capsize=0)
        ax.set_xlim(0.1, lim); ax.set_ylim(0, lim); ax.set_aspect("equal")
        ax.set_xlabel(r"95% sign-flip null of $\lambda_{\min}$")
        ax.set_title(f"({'a' if kind=='raw' else 'b'}) {kind.capitalize()} links")
    axs[0].set_ylabel(r"measured $\lambda_{\min}=3(s_2+s_3)$")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=BLUE, marker="o", ls="", label=r"$\beta=2.3$, $8^4$"),
         Line2D([], [], color=ORANGE, marker="o", ls="", label=r"$\beta=2.5$, $16^4$"),
         Line2D([], [], color=INK2, marker="o", ls="", mfc=INK2, label=r"near pair ($d\sqrt{\sigma}\approx0.37$)"),
         Line2D([], [], color=INK2, marker="o", ls="", mfc="white", label=r"far pair ($d\sqrt{\sigma}\approx0.74$)")]
    fig.legend(handles=h, fontsize=7, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(w_pad=1.0, rect=(0, 0.05, 1, 1))
    save(fig, "fig_v34_rhc")


# =====================================================================
# Fig 5: singular values of E[Ad w] as a 3D cloud (isometric)
# =====================================================================
def fig_svcloud(rows):
    fig = plt.figure(figsize=(7.0, 3.4))
    for i, kind in enumerate(["raw", "smeared"]):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        ax.set_proj_type("ortho"); ax.view_init(elev=24, azim=-50)
        for r in rows:
            if not r["valid"]:
                continue
            near = {2.3: "d1", 2.5: "d2"}[r["beta"]]; far = {2.3: "d2", 2.5: "d4"}[r["beta"]]
            for dk, filled in [(near, True), (far, False)]:
                v = r.get(f"{dk}_{kind}")
                if v is None:
                    continue
                s1, s2, s3 = v["sv"]; c = BCOL[r["beta"]]
                ax.plot([s1, s1], [s2, s2], [0, s3], color=c, lw=0.5, alpha=0.5)
                ax.scatter([s1], [s2], [s3], s=26, color=c if filled else "white", edgecolor=c, linewidths=1.0, depthshade=False)
                ax.scatter([s1], [s2], [0], s=5, color=NULLC, depthshade=False)
        t = np.linspace(0, 0.08, 2)
        ax.plot(t, t, t, color=INK2, lw=0.9, ls="--")
        ax.text(0.085, 0.085, 0.085, "isotropic\n$s_1=s_2=s_3$", color=INK2, fontsize=6.5)
        ax.set_xlim(0, 0.3); ax.set_ylim(0, 0.12); ax.set_zlim(0, 0.08)
        ax.set_xlabel("$s_1$", labelpad=-2); ax.set_ylabel("$s_2$", labelpad=-2); ax.set_zlabel("$s_3$", labelpad=-2)
        ax.tick_params(labelsize=6, pad=-1)
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.pane.set_facecolor((0.99, 0.99, 0.985, 1)); a.pane.set_edgecolor(GRID)
            a._axinfo["grid"]["color"] = GRID; a._axinfo["grid"]["linewidth"] = 0.5
        ax.set_title(f"({'a' if i==0 else 'b'}) {kind.capitalize()}: singular values of $\\mathbb{{E}}\\,\\mathrm{{Ad}}_w$",
                     fontsize=8.5, loc="left", pad=0)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=BLUE, marker="o", ls="", label=r"$\beta=2.3$, $8^4$"),
         Line2D([], [], color=ORANGE, marker="o", ls="", label=r"$\beta=2.5$, $16^4$"),
         Line2D([], [], color=INK2, marker="o", ls="", label="near pair (filled)"),
         Line2D([], [], color=INK2, marker="o", ls="", mfc="white", label="far pair (open)"),
         Line2D([], [], color=NULLC, marker="o", ms=3, ls="", label="shadow on $s_3=0$")]
    fig.legend(handles=h, fontsize=7, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02))
    save(fig, "fig_v34_svcloud")


# =====================================================================
# Fig 6: Theorem G anisotropy at matched physical separation
# =====================================================================
def fig_aniso(rows):
    groups = [("$\\beta=2.3$, $d=1$", 2.3, "d1"), ("$\\beta=2.5$, $d=2$", 2.5, "d2"),
              ("$\\beta=2.3$, $d=2$ (floor)", 2.3, "d2"), ("$\\beta=2.5$, $d=4$ (floor)", 2.5, "d4")]
    nullmean = {}
    for r in rows:
        for k, v in r.items():
            if isinstance(v, dict) and "trace_null_mean" in v:
                nullmean.setdefault((r["beta"], k), []).append(v["trace_null_mean"])
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4), sharey=True)
    ylab = []
    for j, (lab, b, dk) in enumerate(groups):
        fr = [r for r in rows if r["valid"] and r["beta"] == b and f"{dk}_raw" in r]
        an = np.array([(r[f"{dk}_raw"]["sv"][0] - r[f"{dk}_raw"]["sv"][2]) ** 2 for r in fr])
        y = len(groups) - 1 - j; ylab.append((y, lab))
        c = BCOL[b]; filled = "floor" not in lab
        axs[0].scatter(an, np.full(len(an), y) + np.linspace(-0.12, 0.12, len(an)), s=10, color=NULLC, zorder=2)
        axs[0].errorbar(an.mean(), y, xerr=an.std(ddof=1) / np.sqrt(len(an)), fmt="o", ms=6, color=c,
                        mfc=c if filled else "white", mew=1.2, capsize=3, zorder=3)
        for kk, (kind, off) in enumerate([("raw", 0.14), ("smeared", -0.14)]):
            tr = np.array([r[f"{dk}_{kind}"].get("trace", 2 * sum(r[f"{dk}_{kind}"]["sv"])) for r in fr])
            nm = np.mean(nullmean[(b, f"{dk}_{kind}")])
            m, e = tr.mean() - nm, tr.std(ddof=1) / np.sqrt(len(tr))
            axs[1].errorbar(m, y + off, xerr=e, fmt="o" if kind == "raw" else "D", ms=5, color=c,
                            mfc=c if filled else "white", mew=1.2, capsize=3)
    axs[1].axvline(0, color=AXIS, lw=0.9)
    axs[0].set_yticks([y for y, _ in ylab]); axs[0].set_yticklabels([l for _, l in ylab], fontsize=7.5)
    axs[0].set_xlabel(r"$(s_1-s_3)^2$  (raw; lower bound in Thm G(iv))")
    axs[1].set_xlabel(r"$\mathrm{Tr}\,\mathbb{E}\,\mathrm{Ad}_w-$ null mean   (o raw, $\diamond$ smeared)")
    axs[0].set_title("(a) Anisotropy lower bound"); axs[1].set_title("(b) Bias-corrected trace")
    for ax in axs:
        ax.grid(axis="y", visible=False)
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_v34_aniso")


# =====================================================================
# Fig 7: foundational checks (sum rule, stiffness, fixed-time contraction)
# =====================================================================
def fig_checks():
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4))
    ax = axs[0]
    sr = nd.sumrule()
    for pinned, c, off in [(False, NULLC, -0.03), (True, BLUE, 0.03)]:
        rr = [r for r in sr if r["pinned"] == pinned]
        ax.errorbar([r["beta"] + off for r in rr], [r["App"] for r in rr], yerr=[r["App_err"] for r in rr],
                    fmt="o", ms=5, color=c if pinned else INK2, mfc=c if pinned else "white", mew=1.1, capsize=2.5,
                    label="neighbours pinned" if pinned else "free (gauge orbit)")
    ax.axhline(0, color=AXIS, lw=0.9)
    ax.set_xlabel(r"$\beta$"); ax.set_ylabel(r"$f''(0)=\mathbb{E}H''-\mathrm{Var}\,H'$")
    ax.set_title("(a) Link curvature"); ax.legend(fontsize=6.5, loc="upper left")
    ax.set_xticks([2.0, 2.3, 2.5])
    ax = axs[1]
    st = nd.stiffness()
    r = [s["r"] for s in st]
    ax.errorbar(r, [s["Ea0"] for s in st], yerr=[s["err"] for s in st], fmt="o", ms=5, color=BLUE, capsize=2.5, mec="white")
    ax.axhline(0, color=AXIS, lw=0.9)
    ax.set_xlabel("separation $r$ (lattice units)"); ax.set_ylabel(r"$\mathbb{E}\,a_0(w)$")
    ax.set_title(r"(b) Pinned transport, $\beta=2.3$"); ax.set_xticks(r)
    ax = axs[2]
    a, q, qT, E = nd.gaussian_toy()
    ax.semilogx(a, q, marker="o", ms=4, color=INK2, mfc="white", lw=1.3, label="per step $q(a)$")
    ax.semilogx(a, qT, marker="o", ms=4, color=BLUE, lw=1.6, label="fixed time $q(a)^{T/a}$")
    ax.axhline(np.exp(-2), color=AXIS, ls="--", lw=0.8)
    ax.text(0.006, np.exp(-2) + 0.04, r"$e^{-mT}$", color=INK2, fontsize=7)
    ax.set_xlabel("lattice spacing $a$ ($m=1$, $T=2$)"); ax.set_ylabel("contraction factor")
    ax.set_title("(c) Contraction"); ax.legend(fontsize=6.5, loc="center left")
    ax.invert_xaxis(); ax.set_ylim(0, 1.05)
    fig.tight_layout(w_pad=1.2)
    save(fig, "fig_v34_checks")


if __name__ == "__main__":
    tw = nd.twist(); rows = nd.rhc()
    fig_slice(); fig_twist(tw); fig_collapse(tw); fig_rhc(rows); fig_svcloud(rows); fig_aniso(rows); fig_checks()
    print("ok")

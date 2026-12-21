"""Generate the twist tables of Section num from the raw Monte Carlo output."""
import numpy as np
import numdata as nd

tw = nd.twist()
keys = [(2.3, 4), (2.3, 6), (2.5, 8), (2.5, 10), (2.5, 12)]
NMEAS = {(2.3, 4): 20000, (2.3, 6): 20000, (2.5, 8): 10000, (2.5, 10): 10000, (2.5, 12): 10000}

with open("../tab_v34_twist.tex", "w") as f:
    f.write("\\begin{tabular}{lcccccc}\n\\hline\n")
    f.write("point & $a\\sqrt\\sigma$ & $L\\sqrt\\sigma$ & sweeps/node & $F=-\\log z$ & $z$ & $p(e{=}1)$\\\\\n\\hline\n")
    for k in keys:
        b, L = k; r = tw.get(k)
        head = f"$\\beta={b}$, ${L}^4$ & ${nd.ASQRT[b]:.3f}$ & ${L*nd.ASQRT[b]:.2f}$ & ${NMEAS[k]}$"
        if r is None or not r["complete"]:
            n = 0 if r is None else r["n"]
            f.write(head + f" & \\multicolumn{{3}}{{c}}{{running: {n}/10 nodes}}\\\\\n")
        else:
            f.write(head + f" & ${r['F']:.3f}\\pm{r['Ferr']:.3f}$ & ${r['z']:.3f}$ & ${r['p1']:.3f}\\pm{r['p1err']:.3f}$\\\\\n")
    f.write("\\hline\n\\end{tabular}\n")

with open("../tab_v34_D.tex", "w") as f:
    f.write("\\begin{tabular}{c" + "r" * len(keys) + "}\n\\hline\n")
    f.write("$\\lambda_i$ & " + " & ".join(f"$\\beta={b}$, ${L}^4$" for b, L in keys) + "\\\\\n\\hline\n")
    for i, lam in enumerate(nd.GL_LAM):
        cells = []
        for k in keys:
            r = tw.get(k)
            j = None if r is None else np.where(np.isclose(r["lam"], lam))[0]
            if r is None or len(j) == 0:
                cells.append("---")
            else:
                j = j[0]; cells.append(f"${r['D'][j]:.2f}({int(round(100*r['err'][j]))})$")
        f.write(f"${lam:.4f}$ & " + " & ".join(cells) + "\\\\\n")
    f.write("\\hline\n\\end{tabular}\n")
print("tables ok")

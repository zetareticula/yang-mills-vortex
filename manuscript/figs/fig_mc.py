"""Figure: 4D SU(2) Monte Carlo plaquette vs beta, with the rigorously controlled
strong-coupling region and the leading strong- and weak-coupling terms. Reads mc_su2.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.special import ive
exec(open("make_figs.py").read().split("W2=(6.4,2.5)")[0].split("from scipy.linalg import expm")[1])
d=json.load(open("mc_su2.json")); D=d["data"]
b=np.array([x["beta"] for x in D]); p=np.array([x["plaq"] for x in D]); e=np.array([x["err"] for x in D]); tau=np.array([x["tau"] for x in D])
bb=np.geomspace(0.04,4.5,300); sc=ive(2,bb)/ive(1,bb); pt=1-3/(4*bb)
fig,ax=plt.subplots(1,2,figsize=(6.4,2.6))
a=ax[0]
a.axvspan(0.04,1/12,color=C1,alpha=0.10,lw=0); a.text(0.046,0.9,"rigorous\nstrong-coupling\ncontrol\n"+r"($\beta<1/12$)",fontsize=6.8,color=INK,va="top")
a.axvspan(1.5,2.6,color=C2,alpha=0.10,lw=0); a.text(1.52,0.03,"crossover\nwindow",fontsize=6.8,color=INK)
a.plot(bb,sc,"--",color=C1,lw=1.2,label=r"strong coupling, $I_2(\beta)/I_1(\beta)$")
a.plot(bb[bb>0.8],pt[bb>0.8],"-.",color=C3,lw=1.2,label=r"weak coupling, $1-\frac{3}{4\beta}$")
a.errorbar(b,p,yerr=e,fmt="o",ms=3.5,color=INK,ecolor=INK,elinewidth=0.8,capsize=1.5,label=rf"Monte Carlo, ${d['L']}^4$")
a.set_xscale("log"); a.set_ylim(0,1); a.set_xlim(0.04,4.5); a.set_xlabel(r"$\beta$"); a.set_ylabel(r"$\langle\frac{1}{2}\mathrm{Tr}\,U_p\rangle$")
a.set_title(r"(a) 4D $SU(2)$ plaquette",loc="left"); a.legend(frameon=False,loc="upper left",bbox_to_anchor=(0.22,1.0)); clean(a)
a=ax[1]
rs=np.abs(p-ive(2,b)/ive(1,b)); rw=np.abs(p-(1-3/(4*b)))
a.errorbar(b,rs,yerr=e,fmt="s-",ms=3.5,color=C1,lw=1.1,elinewidth=0.8,capsize=1.5,label="deviation from strong coupling")
m=b>0.6; a.errorbar(b[m],rw[m],yerr=e[m],fmt="^-.",ms=3.5,color=C3,lw=1.1,elinewidth=0.8,capsize=1.5,label="deviation from weak coupling")
a.axvspan(1.5,2.6,color=C2,alpha=0.10,lw=0)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(0.04,4.5); a.set_xlabel(r"$\beta$"); a.set_ylabel("absolute deviation")
a.set_title("(b) neither expansion holds in the window",loc="left"); a.legend(frameon=False,loc="upper left"); clean(a)
fig.tight_layout(); fig.savefig("fig_mc.pdf"); plt.close(fig)
print("tau_int range",tau.min(),tau.max())

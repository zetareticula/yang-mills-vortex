"""Figures for the manuscript. Every quantity is either an exact formula from the paper,
an exact numerical evaluation (character expansions, matrix spectra), or sampled with a fixed seed.
Run: python3 make_figs.py   (writes fig*.pdf next to this script)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import ive
from scipy.linalg import expm
plt.rcParams.update({"font.family":"serif","font.serif":["cmr10","DejaVu Serif"],"axes.formatter.use_mathtext":True,
 "mathtext.fontset":"cm","font.size":9,"axes.titlesize":9,"axes.labelsize":9,"legend.fontsize":7.5,
 "xtick.labelsize":8,"ytick.labelsize":8,"pdf.fonttype":42,"ps.fonttype":42,"axes.linewidth":0.6,
 "axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#52514e","axes.labelcolor":"#0b0b0b",
 "grid.color":"#e4e3df","grid.linewidth":0.5,"lines.linewidth":1.6,"figure.dpi":150,"savefig.bbox":"tight"})
C1,C2,C3,C4,C5="#2a78d6","#eb6834","#1baf7a","#eda100","#6250d6"; INK="#0b0b0b"; INK2="#52514e"
def clean(ax):
    for s in ("top","right"): ax.spines[s].set_visible(False)
    ax.grid(True,which="major"); ax.set_axisbelow(True)
W2=(6.4,2.5)
# ---------------- Fig 1: rigorous strong-coupling thresholds -----------------
N=np.arange(2,11)
fig,ax=plt.subplots(1,2,figsize=W2)
a=ax[0]
a.plot(N,N**2/48,"-o",color=C1,ms=4,label=r"curvature $N^2/48$")
a.plot(N,np.full(len(N),1/18),"--s",color=C2,ms=4,label=r"Dobrushin $1/18$")
a.plot(N,np.full(len(N),9e-5),":^",color=C3,ms=4,label=r"cluster exp. $9\times10^{-5}$")
a.plot(N,np.full(len(N),3e-5),"-.v",color=C5,ms=4,label=r"area law $3\times10^{-5}$")
a.set_yscale("log"); a.set_xlabel(r"$N$"); a.set_ylabel(r"largest controlled $\beta$")
a.set_title(r"(a) thresholds in the Wilson $\beta$",loc="left"); a.legend(frameon=False,loc="center left",bbox_to_anchor=(0.30,0.42)); clean(a)
a=ax[1]
a.plot(N,np.full(len(N),96.),"-o",color=C1,ms=4,label=r"curvature: $\lambda>96$")
a.plot(N,36*N**2,"--s",color=C2,ms=4,label=r"Dobrushin: $\lambda>36N^2$")
a.plot(N,2*N**2/9e-5,":^",color=C3,ms=4,label=r"cluster exp.")
a.set_yscale("log"); a.set_xlabel(r"$N$"); a.set_ylabel(r"smallest controlled $\lambda=g^2N$")
a.set_title(r"(b) in the 't Hooft coupling",loc="left"); a.legend(frameon=False,loc="center right"); clean(a)
fig.tight_layout(); fig.savefig("fig_thresholds.pdf"); plt.close(fig)
# ---------------- Fig 2: exact 2D crossover into the Dobrushin region ----------
K=np.arange(1,400)            # k = 2j+1, SU(2)
th=np.linspace(1e-4,np.pi-1e-4,4001)
chi=np.sin(np.outer(K,th))/np.sin(th)         # chi_j(theta)
def block_osc(coeff):          # coeff[k-1] = a_k^{n^2}; weight w = sum d_k a_k chi_k
    w=(K*coeff)@chi
    return np.log(w.max()/w.min())
def acoef(beta):               # normalized character coefficients of e^{beta cos theta}
    return ive(K,beta)/ive(1,beta)
from decimal import Decimal as Dc, getcontext
def _besseli_dec(k,beta,terms):
    x=Dc(beta)/2; x2=x*x; t=x**k
    for j in range(1,k+1): t/=j
    s=Dc(0); m=0
    while m<terms:
        s+=t; m+=1; t=t*x2/(m*(m+k))
    return s
def alpha_block(beta,n):
    """alpha_0=(1/2)*2*3*delta(Phi), delta=log(max w/min w), w=sum_k k a_k^{n^2} chi_k (SU(2)).
    Double precision on a theta grid when well conditioned; otherwise exact high-precision
    evaluation (decimal Bessel series) at theta=0 and theta=pi, where the extrema lie (checked
    on all well-conditioned cases)."""
    c=acoef(beta)**(n*n); w=(K*c)@chi
    if w.min()>1e-8*w.max(): return 3.0*np.log(w.max()/w.min())
    getcontext().prec=int(2*beta/2.3)+60
    kmax=int(25*np.sqrt(beta)/n+80); terms=int(4*beta+200)
    I=[_besseli_dec(k,beta,terms) for k in range(1,kmax+1)]
    ck=[(I[k-1]/I[0])**(n*n) for k in range(1,kmax+1)]
    w0=sum(Dc(k*k)*ck[k-1] for k in range(1,kmax+1))
    wpi=sum(Dc(k*k)*ck[k-1]*(1 if k%2 else -1) for k in range(1,kmax+1))
    return 3.0*float((w0/wpi).ln())
def alpha_cont(X): return 3.0*block_osc(np.exp(-X*(K**2-1)/4))
fig,ax=plt.subplots(1,2,figsize=W2)
a=ax[0]; Xs=np.geomspace(1.5,40,60)
a.plot(Xs,[alpha_cont(x) for x in Xs],"-",color=INK,lw=1.2,label=r"heat kernel $p_X$ ($a\to0$)")
for n,c,st in [(1,C2,"--"),(2,C3,"-."),(4,C1,":")]:
    a.plot(Xs,[alpha_block(2*n*n/x,n) for x in Xs],st,color=c,label=rf"exact block, $\ell/a={n}$")
a.axhline(1,color=INK2,lw=0.8); a.text(30,1.15,r"$\alpha_0=1$",color=INK2,fontsize=7.5,ha="center")
a.set_xscale("log"); a.set_yscale("log"); a.set_xticks([2,5,10,20,40]); a.set_xticklabels(["2","5","10","20","40"]); a.minorticks_off(); a.set_xlabel(r"$X=g^2\ell^2$"); a.set_ylabel(r"Dobrushin quantity $\alpha_0$")
a.set_title(r"(a) block interaction at scale $\ell$, $SU(2)$",loc="left"); a.legend(frameon=False,loc="lower left"); clean(a)
a=ax[1]
for beta,c,mk in [(8,C1,"o"),(32,C2,"s"),(128,C3,"^")]:
    depth=np.arange(0,int(np.log2(np.sqrt(beta*20)))+2); vals=[]
    for i in depth:
        n=2**i; X=2*n*n/beta
        vals.append(6*beta if i==0 else alpha_block(beta,n))
    a.plot(depth,vals,"-"+mk,color=c,ms=4,label=rf"bare $\beta={beta}$")
a.axhline(1,color=INK2,lw=0.8); a.set_yscale("log"); a.set_xlabel(r"decimation depth $i$  (block side $2^i a$)")
a.set_ylabel(r"$\alpha_0$ of the block interaction"); a.set_title(r"(b) exact decimation heats the system",loc="left")
a.legend(frameon=False,loc="upper right"); clean(a)
fig.tight_layout(); fig.savefig("fig_2d_crossover.pdf"); plt.close(fig)
# ---------------- Fig 3: exact 2D string tension and twist free energy ---------
fig,ax=plt.subplots(1,2,figsize=W2)
a=ax[0]; b=np.geomspace(0.5,400,200); ga2=2/b
sig=-np.log(ive(2,b)/ive(1,b))*b/2
a.plot(ga2,sig,"-",color=C1,label=r"exact lattice, $-\log a_{1/2}(\beta)/(g^2a^2)$")
a.axhline(0.75,color=INK,lw=0.9,ls="--"); a.text(0.006,0.69,r"continuum $C_f/2=3/4$",fontsize=7.5,color=INK)
a.set_xscale("log"); a.set_xlabel(r"$g^2a^2=2/\beta$"); a.set_ylabel(r"$\sigma_{\rm phys}/g^2$")
a.set_title(r"(a) exact 2D string tension, $SU(2)$",loc="left"); a.legend(frameon=False,loc="lower left"); clean(a)
a=ax[1]; n=np.arange(1,9)
for beta,c,mk in [(1e-5,C1,"o"),(4e-5,C2,"s"),(9e-5,C3,"^")]:
    s_=np.log(1/(np.exp(beta)-1))-8.3; a.plot(n,2*n**2*np.exp(-s_*n**2),"-"+mk,color=c,ms=4,label=r"$SU(N)$ bound, $\beta=%s\times10^{-5}$"%("%g"%(beta*1e5)))
a.axhline(np.pi**2/2,color=INK,lw=0.9,ls="--"); a.text(5,np.pi**2/2*4,r"Maxwell, every $n$ ($\beta=1$, $\alpha=\pi$)",fontsize=7.5,ha="center")
a.set_yscale("log"); a.set_ylim(1e-30,1e4); a.set_xlabel(r"block side $n$"); a.set_ylabel(r"twist free energy $\tau(n)$")
a.set_title(r"(b) abelian stays cold, non-abelian condenses",loc="left"); a.legend(frameon=False,loc="lower left"); clean(a)
fig.tight_layout(); fig.savefig("fig_order_params.pdf"); plt.close(fig)
# ---------------- Fig 4: plaquette Hessian statistics --------------------------
rng=np.random.default_rng(7)
def haar(N):
    Z=(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))/np.sqrt(2); Q,R=np.linalg.qr(Z)
    Q=Q@np.diag(np.diag(R)/abs(np.diag(R))); return Q/np.linalg.det(Q)**(1/N)
def alg(N):
    A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)); A=(A-A.conj().T)/2; return A-np.trace(A)/N*np.eye(N)
def hess_ratio(N):
    U=[haar(N) for _ in range(4)]; X=[alg(N) for _ in range(4)]
    g=[U[0],U[0]@U[1],U[0]@U[1],U[0]@U[1]@np.linalg.inv(U[2])]; sgn=[1,1,-1,-1]
    Y=[s*gi@x@gi.conj().T for s,gi,x in zip(sgn,g,X)]
    W=U[0]@U[1]@np.linalg.inv(U[2])@np.linalg.inv(U[3])
    A=sum(y@y for y in Y)+2*sum(Y[i]@Y[j] for i in range(4) for j in range(i+1,4))
    return -np.real(np.trace(A@W))/sum(np.sum(abs(x)**2) for x in X)   # = N * Hess sigma / |X|^2
fig,ax=plt.subplots(figsize=(3.4,2.4))
for N_,c,st in [(2,C1,"-"),(3,C2,"--"),(4,C3,"-.")]:
    r=np.array([hess_ratio(N_) for _ in range(20000)])
    ax.hist(r,bins=120,range=(-4.5,4.5),density=True,histtype="step",color=c,ls=st,lw=1.3,label=rf"$N={N_}$ (min {r.min():.2f})")
ax.axvline(-4,color=INK,lw=1.0); ax.text(-3.9,0.02,"sharp bound\n$-4$ (Lemma)",fontsize=7,va="bottom")
ax.set_yscale("log"); ax.set_xlabel(r"$N\,\mathrm{Hess}\,\sigma_p(v,v)/|v|^2$, random $U$, $v$"); ax.set_ylabel("density")
ax.legend(frameon=False,loc="upper right"); clean(ax)
fig.tight_layout(); fig.savefig("fig_hessian.pdf"); plt.close(fig)
# ---------------- Fig 5: Gram symbol spectrum over the Brillouin zone -----------
B=np.array([[82,34,46,50],[34,82,66,70],[46,66,82,82],[50,70,82,82]],float)
def spec(k):
    z=1-np.exp(1j*np.asarray(k)); M=np.diag(z)@B@np.diag(z).conj(); return np.linalg.eigvalsh((M+M.conj().T)/2)
s=np.linspace(-np.pi,np.pi,161); lo=np.zeros((161,161)); hi=np.zeros((161,161))
for i,x in enumerate(s):
    for j,y in enumerate(s):
        e=spec([x,x,y,y]); lo[j,i]=e[0]; hi[j,i]=e[-1]
fig,ax=plt.subplots(1,2,figsize=(6.4,2.6))
for a,Z,cm,tt,bd in [(ax[0],lo,"Blues_r",r"(a) $\lambda_{\min}(\widehat C(k))-19L$",r"bound $-12/5$"),(ax[1],hi,"Blues",r"(b) $\lambda_{\max}(\widehat C(k))-19L$",r"bound $1040$")]:
    im=a.imshow(Z,origin="lower",extent=[-np.pi,np.pi,-np.pi,np.pi],cmap=cm,aspect="equal")
    cb=fig.colorbar(im,ax=a,fraction=0.046,pad=0.03); cb.ax.tick_params(labelsize=7); cb.outline.set_linewidth(0.4)
    a.set_xlabel(r"$k_1=k_2$"); a.set_ylabel(r"$k_3=k_4$"); a.set_title(tt,loc="left")
    a.text(0.02,0.03,f"slice range [{Z.min():.2f}, {Z.max():.1f}]; {bd}",transform=a.transAxes,fontsize=6.5,color=INK,
           bbox=dict(facecolor="#fcfcfb",edgecolor="none",alpha=0.85,pad=1.5))
    a.set_xticks([-np.pi,0,np.pi]); a.set_xticklabels([r"$-\pi$","0",r"$\pi$"]); a.set_yticks([-np.pi,0,np.pi]); a.set_yticklabels([r"$-\pi$","0",r"$\pi$"])
fig.tight_layout(); fig.savefig("fig_gram.pdf"); plt.close(fig)
rs=np.random.default_rng(3).uniform(-np.pi,np.pi,(200000,4)); ev=np.array([spec(k)[[0,-1]] for k in rs[:20000]])
print("BZ sample: min lambda_min=%.3f  max lambda_max=%.2f  at pi^4: %s"%(ev[:,0].min(),ev[:,1].max(),spec([np.pi]*4)[[0,-1]]))
# ---------------- Fig 6: the two frustums -------------------------------------
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
fig=plt.figure(figsize=(6.4,2.8))
a=fig.add_subplot(1,2,1,projection="3d"); Lb,k=3,4; seg=Lb**k
for j in range(k+1):
    r=(Lb**k-Lb**j)/(Lb-1); xs=[-r,seg+r,seg+r,-r,-r]; ys=[-r,-r,r,r,-r]
    face=[list(zip(xs[:4],ys[:4],[j]*4))]
    pc=Poly3DCollection(face,facecolor=(C2 if j==k else C1),alpha=(0.55 if j==k else 0.10),edgecolor=(C2 if j==k else C1),linewidth=0.8)
    a.add_collection3d(pc)
rk=lambda j:(Lb**k-Lb**j)/(Lb-1)
for sx,sy in [(-1,-1),(1,-1),(1,1),(-1,1)]:
    pts=[((seg+rk(j)) if sx>0 else -rk(j), sy*rk(j), j) for j in range(k+1)]
    a.plot(*zip(*pts),color=C1,lw=0.8)
a.plot([0,seg],[0,0],[k,k],color=INK,lw=2)
a.set_xlabel(r"along $\hat\mu$ (units of $a$)",labelpad=-2,fontsize=7.5); a.set_ylabel("transverse",labelpad=-4,fontsize=7.5); a.set_zlabel(r"depth $j$",labelpad=-6,fontsize=7.5)
a.set_zticks(range(k+1)); a.tick_params(labelsize=6,pad=-1); a.view_init(elev=18,azim=-62)
a.set_title(r"(a) dependency frustum, $L=3$, $k=4$",loc="left",fontsize=8.5)
for ax_ in (a.xaxis,a.yaxis,a.zaxis): ax_.pane.set_facecolor((1,1,1,0)); ax_.pane.set_edgecolor("#e4e3df")
a=fig.add_subplot(1,2,2); A,m=2.0,1.0; d=np.linspace(0,30,300); t=np.linspace(0,12,300); Dd,T=np.meshgrid(d,t)
Z=np.minimum(0,np.log10(2)+(T*(A-1)-m*Dd)/np.log(10))
im=a.contourf(Dd,T,Z,levels=np.arange(-12,0.5,1),cmap="Blues_r"); cb=fig.colorbar(im,ax=a,fraction=0.046,pad=0.03)
cb.set_label(r"$\log_{10}$ influence bound",fontsize=7.5); cb.ax.tick_params(labelsize=7); cb.outline.set_linewidth(0.4)
a.plot(d,m*d/(2*A),color=C2,lw=1.6,ls="--"); a.text(17,2.6,r"cut $t=md/(2A_m)$",color=INK,fontsize=7.5)
a.plot(d,m*d/(A-1),color=INK,lw=0.9); a.text(1.0,10.6,r"cone $d=\frac{A_m-1}{m}\,t$",fontsize=7.5)
a.set_ylim(0,12); a.set_xlabel(r"distance $d(b,B)$"); a.set_ylabel(r"time $t$"); a.set_title(r"(b) propagation cone, $A_m=2$, $m=1$",loc="left")
fig.tight_layout(); fig.savefig("fig_frustums.pdf"); plt.close(fig)
print("done")

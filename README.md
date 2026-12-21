# yang-mills-vortex

**Spectral Isolation, Area-Law Decay, and the Continuum Limit of a Class of Compact Non-Abelian Lattice Field Theories in Four Dimensions**
Karl Whitford-Pollard · Independent Researcher, San Francisco, CA

Working version v35 · release r10 (2026-12-21) · 644 pages · [PDF](release/yang-mills-v35-r10.pdf) · [single-file LaTeX](release/yang-mills-v35-r10-flat.tex) · [notebook](notebooks/explore_v35.ipynb)

> [!IMPORTANT]
> **This manuscript does not claim a proof of the Yang–Mills mass gap or of confinement.** It proves a set of exact identities, fixed-spacing and strong-coupling bounds, and no-go theorems, and reduces both problems to named open hypotheses. Every statement in the paper is labelled PROVED, CONDITIONAL, or OPEN.

---

## The architecture at a glance

The paper keeps two outputs apart. The mass gap is a contraction problem for the renormalized block interaction; confinement is a statement about the twisted partition function of the full theory. Section 16 proves that the second cannot be reached from block-level data alone.

```mermaid
flowchart LR
  subgraph GAP["Mass gap: CONDITIONAL"]
    direction TB
    A["(UV) + (R3) + (D⋄) + (G)"] --> B["block decay rate<br/>m_D = min{γ, γδ/(4A*)}"]
    B --> C["gap ≥ m_D / ℓ⋄<br/>on block observables"]
  end
  subgraph CONF["Confinement"]
    direction TB
    D["uniform (*)<br/>OPEN"] --> E["c* > 0"] --> F["vortex density<br/>ρ₂ᵈᵉⁿˢ > 0"]
    G["flux tension ρ₂ᵀ ≥ ρ* > 0<br/>hypothesis (𝔗): OPEN"] --> H["string tension<br/>σ ≥ ρ₂ᵀ"]
    F -.->|"✗ no U-determined bridge<br/>(Cor. 16.2)"| G
  end
  C --> I["full gap ≥ min{m_D/ℓ⋄, ρ₂ᵀ L₃}<br/>needs (N) as well"]
  G --> I
```

| Result | Where | Status |
|---|---|---|
| Exact blocking-tower identities for the twist cost | Thm 5.1, §15.5 | PROVED |
| Transport and three-term decomposition of the twist cost | Lemmas 15.4–15.5, Prop. 15.7 | PROVED |
| Block twist cost (*) at fixed spacing | Prop. 16.4 | PROVED |
| Block twist cost (*) uniformly in the spacing | Hyp. H, Rem. 16.5 | OPEN |
| Local data cannot fix the flux sector (the "shadow" theorem) | Thms 3.87, 3.92 | PROVED |
| No inequality ρ₂ᵀ ≥ c·ρ₂ᵈᵉⁿˢ on the class | Cor. 16.2 | PROVED |
| Log-Sobolev inequality for the Langevin (Parisi–Wu) semigroup, β < N²/48 | Thm 16.15 | PROVED |
| Same at weak coupling, from a block curvature hypothesis (BE⋄) | Thm 16.20 | CONDITIONAL |
| Margin ⇒ gap on block observables | Cor. 6.156 | CONDITIONAL |
| Uniform flux tension (𝔗) | Hyp. (𝔗) | OPEN |

---

## Numerics

All four figures are produced by the notebook from data and code in this repository.

### The twist cost hides in a cancellation

![Mean twist action along the tilt, five SU(2) ensembles](docs/img/tilt_integrand.png)

The twist free energy is $F=\int_0^1\langle Y\rangle_\lambda\,d\lambda$. The mean twist action reaches ±465 on the largest lattice, yet its integral is $-0.02\pm0.16$. A single mean-action value therefore says almost nothing about the twist cost; the notebook recomputes every tabulated $F$ from these ten Gauss–Legendre nodes and matches the paper to three decimals.

### The twist is forgotten in larger boxes

![Twist free energy versus box size at two lattice spacings](docs/img/twist_free_energy.png)

$z=e^{-F}\to1$ is the regime of hypothesis (𝔗). These are five points at two spacings: evidence, not uniformity in the spacing, which is the open problem.

### Where the curvature argument stops

![Bakry–Émery margin versus bare coupling for SU(2), SU(3), SU(4)](docs/img/curvature_margin.png)

$\mathrm{Ric}=\tfrac N2 g$ on $SU(N)$ and $\mathrm{Hess}\,S_W\ge-\tfrac{8(d-1)\beta}{N}g$ give a log-Sobolev constant $\kappa(\beta)$ that is positive only at strong coupling. The weak-coupling version needs the same inequality for the *renormalized* block interaction, hypothesis (BE⋄).

### A numerical check of a proved lemma

![Histogram of the plaquette Hessian ratio](docs/img/hessian_check.png)

The plaquette Hessian bound $|\varphi_p''|\le4\sum_{e\in p}|X_e|^2$ (Lemma 12.28), tested on random plaquettes with random centre twists. The bound is sharp for even $N$.

---

## Run it yourself

```bash
pip install -r notebooks/requirements.txt
jupyter notebook notebooks/explore_v35.ipynb
```

Or view it rendered: [nbviewer](https://nbviewer.org/github/zetareticula/yang-mills-vortex/blob/main/notebooks/explore_v35.ipynb).

Build the manuscript from `manuscript/` with three passes of `pdflatex main.tex`; the bibliography is inline.

## Repository layout

| Path | Contents |
|---|---|
| `manuscript/` | LaTeX source: `main.tex`, the `n_*.tex` and `w_s*.tex` section files, figures |
| `manuscript/numerics/` | Numerical scripts, data and run logs behind the paper's tables |
| `manuscript/anc/` | Ancillary computations |
| `manuscript/cert/` | Certification script for the heat-kernel constants |
| `notebooks/explore_v35.ipynb` | Executed notebook that produces the figures above |
| `docs/img/` | The figures |
| `release/` | Compiled PDF, single-file LaTeX, checksums |

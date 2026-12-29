# yang-mills-vortex

**Spectral Isolation and Area-Law Decay for a Class of Compact Non-Abelian Lattice Field Theories in Four Dimensions**
Karl Whitford-Pollard · Independent Researcher, San Francisco, CA

Working version v35 · release r32 (2026-12-29) · 885 pages · [PDF](release/yang-mills-v35-r32.pdf) · [single-file LaTeX](release/yang-mills-v35-r32-flat.tex) · [notebook](notebooks/explore_v35.ipynb)

## The statement

Full text with proofs and conditions: Section 20.48. Z is the partition function of the four-dimensional SU(N) Wilson lattice theory on a periodic box.

**The restricted regime.** R_N is the set of couplings β for which one box size L satisfies

> 2 log Z(L × (2L)³) − log Z((2L)⁴) ≤ 1/45.

It contains an interval [0, β_N) for every N ≥ 2, and [0, 0.428] for SU(2).

1. **Mass gap in the regime (Theorem 20.294, proved).** For every β in R_N the transfer matrix has a gap, with an explicit lower bound that does not depend on the volume.
2. **Confinement in the regime (Theorem 20.295, proved).** The same box gives an area law for Wilson loops, with an explicit string tension: 0 ≤ ⟨W⟩ ≤ exp(−σ·RT) for loops of every size, without a perimeter factor (Theorem 20.307).
3. **For all couplings (Theorem 20.296, proved).** With x_L the weight of the excited states in the box, ∂_β log x_L = ((1 + x_L)/x_L) · 48 L⁴ (P_L − P_∞), an identity between the response of the spectrum and two mean plaquettes. An identity is not a gap: it also holds for U(1).
4. **With conditions (Theorem 20.297, implication proved, conditions open).** If (BD) x_L is bounded in one small physical box, and (LF) ∂_β log x_L ≥ κ > 0 until x_L ≤ 1/90, uniformly for large β, then the gap and the string tension are bounded below in physical units, uniformly in the lattice spacing.

5. **A second route, with one number (Theorems 20.301 and 20.302, implications proved).** Suppose the weight x of the excited states in a box of physical size ℓ has a limit X(ℓ) as the lattice spacing goes to zero. If X(ℓ₂) < 1/90 at one size ℓ₂, the gap and the area law hold uniformly in the lattice spacing. Given the limit, this is also necessary. The limit and the inequality are open. This route does not need (LF). An upper limit is enough; the existence of X is not needed (Proposition 20.309).
6. **The same problem as one number per scale (Theorem 20.315, equivalence proved).** Suppose a box of finite size exists at every coupling. Then its size follows the asymptotically free length if and only if the coupling grows by 4N·b₀·log 2 at each doubling of the box, with a total deficit that stays bounded. The bound is open.

**Theorems to follow (open, not claimed):** X(ℓ₂) < 1/90 at one size, for the upper limit; or (BD); (LF) in small boxes; (LF) in intermediate boxes, which is the hard step; convergence to a nontrivial continuum theory.

**What this is not.** It is not a proof of the mass gap or of confinement in the continuum. The continuum limit is β → ∞, and it is not known that the regime contains large β. The explicit range is strong coupling, where both properties were known before by other methods. These sections were checked only by the AI system that drafted them. **Independent checking is invited**, above all of Theorems 20.230, 20.274 and 20.287.

## Abstract

We present a self-contained synthesis of a program on the mass gap and confinement for a compact non-abelian lattice field theory with center $\mathbb{Z}_N$ in four dimensions. We prove, at strong coupling and uniformly in the volume: (i) positivity of the electric-flux tension $\rho_2^T$, with twisted-to-untwisted partition-function ratios tending to one on large tori; (ii) the mass gap, that is, isolation of the vacuum; and (iii) confinement, as an area law for Wilson loops, with string tension $\sigma\ge4.7$ in lattice units for $\beta\le3\times10^{-5}$. We also prove (iv) existence of subsequential reflection-positive continuum limits of flowed Wilson loops. The machinery combines cluster expansions, reflection positivity, an exact renormalization-group blocking map that preserves the twist ratio, transfer-matrix and partition-function bounds on finite tori, and logarithmic Sobolev inequalities on the single-site fiber $\mathbb{CP}^{N-1}$. A second-derivative (susceptibility) route on the Hilbertian link space and an exact volume-term cancellation via the height of the twist ideal are included. The mass gap and confinement in the continuum limit are the goal of the program and are not proved here.

## The mass gap: what is proved

- **Yes, at strong coupling.** The lattice theory has a mass gap, uniformly in the volume (Theorem 0.5).
- **Yes, in every finite box.** The gap is positive at every coupling, with an explicit lower bound that vanishes as the box grows (Section 20.24).
- **Yes, given one estimate.** If the blocked theory satisfies a uniform Dobrushin condition at one bounded physical scale, the full lattice Hamiltonian has a gap uniform in the volume and the lattice spacing (Theorem 20.195). This implication is proved.
- **Yes, given one inequality in a finite box.** If 2 log Z(L × (2L)³) − log Z((2L)⁴) ≤ 1/45 for one box size L, the infinite-volume lattice theory has a mass gap on all large spatial tori, of any shape (Theorem 20.230), and an area law for Wilson loops (Theorem 20.274). A reduction of the gap to one cube of fixed physical size was stated earlier, with a different condition, by Bhattacharjee, Bhattacharya, Lockwood and Romanov ([hexagon:2610.00341](https://hexagonmath.org/2610.00341v3)). These implications are proved.
- **For SU(2) and β ≤ 0.428** this inequality is proved on the smallest box (Theorem 20.241). This is strong coupling.
- **Still to be shown.** That for SU(N) such a box exists at *every* β, and that its size follows the asymptotically free length. Without this, neither the gap nor confinement is proved toward the continuum limit. The continuum axioms and a nontrivial limit are separate open questions.

## New in r32

- **Section 20.51. The area law through both limits.** The one-box inequality gives an area law without a perimeter factor, for every representation of nonzero N-ality. If the box keeps a bounded physical size, the static force is bounded below uniformly in the lattice spacing and the volume. This is an implication; its hypothesis is open.
- **Section 20.52. The comparison estimate.** An exact identity for the change of the box quantity between two actions. A one-sided estimate is too weak by a factor of about 100 in an example. A simulation for SU(2) finds that the smallest box passes the test up to β = 1.27(2). This is numerical evidence and strong coupling. Rigorously it is known for β ≤ 0.428.
- **Section 20.53. Which parts of the increment programme can be closed.** Finite-size sensitivity and winding terms are bounded in the Dobrushin region of the blocked action. Entry into that region at bounded physical size, summable increments after tuning, and the budget (R2′) are open for SU(N). A passed base certificate and summable increments alone are not enough (counterexample in an abstract family).
- **Records.** The index lists the open conditions of Section 20 by name. The register has two new entries on arguments that were proposed and are not established.
- **Scripts.** Added: `cert.py`, which Section 19 names and which was missing; `anc/transfer/comparison`; and six further tests from Sections 20.37 to 20.46.
- **Status.** Unchanged for the continuum: the mass gap and confinement remain open for SU(N) toward the continuum limit.

Sections 20.51 to 20.53 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r31

- **Correction.** Release r30 reported that the simulated rate in (LF) is nearly the same at two lattice spacings (L = 3 and 4) at equal x. New runs at L = 6 do not follow that curve in small boxes: at x ≈ 54 the rates are 18.9, 18.5 and 5.5. The earlier agreement is no evidence that the rate is independent of the spacing there. A discretization error is a possible reason, which is not established. In the smallest boxes the signal at L = 6 is only 1 to 3 standard errors from zero, so (LF) is neither confirmed nor excluded.
- **Section 20.49. Is (LF) true?** At a fixed number of sites the rate goes to zero at weak coupling, as constant gauge fields predict. This does not contradict (LF), which is a statement at fixed physical size. A rate that decays like 1/β would not be enough for the argument. The new principal route needs one inequality at one size, Theorem 20.301.
- **Section 20.50. The half-scale certificate.** x ≤ 1/90 at one physical size, uniformly in the spacing, gives the gap in all volumes and the area law. Free photons never satisfy it.
- **Status.** Unchanged for the continuum: the mass gap and confinement remain open for SU(N) toward the continuum limit.

Sections 20.49 and 20.50 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r30

- **Section 20.48.** The statement above.
- **Section 20.44. The physical size of the box.** A gap in a finite box together with a bound on its excited states bounds the size of the box. The two together are equivalent to a box of bounded physical size. A gap alone is not enough.
- **Section 20.45. Annealing and projectors.** A twist free energy that grows with the area is not a sign of confinement; it has to go to zero. The mismatch of projectors in the fundamental representation does not see the centre.
- **Section 20.46. The flow criterion.** (BD) and (LF) imply a box of bounded physical size. Asymptotic freedom and the doubling recursion alone do not imply it; a counterexample is given.
- **Section 20.47. The response identity**, and a first SU(2) simulation on small, coarse lattices (L = 2, 3, 4). The rate in (LF) is positive wherever the signal was resolved. (The statement here about two spacings is corrected in r31.) This is numerical evidence and not a proof. Programs and raw data: `manuscript/anc/transfer/response`.
- **Credit.** Two more earlier works are cited: Bhattacharjee et al., Preprints.org 202611.1282, who derive a gap for SU(2) from a bound on the pressure of one box of fixed physical size and leave that bound as a hypothesis; and Ursachi, Research Square rs-11440706, for the two-dimensional O(3) model. Only abstracts and summaries of these two were read. No priority is claimed for the one-box criterion.
- **Status.** Unchanged for the continuum: the mass gap and confinement remain open for SU(N) toward the continuum limit.

Sections 20.44 to 20.48 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r29

- **Section 20.43. One box gives the area law.** The inequality in one periodic box that gives the mass gap also gives an area law, for every SU(N). Earlier results of this type are due to Tomboulis and Yaffe, Kanazawa, and Chatterjee, with other hypotheses; they are cited. No priority is claimed.
- **Section 20.37. All volumes.** The threshold is now 1/45 instead of 1/200, and the gap holds on large spatial tori of every shape.
- **Sections 20.36 and 20.38. SU(2) for β ≤ 0.428**, instead of 0.27. The certificates can be checked with exact fractions and no numerical library: `manuscript/anc/transfer/one-box-certificates`. Theorem 20.221 (β ≤ 0.27) is unchanged and has its own proof.
- **Section 20.39. The open list, reduced.** For the lattice gap and the area law, uniformly in units of an intrinsic length, one statement is enough (N prime): for every β some finite box satisfies the inequality. It is open.
- **Sections 20.40 to 20.42. What does not work.** A uniform bound on the cost of a central insertion is false. The exact place where U(1) and SU(N) differ in the classical cost of a twist. A second-moment bound on slab ratios is false.
- **Corrections.** (1) The hypothesis (WL_ℓ), used for the upper bounds in the scaling relations, is false on asymptotically free trajectories, because bare Wilson loops of fixed physical size tend to zero (Theorem 20.252). The implications that used it were correct but empty there. A repaired form is given. (2) A coefficient in an identity in the proof of Theorem 20.207 was wrong in r26 to r28. The theorem is not affected.
- **Status.** Unchanged for the continuum: the mass gap and confinement remain open for SU(N) toward the continuum limit.

Sections 20.36 to 20.43 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r28

- **Credit.** "One Cube Estimate Implies the Yang–Mills Mass Gap" (hexagon:2610.00341, October 2026) stated a one-cube criterion before Sections 20.28 and 20.30. It is now cited. Earlier releases did not mention it.
- **Section 20.35.** For SU(2) and 0 ≤ β ≤ 0.27 the inequality of Section 20.30 is proved on the smallest box, so the lattice theory has a mass gap with explicit constants. The constants use interval arithmetic. This is strong coupling, not the continuum. The paper cited above claims a larger range, by another method.
- **Section 20.34.** The gauge-orbit directions add curvature for gauge-invariant functions. The curvature method then gives a gap for β < 5N²/192 instead of N²/48.
- **Status.** Unchanged for the continuum: the mass gap remains open for SU(N) toward the continuum limit.

Sections 20.34 and 20.35 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r27

- **Abstract.** Rewritten around the original four points. It contains only results that are proved, and one sentence on what is not.
- **Section 20.32.** The same inequality in one box gives (P1′), that is uniform clustering on all periodic lattices and for all pairs of sources. A one-loop calculation at a fixed number of blocking layers gives the opposite of what the inequality needs.
- **Section 20.33.** Three checks: at strong coupling the vacuum part of the finite-size effect is three times the thermal part; the nearest complex zeros for SU(2) on 2⁴ and 3⁴, with credit to earlier work on complex zeros and confinement; the shape of a lattice frustum alone gives no exponential decay.

Sections 20.32 and 20.33 were checked only by the AI system that drafted them. No independent expert has verified them.

### Progress, December 26 to 28

- The mass gap was reduced to one inequality in one finite box (20.28), with the threshold raised from 10⁻⁵ to 1/200 (20.30). The idea of a reduction to one cube is not new; see the credit above.
- The same inequality gives (P1′) (20.32).
- Numerically, SU(2) satisfies the inequality on small boxes up to β = 0.9. This is strong coupling.
- Still open: the inequality in a box of fixed physical size as the lattice spacing goes to zero. This is the continuum mass gap problem in finite-volume form.

## New in r26

- **Status.** Unchanged for the continuum: the mass gap remains open for SU(N) toward the continuum limit.
- **Section 20.30.** A sharper finite-box theorem. The condition of Section 20.28 is replaced by a weaker one, with the threshold 1/200 instead of 10⁻⁵. Numerically, SU(2) satisfies it on 2×4³ and 4⁴ up to β = 0.9, which is strong coupling. This is not a proof.
- **Section 20.31.** The two threshold couplings of a box; the finite-volume vacuum energy is controlled by the same quantity; a condition on complex zeros that implies the estimate in one physical box (the implication is proved, the condition is open); a detailed proof of clustering in every limit state.
- **Corrections to r25.** In the simulation of Section 20.29 the condition of Section 20.28 fails, by a factor of about 3200; r25 said only that it was not reached. The distance in Theorem 20.202 (iii) is now defined: it is the largest gap between the supports along a coordinate axis.

Sections 20.30 and 20.31 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r25

- **Status.** Unchanged for the continuum: the mass gap remains open for SU(N) toward the continuum limit.
- **Section 20.28.** A finite-box theorem. The box-doubling inequality of Section 20.25 is no longer needed: one inequality between the partition functions of two finite tori implies a mass gap in infinite volume. The inequality is proved at strong coupling and open along the continuum trajectory. Positivity alone cannot prove it, and neither can a box of fixed lattice size. The proof of Theorem 20.195 was recomputed.
- **Section 20.29.** Numerical. A Monte Carlo test of one box in SU(2). On 4⁴ at β = 1.9 the entropy is 0.0040(4), below the threshold 1/150 of Section 20.25. This is a coarse lattice, and it does not reach the condition of Section 20.28.

Sections 20.28 and 20.29 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r24

- **Section 20.27.** The influence of one block link on another is bounded by a centre-charged and a neutral part, for the exact blocked measures. Smallness of the charged part alone is not enough. A coercivity bound on all response directions, uniform in the volume, is false. Whether the bound is small enough for SU(N) at a bounded physical scale is open.

Section 20.27 was checked only by the AI system that drafted it. No independent expert has verified it.

## New in r23

- **Status.** Unchanged: the mass gap, the area law at weak coupling in four dimensions and the continuum limit remain open.
- **Section 20.25.** A lower bound on the mass gap from the partition functions of two tori, at every coupling. If a finite-size difference of free energies decays with the box, the gap is uniform in the volume and the lattice spacing. The condition is proved at strong coupling and open at weak coupling.
- **Section 20.26.** If the blocked theory satisfies a uniform Dobrushin condition at one bounded physical scale, the full transfer matrix has a gap uniform in the lattice spacing. The implication is proved. The condition is open, and it fails at blocking depths up to a multiple of log β.
- **Check scripts.** `manuscript/anc/checks/` contains the twelve check scripts named in the text. The originals were lost; these are replacements written from the statements in the text. All of them pass.

Sections 20.25 and 20.26 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r22

- **Status.** Unchanged: the area law at weak coupling in four dimensions, the mass gap and the continuum limit remain open.
- **Section 20.22.** Measure-weighted norms. A bound in L^p with one fixed p does not give an area law (counterexample). It does together with a product bound for exceptional blocks. The hypotheses are open for SU(N) at weak coupling.
- **Section 20.23.** If the centre-vortex free energy vanishes exponentially with the area of the box, Wilson loops have an area law, for every N and every coupling. The implication is proved by reflection positivity; results of this type are due to Tomboulis–Yaffe and Kanazawa. The condition is proved at strong coupling, and at every coupling if the transverse size is fixed in lattice units. It is open for SU(N) at weak coupling in four dimensions.
- **Section 20.24.** The commutator term of one blocking step, the gluon gap in a twisted box, and a lower bound on the mass gap in a finite box that vanishes as the box grows.

Sections 20.22–20.24 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r21

- **Status.** Unchanged: the mass gap, the area law at weak coupling and the continuum limit remain open.
- **Correction.** r20 stated the selection lemma of Section 20.21 for all closed currents. Its proof covers boundaries only. The statement is corrected (Proposition 20.163). The contraction theorem is not affected.
- **Section 20.21.** Rewritten with full definitions. The first-order contraction factor improves to 19·exp(−4κ−2λ), for every Z_N and every neutral part. The quadratic second-order bound is false for general neutral parts (counterexample) and proved under explicit extra conditions. Entry into the contracting regime at weak coupling is open.

Section 20.21 was checked only by the AI system that drafted it. No independent expert has verified it.

## New in r20

- **Status.** Unchanged for the continuum: the mass gap and the area law remain open in the continuum limit and at weak coupling. So do (O2), (P1′) on the trajectory and the crossover.
- **Section 20.17.** A proof of the infrared bound that Section 20.16 cited, and a result on averaged slabs.
- **Section 20.18.** (P1′) and (P2) together are equivalent to uniform clustering plus a charged area bound; an exit criterion with one first-moment condition; a lower bound on the depth of any exit.
- **Section 20.19.** Area laws with no open hypothesis, on the lattice and at bounded coupling: β < 1/√3 for SU(2) and β < N²/24 for the Wilson action, and arbitrary centre-neutral interactions at small fundamental coupling. The ranges for the Wilson action were known before; the text gives the credits.
- **Section 20.20.** A conditional theorem: a centre-sensitive estimate on the blocked action implies an area law for fine Wilson loops. The implication is proved. The estimate is open at weak coupling.
- **Section 20.21.** To first order in the centre part, one blocking step contracts the centre norm for every neutral part. The criterion fails at depths up to a multiple of log β.

Sections 20.17–20.21 were checked only by the AI system that drafted them. No independent expert has verified them. Programs are in `manuscript/anc/transfer/`; they are tests, not proofs.

## New in r19

- **Status.** Unchanged for the continuum: the mass gap and the area law are proved at strong coupling, in lattice units, and both remain open in the continuum limit. So do (O2), (P1′) on the trajectory and the crossover.
- **Section 20.13.** The Dobrushin condition with exponential tails does not give an area law (counterexamples). It does for interactions of finite extent in one direction; for the Wilson action this covers β < 0.168. (P2) is proved for free-boundary activities whose terms satisfy the locality condition (Z). The slab hypothesis (L-exp′) is false as a general statement and open for the block interactions.
- **Section 20.14.** Thick slabs of the Wilson action: decay in one slab gives the area law. At fixed thickness this decay fails for large β (cited input).
- **Section 20.15.** Comparison with independent percolation of the interaction terms: a sufficient condition for the area law, open for the blocked action, and a necessary test. In SU(2) simulations the test excludes the condition after one blocking step at β = 2.3–2.6 and after two at β = 2.5 and 2.6.
- **Section 20.16.** Stability of the source functions, and why it does not transfer charged decay.

Sections 20.13–20.16 were checked only by the AI system that drafted them. No independent expert has verified them. Programs are in `manuscript/anc/centre/`; they are tests, not proofs.

## New in r18

- **Status.** The mass gap and the area law are proved at strong coupling, in lattice units. In the continuum limit both remain open. So do (P1′), (TD-SD_c) and the crossover from weak to strong coupling.
- **Title and abstract.** Shorter title, rewritten abstract. The separate summary of conditional results is removed.
- **Section 19.12.** The one-loop coefficient of the 19-path blocking step, for the first step.
- **Sections 20.6–20.9.** Two boxes as a cursor for the twist ratio; from a finite supremum to a margin; Roadmap obligations (O3), (O4) and (O6); the crossover inputs reduced to one.
- **Sections 20.10–20.12.** A centre criterion for the area law of the blocked field, its surface form, and bounds for several loops on a torus. These are implications: the smallness they assume is open for the blocked Wilson action along the continuum trajectory. Counterexamples show what small fugacity and locality alone do not give.

The sections new in r18 were checked only by the AI system that drafted them. No independent expert has verified them. Programs are in `manuscript/anc/oneloop/`, `anc/cursor/`, `anc/centre/` and `anc/surface/`; they are tests, not proofs.

## New in r17

- **Title and abstract.** They now separate what is proved from what is conditional or cited. The mass gap and the area law are proved at strong coupling, in lattice units. In the continuum limit both remain open.
- **Section 19: the 19-path blocking step at weak coupling.** A volume-uniform Poincaré inequality on small-field fibres, a decoupling of the fibre over bonds, and relative coercivity of the small-field effective action, for one step from the Wilson action at very large β. Also a theorem that a gauge-invariant quasi-local action has no volume-uniform margin in its coarse Hessian.
- **Section 20: trajectories, persistence of the gap, and localization.** A ladder that separates finite-volume, volume-uniform and physical-scale statements of the gap.
- **Correction.** The Gaussian Schur complement dominates 0.74 times the coarse Wilson form, not 1.26 times.

The proofs in Sections 19 and 20 were checked by the author. No independent expert has verified them. Three lemmas are computer-assisted, with programs in `manuscript/anc/weak_coupling/`.

---

## Figures

All figures are generated by [`notebooks/explore_v35.ipynb`](notebooks/explore_v35.ipynb) from the data and code in `manuscript/`.

![Mean twist action along the tilt, five SU(2) ensembles](docs/img/tilt_integrand.png)

Mean twist action $\langle Y\rangle_\lambda$ at the ten tilt nodes of `manuscript/tab_v34_D.tex`; its integral over $\lambda$ is the twist free energy $F$.

![Twist free energy versus box size at two lattice spacings](docs/img/twist_free_energy.png)

Twist free energy $F=-\log z$ for SU(2) at $\beta=2.3$ and $\beta=2.5$, from `manuscript/tab_v34_twist.tex`.

![Curvature margin versus bare coupling for SU(2), SU(3), SU(4)](docs/img/curvature_margin.png)

Curvature margin $\kappa(\beta)=\tfrac N2-\tfrac{8(d-1)\beta}{N}$ of the Wilson measure for $d=4$.

![Histogram of the plaquette Hessian ratio](docs/img/hessian_check.png)

Numerical check of the plaquette Hessian bound $|\varphi_p''|\le4\sum_{e\in p}|X_e|^2$ on random plaquettes.

---

## Run it yourself

```bash
pip install -r notebooks/requirements.txt
jupyter notebook notebooks/explore_v35.ipynb
```

Build the manuscript from `manuscript/` with three passes of `pdflatex main.tex`; the bibliography is inline.

## Repository layout

| Path | Contents |
|---|---|
| `manuscript/` | LaTeX source: `main.tex`, the `n_*.tex` and `w_s*.tex` section files, figures |
| `manuscript/numerics/` | Numerical scripts, data and run logs |
| `manuscript/anc/` | Ancillary computations; `anc/weak_coupling/` holds the certificates for Sections 19 and 20; `oneloop/`, `cursor/`, `centre/`, `surface/` go with §§19.12, 20.6, 20.10–20.16 |
| `manuscript/cert/` | Certification script |
| `notebooks/explore_v35.ipynb` | Executed notebook that produces the figures |
| `docs/img/` | The figures |
| `release/` | Compiled PDF, single-file LaTeX, checksums |

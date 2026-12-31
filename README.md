# yang-mills-vortex

**Spectral Isolation and Area-Law Decay for a Class of Compact Non-Abelian Gauge Theories in Four Dimensions**
Karl Whitford-Pollard · Independent Researcher, San Francisco, CA

Working version v35 · release r37 (2026-12-31) · 919 pages · [PDF](release/yang-mills-v35-r37.pdf) · [single-file LaTeX](release/yang-mills-v35-r37-flat.tex) · [notebook](notebooks/explore_v35.ipynb)

## The four statements

For every N ≥ 2, in units of a finite box that the theory defines, along lattice theories whose spacing tends to zero (Theorem 20.325):

1. **Twist ratios.** Twisted-to-untwisted partition functions stay above 0.977 at the scale of the box.
2. **Isolation of the vacuum.** A mass gap of at least 0.045, uniformly in the volume.
3. **Area law** for Wilson loops of every size, without a perimeter factor.
4. **Existence** of reflection-positive limits along subsequences.

This work was done outside academia. Each theorem is stated so that anyone can check, use or refute it. Corrections are welcome as issues in this repository.

## The unconditional theorems

Z is the partition function of the four-dimensional SU(N) Wilson lattice theory on a periodic box. These theorems use no hypothesis beyond the ranges written in them.

**One finite box decides the gap and the area law.** Let R_N be the set of couplings β for which one box size L satisfies

> 2 log Z(L × (2L)³) − log Z((2L)⁴) ≤ 1/45.

- **Mass gap (Theorem 20.230).** For every β in R_N the transfer matrix has a gap, with an explicit lower bound that does not depend on the volume.
- **Confinement (Theorem 20.307).** For every β in R_N, 0 ≤ ⟨W⟩ ≤ exp(−σ·RT) for Wilson loops of every size and every nonzero N-ality, with an explicit σ > 0.
- **Range (Proposition 20.293, Theorem 20.241).** R_N is open and contains an interval [0, β_N) for every N ≥ 2. For SU(2) it contains [0, 0.428].

**At every coupling.**

- The twist ratio is exactly invariant under renormalization-group blocking (Theorem 5.1).
- The gap is positive in every finite box, with an explicit bound (Proposition 20.188).
- The response of the excited spectrum to the coupling is a difference of two mean plaquettes (Theorem 20.290).
- Flowed Wilson loops have subsequential reflection-positive continuum limits (Proposition 15.44).
- A twist forces a scale-invariant cost on every CP^(N−1)-valued field of class W^{1,4} (Theorem 20.340).

**A scaling limit with a gap and confinement (Theorems 20.316, 20.319 and 20.321).** Measure lengths by the size of the good box, and let β approach β_c, the first coupling (possibly infinite) at which no box is good. For every N ≥ 2 the lattice spacing then tends to zero while the gap stays at least 0.045 and Wilson loops keep a uniform area law, with no hypothesis. In finite volume every limit has a Hilbert space larger than the vacuum. The same holds along a renormalized trajectory: for each box size L = 2^k take the largest coupling β_k that satisfies the inequality; there the left side is exactly 1/45, and this number is invariant under exact blocking (Theorem 20.321). Whether β_k → ∞ is open. The value of β_c, a state of finite energy, and the relation to the asymptotically free length are open.

**At strong coupling, with explicit constants.** A mass gap for β < 5N²/192 (Corollary 20.219) and string tension at least 4.7 for β ≤ 3×10⁻⁵ (Theorem 14.24).

## Toward the continuum

The continuum limit is β → ∞. If a box of bounded physical size satisfies the inequality there, the gap and the string tension are bounded below uniformly in the lattice spacing (Theorems 20.297, 20.302 and 20.308). Theorem 20.315 turns this into one number per scale: how much the coupling grows when the box doubles. Whether SU(N) satisfies it is the central open problem. Section 20.55 reduces the fourteen named conditions of the paper to five problems. The full list is in Appendix A.1.

**Readers are invited to check and to continue**, above all with Theorems 20.230, 20.274 and 20.287. Sections 19.12 and 20.6 to 20.104 were drafted by an AI system, which also checked them; the author has read every section. A reduction of the gap to one cube was stated earlier, with a different condition, by Bhattacharjee, Bhattacharya, Lockwood and Romanov ([hexagon:2610.00341](https://hexagonmath.org/2610.00341v3)).

## Abstract

We present a self-contained synthesis of a program establishing, for a compact non-abelian theory with center $\mathbb{Z}_N$ in four dimensions, in gauge-free form: (i) positivity of the center-vortex density $\rho_2$, equivalently a uniform lower bound on twisted-to-untwisted partition-function ratios at the physical scale; (ii) isolation of the vacuum in the reconstructed continuum theory on $\mathbb{R}^4$, with isolation parameter $m_A^2\sim\rho_2$; (iii) confinement, that is, the area-law regime for closed-product observables, with string tension $\sigma\sim\rho_2(1-\cos2\pi/N)$ and $m_A\sim\sqrt\sigma$; and (iv) existence of the continuum measure via uniform functional inequalities. The argument passes from renormalization-group control through a finite nonperturbative crossover, in which the twist free-energy density is transported by compactness rather than by scalar iteration, and is completed by logarithmic Sobolev and transport inequalities on the single-site fiber $\mathbb{CP}^{N-1}$. A second-derivative (susceptibility) route on the Hilbertian link space and an exact volume-term cancellation via the height of the twist ideal are included. Confinement is proved for every $N\ge2$ along a sequence of couplings whose spacing tends to zero in units of a finite box defined by the theory, with a string tension bounded below uniformly in these units. Let a four-dimensional Yang-Mills theory satisfy the Osterwalder-Schrader axioms, by whatever construction. It has a mass gap at least $m_*$ as soon as its connected time correlators decay at rate $m_*$ on a set of observables whose vectors are total in $\Omega^\perp$. *(This is the abstract of the first version, October 21, 2026, in gauge-free form, with the word confinement in item (iii) and three sentences added at the end. The box below it in the paper states what is proved for each item, in units of a finite box, and which steps are open.)*

## New in r37

- **Section 20.62. The unconditional branch.** From R⁴ to R^{1,3}: for every N ≥ 2 the limits are invariant under all translations of R⁴ and carry a unitary real-time evolution with a gap (Theorem 20.339). From R⁴ through W^{1,4} to CP^(N−1): a twist is a fractional charge, and it has a critical cost of at least (2π/N)² times a ratio of sides (Theorem 20.340). Boosts and rotations are not part of the branch.
- **Section 20.63. Loops of every shape, (P1′), (P2) and (P1).** The area law holds for Wilson loops of every shape and for their products, with the projected area (Theorem 20.342). (P1′) is proved for all sources in units of the box (Theorem 20.343). (P1′) and (P2) are proved for one common family for loops in one plane (Corollary 20.344); for sources with zero flux through every plane this is open. (P1) is false for single bare links if N ≥ 3 and is not needed.
- **Section 20.64. The first version, spliced.** Block holonomies on the box fluctuate in every limit (Theorem 20.346), the partition function on the box is not that of the vacuum, and what is left of non-triviality is one alternative (Theorem 20.348).
- **Section 20.65. The refinement hypothesis.** With matched couplings it is equivalent to uniqueness and Euclidean invariance of the limit (Theorem 20.350). It is proved for the free gauge field with rate a² (Theorem 20.351), and it does not follow from matching and the box properties (Theorem 20.352). For SU(N) it is open.
- **Section 20.66. Rotation and non-triviality put together.** One theorem from three stated premises (Theorem 20.353), the explicit error of the finite computation, and the certificate carried out for the free gauge field. For SU(N) the premises are open.
- **Section 20.67. The coupling trajectory, on its own.** The comparison of lattices does not determine it (Proposition 20.357). Proved: β(L) is at most a constant times L² log L (Theorem 20.358). The two-loop law follows from three stated premises (Theorem 20.359), two of which are open.
- **Section 20.68. Two turned refinements of one lattice.** Rotation invariance is a comparison at one spacing and one coupling, with an exact error formula. Symmetry excludes every odd local term up to dimension 5. The remaining estimate (V) is open.
- **Section 20.69. The center integer in a twist surface.** It is exact in the interior and along the surface, counts linking across it, and breaks only at a boundary. A closed twist has zero susceptibility in infinite volume, so it cannot show non-triviality.
- **Section 20.70. Turned tori.** The pushforward of the Wilson measure under the reflection of the common sublattice is exact, twists included. Turned and straight tori have the same infinite-volume limit, with an explicit rate, by positivity of the transfer matrix.
- **Section 20.71. The readout bound.** The odd part of the reading integrates to zero, entropy bounds diverge, and (V2) is replaced by a condition on the Wilson measure alone. It is open.
- **Section 20.72. Thin vortex sheets and rotations.** A thin sheet sees the direction of the lattice (ratio 49/25, exact). The probability of coherent thin sheets is bounded with their entropy; they disappear in the limit if one good box exists at one large coupling, which is open.
- **Section 20.73. The cost of a turned sheet, its probability, and phase contraction.** The mean action of coherent thin sheets tends to zero under one premise on the coupling. Phase contraction is needed only in the mean, and a density of twisted blocks does not imply it.
- **Section 20.74 and headlines.** Each of the nine items of the abstract has a headline, linked to its theorem, at the front and in its section. New: the vortex density on the periodic box is at least 0.488(N−1)/N (Proposition 20.390).
- **Section 20.75. The rotation defect in the Wilson measure.** Marked clusters with more than about log(1/a) plaquettes drop out, under one premise on one coupling. A bound on the absolute value of the defect would force a trivial limit, so the sign has to be kept.
- **Section 20.76. Smoothed loops are not constant.** Loops of a field smoothed at a fixed physical scale obey an area law and keep a variance of at least about 1/(2N²−1) in every limit (Theorems 20.396, 20.397). A state of finite energy on ℝ⁴ is still open. The free rotation defect is computed exactly (Theorem 20.399).
- **Section 20.77. Large clusters are settled; no uniform expansion at the distance of the box.** Large marked clusters drop out for every observable of polynomial growth, under one premise. The smoothed area law excludes an expansion in the bare coupling with bounded coefficients at a fixed distance in units of the box.
- **Section 20.78. What can contract under blocking.** The full effective interaction keeps a floor of 1/1440 per block at the box, so it cannot be contracted away. Only the part that is odd under the common reflection can; for the free field it does, by 1/4 per halving. For SU(N) this is open.
- **Section 20.79. How the odd insertion moves under blocking.** An exact one-step identity with a cubic remainder (Theorem 20.410). Rotation invariance follows from two statements, one on finitely many block variables on a fixed torus, one on the reading (Theorem 20.411). Both are open for SU(N).
- **Section 20.80. The factor 1/4 at weak coupling.** In a small twisted box the rotation defect of an SU(N) observable falls by 1/4 per halving of the spacing, if β → ∞ is taken first (Theorem 20.413). Uniformity along the trajectory is open.
- **Section 20.81. The twisted box in formulas.** All constants of Theorem 20.413, a Laplace estimate that is polynomial in 1/a (Theorem 20.416), and what the decrement along a trajectory needs. The asymptotically free rate is not reached.
- **Section 20.82. The odd action in large volume.** A bound per link, uniform in volume, boundary condition, coupling and scale (Theorem 20.418). Convergence in the volume follows from a mixing property of the fine field for given block field, which is open and not needed for rotation invariance.
- **Section 20.83. Transfer operators under blocking.** The coarse transfer operator is exactly a restriction of the fine one (Theorem 20.421): a gap passes from fine to coarse, an excitation from coarse to fine. Remarks on an averaged fifth direction, stochastic time and modes in the scale.
- **Section 20.84. Does anything survive over a physical distance?** If one smoothed loop of physical size keeps a nonzero mean, a gauge-invariant correlation survives over a physical distance and a state of finite energy exists on a fixed torus (Theorem 20.426). Whether such a loop exists in units of the box is open.
- **Section 20.85. The limiting correlation functions.** They are constructed as one probability measure, with regularity, symmetry, translations and right angles, reflection positivity, clustering and gap proved, along a subsequence and in units of the box (Theorem 20.428). Invariance under all rotations and a state besides the vacuum are open; each is shown to be equivalent to one statement (Theorems 20.429, 20.430).
- **Section 20.86. Transport of the spectral threshold and of the total mass.** In units of the box, the excluded energy interval passes to the limit and no spectral mass is lost at infinite energy (Theorem 20.434). That the mass is positive is open.
- **Section 20.87. The spectral mass computed in the continuum.** The leading (free-gluon) value is computed exactly; it is positive and scale invariant (Theorem 20.436). The axioms alone do not fix the exact value (Proposition 20.437). It equals the leading constant times the square of a coupling defined in the continuum (Theorem 20.438); that this coupling is not zero is open.
- **Section 20.88. The simple cases, in which the mass is not zero.** Proved for SU(N) in four dimensions at every spacing, for SU(N) in two dimensions in the continuum, and for U(1) in four dimensions in the continuum (Theorems 20.439 to 20.441). The case with all three features, SU(N) in four dimensions with the spacing sent to zero, is open.
- **Section 20.89. An independent coupling.** The coupling of the static force is bounded below at every physical distance, uniformly in the spacing (Theorem 20.442). A lower bound alone does not give spectral mass (Proposition 20.443). If the force is also bounded above at one distance, a flux state of finite energy exists on a fixed torus (Theorem 20.444). That upper bound is open.
- **Section 20.90. Scope of the solvable cases, and expansions in the limit.** The solvable cases are benchmarks and not proofs in four dimensions. Exact conditions under which a truncated expansion passes to the limit (Theorem 20.448), and a residue theorem with a grading (Theorem 20.449), which does not apply to a running coupling.
- **Section 20.91. Continuum shell reconstruction.** The maps that carry the spectral edge to the limit exist along the trajectory, in units of the box and along a subsequence (Theorem 20.452). Local propagation graphs have no uniform spectral gap; a weighted row bound replaces it (Theorem 20.454). That the Wilson recursion satisfies this bound is open.
- **Section 20.92. Duhamel closure.** A truncated shell recursion closes without contraction if its sources and their Lipschitz constants are summable (Theorem 20.458). In the marginal coupling errors grow, so one and two loops have to be exact (Theorem 20.459). That the Wilson recursion has such a step is open.
- **Section 20.93. The condition (Fo) as one number of the box.** In the box the string tension and the energy of one unit of flux bound each other with explicit constants, uniformly in the spacing (Theorem 20.462). Both are finite if one ratio of two Polyakov loop correlations does not vanish (Theorem 20.463). That it does not vanish is open.
- **Section 20.94. A numerical test of the ratio, and the irrelevant sector in linear order.** For SU(2) the ratio of Section 20.93 is measured at three spacings and shows no decrease (numerical, not a proof). In the Gaussian reference, irrelevant quadratic perturbations contract by L^-2 per blocking step (Theorem 20.465).
- **Section 20.95. Six open items revisited.** The curvature hypothesis (UV/IR) on block fibres is false as stated (Theorem 20.467). The crossover conditions (X1) to (X3) are not needed in units of the box (Proposition 20.466). Translations and right angles do not imply rotations (Proposition 20.468).
- **Section 20.96. Closing the list.** Theorem 6.220 (mass gap on the renormalization-condition trajectory) now has no hypothesis on the trajectory, for every N ≥ 2 and in units of the box; it does not say that the limit has a state besides the vacuum. No window of blocking steps is needed (Corollary 20.470). Corrected proofs of clustering from a heat-bath gap (Theorem 20.472) and of the basin of the quadratic recursion (Theorem 20.475). Remarks 6.192, 6.193, 6.217 and 6.218 are removed; Lemma 14.17 is now Theorem 14.17. What stays open is listed in no. 10 of the section.
- **Section 20.97. The trajectory as a step function, and the open items in one table.** For every N ≥ 2, along the couplings β_k and in units of the box: the sum over the excited levels of the unit box at time 1 lies between 0.01117 and 0.01124 at every spacing, the lowest level on that box is at least 4.48, and subsequence limits of the time series exist (Theorem 20.480, Corollary 20.481). That a level survives in the limit is conditional. The good scales form a step function (Theorem 20.479). Of the items (K1)–(K7), one bound stays open (Theorem 20.484). Lemma 12.4 is proved, and is of little content as it was stated. Unproved expectations are now one numbered conjecture (20.486). Bounded steps are tested for SU(2) and not proved. All open items are in one table.
- **Section 20.98. Small interactions, one number for (O6) and (O7), and the state of (O1)–(O7) and (J1)–(J3).** (P-OP), the local expansion of the free energy, is proved for every compact group, all volumes and boundary conditions, and complex sources, when the interaction is small (Theorem 20.487). In the box, the upper halves of the scaling relations and a level of finite energy follow from one bound, on the energy of one unit of flux (Theorem 20.489); that bound is open. (O3) and (O4) are proved. (O1), (O2), (J1) and (J2) are open as statements and are not needed for the gap in units of the box.
- **Section 20.99. Twist gives confinement: the stages in one place.** Theorem 20.491 collects the chain: what a twist measures, the implication from the vortex free energy to the area law, the input from one box, and the same uniformly in the spacing for every N ≥ 2, in units of the box. A table lists seven proved avenues and six with an open premise.
- **Section 20.100. The limit on R⁴, the states, and the steps in units of the box.** For every N ≥ 2, along β_k: a limit on R⁴ with all translations, reflection positivity and a gap, whose smoothed loops obey an area law, fluctuate and are not Gaussian (Theorem 20.493); one number decides whether it has a state besides the vacuum (Lemma 20.492). The states are glueballs and closed flux strings (Theorem 20.494). A gap alone does not imply (AF) (Proposition 20.496). Also new: the gap in units of the spacing tends to 0 on a fixed torus as β → ∞, with no assumption (Proposition 20.8), and the reduction to one input is a theorem (20.72).
- **Section 20.101. Weak coupling, and every N.** At a fixed number of sites the box quantity D₃ and the cost of a twist grow like (N²−1)/2 · log β (Theorem 20.500). So the trajectory β_k, with its uniform gap and area law in units of the box, exists for every SU(N), N ≥ 2, and not only for prime N (Corollary 20.501). In U(1) a twist costs an amount of order β (Corollary 20.502). The list at the front has a new group on weak coupling, U19 to U28.
- **Section 20.102. Confinement.** Theorem 20.503 collects it for every N ≥ 2, uniformly in the spacing, in units of the box: area law for all loops, a potential that grows linearly, flux tubes, and the area law for smoothed loops in the limit on R⁴. New: no deconfinement at the temperatures T = 2^(−j), j ≥ 1, in units of the inverse box (Corollary 20.504). Confinement is now named in the abstract and on the first pages.
- **Section 20.103.** From units of the box to units of Λ⁻¹. The lattice string tension tends to zero; confinement and the gap pass to units of Λ exactly when the box size 2^k λ(β_k) stays bounded, which is a linear law for β_k; the levels rise in the mean over every doubling. The law itself, and with it (AF) and (LF) at every coupling, is open.
- **Section 20.104.** A crossover witness: one quantity, made of partition functions, that is zero for U(1) in its Coulomb phase (with the known perimeter law as input) and on every shadow theory, and at least 0.75 for SU(N) along β_k at five doublings of the box, uniformly in the spacing. A lower bound for the free energy of electric flux, uniform in the spacing. The matching of the exit scale, the flux tension and the coercivity in units of Λ reduce to one inequality, stated as a conjecture.
- **Shortened.** Status paragraphs, several scope remarks and all names of programs are removed from the paper. The programs stay in `manuscript/anc/`. Computer-assisted steps are still marked as such.
- **How it was checked.** Sections 19.12 and 20.6 to 20.104, and the present proofs of Theorems 6.220 and 20.72, Lemma 12.4 and Propositions 20.8 and 20.11(iii), were drafted by an AI system, which also checked them. The author has read every section.
- **Front matter.** The footnote on the first page is removed. The abstract says "in gauge-free form" and ends with the intrinsic gap criterion (Corollary 0.74). Hypotheses 0.1 and 0.2 are stated once, as Hypotheses 0.43 (MVM) and 0.47 (MVM-G). Hypothesis 0.4 uses the repaired condition on the static force in place of the Wilson-loop lower bound, which is false on asymptotically free trajectories (Theorem 20.252). The paragraph on the route from the cutoff to the continuum is removed.
- **Abstract.** The abstract of the first version is back, with “gauge theory” in place of “lattice field theory”.
- **Readability.** The working notes that were Appendix F are now a [separate supplement](release/yang-mills-v35-r37-working-notes.pdf). The contents list is shorter. One note replaces 43 repeated ones. Tables and figures are referred to in the text, wide formulas are fitted to the page, and references to source files are replaced by links to sections. No theorem number has changed.

Sections 20.62 to 20.104 were drafted by an AI system, which also checked them. No independent expert has verified them.

## New in r36

- **Section 20.60. The axiom reduced.** The continuity condition holds without a hypothesis for averaged, smoothed Wilson loops (Theorem 20.334). The visible state follows from one susceptibility in physical units. The equivalence of the finite-energy criteria is proved with its constants.
- **Section 20.61. Do the remaining inputs collapse into one?** Full rotation invariance follows if the limit does not notice one change of the lattice, a refinement by √5 (Theorem 20.337). The susceptibility then becomes a finite check at one spacing. The coupling rate stays separate. A Monte Carlo test for SU(2) is included. It is a test, not a proof.
- **Corrections.** The bounds "in physical units" in Theorems 20.324(iii) and 20.329 are in units of the one-loop length; for the two-loop length a stronger rate is needed. The sentence in Section 20.59 that the constant value of q signals something nontrivial is replaced by an example that shows what q does not detect.

Sections 20.60 and 20.61 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r35

- **New abstract**, in the shape of the first one: twist ratios, isolation of the vacuum, the area law, existence of the limit. Each statement is given in the form in which it is proved.
- **Section 20.57. The four statements of the first abstract.** Theorem 20.325 collects them, with a table of what has been learned about each phrase.
- **Section 20.58. One axiom for R⁴.** The constants are sorted into those that blocking preserves exactly, those the box fixes, those bounded uniformly, and four that are left. The last four form one axiom. From it a theorem gives a theory on R⁴ with full Euclidean invariance, a gap and states of finite energy. Whether the Wilson theory satisfies the axiom is open.
- **Section 20.59. Entropy against gap.** The box inequality counts multiplicities, so no cluster entropy has to be beaten for the gap. The effective number of excited states decides whether the energy stays finite.
- Repeated remarks on scope are removed. Each theorem states its range, and the open problems are in one place.
- No earlier theorem, proof or number is changed.

Sections 20.57 to 20.59 were checked only by the AI system that drafted them. No independent expert has verified it.

## New in r34

- **Section 20.56. The renormalized trajectory.** For N prime there is a sequence of Wilson lattice theories whose spacing, in units of a box fixed by the condition D₃ = 1/45, tends to zero, with a mass gap and a string tension bounded below uniformly in the spacing and the volume. Whether β_k → ∞ is open.
- **One minimum viable model instead of two.** It has two sequences of numbers, the couplings β_k and the box quantity at half the box.
- **Conjectures and tests** for the open problems: scaling of β_k (0.258 for each doubling for SU(2)), the static force, tilted boxes for rotation invariance, and a test against free theories.
- No earlier theorem, proof or number is changed.

Section 20.56 was checked only by the AI system that drafted it. No independent expert has verified it.

## New in r33

- The paper opens with its unconditional theorems, U1 to U13.
- Status labels are removed from theorem headings. A theorem that needs a hypothesis names it in its text.
- The open problems are collected once, in Appendix A.1, instead of at the end of every section.
- **Section 20.54.** A scaling limit with a uniform gap and a uniform area law, in units of the box, without the earlier hypothesis (Q). The argument also covers U(1); the non-abelian structure enters through the relation to the asymptotically free length, which is open. The section also notes that (Q) is expected to fail for larger N, because of a first-order transition seen in simulations.
- **Section 20.55.** The conditions (O1)–(O7), (P1′), (P2), (J1)–(J5) compared with all results: five problems are left.
- No earlier theorem, proof or number is changed.

Sections 20.54 and 20.55 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r32

- **Section 20.51. The area law through both limits.** The one-box inequality gives an area law without a perimeter factor, for every representation of nonzero N-ality. If the box keeps a bounded physical size, the static force is bounded below uniformly in the lattice spacing and the volume. This is an implication; its hypothesis is open.
- **Section 20.52. The comparison estimate.** An exact identity for the change of the box quantity between two actions. A one-sided estimate is too weak by a factor of about 100 in an example. A simulation for SU(2) finds that the smallest box passes the test up to β = 1.27(2). This is numerical evidence and strong coupling. Rigorously it is known for β ≤ 0.428.
- **Section 20.53. Which parts of the increment programme can be closed.** Finite-size sensitivity and winding terms are bounded in the Dobrushin region of the blocked action. Entry into that region at bounded physical size, summable increments after tuning, and the budget (R2′) are open for SU(N). A passed base certificate and summable increments alone are not enough (counterexample in an abstract family).
- **Records.** The index lists the open conditions of Section 20 by name. The register has two new entries on arguments that were proposed and are not established.
- **Scripts.** Added: `cert.py`, which Section 19 names and which was missing; `anc/transfer/comparison`; and six further tests from Sections 20.37 to 20.46.

Sections 20.51 to 20.53 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r31

- **Correction.** Release r30 reported that the simulated rate in (LF) is nearly the same at two lattice spacings (L = 3 and 4) at equal x. New runs at L = 6 do not follow that curve in small boxes: at x ≈ 54 the rates are 18.9, 18.5 and 5.5. The earlier agreement is no evidence that the rate is independent of the spacing there. A discretization error is a possible reason, which is not established. In the smallest boxes the signal at L = 6 is only 1 to 3 standard errors from zero, so (LF) is neither confirmed nor excluded.
- **Section 20.49. Is (LF) true?** At a fixed number of sites the rate goes to zero at weak coupling, as constant gauge fields predict. This does not contradict (LF), which is a statement at fixed physical size. A rate that decays like 1/β would not be enough for the argument. The new principal route needs one inequality at one size, Theorem 20.301.
- **Section 20.50. The half-scale certificate.** x ≤ 1/90 at one physical size, uniformly in the spacing, gives the gap in all volumes and the area law. Free photons never satisfy it.

Sections 20.49 and 20.50 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r30

- **Section 20.48.** The statement above.
- **Section 20.44. The physical size of the box.** A gap in a finite box together with a bound on its excited states bounds the size of the box. The two together are equivalent to a box of bounded physical size. A gap alone is not enough.
- **Section 20.45. Annealing and projectors.** A twist free energy that grows with the area is not a sign of confinement; it has to go to zero. The mismatch of projectors in the fundamental representation does not see the centre.
- **Section 20.46. The flow criterion.** (BD) and (LF) imply a box of bounded physical size. Asymptotic freedom and the doubling recursion alone do not imply it; a counterexample is given.
- **Section 20.47. The response identity**, and a first SU(2) simulation on small, coarse lattices (L = 2, 3, 4). The rate in (LF) is positive wherever the signal was resolved. (The statement here about two spacings is corrected in r31.) This is numerical evidence and not a proof. Programs and raw data: `manuscript/anc/transfer/response`.
- **Credit.** Two more earlier works are cited: Bhattacharjee et al., Preprints.org 202611.1282, who derive a gap for SU(2) from a bound on the pressure of one box of fixed physical size and leave that bound as a hypothesis; and Ursachi, Research Square rs-11440706, for the two-dimensional O(3) model. Only abstracts and summaries of these two were read. No priority is claimed for the one-box criterion.

Sections 20.44 to 20.48 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r29

- **Section 20.43. One box gives the area law.** The inequality in one periodic box that gives the mass gap also gives an area law, for every SU(N). Earlier results of this type are due to Tomboulis and Yaffe, Kanazawa, and Chatterjee, with other hypotheses; they are cited. No priority is claimed.
- **Section 20.37. All volumes.** The threshold is now 1/45 instead of 1/200, and the gap holds on large spatial tori of every shape.
- **Sections 20.36 and 20.38. SU(2) for β ≤ 0.428**, instead of 0.27. The certificates can be checked with exact fractions and no numerical library: `manuscript/anc/transfer/one-box-certificates`. Theorem 20.221 (β ≤ 0.27) is unchanged and has its own proof.
- **Section 20.39. The open list, reduced.** For the lattice gap and the area law, uniformly in units of an intrinsic length, one statement is enough (N prime): for every β some finite box satisfies the inequality. It is open.
- **Sections 20.40 to 20.42. What does not work.** A uniform bound on the cost of a central insertion is false. The exact place where U(1) and SU(N) differ in the classical cost of a twist. A second-moment bound on slab ratios is false.
- **Corrections.** (1) The hypothesis (WL_ℓ), used for the upper bounds in the scaling relations, is false on asymptotically free trajectories, because bare Wilson loops of fixed physical size tend to zero (Theorem 20.252). The implications that used it were correct but empty there. A repaired form is given. (2) A coefficient in an identity in the proof of Theorem 20.207 was wrong in r26 to r28. The theorem is not affected.

Sections 20.36 to 20.43 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r28

- **Credit.** "One Cube Estimate Implies the Yang–Mills Mass Gap" (hexagon:2610.00341, October 2026) stated a one-cube criterion before Sections 20.28 and 20.30. It is now cited. Earlier releases did not mention it.
- **Section 20.35.** For SU(2) and 0 ≤ β ≤ 0.27 the inequality of Section 20.30 is proved on the smallest box, so the lattice theory has a mass gap with explicit constants. The constants use interval arithmetic. This is strong coupling, not the continuum. The paper cited above claims a larger range, by another method.
- **Section 20.34.** The gauge-orbit directions add curvature for gauge-invariant functions. The curvature method then gives a gap for β < 5N²/192 instead of N²/48.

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

- **Section 20.30.** A sharper finite-box theorem. The condition of Section 20.28 is replaced by a weaker one, with the threshold 1/200 instead of 10⁻⁵. Numerically, SU(2) satisfies it on 2×4³ and 4⁴ up to β = 0.9, which is strong coupling. This is not a proof.
- **Section 20.31.** The two threshold couplings of a box; the finite-volume vacuum energy is controlled by the same quantity; a condition on complex zeros that implies the estimate in one physical box (the implication is proved, the condition is open); a detailed proof of clustering in every limit state.
- **Corrections to r25.** In the simulation of Section 20.29 the condition of Section 20.28 fails, by a factor of about 3200; r25 said only that it was not reached. The distance in Theorem 20.202 (iii) is now defined: it is the largest gap between the supports along a coordinate axis.

Sections 20.30 and 20.31 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r25

- **Section 20.28.** A finite-box theorem. The box-doubling inequality of Section 20.25 is no longer needed: one inequality between the partition functions of two finite tori implies a mass gap in infinite volume. The inequality is proved at strong coupling and open along the continuum trajectory. Positivity alone cannot prove it, and neither can a box of fixed lattice size. The proof of Theorem 20.195 was recomputed.
- **Section 20.29.** Numerical. A Monte Carlo test of one box in SU(2). On 4⁴ at β = 1.9 the entropy is 0.0040(4), below the threshold 1/150 of Section 20.25. This is a coarse lattice, and it does not reach the condition of Section 20.28.

Sections 20.28 and 20.29 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r24

- **Section 20.27.** The influence of one block link on another is bounded by a centre-charged and a neutral part, for the exact blocked measures. Smallness of the charged part alone is not enough. A coercivity bound on all response directions, uniform in the volume, is false. Whether the bound is small enough for SU(N) at a bounded physical scale is open.

Section 20.27 was checked only by the AI system that drafted it. No independent expert has verified it.

## New in r23

- **Section 20.25.** A lower bound on the mass gap from the partition functions of two tori, at every coupling. If a finite-size difference of free energies decays with the box, the gap is uniform in the volume and the lattice spacing. The condition is proved at strong coupling and open at weak coupling.
- **Section 20.26.** If the blocked theory satisfies a uniform Dobrushin condition at one bounded physical scale, the full transfer matrix has a gap uniform in the lattice spacing. The implication is proved. The condition is open, and it fails at blocking depths up to a multiple of log β.
- **Check scripts.** `manuscript/anc/checks/` contains the twelve check scripts named in the text. The originals were lost; these are replacements written from the statements in the text. All of them pass.

Sections 20.25 and 20.26 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r22

- **Section 20.22.** Measure-weighted norms. A bound in L^p with one fixed p does not give an area law (counterexample). It does together with a product bound for exceptional blocks. The hypotheses are open for SU(N) at weak coupling.
- **Section 20.23.** If the centre-vortex free energy vanishes exponentially with the area of the box, Wilson loops have an area law, for every N and every coupling. The implication is proved by reflection positivity; results of this type are due to Tomboulis–Yaffe and Kanazawa. The condition is proved at strong coupling, and at every coupling if the transverse size is fixed in lattice units. It is open for SU(N) at weak coupling in four dimensions.
- **Section 20.24.** The commutator term of one blocking step, the gluon gap in a twisted box, and a lower bound on the mass gap in a finite box that vanishes as the box grows.

Sections 20.22–20.24 were checked only by the AI system that drafted them. No independent expert has verified them.

## New in r21

- **Correction.** r20 stated the selection lemma of Section 20.21 for all closed currents. Its proof covers boundaries only. The statement is corrected (Proposition 20.163). The contraction theorem is not affected.
- **Section 20.21.** Rewritten with full definitions. The first-order contraction factor improves to 19·exp(−4κ−2λ), for every Z_N and every neutral part. The quadratic second-order bound is false for general neutral parts (counterexample) and proved under explicit extra conditions. Entry into the contracting regime at weak coupling is open.

Section 20.21 was checked only by the AI system that drafted it. No independent expert has verified it.

## New in r20

- **Section 20.17.** A proof of the infrared bound that Section 20.16 cited, and a result on averaged slabs.
- **Section 20.18.** (P1′) and (P2) together are equivalent to uniform clustering plus a charged area bound; an exit criterion with one first-moment condition; a lower bound on the depth of any exit.
- **Section 20.19.** Area laws with no open hypothesis, on the lattice and at bounded coupling: β < 1/√3 for SU(2) and β < N²/24 for the Wilson action, and arbitrary centre-neutral interactions at small fundamental coupling. The ranges for the Wilson action were known before; the text gives the credits.
- **Section 20.20.** A conditional theorem: a centre-sensitive estimate on the blocked action implies an area law for fine Wilson loops. The implication is proved. The estimate is open at weak coupling.
- **Section 20.21.** To first order in the centre part, one blocking step contracts the centre norm for every neutral part. The criterion fails at depths up to a multiple of log β.

Sections 20.17–20.21 were checked only by the AI system that drafted them. No independent expert has verified them. Programs are in `manuscript/anc/transfer/`; they are tests, not proofs.

## New in r19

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

## Release history in brief

Release r36 adds §§20.60 and 20.61 and corrects the unit of length in Theorems 20.324(iii) and 20.329. Release r35 has a new abstract, which follows the four statements of the first one, and adds §§20.57–20.59. Release r34 added §20.56. Release r33 opens with the unconditional theorems, adds §§20.54–20.55, simplifies the headings and collects the open problems in one place; no earlier theorem is changed. Release r32 added §§20.51–20.53. Release r31 added §§20.49–20.50 and corrected a statement about simulation data in §20.47. Release r30 added §§20.44–20.48. Release r29 added §§20.36–20.43, corrected a coefficient in the proof of Theorem 20.207, and withdrew Hypothesis 1.35, which is false. Release r28 credits earlier work on one-cube criteria and adds §§20.34–20.35. Release r27 had a new abstract and added §§20.32–20.33. Release r26 added §§20.30–20.31. Release r25 added §§20.28–20.29. Release r24 added §20.27. Release r23 added §§20.25–20.26. Release r22 added §§20.22–20.24. Release r21 replaced §20.21 by a corrected and extended text. Release r20 added §§20.17–20.21. Release r19 added §§20.13–20.16. Release r18 shortens the title, rewrites the abstract, and adds §19.12 and §§20.6–20.12. Release r17 added Sections 19 and 20.

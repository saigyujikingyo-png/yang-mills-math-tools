# Focused literature audit: AIRY–GCCR clock and Wilson scope

Date: 2026-12-06. Read-only literature work supporting the current research branch. No claim of a mass-gap proof, novelty, Lean verification, or independent Fable execution.

## Pinned target

Read `research/convergence-airy-gccr-20261206/README.md` at commit `4b24ff1b1b0a60cd77f7351bb813c4e09370d898` in `saigyujikingyo-png/yang-mills-math-tools`, together with the AIRY draft and local-response documents. The no-magnetic calibration is the pair of unit four-vectors with density proportional to `exp(beta X·Y)`. Put `S=X+Y`, observe `Z_t=tS+sqrt(t)G`, and write `C_t=Cov(S|Z_t)`. The initially unclosed inequality, subsequently proved by E3 and independently reviewed in this package, is

\[
 t\mathbb E\operatorname{tr}C_t^2\leq\mathbb E\operatorname{tr}C_t,
 \qquad 0<t\leq\beta.
\]

The physical problem additionally requires the actual magnetic and Perron weights and the original fixed-physical-buffer comparison. These are separate obligations.

## 1. What established Gaussian-channel results supply

**Guo, Wu, Shamai and Verdú, “Estimation in Gaussian Noise: Properties of the Minimum Mean-Square Error,” IEEE Transactions on Information Theory 57 (2011), arXiv:1004.3332.** Proposition 9, equations (64)–(65), gives in the scalar case

\[
 m'(t)=-\mathbb E M_2^2,\qquad
 m''(t)=\mathbb E(2M_2^3-M_3^2),
\]

where `M_i` is the posterior centered moment of order `i`. Corollary 2 extends the first identity under conditioning. Proposition 16 compares the MMSE curve with a Gaussian curve `sigma²/(1+sigma²t)` and proves a single crossing property. The paper explicitly corrects an earlier assertion that MMSE is always convex in SNR. These results justify the differential identities; they do **not** imply that `t m(t)` is nondecreasing for arbitrary inputs.

Primary full text: https://arxiv.org/html/1004.3332v1 . SciSpace record: https://scispace.com/papers/estimation-in-gaussian-noise-properties-of-the-minimum-mean-5dhi0ad4qs .

**Payaró and Palomar, “Hessian and Concavity of Mutual Information, Differential Entropy, and Entropy Power in Linear Vector Gaussian Channels,” IEEE Transactions on Information Theory 55 (2009), arXiv:0903.1945.** The matrix MMSE Jacobian formulas provide the vector setting. In the isotropic scalar-precision specialization, `m(t)=E tr C_t` obeys `m'(t)=-E tr C_t²`. This is the precise algebra behind the repository's full-clock target:

\[
 (t m(t))'=m(t)+tm'(t)\geq0.
\]

The exact derivatives are not uniform estimates on their size and do not identify the localization Markov chain with the physical Wilson transfer.

Primary full text: https://arxiv.org/html/0903.1945v1 . SciSpace record: https://scispace.com/papers/hessian-and-concavity-of-mutual-information-differential-2uq5q5jele .

**Wu and Verdú, “MMSE Dimension,” IEEE Transactions on Information Theory 57 (2011).** This studies the high-SNR product `t m(t)` and relates its limit to information dimension for discrete, absolutely continuous and mixed scalar distributions; self-similar singular examples can oscillate. This is a useful warning against treating scaled-MMSE monotonicity as a general theorem. The present audit does not use it as a theorem about arbitrary embedded manifolds or about the joint beta/t scaling of the sphere-pair model.

Author manuscript: https://www.stat.yale.edu/~yw562/reprints/mmse_dim.pdf . Institution record: https://collaborate.princeton.edu/en/publications/mmse-dimension/ . SciSpace record: https://scispace.com/papers/mmse-dimension-b5zz04z144 .

## 2. What localization schemes supply, and what remains to prove

**Chen and Eldan, “Localization Schemes: A Framework for Proving Mixing Bounds for Markov Chains,” arXiv:2203.04163.** Theorem 46 is an annealing theorem: if a localization stage preserves at least an `epsilon` fraction of variance for **every** test function, and the terminal Doob-localization dynamics has gap at least `delta` almost surely, then the original associated dynamics has gap at least `epsilon delta`. In Section 3.1.1 covariance operator bounds control approximate variance conservation.

This provides an appropriate proof architecture for a source-relative clock. It leaves the essential source-uniform variance estimate and the identification of the relevant dynamics to be established. A bound on one unweighted covariance trace, or one vector source, does not satisfy the all-test-function hypothesis. Likewise a gap for an auxiliary sampling kernel is not by definition a gap for the Wilson Euclidean-time transfer operator.

Primary full text: https://arxiv.org/html/2203.04163v2 . SciSpace record: https://scispace.com/papers/localization-schemes-a-framework-for-proving-mixing-bounds-1bv3abmn .

## 3. Bessel-ratio tools genuinely fit the endpoint, with limited scope

**Hornik and Grün, “On maximum likelihood estimation of the concentration parameter of von Mises–Fisher distributions,” Computational Statistics 29 (2014), 945–957.** This primary article records the Riccati equation

\[
 R_\nu'=1-\frac{2\nu+1}{r}R_\nu-R_\nu^2,
 \qquad R_\nu=I_{\nu+1}/I_\nu,
\]

and explicit Amos-type two-sided bounds. For the present `S³` conditional law, `nu=1`, so `A=I₂/I₁` and `A'=1−3A/r−A²`. These bounds can support certified endpoint inequalities and numerics with controlled Bessel evaluations. They do not automatically extend to the intermediate posterior, where the residual pair interaction `beta−t` remains.

Primary full text: https://link.springer.com/article/10.1007/s00180-013-0471-0 . SciSpace record: https://scispace.com/papers/on-maximum-likelihood-estimation-of-the-concentration-1buhiys9qi .

## 4. Three exact diagnostics derived for this audit

These are elementary derivations made here, not claims of new published results.

### 4.1 Pointwise posterior contraction is already false at the endpoint

At `t=beta` and `z=0`, the no-magnetic posterior makes `X,Y` independent Haar points on `S³`. Hence `C_S(0)=I₄/2`. The sufficient pointwise inequality `t C_S(z) <= I₄` fails whenever `beta>2`, on a neighborhood of `z=0` by continuity. The desired **average** inequality may nevertheless hold. A Brascamp–Lieb shortcut that asserts this pointwise cap cannot prove it.

### 4.2 The radial prior is not Euclidean log-concave

The Haar dot product `u=X·Y` has density proportional to `sqrt(1−u²)` on `[-1,1]`. With `r=|X+Y|=sqrt(2+2u)`, the radial distribution has density proportional to `r² sqrt(4−r²)`. Dividing by the four-dimensional radial volume factor `r³` gives

\[
 q_\beta(s)\propto e^{\beta |s|^2/2}
 \frac{\sqrt{4-|s|^2}}{|s|},\qquad0<|s|<2.
\]

The posterior density given `Z_t=z` is therefore proportional to

\[
 e^{z\cdot s+(\beta-t)|s|^2/2}
 \frac{\sqrt{4-|s|^2}}{|s|}.
\]

Its radial log-Hessian is

\[
 (\beta-t)-\frac{4+r^2}{(4-r^2)^2}+\frac1{r^2},
\]

which is positive near the origin. Standard Euclidean log-concavity cannot be assumed even at `t=beta`.

### 4.3 An equivalent Fisher-dissipation attack

Fix beta. Let `tau=1/t`, let `p_tau` be the density of `Y=S+sqrt(tau)G`, and define `J(tau)=E|grad log p_tau(Y)|²`. The Gaussian score identity and total variance give `m(t)=4 tau−tau² J(tau)`. The heat-flow Fisher-dissipation identity gives `J'(tau)=−E||Hess log p_tau||_F²`. Consequently,

\[
 (tm(t))'=\tau^2\left[J(\tau)-\tau\mathbb E
 \|\nabla^2\log p_\tau\|_F^2\right].
\]

Thus the open clock inequality is equivalent to

\[
 \tau\mathbb E\|\nabla^2\log p_\tau\|_F^2\leq J(\tau),
 \qquad\tau\geq1/\beta.
\]

This is a weighted integral inequality on the smoothed radial density. The usual opposite-direction Cauchy–Schwarz bound `E||Hess log p||² >= J²/4` is insufficient. This reformulation suggests a radial heat-flow calculation without claiming that it closes the inequality.

## 5. Wilson comparison benchmark and scope check

**Shen, Zhu and Zhu, “A stochastic analysis approach to lattice Yang–Mills at strong coupling,” Communications in Mathematical Physics 400 (2023), 805–851, arXiv:2204.12737.** In their beta normalization, their SU(N) hypotheses require `|beta|<1/[16(d−1)]`; the resulting infinite-volume functional inequalities and correlation decay therefore provide a strong-coupling benchmark. The coupling convention must be matched before comparing constants with Wilson beta. This does not provide the isotropic weak-bare-coupling estimate or its continuum scaling.

Primary: https://arxiv.org/abs/2204.12737 . SciSpace: https://scispace.com/papers/a-stochastic-analysis-approach-to-lattice-yang-mills-at-1by0mvgg .

## 6. Recent four-manifold provenance

The AIRY source `openai/math`, `preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-intro.tex`, explicitly claims a **disproof** of the smooth four-dimensional Poincare conjecture through exotic smoothings of `S⁴`. This audit verified what the introduction states, not the long proof or external acceptance. Calling it a proof that all smooth homotopy four-spheres are standard reverses the claim. The current AIRY–GCCR estimates are stated independently of that topology claim, as they should be.

Primary source: https://github.com/openai/math/blob/main/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-intro.tex .

## Recommended immediate use

Use the established MMSE formulas to certify the clock identities and the directly applicable Laguerre semigroup theorem below to support E3. The full no-magnetic averaged inequality is now proved; the former DIL/INT guesses are optional stronger questions. For the magnetic model, retain the same source weights and Perron factor throughout. The missing all-source bound or actual boundary density comparison must remain explicit: neither generic localization theorems nor the strong-coupling benchmark pays it.

SciSpace search and extraction were performed. Its automatic extraction did not expose readable theorem formulas for three key records; the equations and theorem numbers above were therefore checked in the primary full texts rather than inferred from search summaries.


## 7. Directly applicable Laguerre semigroup theorem for E3

A second targeted SciSpace search located **Yuri Kozitsky and Lech Wolowski,
“Laguerre Entire Functions and Related Locally Convex Spaces,” arXiv:math/9812111**.
Theorems 1.3 and 1.4(i) show preservation of the Laguerre entire-function class
by the radial semigroup `exp(a Delta_theta)`, with `Delta_theta=s D^2+theta D`,
under `theta>=0`, `a>=0` and the specified exponential-growth condition.
The original full PDF and exact theorem statements were checked independently
by the literature reviewer and the root.

For E3, `L=2 Delta_2`, `a=2(beta-t)`, and the input Bessel product has order
1/2, hence exponential type zero. The theorem's input growth index is zero,
so its product condition is `a*0<1` for every finite beta-t>=0. This is a
valid application to the one-variable posterior partition function. It is
not an application of a general Lee--Yang claim to an overlapping O(4) or
SU(2) gauge network.

Primary PDF: https://arxiv.org/pdf/math/9812111 . SciSpace record:
https://scispace.com/papers/laguerre-entire-functions-and-related-locally-convex-spaces-3yr2bqn80m .

A later primary cross-check is **Kozitsky, Oleszczuk and Wolowski,
“Infinite Order Differential Operators in Spaces of Entire Functions,”**
Theorem 3.4, with omega=0 and theta=2:
https://arxiv.org/pdf/math/0311213 . SciSpace record:
https://scispace.com/papers/infinite-order-differential-operators-in-spaces-of-entire-16i84qsn9l .

The initial product and its normalization were checked against
https://dlmf.nist.gov/10.21.E15 and https://dlmf.nist.gov/10.27.E6 .
They give zeros at `s=-j_(1,k)^2`, of multiplicity two, in the initial
squared partition function. There is no missing factor of four.

This literature support and the self-contained root-flow proof are recorded
in `FULL-CLOCK-INDEPENDENT-REVIEW.md`. No novelty determination is made.

# TC1 — Tag forgetting does not remove Wilson connected contacts

2026-12-06. Base `474aa90ee9d2a8e119bbfeb50c74b05243977103`.
Gate: `P1-REPAIRED-PHYSICAL-CLASS-BALANCE`, through the actual marked relative remainder.
Status: **PROVED-DRAFT** for the finite identities and estimates below; the proposed physical identification remains **OPEN**. This is one genuine ETD return, not an independent verification of Family 381.

## 1. Trigger, retrieved mechanism, and exact mismatch

The recorded pre-search trigger is `TC1-TRIGGER.json`. The attempted move was to apply the incoming Family 381 tag-forgetting / high finite-difference cancellation to the marked boundary terms after real Wilson private integration. The obstruction is that a shared Haar variable couples the marks, and taking a logarithm retains connected contacts. A cohomology projection has not been identified with the Wilson class likelihood.

The pinned primary source is [D-cohom.tex, Lemma 12.1 (`D:current`)](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-cohom.tex). Its mechanism is an equivariant **torsion-to-free module** map: compactly supported classes with lower-rank input stabilizers map to zero when forgetting tags into the transport-only current cohomology. The finite-diagram connected-sum construction additionally uses charge bounds and a common cylinder conjugation. It does not say that fourth finite differences of a positive integral vanish. The high difference order in the resulting polynomial degree statement depends on the chosen tuple of manifolds.

The exact clean-endpoint definition in [D-thm.tex](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-thm.tex) also excludes solutions at **every lower charge**, in addition to compactness and trivial effective stabilizers at the distinguished charge. The adapted-frame statement is the equality classification of a spinor moment in [D-purity.tex](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-purity.tex), not a measurable choice of cheap lattice frames.

The return below replaces an unjustified vanishing assertion by a paid connected-contact bound. The cumulant partition identity is derived here; the classical primary reference is P. McCullagh, *Tensor notation and cumulants of polynomials*, Biometrika 71 (1984), 461–476, [author-hosted paper](https://www.stat.uchicago.edu/~pmcc/pubs/paper10.pdf). The source was retrieved; the scanned PDF is not used as a substitute for the displayed proof. Public Anthropic and Aletheia scope checks are recorded in the packet source guide, as methodology rather than imported dynamical theorems.

## 2. Exact actual-Wilson one-star object

Use the existing STAR1 selected links on an even periodic four-dimensional lattice. Every face contains exactly one selected link, so the six-face stars partition the faces. Conditional on all retained links, selected-link Haar integrals factor **provided the inserted source is retained-link measurable**. This is one exact elimination layer on the original lattice, not physical spacing doubling.

For one selected edge, cyclically orient its six plaquettes so that their half-traces are `u · v_i`, with `u,v_i` unit quaternions. Include all original center/twist signs in `v_i`. With real fields `h, d_1,...,d_4` in R^4, define

\[
 I_H(h)=\int_{S^3}H(u)e^{h\cdot u}\,du,\qquad
 V_H(h)=\log I_H(h),\quad 0<\int H\,du<\infty.
\]

Here `H` is any fixed nonnegative measurable weight, independent of the interpolation parameters. For unweighted Haar (`H=1`),

\[
 I_H(h)=Z_4(|h|),\qquad Z_4(r)=\frac{2I_1(r)}r,\qquad Z_4(0)=1.
\]

Here `I_1(r)` is the modified Bessel function. The original star has `h=beta sum_i v_i`. Four linear face-coefficient perturbations give `h(t)=h+sum_i t_i d_i`. We retain its scalar normalizer; no division by different sector partition functions occurs here.

## 3. TC1.1 — A nonzero neutral fourth contact on a legal non-Abelian star

Choose the six staple vectors

\[
 (v_1,\ldots,v_6)=(1,-1,\mathbf i,-\mathbf i,\mathbf j,-\mathbf j).
\]

They sum to zero. They are realized on a legal original Wilson exterior: set the transverse links to the identity and set the six parallel links at `x +/- e_nu`, `nu=1,2,3`, to the desired vectors. These links are retained for the selected edge at an all-even site, and are distinct on periods at least four. Each face then has half-trace `u·v_i`. The `i,j` staples do not commute; their common SU(2) centralizer is the center. No claim about the probability of this particular exterior is needed to disprove a purported algebraic identity for all exteriors.

Mark the first four positive Wilson coefficients. Thus

\[
 (d_1,d_2,d_3,d_4)=\epsilon(e_0,-e_0,e_1,-e_1).
\]

At the unperturbed field `h=0` the conditional measure is exactly normalized Haar for every beta. On `S^3`,

\[
 E u_0^2=E u_1^2=\frac14,\qquad E u_0^2u_1^2=\frac1{24}.
\]

All cross second moments and first moments vanish, so the mixed fourth derivative of the **log** integral is

\[
 \partial_1\partial_2\partial_3\partial_4
 \log Z_4\!\left(\left|\sum_i t_i d_i\right|\right)\bigg|_{t=0}
 =\epsilon^4\left(\frac1{24}-\frac1{16}\right)
 =-\frac{\epsilon^4}{48}. \tag{TC1.1}
\]

Each marked plaquette is contractible and is neutral under the global one-form center symmetry. The integral is even under simultaneous reversal of all four marks. Those facts remove odd terms; they do not remove this even connected term. For four coincident scalar directions the corresponding Haar cumulants are `kappa_4(u_0)=-1/16` and `kappa_6(u_0)=5/64`, also exactly checked.

This refutes **only** the proposed transfer “neutrality/clean noncommuting staples imply automatic fourth-contact cancellation.” It does not refute Lemma 12.1, nor an independently proved specially dressed cancellation. In particular a special dressed observable could subtract (TC1.1), but its subtraction and normalization must be displayed.

## 4. TC1.2 — Uniform finite-difference payment

Define the mixed finite difference

\[
 \Delta_{d_1}\cdots\Delta_{d_4}V_H(h)
 =\sum_{A\subseteq\{1,2,3,4\}}(-1)^{4-|A|}
 V_H\!\left(h+\sum_{i\in A}d_i\right).
\]

For all `h,d_i` and fixed positive `H` as above,

\[
 \left|\Delta_{d_1}\cdots\Delta_{d_4} V_H(h)\right|
 \le 26\prod_{i=1}^4|d_i|. \tag{TC1.2}
\]

**Proof.** Compactness and `H in L1` justify differentiating at every finite field. Under the probability law proportional to `H(u) exp(h(t)·u) du`, put `X_i=d_i·u`. Differentiating `log I_H` gives the joint cumulant

\[
 \kappa(X_1,X_2,X_3,X_4)
 =\sum_{\pi\in\mathcal P_4}
 (-1)^{|\pi|-1}(|\pi|-1)!
 \prod_{B\in\pi}E\prod_{i\in B}X_i.
\]

This follows by four differentiations of `I_H=exp(V_H)` and solving for the fourth derivative, or equivalently by partition inversion. Since `|X_i|<=|d_i|`, each product of moments is bounded by the product of the four norms. The partition coefficient sum is

\[
 S(4,1)0!+S(4,2)1!+S(4,3)2!+S(4,4)3!
 =1+7+12+6=26.
\]

Integrate the fourth derivative on `[0,1]^4` to obtain (TC1.2). No small-field, large-beta, commutativity, ferromagnetic sign or independent-source assumption was used for this **one integral**. A mark-independent additive normalization cancels from the difference. QED.

For two possibly different fixed positive weights and backgrounds, the triangle inequality gives

\[
 |\Delta^4 V_{H'}(h')-\Delta^4 V_H(h)|
 \le 52\prod_i|d_i|. \tag{TC1.3}
\]

If the four increments also change, use `26(prod |d_i|+prod |d_i'|)`. The 52 bound does **not** assert that the two true sector scalar normalizers are equal.

## 5. Exact conditional-layer return and the remaining physical price

For a fixed retained exterior `Q`, no selected-link-dependent inserted source, and fixed original twists, the actual decimated log weight is `sum_e V_1(h_e(Q))`. Hence

\[
 |\Delta^4\log W(Q)|\le26\sum_e\prod_i|d_{e,i}(Q)|. \tag{TC1.4}
\]

For a *displayed* paired map whose four-mark summands are identical away from a star set `A`, the difference of the two layers is bounded by the same sum over `A`, with coefficient 52. This is a conditional deterministic statement. A decoder chosen from the eliminated links, a full-block density restriction, or an unintegrated class indicator generally destroys the product formula. In that case one must integrate the **joint** source and use its connected correlations; fixed-source validity of (TC1.2) alone does not restore factorization. CR2 and PM3 record compatible scope guards.

This exposes the scale threshold. On a fixed physical four-volume, all-star marks `|d_{e,i}|<=C beta a` only give `O(beta^4)` after summing `O(a^-4)` stars, so fourth order alone is not a summable relative remainder. If a genuine paired residual is supported on a rare repair set, the pre-existing actual-law R9 moment lemma becomes potentially useful. Precisely, suppose after the *actual integration* one proves

\[
 |R|\le\sum_p 1_{\{p\in U\}}t_p,
 \quad t_p\le C a^4\beta^4,
 \quad \Pr(S\subseteq U)\le u_\beta^{|S|}
\]

under the required original common law, with all `t_p` deterministic. R9 then gives `epsilon=u_beta sum_p (exp(t_p)-1)=O(u_beta beta^4)` at fixed physical volume, which tends to zero along the previously specified logarithmic tuning. **TC1 has not proved the displayed actual residual identification or source-weighted repair tail.** The 52 estimate supplies a local coefficient once the marked support/measurability/relative subtraction is paid; it is not a physical RG theorem.

Controls: for compact U(1), the same argument holds with Haar on `S^1` and the same universal 26 bound; its scalar fourth cumulant is `-3/8`, nonzero. Therefore this coefficient bound cannot itself distinguish confinement. For a centered Gaussian and linear marks, fourth cumulants vanish, but an arbitrary non-Gaussian source can restore them. Rare class indicators and magnetic/representation tails are not removed by the bound.

## 6. Checks and handoff

`tc1_checks.py` checks the 15 set partitions and coefficient 26 exactly; the Haar moments/cumulants by rational spherical-moment algebra; all six actual plaquette contractions for several exact unit quaternions on a 4^4 Wilson star; the noncommuting staple commutator; and high-precision finite-difference convergence / bounds. Floating checks are diagnostics, not interval certificates or Monte Carlo. The paper's own proof and Lean project were not kernel-replayed.

Next required input: an actual physically integrated relative marked action with its one-/two-/three-mark counterterms, moving-source or decoder dependence, common scalar, and remaining connected four-mark support all tracked. A naked tag-polynomial analogy does not pay that input.

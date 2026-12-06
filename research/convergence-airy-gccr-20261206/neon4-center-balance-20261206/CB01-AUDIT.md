# Neon IV: audited CB-0 and CB-1

Date: 2026-12-06. Scope: finite-lattice exact algebra and disintegration. This note does not prove a four-dimensional continuum mass gap or a uniform intermediate-coupling estimate.

The baseline definitions are those of `research/convergence-airy-gccr-20261206/NEON-III-CENTER-BALANCE.md`, §4. The companion executable is `cb01_checks.py`; its exact output is `CB01-CHECKS.json`.

## 1. Audit decisions

| Claim | Decision | Required formulation |
|---|---|---|
| CB-0 detecting-cycle criterion | Proved | A mod-2 2-cycle, possibly disconnected or singular; no smooth-surface assumption |
| CB-0 independence of the detecting witness | Proved on reference support | Use compatibility with the augmented matrix `[D_B,t_B]` |
| A monopole cube must have an inactive boundary face | Proved on reference support | This restricts the active set; it does not remove monopoles from the underlying configuration |
| Every forced label is the global `w_2(q)` of an arbitrary rough Wilson configuration | Not justified as stated | Replace by the active-complex obstruction class; a geometric bundle identification needs additional construction and hypotheses |
| CB-1 positive-measure product identity | Proved with the separator and twist definitions below | Preserve the full temporal label and integrate the common skeleton |
| A tube factor depends only on `k_1` at the same fixed boundary data | Not generally true in the stated coordinates | `k_2,k_3` can be transferred into transformed boundary data, but cannot simply be dropped |
| Sixteen uniform local bounds `|b_r|≤1/2` imply `|b|≤2^-16` | Proved | The bounds must hold simultaneously under the common skeleton law, or be replaced by valid conditional/moment estimates |
| Sixteen separate average bounds `E|b_r|≤1/2` imply the same result | False | Common-boundary correlations can defeat multiplication |
| Negative local tails ensure global sign cancellation | False as an inference | An exact finite gauge-model control has zero local signed means but strictly positive product mean |

The container construction has a classical precedent: Kovács–Tomboulis, *Vortex waistlines and vortex gas*, Eqs. (8)–(10), condition on container boundaries, obtain a product inside an expectation, and then use a supremum over boundary conditions. The neutral-projection normalization below is derived explicitly; no novelty claim is made for the disintegration method. That source assumes the relevant large-scale vortex behavior in its Eq. (4); it is not a proof of the needed uniform weak-coupling input. [S3]

## 2. Correct CB-0: an active-complex obstruction theorem

Let `Λ` be a finite periodic cubical lattice. Work throughout over `F_2`. Write

\[
D=(\delta\mid t_{01}\mid t_{02}\mid t_{03}),\qquad t=t_{23},
\]

where `δ` is edge-to-plaquette coboundary and the `t_{μν}` are fixed closed representatives of the indicated twist classes. Let `q_e` be chosen `SU(2)` lifts of the `SO(3)` links, and define

\[
h_p=\tfrac12\operatorname{Tr}q_p,
\qquad (-1)^{z_p}=\operatorname{sgn}h_p.
\]

The value of `z_p` at `h_p=0` is immaterial to every active term. For an active set `B`, the common positive reference law has support condition

\[
z_B\in\operatorname{im}[D_B,t_B]. \tag{2.1}
\]

Define `E_det={t_B∉im D_B}`. On this event and on (2.1), there is a unique `m∈F_2` such that

\[
z_B+m t_B\in\operatorname{im}D_B,
\qquad \chi=(-1)^m. \tag{2.2}
\]

### Proposition 2.1: witnesses and their label

For every finite matrix `D_B`,

\[
t_B\notin\operatorname{im}D_B
\iff
\exists y\in\ker D_B^T:\quad\langle y,t_B\rangle=1. \tag{2.3}
\]

For the lattice matrix above, `D_B^T y=0` says precisely that `y` is a mod-2 2-cycle supported in `B`, with zero pairing against each of the three temporal twist representatives. For every witness in (2.3),

\[
\chi=(-1)^{\langle y,z_B\rangle}. \tag{2.4}
\]

**Proof.** The orthogonal complement of `im D_B` is `ker D_B^T`, giving (2.3). Pairing (2.2) with `y` gives `〈y,z_B〉=m`. This also proves independence of the chosen detecting witness. A change of link lifts changes `z` by `δη`, which every closed `y` annihilates. No geometric bundle reconstruction is used. ∎

The detecting set need not be an embedded surface. A finite mod-2 cycle can have intersections, several components, or nonmanifold edges. The linear algebra requires none of those properties to be excluded.

### Proposition 2.2: inactive-face constraint at a monopole

Let `c` be a lattice 3-cube and

\[
M_c(q)=\langle\partial c,z\rangle=(\delta z)(c).
\]

If `M_c(q)=1`, then on reference support

\[
\partial c\not\subset B. \tag{2.5}
\]

**Proof.** If every boundary face were active, pair (2.1) with `∂c`. Boundary-of-boundary and closedness of all twist cocycles give `〈∂c,D_Bx+m t_B〉=0`, contradicting `〈∂c,z_B〉=1`. ∎

### The precise cohomology statement

Form a cell subcomplex `K_B` containing all vertices and edges of `Λ`, the plaquettes in `B`, and exactly those 3-cubes whose entire boundary lies in `B`. On (2.1),

\[
\delta z_B=0\quad\text{on the 3-cells of }K_B.
\]

Thus `z_B` defines an actual cohomology class in `H^2(K_B;F_2)`. Compatibility says

\[
[z_B]=m[t_B]+\sum_{i=1}^3 k_i[t_{0i,B}]. \tag{2.6}
\]

In the quotient by the span of the temporal classes, detection means the class of `t_B` is nonzero, and `m` is the unique coefficient of that class in (2.6). This is a rigorous cochain/topological interpretation of the forced label on the **active complex**.

It does not identify `z` with a globally closed representative of a bundle characteristic class on the whole torus. Arbitrary rough Wilson links allow `δz(c)=1`. The positive reference law then excludes at least one boundary face of that cube from `B`; it does not exclude `q` itself. In lattice `SO(3)` theory, the distinction between plaquette-sign flux observables and globally unambiguous topological twist sectors is already explicit in de Forcrand–Jahn, §4, Eqs. (15)–(16). [S1] Alexandru–Haymaker likewise describe sign-plaquette patches with monopole boundaries. [S2]

One may add a separate geometric theorem identifying an appropriate cocycle with `w_2` after specifying an interpolation or bundle reconstruction and its hypotheses. For example, the generalized Lüscher construction in Abe–Morikawa–Onoda, §3.2, uses explicit admissibility conditions for its interpolation. [S4] Such a theorem must not be silently imported into arbitrary rough-link configurations. Even closure of a sign cochain by itself is not a complete specification of the intended geometric reconstruction.

### An actual rough `SU(2)` counterexample to the unconditional global identification

This is an exact configuration, not an arbitrary invented bit cochain. On a contractible cube with local coordinates `(x_0,x_1,x_2)∈{0,1}^3`, use diagonal links

\[
U_e=\exp(i\pi\theta_e\sigma_3).
\]

Set only the following link angles nonzero:

| Initial vertex | Direction | `θ_e` |
|---|---:|---:|
| `(0,0,0)` | 0 | `2/5` |
| `(0,0,0)` | 1 | `−1/5` |
| `(0,0,1)` | 0 | `1/5` |
| `(0,1,0)` | 0 | `−1/5` |
| `(1,0,0)` | 1 | `1/5` |

The six canonically oriented plaquette angles, ordered by `(01, side 0/1)`, `(02, side 0/1)`, `(12, side 0/1)`, are

\[
\pi(1,\tfrac15,\tfrac15,-\tfrac15,-\tfrac15,\tfrac15).
\]

Exactly one plaquette has negative trace. Hence `M_c=1`; the sign cochain is not closed.

Embed the cube at anchor `(1,1,1,2)` in a `4^4` torus and set every other link to the identity. Let `B` be the full 23 plane at `x_0=x_1=0`. It has 16 faces, all with `z_p=0`. For the usual one-stack magnetic representative, exact binary elimination gives

\[
\operatorname{rank}D_B=15,
\qquad\operatorname{rank}[D_B,t_B]=16.
\]

The temporal columns vanish on this plane. Therefore detection holds and (2.1) holds with forced `m=0`, even though `δz(c)=1` elsewhere. For every finite `β>0`, this `(q,B)` is in the support of the reference weight. All relevant trace signs are stable under sufficiently small perturbations, so the example also has a positive-measure neighborhood with the same properties. It disproves the claim that reference compatibility and detection imply a globally closed sign representative. It does not disprove (2.3)–(2.6).

## 3. Correct CB-1: common-skeleton factorization

Let

\[
\Lambda=T^2_{10}\times T^2_{23}.
\]

Partition the 23 torus into `K` rectangular unions of elementary plaquettes, `D_1,…,D_K`, with a grid skeleton `Γ_{23}`. Put `V_r=T^2_{10}×D_r`. Let `E_Γ` be the boundary links and `I_r` the links interior to container `r`. Require

\[
E=E_\Gamma\sqcup I_1\sqcup\cdots\sqcup I_K,
\]

and require every interaction term to involve interior links of **at most one** container. This separator condition holds for the Wilson plaquette action with the usual grid partition and an appropriate assignment of boundary-only plaquettes. It is the actual hypothesis behind conditional factorization.

Choose one base plaquette in each `D_r`. Its magnetic 23 twist representative `t^{(r)}` contains that plaquette at every `(x_1,x_0)` position. Write the action, with irrelevant common additive constants removed, as

\[
S(U;\mathbf k,\mathbf m)
=S_\Gamma(U_\Gamma;\mathbf k)
+\sum_{r=1}^K S_r(U_{I_r},U_\Gamma;\mathbf k,m_r).
\]

Define strictly positive local partition functions

\[
Z_r(m_r\mid U_\Gamma,\mathbf k)
=\int dU_{I_r}\,e^{-S_r(U_{I_r},U_\Gamma;\mathbf k,m_r)}. \tag{3.1}
\]

The **full** temporal label `k=(k_1,k_2,k_3)` is retained here.

### Lemma 3.1: magnetic twist relocation

For any two representatives `t^{(r)},t^{(s)}`, there is an edge cochain `η` such that

\[
t^{(r)}+t^{(s)}=\delta\eta,
\]

where `η` uses only directions 2 and 3 and is independent of `x_0,x_1`. Consequently `δη` is zero on every non-23 plaquette, including all temporal plaquettes.

**Proof.** On the base 2-torus, the two one-plaquette 2-cochains have the same mod-2 total and the same class in `H^2(T^2;F_2)`. Their sum is a coboundary; equivalently, a dual path between the plaquettes supplies `η`. Extend the base cochain constantly along the 10 torus. Differences in directions 0 and 1 then vanish. ∎

Multiplying `U_e` by `(-1)^{η_e}` is a Haar-preserving change of variables. Therefore, **after integration over every link**, for each fixed full temporal label,

\[
Z(\mathbf k,\mathbf m)
=Z\!\left(\mathbf k,\sum_r m_r\pmod2\right). \tag{3.2}
\]

This does not assert equality of local partition functions at unchanged fixed boundary links. The relocation may change those boundary links. Conflating (3.2) with a pointwise boundary identity removes precisely the boundary correlations that matter below.

### Theorem 3.2: the positive common law

Use neutral temporal averaging

\[
\mathcal Z_m=2^{-3}\sum_{\mathbf k\in\mathbb F_2^3}Z(\mathbf k,m),
\qquad
b=\frac{\mathcal Z_0-\mathcal Z_1}{\mathcal Z_0+\mathcal Z_1}.
\]

Put

\[
b_r(U_\Gamma,\mathbf k)
=\frac{Z_r(0\mid U_\Gamma,\mathbf k)-Z_r(1\mid U_\Gamma,\mathbf k)}
{Z_r(0\mid U_\Gamma,\mathbf k)+Z_r(1\mid U_\Gamma,\mathbf k)}. \tag{3.3}
\]

Then

\[
\boxed{\quad b=\mathbb E_{\mathbb Q}\prod_{r=1}^K b_r\quad} \tag{3.4}
\]

for the positive normalized measure

\[
\mathbb Q(dU_\Gamma,\mathbf k)
\propto 2^{-3}dU_\Gamma\,e^{-S_\Gamma(U_\Gamma;\mathbf k)}
\prod_r\big[Z_r(0\mid U_\Gamma,\mathbf k)+Z_r(1\mid U_\Gamma,\mathbf k)\big]. \tag{3.5}
\]

**Proof.** Conditional integration gives

\[
Z(\mathbf k,\mathbf m)=\int dU_\Gamma\,e^{-S_\Gamma}\prod_r Z_r(m_r\mid U_\Gamma,\mathbf k).
\]

By (3.2),

\[
\begin{aligned}
\sum_{\mathbf m}Z(\mathbf k,\mathbf m)
&=2^{K-1}\big[Z(\mathbf k,0)+Z(\mathbf k,1)\big],\\
\sum_{\mathbf m}(-1)^{\sum_r m_r}Z(\mathbf k,\mathbf m)
&=2^{K-1}\big[Z(\mathbf k,0)-Z(\mathbf k,1)\big].
\end{aligned}
\]

Inside the skeleton integral, the two left sides are respectively products of local sums and local differences. Sum over `k`, divide, and cancel the common factor `2^{K-1}`. This is (3.4)–(3.5). ∎

All local factors are positive for finite real Wilson coupling; neither a sign problem nor local reflection positivity is needed for (3.4). The identity itself does not prove `b≥0`; that sign follows from the separate Wilson comparison when its hypotheses hold. The useful inequalities here therefore use `|b|`.

### Temporal labels: what the thin skeleton does and does not absorb

Putting the lines `x_2=0,x_3=0` into `Γ_{23}` does not automatically put every standard 02 or 03 twist plaquette in the boundary-only action. Such a plaquette spans a transverse edge and can meet interior links. Accordingly (3.1) generally depends on `k_2,k_3` as well as `k_1` at fixed original boundary data.

Since each transverse rectangle is contractible, those temporal twist restrictions can be removed locally by a center change of variables. That change also modifies boundary links. One may write a reparametrized expression with only `k_1` explicit, but its boundary argument must be `\widetilde U_{\partial V_r}(U_\Gamma,k_2,k_3)`. Keeping the full label throughout is the least ambiguous formulation and already proves the identity.

### Local active-constraint version

With `U_Γ` and `k` fixed, decompose only the integrated interior links as `U_e=(-1)^{σ_e}q_e`. The local constraint matrix `D_r` is the incidence map for the **interior** center variables. The fixed boundary signs and all temporal twists belong in the local sign data. The same expansion gives

\[
b_r=\mathbb E_{\mathrm{ref},r}
\left[\chi_r\mathbf1_{\{t_{r,B}\notin\operatorname{im}D_{r,B}\}}\mid U_\Gamma,\mathbf k\right]. \tag{3.6}
\]

Do not insert three freshly averaged temporal columns in each `D_r`: the same global `k` is already conditioned on in (3.5). Also, `D_r^T y=0` only imposes zero boundary on integrated edges. A local witness may end on frozen skeleton links. These are relative cycles; they need not be globally closed surfaces of the type in Proposition 2.1.

## 4. Exact one-base-plaquette-tube formula

Take the entire 23 grid as skeleton. There are `K=L_2L_3` tubes, each containing one base plaquette and wrapping the whole 10 torus. All links are fixed skeleton variables. Let

\[
H_r(U)=\sum_{x_0,x_1}\tfrac12\operatorname{Tr}U_{23}(x_0,x_1;r).
\]

Assign all non-23 plaquettes to `S_Γ`. Then

\[
Z_r(m\mid U,\mathbf k)=e^{\beta(-1)^mH_r(U)},
\qquad
b_r=\tanh\!\big(\beta H_r(U)\big). \tag{4.1}
\]

Therefore

\[
b=\mathbb E_{\mathbb Q_{\rm full}}
\prod_{r\in T^2_{23}}\tanh\!\left(\beta\sum_{x_0,x_1}\tfrac12\operatorname{Tr}U_{23}(x_0,x_1;r)\right), \tag{4.2}
\]

with positive weight `exp(-S_Γ)∏_r 2cosh(βH_r)`, summed over the shared temporal label. It is a hyperbolic tangent of a longitudinal **sum**. Replacing it by a product of single-face hyperbolic tangents changes the model.

This exact formula also makes the limitation visible: for a long tube, `|H_r|` may grow with its longitudinal area, and the pointwise local bias can approach one. A nontrivial uniform boundary estimate is additional dynamics.

## 5. Which amplification estimates are valid?

From (3.4),

\[
|b|\le\mathbb E_{\mathbb Q}\prod_r|b_r|. \tag{5.1}
\]

The following deductions are valid:

1. **Simultaneous uniform bounds.** If `|b_r|≤θ_r` for every `r`, `Q`-almost surely, then `|b|≤∏θ_r`. Sixteen factors with `θ_r=1/2` give `2^-16≈1.5259×10^-5`.
2. **One common good event.** If `Q(G^c)≤δ` and all `|b_r|≤θ` on `G`, then `|b|≤δ+(1−δ)θ^K`.
3. **Sequential conditional bounds.** If `X_r=|b_r|` is adapted to a filtration `F_r` and `E[X_r|F_{r−1}]≤θ_r` almost surely, successive conditioning gives `E∏X_r≤∏θ_r`.
4. **Moment bounds.** Hölder gives `E∏|b_r|≤∏(E|b_r|^K)^{1/K}`. This requires high-moment information, not only first moments.

The numerical target also leaves a tight exceptional-mass budget. With `K=16, θ=1/2`, the condition `δ+(1−δ)2^-16≤2.57×10^-5` allows only `δ≤(2.57×10^-5−2^-16)/(1−2^-16)`, approximately `1.0441×10^-5`. Calling a tube bound “typical” without paying this common-event probability is insufficient.

### Countercontrol: average magnitudes do not multiply

Let every one of sixteen local biases share a single Bernoulli variable `Y`, with probabilities `1/2,1/2`, and set `b_r=0` when `Y=0`, `b_r=99/100` when `Y=1`. Then

\[
\mathbb E|b_r|=\frac{99}{200}<\frac12,
\qquad
\mathbb E\prod_{r=1}^{16}|b_r|=\tfrac12(0.99)^{16}>0.42.
\]

Both local partition factors can be chosen strictly positive as `Z_r(0)=1+b_r`, `Z_r(1)=1−b_r`. This is a counterexample to the probabilistic inference, not a claim that these values have been produced in an interacting four-dimensional Wilson ensemble.

### Exact gauge-model control: local signed balance does not imply product balance

The executable exhaustively enumerates a two-dimensional `Z_2` gauge model on a `4×2` torus with two width-2 containers. It has 16 links, four boundary links, and six interior links in each container. Rational plaquette weights are `q_p^{(-1)^{flux_p}}` with alternating `q_p=2,3`. These are positive gauge-action weights; all arithmetic is exact.

For the four placements of the two twist bits,

\[
Z_{00}=Z_{11}=\frac{411361}{20736},
\qquad
Z_{01}=Z_{10}=\frac{369889}{20736}.
\]

Direct summation over all `2^16=65,536` link configurations per twist, conditional container integration, and the full-skeleton formula agree:

\[
b=\frac{20736}{390625}=\left(\frac{144}{625}\right)^2.
\]

Under the common skeleton law, the local biases take exactly the two values

\[
(b_1,b_2)=
\begin{cases}
(144/625,144/625),&\text{probability }1/2,\\
(-144/625,-144/625),&\text{probability }1/2.
\end{cases}
\]

Thus `E_Q b_1=E_Q b_2=0`, but `E_Q b_1b_2>0`. Negative tails are present and local signed balance is exact, yet both signs flip together. This validates the disintegration and directly demonstrates why a boundary-correlation estimate cannot be replaced by a local histogram. It is a finite algebraic control, not an `SU(2)` confinement simulation.

## 6. Scope for coarse actions and next analytic input

For a coarse action with extended loops or polymer interactions, conditional factorization remains exact only when the chosen skeleton separates **every retained interaction**. A short loop crossing two interiors invalidates the naive product. It must be included in the separator, absorbed into a larger container, or retained as an explicit interaction whose error is bounded. The fact that a coupling is center-invariant does not make it independent of both sets of interior variables.

The corrected CB-0 and CB-1 therefore supply useful exact interfaces. They do not prove any of the following:

- a continuum-uniform local bias bound under all relevant boundary data;
- cancellation of common-skeleton sign correlations;
- the proposed coarse-action RG output or its error control;
- a growing-lattice limit of the bare detection probability;
- the missing Wilson gluing or infinite-volume purity implication.

The immediate usable target is a bound on `E_Q∏|b_r|`, or a signed estimate that explicitly retains common-boundary correlations. Estimating separately `P(E_det,r)` and `E[χ_r|E_det,r]` is diagnostically useful, but the final inequality must be proved in the common law (3.5).

## 7. Reproducibility and primary sources

Run from this directory:

```bash
python -I -B cb01_checks.py
```

Python and SymPy are the only nonstandard-runtime requirements; exact fractions, symbolic rational phases, and binary row elimination are used. The code rejects execution with assertions disabled. Its output records 6,144 lifted twist-coboundary checks, the explicit rough `SU(2)` configuration, all finite `Z_2` container checks, and the correlated-means countercontrol. These are checks of the displayed finite constructions; the general propositions are proved above.

- **[S1]** P. de Forcrand and O. Jahn, *Comparison of SO(3) and SU(2) Lattice Gauge Theory*, [hep-lat/0211004](https://arxiv.org/pdf/hep-lat/0211004), §4, Eqs. (15)–(16). Supports the rough plaquette-sign/monopole distinction.
- **[S2]** A. Alexandru and R. W. Haymaker, *Vortices and monopole distributions in Z(2) × SO(3) lattice gauge theory*, [hep-lat/0009013](https://arxiv.org/pdf/hep-lat/0009013). Supports the established `SO(3)×Z_2` formulation and sign-patch boundaries.
- **[S3]** T. G. Kovács and E. T. Tomboulis, *Vortex waistlines and vortex gas*, [hep-lat/0110123](https://arxiv.org/pdf/hep-lat/0110123), Eqs. (8)–(10). Precedent for container boundary disintegration and supremum-over-boundary bounds. Its dynamical input Eq. (4) is assumed there.
- **[S4]** M. Abe, O. Morikawa and S. Onoda, *Note on lattice description of generalized symmetries in SU(N)/Z_N gauge theories*, [arXiv:2304.11813](https://arxiv.org/pdf/2304.11813), §3.2, Eqs. (3.13), (3.17). An explicit example of bundle reconstruction with stated admissibility conditions.

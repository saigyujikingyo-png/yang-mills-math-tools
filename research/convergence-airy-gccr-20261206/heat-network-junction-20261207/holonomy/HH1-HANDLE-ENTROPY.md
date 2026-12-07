# HH1 — Closed-surface handle entropy and the surviving center scalar

Status: **PROVED-DRAFT** for the stated finite surface model; the rational
all-tail instances are **EXACT-FINITE-CERTIFICATE** after the attached checker
run. Application to the actual four-dimensional Wilson conditional law is
**CONDITIONAL / OPEN**.

Frozen repository: `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.
Gate: `P1-POSITIVE-HEAT-NETWORK`, linked to
`P1-RELATIVE-PHYSICAL-CLASS-SCALAR`.

## 1. Trigger and source return

The trigger was written to `HH1-trigger.json` before source retrieval.
ETD17 R6–R10 give positive auxiliary clocks but not a legal four-dimensional
series-convolution reduction. Even when a genuine surface does permit exact
sewing, a torus leaves a commutator scalar with a small-time imbalance.
The question here is whether nonabelian topology can improve that scalar
without assuming a large auxiliary heat time.

Primary text actually read: Kumar, arXiv:1407.6379v1, §2, equations (2.1)–(2.3),
including the two character-integration identities; Witten,
arXiv:hep-th/9204083v1, §4.2–4.3, equations (4.41)–(4.44), including the central
character for a nontrivial SO(3) bundle. These sources supply the classical
surface formula, not a four-dimensional theorem. The returned estimate below
is an elementary quantitative center-parity consequence with our fixed
normalization. The arithmetic comparison to `1/40000` is a calibration budget,
not a finite-volume mass-gap criterion.

## 2. Objects, all normalizers, and the meaning of the mark

Use normalized Haar measure on SU(2), the unit-radius S3 metric, and heat
generator Δ/2. With `d=2j+1`, set

\[
 \lambda_d=(d^2-1)/2,\qquad
 H_T(U)=\sum_{d\ge1}d\chi_d(U)e^{-\lambda_dT},\quad T>0.
\]

Here `T` is an **auxiliary group heat time**. It is not physical Euclidean
time, a lattice transfer step, or a Hamiltonian gap.

Let Σ be a finite connected closed oriented cellulation of genus g. Put a
positive heat time on each face and use only the surface's edge Haar
variables. A binary face mark has one invariant total parity
`m ∈ H²(Σ;F₂)≅F₂`: changing signs of edge variables changes the face mark by
a coboundary and cannot change its total parity. Tree–cotree integration
reduces this **surface** class to

\[
 Z_{g,m}(T)=\int_{G^{2g}}
 H_T\!\left((-1)^m K_g(A,B)\right)\prod_{i=1}^g dA_i dB_i,
 \qquad K_g=\prod_{i=1}^g[A_i,B_i],\quad T=\sum_f t_f.\tag{HH1.1}
\]

There is no additional source or fixed open endpoint in (HH1.1). The 2g
handle variables are genuine integrations, not quotient dimensions deleted
from a weight. Their unreduced parameter count is `6g` real dimensions; for
g=9 there are 18 SU(2) variables, or 54 real Haar coordinates. A redundant
simultaneous conjugation has total normalized volume one and creates no
missing scalar.

The two probabilities in the common class experiment have masses
`Z_{g,0}` and `Z_{g,1}`. Define

\[
 r_g=Z_{g,1}/Z_{g,0},\qquad
 b_g=\frac{Z_{g,0}-Z_{g,1}}{Z_{g,0}+Z_{g,1}}.
\]

A surface class is **not automatically an ambient four-torus twist**.
For such an application one must specify an ambient closed cocycle whose
restriction pairs oddly with Σ, and retain every outside face on which the
ambient twist also acts. Section 6 gives the exact bookkeeping.

## 3. Exact parity formula

**Theorem HH1.1.** For every integer g≥1 and T>0,

\[
 Z_{g,m}(T)=\sum_{d\ge1}(-1)^{m(d-1)}
 d^{2-2g}e^{-\lambda_dT}.\tag{HH1.2}
\]

In particular, if

\[
 O_g(T)=\sum_{d\text{ odd}}d^{2-2g}e^{-\lambda_dT},\qquad
 E_g(T)=\sum_{d\text{ even}}d^{2-2g}e^{-\lambda_dT},
\]

then `Z0=O+E`, `Z1=O−E`, and `b=E/O`. The positivity of the heat-kernel
integral proves `Z1>0`; no positivity is inferred term by term from its
alternating series.

**Proof.** In an irreducible representation `D_d`, Schur averaging gives

\[
 \int D_d(A)D_d(B)D_d(A)^*dA=\frac{\chi_d(B)}dI.
\]

Multiplying by `D_d(B)^*` and integrating B gives
`E D_d([A,B])=I/d²`. The independent 2g-fold **prior Haar** integral therefore
gives `E χ_d(K_g)=d^{1−2g}`. Substituting the heat expansion and
`χ_d(−U)=(-1)^{d−1}χ_d(U)` proves (HH1.2). Absolute uniform convergence at
T>0 licenses interchange. This is the character proof of the cited surface
identity, restated to expose every dimension factor. □

## 4. Uniform small-time handle bound

**Theorem HH1.2.** For g≥2, put `s=2g−2`. Then for all T≥0, with T=0
understood as the convergent partition-sum limit,

\[
 0\le b_g(T)\le\frac1{2^s e^{3T/2}-1}
 \le\frac1{2^s-1}.\tag{HH1.3}
\]

Moreover `b_g(0)=1/(2^s−1)` exactly. Consequently g=9 is the smallest
integer genus for this uniform-in-T estimate to certify
`b_g(T)<1/40000`:

\[
 b_9(T)\le1/65535<1/40000,
 \qquad b_8(0)=1/16383>1/40000.\tag{HH1.4}
\]

**Proof.** For `u=T/2`, let `S_s(u)=Σ_{n≥1}n^(−s)e^(−n²u)`. The common factor
`e^(T/2)` cancels, and

\[
 x:=\frac{E}{E+O}=2^{-s}\frac{S_s(4u)}{S_s(u)}.
\]

Since `e^(−4n²u)≤e^(−3u)e^(−n²u)` for n≥1,
`x≤2^(−s)e^(−3u)`. Now `b=x/(1−x)`, which proves (HH1.3). At u=0 the ratio
of S-sums is one and convergence follows from s>1. The integer comparisons
in (HH1.4) are exact. □

**Required edge controls.** The conclusion must not be extended to g=1
at T=0: both its parity sums diverge. The Gaussian theta sum gives
`Z_1,1(T)→1/2`, `Z_1,0(T)~sqrt(π/(2T))`, hence
`r_1(T)~sqrt(T/(2π))` and `b_1(T)→1`. At g=2, (HH1.3) gives the exact
T=0 value `1/3`, not a small number. The gain is many independent handles,
not an unexplained correction to the one-commutator result PB3.

## 5. Sharp abelian control

For U(1), every handle commutator is exactly one, for every distribution of
the handle variables. With circle heat generator Δ/2,

\[
 Z_{g,m}^{U(1)}(T)=H_T^{U(1)}((-1)^m),\qquad
 r_g^{U(1)}(T)=\frac{H_T^{U(1)}(-1)}{H_T^{U(1)}(1)}.
\]

Thus genus supplies no suppression. Poisson summation gives
`r~2 exp(−π²/(2T))` as T↓0, and the class bias tends to one at every genus.
The exact algebraic cut is the absence of nontrivial representation
dimensions and nontrivial commutators, not a claim about a Coulomb phase
deduced from this finite model.

## 6. Exact return to all four-dimensional factors

This section is an identity, not a theorem that the needed side price is
small. Start from the original finite isotropic Wilson law with prescribed
ambient twists `(k,m)`, fixed nonnegative source `F(U,k,m)`, and normalized
edge Haar. Use ETD17's exact positive face augmentation

\[
 e^{\beta\operatorname{Re}g}=Z_4(\beta)
 \int H_t(g)\,\nu_\beta(dt).
\]

Freeze all clocks and all links outside an embedded Σ. Every outside
plaquette that shares a surface link is retained in
`W_m(U_Σ,R)`, together with the original source and any endpoint data.
Every ambient twist outside Σ is also retained in `W_m`. With the surface
heat probability `μ_Σ,m` normalized by its own `Z_Σ,m`, exactly

\[
 Z^{4D}_m(R,t)=Z_{\Sigma,m}(t)
 M_m(R,t),\qquad M_m=E_{\mu_{\Sigma,m}}W_m.\tag{HH1.5}
\]

This representation can be used before or after the tree–cotree reduction:
if side factors depend on variables eliminated by surface sewing, their
conditional heat-bridge expectation is part of M, not one.
The full answer integrates (HH1.5) over the actual common exterior and
clock base measure, including the common `Z4(β)^#faces` scalar before any
cancellation. In particular, after defining local class biases the exact
outer weight is proportional to `Z0(R,t)+Z1(R,t)`, not a bare exterior law.

At a fixed R,t write `δ=log M0−log M1`. Then

\[
 b_{4D}(R,t)=\tanh\!\left(\operatorname{artanh}b_g(T)+\delta/2\right).
 \tag{HH1.6}
\]

For an absolute-bias bound, use `|δ|`. At g=9 the residual margin for a
`1/40000` certificate is only
`2[atanh(1/40000)−atanh(1/65535)]`, about `1.9482e−5`.
No such estimate for the real Wilson M is claimed. Merely embedding a
high-genus surface, or merely selecting a handle decomposition, does not
supply it. No handle is to be added as an independent auxiliary integration
unless that augmentation is proved to preserve the original law.

## 7. Returned obstacle

The source calculation exposes a genuine nonabelian closed-network
mechanism, but its Haar handle hypothesis is expensive. A global density
comparison with error around `1e−5` is not a convincing route. HH2 therefore
asks for **conditional representation collision moments** that retain side
weights while preserving the positive center scalar. This is a new
conditional input for the original gate; the physical gate remains OPEN.

## Sources

- D. Kumar, *Two-dimensional Yang-Mills Theory on Recursive Infinite Genus
  Surfaces*, arXiv:1407.6379v1, §2, equations (2.1)–(2.3):
  <https://arxiv.org/pdf/1407.6379v1>.
- E. Witten, *Two Dimensional Gauge Theories Revisited*,
  arXiv:hep-th/9204083v1, §4.2–4.3, equations (4.41)–(4.44):
  <https://arxiv.org/pdf/hep-th/9204083v1>.
- The proofs above use normalized Haar directly. They do not import the
  differing continuum volume prefactors in Witten's conventions.

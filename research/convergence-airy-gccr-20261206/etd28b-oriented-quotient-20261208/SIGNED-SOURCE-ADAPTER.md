# ETD28B-LS — signed quotient balance and the source-space gate

2026-12-08. Parent task: continuation of ETD27 at pinned commit
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`, source blob
`13fc73a02de291e04b4354d2dd2eeafc277caedc`.

Status: **PROVED-DRAFT** elementary measure/linear algebra under the ETD27
orbit hypotheses; exact finite algebra checks are separately scoped. No claim
about a Wilson physical spectral gap, a typical Wilson topology detector,
continuum matching, external-model audit, Lean, or production sampling.

## 1. Exact orbit quotient and what signed cancellation means

Use ETD27's positive original marginal `mu`, positive orbit-even marginal
`mu_ev`, commuting band flips `T_i`, and their invariant sigma-field `I`.
When the full private integral factorizes, define

\[
F=s\prod_{i=1}^r\xi_i.
\]

If a source couples private bands, replace this formula throughout by the full-kernel character projection `F=s K_chi/K_0`, as proved in ORBIT-AUDIT.md section 4. The source statements below use this actual conditional expectation. Invariance alone does not imply private-band factorization.

Each `T_i` changes both `s` and `xi_i`, leaving `F` invariant. ETD27 gives

\[
\mathbb E_\mu[s\mid\mathcal I]=F,
\quad \mu|_{\mathcal I}=\mu_{\rm ev}|_{\mathcal I},
\quad b=\mathbb E_{\rm ev}F.
\]

These identities do not assert that the whole reduced configuration has
independent band boundaries. In particular, any further application of the
same band-flip group leaves `F` unchanged pointwise; signed cancellation has
to occur between different quotient points, not within an already averaged
flip orbit.

The exact Bayes error for predicting `s` from `I` is

\[
\varepsilon_{\rm Bayes}
=\frac{1-\mathbb E_{\rm ev}|F|}{2}.
\]

Thus small error means a large **absolute** moment. It says nothing by itself
about the signed moment `b`. This statement uses the actual prior probabilities
of the two sectors in `mu`; no artificial equalization of their posterior
masses occurs.

This observation is shared with the parallel orbit audit. It is not to be
counted again as an independent new ETD cycle merely because this file
rederives it.

## 2. LS1 SOURCE-SCALAR: a genuine obstacle and a scoped reattack

### Obstacle before retrieval

Even if the unweighted quantity `E_ev F` is small by cancellation, this does
not imply a small source-weighted class response. In particular, promoting an
unweighted estimate to all positive invariant source weights can expose the
very quotient information that enabled cancellation. The missing quantity is
a source–sector covariance, not another weak-band contraction constant.

### Retrieved mechanism and scope

OpenAI Family 119's pinned scope file treats binary information contraction
under *independent symmetric noise on a uniform discrete cube*, and explicitly
keeps output bias. Its hypotheses are absent on a general correlated Wilson
quotient, so no cube-noise inequality is imported here. The useful discipline
is to keep bias, posterior information and source weights separate.

Kanazawa's primary paper `0805.2742v3`, printed pages 5–6, Eqs. (14)–(19),
shows that a coupling discrepancy of order inverse volume can retain a finite
partition-ratio effect after multiplication by volume. This is a direct warning
against discarding scalar normalization merely because a local error vanishes.
It does not prove our Wilson source estimate. The reattack below retains the
normalization exactly.

### Theorem LS1.1 — exact invariant source response

Let `g` be a nonnegative `I`-measurable function with
`0 < E_ev g < infinity`. If multiplying by `g` is permitted by the stated
source contract, then

\[
b_g=\frac{\mathbb E_\mu[gs]}{\mathbb E_\mu g}
=\frac{\mathbb E_{\rm ev}[gF]}{\mathbb E_{\rm ev}g}
=b+\frac{\operatorname{Cov}_{\rm ev}(g,F)}{\mathbb E_{\rm ev}g}.
\]

**Proof.** Apply conditional expectation to `s` given `I`, then use equality of
the two measures on invariant observables. Subtract `b E_ev g` in the numerator.
All three formulas have the same denominator. No sector mass is divided out.

For `g,F` square integrable,

\[
|b_g-b|\le
\frac{\sqrt{\operatorname{Var}_{\rm ev}(g)
\operatorname{Var}_{\rm ev}(F)}}{\mathbb E_{\rm ev}g}.
\]

If *all* such invariant positive weights are allowed, then

\[
\sup_g|b_g|=\|F\|_{L^\infty(\mu_{\rm ev})}.
\]

The upper bound is immediate. For the converse, take indicators of positive
measure level sets approaching the positive essential supremum or negative
essential infimum. If strict positivity is required, add a positive constant
and let that constant tend to zero.

**Critical source distinction.** An unrestricted `I`-measurable weight can
depend on the target label `m`, through `F` or other retained combinations.
It need not be a gauge-invariant, target-label-independent, local endpoint
observable of the physical theory. Consequently this supremum identity is a
no-go for an *unrestricted invariant-source assertion*. It is not a no-go for
the physically admissible source space. That space must be specified before
using this theorem.

### Theorem LS1.2 — compressed signed multiplication operator

Let `V` be a specified closed complex source subspace of
`L^2(I,mu_ev)`. It can include centering, target-label independence, locality,
gauge invariance or other physical restrictions, but membership must be proved.
Set

\[
T_V=P_V M_F P_V\big|_V,\qquad (M_F f)(z)=F(z)f(z).
\]

Since `F` is real and bounded by one, `T_V` is a bounded self-adjoint operator.
For any nonzero allowed source `f` in `V`,

\[
b_{|f|^2}=\frac{\langle f,T_Vf\rangle}{\|f\|_2^2}.
\]

Therefore the uniform bound `|b_{|f|^2}| <= q` for all `f in V` is equivalent to

\[
-qI_V\preceq T_V\preceq qI_V,
\quad\hbox{equivalently}\quad \|T_V\|\le q.
\]

For a finite family `f_1,...,f_n` define Hermitian matrices

\[
G_{ij}=\mathbb E_{\rm ev}(\overline f_i f_j),
\qquad H_{ij}=\mathbb E_{\rm ev}(F\overline f_i f_j).
\]

The assertion on their span is exactly

\[
-qG\preceq H\preceq qG.
\]

This is valid even if `G` is singular: a coefficient in `ker G` is the zero
function almost surely and hence has zero `H` pairing with every coefficient.
One can remove the null space or retain the semidefinite inequalities directly.

**Proof.** Expand `f=sum c_i f_i`; its squared norm is `c*Gc` and the signed
numerator is `c*Hc`. The infinite-dimensional version is the standard Rayleigh
quotient characterization for a bounded self-adjoint operator.

This is a source-typed finite-certificate interface. A successful finite feature
matrix does not establish dense physical source coverage, representation tails, omitted blocks, all electric sectors, or physical transfer-time matching.

### Exact finite adversarial return

The following is an abstract positive factor model, not Wilson sampling or a
comparison theorem. Let `x_i,y,z` be signs with uniform reference law. Set

\[
K_i=1+\alpha x_i,\quad 0<\alpha<1,
\qquad s=y\prod_i x_i.
\]

`T_i` flips `x_i`; it also flips `s` and leaves `y,z` unchanged. Every
`K_i^+=1`, so `mu_ev` is the reference law. With `c=alpha^r`,

\[
F=cy,\qquad b=0,\qquad \mathbb E|F|=c.
\]

For the centered invariant source `f=z(1+F)`, independent symmetry of `z`
gives `E_mu f=E_ev f=0`, but

\[
b_{f^2}=\frac{2c^2}{1+c^2}.
\]

For eight bands and `alpha=999/1000`, exact rational arithmetic gives
`c=(999/1000)^8` and `b_{f^2}>0.99`, although the unweighted bias is exactly
zero. In the centered basis `(z,zy)`,

\[
G=\begin{pmatrix}1&0\\0&1\end{pmatrix},\qquad
H=\begin{pmatrix}0&c\\c&0\end{pmatrix}.
\]

Both diagonal source tests vanish, yet the mixed source space has signed norm
`c`. Thus even testing several individually balanced sources can miss a large
mixed source response.

This is a regression control for abstract inference. It does **not** prove
that these functions are legal physical Wilson sources; in a realization where
`y` is target-label dependent they may not be. A Wilson application must identify
the actual source subspace and its observation map.

## 3. Optional quotient transport interface — CONDITIONAL, not a completed cycle

The same band flips cannot create cancellation because they fix `F`. A distinct
involution `J` on the quotient could. Let `mu_bar=(mu_ev+J_*mu_ev)/2`. Write

\[
d\mu_{\rm ev}=(1+\delta)\,d\bar\mu,
\qquad \delta\circ J=-\delta,\quad |\delta|\le1.
\]

If the two densities are positive, then

\[
\delta=\tanh\left[\tfrac12\log\frac{d\mu_{\rm ev}}{dJ_*\mu_{\rm ev}}\right].
\]

With `F_+=(F+F o J)/2` and `F_-=(F-F o J)/2`,

\[
b=\mathbb E_{\bar\mu}(F_++\delta F_-).
\]

The omitted parity terms integrate to zero under `mu_bar`. If `F o J=-F`, the
remaining bound is `|b| <= E_bar |F delta|`. This keeps both the amplitude
defect and the actual Radon–Nikodym price. Constructing such a useful `J` for the
Wilson quotient, with all topology and sources preserved, remains OPEN.

## 4. Actual verification and cycle count

Command: `python check_signed_source.py > checks.json`.

- 54 strictly positive finite orbit models.
- 162 centered source cases, exact normalization and source-response identities.
- 18 finite signed source-matrix cases, including off-diagonal obstruction.
- One eight-band near-perfect-detection/zero-bias control with a source-weighted
  bias strictly above `99/100`, proved by integer/rational comparison.

All arithmetic in these controls uses Python `Fraction`; no floating tolerance
or Gibbs sample is used. The formulas are proved above for general measures;
these finite controls only check the implementation and failure examples.

This workstream offers **one** genuine source-weight/normalization obstacle →
source retrieval → substantive no-go and adapter return (`LS1`). The shared
Bayes rederivation, literature discovery, lab refresh, replay, and optional
conditional transport formula do not add cycles. Root should merge overlap with
parallel work rather than count it twice. No twenty-cycle completion is claimed.

## 5. Primary source intake and exact reading scope

1. Kanazawa, *A theorem concerning twisted and untwisted partition functions in
   U(N) and SU(N) lattice gauge theories*, `0805.2742v3` (8 Jan 2009).
   https://arxiv.org/pdf/0805.2742 . Read displayed main theorem and printed
   pages 5–6, Eqs. (14)–(19): extensive normalization preserves a finite scalar
   despite inverse-volume coupling mismatch. No full independent proof audit.

2. Alexandru–Haymaker, *Vortices in SO(3) x Z(2) simulations*,
   `hep-lat/0002031v1`. https://arxiv.org/pdf/hep-lat/0002031 . Read §2 center
   character reformulation, §3 torus zero-weight example and global plane
   constraints, and Appendix C opening. The local cube constraints alone do
   not characterize the periodic sector. This warns against dropping global
   cocycle constraints after integrating links. No Gibbs tail imported.

3. de Forcrand–von Smekal, *'t Hooft loops, electric flux sectors and confinement
   in SU(2) Yang–Mills theory*, `hep-lat/0107018v2`.
   https://arxiv.org/pdf/hep-lat/0107018 . Read twist construction and Fourier
   electric-flux transform, Eqs. (2)–(6), plus abstract scope. Numerical evidence
   and flux classification, not a rigorous continuum gap theorem. Web refs
   `turn169215208view1`, `turn574740604view2`.
4. Morikawa–Suzuki, *Direct Monte Carlo Computation of the 't Hooft Partition
   Function*, `2501.07042v3` (10 Jun 2025).
   https://arxiv.org/pdf/2501.07042 . Read §§1–2, Eq. (1.1), action (2.1), flux
   representative (2.3), and simulation scope. Their extended positive ensemble
   keeps the background flux dynamical. The reported run uses 2,590
   configurations at beta 2.6, L 20, explicitly makes no continuum-limit attempt
   and does not determine string tension. These are diagnostic-method sources,
   not our own run or a new mathematical estimate.

SciSpace was used for discovery and metadata on the four themes. Useful records:

- https://scispace.com/papers/vortices-in-so-3-xz-2-simulations-1n2qr8815o
- https://scispace.com/papers/direct-monte-carlo-computation-of-the-t-hooft-partition-503h2c0p7yyb
- https://scispace.com/papers/a-theorem-concerning-twisted-and-untwisted-partition-pa8l6w5qb5j3

The SciSpace repository-record dates sometimes differ from original publication
dates. Primary arXiv version headers, not those index dates, define the versions
used here.

## 6. Three-lab and community refresh — provenance, not imported Wilson estimates

The following pinned files were actually fetched through the GitHub connector.
Initial web opens of their GitHub URLs failed; the connector subsequently
succeeded. No Lean kernel was run.

- OpenAI, Family 119 scope:
  https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md
  Blob `e8de61a6f182c52430a35f4792c84eba2b14e08d`. Read scope in full, not the
  source proof. Its independent symmetric-noise/uniform-cube assumptions are
  not valid on a generic Wilson quotient. Bias-aware bookkeeping only.
- Anthropic formal-math README:
  https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md
  Blob `21c51be7e9ba369f673b7c296974a3b1c3870602`. Read README in full. Method
  distilled: separate statement comparators, proof modules, toolchain pins and
  actual acceptance runs. README claims were not independently kernel-verified.
- Google DeepMind Aletheia README:
  https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md
  Blob `9b9cf60ca3c63b00590ae494c95c9a8892b99652`. Read README in full; it flags
  two outputs not generated by Aletheia. Provenance discipline and independently
  checked finite controls are reused; no external Aletheia execution is claimed.
- Community/primary mathematical critique used substantively: Kanazawa's
  normalization analysis above, rather than a model announcement or a proof
  catalogue being treated as a new theorem.

The present proof is elementary and newly written here. None of the three lab
sources pays the missing Wilson physical source-space or signed-balance input.

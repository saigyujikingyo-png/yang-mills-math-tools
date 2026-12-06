# Cycle 5 — ordinary conjugation rigidity pays the polar rank margin

2026-12-06. Baseline: `52a56fa0f82c8cab32da432da231fa4862b282c2`.
Target: P1-CLASS-FRAME / ETD-06, specifically the rank condition left open
by SF3. Author submission: **PROVED-DRAFT**. Subsequent independent analytic/code
inspection by task `five_cycle_frame` passed CR1–CR12; see
[CONJUGATION-RANK-REVIEW.md](CONJUGATION-RANK-REVIEW.md). The finite derivations
are now **REVIEWED**, and the executed examples are
**EXACT-FINITE-CERTIFICATE**. The reviewer inspected the saved exact output
without rerunning it. All physical common-law and scale estimates remain
**CONDITIONAL / OPEN**.

This note does not modify the original Wilson law. Its input is the actual
retained-boundary transport `R_e(v)=eta_e B_e v A_e^{-1}` from SF1. Its
conclusion is a deterministic rounding certificate for that frozen boundary.

## 0. Construct → adversarial check → repair

**Construction attempted.** Use a small eigenvalue of the signed matrix-field
relaxation to obtain a low-cost orthogonal exchange.

**Adversarial obstruction.** SF4 has an exact rank-two signed null mode.
A small relaxation energy, even zero, does not pay invertibility. Moreover,
the new complete-graph control in §6 has a uniformly positive *ordinary*
conjugation gap and signed Rayleigh quotient tending to zero, but still one
zero matrix vertex. Thus a pointwise statement must not hide its volume price.

**Repair delivered.** Apply an ordinary, unmarked conjugation Poincare
inequality to the positive Gram field `S_x=X_x^T X_x`. The center signs
disappear exactly. This yields an explicit singular-value lower bound,
provided the total signed energy is small relative to the ordinary gap
and the average matrix size. Alternatively, pay an explicit inventory of
bad vertices. A true `2 x 2 x 2` Wilson slab transport example satisfies
the ordinary gap hypothesis and has a full-rank signed null mode.

**Method source.** Bandeira–Singer–Spielman,
[*A Cheeger Inequality for the Graph Connection Laplacian*](https://arxiv.org/abs/1204.3873v2),
especially the [author-hosted v1](https://web.math.princeton.edu/~amits/publications/1204.3873v1.pdf),
§4 / Lemmas 11–15, uses local Gram control and polar rounding after a
connection-Laplacian relaxation. Its normalization and hypotheses differ
from ours. The statements below are proved directly; they are not attributed
to that paper as existing theorems, and no novelty claim is made. The earlier
SF3 polar perturbation proof is reused with its exact constants.

## 1. Exact objects and the ordinary gap

Let `G=(V,E)` be a finite connected multigraph with `n=|V|`, one chosen
orientation for each edge, positive conductances `w_e`, and transports
`R_e in O(d)`. Parallel edges are distinct. Loops are allowed for algebraic
diagnostics; the actual slab example below has no loops. Assign arbitrary
center signs `tau_e in {+1,-1}`. For real matrix fields `X_x` set

\[
E_\tau(X)=\sum_{e=(x,y)}w_e
  \|X_xR_e-\tau_eR_eX_y\|_F^2,
\qquad
c=\frac1{dn}\sum_x\|X_x\|_F^2>0.
\tag{CR1}
\]

On **symmetric** matrix fields use the ordinary conjugation energy

\[
\mathcal E_{\rm sym}(S)=\sum_{e=(x,y)}w_e
  \|S_xR_e-R_eS_y\|_F^2.
\]

The input is a proved number `gamma>0` such that, for every symmetric `S`,

\[
\mathcal E_{\rm sym}(S)\ge
\gamma\sum_x\|S_x-\bar s I\|_F^2,
\qquad
\bar s=\frac1{dn}\sum_x\operatorname{tr}S_x.
\tag{CR2}
\]

Thus the kernel is exactly the single global scalar field. The condition
includes both nonconstant scalar fields and traceless symmetric fields.
A gap only on a chosen traceless sector while ignoring nonconstant traces
does not establish CR2. On a finite connected graph, the kernel condition
alone guarantees some positive `gamma`, but gives no useful uniform value.

At one root the kernel condition is equivalent to saying that the only
symmetric matrices commuting with **all** based holonomies are scalars:
parallel transport determines the field elsewhere. Contractible loops must
be included when the connection is not flat. This is a finite geometric
condition, not a spectral-gap assumption on the interacting Yang–Mills
Hamiltonian or its Gibbs diffusion.

## 2. The sign-free Gram transfer

Put `S_x=X_x^T X_x`, `M=max_x ||X_x||_op`, and
`D_e=X_xR_e-tau_e R_eX_y`. For `A=X_xR_e`, `B=tau_e R_eX_y`,

\[
A^TA-B^TB=R_e^TS_xR_e-S_y
        =A^T(A-B)+(A-B)^TB.
\]

Consequently,

\[
\mathcal E_{\rm sym}(S)
\le\sum_e w_e
 (\|X_x\|_{\rm op}+\|X_y\|_{\rm op})^2\|D_e\|_F^2
\le 4M^2 E_\tau(X).
\tag{CR3}
\]

There is no absolute-value or independence loss involving `tau`: its square
is one in `B^T B`. Since `bar s=c`, CR2 gives

\[
\sum_x\|X_x^TX_x-cI\|_F^2
\le\frac{4M^2 E_\tau(X)}{\gamma}.
\tag{CR4}
\]

The same argument can be run with the left Gram field. The right Gram
field already suffices for the claimed rank conclusion.

## 3. Remove the unknown maximum and certify every rank

Write `r=sqrt(E_tau/gamma)`. At a vertex attaining `M`, CR4 implies

\[
M^2\le c+2Mr,
\qquad
M\le r+\sqrt{c+r^2}.
\tag{CR5}
\]

At every vertex,

\[
\boxed{\sigma_{\min}(X_x)^2\ge
  \mu(c,r):=c-2r\bigl(r+\sqrt{c+r^2}\bigr).}
\tag{CR6}
\]

The proof uses `||S_x-cI||_op <= ||S_x-cI||_F <= 2Mr`;
it does not assume that the operator norm is bounded by the average norm.
The explicit criterion

\[
\boxed{E_\tau(X)<\gamma c/8}
\tag{CR7}
\]

is equivalent to `mu(c,r)>0`. Indeed, with `t=r/sqrt(c)`, positivity is
`2t^2+2t sqrt(1+t^2)<1`; the unique nonnegative equality point has
`t^2=1/8`. This is the threshold of the displayed bound, not a claim
of an optimal rank theorem.

In particular, a nonzero exact signed parallel field under CR2 satisfies
`X_x^T X_x=cI` at every vertex. Thus it is a constant-size orthogonal
field. This explains why an ordinary conjugation gap can coexist with a
signed null mode: the ordinary condition controls its Gram matrix, while
the sign character can still be implemented by an invertible intertwiner.

### Polar comparison, with all weights retained

Let `Q_x=polar(X_x)` and suppose CR7 holds. For action strengths `J_e>=0`,
the finite SF3 perturbation inequality gives

\[
\begin{aligned}
C_{\rm pol}
&\le\sum_e
 \frac{2J_e\|D_e\|_F}{\sigma_{\min}(X_x)+\sigma_{\min}(X_y)}\\
&\le\boxed{
 \sqrt{\sum_e J_e^2/w_e}\,
 \sqrt{\frac{E_\tau(X)}{\mu(c,r)}}}.
\end{aligned}
\tag{CR8}
\]

The signs and physical action strengths have not been absorbed into the
ordinary gap. For the Wilson slab one can choose `w_e=1`, `J_e=beta`.
If additional fields are present, retain SF3's conditions
`X_x h_x=X_x^T h_x=h_x`, which make the polar factors fix those fields;
the actual SF1 private slab has no such fields.

### Normalization and volume are not free

For the usual Rayleigh quotient

\[
\lambda_\tau(X)=\frac{E_\tau(X)}{\sum_x\|X_x\|_F^2},
\quad
\frac{E_\tau(X)}{\gamma c}
=\frac{dn\lambda_\tau(X)}{\gamma}.
\tag{CR9}
\]

CR7 therefore requires `dn lambda_tau/gamma < 1/8`. Dropping `dn`
is false even when the ordinary gap is bounded below uniformly; see §6.
Rescaling all conductances changes `E_tau` and `gamma` together, while
the weighted expression CR8 remains invariant. For vertex masses `m_x>0`,
replace `c` by the mass average and use
`r=sqrt(E_tau/(gamma min_x m_x))` for this simple pointwise argument.
No volume-independent local Green-function improvement is asserted.

## 4. A paid bad-vertex variant

The all-vertex criterion can be too costly. There is a finite alternative
that keeps its exceptional vertices rather than declaring them absent.
Let

\[
B_X=\sum_e w_e
(\|X_x\|_{\rm op}+\|X_y\|_{\rm op})^2\|D_e\|_F^2.
\]

Choose `0<theta<1` and call a vertex bad when
`sigma_min(X_x)^2 < (1-theta)c`. By CR2–CR3,

\[
|\mathrm{Bad}|\le B_X/(\gamma\theta^2c^2).
\tag{CR10}
\]

Round good vertices by their polar factors and set `Q_x=I` on bad vertices.
Edges with two good ends use the polar bound; every other edge has defect
at most two. Hence

\[
\boxed{
C\le
\sqrt{\sum_{e:\,x,y\notin\mathrm{Bad}}J_e^2/w_e}
\sqrt{\frac{E_\tau(X)}{(1-\theta)c}}
 +2\sum_{e:\,\{x,y\}\cap\mathrm{Bad}\ne\varnothing}J_e.}
\tag{CR11}
\]

For a loop use the ordinary incident-edge sum once; a safe further bound
is `2 max_x(sum_{e incident x} J_e) |Bad|`. Any computable operator-norm
upper bounds can replace the norms in `B_X`. This is a deterministic local
inventory. Its distribution must still be estimated under the **same**
actual common Wilson boundary law; there is no independent bad-site model.

## 5. Exact SU(2) transport certificates

Identify `R^4` with quaternions, and let `L_a(v)=av`, `R_b(v)=vb`.
For `a,b in {i,j,k}` the nine matrices `L_a R_b` are symmetric,
traceless and pairwise Frobenius orthogonal, with squared norm four.
Together with `I`, they form a basis of real symmetric `4 x 4` matrices.

### 5.1 Four holonomies: exact gap 8

On a one-vertex four-loop diagnostic take transports
`L_i,L_j,R_i,R_j`, all conductance one. Conjugation changes a basis
`L_aR_b` by signs. Its ordinary energy eigenvalue is four times the
number of sign changes. The nine eigenvalues are

\[
8,8,12,8,8,12,12,12,16,
\]

and the scalar eigenvalue is zero. Thus `gamma=8` exactly. This is a
holonomy diagnostic, not a fixed-one-vertex mass-gap argument.

### 5.2 Actual period-two slab: rational gap at least 3/5

Use transverse coordinates `(x0,x1,x3) in {0,1}^3`, with all 24 positive
direction edges retained as distinct cells. Put `tau=-1` precisely on
direction-3 edges based at `x3=1`. Assign transports as follows:

| Edges | Transport |
|---|---|
| direction 0, based at `(1,0,0)` | `L_i` |
| direction 1, based at `(0,1,0)` | `R_i` |
| direction 3, based at `(1,0,1)` | `R_j` |
| other direction-3 wrap edges | `L_j` |
| all remaining edges | `I` |

These are genuine SF1 transports. `L_a` is obtained with frozen boundary
links `(B,A)=(a,1)`, and `R_b` with `(B,A)=(1,-b)` since `b^{-1}=-b`.
The two boundary layers are distinct when `N2>=2`, so their positive links
can be assigned independently. No flatness of the full frozen connection
is assumed; arbitrary other retained links complete an actual finite
Wilson configuration.

In the above symmetric basis the ordinary operator separates into ten
`8 x 8` integer signed graph Laplacians. The scalar one has spectrum
`0,4,4,4,8,8,8,12`. For each of the other nine, the supplied program
proves `L-(3/5)I` positive definite by an exact `Fraction` LDL decomposition
and saves all positive pivots. Therefore CR2 holds with

\[
\boxed{\gamma\ge3/5.}
\tag{CR12}
\]

At the same time the constant field

\[
Q=L_iR_i=\operatorname{diag}(-1,-1,1,1)
\]

commutes with `L_i,R_i`, anticommutes with `L_j,R_j`, and satisfies
`E_tau(Q)=0`, `c=1`, `Q^TQ=I`. It implements the complete direction-3
magnetic marking. The two partition functions of this conditional slab
are consequently equal for every beta. There is no contradiction with
CR12: `Q` is signed parallel, but its Gram field is precisely `I`.

The executable also perturbs this `Q` by explicit rational matrix fields,
certifies CR4 and CR7 where applicable, and checks positive definiteness
of every `X_x^T X_x-mu_lower I` with rational square-root upper bounds.
It does not estimate the probability of these boundaries in Wilson measure.

## 6. Adversarial controls and the remaining price

**Rank-two SF4 control.** With
`H=diag(I2,R(pi/2))`, `X=diag(0,0,1,-1)` one has `XH=-HX`.
But the nonconstant-in-matrix-space symmetric field
`X^TX-(1/2)I` commutes with `H`; the ordinary condition CR2 has `gamma=0`.
The new hypothesis rejects exactly this shortcut.

**An embedded Abelian control.** If all left and right unit quaternions
lie in `span{1,i}`, their actions preserve the two real planes
`span{1,i}` and `span{j,k}`. The traceless symmetric matrix
`diag(1,1,-1,-1)` is parallel, so CR2 again has `gamma=0` in this
four-dimensional representation. This does not claim that every natural
real two-dimensional U(1) conjugation representation has zero traceless
gap, nor that a finite geometric gap proves confinement.

**Small Rayleigh quotient with one bad vertex.** On `n>=2` vertices give
every complete-graph edge transport `I` and weight `1/n`. At each vertex
attach the four Pauli loops from §5.1. The ordinary symmetric gap is
exactly `min(1,8)=1`. Give the loops the signs implemented by `Q=L_iR_i`
and all intervertex edges sign plus. Set `X=0` at one vertex and `X=Q`
elsewhere. Then

\[
E_\tau=4(n-1)/n,\qquad c=(n-1)/n,
\qquad \lambda_\tau=1/n\longrightarrow0,
\]

yet the selected vertex is singular. Here `E_tau/(gamma c)=4`, so the
correct CR7 does not fire. The test is an abstract finite multigraph
counterexample, not an original-Wilson ensemble claim.

**Ordinary irreducibility is not typicality.** Genericity or the existence
of one Pauli configuration does not supply a lower tail bound on `gamma`.
Nearly reducible actual backgrounds can have arbitrarily small `gamma`.
Nor does a large ordinary gap guarantee that the signed energy is small;
both quantities must be controlled under the source-weighted common law.

**Physical next input.** On the actual coarse slab, construct a measurable
`X` and bound jointly `gamma`, `E_tau/c`, and (if CR11 is used) its bad-edge
inventory, under the exact `Z0+Z1` weighted boundary law. The theorem then
provides a rank certificate before the SF3/SF5 comparison. Refinement,
volume, other electric sectors, and continuum vacuum matching remain unpaid.

## 7. Reproduction and evidence

Run `python -I -B conjugation_rank_checks.py`. It uses Python integers and
`fractions.Fraction` only. `CONJUGATION-RANK-CHECKS.json` records the exact
Pauli basis, loop eigenvalues, actual slab geometry, positive LDL pivots,
signed zero-energy certificate, rational perturbation checks, and the
rank/Abelian/volume countercontrols. Decimal values are not needed for any
acceptance decision. No random Wilson sampling or Lean kernel was run.

# DV2 scoped cold review and late BDR deduplication

2026-12-09. Reviewer: the `boundary_audit` workstream, independently of the
`dressed_vacuum` author, within the same agent team. **Review count: zero new
research events. Verdict: SCOPED PASS; no blocking error found in the claims
specified below.** This is not an external-model audit, interval certificate,
Lean verification, or independent certification of all inherited inputs.

Local shared Git HEAD at review was
`d40e0478e61623c76158b1da538c68f610002103`. This file is an additive review after
the boundary packet was frozen. Its old files and old `SHA256SUMS` are unchanged;
this new review is deliberately not covered by that earlier manifest. The root
final ledger owns late deduplication and supersedes historical event counts in
the frozen subpackets.

## 1. Read scope and exact theorem being accepted

Read [DV2](../dressed_vacuum/DV2-CONNECTED-WILSON-DRESSING-DEPTH.md) in full,
[DV1](../dressed_vacuum/DV1-ACTUAL-COUPLED-VACUUM.md) including its actual
operator and complete-deflation section, the full SK1/SK2 proof in the
[inherited report](../../etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/REPORT.md),
and the newly arrived
[ETD40-BDR report](../../ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md).

The accepted DV2 scope is the connected, contractible, filled `L x L` planar
Wilson square complex with free spatial boundary, all original continuous
SU(2) links and magnetic faces, and the complete physical Gauss space. For each
fixed `L`, first take `beta -> infinity`; only afterwards take a large-`L`
limit of the resulting quantities. The conclusion remains conditional on the
explicitly inherited fixed-graph SK1/SK2 Hilbert–Schmidt theorem. It does not
use the ETD39 full-window curvature input and does not establish the original
four-dimensional refinement-uniform contraction.

## 2. The actual compact seed is paid

Let `V=K^(1/2) M`, `A=V*V`, `G=VV*`. On the physical compact Hilbert space,
`K^(1/2)1=1` and `GV=VA`. Therefore, for every finite beta and integer `n>=1`,

\[
G^n1=VA^{n-1}M1,\qquad
\|G^n1\|^2=\langle M1,A^{2n-1}M1\rangle.
\]

For the normalized `h=M1/||M1||`, the exact formulas in DV2 (2.3) follow:

\[
R_{n,N,\beta}=
\frac{\langle h,A^{2n+N-1}h\rangle}
{\lambda^{N}\langle h,A^{2n-1}h\rangle},\qquad
F_{n,\beta}=
\frac{\lambda^{2n-1}|\langle h,\Omega_A\rangle|^2}
{\langle h,A^{2n-1}h\rangle}.
\]

The overlap formula uses `Omega_G=V Omega_A/sqrt(lambda)`. All powers and the
normalization exponents are correct. It neither applies an Euclidean operator
limit to an unnormalizable constant nor requires a pointwise positive kernel
for the actual Wilson spectral square root.

For completeness, even in the original SK1 chord chart rather than the SK2
face chart, the argument works directly. Its finite-graph magnetic Hessian is
`H>0`, the rescaled magnetic multiplier tends to `exp(-x^T H x/4)`, and the
global bound `V(z)>=c_G sum_j d(z_j,I)^2` supplies an integrable Gaussian for
the normalized seed and its normalization integral. The normalization is a
positive finite Gaussian constant times `beta^(-3b/2)` at squared-norm level.
Whitening `H` then gives the seed used by DV2. Thus no extra assumption about
independent Wilson face variables is needed.

For each fixed `L,n,N`, inherited norm convergence, convergence of the simple
Perron projection, and strong convergence of this normalized seed imply
convergence of every scalar product above. Each limiting denominator is
strictly positive. The integers `n_L,N_L` are fixed while beta tends to infinity
at that particular `L`; their growth in the subsequent limit is legitimate.

## 3. Complete physical quotient and all-mode products

The SK1 proof retains the exact simultaneous root conjugation, acting in the
rescaled chart by the common SO(3) rotation of all mode vectors. The complete
Gaussian kernel has Hermite eigenvalue ratios `prod_j rho_j^(degree_j)`.
Degree one contains only vectors and no physical scalar. The radial degree-two
excitation of a slowest mode is a physical scalar with ratio `rho_11^2`.
Every other nonconstant physical polynomial has degree at least two and ratio
at most this. This verifies the full physical second/Perron ratio, rather than
a selected radial block or an unprojected degree-one ratio.

The trial limit and ground vector are invariant. Their inner products can
therefore be calculated in the full Gaussian coordinate space without changing
them. There are three real color coordinates for each of the `L^2` modes, so
the trial's product exponent is `3/2`. This is not the physical heat trace:
the invariant Hermite multiplicities must not be replaced by an unrestricted
Fock multiplicity in a trace computation. DV2 makes this distinction correctly.

An independent calculation of the one-coordinate Gaussian Gram kernel gives

\[
G_\mu(x,y)\propto e^{-a(x^2+y^2)+bxy},\qquad
a=\frac{\mu+2}{\mu(\mu+4)},\quad
b=\frac4{\mu(\mu+4)}.
\]

Starting with width zero, one exact step transforms a Gaussian width by
`w -> 2a-b^2/(2a+w)`. With
`gamma=2/sqrt(mu(mu+4))` and `epsilon=2 asinh(sqrt(mu)/2)`, its solution is
`w_n=gamma tanh(n epsilon)`. The normalized ground-overlap squared is
`sqrt(1-exp(-4n epsilon))`, and the N-step Rayleigh fraction is
`sqrt((1-exp(-4n epsilon))/(1-exp(-(4n+2N)epsilon)))`.
These give DV2 (3.2)–(3.3) with all modes present. They can be obtained through
the exact A-side scalar products, so this formal Gaussian companion does not
introduce an unproved limit for the original `K^(1/2)` kernel.

DV1's notation is `P_v=I-|v><v|`. The positive spectral bound for the complete
physical `G^N/lambda^N` is

\[
G^N/\lambda^N\preceq q^N I+(1-q^N)|\Omega_G\rangle\langle\Omega_G|.
\]

Compression gives DV2 (3.5). In DV1 section 4 the lower bound by `q` is the
codimension-one min–max principle; its limiting full residual statement is
also consistent. No discarded modes are required for either inequality.

## 4. The uniform cold-family constant is valid

For `n=N=ceil((L+1)/2)`, the two elementary bounds used by DV2 give

\[
\epsilon_{jk}\ge\kappa\frac{\sqrt{j^2+k^2}}{L+1},\qquad
\kappa=\sqrt2\operatorname{arsinh}\sqrt2.
\]

Indeed `sin(j pi/(2(L+1)))>=j/(L+1)` and `asinh(z)/z` decreases on
`0<z<=sqrt(2)`. Put `A=2kappa`, `u=exp(-A/sqrt(2))=5-2sqrt(6)`. Then

\[
\sum_{j,k\ge1}e^{-A\sqrt{j^2+k^2}}
\le\sum_{j,k\ge1}u^{j+k}
=\frac{u^2}{(1-u)^2}.
\]

Every logarithmic-product denominator is at least `1-u^2`, giving precisely

\[
B=\frac{3u^2}{2(1-u^2)(1-u)^2},\qquad
F_{L,n}\ge p_0=e^{-B},\qquad R_{L,n,N}\ge p_0,
\quad q_{L,N}^{\rm cold}\le u.
\]

The majorant controls the entire infinite double sum, so it cannot miss a
growing oscillator tail. The final residual upper bound is

\[
\frac{u+(1-u)(1-p_0)}{p_0}
=0.120341432135\ldots<0.13.
\]

The strict decimal target has a rational proof. Squaring verifies
`2449/1000 < sqrt(6)`, so `u<51/500`. The displayed positive rational expression
for B is increasing in u. Exact fraction arithmetic gives

\[
B(51/500)=\frac{975375000}{49875885799}<\frac1{50},
\]

and hence `p_0>49/50`. The residual is therefore strictly less than

\[
\frac{51/500+(449/500)(1/50)}{49/50}
=\frac{2999}{24500}<\frac{123}{1000}<\frac{13}{100}.
\]

The decimal evaluation is supplementary. Neither the strict 0.13 target nor
the tail sum depends on floating-point evidence.

## 5. Limit order, failure regime, and unproved extensions

The theorem supports

\[
\sup_L\limsup_{\beta\to\infty}
\frac{\|P_{v_{n_L,\beta}}G_\beta^{N_L}P_{v_{n_L,\beta}}\|}
{\langle v_{n_L,\beta},G_\beta^{N_L}v_{n_L,\beta}\rangle}<0.13.
\]

It follows that each fixed L has some finite threshold `beta_0(L)`. It does
not bound that threshold, exchange supremum and limit, or imply anything on
`beta~log L`. The fixed-graph Perron root and the domination constants may
depend strongly on L; a future quantitative joint limit must pay this.

For subdiameter dressing, the soft mode has
`epsilon_11~pi sqrt(2)/(L+1)`. If `n_L/(L+1)->0` but
`N_L/(L+1)->tau>0`, its factor alone forces both F and R to zero. The exact
positive-operator compression lower bound `lambda_0(H)-<v,Hv>` then yields
divergence of the trial certificate, although the true cold-family
`N_L`-step ratio tends to `exp(-2tau pi sqrt(2))<1`. This is a failure of the
specified trial depth, not evidence that the propagator lacks that reserve.

The positive-depth infinite product is summably dominated by the same mode
bound for every fixed positive depth/diameter ratio. In physical units its
reserve depends on propagation time divided by side length; it cannot be
turned into a volume-independent mass. The U(1) control works with product
exponent `1/2` and a degree-one physical ratio. Topological spectators are
excluded by the contractible disk assumption. These are correctly retained
limitations in DV2, not blockers within its stated scope.

## 6. Late BDR overlap and counting recommendation

The newly arrived BDR was read for exact overlap, not certified in its entirety
by this review.

| Earlier local item | Incoming overlap | Final counting recommendation |
|---|---|---|
| BA2 representation entropy and raw Schmidt-rank obstruction | BDR-R1 has the same original-edge Schur singlet repetition, thermal marginal occupation, and top-R argument; BDR-R2 further strengthens the growing two-plane rank exponent. | Retain the frozen proof and checks as an independent derivation; **zero new credit** in the final ledger. |
| DV1 coupled shared-edge trial and its Gram transfer | BDR-R3 writes the identical relative-holonomy trial with the same `d_3,d_5` coefficients, proves its actual cold Perron reserve, and transfers it through `K^(1/2)M`. | **Zero new DV1 credit** conservatively. Its explicitly paid deflation and one-step comparison remain useful verification, not a new counted event. |
| BA1 inverse-deficit admission bound | BDR-R2 uses a forest of `s-2` actual witness faces, a joint cap event, and a source/event splitting bound with an additive epsilon. BA1 proves a weighted inverse-summed-deficit form and a direct `theta^(-1) beta^(-1) D_S^(2/(3b))` bound for separated witnesses. | The concrete inverse-form improvement remains distinct; do not claim BA1 supersedes BDR's stronger geometry or raw rank exponent. General joint-capacity motivation is shared. |
| DV2 connected rectangle dressing depth | BDR-R4 concerns copies of a filled theta graph joined at their root, with no cross-cell magnetic faces, and local power filtering at logarithmic depth in cell count. DV2 retains every face in a connected rectangle, uses its soft collective mode, and proves the diameter-order full-mode bound above. | No duplicate of the actual DV2 geometric depth result was found in BDR. General power filtering and Gaussian algebra remain inherited/credited. |

BA3's full original-orbit magnetic block, vector coherence decomposition, and
uniform charge-label anti-concentration are not proved in BDR. This statement
is limited to the BDR text read here; the root owns the broader PKR intake and
overall priority/counting decision. The review itself contributes zero events.

## 7. Review diagnostics and provenance

Executed a separate transient Python check using only the standard `fractions`
and `math` modules, without importing the author's code. Exact checks verified
the rational inequalities above. An independent Gaussian-kernel recurrence at
seven variances (`0.002,0.1,1,3,4,5,7.9`) and eleven steps each verified 77
width/overlap identities to a floating tolerance `1e-10`. Exit code was 0.
The algebraic derivation, not these 77 evaluations, supports the formulas.
This review did not rerun finite-beta continuous multi-face spectra, did not
produce a new interval bound, and did not amend a frozen verification log.

Reviewed bytes, SHA256:

| Source | SHA256 |
|---|---|
| DV2 | `830a59e9e3396afbc533a624078d6e72ee03c306860588f67454b1cf41ada418` |
| DV1 | `a25d35f05678d81cb578050e8d025fbbf8cff5541674747193066e5b0dad1351` |
| SK report | `6ab9e9ecf3ca7f5a2be38d38e12e1a85ce52ce723fa001590058571a413e84e1` |
| BDR | `bde7bc1cc3e9f5abc431d0c3608a9db499fa5c6fa7e130b5a5daf67741be34cb` |
| Frozen boundary SHA256SUMS | `53b0bff0e959e5e87b385f71558729a9ae4f27ac1f24c912cbc6afb01ab4b334` |

**Disposition:** scoped pass for the actual finite-depth seed, fixed-graph
all-source inheritance, physical quotient, all-mode products, rational
`<0.13` constant, and stated sequential limits. No blocking correction is
requested. A growing four-dimensional or joint-refinement claim would require
new estimates and is not covered by this pass.

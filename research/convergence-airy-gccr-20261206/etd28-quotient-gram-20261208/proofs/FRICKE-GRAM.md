# ETD28 source-distilled control: non-Abelian content of the staple Gram matrix

2026-12-08. Author: task agent `literature_topology`; independent analytical derivation in the current parent session. Baseline: supplied ETD27 at 09a6e00cb4e0a00bf80f17fb86662e703b468a88, read from the parent's source cache. These finite identities are PROVED-DRAFT. Their exact rational regression is separate evidence. They do not bound a Wilson probability, band occupation rate, signed product, or physical spectral gap.

## Trigger, source and return

The ETD27 bound `0 <= R_e <= min(8,8D_e)` is gauge invariant, but both its right side and the single-star integral depend on scalar combinations of the six staples. A proposed non-Abelian contraction criterion based only on these local scalars needs a control separating noncommuting relative staples from an embedded commuting configuration. The following construction shows that those scalar summaries cannot do so. It also gives an exact replacement diagnostic in the *full* Gram matrix.

Primary source actually read: William M. Goldman, *An exposition of results of Fricke and Vogt*, arXiv:math/0402103v2 (25 September 2005), Section 1.2, equation (5), and Section 1.3, equation (8), printed pp. 3 and 5. The source proves

`tr(XY)+tr(XY^{-1})=tr(X)tr(Y)`

and

`tr([X,Y])=x^2+y^2+z^2-xyz-2`, where `x=tr(X), y=tr(Y), z=tr(XY)`.

Version-pinned primary URL: https://arxiv.org/pdf/math/0402103v2 . Current PDF was read at https://arxiv.org/pdf/math/0402103 . SciSpace discovery record: `an-exposition-of-results-of-fricke-58i109b7yf`, https://scispace.com/papers/an-exposition-of-results-of-fricke-58i109b7yf . SciSpace lists the original 2004 title; the actual inspected v2 is the expanded Fricke-and-Vogt version. No claim of an original new trace identity is made here: our adaptation is the precise ETD27 staple-Gram identity and paired-background control below.

## FG1: exact Gram–commutator identity

Let the corrected staples be unit quaternions `v_1,...,v_6 in S^3`. Their positive-definite inner product is `v_i dot v_j = Re(v_i^{-1}v_j) = (1/2)Tr(v_i^{-1}v_j)`. For three indices define `G_ijk=(v_p dot v_q)_{p,q in {i,j,k}}`. Set `a=v_i^{-1}v_j`, `b=v_i^{-1}v_k`, and `[a,b]=aba^{-1}b^{-1}`. Then

`1 - (1/2)Tr([a,b]) = 2 det G_ijk`.

Proof. Left multiply all three vectors by `v_i^{-1}`. This preserves the Gram matrix and gives `1,a,b`. Write `a=(a_0,A)` and `b=(b_0,B)` with real three-vectors `A,B`. If `x=v_i dot v_j`, `y=v_i dot v_k`, `z=v_j dot v_k`, then `a_0=x`, `b_0=y`, `A dot B=z-xy`. Hence

`det G_ijk = (1-x^2)(1-y^2)-(z-xy)^2 = |A cross B|^2`.

Quaternion multiplication gives `Re([a,b])=1-2|A cross B|^2`. Alternatively insert `tr a=2x`, `tr b=2y`, `tr(ab)=4xy-2z` in Goldman's equation (8). Either route yields the formula without an approximation.

Consequently each determinant lies in `[0,1]`, and it vanishes exactly when the two relative staples commute. This statement is special to the unitary SU(2) restriction: for general SL(2,C), trace 2 of a commutator need not mean the commutator is the identity.

### Gauge and lift behavior

All staples of the same oriented link transform by one two-sided action `v_j -> g_L v_j g_R^{-1}`. Then `v_i^{-1}v_j -> g_R(v_i^{-1}v_j)g_R^{-1}`, so the commutator trace is gauge invariant. Equivalently the two-sided action is orthogonal on R^4 and preserves the Gram matrix.

Independent central sign changes `v_j -> epsilon_j v_j` act on `G_ijk` by conjugation with a diagonal sign matrix, preserving its determinant; they only multiply `a,b` by central signs and leave their commutator unchanged. Thus this non-Abelian diagnostic is also insensitive to arbitrary choices of SU(2) lifts of the staple projective data. This lift invariance is stronger than the ordinary gauge invariance of the scalar `D_e` for *corrected* staples; it does not authorize dropping actual twist labels from the Wilson action.

## FG2: exact local commuting criterion

Define

`N_e = sum_{1<=i<j<k<=6} det G_ijk >= 0`.

Then the following are equivalent:

1. `N_e=0`.
2. The real span of the six quaternions has dimension at most 2.
3. All relative quaternions `v_1^{-1}v_j` belong to a single common U(1) subgroup of SU(2).

Proof. A Gram determinant is the squared volume of its three vectors. All 3-vector volumes vanish iff every triple is linearly dependent, which is equivalent to rank at most 2. Left multiplying the span by `v_1^{-1}` preserves dimension and places the real scalar `1` in it. A real subspace of dimension at most 2 containing `1` has imaginary directions of dimension at most one. Its unit vectors therefore lie in `{cos(theta)+n sin(theta):theta real}` for one fixed imaginary unit `n`; in the rank-one case all are `+/-1` and any `n` works. The converse is immediate.

This is a local Abelianity test for the six corrected staple paths. It does not assert that an entire lattice connection is reducible to U(1), since neighboring links can have incompatible local axes and nontrivial transports.

## FG3: identical ETD27 scalar data, different non-Abelian content

Fix `0<theta<pi` and distinct orthogonal imaginary units `i,j`. Put `c=cos(theta)`, `t=sin(theta)`, `a=c+i t`. Compare two legitimate frozen single-star backgrounds:

* Commuting: `(v_1,...,v_6)=(1,1,a,a^{-1},a,a^{-1})`.
* Noncommuting: `(v_1,...,v_6)=(1,1,a,a^{-1},b,b^{-1})`, `b=c+j t`.

In both, the longitudinal sum is `v_1+v_2=2`, and the transverse sum is `v_3+...+v_6=4c`. Therefore for *every* `beta,lambda>=0`,

`H=(2 beta+4 lambda c) 1`, `h=|2 beta+4 lambda c|`, `L=2 beta+4 lambda`.

The exact continuous SU(2) single-link Haar integral `F_0(h)`, normalized action `psi=log F_0(L)-log F_0(h)`, residual `R=partial_lambda psi`, and every derivative of this two-parameter local factor agree. At a zero of `H`, derivatives are interpreted through analytic `F_0`, as in ETD27.

The total mismatch also agrees, since the identity for six unit vectors is

`D=sum_{p<q}(1-v_p dot v_q)=18-(1/2)|sum_p v_p|^2`.

It is `18-(1/2)(2+4c)^2` in both backgrounds. Nevertheless `det G_135=0` in the commuting background and `det G_135=t^4>0` in the noncommuting background. Thus the full Gram matrices differ and the commutator diagnostic detects the difference exactly.

For an entirely rational example take `c=3/5`, `t=4/5`. The common mismatch is `D=208/25`; the noncommuting triple determinant is `256/625` and its commutator half-trace is `113/625`. At `theta=pi/2`, the common `D=16`, while the noncommuting commutator is `-1`.

### Admissibility inside the original lattice

The six staples of an isolated link can be chosen independently by setting all orthogonal edges of its six incident faces to the identity and assigning their six distinct opposite parallel links. On periods at least 4 these opposite links are distinct. Depending on orientation assign a quaternion or its inverse. This realizes the displayed two stars as actual external Wilson-link configurations, with the rest of the original action retained. Other plaquettes need not be flat. This is a deterministic local control and gives no lower bound on the Gibbs probability of either background.

The comparison remains within an SU(2) Haar integral in both cases. It does **not** identify the SU(2) Haar integral with a U(1) Haar integral or replace the actual Wilson law by an Abelian one.

## FG4: small local mismatch is not the same as non-Abelian content

For fixed `x_j in R^3`, write `v_j(beta)=(sqrt(1-|x_j|^2/beta), x_j/sqrt(beta))`. Let beta tend to infinity so these vectors are defined. Then

`D = (1/(2 beta)) sum_{i<j}|x_i-x_j|^2 + O(beta^-2)`

whereas

`det G_ijk = beta^-2 |(x_j-x_i) cross (x_k-x_i)|^2 + O(beta^-3)`.

For the second equation, use FG1: the imaginary parts of `v_i^{-1}v_j` and `v_i^{-1}v_k` are `(x_j-x_i)/sqrt(beta) - (x_i cross x_j)/beta + O(beta^-3/2)` and the analogous expression. Their leading cross product is of order beta^-1. Its nominal beta^-3/2 correction is orthogonal to that leading cross product (it is a sum of vectors in the plane spanned by the two leading differences), so its squared norm has no beta^-5/2 term. Equivalently the Gram entries are analytic in 1/beta and the determinant starts at order beta^-2, which immediately gives the displayed integer-power remainder.

This diagnostic separates commuting and noncommuting tangent directions. Neither its smallness nor positivity proves any contraction. The physical gate must still control actual joint band responses with all source weights, sector normalization and retained geometry.

## Consequence for routing

The exact ETD27 signed response identities survive. What is ruled out is promoting the local bounds on `R_e` or the scalar `D_e` alone into evidence of a specifically non-Abelian mechanism. A candidate proof may use full Gram minors, transported commutators, or multi-star correlations, but must then prove a new real-Wilson estimate relating those quantities to the signed band product. No such probability or spectral estimate is proved in this note.

## Verification scope

`fricke_gram_checks.py` evaluates the commutator identity on rational unit quaternions using `fractions.Fraction`, checks two-sided gauge covariance and independent central signs, and checks the exact paired-background equality and rank diagnostics. This is an exact finite algebra regression, not a formal theorem-prover run, Wilson simulation or continuum certificate.

# SO1 — Pointwise interior-frame control in the true two-endpoint bridge

2026-12-09; baseline `22df1319d068a766aaba15e5e0357a74a13317a3`.
Status **PROVED-DRAFT; ZERO NEW EVENT AFTER CONCURRENT INTAKE**. The
pointwise actual bridge insertion and conditional multipatch product
overlap concurrent ETD38 GI2, itself retained there as a zero-credit
adapter to SN3. The endpoint-source Gram consequence below is a useful
corollary, not a separate new event. See `CONCURRENT-INTEGRATION.md`.

## Actual law

Use ETD38's actual isotropic spatial transfer `A=M P_G K_beta M`, retaining
all original spatial magnetic plaquettes, complete Gauss projection and
all electric sectors. At finite lattice size and beta>0 its kernel is
strictly positive. For N>=2, the path-integral definition of `A^N(x,y)`
includes N-1 internal original spatial slices and the temporal gauge
variables implementing P_G at every step. A legal temporal-gauge version
can be used, provided endpoint gauge integrals remain. No replacement of
the Gauss kernel by a raw kernel at fixed endpoints is made.

Fix both endpoints x,y. The normalized positive bridge has density equal
to the full N-step integrand divided by `A^N(x,y)`. Every internal spatial
slice carries `M^2`, and every internal spatial link belongs to four
spatial plaquettes and two temporal plaquettes. A static center twist,
if admitted, merely changes signs of its staple quaternions; it does not
increase the field bound below. The primary stated geometry is untwisted
and unpinned; a changed boundary problem must retain its own transfer.

Choose four rooted original spatial plaquette holonomies at one strictly
internal time m, 1<=m<=N-1. Each has one private original spatial link.
No original Wilson plaquette contains two chosen private links. Stems and
the other three marked holonomies avoid each private link. This is exactly
the inherited TG4 geometry, not a declaration that arbitrary loops have
independent variables. Conditional on all other original links and the
temporal gauge variables, a rooted holonomy is `L_i u_i^(±1) R_i` with
fixed SU2 factors. Multiplication/inversion preserve Haar, and this is a
bijection in each own private variable. It sends its linear quaternion
action to another linear field of the same norm.

The full conditional density is therefore the genuine product

\[
 \prod_{i=1}^4 e^{H_i\cdot u_i}/F_0(|H_i|),
 \qquad |H_i|\le6\beta.
 \tag{SO1.1}
\]

Only this conditional density factors. The exterior, temporal gauge
variables, endpoints, replicas and different eventual bands remain under
their full actual interacting law. All conditional normalizers are kept.

## Pointwise bridge insertion and complete endpoint-source matrices

Let `w=lambda_min(sum_i(I-Ad A_i)(I-Ad A_i)^T)^(-1)` be the one-copy TG4
frame inverse. Its inherited product-vMF theorem gives, for 0<p<2,

\[
 C_{p,\beta}=J_p[32(1+6\beta)]^p,
 \quad J_p=\int_0^1\int_0^1(u+v)^{-p}du\,dv,
 \qquad \mathbb E[w^p\mid\text{full exterior}]\le C_{p,\beta}.
\]

Integrate the actual exterior AFTER this inequality. For every x,y,

\[
 \boxed{[A^m M_{w^p} A^{N-m}](x,y)
       \le C_{p,\beta} A^N(x,y).}
 \tag{SO1.2}
\]

This is a pointwise kernel comparison, stronger than merely a one-slice
quadratic form `P M_w P <= C I`. It pays both endpoint conditions without
dividing by a rare source's mass. Truncation defines the insertion for an
unbounded w. Strict positivity makes the bridge normalizer nonzero.

Let `dnu(x,y)` be ANY positive endpoint measure for which the following
integrals exist. It may contain the actual Perron factors, a legal cap
with its own true marginal, electric/class scalars, or the other replica.
For arbitrary complex endpoint source functions `F_1,...,F_d`, define

\[
 G_{ab}=\int A^N(x,y)\overline{F_a(x,y)}F_b(x,y)d\nu,
 \quad G^{(w)}_{ab}=\int[A^m M_{w^p}A^{N-m}](x,y)
             \overline{F_a(x,y)}F_b(x,y)d\nu.
\]

Then

\[
 \boxed{0\preceq G^{(w)}\preceq C_{p,\beta}G.}
 \tag{SO1.3}
\]

Indeed apply (SO1.2) to the nonnegative absolute square of every complete
source superposition. In particular `ker G subset ker G^(w)`, and after
quotienting this nullspace the relative Gram norm is at most C, with NO
minimum-eigenvalue/condition-number price. This permits pointwise products
of endpoint sources and their interference, since both endpoints are
retained exterior data here. A source evaluated at an integrated private
interior link is outside this endpoint-only assertion.

The same construction works within either matching component of ETD38
R1's positive two-copy law. Apply the pointwise bound before summing the
two actual matching labels. It therefore dominates the corresponding
complete endpoint-source matrix in that exact matching law. It does not
alter its matching prior, replace it by equal posterior masses, or alter
its Perron normalization.

## Many interior patches, with their real dependence retained

Take r legal patches such that all of their private spacetime links are
pairwise noncofacial in the FULL four-dimensional bridge, and every
holonomy/stem uses only its own private link plus the common exterior.
Conditioning on that exterior makes the patch-private variables disjoint
products. They need not be independent after the exterior is integrated.

For `R>0`, let `I_j=1_{w_j>R}` and
`q=min(1,C_{p,beta}/R^p)`. For any fixed nonnegative t,

\[
 \mathbb E[\exp(t\sum_{j=1}^r I_j)\mid x,y]
 \le(1-q+q e^t)^r.
 \tag{SO1.4}
\]

The same bound holds with ANY normalized endpoint-source absolute-square
weight, by the pointwise conditional argument. Hence for q<alpha<1,

\[
 \Pr(\sum I_j\ge\alpha r\mid\text{endpoint source})
 \le\exp[-r D_{\rm Bern}(\alpha\Vert q)].
 \tag{SO1.5}
\]

This proves occupation of interior adjoint-frame geometry under the exact
two-endpoint source law, not independent original bands. For example,
setting R so q=1/4 yields exponentially many good patches in r. The
explicit value of C is conservative and depends on beta; no beta-free
pointwise curvature claim is made. Source-Gram forms of (SO1.4–5) follow
by applying the inequalities to every superposition, not by a union bound
over a chosen source basis.

## What this repairs, and what it does not

The previous restriction on arbitrary joint endpoint-source Grams is
removed FOR THESE INTERIOR INSERTIONS. The actual transported posterior
Gram of SMA20 PM2 involves `D^k J_k`, whose geometric or sign relation to
these interior frame weights is not yet proved. Thus (SO1.3) is a legal
input to that gate, not a numerical bound on its J_k. An endpoint frame
cannot simply be renamed an interior frame: boundary configurations can
have exactly commuting anchors and infinite boundary inverse even when
all interior moments are finite. Any transport/alignment comparison must
be proved with its own temporal curvature/source price. SO3 instead
controls a genuinely relative interior/replica frame uniformly over its
alignment, without asserting such a boundary identification.

There is also no source-displacement price for a flow that acts only on
these interior variables: endpoint sources are unchanged exactly. Its
Wilson action/Jacobian and its ability to change the target matching sign
remain separate. SO2 records the surviving-loop obstruction to a naive
local deck switch.

## Primary proof read

Léonard, Rœlly and Zambrini, *Reciprocal processes. A measure-theoretical
point of view*, arXiv:1308.0576v2: Proposition 1.8 and Theorem 1.9 with full
proofs, Corollary 1.10, and Theorem 2.13 with proof. The mechanism is
disintegration by both endpoints while retaining the exact bridge
normalizer; endpoint reweighting preserves conditional bridges even when
the resulting path mixture is not Markov. The finite Wilson conditional
calculation and source matrix bounds above are separately proved, not
imported as a Wilson mixing theorem.

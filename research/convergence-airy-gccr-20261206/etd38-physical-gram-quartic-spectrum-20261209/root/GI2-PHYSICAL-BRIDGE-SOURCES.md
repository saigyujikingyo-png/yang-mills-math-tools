# GI2 — unbounded Gram moments for the complete physical low-energy space

**Late concurrent correction:** this independently derived source adapter overlaps ETD38 SN3 at da43e85e6c456b289f5b06a260bd3ed579876578 and contributes zero new events. The proof remains a valid inherited input.

2026-12-09. **PROVED-DRAFT**, actual finite4D Wilson transfer, no inverse
vacuum price and no source-degree cutoff. This pays a source-weighted local
geometric observable, not the physical propagation norm.

## Obstacle and proof source

GI1's sources may not touch its private links. Actual physical eigenvectors,
the Perron vector and growing source spans do. Reweighting a conditional
product by their squared modulus is not independent, and a polynomial
approximation in L2 does not control an unbounded inverse. We therefore read
Nonnenmacher, *Introduction to Spectral Theory* (September2023), Section5.4.1
Theorem5.4.1 and proof, plus Section6.4.1 spectral projectors. The mechanism
used is positive-kernel domination followed by a spectral inverse on an
admitted window. No physical dynamics is imported from that general source.

## Actual two-step Wilson bridge

Let `A=M P_G K M` be the actual positive physical one-step transfer on the
full raw spatial SU(2)-link Haar space, with its Gauss-null complement.
Here M is the original spatial magnetic half-weight, every original static
magnetic sign is fixed, and K contains each original temporal Wilson factor.
Common kinetic normalizations are permitted, and lambda0=||A|| uses the same
normalization. All spatial periods are at least4, with period1 at least8
for the four-holonomy patch. Work on the unpinned domain; a pin extension
requires the chosen private links still to be integrated, and is not assumed.

Its strictly positive continuous kernel a satisfies

\[
 (A M_\Phi A)(x,y)=\int a(x,z)\Phi(z)a(z,y)\,dz.       \tag{GI2.1}
\]

Keep the two Gauss averages as their actual independent temporal-link
integrals. At the intermediate slice, `M(z)^2` supplies four spatial
plaquettes per private link and the two kinetic kernels supply two temporal
plaquettes. Condition on endpoints, temporal links and all nonprivate middle
links. Every selected link therefore has exactly its original six-factor
vMF law with h<=6 beta. Noncofacial private links remain conditionally
independent. Neither the endpoint variables nor any source is independently
resampled. GI1 applies with the precise middle-slice geometry.

## Domination lemma with the correct operator order

Suppose a nonnegative gauge-invariant measurable Phi satisfies the uniform
middle-bridge estimate `E[Phi | x,y,temporal/nonprivate data]<=C`. Then

\[
 0\le (A M_\Phi A)(x,y)\le C A^2(x,y)                 \tag{GI2.2}
\]

POINTWISE. It follows that

\[
 \|A M_\Phi A\|\le C\lambda_0^2.                    \tag{GI2.3}
\]

Proof: first truncate Phi. For any complex h,
`|<h,A Phi A h>| <= <|h|,A Phi A |h|> <= C <|h|,A²|h|>
 <= C lambda0² ||h||²`.
Since `A Phi A` is a positive-semidefinite form, this bounds its norm.
Monotone convergence proves the assertion for unbounded Phi. In particular
the sandwich is a bounded operator even if M_Phi is not. We do NOT infer
the generally false form order `A Phi A <= C A²` from pointwise order.

Let `P_theta=1_[theta lambda0,lambda0](A)`,0<theta<=1, including every
physical electric sector and the neutral vacuum complement present in that
window. For every f in its range write f=A h with
`||h||<=||f||/(theta lambda0)`. Therefore

\[
 \boxed{P_\theta M_\Phi P_\theta
       \preceq C\theta^{-2}P_\theta.}                \tag{GI2.4}
\]

This is simultaneous for all linear combinations, including source
interference. No source dimension, pointwise source-density ratio, unknown
inverse vacuum or separate class denominator occurs. For a physical energy
window0<=E<=E_star, take theta=exp(-a E_star); the price is exp(2a E_star).
This is spectral admission, not an assertion that a chosen bare polynomial
already belongs to that window.

## Returned actual estimates

Use Phi=Lambda_q^-p from GI1. For0<p<q-1,

\[
 P_\theta\Lambda_q^{-p}P_\theta
 \preceq\theta^{-2}q^{p/(q-1)}C_\beta^p
       \frac{q-1}{q-1-p}P_\theta.                   \tag{GI2.5}
\]

For q=4 the actual full-source second inverse moment is bounded by
`3*4^(2/3) theta^-2 C_beta²`. The normalized Perron vacuum is included with
theta=1. After the exact vacuum-Doob unitary `g -> Omega g`, the same estimate
holds in L2(Omega² Haar) for the corresponding complete physical window.

For a finite family of physical sources f_a in that window, let
`B_ab=<f_a,f_b>` and `H_ab=<f_a,Phi f_b>`. Then `H<=C theta^-2 B`, including
all off-diagonal terms and null-source removal. This finite-matrix statement
is a consequence, not an additional research event.

If several disjoint patches have a union of noncofacial private links and
every frozen stem avoids that union, their conditional inverse moments
multiply. Formula(GI2.4) then pays theta^-2 ONCE for their entire product,
not once per patch. This does not assert independence under the sourced law.

The scalar first-moment TG4 constant, sharp tail and moment threshold are
retained. For p>=q-1 the finite-volume strictly positive vacuum itself has
infinite moment by GI1. Thus increasing the allowed inverse power needs
additional genuine holonomies, not a stronger source estimate.

## Controls and remaining gate

The underlying domination lemma is group blind; its positive Gram inverse
input is specifically SU(2) and fails for the U(1) adjoint action. A nonlocal
source cap may be used only through an actual admitted spectral subspace or
a new paid estimate. This argument does not bound the signed posterior
matrix, neutral physical norm, physical center-gluing loss or vacuum density
pointwise. Those obligations remain OPEN.

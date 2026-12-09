# Scoped adversarial review of source-occupation L1 and L3

2026-12-09. Reviewer: sibling agent `physical_time`, same model family;
this is not an external-model or human review. Reviewed the current
source-occupation contract, L1, L3 and the inherited full MC1 proof.
The ETD36 selected-edge tail is treated as an explicitly inherited
input, not independently reproved in this review. This review adds
zero ETD-event credit.

**Finding: no blocking defect found in the displayed deductions.**
The conclusion is restricted to the stated conditional excess `r_e`.
It does not establish staple alignment, Gram smallness or a mass gap.

## L1 range admission

The projection onto `n_e<=J` commutes with the product kinetic operator
and with every left/right gauge rotation. Thus `P_G K Pi_J` still has
quaternion degree at most J in the selected original edge. The exact
factorization `f_J=A_J A^-1 f=M g_J` retains the spatial Wilson weight
`M^2` in each conditional squared-source integral. Dividing off M before
the norm approximation would have been invalid; L1 does not do that.

On `E_theta`, `||A^-1||<=1/(theta lambda0)`, so the relative ETD36
tail gives the stated source-norm error with no spatial dimension
factor. The exterior-dependent polynomial coefficients remain fixed
when applying MC1. A positive conditional integral inequality survives
integration over the common exterior, including zero polynomial
sections. The final complete-source concentration norm follows by the
Hilbert-space triangle inequality.

For `J=floor(c beta)`, the squared spectral-range error has exponential
rate `2 log(2)c^2/(4+c)` when `log(1/theta)=o(beta)`. The conditional
Chernoff term has rate `delta-4c-4c log(delta/(4c))`, positive for
`0<c<delta/4`. The slower of these rates controls the squared sum.
This verifies the displayed L1.2 scaling and its nonuniformity if
theta becomes too small exponentially in beta.

## L3 angular and radial budget

For product angular degrees `ell_i`, the S3 Haar factors give
`alpha_i=ell_i+1/2`. The substitution `r_i=s omega_i` adds Jacobian
`s^(b-1)`, hence the radial exponent is precisely
`alpha_*=sum ell_i+3b/2-1`. For fixed simplex coordinate omega,
`p(s omega)` has degree no larger than `D-sum ell_i`.

Every logarithmic factor
`alpha_i log(1-s omega_i/(2h_i))` decreases in s. The inherited
Markov-zero comparison therefore shifts the finite-interval radial
zeros left relative to the truncated Gamma weight; enlarging the
interval shifts them right to Laguerre zeros. Endpoint limits may be
handled by the same dominated moment argument as MC1. For the
degree-(n+1) Jacobi matrix,

`largest row sum <=4n+2 alpha_*+2 <=4D+3b`.

Angular sectors are orthogonal under every radial multiplier, and
simplex contributions are positive. Thus the sectorwise bounds can be
integrated without an independence claim about the exterior. Zero
fields can be integrated out first into a positive finite Gram form;
factoring that form into polynomial squares does not increase degree.

For the exponential estimate, freezing the source polynomial and
scaling all nonzero fields by v yields
`E_v[sum r_i(original)] <=(4D+3b)/v`. Integrating this logarithmic
derivative from1-t to1 gives exactly the displayed MGF exponent.
Differentiating a reoptimized source along v would be wrong; L3 fixes
the source as required.

## Joint kinetic cutoff and constants

The Cauchy--Schwarz step uses
`Phi_beta(n)>=n^2/(4 beta+n+2)`. With `s=sum n_e` and
`q=sum Phi_beta(n_e)`, it gives
`s^2<=q[(4 beta+2)b+s]`, and hence the claimed total-degree cutoff.
Gauss averaging preserves that total degree across the entire colour.
Six spatial colours are valid on an even torus: a spatial plaquette
contains either zero links of a selected direction, or two whose
other-coordinate parity differs. Any selected colour subset is
therefore truly conditionally private under the full original action.

For the displayed choice of u and beta threshold, the algebra gives
`D<=b beta delta/16`, `3b<=b beta delta/4`, and `C<=x/2`.
The beta threshold also absorbs `2^(3b/2)` into half of the joint
kinetic exponent. With theta>=1/2, write
`a=(log2)b beta delta^2/8192`. Then `epsilon<=2 exp(-a)`,
`sqrt(q)<=exp(-a)` for0<delta<=8, and
`epsilon+(1+epsilon)sqrt(q)<=5 exp(-a)`.
This is L3.4 with the displayed factor25. The witness-subset union is
a positive multiplication-operator inequality and requires no source
independence.

Finally, splitting the input into `E_theta` and its orthogonal
complement gives the valid bound
`||1_B P^N||^2<=eta+theta^(2N)` by Cauchy--Schwarz on the two input
norms. The stated two-copy union costs at most a factor2. It is an
additive operator error, not a relative error after dividing by an
arbitrarily small propagated source norm.

## Suggested presentation clarification

The proof is sound within these inputs. When promoted, retain the
explicit phrase that `M^2 Haar` is the equal-time conditional used
after spectral admission; it is not an arbitrary finite-period
four-dimensional source-inserted law. Also retain the unpaid term
`4 beta-h_e`: conditional excess can be small in a misaligned static
configuration. Those qualifications prevent a subsequent composition
from silently turning this occupation result into Gram control.

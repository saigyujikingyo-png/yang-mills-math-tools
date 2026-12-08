# H4 — Non-Haar conjugators: the relevant mixing is on the conjugacy sphere

Status: **PROVED-DRAFT** for the stated heat laws and density comparison.
No physical diffusion time, Wilson semigroup or independent-band hypothesis
is inferred.

## Trigger and primary return

H3 still assumes Haar conjugators. Replacing their actual conditional law by
Haar is the unpaid step. Instead of declaring equilibrium, keep finite-time
angular mixing and calculate its exact price.

Primary sources actually read:

- Baudoin–Bonnefont, arXiv:0802.3320v2, Section 2 and Section 3.2, equation
  (3.2) and Lemma 3.3: the Riemannian SU(2) Laplacian and heat kernel. We use
  the Riemannian operator Delta, not the paper's different subelliptic L.
- Alonso-Oran, Chamizo, Martinez and Mas, *Pointwise monotonicity of heat
  kernels*, DOI `10.1007/s13163-021-00417-8`, Theorems 1–2, the maximum-principle
  proof and Corollary 7's spherical harmonic expansion. Their radial
  monotonicity locates the worst antipodal density ratio exactly.

## Normalization and projection

Normalize the SU(2)=unit-S3 Laplacian so that its dimension-n irreducible
matrix coefficients have eigenvalue `-(n^2-1)`. Let P_t start at the identity
with this Riemannian heat law. For a unit imaginary quaternion n, the random
axis `n_t=P_t n P_t^-1` has, with respect to probability area on S2, density

\[
H_t(u)=\sum_{\ell\ge0}(2\ell+1)e^{-4\ell(\ell+1)t}P_\ell(u),
\qquad u=n\cdot n_t.                                     \tag{H4.1}
\]

Here P_l is the Legendre polynomial, not a conjugator. To check the factor 4,
degree-l spherical harmonics transform in the SU(2) representation of
dimension 2l+1; its Casimir is `(2l+1)^2-1=4l(l+1)`. The addition formula
then gives H4.1. This is the sphere heat kernel at time 4t, normalized to
probability area. Its positivity is that of the genuine projected diffusion.

Only the orientation of the conjugated anchor must mix. The irrelevant
rotation around that axis is integrated automatically; no full Haar
approximation for P_t is needed.

## A sharp source-uniform bound at one traceless anchor

Take `Q=n`, so `Re Q=0`. The commutator is `C=n_t(-n)`. Sending C to -C is
exactly the antipodal map `n_t -> -n_t`, on the same translated conjugacy
sphere. For every common nonnegative terminal W of finite nonzero mass,

\[
|b_W|\le c_t,
\quad
\boxed{c_t=
\frac{\sum_{\ell\ge1,\ \ell\ {\rm odd}}(2\ell+1)e^{-4\ell(\ell+1)t}}
{\sum_{\ell\ge0,\ \ell\ {\rm even}}(2\ell+1)e^{-4\ell(\ell+1)t}}<1.}
                                                               \tag{H4.2}
\]

Proof. H_t(u) is positive and strictly increasing in u by the cited spherical
heat-kernel theorem. Hence `H_t(u)/H_t(-u)` is increasing, with maximum at
u=1. The maximum absolute center contrast is
`(H_t(1)-H_t(-1))/(H_t(1)+H_t(-1))`. Using `P_l(+/-1)=(+/-1)^l` proves
H4.2. Concentrating W near the endpoint proves sharpness as a supremum over
the allowed terminal weights. At long time, `c_t~3 exp(-8t)`; at short time
it tends to one. No contraction is obtained at zero angular mixing time.

For a nonzero anchor trace the one-factor support obstruction H2 remains,
even at finite heat time: diffusion on a conjugacy class does not change the
hyperplane `Re(CQ)=Re Q`. Thus H4.2 must not be extended to merely near-zero
trace without the convolution repair in H3.

## Four near-traceless anchors at finite orbital heat time

Put

\[
E_t=\sum_{\ell\ge1}(2\ell+1)e^{-4\ell(\ell+1)t}.
\]

The elementary estimate `|P_l(u)|<=1` gives
`1-E_t<=H_t(u)<=1+E_t`. For four independent finite-time conjugators and the
four fixed anchors of H3, assume E_t<1. Relative to independent uniform axes,
the four-axis input density lies between `(1-E_t)^4` and `(1+E_t)^4`.
These inequalities survive pushforward to the complete ordered commutator
product. Applying the exact odds comparison gives, for arbitrary common W,

\[
\boxed{|b_W|\le
\tanh\bigl(\operatorname{arctanh}c_K(a)+4\operatorname{arctanh}E_t\bigr).}
                                                               \tag{H4.3}
\]

Unequal times t_j replace the last term by `sum_j artanh E_(t_j)`. This is
an explicit paid non-Haar deformation of H3, not a claim that Wilson
conjugators follow heat laws. Additional true conditional correlations and
source dependence still need their own residual comparison.

## An explicit tail budget

After retaining degrees 0 through L, let
`r_L=((2L+5)/(2L+3))*exp(-8t(L+2))`. If r_L<1, the omitted absolute tail is
at most

\[
\frac{(2L+3)e^{-4(L+1)(L+2)t}}{1-r_L}.                    \tag{H4.4}
\]

This follows by bounding consecutive positive summand ratios; both their
rational factor and exponential decrease thereafter. The same budget bounds
each parity tail. Continuous quadrature and truncated evaluations in the
checks use this tail separately from floating arithmetic tolerances.

## Next genuine cost

H4 gives a finite-time law for actual auxiliary angular motion, not for a
Wilson band. H5 returns to the exact Wilson factor rather than identifying
heat time with a number of lattice layers by analogy. It also checks that
random gauge transformations cannot manufacture the relative angular motion
required here.

# Same-team cross-review of NI1–NI2 and the NI4 temporal consequence

2026-12-09. Reviewer: temporal_trial43, different task within the same
active model team. This is neither outside-model audit nor Lean
verification. It adds **zero** ETD events. Reviewed file:
[nonabelian_ir/REPORT.md](../nonabelian_ir/REPORT.md).

## Reviewed scope and conclusion

Read all of sections 1–2 and independently reconstructed their central
algebra, dimensions, normalization and Fourier argument. Also read and
checked the late sections 4.4–4.5, following the temporal agent's shared
suggestion to price the seed Rayleigh quotient before applying Jensen.
No blocking mathematical error was found in these stated scopes. NI1
is original finite-lattice geometry. NI2 remains a harmonic reference,
with no paid comparison to the nonlinear Wilson transfer. NI4 remains
an actual one-site compact graph result conditional on inherited SK7.

## NI1: checks completed by direct derivation

Multiplying the original four plaquette links around
\(U_i(x;t)=e^{tX_i(x)}B_i\) gives
\(D_iX_j-D_jX_i\), with
\(D_iX=\operatorname{Ad}_{B_i}X(x+\hat i)-X(x)\). Commutativity
of these differences proves the displayed Bianchi identity. For a
complex Fourier symbol d, the curl form has spectrum 0, |d|², |d|².
Pairing the charged conjugate colors gives the real dimensions in
the report, not an extra factor of two.

At a noncentral commuting holonomy the neutral zero momentum accounts
for the only three unreduced zero coordinates. The Hessian rank is
6N−2 and the gauge orbit dimension 3N−1, leaving three torons. At a
center, the rank becomes 6N−6 and the gauge orbit dimension 3N−3,
leaving nine coordinates before residual global conjugation and quartic
interaction. The report properly avoids calling these nine independent
physical flat directions. The Weyl sign is simultaneous. No inconsistency
in the center shift or the charged momentum convention was found.

## NI2: sign, multiplicity and uniform scale

Four real charged transverse coordinates contribute half a frequency
each, giving the factor 2 in (2.2). The remaining U(1) stabilizer leaves
the Gaussian ground state invariant. This justifies its zero-point
weight without claiming charged one-particle states are physical.

Differentiating the subordination formula gives
\(1/\sqrt{s(s+4)}\). The angular Bessel integral reproduces this
Laplace transform, and both sides vanish at s=0. The lattice character
sum selects Bessel orders Lw. Combined with the extra I0 from
subordination, it gives precisely the four-Bessel coefficient (2.5).
Its integrand is positive and integrable both at zero and infinity.
Thus the winding coefficients and the center minima have the stated
signs. The zero-frequency value is a continuous energy value, not a
normalizable harmonic ground state; the report explicitly keeps that
distinction.

For the volume estimate, the leading singularity is |q|. In dimension
three, \(\Delta^2|q|=-8\pi\delta_0\). With Fourier normalization
\((2\pi)^{-3}\), its coefficient is −1/π². The fourth derivatives
of the O(|q|³) remainder are O(|q|⁻¹), hence L1 locally. This gives
the uniform \(|\widehat f(m)|\le C|m|^{-4}\) and its leading
coefficient. The exact finite sampling relation
\(c_L(w)=-L^3\widehat f(Lw)\) then yields the stated O(1/L)
bound, and the summability of |w|⁻⁴ on Z³ gives uniform convergence
in theta. The signs, power of L and factor 2/π² agree.

No nonlinear Born–Oppenheimer error is proved by this argument. The
report's explicit restriction to the harmonic normal reference is
essential and sufficient for the claims reviewed here.

## NI4 §§4.4–4.5: actual normalization and depth price

Checked the beta-independent upper bound on the magnetic partition
function by splitting according to the maximal vector radius. For
r1≤1/2, bounded vector-Haar densities and two transverse Gaussian
integrals give \(16/(\sqrt3\pi^3)\beta^{-2}\). For r1≥1/2,
the exact uniform two-coordinate projection of S³ gives at most
12β⁻². Their sum is below 13β⁻² as claimed.

The one-link small-increment probability uses the normalized Wilson
law, including its partition factor. The reported Gaussian upper
bound on that factor and the elementary small-ball lower bound give
a positive uniform p_d. On the original near-commuting tube, each
cross product initially has norm at most 1/(2√β). With d=1/4,
three small link increments keep each cross product at most 1/√β.
The useful inequality is
\(u'\times v'-u\times v=(u'-u)\times v'+u\times(v'-v)\);
it needs no extra product of increment errors. This proves the
displayed original magnetic action bounds and the positive uniform
seed Rayleigh constant c0. Its very small numerical size is harmless
for the stated necessary asymptotic depth, but makes it unsuitable as
a useful practical upper or sufficient depth bound.

Finally, for 0≤A≤I, spectral Jensen gives
\(\langle\phi,A^{2N}\phi\rangle\ge
\langle\phi,A\phi\rangle^{2N}\ge c_0^{2N}\).
Combining it with the inherited-vacuum-moment overlap estimate gives
\(F_N\le C\beta^{-1/10}c_0^{-2N}\), and therefore failure for
N=o(log beta). This is correctly only a necessary lower-depth
obstruction on the one-site graph. No unknown spectral gap or mixing
rate is assumed, and no sufficient preparation result follows.

## Review limitations

This document does not re-prove SK7, audit every NI3 argument, or rerun
the NI numerical checker. Its observations were sent to the NI author
and root before freeze. It does not alter NI's four-event local ledger;
the shared depth consequence is included within NI4, counted once by
its owner and zero by the temporal stream.

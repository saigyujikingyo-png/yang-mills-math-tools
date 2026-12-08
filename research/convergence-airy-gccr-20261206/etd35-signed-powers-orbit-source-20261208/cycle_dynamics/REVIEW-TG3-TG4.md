# Scoped same-model review of TG3–TG4

Reviewer: cycle_dynamics subtask, 2026-12-08.
Reviewed the complete current THERMAL-ADJOINT-SLICES.md, with an independent
reconstruction of TG3 and TG4. This is internal task review, not an outside
model, human referee or formal kernel check. It adds zero ETD events.

## TG3: true two-coordinate density and lower tail

- The projection of probability Haar on S3 onto a real two-plane has density
  1/pi on the unit disk. Conditional on its projected coordinate, the
  remaining two coordinates lie uniformly on a circle. Their exponential
  integral is exactly I0(b sqrt(1-|x|^2)). Thus TG3.1 has both the correct
  reference measure and normalization F0(h).
- The cap substitution u0=1-z, 0<=z<=1/(1+h), gives
  sqrt(2z-z^2)>=sqrt z and exp(-hz)>=exp(-1). Its integral gives exactly
  4/(3 pi e) exp(h)/(1+h)^(3/2).
- The I0 Gaussian upper bound follows from
  1-cos(theta)>=2theta^2/pi^2 and the Gaussian half-line integral,
  combined with I0<=exp(t). The weaker constant sqrt2/sqrt(1+t) is safe.
- In the case b>=h/2, the prefactor after division by F0 is below
  (3 e sqrt2/4) sqrt(4/sqrt3) (1+h), which is below 4.4(1+h).
  In the case b<h/2, the exponent maximum on |x|<=1/2 is at most
  sqrt3 h/2. Using 1-sqrt3/2>=1/8 and
  sqrt(1+h) exp(-h/8)<=2 gives a prefactor below 5.8(1+h).
  The claimed 8(1+h) is therefore conservative in both cases.
- Integrating over a disk of squared radius u<=1/4 gives
  8 pi(1+h)u<=32(1+h)u.
- From the exact anchor eigenvalue, if |a_vec|>=|b_vec| then
  kappa>=4|a_vec cross b_vec|^2/(|a_vec|^2+|b_vec|^2)
  >=2|projection_(a_vec perp)b_vec|^2. Each ordering event therefore
  pays at most 16(1+6 beta)t; the sum gives TG3.5's C_beta.
  Conditional independence is used only after the true complement is fixed.
- The Rayleigh quotient in the a_vec direction gives the converse
  kappa<=4|projection_(a_vec perp)b_vec|^2. Since B has density at least
  exp(-h_B)/F0(h_B)>=exp(-2h_B)>=exp(-12 beta) relative to Haar,
  its small ball has probability at least exp(-12 beta)t/4 for 0<=t<=4.
  The zero imaginary-vector set is null at every finite beta.
  Integrating this lower tail proves divergence of every inverse moment
  p>=1; it is not a numerical inference.
- Upper stochastic domination by a uniform variable on [0,1/C_beta]
  proves C_beta^p/(1-p) for 0<p<1 without an extra additive term.

## TG4: actual private variables and inverse moment

The four private links have direction 0 and bases x+hat1, x+hat3,
x+5hat1, x+4hat1+hat3. With N1>=8 and the other stated periods>=4,
no two bases differ by a single unit step in a transverse direction,
including periodic wrap. Thus no original plaquette contains two of
these private parallel links. Neither pair's observed plaquettes use
the other pair's private links.

The four-link direction-1 stem contains none of the private variables.
After the common complement and label are fixed, its holonomy and both
staple fields are fixed, and the four link integrations factor exactly.
Consequently the two anchor eigenvalues are independent under that
conditional law. There is no use of independent outer exteriors.

The matrix inequality lambda_min(H_patch)>=kappa1+kappa2 is valid
for every fixed orthogonal adjoint transport. Independent uniform
stochastic lower bounds then give

\[
 E(\lambda_{\min}^{-1}\mid z)\le C_\beta
 \int_0^1\int_0^1\frac{du\,dv}{u+v}
 =2C_\beta\log 2.
\]

The trace bound is three times this. For 0<p<2, p!=1, the double
integral is [2^(2-p)-2]/[(1-p)(2-p)]; the p=1 limit is 2log2.
All constants and the stated sufficient moment range are correct.

## Conclusion and scope

No blocking issue found in the displayed TG3/TG4 statements.
The proof remains a classical adjoint anchor/inverse estimate with
the explicit private-link source exclusion. It supplies no center-odd
reserve, no physical Hamiltonian gap and no unrestricted source theorem.
The separate CENTER-HOMOLOGY.md tail claim uses restricted ETD30B R2
according to the root's contract; it was not part of this scoped review.


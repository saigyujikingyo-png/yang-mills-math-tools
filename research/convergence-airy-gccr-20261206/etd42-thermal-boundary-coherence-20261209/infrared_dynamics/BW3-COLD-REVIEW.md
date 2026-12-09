# Same-model cold review of the root's BW3

Date: 2026-12-09. Reviewer: `/root/infrared_dynamics`.
This is a same-model sibling-agent calculation, not external, human,
different-model or formal verification. It receives **zero ETD event credit**.

Reviewed bytes:

- `root/BW3-ACTUAL-BAND-LOSS-SHARPNESS.md` SHA256
  `0d2dbb222d4b50139b574ceafb2fdc99593c14d8cc0a5605a679c36242cda7f3`.
- `root/BW2-POSITIVE-COHERENCE-BAND.md` SHA256
  `dbc8e745d7db41b22b43f041b7c14b7999f3039ddffff9ddbbb53d87c5bf1f46`.

**Disposition: no blocking mathematical error found in the stated
successive-limit result.** The finite-graph, full-class-space scope and
the absence of a joint growing-beta/band/graph remainder must stay in
the public claim.

The final reviewed revision explicitly includes beta>=1 in the domination
step and the modulus choice of the top eigenvector. Those two clarifications
were checked against the earlier reviewed draft; no formula changed.
The updated BW2 clarifications on the bounded conjugation-orbit integral
and operator positivity were also read; its Jackson coefficients are unchanged.

## 1. Exact spin kernel and global cold domination

The four original kinetic links give `K chi_n=c_n^4 chi_n`. Consequently
the kinetic Gram has factors `c_n^2` and `c_m^2`, with the displayed
full magnetic Haar integral between them. The square-root convention
and the probability-Haar factor `2/pi` are consistent.

Integrating the ETD36 derivative inequality to infinity gives precisely

`c_n(beta) <= (1+(n+2)/(2 beta))^(-n)`.

For beta>=1 and n<=beta, `log(1+x)>=x/(1+x)` supplies the weaker but
sufficient `exp[-n^2/(5 beta)]` bound. For n>beta the geometric bound
`(3/2)^(-n)` holds. On the scaled rectangles these two regimes give a
single exponential majorant in the scaled coordinates, after changing
the overall constant near zero. The elementary Haar integral bound is
`sqrt(beta)|B_nm|<=sqrt(pi/2)`. Their squared product is integrable on
the entire quadrant. Thus the Hilbert–Schmidt passage includes high
spins, rather than only pointwise fixed-spin asymptotics.

After `theta=z/sqrt(beta)`, the sine integral gives exactly
`(2pi)^(-1/2)(exp[-(x-y)^2/2]-exp[-(x+y)^2/2])`.
Together with the two Bessel factors this is the stated kernel g.
The half-line operator is the odd restriction of the full-line Mehler
operator. Hence its first eigenvalue is `r^(3/2)`, not the full-line
unrestricted `sqrt(r)`. The displayed f0 is normalized on the half-line.

## 2. Jackson limit and strict Perron loss

BW2's finite coefficients are a normalized autocorrelation of integer
triangles. Their Riemann limit is `(3/2)` times the convolution of two
unit triangles. Direct symbolic integration reproduces both cubic
pieces of J and their normalization. The charge difference is
`(n-m)/w -> (x-y)/c`; the n+1 endpoint convention changes nothing in
this difference or limit.

The positive-definite multiplier J preserves positive semidefiniteness;
the resulting kernel is also nonnegative. A top eigenvector may be
chosen nonnegative by taking its modulus. If its Rayleigh value equaled
the original Perron root, it would maximize the original operator and
be proportional to f0. The strictly positive missing off-diagonal
integral then contradicts equality. This proves strict finite-c loss
without assuming a form inequality from pointwise kernel order.

## 3. Perron coefficient and odd-Hermite normalized distortion

The global cubic remainder bound on J makes D, with kernel
`(x-y)^2 g(x,y)`, a bounded Hilbert–Schmidt perturbation. Multiplication
by X is unbounded, but the double-commutator notation is only used for
this bounded kernel and the finite Gaussian moments. Thus the ordinary
bounded-operator isolated-eigenvalue derivative applies.

Independent Gaussian moment algebra checked exactly:

- f0 and f1 norms equal one and their inner product is zero;
- their X^2 moments are respectively `3/(2s)` and `7/(2s)`;
- `|<f0,X f1>|^2=2/(3 pi s)`.

The quadrant identity for F was differentiated twice directly. Dividing
by the corresponding `xy sinh(xy)` normalization recovers the displayed
closed bridge expectation. A separate polar-coordinate computation
integrates the radial variable analytically and evaluates only the
remaining angle integrals at 70 decimal digits. It gives

`C0 = 0.23388025968462546316754041775077134132706003036029619394...`.

This is consistent with the draft's approximate decimal; the last
couple of displayed decimal digits there are ordinary floating error.
The exact expression, not a rounded decimal, is the claim.

The same calculation gives the rigorous-expression lower bound

`Gamma >= 2/(pi s)-21r^2/(2s)+r^2 C0`,

whose diagnostic value is about `0.12268365017047796`. The sign already
follows from the elementary bounds stated by the author; no numerical
positivity assumption is needed. The quotient derivative includes the
Perron denominator term `+q0 C0`, with the correct sign.

## 4. Source and limit audit

I read Kloeckner's primary arXiv:1703.09425v2 introduction's complete
implicit-function proof, complete Proposition 4.2 proof, and the second
derivative calculation in Proposition 4.7:
<https://arxiv.org/pdf/1703.09425>.
The simple isolated eigenvalues and bounded perturbation assumptions
hold here. The source does not provide a joint Wilson scaling theorem.

At fixed c, the Hilbert–Schmidt cold limit yields convergence of the
actual banded operator's isolated eigenvalues. The later c-to-infinity
expansion is a statement about that limit family. Interchanging these
two limits or claiming arbitrary simultaneous `beta/w(beta)^2`
asymptotics would require an additional uniform remainder. BW3
explicitly avoids both claims. Its fixed one-face result is not a
growing-volume lower bound or a four-dimensional mass-gap theorem.

## 5. Reproducible review checks

`review_bw3.py` performs 12 exact symbolic equalities and two independent
polar quadratures, with hashes and versions in `review_bw3.json`.
The quadratures are high-precision diagnostics, not interval bounds.
Root's full continuous-kernel spectral quadratures were not rerun or
recounted in this review. No further broad testing was needed after the
specific constants, symmetry restriction and domination risks above
were resolved.

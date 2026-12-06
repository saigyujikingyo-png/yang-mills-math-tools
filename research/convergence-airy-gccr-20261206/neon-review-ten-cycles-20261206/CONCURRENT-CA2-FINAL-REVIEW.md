# Final directed review: CA2 certified skeleton reference

Date: 2026-12-06.
Reviewed:
research/convergence-airy-gccr-20261206/neon-review-ten-cycles-20261206/CONCURRENT-ETD09-INTEGRATION.md,
especially CA2 and its explicit reference paragraph, and
certified_affinity_checks.py.

**Decision: PASS for the explicit finite/conditional construction,
including zero-certificate fibers.** The positivity of the certified
normalizer and the actual-law pointwise certificate are indispensable.
There is no missing extra integrability hypothesis on a fixed endpoint
fiber: it follows from the certificate itself, as shown below.

The author checker passes. Its original test cases have strictly
positive certificate values; this review additionally supplies exact
zero-certificate and zero-normalizer controls in scratch. No main
repository file was edited. This is validation and scope review, not
another ETD cycle or a new research extension.

## 1. Precise quantified statement

Fix an actual endpoint pair (and every static label that the chosen
representation keeps fixed). Let \(\mu\) be its genuine skeleton
probability, with a measurable conditional path law \(\nu_\eta\).
Write the total parity bias as \(p(\eta)\). For the positive finite LF1
representation, \(|p|<1\); more generally, the construction only needs
nondegenerate parity on the reference's retained support.

Let \(g(\eta)=g_{\rm cert}(\eta)\) be measurable and obey
\[
0\le g(\eta)\le\sqrt{1-p(\eta)^2}
\quad \mu\text{-almost surely},\qquad
A_c:=\int g\,d\mu>0.
\]
The interval construction provides this condition because its complete
same-condition bounds imply
\[
p^2\le\prod_{j\in I}b_j^2\le\overline P_I,\qquad
g=\sqrt{1-\overline P_I}.
\]
Here \(I\), every interval endpoint, and any certification/failure flag
must be measurable from the actual skeleton and frozen comparison data.
Private signs cannot be used to select an advantageous certificate
after sampling them.

Define
\[
d\lambda_c=\frac g{A_c}\,d\mu.
\]
This is automatically a probability with \(\lambda_c\ll\mu\).
On \(\{g>0\}\), use the actual conditional distributions within the
two *total* parity classes and make their probabilities one half each.
That conditional reference is absolutely continuous with respect to
\(\nu_\eta\), since \(g>0\) forces \(|p|<1\).
The joint reference is consequently absolutely continuous with respect
to the actual joint endpoint-conditioned law.

This keeps the endpoints and fixed labels while changing the skeleton
with its full paid likelihood. It is not a change to a convenient
independently sampled or independently normalized environment.

## 2. Integrability is automatic on a fixed endpoint fiber

Put
\[
C_{\rm true}=-\tfrac12\log(1-p^2).
\]
On \(g>0\),
\(0\le C_{\rm true}\le-\log g\).
The potential unboundedness as \(g\downarrow0\) causes no missing
integrability term, because
\[
\mathbb E_{\lambda_c}[-\log g]
=\frac1{A_c}\mathbb E_\mu[g(-\log g)]
\le\frac1{eA_c}<\infty.
\]
The convention \(0(-\log0)=0\) is justified by its limiting value; all
conditional-reference operations can instead simply be restricted to
the retained support \(\{g>0\}\).

Likewise
\[
D(\lambda_c\Vert\mu)
=\frac1{A_c}\mathbb E_\mu[g\log g]-\log A_c
\]
is finite: its positive logarithmic part is bounded by \(-\log A_c\),
and the negative part is integrable by the preceding bound.
There is therefore no infinity-minus-infinity cancellation in
\[
\begin{aligned}
D(\widehat\nu_c\Vert\nu)
&=D(\lambda_c\Vert\mu)
  +\mathbb E_{\lambda_c}C_{\rm true}\\
&=-\log A_c+
  \mathbb E_{\lambda_c}[\log g+C_{\rm true}]\\
&\le-\log A_c.
\end{aligned}
\]
This verifies the explicit reference, rather than just bounding an
abstract infimum.

## 3. Zero-certificate and zero-normalizer boundaries

If \(g(\eta)=0\), that fiber has exactly zero reference mass.
No fair-parity conditional reference needs to be evaluated there.
One may assign any measurable version on that null set without changing
the joint reference. In particular, if an abstract boundary model has
\(p=\pm1\) on such a fiber, the undefined absent-parity conditional law
is never used. Finite positive Wilson fibers do not need that degenerate
case, but it is a valid boundary control.

If \(A_c=0\), the displayed normalization is undefined. It does not
produce a reference with a finite price. One can regard
\(-\log A_c=+\infty\) as a vacuous upper certificate only; it cannot be
used as a constructed normalized measure or a finite spectral budget.
The integration text expressly requires positive \(A_c\), so it handles
this boundary correctly.

The Jensen comparison
\[
-\log\mathbb E_\mu g\le\mathbb E_\mu[-\log g]
\]
is valid in the extended nonnegative sense. The right side can be
infinite when an uncertified set has positive \(\mu\)-mass while the
left side is finite. That is allowed and is exactly a benefit of paying
the skeleton tilt. It must not be rewritten as equality or as an
unpaid same-marginal construction.

## 4. What a finite-precision certificate must establish

The mathematical expression for \(g\) is exact. A numerical
implementation needs one-sided enclosures:

- Actual complete sign-integrated \(F_j\) must lie in the stated
  intervals at the same endpoints, skeleton, and labels. Uncertified
  integration errors, sampled estimates, or omitted sign-dependent
  scalar factors cannot be hidden in the interval notation.
- The computed \(\overline P\) must be an upper bound on the true squared
  parity bias, and any computed \(\underline g\) used for the reference
  must satisfy \(0\le\underline g\le\sqrt{1-\overline P}\).
  Downward rounding of affinity is safe; an upward rounded affinity
  can break the KL bound.
- Uncertified fibers may safely be given \(g=0\). A numerically
  unverified claim on those fibers cannot be treated as a valid
  pointwise inequality merely because a finite sample found no failure.
- The expectation \(A_c=\mathbb E_{\mu^{\rm actual}}g\) is with respect
  to the actual conditional skeleton law. An empirical average is a
  diagnostic unless its uncertainty and actual sampling law have been
  certified.

If only a rigorous positive lower bound \(\underline A\le A_c\) is
available, it gives the price bound
\(D(\widehat\nu_c\Vert\nu)\le-\log\underline A\).
The *reference's normalization* remains the true \(A_c\), not
\(\underline A\); replacing the denominator by a lower bound would
generally give total mass greater than one. An explicit formula for
the reference is not itself a claim that its true conditional integrals
have been efficiently or exactly computed.

The submitted checker avoids rounding entirely by using rational
Pythagorean pairs. It is an exact finite algebra control, not a finite
precision or statistical certification of physical Wilson integrals.

## 5. Outer endpoints and source quantifiers

Pointwise \(A_c(A,B)>0\) ensures a finite price at that endpoint pair.
It does not imply a finite average of \(-\log A_c(A,B)\) over an outer
law: positive normalizers can approach zero too rapidly on rare pairs.

For EB3, existence and the required entropy bound must hold almost
everywhere and be integrable under the genuine thermal row
\(\pi_{\rm therm,m}(dA)Q(A,dB)\), with the physical gauge-invariant
bad-set requirements retained. For concurrent R9, the stationary
exponential-moment and all-near-survivor source-smoothing conditions
are separate obligations. The integration text correctly keeps these
two routes distinct.

Static backgrounds cannot be averaged using new independent priors,
and a coarse product formula is only valid after its actual conditional
factorization has been established. CA2 does not create such a
factorization or provide a refinement-uniform affinity lower bound.

## 6. Author checker review and replay

The exact sign distributions are normalized. For each retained
skeleton \(j\), the product of the two reference/actual sign ratios
is bounded by \(A_c^{-2}\). Since the reference gives each sign
\(\lambda_{c,j}/2\), taking one half of the logarithm and averaging
with \(\lambda_{c,j}\) proves the intended KL inequality.
The script's exact geometric-mean tests therefore test the correct
weighted cancellation, not an unnormalized surrogate.

The optimal-tilt identity and general reweighting identity are also
checked with exact rational ratios. The rare-tail family checks a
rational ingredient of the analytical example; it is not a new
continuum certificate.

An unchanged copy of the author checker was run in scratch and passed.
Its python -O guard rejected execution with disabled assertions.
Source SHA-256 and result are in CA2-AUTHOR-REPLAY-RECORD.json.

The original examples all use positive certroot values. Supplemental
independent exact controls in ca2_boundary_review_checks.py establish:

1. positive actual fibers with one zero certificate produce a normalized
   reference with zero mass on that fiber;
2. an abstract deterministic-parity fiber is excluded safely when its
   certificate is zero;
3. an all-zero certified normalizer is rejected;
4. a positive certificate on an actually deterministic fiber is rejected
   by the required pointwise domination test.

All passed; see CA2-BOUNDARY-REVIEW-CHECKS.json. These are additional
boundary checks, not extra ETD events.

## Final decision

CA2's explicit certified reference, zero-fiber handling, and KL bound
are mathematically sound under its actual-law certificate and positive
normalizer premises. Required fixed-endpoint absolute continuity and
integrability follow from those premises. The outer source-average or
exponential-moment conditions remain independent unpaid physical inputs.
The root subsequently incorporated the explicit zero-fiber, automatic
absolute-continuity/integrability, and one-sided numerical-normalization
paragraphs. Those updated paragraphs were reread and match this review.
No further change to the main-repository proof is required.

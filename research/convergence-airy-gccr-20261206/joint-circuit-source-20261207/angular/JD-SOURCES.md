# JD1–JD3 primary-source and distillation ledger

Date: 2026-12-07. Three linked original-law mathematical returns; not three
replays of one check. Public primary reading is distinguished below from
discovery links and inaccessible material. No unpublished internal model
access or external Fable review is claimed.

## JD1 — Radial normalizer differentiated before orientation is discarded

**Primary reading**

Toru Kitagawa and Jeff Rowley, *The f-divergence of a von Mises–Fisher
distribution from some reference distributions*, arXiv:2202.05192v2,
§2, Proposition 2.1, and Appendix B, equations B.1–B.7.

https://arxiv.org/pdf/2202.05192v2

NIST DLMF, §10.32, equations 10.32.1 and 10.32.2:

https://dlmf.nist.gov/10.32.E1

https://dlmf.nist.gov/10.32.E2

**Source assumptions and limited operation**

The von Mises–Fisher density is a linear exponential tilt of probability
surface measure on a sphere. Differentiating the log partition gives
cumulants; differentiating the partition and dividing gives raw moments.
In particular the source covariance must be augmented by the mean outer
product when used as \(\mathbb E uu^\top\). DLMF gives the one-angle Bessel
integral used to integrate the orthogonal circle in \(S^3\).

**New return**

JD1.1 is the exact positive disk kernel for the two actual transported
directions in the original Wilson conditional. JD1.2–JD1.4 retain the
Gram matrix and raw second moment before any bound on the exterior.
No nonlinear adjoint interaction is called a linear field.

**Adversarial outcome**

The attained aligned case precludes uniform pointwise strict gain;
the quadratic bound loses angle dependence at zero field. This triggered
JD2, which changes the mathematical return rather than repeating the
normalizer calculation.

## JD2 — Absolute Gaussian angular integral converted to \(S^3\)

**Primary reading**

Youngmin Cho and Lawrence K. Saul, *Kernel Methods for Deep Learning*,
NeurIPS 2009, §2, equations (1)–(7), and Appendix A,
equations (14)–(18).

https://papers.nips.cc/paper_files/paper/2009/file/5751ec3e9a4feab575962e78e006250d-Paper.pdf

Author copy:
https://cseweb.ucsd.edu/~yoc002/paper/nips09_arccos.pdf

**Source assumptions and limited operation**

The source computes angular integrals of Gaussian half-wave linear
forms. Sum four sign quadrants to obtain absolute linear forms and divide
by the independent Gaussian radius second moment \(4\) to obtain the
uniform \(S^3\) formula. No neural-network theorem or learned numerical
kernel is imported into the Wilson measure.

**New return**

An exact angular deficit
\(q_J(c)=\frac12\mathbb E_\mathrm{Haar}(f_a-f_b)^2\) and the even
tilt comparison \(1/Z_4(6J)\) give
\(M_h(a,b)\le B_J-q_J(|a\cdot b|)/Z_4(6J)\).
Its full Haar orientation average is the exact variance
\(m_0-m_1^2\). The fourth-order local improvement is also supplied.

**Adversarial outcome**

The required Haar orientation average is not automatically the actual
opposite-color average: its true marginal contains correlated
normalizers. This triggered JD3, whose return is an actual-law
conditional occupation theorem.

## JD3 — Local conditional bounds survive dependent integration

**Primary reading**

Hans-Otto Georgii, Olle Häggström and Christian Maes,
*The random geometry of equilibrium phases*, arXiv:math/9905031,
§4.2, Theorem 4.8 and proof, printed pp. 21–22, and the beginning of
§5.2 on dependent-field domination.

https://arxiv.org/pdf/math/9905031

Author copy:
https://www.mathematik.uni-muenchen.de/~georgii/papers/ghm.pdf

**Source assumptions and limited operation**

The source's finite ordered-space domination proof checks one-site
conditional comparisons while retaining the outside variables.
Our \(S^3\) model is not ordered in that sense and no such domination
theorem is assumed. The borrowed operation is instead proved directly:
if nonnegative factors are measurable off the currently integrated
coordinate and their conditional mean is bounded uniformly in the
outside, the tower property removes factors one at a time.
No FKG property or independent Bernoulli law for the white marginal is
asserted.

**New return**

The conditional white marginal is a positive mixture of bounded-field
original Wilson one-spin laws. Thus every transported two-direction
loss has actual conditional average at least \((m_0-m_1^2)/Z\).
Grouping both losses incident to alternate white vertices gives
\[
\mathbb E_\mu\prod_C t_e\le
B^{|C|/2}s^{\lfloor |C|/4\rfloor}.
\]
This yields exact rational original-Wilson sufficient \(J=44/125\),
and a paid even-background example \((J,\omega)=(.3,.37)\).

**Adversarial outcome**

Period-two aligned parallel-edge circuits violate the distinct-neighbor
occupation step and are excluded. Arbitrary center-even pinning must pay
its actual oscillation. At weak coupling the guaranteed gain vanishes
exponentially, leaving the physical coarse-action gate open.

## Retrievals not used as proof sources

- Hillen–Painter–Swan–Murtha, *Moments of von Mises and Fisher
  distributions and applications*, DOI 10.3934/mbe.2017038:
  publisher abstract/discovery only. Full-text retrieval was not used to
  justify a theorem or to count a source-reading cycle.
- Liggett–Schonmann–Stacey, *Domination by product measures*,
  DOI 10.1214/aop/1024404279: bibliographic identification only;
  publisher security wall blocked reading. No result or constant is
  imported from that paper.
- Community neural-kernel listings were discovery aids only; the actual
  JD2 operation was read in the original Cho–Saul paper.
- Existing public OpenAI/Anthropic/DeepMind workflow cards in the repo
  informed the agreed generator–verifier–reviser discipline. This
  three-cycle contribution does not relabel those prior readings as
  new three-laboratory primary-proof intake.

## Evidence levels and reproduction

All JD theorem text is PROVED-DRAFT with explicit elementary proof.
The Fraction comparisons in JD-CHECKS.json are
EXACT-FINITE-CERTIFICATE scalar calculations.
The 48 disk quadratures in the same file are
NUMERICAL-DIAGNOSTIC only. They are not interval calculations and
contribute no logical assumption to JD3's certificate.

Run in this directory:

    OPENBLAS_NUM_THREADS=1 python jd_checks.py > JD-CHECKS.json

No MC, extrapolated weak-coupling fit, learned coupling substitution or
surrogate-law independence is used. External independent model review
and Lean replay have not occurred.

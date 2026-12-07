# JD1 — Preserve the actual multidirection Haar kernel

Date: 2026-12-07. Base: 381d76408692ff6cf1a804bfe19ef8db49d34b57.
Gate: P1-ACTUAL-RANDOM-COARSE-CIRCUIT.
Status: **PROVED-DRAFT**, with separately labelled quadrature diagnostics.
No Fable review, Lean replay, or continuum claim.

## Trigger and source return

ETD15 AC-Haar bounds a circuit vertex with two incident factors by the same
one-axis second moment, using Hölder. This is legal but discards the Gram
matrix of the two actual transported neighboring spins. Replacing the lost
information by independent Haar neighbors would change the law. This is the
first obstruction.

Read Kitagawa–Rowley, *The f-divergence of a von Mises–Fisher distribution
from some reference distributions*, arXiv:2202.05192v2, §2, Proposition 2.1
and Appendix B, equations B.1–B.7; also NIST DLMF 10.32.1–10.32.2.
The transferable operation is differentiating a radial partition function
before averaging its orientation. The paper's derivative of log partition
is covariance, not the raw second moment; the latter requires adding the
mean outer product. Its informal use of “moments” for all log derivatives
is not imported.

Sources:

- https://arxiv.org/pdf/2202.05192v2
- https://dlmf.nist.gov/10.32.E1
- https://dlmf.nist.gov/10.32.E2

## Frozen actual law

Use the reoriented original Wilson slab of ETD15: spins \(u_x\in S^3\),
bipartite transverse graph of degree at most six, fixed genuine exterior
transports \(R_{xy}\in SO(4)\), and fixed or positively averaged seam labels.
The action is

\[
\sum_{xy}\beta_{xy}\epsilon_{xy}u_x\cdot R_{xy}u_y,\qquad
0\le\beta_{xy}\le J .
\]

After conditioning one color and all labels, a vertex of the other color
has probability law

\[
d\nu_h(u)=Z_4(|h|)^{-1}e^{h\cdot u}\,d\sigma_3(u),\qquad
Z_4(r)=2I_1(r)/r,\quad |h|\le 6J ,
\]

where \(d\sigma_3\) is probability Haar. No conditional normalizer is
deleted. For a circuit the two selected directions are the **actual**
vectors \(a=R_{xy}u_y,\ b=R_{xz}u_z\). Signs can be included in the
directions and disappear from the absolute factors.

Set \(f_J(w)=\tanh(J|w|)\) and

\[
M_h(a,b)=\mathbb E_{\nu_h}[f_J(a\cdot u)f_J(b\cdot u)].
\]

For pure fundamental action, the conditional expectation of the whole
circuit weight is exactly a product of these \(M_h\)'s when all selected
edge couplings equal \(J\); otherwise this product is an upper bound.
The actual opposite-color marginal remains outside. This identity alone
does not permit averaging that marginal as independent Haar.

## JD1.1 — Exact positive disk integral

Choose an orthonormal basis with \(a=e_1\) and
\(b=c e_1+\sqrt{1-c^2}e_2\), \(-1\le c\le1\).
Write \(h=(p,q,r,0)\), where the last two coordinates were rotated so
\(r\ge0\). Under uniform \(S^3\), \((u_1,u_2)\) is uniform on the unit
disk, and conditional on \((x,y)\) the remaining two coordinates form a
uniform circle of radius \(\sqrt{1-x^2-y^2}\). Therefore

\[
M_h(a,b)=\frac1{\pi Z_4(|h|)}
\int_{x^2+y^2\le1}
 e^{px+qy} I_0\!\left(r\sqrt{1-x^2-y^2}\right)
 f_J(x)f_J(c x+\sqrt{1-c^2}y)\,dx\,dy.                 \tag{JD1.1}
\]

This remains correct at \(c=\pm1\): choose any second basis direction and
apply the same expression. The integrand is nonnegative. For numerical
integration the exponential may be replaced by \(\cosh(px+qy)\) because
the other factors are invariant under \((x,y)\mapsto(-x,-y)\).

The disk marginal follows directly from Hopf coordinates
\[
u=(\sqrt z\cos\theta,\sqrt z\sin\theta,
\sqrt{1-z}\cos\phi,\sqrt{1-z}\sin\phi),
\]
with \(z\) uniform on \([0,1]\) and independent uniform angles. DLMF
10.32.1 integrates the \(\phi\) coordinate. Thus this is a new exact
representation of the original local Wilson conditional, not a Gaussian
approximation or a changed background ensemble.

## JD1.2 — A computable Gram upper bound

Put \(r=|h|\), \(v=h/r\), and \(A(r)=I_2(r)/I_1(r)\). The raw second
moment matrix is

\[
Q_h=\mathbb E_{\nu_h} uu^\top
 =m_\perp(r)I+\big(m_\parallel(r)-m_\perp(r)\big)vv^\top,
\quad
m_\perp(r)=A(r)/r,\quad m_\parallel(r)=1-3A(r)/r.       \tag{JD1.2}
\]

At \(r=0\), both values are \(1/4\). One can derive (JD1.2) by twice
differentiating \(Z_4(|h|)\) and dividing by \(Z_4\); alternatively add
the squared mean to Proposition 2.1's covariance. In particular, never
substitute the covariance alone into the following bound.

Since \(f_J(w)\le J|w|\),

\[
M_h(a,b)
\le J^2\sqrt{(a^\top Q_h a)(b^\top Q_h b)}
\le \frac{J^2}{2}\operatorname{tr}[(aa^\top+bb^\top)Q_h]. \tag{JD1.3}
\]

The eigenvalues of \(aa^\top+bb^\top\) on its support are
\(1+|c|,1-|c|\). For \(R=6J\), consequently

\[
M_h(a,b)\le
J^2\left[m_\perp(R)+
\frac{1+|c|}{2}\big(m_\parallel(R)-m_\perp(R)\big)\right].
                                                               \tag{JD1.4}
\]

To justify using \(R\), \(m_\parallel(r)\) increases in \(r\):
the law of \(|v\cdot u|\) has density proportional
\(\sqrt{1-w^2}\cosh(rw)\), and its logarithmic derivative
\(w\tanh(rw)\) is increasing in \(w\). Thus the derivative of
its second moment is a nonnegative covariance. Also
\(m_\perp=(1-m_\parallel)/3\); the right side of (JD1.4) has positive
coefficient \((1+2|c|)/3\) on \(m_\parallel\).

Take the minimum of (JD1.3), (JD1.4), and the inherited one-axis bound
\[
B_J=\mathbb E_{\nu_{6Je_1}} f_J(u_1)^2
\]
when more than one certificate is available.

For four directions, the exact positive integral on \(S^3\) is retained;
raw polynomial upper moments follow from
\[
\mathbb E_{\nu_h}\prod_i(a_i\cdot u)^{n_i}
 =Z_4(|h|)^{-1}\prod_i(a_i\cdot\nabla_h)^{n_i}Z_4(|h|).
\]
This is a normalization-preserving evaluation interface. It does not by
itself certify a favorable global distribution of those Gram matrices.

## Adversarial check and new obstruction

- If \(a=\pm b\) and \(h=6Ja\), the old one-axis bound is attained.
  No **strict** improvement can be uniform in all Gram matrices.
- At \(h=0\), (JD1.4) reduces to \(J^2/4\), independent of the angle.
  The quadratic Cauchy bound therefore still misses a real angular gain.
- A frozen aligned boundary may force \(c=1\); independent or uniform
  neighboring directions cannot be asserted at this stage.
- A general center-even interaction changes the one-spin density from a
  linear tilt. It must be paid by a conditional comparison; replacing its
  strength by an invented linear field is invalid.

The next event JD2 attacks the missing strict angular deficit without
changing the original tilted law.

## Evidence

jd_checks.py evaluates (JD1.1) by deterministic disk quadrature, splitting
angular intervals at both absolute-value kinks. The 48 local cases cover
aligned and orthogonal tilts, \(|c|=0,.25,.5,.75,.99,1\), and
\(J=.1,.3,.352,.7\). They are **NUMERICAL-DIAGNOSTIC**, not interval
certificates. Exact acceptance later in JD3 uses rational series, not
these quadrature values.

# PB3 — exact two-holonomy Wilson scalar after genuine shape integration

2026-12-07. Evidence: **PROVED-DRAFT / EXACT FINITE RATIONAL CERTIFICATES**.
This is an exact conditional Wilson micro-model, not a claim about a
nondegenerate four-dimensional finite box or physical-volume asymptotics.

## 1. Why this closed loop, and the source operation

PB1–PB2 show that a stiff actual background cannot be made cheap by deleting
its collective tensors or transverse interfaces. Keep the full closed-loop
Wilson interaction and integrate a genuine non-Abelian shape instead.

Primary method re-read: Ashtekar et al., *SU(N) Quantum Yang–Mills Theory in
Two Dimensions: A Complete Solution*, equations (4.1)–(4.2), (4.12)–(4.14),
and Appendix A (Schur averaging): <https://www.esi.ac.at/preprints/esi364.pdf>.
That manuscript explicitly restricts its SU(N) continuum results to the
plane/cylinder; its completed torus treatment is U(1). **The SU(2) commutator
formula below is derived here, not attributed to a torus theorem in that
paper.** The imported operation is to retain noncontractible Haar variables
and class normalizers during character integration.

The summation identities used are DLMF (10.35.1), (10.35.5), and the integral
(10.32.1): <https://dlmf.nist.gov/10.35>, <https://dlmf.nist.gov/10.32>.

## 2. Exact model and its conditional interpretation

For probability Haar on SU(2), let

\[
Z_\pm(\beta)=\int dA\,dB\,
 \exp\{\pm\beta\Re(ABA^{-1}B^{-1})\}.                \tag{PB3.1}
\]

This is the literal `(2,3)` Wilson plaquette of a one-site periodic cell.
In a `1^4` periodic Wilson cell, condition the 0- and 1-direction links to I;
the other five plaquettes are then constant. The two remaining links A,B
have exactly (PB3.1) as their conditional density, with the `(2,3)` center
twist giving the minus sign. The density is continuously defined even at
that measure-zero exterior value. This is a degenerate conditional model,
not a probabilistic typicality claim for four-dimensional boxes with all
periods at least two. It does not use ETD11's dyadic RP input.

## 3. First integrate B, retaining the A-shape and scalar

Write `A=a0+vec a`, `c=1-a0²`. Rotate the axis of A to a coordinate axis.
For Haar B on S3 the sum t of the squares of the two imaginary coordinates
perpendicular to that axis is uniform on `[0,1]`. Quaternion multiplication
gives the exact identity

\[
\Re[A,B]=1-2ct.                                      \tag{PB3.2}
\]

The two conditional integrals are

\[
Z_+(A)=e^\beta\frac{1-e^{-2\beta c}}{2\beta c},\qquad
Z_-(A)=e^{-\beta}\frac{e^{2\beta c}-1}{2\beta c},       \tag{PB3.3}
\]

with their continuous values `e^beta,e^-beta` at c=0. Hence

\[
\boxed{\quad \frac{Z_-(A)}{Z_+(A)}=e^{-2\beta a_0^2}.\quad} \tag{PB3.4}
\]

Let the **actual ordinary-sector shape law** be
`dmu_+(A)=Z_+(A)dA/Z_+`. Keeping the true mass is essential:

\[
\boxed{\quad r:=Z_-/Z_+=\mathbb E_{\mu_+}e^{-2\beta a_0^2}.\quad} \tag{PB3.5}
\]

For a nonnegative retained source W(A) the correct identity is

\[
r_W=\frac{\mathbb E_{\mu_+}[W e^{-2\beta a_0^2}]}
           {\mathbb E_{\mu_+}W}.                     \tag{PB3.6}
\]

There is no source-independent conclusion from the W=1 calculation. The
actual two-sector common shape law, if needed for a CB-1 product, is instead
`dQ(A)=(Z_+(A)+Z_-(A))dA/(Z_++Z_-)`; it must not be confused with mu+.

## 4. Complete character sum, with no representation cutoff

Let `chi_d` be the SU(2) character of dimension d. Weyl integration and the
Bessel recurrence give the Wilson character expansion

\[
e^{\beta\Re U}=\sum_{d\ge1}\frac{2d}{\beta}I_d(\beta)\chi_d(U).
\]

Schur averaging yields

\[
\int dA\,D_d(A)D_d(B)D_d(A)^{-1}=\frac{\chi_d(B)}d I,
\]

so character orthogonality gives

\[
\int dA\,dB\,\chi_d(ABA^{-1}B^{-1})=\frac1d.         \tag{PB3.7}
\]

The center mark multiplies `chi_d` by `(-1)^(d-1)`. DLMF's generating
series at `t=1,-1` now sums every representation exactly:

\[
\boxed{\quad
Z_+=\frac{e^\beta-I_0(\beta)}{\beta},\qquad
Z_-=\frac{I_0(\beta)-e^{-\beta}}{\beta}.
\quad}                                               \tag{PB3.8}
\]

Both limits at beta=0 equal 1. Absolute convergence follows, for example,
from the positive Bessel series at fixed beta and `|chi_d|<=d`; hence all
integrations and sums here are justified without a spin cutoff.

## 5. An exact non-Abelian improvement, and the surviving scalar obstruction

The closed formula is

\[
r(\beta)=\frac{I_0(\beta)-e^{-\beta}}{e^\beta-I_0(\beta)}.
\]

From `I0(beta)=pi^-1 int_0^pi exp(beta cos theta)dtheta`, set
`theta=v/sqrt(beta)` and use
`1-cos theta>=2theta²/pi²`. Dominated convergence gives

\[
\sqrt\beta e^{-\beta}I_0(\beta)\longrightarrow(2\pi)^{-1/2},
\qquad
\boxed{\quad r(\beta)\sim(2\pi\beta)^{-1/2}.\quad}    \tag{PB3.9}
\]

For clarity, the actual a0 marginal is exactly

\[
\frac{d\mu_+}{da_0}=
\frac{1-e^{-2\beta(1-a_0^2)}}
 {\pi\sqrt{1-a_0^2}\,[1-e^{-\beta}I_0(\beta)]},\qquad -1<a_0<1.
\]

It converges to the arcsine density. The equatorial band
`|a0|=O(beta^-1/2)` therefore has actual mass of order `beta^-1/2` and is
responsible for the relative scalar. A frozen A near I gives an exponentially
small ratio in (PB3.4); integrating the genuine shape changes that to a
polynomial, but does not make r approach 1.

For U(1), the commutator is identically 1, so

\[
Z_+^{U(1)}=e^\beta,\quad Z_-^{U(1)}=e^{-\beta},\quad
r_{U(1)}=e^{-2\beta}.                                \tag{PB3.10}
\]

Thus the model exposes a sharp non-Abelian gain with its entire quantum
normalizer retained. In SU(2) both marked and unmarked shifted classical
actions have minimum zero (commuting and anticommuting holonomies), yet the
relative partition scalar tends to zero. Zero classical action and local
shape access do not establish class balance.

## 6. Repaired next target

The useful operation is exact integration of the class-changing shape,
including its common mass, rather than small absolute tensor norms.
The parent workstream extends this **one commutator** to several Wilson
commutators sharing A. Those factors cannot be treated as independent copies
of (PB3.5): their joint shape density is proportional to `Z_+(A)^d`.
That shared-shape extension is a separate cycle and is not counted here.

Finite replay uses positive rational series for exp and I0 with explicit
geometric tail bounds at beta=1,4,16,64. These certify the displayed scalar
values, not a physical continuum gap.


# PS4 — four-dimensional smoothing does not preserve the time-slice source contract

**Novelty correction:** the central obstruction and its positive-half repair
criterion already appear in ETD16 `joint-circuit-source-20261207/physical/PS2-TIME-FLOW-RP.md`.
This note is an inherited regression with an explicit general-parameter
quadratic-form window, and counts **zero** new ETD events. The genuinely new
PS4 return is `PS4-POSITIVE-HALF-FLOW-PRICE.md`, which pays an actual-Wilson
finite-flow localization and source-projection error.

Status: **PROVED-DRAFT / EXACT GAUSSIAN CONTROL**. The original free Maxwell
law remains reflection positive. The result concerns treating temporally
smeared insertions as if they were supported at their displayed positive
time. It is not a claim that gradient flow is unusable for observables.

## 1. A gauge-invariant transverse magnetic mode

Fix a nonzero spatial momentum of frequency omega>0 in a finite periodic
box. One real transverse magnetic Fourier mode, divided by its harmless
nonzero spatial momentum factor, has the free Maxwell Euclidean covariance
exp(-omega |t|)/(2 omega). It is gauge invariant and even under Euclidean
time reflection. Apply the linear four-dimensional heat flow of duration
s>0 to each field. At two equal flow times the exact covariance is

\[
 C_s(t)=e^{-2s\omega^2}\int_{\mathbb R}\frac{dp}{2\pi}
       \frac{e^{ipt-2sp^2}}{p^2+\omega^2}.                  \tag{PS4.1}
\]

The multiplier is precisely the leading gradient-flow propagator mechanism
in Eller--Moore eq.(2.4); in Abelian Maxwell theory it is exact. Gaussian
convolution gives, for t>=0,

\[
 C_s(t)=\frac{e^{-\omega t}\operatorname{erfc}
       (\omega\sqrt{2s}-t/\sqrt{8s})
       +e^{\omega t}\operatorname{erfc}
       (\omega\sqrt{2s}+t/\sqrt{8s})}{4\omega}.            \tag{PS4.2}
\]

It is even, smooth, nonconstant, and

\[
 C_s'(0)=0,\qquad
 C_s''(0)=-e^{-2s\omega^2}\int\frac{dp}{2\pi}
       \frac{p^2e^{-2sp^2}}{p^2+\omega^2}<0.                \tag{PS4.3}
\]

A positive physical-time spectral covariance int e^(-Et) d rho(E), rho>=0,
must be convex for t>0. Thus (PS4.3), by continuity, already rules out such a
representation for the full flowed short-time covariance.

## 2. An explicit negative reflection quadratic form

Take two nominal positive times epsilon and 2 epsilon, and the source
F=B_s(epsilon)-B_s(2 epsilon). The naive reflection form is

\[
 Q_s(\epsilon)=C_s(2\epsilon)+C_s(4\epsilon)-2C_s(3\epsilon)
             =C_s''(0)\epsilon^2+O(\epsilon^4)<0          \tag{PS4.4}
\]

for all sufficiently small epsilon>0. This is a two-source explicit
obstruction, not merely a failed asymptotic fit. A quantitative range follows
by defining

\[
 M_4=e^{-2s\omega^2}\int\frac{dp}{2\pi}
       \frac{p^4e^{-2sp^2}}{p^2+\omega^2}>0.
\]

The cosine Taylor remainder is at most M_4 t^4/24, so

\[
 Q_s(\epsilon)\le C_s''(0)\epsilon^2
                +\frac{217}{12}M_4\epsilon^4.
\]

In particular,

\[
 \boxed{0<\epsilon^2\le
 \frac{6|C_s''(0)|}{217M_4}
 \quad\Longrightarrow\quad
 Q_s(\epsilon)\le-\tfrac12|C_s''(0)|\epsilon^2<0.}       \tag{PS4.5}
\]

The same fact appears as a negative determinant of the two-by-two reflected
matrix C_s(t_i+t_j), whose leading determinant is
C_s(0) C_s''(0) epsilon^2.

No positivity axiom of the original field has failed. The heat kernel has
infinite temporal support, so B_s(epsilon) is not a positive-time-supported
functional of the original field. The hypothesis needed to apply reflection
positivity was absent. Far-separated flowed correlators can approximate
unflowed correlators with a paid smearing error; that is a different claim
from exact physical spectral positivity at every separation.

## 3. Spatial flow passes the same test

Smearing only the three spatial directions yields

\[
 C_s^{\rm sp}(t)=e^{-2s\omega^2}\frac{e^{-\omega|t|}}{2\omega},
 \quad
 Q_s^{\rm sp}(\epsilon)=
 \frac{e^{-2s\omega^2-2\omega\epsilon}}{2\omega}
 (1-e^{-\omega\epsilon})^2\ge0.                            \tag{PS4.6}
\]

Its complete positive-time matrices are positive semidefinite by the single
positive spectral atom. This supplies a concrete source-admission reason to
use spatial-only smoothing before applying the actual physical transfer
certificate. It does not prove that the resulting interacting sources have
uniform low-energy overlap or that their Gram matrix contracts.

## Primary sources and scope

A. M. Eller and G. D. Moore, *Gradient-flowed thermal correlators: how much
flow is too much?*, arXiv:1802.04562v1, inspected Sec.2 eqs.(2.1)--(2.6), the
Gaussian propagator and its coordinate transform:
https://arxiv.org/pdf/1802.04562v1 . Their finite-temperature perturbative
studies motivate the guard; no interacting nonperturbative error estimate is
imported. The exact Abelian two-time negative quadratic form is derived here.

K. Sakai and S. Sasaki, *Glueball spectroscopy in lattice QCD using gradient
flow*, arXiv:2211.15176v2, inspected Sec.II A--B eqs.(1)--(4) for the distinction
between four-dimensional and spatial-only flow:
https://arxiv.org/pdf/2211.15176v2 . Their measured spectrum is not used as a
mathematical gap theorem. The time-slice source interpretation and the actual
Wilson-law extension are addressed separately in PS5.

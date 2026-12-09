# R2 — Negative exchange cycles already occur in continuous Abelian Wilson theory

2026-12-09. **PROVED-DRAFT** exact analytic countercontrol. This is the
one-spatial-square U(1) Wilson transfer, not the target four-dimensional SU(2)
law. It excludes an inference about non-Abelian mechanisms; it does not exclude
using a correctly normalized signed operator to bound a physical gap.

## Trigger and retrieved mechanism

R1 removes the neutral-sector marker obstruction by global replica exchange.
It also introduces an antisymmetric permutation representation. A closed
negative sign product is invariant under choice of representative, but need
not be a signature of noncommuting physical holonomies.

Karlin–McGregor, *Coincidence probabilities*, Pacific J. Math. 9 (1959),
[primary full text](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-p.pdf),
§5 Theorem 1 and proof, pairs paths after their first collision with the
opposite permutation sign. Their introduction (B)/(D)/(E) distinguishes
line order from circular order; on the circle only odd particle numbers give
the stated automatic positive cyclic sum. We read the proof and use this
distinction as the attack mechanism. A discrete-time Wilson convolution is
not silently assumed to be their continuous diffusion. The Wilson result
below has its own finite-Haar/Fourier proof.

## Actual continuous Gauss reduction

Take four U(1) links forming one spatial square, with ordinary gauge action
at its four vertices. The full physical Hilbert space is L²(S¹,dθ/2π),
where θ is the oriented gauge-invariant plaquette holonomy. Normalized
single-link temporal Wilson convolution has Fourier multiplier

\[
 c_n(\beta)=I_{|n|}(\beta)/I_0(\beta)>0.
\]

Gauss conservation forces the same integer n on all four edges. Thus the
complete physical kinetic kernel is the FOURFOLD continuous convolution

\[
 k_\beta(\theta-\phi)
 =\sum_{n\in\mathbb Z}c_n(\beta)^4e^{in(\theta-\phi)}.
 \tag{R2.1}
\]

It is strictly positive because it is a convolution of four strictly positive
Wilson densities. The original one-face magnetic half factor is
M(θ)=exp[(β/2)cosθ]; using exp[-β(1−cosθ)/2] changes only a common scalar.
The actual transfer, with no face deleted, is

\[
 A(\theta,\phi)=M(\theta)k_\beta(\theta-\phi)M(\phi).
 \tag{R2.2}
\]

Its true Perron law or any legal positive cap law gives the matching posterior
of R1. All endpoint multipliers in A, Ω or the cap multiply the determinant
by a positive factor and cannot change its sign.

## An exact negative triangle for every β>0

Choose θ₀=0, θ₁=2π/3, θ₂=4π/3 and put
d=kβ(0), c=kβ(2π/3)=kβ(4π/3). Strict positivity gives c>0; the absolutely
convergent Fourier series gives

\[
 d-c=2\sum_{n\ge1}c_n(\beta)^4[1-\cos(2\pi n/3)]>0.
 \tag{R2.3}
\]

Use the three pair representatives y₀₁=(θ₀,θ₁), y₀₂=(θ₀,θ₂),
y₁₂=(θ₁,θ₂). Before positive endpoint factors, their off-diagonal
exchange determinants are

\[
 \det k[y_{01},y_{02}]=c(d-c),\quad
 \det k[y_{01},y_{12}]=-c(d-c),\quad
 \det k[y_{02},y_{12}]=c(d-c).
\]

Consequently

\[
 \boxed{S(y_{01},y_{02})S(y_{02},y_{12})S(y_{12},y_{01})<0.}
 \tag{R2.4}
\]

The omitted factor is strictly positive, including the three factors 1/2
from the quotient normalization. The unweighted determinant product is
exactly −[c(d−c)]³. Changing pair representatives flips two edges at any
affected triangle vertex, so the product remains negative.

Each determinant is continuous and nonzero here. Therefore there are disjoint
open neighborhoods of the three pair states on which the cycle remains
negative. The actual finite-lattice π and Γ have strictly positive densities,
so these neighborhoods have positive measure. This last statement is merely
positive finite-β measure: it gives NO uniform lower occupation, no useful
source-Gram reserve, and no refinement rate. Large-angle neighborhoods can
be very costly under the actual Perron law.

## Consequence for the main attack

The example is fully gauge reduced and uses continuous U(1) Haar integration.
There is no independent raw gauge-coordinate mismatch. All physical holonomies
commute. A section-invariant negative exchange cycle therefore cannot on its
own be labeled non-Abelian curvature or confinement. It may come from the
antisymmetric replica representation. This adds a control beyond ETD27's
raw-coordinate-lock obstruction and the earlier SU(2) commutator witness.

R1 remains valid and valuable: its signed norm is exactly the complete physical
centered norm. What fails is the shortcut from the existence of a negative
cycle to a non-Abelian physical explanation or a quantitative uniform gap.
The next test must keep the entire signed norm and actual source law.

## Verification plan and scope

The companion checker evaluates the Fourier convolution and the three minors
at several β, with an explicit geometric Fourier tail majorant. The universal
sign proof is (R2.3); floating evaluations do not prove a physical gap or sample
the interacting four-dimensional law. No truncation is part of the theorem.

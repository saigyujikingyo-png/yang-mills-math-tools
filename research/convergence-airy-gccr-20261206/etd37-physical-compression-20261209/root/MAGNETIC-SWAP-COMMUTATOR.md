# R5 — The original magnetic action prevents a projected local swap from splitting physical time evolution

2026-12-09. **PROVED-DRAFT** exact continuous SU(2) Wilson graph control.
It is not the full four-dimensional model and no numerical cutoff enters
the theorem. The failed implication is the passage from a local Gauss-respecting
operation to an invariant signed sector of the ORIGINAL transfer.

## Trigger and primary mechanism

R4 showed that C_L=G^{⊗2}W_LG^{⊗2} must retain charge matching and D_q^{-1}
factors. A proposed repair is to keep C_L honestly as a compressed operation.
That alone still does not make C_L commute with A⊗A. The needed physical
time matching is a different obligation from Haar positivity or gauge invariance.

After the trigger, SciSpace located the primary spin-network plaquette work.
We opened Burgio–De Pietri–Morales-Técotl–Urrutia–Vergara,
[arXiv:hep-lat/9911019v1](https://arxiv.org/pdf/hep-lat/9911019),
§2 equation (2), the full Haar/intertwiner resolution, and §3 equations
(5)–(6), its contraction for the magnetic plaquette. The paper distinguishes
diagonal electric action from representation-changing magnetic multiplication.
We use that mechanism in the completely evaluated one-square geometry below;
we do not assume arbitrary spin-network coefficients are positive.

## 1. Complete original one-square transfer

Take a spatial cycle with four original SU(2) links and one magnetic plaquette.
After all four Gauss constraints, the physical Hilbert space consists of
central functions of its holonomy g, with orthonormal characters
χ_n(g), n=0,1,2,…, of dimension d_n=n+1. Put χ_0=1.

The exact four-link kinetic transfer is

\[
 K\chi_n=c_n(\beta)^4\chi_n,\qquad
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta)>0,
\]

and the full original magnetic half is

\[
 M(g)=e^{(\beta/2)\Re g}=e^{(\beta/4)\chi_1(g)},
 \qquad A=MKM.
 \tag{R5.1}
\]

The probability-Haar kinetic normalization removes only its common scalar.
The unshifted magnetic convention here differs from the deficit convention
by a common scalar and does not change normalized commutators. All magnetic
and temporal plaquettes of this graph are retained; this is neither a
Kogut–Susskind continuous-time approximation nor a finite-spin truncation.

Split the four edges into two adjacent length-two arcs. There are two mixed
vertices, both carrying q=n. Interior Gauss projection makes each arc
multiplicity one. Therefore (R4.4) is exactly

\[
 C_L|n,m\rangle=\delta_{nm}(n+1)^{-2}|n,n\rangle.
 \tag{R5.2}
\]

It commutes with K⊗K. The magnetic action is the obstruction.

## 2. Positive all-representation evaluation

Write t=β/2 and

\[
 M=\sum_{n\ge0}m_n\chi_n,
 \qquad m_n=(n+1)F_0(t)c_n(t)>0,
 \qquad F_0(t)=2I_1(t)/t.
 \tag{R5.3}
\]

This expansion follows by integrating the character
sin((n+1)θ)/sinθ against e^{t cosθ}(2/π)sin²θdθ and applying
I_n(t)−I_{n+2}(t)=2(n+1)I_{n+1}(t)/t. It converges absolutely.
The elementary SU(2) fusion identity

\[
 \chi_j\chi_k=\sum_{l=|j-k|,\,\mathrm{step}\,2}^{j+k}\chi_l
\]

is obtained directly from the sine formula (or Clebsch–Gordan decomposition).
Hence every matrix element of this particular one-character multiplier M
in the central character basis is nonnegative. We make no such assertion
for general multi-loop recoupling bases.

Let f=Aχ_0, f_n=⟨χ_n,f⟩. Then

\[
 f_0=\sum_{n\ge0}c_n(\beta)^4m_n^2\ge m_0^2,
\]

\[
 f_1=\sum_{n\ge0}c_n(\beta)^4m_n(m_{n-1}+m_{n+1})
 \ge m_0m_1>0,\quad m_{-1}=0.
 \tag{R5.4}
\]

Only positivity of the full sums and their n=0 terms is used, so there is
no high-spin omission. The two charges (0,1) are unmatched and killed by C_L,
while C_L|0,0⟩=|0,0⟩. Consequently

\[
 \boxed{\langle0,1|[C_L,A\otimes A]|0,0\rangle=-f_0f_1<0
 \quad\text{for every }\beta>0.}
 \tag{R5.5}
\]

This proves failure on a continuous, fully gauge-invariant, complete magnetic
Wilson transfer rather than on an arbitrary matrix counterexample.

## 3. A quantitative normalized defect

Since \|K\|=1 and \|M\|=e^{β/2}, the actual Perron root λ₀≤e^β. Thus

\[
 \boxed{\left\|[C_L,(A/\lambda_0)\otimes(A/\lambda_0)]\right\|
 \ge e^{-2\beta}m_0^3m_1>0.}
 \tag{R5.6}
\]

Even the coarse lower bound (β/4)e^{-2β} follows from m₀≥1 and m₁≥β/4.
These constants are lower bounds on a defect, not useful physical-gap bounds.
No uniform separation in the four-dimensional refinement limit is asserted.

For compact U(1) the analogous arc charge space is indexed by integers and
C_L|n,m⟩=δ_nm|n,n⟩; positive Fourier coefficients give the same unmatched
charge obstruction. Magnetic charge mixing is therefore distinct from the
specifically non-Abelian color-dimension factor of R4.

## 4. Consequence for a local repair

A local physical replica operation must pay BOTH its exact Gauss boundary
normalization and its dynamical commutator/source error. Correcting only D_q
does not make it an invariant sector. The global exchange of R1 commutes
exactly because it swaps both complete identical copies; its local replacement
cannot inherit that theorem merely by being gauge invariant.

SC4's actual magnetic charge halo and Schur residual are a compatible place
to quantify the missing local error. They do not make (R5.5) vanish. A future
construction must retain charge transitions, full multiplicities and actual
Perron/source law, or prove a paid approximate intertwining estimate.

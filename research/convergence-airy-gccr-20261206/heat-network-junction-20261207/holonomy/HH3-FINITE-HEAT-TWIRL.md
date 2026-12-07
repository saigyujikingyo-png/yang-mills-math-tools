# HH3 — Finite conjugation heat, all-spin handle bounds, and the two-arm scale

Status: **PROVED-DRAFT**; stated rational certificate is
**EXACT-FINITE-CERTIFICATE**. Actual four-dimensional conditional channel
input and physical mass gap: **OPEN**.

## 1. Trigger and primary retrieval

`HH3-trigger.json` was recorded before retrieval. HH2 still required a
conditionally Haar handle arm, although all arms of a four-dimensional
loop network interact with other faces. The next operation is an
incomplete positive conjugation average, retaining both arm laws.

Actual source read: Aniello–Kossakowski–Marmo–Ventriglia,
arXiv:1002.3507v1, §4, definition (4.9), proposition 4.2, Hilbert–Schmidt
contraction (4.16)–(4.17), convolution-to-composition argument
(4.18)–(4.24); §5 theorem 5.1, Gaussian generator (5.69), (5.76).
The source proves how a group probability convolution semigroup acts by
unitary conjugation. It does not prove a Yang–Mills mass gap or turn a
Wilson face into an independent Brownian loop. The concrete SU(2)
representation calculation and class estimate below are our adaptation.

## 2. Exact channel and its nonscalar rate

For the d-dimensional SU(2) irrep, define the positive-time conjugation
channel on its matrix space by

\[
 \Phi_{s,d}(X)=\int H_s(A)D_d(A)X D_d(A)^*dA,\quad s>0.
 \tag{HH3.1}
\]

The word “positive” here first means completely positive as a quantum
channel. In addition, because the heat measure is central and symmetric,
this particular map is a positive self-adjoint **Hilbert–Schmidt
operator**. The latter property is not automatic for an arbitrary
random-unitary channel and is the property used below.

The conjugation representation is

\[
 \operatorname{End}(V_j)\cong V_j\otimes V_j^*
 =\bigoplus_{\ell=0}^{d-1}V_\ell.
\]

Let P_ℓ be the orthogonal projections. Under HH1's metric,

\[
 \Phi_{s,d}=\sum_{\ell=0}^{d-1}e^{-2\ell(\ell+1)s}P_\ell,
 \qquad P_0X=(\operatorname{tr}X/d)I.\tag{HH3.2}
\]

The sum of the sector dimensions is
`Σ_{ℓ=0}^{d−1}(2ℓ+1)=d²`, so no matrix modes are omitted.
In particular

\[
 0\preceq\Phi_{s,d}-P_0
 \preceq e^{-4s}(I-P_0)\quad\text{on Hilbert--Schmidt space}.\tag{HH3.3}
\]

This is the integer-spin adjoint gap in the conjugation channel. It is
not the Hamiltonian spectrum of four-dimensional Yang–Mills.

## 3. A handle with both arms non-Haar

Let A have normalized law `H_s(A)dA`, and B have a normalized central
probability law μ, independent of A. Put `q_d=Eμ|χ_d(B)|²/d²` and

\[
 u_d(s,\mu)=\frac1dE\chi_d([A,B]).
\]

**Theorem HH3.1.** The commutator law is central and

\[
 E D_d([A,B])=u_d I_d,\qquad
 q_d\le u_d\le e^{-4s}+(1-e^{-4s})q_d.\tag{HH3.4}
\]

**Proof.** With `X=D_d(B)`, cyclicity of trace gives
`E_A χ_d([A,B])=⟨X,Φ_s,d X⟩HS`. The scalar component has squared norm
`|χ_d(B)|²/d`, while `||X||HS²=d`. Apply (HH3.3), divide by d, and average
over μ. Centrality follows from simultaneous conjugation invariance. □

The trace inequality in this proof remains valid for any specified A law
whose conjugation map satisfies the operator bounds (HH3.3) with some ε
in place of `e^(−4s)`. To retain the **scalar matrix expectation** and the
class formula (HH3.7), additionally require the A law to be central
(with the central B law and independence already stated), or explicitly
assume `E D_d([A,B])=u_d I_d` for every d. The Hilbert–Schmidt operator
inequality alone does not imply this scalar property for a noncentral
A law. Under these combined conditions replace `e^(−4s)` by ε. This is a
potentially measurable conditional channel condition, stronger than
ordinary positivity of the A density, that must be checked under the
actual retained source.

For `μ=H_t(B)dB`, HH2 gives

\[
 u_d(s,t)\le e^{-4s}+(1-e^{-4s})\min\{1,K(t)/d^2\}.
 \tag{HH3.5}
\]

If K(t)<4, every nontrivial irrep satisfies

\[
 u_d(s,t)\le\rho(s,t):=e^{-4s}+(1-e^{-4s})K(t)/4<1.
 \tag{HH3.6}
\]

Both priors are explicit. A bridge to a noncentral endpoint or a common
shared-face factor is not silently replaced by `H_s` or `H_t`.

## 4. Closed class network and an all-tail certificate

Take g independent pairs with these priors, and one closed heat core
`H_T((-1)^m∏[A_i,B_i])`. This is a fully specified finite positive
multi-factor loop network. Conditional versions allow an exterior R and
the exact common scalar weighting of HH2.7; no independence is claimed
after the heat core is inserted.

The exact class masses are

\[
 Z_m(T;s,t)=\sum_{d\ge1}(-1)^{m(d-1)}d^2e^{-\lambda_dT}u_d(s,t)^g.
 \tag{HH3.7}
\]

All coefficients preceding the center sign are nonnegative. Consequently

\[
 0\le b_g(T;s,t)
 \le\rho(s,t)^g\sum_{\substack{d\ge2\\ d\text{ even}}}
 d^2e^{-\lambda_dT}
 \le\rho(s,t)^g[H_T(I)-1].\tag{HH3.8}
\]

**Certified example.** Let s=t=1, T=1/16, g=12. These are all group heat
parameters, with 24 explicit SU(2) integrations, or 72 unreduced real
coordinates. HH2's rational `q*=23/1250` and `K*` yield

\[
 \rho(1,1)\le\rho_*:=q_*+(1-q_*)K_*/4
 =0.2773537279\ldots .
\]

The checker bounds the entire heat trace by a finite sum through d=24
plus a decreasing-ratio tail and proves

\[
 H_{1/16}(I)<82.758311<100,\qquad
 \rho_*^{12}H_{1/16}(I)<1.714825\cdot10^{-5}<1/40000.\tag{HH3.9}
\]

Even the coarser `100 ρ*^12=2.072088e−5` passes. All comparisons are
rational inequalities using Taylor bounds for exponentials and geometric
tails; the displayed decimals are for reading only. The less precise H
rather than H−1 is intentional and safe.

For clarity, the finite sum used to certify the **heat trace** is not a
replacement of the physical spin space. It comes with a rigorous infinite
tail, and (HH3.8) applies to all d.

## 5. The exact two-arm weak-diffusion cost

For d=2 the conjugation space contains only spin zero and spin one, so
the upper bound in (HH3.4) is exact. Since
`q_2(t)=(1+3e^(−4t))/4`,

\[
 u_2(s,t)=1-\frac34(1-e^{-4s})(1-e^{-4t}).\tag{HH3.10}
\]

An independent quaternion check uses
`Re[A,B]=1−2|a_vec×b_vec|²`, isotropy of independent arm directions,
and `E|a_vec|²=3(1−e^(−4s))/4`.

Thus, as s,t↓0,

\[
 1-u_2(s,t)=12st+O(s^2t+st^2).\tag{HH3.11}
\]

If one only has s=c_s/β, t=c_t/β, the fundamental commutator attenuation
is of order β⁻², not order one. Even suppressing the isolated fundamental
coefficient below a fixed tolerance by identical independent handles
requires g of order β². This observation concerns this coefficient and
this model; by itself it is not a lower bound for the final normalized b
or a no-go theorem for the actual Wilson measure.

In particular ETD17's positive face-prefix `1/(16β)` does not supply the
fixed `s=t=1` holonomy priors used in (HH3.9). Establishing coarse
noncommuting holonomy spread, while retaining the side factors, is the
missing physical input. A classical noncommuting twist-eater or the
mere availability of a representation gap does not prove that input.

## 6. Abelian and source controls; gate return

For U(1), each representation is one-dimensional, its conjugation channel
is the identity on its whole matrix space, and every commutator is one.
The bound through a nonscalar sector is unavailable and the actual class
ratio remains `H_T(−1)/H_T(1)`, independent of g,s,t. The nonabelian
separation is exact, but it is a separation of the stated networks, not
a proof of continuum confinement.

The exact four-dimensional identity HH1.5 retains every shared face,
source, clock, global twist and boundary charge. To use HH3 one must show
that the resulting conditional handle law has the product/mixture and
channel conditions above, or price a relative comparison of both class
integrals. Arbitrary center-even interactions do not ensure these
conditions, as HH2's concentrating side law already shows. A chosen
surface carrying the restriction of a global cocycle does not eliminate
the cocycle's other support.

**Returned quantitative target:** under the actual common exterior law,
control the all-representation conditional conjugation multipliers and
collision moments, then the common class-weighted average of (HH3.8).
This is more specific than asking all auxiliary clocks to be large and
more permissive than demanding a free Haar handle; it remains a genuine
nonabelian conditional dynamical estimate to prove. No P1, P2 or P3
physical gate is promoted by this packet.

## Sources

- P. Aniello, A. Kossakowski, G. Marmo, F. Ventriglia, *Brownian motion on
  Lie groups and open quantum systems*, arXiv:1002.3507v1,
  <https://arxiv.org/pdf/1002.3507v1>, §4 and theorem 5.1 as specified above.
- E. Chang et al., arXiv:2105.00709v1 §2.1,
  <https://arxiv.org/pdf/2105.00709v1>, used for the finite SU(2)
  Clebsch–Gordan decomposition. Our heat spectral multipliers are derived
  with the repository's unit-S3 convention, not copied from a differently
  normalized channel literature.

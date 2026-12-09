# R2 — exact regional states and small local curvature still allow zero vacuum overlap

2026-12-09. **PROVED-DRAFT**, conditional only on ETD39's stated
vacuum spatial-deficit input and this packet's BA3 kinematic magnetic
block theorem. No assumption of a complete physical gap is made.
This is one new obstacle/source/return following R1 and BA3; the
intermediate polygon and phase estimates are not separate events.

## 1. The new question

R1's center-flipped state reverses a crossing plaquette and therefore has
large local curvature. Does adding the requirement of small deficit of
EVERY original spatial plaquette fix the joint vacuum reference? The
answer is still no. A slow phase rotation across the whole thermal charge
range can be exactly orthogonal to the vacuum while its local magnetic
cost remains of the same O(beta^(-1)) order.

Fix an actual original-edge cut, a switch vertex x, the actual normalized
top vector Omega of the kinetic Gram G, and its partial charges Q_m at x.
Assume the inherited vacuum estimate

\[
\langle\Omega,(1-W_p)\Omega\rangle\le\varepsilon,
\qquad\varepsilon=C_{\rm vac}/\beta                         \tag{1}
\]

for every original spatial plaquette p. This is the vacuum-only variant
of ETD39-R1: ordinary periods >=4, untwisted/unpinned Wilson law, actual
kinetic image, AT2/ETD36 dependencies. It does not require the all-window
reflection-positivity input used in R1's physical-time Rayleigh estimate.
Take beta large enough that sqrt(2 epsilon) <= 1/(4 pi).

## 2. Actual magnetic blocks and a small phase-gradient price

For a plaquette p switching at x, BA3 proves on the full original raw-edge
space (and hence its Gauss subspace)

\[
Q_jW_pQ_m=0\ (j\ne m\pm1),\qquad
\|Q_{m+1}W_pQ_m\|\le\tfrac12.
\tag{2}
\]

Put \(B_m=2Q_{m+1}W_pQ_m\), a contraction between the COMPLETE charge
spaces, including their infinite internal multiplicities. For any unit
physical vector psi, psi_m=Q_m psi, the exact form is

\[
\begin{split}
d_p(\psi)&:=\langle\psi,(1-W_p)\psi\rangle\\
&=\tfrac12\|\psi_0\|^2+
\tfrac12\sum_{m\ge0}\left[
\|\psi_{m+1}-B_m\psi_m\|^2+
\|(I-B_m^*B_m)^{1/2}\psi_m\|^2\right].
\end{split}                                                   \tag{3}
\]

All sums converge by the contraction bound. This is an original
magnetic form, not a replacement by independent scalar charge variables.
For any real phases phi_m define the physical unitary

\[
U_\phi=\sum_{m\ge0}e^{i\phi_m}Q_m,
\qquad s_\phi=\sup_m|e^{i\phi_{m+1}}-e^{i\phi_m}|.
\]

In the direct sum of the terms in (3), align each phase by a diagonal
unitary before applying the triangle inequality. Only the B_m term
changes; its total squared norm is at most s_phi^2. Thus

\[
\boxed{\sqrt{d_p(U_\phi\psi)}
\le\sqrt{d_p(\psi)}+s_\phi/\sqrt2.}                          \tag{4}
\]

For any plaquette not switching at x, W_p commutes with the whole partial
gauge action and hence with U_phi; its deficit is unchanged.

The scalar norm part of (3) gives BA3's actual atom bound. If
u_m=||Q_m psi||, then

\[
\sum_{m\in\mathbb Z}(u_{m+1}-u_m)^2\le2d_p(\psi),
\quad u_m=0\ (m<0),\quad \sum_m u_m^2=1.
\]

Split the telescoping sum for u_j^2 on both sides of j, then use
Cauchy–Schwarz and \(\sum(u_{m+1}+u_m)^2\le4\). This proves

\[
\sup_m\|Q_m\psi\|^2\le\sqrt{2d_p(\psi)}.
\tag{5}
\]

In particular the exact vacuum probabilities p_m=||Q_m Omega||^2
satisfy p_max <= sqrt(2 epsilon). This result is credited to BA3,
not recounted as a root event.

## 3. A countable closed polygon with prescribed vacuum probabilities

The prescribed-side cyclic-polygon proof provides the construction
mechanism; the small-atom, countable and uniform-gradient version needed
here is proved directly. Let p_m >=0, sum p_m=1 and
delta=sup p_m <=1/(4 pi). Define on
\(R\in[1/(2\pi),1/\pi]\)

\[
f(R)=\sum_m 2\arcsin\frac{p_m}{2R}.
\]

The terms are dominated by a constant times p_m, so f is continuous.
At R=1/(2 pi), arcsin t >=t gives f(R)>=2 pi. At R=1/pi, the
arguments are <=1/8, so arcsin t <=t/sqrt(1-t^2) gives
f(R)<=pi/sqrt(1-1/64)<2 pi. Hence there is an R in this interval with
f(R)=2 pi. Uniqueness is not needed (strict decrease also gives it).

Set

\[
\alpha_m=2\arcsin[p_m/(2R)],\quad
\vartheta_m=\sum_{j<m}\alpha_j,\quad
e^{i\phi_m}=i\,e^{i(\vartheta_m+\alpha_m/2)}.
\]

Zero probabilities cause no problem: assign alpha_m=0 and use the same
formula. The corresponding chords telescope:

\[
p_m e^{i\phi_m}
=R(e^{i\vartheta_{m+1}}-e^{i\vartheta_m}),\qquad
\boxed{\sum_m p_m e^{i\phi_m}=0.}                            \tag{6}
\]

Absolute convergence follows from sum p_m=1. The limiting angle is
2 pi, so the last vertex equals the first, even for an infinite sequence.

Because p_m/(2R)<=pi delta<=1/4,

\[
\alpha_m\le\frac{8\pi}{\sqrt{15}}p_m<7p_m.
\]

Therefore

\[
|\phi_{m+1}-\phi_m|=(\alpha_m+\alpha_{m+1})/2\le7\delta,
\qquad\boxed{s_\phi\le7p_{\max}.}                           \tag{7}
\]

The continuously lifted phases wind once across the charge range, even
though each adjacent difference is small.

## 4. Return to the complete actual Wilson vector

Apply this construction to the exact vacuum probabilities and set

\[
v=U_\phi\Omega.
\]

Then v is normalized and physically Gauss invariant. By (6),

\[
\boxed{\langle\Omega,v\rangle=0.}                            \tag{8}
\]

Since U_phi is a function of the L-side boundary Casimir, it acts on the
L raw-edge Hilbert space alone. The Gauss reduced state commutes with
every Q_m. The partial-trace argument of R1 therefore proves

\[
\boxed{\rho_L[v]=\rho_L[\Omega],\qquad
       \rho_R[v]=\rho_R[\Omega].}                           \tag{9}
\]

All joint boundary charge probabilities and every within-charge reduced
multiplicity matrix on either side are unchanged as well. The joint
purification and its relative cross-charge phases do change. For a crossing plaquette,
(1), (4), (5) and (7) give

\[
\sqrt{d_p(v)}\le\sqrt\varepsilon
 +7\sqrt{2\varepsilon}/\sqrt2=8\sqrt\varepsilon.
\]

Consequently EVERY original spatial plaquette, including all other
crossing plaquettes at x, obeys

\[
\boxed{\langle v,(1-W_p)v\rangle\le64C_{\rm vac}/\beta.}      \tag{10}
\]

The noncrossing faces even retain their exact vacuum expectations.
The statement is volume independent, uses the full actual vector, and
does not delete any magnetic interaction or change the Wilson operator.

For any N >=1, v is orthogonal to the actual top vector of G^N, so

\[
\|P_{v^\perp}G^NP_{v^\perp}\|=\lambda^N,
\qquad
\frac{\|P_{v^\perp}G^NP_{v^\perp}\|}{\langle v,G^Nv\rangle}
\ge1.                                                       \tag{11}
\]

Thus this vector cannot be used as a one-dimensional vacuum deflation
direction with a certificate below one, despite (9)–(10) and its
O(beta^(-1/2)) adjacent charge-phase gradients.

## 5. Scope and the concrete remaining requirement

This result is a no-go for identifying a coherent vacuum solely through
complete separate-region data plus the order of local curvature/charge
coherence estimates. It does NOT say that v is in the physical low-energy
window, that its physical mean energy is bounded, or that the actual gap
vanishes. These are different, unpaid spectral assertions. In particular
small plaquette deficit is not a physical-energy cutoff.

The good actual joint constructions in DV1–DV2 evade this obstruction by
using the original transfer to fix coherent phases, rather than choosing
arbitrary compatible gluing phases. Their growing-model comparison still
needs the prescribed four-dimensional simultaneous refinement bound.
The phase construction is not specifically a non-Abelian confinement
mechanism; only its actual SU(2) charge-block implementation is used here.

## 6. Primary proof read and exact adaptation

H. Kourimska, L. Skuppin, B. Springborn, *A variational principle for cyclic
polygons with prescribed edge lengths*,
[arXiv:1506.08069v2](https://arxiv.org/pdf/1506.08069v2), section 2,
Theorem 1, equations (6)–(7), and Propositions 2.1–2.5 with their proofs
were read after the R2 trigger. The finite theorem is an existence result
under polygon inequalities. Here a stronger small-atom assumption permits
a direct central-angle proof with an explicit radius interval, countably
many sides and the adjacent phase bound (7). No claim that the cited
paper proves a Wilson theorem or our infinite weighted phase result.

The original-link Gauss reduced-state proof was read in R1's primary
sources. BA3's PW/Gegenbauer block theorem is separately proved and
audited in this same packet. Numerical phase closure and continuous
one-face Wilson diagnostics check the construction; they do not replace
the analytic countable argument.

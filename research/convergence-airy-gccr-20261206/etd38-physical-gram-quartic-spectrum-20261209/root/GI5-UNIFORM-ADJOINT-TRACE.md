# GI5 — a beta- and volume-uniform actual adjoint Green trace

2026-12-09. **PROVED-DRAFT.** This is a non-Abelian spatial response estimate
under the complete physical source law. The bounded trace is deliberately
NOT identified with a physical spectral gap.

## Trigger and source mechanism

GI4 bounds the worst classical inverse. Replacing all modes by that worst
mode overpays the normalized trace in dimension3. Read Güneysu–Keller–Schmidt,
arXiv:1301.1304v3, Section5.1 Feynman–Kac representation and Theorem5.2(a)
with proof. Its scalar magnetic semigroup domination motivates the exact
finite-dimensional orthogonal-walk proof below; a vector extension is proved
here, not silently assumed from the U(1) source. The new return combines
three-dimensional heat counting, actual dense anchors, Neumann bracketing
and the already paid inverse tail.

Let beta>=0, `C_beta=32(1+6 beta)`, and

\[
 r=\lceil\sqrt{C_\beta}\rceil\ge6.
\]

Assume every spatial period has `floor(N_j/4)>=r`, which holds eventually
along the stipulated fixed-positive-physical-size logarithmic-beta refinement.
Partition into the GI3 boxes with side lengths between4r and8r-1.
Let `L_U` be the spatial adjoint connection Laplacian and define

\[
 \mathcal G(U)=\frac1{3V}\operatorname{Tr}L_U^{-1}.
\]

There is an explicit universal finite C_star, independent of beta, spatial
volume, static signs and middle-bridge endpoints, such that

\[
 \mathbb E_{\rm bridge}\mathcal G\le C_* ,\qquad
 \boxed{P_\theta M_{\mathcal G}P_\theta
                \preceq C_*\theta^{-2}P_\theta.}        \tag{GI5.1}
\]

The same unsourced bound holds for the actual periodic4D Wilson law. The
spectral-window version uses its own exact original physical transfer from
GI2; no independent links or unknown vacuum comparison is inserted.

## 1. Exact vector heat domination

On a finite box with Neumann edge set, write `L_Q=D-B_U` where D is scalar
degree times I3 and B_U has the orthogonal transports as off-diagonal blocks.
The convergent time-ordered Duhamel expansion of exp[-t(D-B_U)] is a sum
over graph walks. Every scalar coefficient is nonnegative, and each product
of transports has operator norm1. Taking block norms termwise yields

\[
 \|(e^{-tL_Q})_{xy}\|\le(e^{-t\Delta_Q})_{xy},\qquad
 \operatorname{Tr}e^{-tL_Q}\le3\operatorname{Tr}e^{-t\Delta_Q}. \tag{GI5.2}
\]

This argument is valid for arbitrary connections, independently of their
Wilson distribution. It is a semigroup/kernel bound, not form order between
the vector and scalar matrices.

## 2. Count the scalar modes instead of replacing them by one mode

For side lengths ell_j and M=|Q| the exact scalar Neumann eigenvalues give

\[
 \frac1M\operatorname{Tr}e^{-t\Delta_Q}
 =\prod_{j=1}^3\frac1{\ell_j}
   \sum_{k=0}^{\ell_j-1}e^{-4t\sin^2(\pi k/(2\ell_j))}
 \le\frac{32}{M}+t^{-3/2}.                              \tag{GI5.3}
\]

Indeed sin(pi k/(2ell))>=k/ell, the one-dimensional sum is at most
`1+ell sqrt(pi)/(4sqrt(t))`, and the aspect ratio is<=2. Apply
`(a+b)^3<=4(a³+b³)` and `4(sqrt(pi)/4)^3<1`.
The normalized trace is also at most1.

On the dense-anchor good event, `lambda_min(L_Q)>=1/K_r`, with
`K_r<=65552(C_beta+r²)` from GI3. Spectral calculus and (GI5.2) give
`Tr e^-tLQ <=3 e^-t/(2K_r) Tr e^-(t/2)DeltaQ`. Integrating small times
using1 and large times using(GI5.3) yields

\[
 \frac1{3M}\operatorname{Tr}L_Q^{-1}
 \le1+4\sqrt2+\frac{64K_r}{M}
 \le1+4\sqrt2+\frac{131104}{r}.                         \tag{GI5.4}
\]

Here M>=64r³ and C_beta<=r². This is where spatial dimension3 is used:
`integral_1^infinity t^-3/2 dt=2`.

## 3. Pay the bad box without a hidden cutoff

Each box contains the actual four-holonomy patch of GI1. The full loop/stem
witness proof GI4 applies using coordinate paths inside Q with D_Q<=24r.
With `c2=3*4^(2/3)` and C0=320,

\[
 \mathbb E_{\rm bridge}[\lambda_{\min}(L_Q)^{-2}]
 \le8M^2(C_0^2c_2C_\beta^2+(24r)^2).
\]

The good event fails with probability at most exp(-r³/16), uniformly in the
actual middle bridge. Cauchy–Schwarz therefore bounds the contribution of
the bad event to the normalized inverse trace by

\[
 1024\sqrt2\,r^3\bigl(320\sqrt{c_2}\,r^2+24r\bigr)
             e^{-r^3/32}.                              \tag{GI5.5}
\]

Use M<=512r³ and C_beta<=r². The good bound plus(GI5.5) is bounded uniformly
over r>=6. One entirely explicit, conservative choice is

\[
 C_* =1+4\sqrt2+131104/6
 +1024\sqrt2\left[320\sqrt{c_2}(160/3)^{5/3}e^{-5/3}
                  +24(128/3)^{4/3}e^{-4/3}\right].      \tag{GI5.6}
\]

This uses `sup_(r>0) r^k exp(-r³/32)=(32k/3)^(k/3)exp(-k/3)`.
The constant is not optimized and is not a useful numerical physical mass.

## 4. Restore the whole connected original slice

Deleting edges between the boxes gives genuine finite-dimensional form
order `L_U >= direct_sum_Q L_Q`. Each L_Q is strictly positive almost surely
by GI1. Inverse order reverses, so

\[
 \frac1{3V}\operatorname{Tr}L_U^{-1}
 \le\sum_Q\frac{|Q|}{V}\frac1{3|Q|}\operatorname{Tr}L_Q^{-1}.
\]

Expectation is linear; boxes do not need to be independent. The individual
conditional estimates hold uniformly while every original Wilson face,
including the faces across the box boundary, remains in the probability
law. Only the tested classical energy discarded edges. This proves the
uniform bridge expectation. GI2 proves the full-source Loewner estimate.

## Mandatory controls and the physical limit

For the U(1) adjoint action the constant vector is an exact zero mode and
the unregularized inverse is undefined; the SU(2) anchor input is essential.
On the other hand, even a massless scalar Gaussian in spatial dimension3
has a finite infinite-volume diagonal Green integral, since near k=0
`integral d³k/|k|²` is finite. Its spectral bottom is still zero.
Consequently a bounded(GI5.1), even under all physical low-energy sources,
does not prove a physical gap. It supplies a paid non-Abelian geometric
response for a future transport argument. Center-gluing signs, full signed
source propagation and neutral dynamics still require their actual estimates.

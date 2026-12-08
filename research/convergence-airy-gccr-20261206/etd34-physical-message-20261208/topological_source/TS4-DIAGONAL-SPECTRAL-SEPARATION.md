# TS4 — a massive model separates diagonal admission from spectral gap

Status: PROVED-DRAFT. Countercontrols below are not four-dimensional
Wilson laws. The final adapter applies to the actual positive transfer.

## Trigger and primary mechanism

TS3 identifies the full single-slice source norm as a heat-diagonal
essential supremum. A spectral gap alone need not pay it when the
ground-state density is small. Davies–Simon, JFA 59 (1984), §3,
Theorem 3.2 and proof, identifies the additional intrinsic diagonal
control. No Wilson refinement version is imported.

## Exact massive Gaussian control

Let H=−d²/dx²+x² on L²(R,dx), and let C be parity. Energies are 2n+1,
so the normalized centered transfer norm at time t is exp(−2t)<1.
DLMF 18.18.28 with Hermite-function weights gives
\[
K_t(x,y)=\frac1{\sqrt{2\pi\sinh2t}}
 \exp\!\left[-\frac{(x^2+y^2)\cosh2t-2xy}{2\sinh2t}\right].
\]
Writing d_±=(K_t(x,x)±K_t(−x,x))/2 gives exactly
\[
\boxed{\frac{d_-}{d_+}(t,x)=
 \tanh\!\left(\frac{x^2}{\sinh2t}\right),\qquad
 \sup_x d_-/d_+=1\quad(t>0).}                       \tag{TS4.1}
\]
The odd/even thermal trace ratio is exp(−2t). Even sources localized near
±R approach the diagonal supremum. Thus a physical gap does not imply
uniform single-slice signed-source admission, even for a known massive
Gaussian. This is a criterion counterexample, not a Yang–Mills no-go.

## Compact strictly positive control

For 0<δ<1/2 and 0<ε<min(δ,1/2), set
\[
P_\epsilon=\begin{pmatrix}1&\epsilon\\\epsilon&\delta\end{pmatrix},
\quad M_\epsilon=\begin{pmatrix}\epsilon^2&0\\0&(1-\epsilon)\delta\end{pmatrix},
\quad
A_\epsilon=\tfrac12
\begin{pmatrix}P_\epsilon+M_\epsilon&P_\epsilon-M_\epsilon\\
P_\epsilon-M_\epsilon&P_\epsilon+M_\epsilon\end{pmatrix}. \tag{TS4.2}
\]
The center swaps the two two-point copies. Every matrix entry is positive,
and all eigenvalues are positive. Even and odd blocks are P and M.
The Perron root λ_+≥1; the other even eigenvalue is below δ and both
odd eigenvalues are at most δ. Therefore the normalized centered
physical norm is at most δ uniformly in ε.

On either member of the rare second center orbit,
\[
r_-(N)=\frac{[(1-\epsilon)\delta]^N}{(P_\epsilon^N)_{22}}
 \longrightarrow1\quad(\epsilon\downarrow0)          \tag{TS4.3}
\]
at every fixed N. The thermal odd/even ratio is at most 2δ^N.

For growing time choose ε=δ^N, N≥2. Every path contributing to
(P^N)_22−δ^N contains at least two off-diagonal factors, while all
diagonal factors are at most one. Thus
\[
0\le(P_\epsilon^N)_{22}-\delta^N
\le(1+\epsilon)^N-1-N\epsilon
\le\tfrac12N^2\epsilon^2e^{N\epsilon}.
\]
It follows that r_-(N)→1, while the actual centered spectral norm at N
steps is at most δ^N→0. All rare-coordinate and sector normalization
is explicit. The source selecting the rare orbit is center even.

## Exact missing diagonal price

For an actual compact positive transfer A, let Ω>0 be its normalized
Perron vector, λ0 its eigenvalue, and q_e(n)=||E_e(A/λ0)^n||.
For m≥1 put
\[
U_m=\sup_x\frac{A^{2m}(x,x)}{\lambda_0^{2m}\Omega(x)^2}.
\]
For N≥2m, the positive spectral expansion gives
\[
d_e(N;x)\le\lambda_0^{N-2m}q_e(N-2m)A^{2m}(x,x),\quad
d_0(N;x)\ge\lambda_0^N\Omega(x)^2.
\]
Hence
\[
\boxed{\|r_e(N)\|_\infty\le
 \min\{1,U_m q_e(N-2m)\}.}                           \tag{TS4.4}
\]
The sector-specific diagonal d_e(2m;x) can sharpen U_m.
U_m is finite at every fixed compact Wilson lattice, but a refinement
bound is extra input. It diverges in the compact rare-state family
and is infinite for the oscillator. This is the actual normalization
price that an inference from a spectral norm had omitted.

The operator proof is direct: E_e A^{N−2m} is bounded above by
λ0^{N−2m} q_e(N−2m)I on its sector; sandwich with A^m and evaluate
its continuous positive diagonal. The neutral diagonal includes the
positive Perron contribution λ0^N Ω².


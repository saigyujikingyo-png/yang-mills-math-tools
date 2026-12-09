# SL1 — Complete physical-window variance on the actual filled cactus

2026-12-09. **PROVED-DRAFT.** This extends the source scope of ETD41-BCV SV2
from its determinant family to the complete actual spectral window. It does
not improve the inherited cactus gap, replace a target cubic lattice by a
cactus, or prove a four-dimensional fixed-physical-time bound.

## 1. Actual model and source law

Use precisely SV1's connected filled-square cactus: M disjoint original
four-edge magnetic squares joined by an original bridge tree. Every
original square magnetic term and every square/bridge temporal Wilson
factor is retained. After the exact continuous tree integration and final
single simultaneous Gauss projection,

\[
 P_M=T_M R G,\qquad T_M=P_\beta^{\otimes M},\qquad
 \mu_M=\pi_\beta^{\otimes M}.
 \tag{1}
\]

Here P_beta is the complete rooted square Doob transfer, pi_beta is its
true Perron probability law, R is the correlated original bridge rotation
operator, and G imposes the true remaining Gauss singlet. All three
operators commute. R and G are contractions. The physical operator P_M
is positive and reversible. Equation (1), including its stationary law,
is inherited from SV1; it is not an independence assertion about the
physical transition rows.

Let Q_0 be the projection onto the constant rooted vacuum, Q_1=I-Q_0 and

\[
 q_\beta=\|P_\beta Q_1\|<1,\quad
 \kappa_\beta=e^{4\beta},\quad
 B_\beta=\kappa_\beta-1.
 \tag{2}
\]

The actual rooted one-step Doob density obeys p_beta(u,v)<=kappa_beta.
For theta in (0,1), let

\[
 F_{\theta,M}=1_{[\theta,1]}(P_M)-Q_{\rm vac},\qquad
 d=\max\{j\in\{0,\ldots,M\}:q_\beta^j\ge\theta\}.
 \tag{3}
\]

This is the entire centered physical window. All angular spins, radial
multiplicities, source phases and Gauss intertwiners in the window are
included. The defined graph has no winding electric sectors.

## 2. The new complete-window diagonal bound

For a subset S of the M cells define the orthogonal excitation-support
projection

\[
 Q_S=\bigotimes_{i\in S}Q_1\bigotimes_{i\notin S}Q_0.
\]

Every Q_S commutes with T_M, R and G. On its range, ||T_M||<=q_beta^{|S|}.
Hence F_theta,M Q_S=0 for |S|>d. More strongly, on the complete redundant
rooted space,

\[
 0\le F_{\theta,M}
 \le\theta^{-2}\sum_{1\le |S|\le d} T_M^2 Q_S.
 \tag{4}
\]

**Proof of (4).** Commuting compact self-adjoint operators can be
simultaneously diagonalized within each finite-dimensional nonzero
T_M eigenspace. If a physical eigenvector belongs to F_theta,M and has
T_M eigenvalue t, its P_M eigenvalue is t times an eigenvalue of RG of
modulus at most one, so t>=theta. The right side's multiplier is then
theta^{-2}t^2>=1. Off the selected physical window its multiplier is
nonnegative. Support cardinalities exceeding d cannot have P_M
eigenvalue at least theta. The constant support was removed on both
sides. Infinite orthogonal sums follow by the spectral theorem. ∎

The kernel of P_beta^2 Q_1 is p_beta^{(2)}(u,v)-1. On its diagonal,

\[
 p_\beta^{(2)}(u,u)-1
 =\int p_\beta(u,v)^2\,d\pi_\beta(v)-1
 \le\kappa_\beta-1=B_\beta.
 \tag{5}
\]

Taking diagonals of the continuous positive-semidefinite kernels in (4), the complete physical
projector diagonal K_theta,M(u) satisfies

\[
 \boxed{
 K_{\theta,M}(u)
 \le\theta^{-2}\sum_{j=1}^{d}\binom Mj B_\beta^j
 =:\mathcal K_{\beta,\theta,M}.}
 \tag{6}
\]

No factor theta^{-2} per cell is necessary: the actual total spectral
threshold is used before splitting excitation supports. The RHS counts
all radial/angular modes through their actual squared transition kernel;
it never imposes a guessed local representation cutoff.

To justify the diagonal passage without delta-function formalism, apply
(4) to normalized approximate evaluation vectors in local Haar charts.
The finite-rank spectral projector and the smoothing kernels on the RHS
are continuous, and the limit gives (6). Equivalently one may use their
positive reproducing-kernel inequality.

For any centered physical f in Ran F_theta,M, point evaluation and
Cauchy–Schwarz give |f(u)|^2<=K_theta,M(u)||f||^2. Its exactly admitted
two-replica source J_2 f=(f(u_1)-f(u_2))/sqrt(2) therefore obeys

\[
 \boxed{\|J_2f\|_\infty^2
 \le 2\mathcal K_{\beta,\theta,M}\|f\|^2.}
 \tag{7}
\]

This is one quadratic-form estimate for every coherent combination in
the complete window, not a basis-by-basis source estimate.

## 3. Exact signed source variance and its paid bound

Use SV2's actual two-assignment N-step law D_N, response R_N, scalar
amplitude form L_N and conditional variance form E_N. In particular

\[
 \|f\|^2-\|P_M^Nf\|^2
 =L_N(J_2f)+E_N(J_2f).
 \tag{8}
\]

The class observation of every cell has the inherited exact product
stationary law, even though the retained physical axes remain coupled.
Consequently the actual matching affinity bound is

\[
 \int(1-J_N)\,d\mu_M^{\otimes2}\le t_{\beta,N}^{M},
 \tag{9}
\]

with precisely the rooted class matching affinity t_beta,N of SV2.
Combining (7) and (9) pays

\[
 0\le L_N(J_2f)
 \le 2\mathcal K_{\beta,\theta,M}t_{\beta,N}^{M}\|f\|^2.
 \tag{10}
\]

Let q_cl,beta be the rooted nonconstant class norm and q_perp,beta the
rooted nonscalar angular norm. An actual physical singlet either has a
nonconstant scalar factor or at least two nonscalar factors. The exact
commuting bridge/Gauss contraction thus gives the inherited full bound

\[
 q_{M,\rm phys}\le
 Q_\beta:=\max(q_{\mathrm{cl},\beta},q_{\perp,\beta}^{\,2})<1.
 \tag{11}
\]

Use (8), (10), (11) to obtain the new complete-window form inequality

\[
 \boxed{
 E_N(J_2f)\ge
 \left[
 1-Q_\beta^{\,2N}
 -2\theta^{-2}\left(\sum_{j=1}^{d}\binom Mj
     (e^{4\beta}-1)^j\right)t_{\beta,N}^{M}
 \right]\|f\|^2,\quad f\in\operatorname{Ran}F_{\theta,M}.}
 \tag{12}
\]

The bracket may be negative; in that case only nonnegativity is asserted.
The statement includes the whole physical source covariance matrix, with
all source interference preserved.

## 4. Scaling and exact limitations

The inherited rooted cold limit gives q_beta->rho=3-2sqrt(2) and
Q_beta->rho^2. Fix theta and N. Choose q_bar in (rho,1) and let
d_bar=max{j:q_bar^j>=theta}. For sufficiently large beta, d<=d_bar.
For M>=1 and d_bar>=1,

\[
 \sum_{j=1}^{d}\binom Mj(e^{4\beta}-1)^j
 \le d_{\!*} M^{d_{\!*}}e^{4\beta d_{\!*}},
 \qquad d_{\!*}=\min(d_{\rm bar},M).
 \tag{13}
\]

SV2 supplies, for fixed N only, t_beta,N<=t_N^*<1. Thus a sufficient
actual full-window budget is

\[
 (-\log t_N^*)M
 \ge 4d_{\rm bar}\beta+d_{\rm bar}\log M
       +\log(2d_{\rm bar}\theta^{-2}/\varepsilon).
 \tag{14}
\]

It yields E_N(J_2f)>=(1-Q_beta^{2N}-epsilon)||f||^2 for the complete
window, with M=O_{N,theta}(beta+log epsilon^{-1}) after a logarithmic
threshold. Constants are not uniform in N. If d_bar=0 the centered
window is empty; this is explicitly a vacuous case, not a gap proof.

The source-space extension is substantive, but the full cactus spectral
gap was already known and used in (11). This is not a new independent
proof of that gap. The graph's true stationary product representation
and commuting bridge rotations are special. Original target crossing
faces destroy that argument and must be paid separately.

At physical depth N~1/a, the known t_N^* approaches one exponentially
quickly. Equation (14) is then not an admissible polynomial-volume
refinement estimate. Also theta(a)->1 eventually selects only the
vacuum of this fixed-cell gapped calibration model. Neither issue
permits transferring (12) to the target four-dimensional low spectrum.

## 5. Primary proof and novelty accounting

The obstacle was recorded before retrieval in TRIGGERS.md. Read Cohen
and Migliorati, arXiv:1608.00512v1, projector diagonal discussion printed
p.4, entire Section3 proof printed pp.8–9, and tensorized projector
density derivation Section5 printed pp.12–13. Their random sampling
theorem is not invoked as a Wilson result. The extracted mechanism is
that one projector diagonal controls every coherent source at once,
and product-basis support must be summed before any source is fixed.
The complete proof of the Wilson bound is above.

Novak–Sloan–Wozniakowski, *Tractability of Tensor Product Linear
Operators*, author PDF, Section3 tensor eigenpair construction printed
p.7 and Section4 printed pp.8–12 including the stated Theorem2 proof,
was also read. Its generic tractability conclusions are not imported.
The actual commuting physical spectral support step (4) is proved here.

One retained candidate event: SL1. Projector algebra, (13), checks,
literature refresh and inherited EX3/SV1/SV2 results earn no extra event.
Pending same-team review and concurrent deduplication.


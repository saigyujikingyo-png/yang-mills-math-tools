# CG1 — actual non-Gaussian vacuum versus every centered Gaussian covariance

Status: PROVED-DRAFT. This is a theorem on the original continuous Wilson
cactus control, conditional only on the explicitly cross-referenced
single-cell asymptotic proof in the growing-cold stream. It is not a
comparison to a three-dimensional spatial torus or a four-dimensional
continuum field. The actual connected graph and complete angular sectors
are retained.

## 1. Original graph, true vacuum, and a uniform complete gap

Use M filled four-link squares connected by original tree bridges, with
the kinetic and magnetic Wilson factors at the same beta. The exact
original-link integration in ETD38 NR3-D and ETD42 BW4 gives

\[
A_{\beta,M}=A_\beta^{\otimes M}R_\beta\Pi,\qquad
0\le R_\beta\Pi\le I.
\]

Here each A_beta is the full rooted one-square operator on L2(SU2), not
only its character subspace. R_beta retains correlated tree rotations,
commutes with every rooted cell operator, and fixes products of class
functions. Pi is the final simultaneous Gauss projection.

The rooted Perron vector Omega_beta is a unique positive class function.
Consequently the actual complete-physical Perron vector and root are

\[
\Omega_{\beta,M}=\Omega_\beta^{\otimes M},\qquad
\lambda_{\beta,M}=\lambda_\beta^M.
\tag{1.1}
\]

This is an exact conclusion for this graph, not an independent replacement
law. Relative-orientation states remain in the Hilbert space and in every
operator comparison.

The inherited full rooted cold-operator limit has one-step nonvacuum ratio
tending to r=3-2sqrt(2)<1. Hence there exist beta0 and q_*<1, independent
of M, such that the complete actual physical normalized operator satisfies

\[
T_{\beta,M}\le
|\Omega_{\beta,M}\rangle\langle\Omega_{\beta,M}|
+q_*(I-|\Omega_{\beta,M}\rangle\langle\Omega_{\beta,M}|).
\tag{1.2}
\]

Indeed the tensor product has this bound with the full rooted cell ratio;
the commuting positive contraction R_beta Pi fixes the Perron vector and
cannot increase the orthogonal-complement norm. One may take q_*=1/2 for
sufficiently large beta. No uniform bound on beta0 is needed beyond a
single fixed cell. The graph has no winding electric sectors.

## 2. A global exact Haar coordinate; no conditioned-Gaussian shortcut

Write U=cos(theta)I+i sin(theta) n.sigma, 0<=theta<pi, n in S2. Define

\[
r_\beta(\theta)=
\begin{cases}
\sqrt\beta\,\theta,&0\le\theta\le\pi/2,\\
\frac{\pi\sqrt\beta}{2}
\left[1-\log\frac{2(\pi-\theta)}{\pi}\right],
&\pi/2<\theta<\pi.
\end{cases}
\tag{2.1}
\]

The second line is a product: (pi sqrt(beta)/2) times the bracket. This
increasing C1 radial map takes SU2 minus one point onto R3, agrees exactly
with scaled normal coordinates in the inner hemisphere, and commutes with
conjugation. With x=r n, probability Haar is J_beta(r) dx, where

\[
J_\beta(r)=\frac1{2\pi^2}
\frac{\sin^2\theta(r)}{r^2}\frac{d\theta}{dr}.
\]

Thus U_beta f=sqrt(J_beta) f is an exact unitary onto L2(R3). There is no
discarded domain and no subsequent conditioning/normalization of a
Gaussian. A centered Gaussian wavefunction, with any positive covariance
and any quadratic phase, pulls back to a well-defined original-group
state. Only the simultaneously rotation-invariant such states are
physical; our bound holds for the larger family as well.

For the actual normalized cell Perron vector, the original positive kernel
and its root lower bound give

\[
|\Omega_\beta(U)|\le C\beta^{3/4}
\exp[-\beta(1-\operatorname{Re}U)/2].
\tag{2.2}
\]

To see this, apply Cauchy--Schwarz to the actual equation
A_beta Omega_beta=lambda_beta Omega_beta, use lambda_beta>=c>0,
Young's inequality for p_beta^{*4}, and
||p_beta||_2^2=F0(2beta)/F0(beta)^2<=C beta^{3/2}.
For every fixed p, (2.1) therefore gives the original-law outer bound

\[
\int_{\theta>\pi/2}r_\beta(\theta)^p
|\Omega_\beta(U)|^2\,dU
\le C_p\beta^{p/2+3/2}e^{-\beta}.
\tag{2.3}
\]

The finite integral of (1+|log(pi-theta)|)^p sin^2(theta) pays the chart
tail. In particular the positive fourth-cumulant coefficient and all
uniform moments up to order eight from the weighted cell expansion are
unchanged by this global completion.

Let p_beta(x)=|U_beta Omega_beta(x)|^2. It is centered and radial, and
the growing-cold calculation gives, with v_beta its coordinate variance,

\[
v_\beta\longrightarrow\frac1{\sqrt2},\qquad
\gamma_\beta:=E|X|^4-15v_\beta^2
=\frac{115\sqrt2}{128\beta}+O(\beta^{-2})>0.
\tag{2.4}
\]

Moreover E|X|^8 is bounded uniformly for large beta. The exact actual
M-cell vacuum distribution in this chart is p_beta^{tensor M}.

## 3. Candidate-adapted fourth-order invariant witness

Let q be ANY centered nondegenerate Gaussian density on R^(3M), with
covariance Sigma. No covariance condition number or matching marginal
variance is assumed. Write V_i=Sigma_ii for its 3 by 3 diagonal blocks,
C_ij=Sigma_ij, and K=||Sigma||.

For x in R3 define its Wick-ordered radial quartic relative to V by

\[
W_V(x)=|x|^4-2\operatorname{tr}(V)|x|^2-4x^TVx
+(\operatorname{tr}V)^2+2\operatorname{tr}(V^2).
\tag{3.1}
\]

Then E_q W_(V_i)(X_i)=0. If X has the ACTUAL cell law, isotropy gives

\[
E_p W_V(X)=\gamma_\beta+
(\operatorname{tr}(V-v_\beta I))^2+
2\operatorname{tr}((V-v_\beta I)^2).
\tag{3.2}
\]

The positive sign of gamma_beta is essential: adjusting a candidate's
diagonal variances cannot cancel the witness. Put

\[
Z=\sum_i W_{V_i}(X_i),\qquad
A=\sum_i\|V_i-v_\beta I\|_F^2.
\]

Then its two means differ by

\[
\Delta=E_pZ-E_qZ\ge cM/\beta+2A.
\tag{3.3}
\]

Wick contraction, derived from the normal-ordered exponential generating
function, gives the exact cross-block covariance

\[
\operatorname{Cov}_q(W_{V_i},W_{V_j})
=8[\operatorname{tr}(C_{ij}C_{ij}^T)]^2
+16\operatorname{tr}[(C_{ij}C_{ij}^T)^2].
\tag{3.4}
\]

For a PSD block covariance,
||C_ij||_F^2<=||V_i||_F ||V_j||_F. Put
D=diag(||V_i||_F I3). Schatten Hölder gives

\[
\sum_{ij}\|C_{ij}\|_F^4
\le\operatorname{tr}(D\Sigma D\Sigma)
\le K^2\operatorname{tr}(D^2)
=3K^2\sum_i\|V_i\|_F^2.
\]

Thus Var_q Z<=C K^2(A+M). Under the actual product vacuum, independence
in (1.1), the uniform eighth moment and (3.1) give
Var_p Z<=C(A+M). This independence is a proved vacuum property of this
specific connected graph, not an assumed property of a target Wilson
configuration ensemble.

## 4. Separation pays fidelity, including arbitrary covariance scales

For any two probability densities p,q and an event E,

\[
\int\sqrt{pq}\le\sqrt{q(E)}+\sqrt{p(E^c)}.
\tag{4.1}
\]

Take E={Z>Delta/2}. Chebyshev applied under each true law yields

\[
F_{\rm cl}(p,q):=\left(\int\sqrt{pq}\right)^2
\le 8\frac{\operatorname{Var}_p Z+\operatorname{Var}_q Z}{\Delta^2}
\le C\frac{\beta^2(1+K^2)}M.
\tag{4.2}
\]

The last step uses (A+M)/(A+M/beta)^2<=beta^2/M for beta>=1.
This already treats all globally correlated covariance matrices with a
uniform operator-norm bound.

An unbounded K cannot evade the result. For a unit top eigenvector e,
Y=e.X has actual mean0 and variance v_beta, while under q it is N(0,K).
With E={|Y|<=R},

\[
q(E)\le\sqrt{2/\pi}\,R/\sqrt K,\qquad
p(E^c)\le v_\beta/R^2.
\]

Choosing R=v_beta^(1/3) K^(1/6) in (4.1) gives

\[
F_{\rm cl}(p,q)\le C K^{-1/3}.
\tag{4.3}
\]

Combining the two estimates, splitting at
K=(M/beta^2)^(3/7), proves

\[
\boxed{\sup_{\Sigma>0}
F_{\rm cl}(p_\beta^{\otimes M},N(0,\Sigma))
\le \min\{1,C(\beta^2/M)^{1/7}\}.}
\tag{4.4}
\]

All constants are independent of M, beta and Sigma for beta>=beta0.
No optimality of the exponent1/7 is claimed.

For any normalized Gaussian wavefunction g with this position density,
including any quadratic phase, the triangle inequality gives
|<Omega,g>|^2<=F_cl. Thus (4.4) is also an original-Haar vacuum-overlap
bound. Physical centered Gaussian states are included. Arbitrarily
Gauss-projecting a noninvariant Gaussian creates a non-Gaussian state and
is not silently included in this family.

## 5. Actual spectral implication and simultaneous growth

For any N>=1 and F=|<Omega_(beta,M),g>|^2, (1.2) gives

\[
\mu_N=\langle g,T_{\beta,M}^Ng\rangle
\le F+q_*^N(1-F).
\]

Positivity and the exact vacuum give the independent lower bound
||P_(g^perp) T^N P_(g^perp)||>=1-F. Hence

\[
\boxed{q_{\rm def}(g,N)\ge
\frac{1-F}{F+q_*^N(1-F)}.}
\tag{5.1}
\]

If M/beta^2 tends to infinity, every centered Gaussian covariance has
F->0. For fixed N the liminf of its full vacuum-deflation certificate
is at least q_*^(-N)>1; if N also grows it diverges. Yet the actual full
operator retains the positive contraction margin (1.2).

This is now a SIMULTANEOUS beta/volume statement on the actual connected
control. In particular beta=c log M is included; it is not obtained by
interchanging a fixed-graph cold limit with volume. It identifies an
ansatz failure in a gapped model. It neither proves nor disproves the
physical mass gap, and it does not exclude a non-Gaussian boundary tensor.

The same-cell fourth correction must also be checked in U1; the compact
Wilson non-Gaussian effect alone is not a non-Abelian confinement mechanism.

## 6. Source and verification boundary

The primary Wick mechanism was read in Munthe-Kaas, Verdier and Vilmart,
"A short proof of Isserlis' theorem", 2025, complete sections1--2 including
Theorems1/3 and their proofs:
https://www.unige.ch/~vilmart/paper_isserlis.pdf
The anisotropic covariance formula (3.4) is independently derived here from
normal ordering and checked by exact rational pairing recursion. We do not
assume that Gaussian extremality holds for an arbitrary correlation measure.

All probability-separation, large-covariance and global-chart arguments
above are supplied explicitly. The new single-cell asymptotic coefficient
is credited to the growing-cold stream. This complete root chain counts as
one substantive return; its sublemmas, controls and tests do not add events.

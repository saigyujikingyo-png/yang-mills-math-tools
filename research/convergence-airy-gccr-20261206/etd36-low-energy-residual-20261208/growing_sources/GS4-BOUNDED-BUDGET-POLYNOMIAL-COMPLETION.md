# GS4 — Growing polynomial spaces retain bounded-budget shared-label locking

Status: **PROVED-DRAFT**. Actual continuous Wilson conditional result;
neither a full physical-energy counterexample nor an assertion about a
typical exterior. This completes, rather than recounts, JR5's smooth-source
obstruction inside arbitrarily slowly growing polynomial spaces.

## Statement

Let p_beta be GS1's coherent original eleven-face law. For every prescribed
integer degree ceiling D(beta)->infinity there are actual polynomial
amplitudes F_beta(u,v), of degree at most D(beta) in each sphere, such that

\[
 q(p_\beta^{F_\beta})\longrightarrow1,
 \quad D_{KL}(p_\beta^{F_\beta}\Vert p_\beta)\le11,
 \quad
 \frac{E_{p_\beta}(|\nabla_uF_\beta|^2+|\nabla_vF_\beta|^2)}
 {\beta E_{p_\beta}|F_\beta|^2}\le25                       \tag{1}
\]

for all sufficiently large beta. Coefficients may depend on beta.
The amplitudes can be chosen real, invariant under simultaneous sign
reversal of their two loop coordinates, and hence realized as legal
center-neutral gauge-invariant initial-slice Wilson-loop sources under
GS1's fixed flat toron exterior. Any additional diverging degree ceiling,
for example beta^(1/4), can be imposed simultaneously.

The constants11 and25 are convenient finite bounds, not optimal. This
does not disprove a sufficiently small entropy or gradient budget, and
these conditional budgets are not the physical Hamiltonian energy.

## 1. A Gaussian target with a common nonconstant label

The exact thermal chart of p_beta has selected coordinates
x=sqrt(beta)u1 and y=sqrt(beta)v1. Their limiting marginal is

\[
 d\gamma(x,y)=c\exp[-3(x^2+y^2)+xy]dx\,dy,
 \qquad\operatorname{Cov}_\gamma(x,y)=\frac1{35}
 \begin{pmatrix}6&1\\1&6\end{pmatrix}.                    \tag{2}
\]

Take G(x,y)=(xy)_+=max(xy,0). It belongs to Gaussian H1, is even
under (x,y)->(-x,-y), and its squared tilt has sign(x)=sign(y)
almost surely. Each sign is symmetric and nonconstant, so its maximal
correlation equals one. This function is only a target for approximation;
all admitted finite-beta amplitudes below are genuine polynomials.

Its normalization is positive. Comparing the positive and negative
quadrant densities in (2) gives

\[
 \|G\|_2^2\ge\tfrac12E_\gamma x^2y^2=19/1225,
 \quad E_\gamma|\nabla G|^2
 =E_\gamma[(x^2+y^2)1_{xy>0}]\le12/35.
\]

Consequently its normalized Gaussian gradient cost is at most420/19<23.

## 2. Hermite partial sums converge in the needed norm

Whiten (2) by z=Q^(1/2)(x,y), Q=[[6,-1],[-1,6]]. Expand G in
the normalized product Hermite basis of the standard Gaussian z law
and let P_N be its total-degree-N partial sum. Completeness follows
from Gaussian Fourier uniqueness: orthogonality to all polynomials
annihilates the entire Fourier transform, with termwise integration
justified by Gaussian exponential moments and Cauchy–Schwarz.

For completeness, H1 convergence is stronger than L2 completeness.
Gaussian integration by parts and the Hermite derivative recurrence give
the coefficient identity for weak derivatives

\[
 \langle\partial_iG,h_\alpha\rangle
 =\sqrt{\alpha_i+1}\,\langle G,h_{\alpha+e_i}\rangle
\]

in standard-Gaussian coordinates. Parseval therefore shows that the
H1 error is the tail of sum_alpha(1+|alpha|)|c_alpha|², which is finite.
The fixed whitening map preserves convergence of Euclidean gradient
norms. Simultaneous parity is preserved by total-degree projection.

It follows that normalized P_N²gamma tends in total variation to
G²gamma/||G||². Thus their sign correlations tend to one. Eventually

\[
 E_\gamma|\nabla P_N|^2/E_\gamma P_N^2\le24.              \tag{3}
\]

The Gaussian logarithmic Sobolev inequality, with covariance largest
eigenvalue1/5, gives

\[
 D_{KL}(\gamma^{P_N}\Vert\gamma)
 \le\tfrac25 E_\gamma|\nabla P_N|^2/E_\gamma P_N^2
 \le48/5.                                               \tag{4}
\]

This controls entropy without assuming L4 convergence of partial sums.

## 3. Return each polynomial to the actual Wilson law before diagonalizing

For fixed N put F_(beta,N)=P_N(sqrt(beta)u1,sqrt(beta)v1).
GS1's exact global action defect bound and its actual Haar chart imply
convergence of every fixed polynomial moment to (2). They also dominate
P_N² log(P_N²) by a fixed larger polynomial plus a constant, so the
actual normalized entropy converges to (4). At zeros use0 log0=0.
The exact spherical gradient identity is

\[
 \beta^{-1}(|\nabla_uF|^2+|\nabla_vF|^2)
 =(1-u_1^2)|\partial_xP_N|^2+(1-v_1^2)|\partial_yP_N|^2.
\]

Its actual normalized expectation converges to (3). Sign probabilities
also converge since their discontinuity axes have zero Gaussian mass.
Simultaneous sign symmetry holds exactly at finite beta and makes both
sign tests centered with variance one.

Choose increasing beta_N so that, for beta>=beta_N, the entropy and
gradient discrepancies are at most1 and the sign-correlation discrepancy
at most1/N. Choose N(beta)->infinity slowly enough that
beta>=beta_N(beta), N(beta)<=D(beta), and any additional prescribed
diverging ceiling is respected. Then F_beta=F_(beta,N(beta)) proves(1).
This is an existence diagonal, not a uniform approximation rate in N.
All finite-beta source normalizers are their own positive actual masses.

## Primary proofs inspected

Adam Andersson and Peter Sjögren, *Ornstein-Uhlenbeck theory in finite
dimension*, Chalmers preprint2012:12, author copy:
https://kadamandersson.github.io/OU.pdf . Read Proposition1.1's complete
Fourier-uniqueness proof, derivative recurrence(1.4), product basis and
Proposition2.1's integration-by-parts proof (printed pp.4–7). The H1
coefficient-tail argument above is written explicitly rather than inferred
from bare L2 density.

Michel Ledoux, *Concentration of measure and logarithmic Sobolev
inequalities*, author manuscript:
https://www.math.univ-toulouse.fr/~ledoux/Berlin.pdf . Read the complete
Gaussian entropy semigroup argument in section2.2, printed pp.27–28,
including entropy dissipation, gradient commutation, Cauchy–Schwarz and
the integral in time. Whitening gives (4). These are primary authored
proof expositions, not abstract or aggregator summaries.

## What this changes

Degree growing slowly, plus finite conditional entropy and finite
beta-normalized local source gradient, does not imply a reserve uniform
in the entire admitted polynomial source family. A real bounded-energy
physical state must be certified using the full physical Hamiltonian,
the actual Perron vector and all spatial variables; none is replaced by
the conditional budgets(1). GS3 remains compatible: its reserve decreases
exponentially with degree, while the present construction approaches one.

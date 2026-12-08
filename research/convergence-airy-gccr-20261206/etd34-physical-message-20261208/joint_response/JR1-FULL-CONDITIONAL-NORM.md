# JR1 — all-source conditional contraction of an actual Wilson domino

Status: **PROVED-DRAFT**, 2026-12-08. Source-free on the two integrated
links; arbitrary retained exterior and original central labels. This is
a local conditional theorem, not the physical transfer operator.

## 1. Exact object and new claim

Use the original eleven-face domino from APO20 BT1. After frozen
Haar-preserving rotations its actual density is
\[
p_{\beta,A,B}(u,v)=Z^{-1}
 \exp\{\beta[u\cdot v+A\cdot u+B\cdot v]\},\qquad u,v\in S^3,
\tag{1}
\]
where the five-staple vectors obey \(|A|,|B|\le5\). All eleven faces
and the actual marginal normalizers are retained. Put
\[
{\cal K}=\{(A,B):4\le |A|,|B|\le5\}.
\]
Let \(q_\beta(A,B)\) be maximal correlation, equivalently the norm of
\[
f(v)\longmapsto {\mathbb E}[f(v)\mid u]
\]
between the two actual centered \(L^2\) spaces. The supremum is over
all square-integrable functions, not a finite representation cutoff.

There is a unique pair \((u_*,v_*)\) satisfying
\[
u_*={A+v_*\over |A+v_*|},\qquad
v_*={B+u_*\over |B+u_*|}.
\tag{2}
\]
Write \(\alpha=|A+v_*|\), \(\gamma=|B+u_*|\). Then
\[
\boxed{\sup_{{\cal K}}\left|
q_\beta(A,B)-{1\over\sqrt{\alpha\gamma}}\right|
\longrightarrow0,\qquad
\limsup_{\beta\to\infty}\sup_{\cal K}q_\beta\le {1\over3}.}
\tag{3}
\]
In particular some finite \(\beta_0\), uniform over this compact
parameter set, gives \(q_\beta\le1/2\) for every \(\beta\ge\beta_0\).
No numerical value of \(\beta_0\) is certified in this packet.

At \(A=B=5n\), the full norm tends to \(1/6\). At \(A=5n,B=-5n\),
it tends to \(1/4\). The endpoint \(1/3\) occurs at \(A=4n,B=-4n\).
These are all-source limits, strengthening the inherited low-order
covariance and joint-density Hellinger calculations.

## 2. Why ordinary Laplace convergence is insufficient

Weak, total-variation, or square-root-density convergence alone does
not control maximal correlation in general. A vanishing rare component
can carry an almost deterministic normalized \(L^2\) source. Peyre,
arXiv:1004.1602v2, §1.1 and Example1.3.3, exposes this distinction.
We therefore prove convergence of the **actual half-density conditional
kernel itself in Hilbert–Schmidt norm**.

The compact Laplace proof pattern (local Taylor expansion plus a
global integrable tail) is read in Schillings–Sprungk–Wacker,
arXiv:1901.03958v4, Appendix B.1. Its Hellinger theorem is not imported
as an operator-norm theorem. The extra global inequality below pays
the actual marginal denominators.

## 3. Exact normalized kernel and a global coercivity identity

Put \(F_0(h)=2I_1(h)/h\), with its continuous value1 at zero. The
actual marginals in (1) are
\[
p_U(u)={e^{\beta A\cdot u}F_0(\beta|B+u|)\over Z},\quad
p_V(v)={e^{\beta B\cdot v}F_0(\beta|A+v|)\over Z}.
\]
After the isometries \(f\mapsto\sqrt{p_U}f\) and
\(g\mapsto\sqrt{p_V}g\), the uncentered conditional operator has kernel
\[
{\cal B}_\beta(u,v)=
{\exp\{\beta[u\cdot v+(A\cdot u+B\cdot v)/2]\}
 \over
 \sqrt{F_0(\beta|B+u|)F_0(\beta|A+v|)}}.
\tag{4}
\]
The common \(Z\) cancels exactly, but neither actual marginal is
replaced by an independent approximation.

Set \(F(v)=(A+v)/|A+v|\), \(G(u)=(B+u)/|B+u|\).
For points in the unit ball their derivatives have norm at most1/3:
the full intervening segment has \(|A+x|,|B+x|\ge3\).
Thus \(F\circ G\) is a contraction with constant1/9 on \(S^3\),
proving (2), including continuity in the compact parameter set.
The global maximum of the action must maximize each coordinate, so
it is this same unique pair.

The exponent controlling \({\cal B}_\beta^2\) is
\[
\begin{aligned}
\Psi(u,v)&=2u\cdot v+A\cdot u+B\cdot v
              -|B+u|-|A+v|\\
&=-{|A+v|\over2}|u-F(v)|^2
  -{|B+u|\over2}|v-G(u)|^2 .
\end{aligned}
\tag{5}
\]
Let \(d^2=|u-u_*|^2+|v-v_*|^2\) and
\(r^2=|u-F(v)|^2+|v-G(u)|^2\).
The vector triangle inequality and the1/3 Lipschitz bounds give
\(d\le r+d/3\), hence \(r\ge2d/3\). Consequently
\[
\boxed{\Psi(u,v)\le-{2\over3}
 (|u-u_*|^2+|v-v_*|^2).}
\tag{6}
\]
This identity holds at every continuous configuration, including
the exponentially rare antipodal regions. It is the required new
global control of the denominator-weighted kernel.

## 4. Full operator convergence, including rare high modes

Use exponential coordinates \(u=\exp_{u_*}(x/\sqrt\beta)\) and
\(v=\exp_{v_*}(y/\sqrt\beta)\), on balls of radius \(\pi\sqrt\beta\).
Probability-Haar volume in either chart is
\[
j_\beta(x)\,dx={1\over2\pi^2}\beta^{-3/2}
 \left({\sin(|x|/\sqrt\beta)\over |x|/\sqrt\beta}\right)^2dx .
\]
The chart, with the square root of this Jacobian, is an isometric embedding into
\(L^2(\mathbb R^3)\); extend the kernel by zero outside the chart.
The rescaled kernel is
\[
\widehat{\cal B}_\beta(x,y)
=\sqrt{j_\beta(x)j_\beta(y)}\,{\cal B}_\beta(u,v).
\]
Uniformly for \(h\in[3,6]\),
\[
F_0(\beta h)=\sqrt{2/\pi}\,e^{\beta h}
(\beta h)^{-3/2}(1+O(\beta^{-1})).
\tag{7}
\]
This also follows directly from its one-dimensional Haar integral
by a fixed compact Laplace estimate. In particular the error and
positive lower bound are uniform on this interval.

Since \(2\sin(t/2)\ge2t/\pi\) for \(0\le t\le\pi\),
(6) and (7) imply, for sufficiently large \(\beta\),
\[
|\widehat{\cal B}_\beta(x,y)|^2
\le C\exp\{-{8\over3\pi^2}(|x|^2+|y|^2)\},
\tag{8}
\]
where \(C\) is independent of \(A,B,\beta\). Thus the whole squared
kernel, not just its probability mass, has an integrable common
majorant.

Choose orthonormal tangent frames \(E,F\) at \(u_*,v_*\), and
\(M=E^{\mathsf T}F\). Taylor expansion of the exact action gives the
nondegenerate Gaussian precision
\[
Q=\begin{pmatrix}\alpha I_3&-M\\-M^{\mathsf T}&\gamma I_3\end{pmatrix}.
\tag{9}
\]
Here \(\alpha,\gamma\ge3\) and \(\|M\|\le1\), so \(Q\succeq2I\).
Local Taylor convergence of (4) and the Haar factors yields the
Gaussian half-density conditional kernel corresponding to (9).
Dominated convergence using (8) proves Hilbert–Schmidt convergence.
It is uniform on \({\cal K}\): otherwise take a parameter sequence
violating uniformity, extract a convergent subsequence in \({\cal K}\),
and apply the same Taylor expansion and common majorant along that
sequence. Tangent frames may be chosen smoothly by quaternionic
left multiplication; a change of frames is unitary.

The first singular value of every kernel is1, with singular vectors
\(\sqrt{p_U},\sqrt{p_V}\). The next singular value is \(q_\beta\).
Hilbert–Schmidt convergence implies operator-norm convergence and
therefore convergence of each ordered singular value. This proves
there is no unexamined rare high-mode exception.

For completeness, \(\mathbb R^4\) tangent hyperplanes have at least
a two-dimensional intersection. The singular values of \(M\) are
\(1,1,|u_*\cdot v_*|\). On each singular mode of (9), the Gaussian
correlation is \(m_j/\sqrt{\alpha\gamma}\). Gaussian conditional
expectation on Hermite polynomials has singular values given by
products of these correlations, so its largest nonconstant one is
\(1/\sqrt{\alpha\gamma}\). This is also Peyre Theorem1.2.6, whose
conditional-Gaussian proof was inspected. Equation (3) follows.

## 5. Actual-law occupation — inherited input, zero extra event

APO20 BT3 proves, for its legal \(n=V/16\) domino family under the
source-free actual Wilson law with \({\mathbb E}(1-W_p)\le C_E/\beta\),
\[
\Pr\{\#\{i: |A_i|<4\ {\rm or}\ |B_i|<4\}>\epsilon n\}
\le{10C_E\over\epsilon\beta}.
\tag{10}
\]
Its retained marginal includes every block normalizer. Combining
(3) with this **inherited** result establishes actual occupation of
uniform all-source conditional domino contraction, once
\(\beta\ge\beta_0\). This substitution is not counted as another ETD
event. An exterior source may leave (1) valid while changing (10);
its occupation price must then be supplied separately.

This does not yet bound a collective signed boundary message. All
retained functions, including retained class labels, are untouched
by a conditional update. The next question is the exact response
of the fully integrated block to a boundary move.

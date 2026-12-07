# JD2 — Strict angular loss inside the actual tilted Haar moment

Date: 2026-12-07. Base: 381d76408692ff6cf1a804bfe19ef8db49d34b57.
Status: **PROVED-DRAFT**. Depends on JD1 and its original-law convention.

## Trigger and primary reading

JD1 shows that the Gram matrix can be preserved but its quadratic upper
bound loses all angular information at zero field. The attained aligned
case rules out a strict orientation-free pointwise factor. The new target
is a **nonnegative angular loss**, to be averaged later in the actual
correlated exterior.

Read Cho–Saul, *Kernel Methods for Deep Learning*, NeurIPS 2009,
§2 equations (1)–(7), Appendix A equations (14)–(18). The operation is to
rotate two linear forms into their common plane, integrate the radial
variable, and retain the angle exactly. The neural-network result is not
being imported as physics: only its elementary Gaussian/ReLU angular
integral is used, with a separate radial conversion from Gaussian to
uniform \(S^3\).

Primary PDF:
https://papers.nips.cc/paper_files/paper/2009/file/5751ec3e9a4feab575962e78e006250d-Paper.pdf

## JD2.1 — Antipodal averaging removes the exponential minimum-density loss

For any even nonnegative \(g\) on \(S^3\) and \(|h|\le R\),
\[
\mathbb E_{\nu_h} g
=\frac{\mathbb E_{\sigma_3}g(u)\cosh(h\cdot u)}{Z_4(|h|)}
\ge\frac{\mathbb E_{\sigma_3}g}{Z_4(R)}.                \tag{JD2.1}
\]

This is substantially stronger than the generic
\(e^{-2R}\mathbb E_{\sigma_3}g\). It retains the actual normalizer and
requires the evenness of \(g\). An arbitrary signed function has no such
lower bound.

Let \(f=f_J\), \(c=|a\cdot b|\), \(Z=Z_4(6J)\), and
\[
m_0=\mathbb E_{\sigma_3}f(u_1)^2,\qquad
m_1=\mathbb E_{\sigma_3}f(u_1),
\]
\[
q_J(c)=\frac12\mathbb E_{\sigma_3}
\big[f(a\cdot u)-f(b\cdot u)\big]^2
=m_0-\mathbb E_{\sigma_3}f(a\cdot u)f(b\cdot u).        \tag{JD2.2}
\]

The exact square identity, the aligned one-axis upper bound \(B_J\), and
(JD2.1) imply
\[
M_h(a,b)\le B_J-\frac{q_J(c)}{Z}.                      \tag{JD2.3}
\]

For completeness the aligned one-axis bound itself follows without an
unproved matrix MLR assertion: symmetrize the tilt to \(\cosh(h\cdot u)\).
Both this function and \(f(a\cdot u)^2\) have antipodal cap superlevel
sets. Their intersection is at most the smaller cap's measure, with
equality for aligned axes. Layer-cake integration gives alignment as the
maximum at fixed \(|h|\), and the covariance argument in JD1 then raises
the concentration to \(6J\).

The loss vanishes exactly at \(c=1\). For \(0\le c<1\) and \(J>0\),
the two absolute linear forms differ on a positive Haar-measure set,
so \(q_J(c)>0\). This is a strict local result, not yet a paid frequency
of nonaligned directions in the Wilson marginal.

## JD2.2 — Explicit elementary lower loss and fourth-order version

Cho–Saul's first-order kernel, summing the four sign quadrants and dividing
by \(\mathbb E\|G\|^2=4\) for \(G\sim N(0,I_4)\), gives
\[
\mathbb E_{\sigma_3}|a\cdot u|\,|b\cdot u|
=\frac{\sqrt{1-c^2}+c\arcsin c}{2\pi}.
\]
Equivalently, direct planar polar integration gives the same formula.
Hence
\[
D(c):=\mathbb E_{\sigma_3}(|a\cdot u|-|b\cdot u|)^2
=\frac12-\frac{\sqrt{1-c^2}+c\arcsin c}{\pi}.          \tag{JD2.4}
\]
Its derivative is \(-\arcsin(c)/\pi\), and \(D(1)=0\).
Because \(x\mapsto\tanh(Jx)\) on \([0,1]\) has derivative at least
\(J\operatorname{sech}^2J\),
\[
q_J(c)\ge\frac{J^2\operatorname{sech}^4J}{2}\,D(c).   \tag{JD2.5}
\]
This provides a closed elementary fallback for (JD2.3).

For four incident circuit factors one can also improve the pairwise
Cauchy step. Set \(B_{4,J}=\mathbb E_{\nu_{6Je_1}}f(u_1)^4\). The map
\(t\mapsto\tanh^2(J\sqrt t)\) on \([0,1]\) has derivative at least
\(J\tanh J\,\operatorname{sech}^2J\). The exact Haar fourth moments give
\[
\mathbb E_{\sigma_3}[(a\cdot u)^2-(b\cdot u)^2]^2
=\frac{1-c^2}{6}.
\]
Thus
\[
\mathbb E_{\nu_h}f(a\cdot u)^2f(b\cdot u)^2
\le B_{4,J}
-\frac{J^2\tanh^2J\,\operatorname{sech}^4J}{12Z}(1-c^2). \tag{JD2.6}
\]
Apply Cauchy to any of the three pairings of four directions and take the
smallest product of the two square-root bounds from (JD2.6).
This is a legitimate conditional improvement for a shared vertex of two
edge-disjoint circuits. A global two-circuit occupation estimate requires
its own overlap bookkeeping; JD3 establishes the single-circuit case.

## JD2.3 — The exact angular average is better than thresholding a good event

Let \(a\) be uniform on \(S^3\), with \(b\) fixed. Fubini and rotation
invariance give
\[
\overline q_J:=\mathbb E_a q_J(|a\cdot b|)=m_0-m_1^2. \tag{JD2.7}
\]
This is the variance of the Haar random variable \(f(u_1)\), strictly
positive for \(J>0\). It retains the full nonlinear \(\tanh\) profile.

For all \(c\),
\[
0\le q_J(c)\le q_J^{\max}
:=m_0-\frac{\tanh^2J}{2\pi}.                          \tag{JD2.8}
\]
Indeed concavity gives \(\tanh(Jx)\ge x\tanh J\) on \([0,1]\), and
(JD2.4)'s absolute-product expectation is at least \(1/(2\pi)\).
The displayed \(q_J^{\max}\) is an upper bound, not a claim that its
value is attained. Using only \(m_0\) would also be valid but weaker.

The elementary kernel has
\[
\mathbb E_a D(|a\cdot b|)
=\frac12-\frac{32}{9\pi^2},\qquad
D_{\max}=\frac12-\frac1\pi,
\]
because \(\mathbb E_{\sigma_3}|u_1|=4/(3\pi)\).
These identities are useful independent checks.

## Adversarial revision and remaining obstruction

The tempting next step would replace the original opposite-color law by
independent uniform directions and raise a mean gain to the number of
vertices. That is invalid: integrating the first color creates factors
\(\prod_x Z_4(|h_x|)\) coupling neighboring directions. It is also invalid
under an arbitrary center-blind background that can pin those directions.

JD3 must therefore pay the angular average **conditionally under the
original marginal**, without independence. The even-function lower bound
(JD2.1) survives mixtures of bounded-field conditional laws and provides
the needed mechanism.

For U(1), analogous \(S^1\) angular identities and local losses also exist.
No result here is a standalone SU(2)-versus-Coulomb separation. The
non-Abelian dynamics needed to reach a physical coarse action is still
unpaid.

## Checks and scope

jd_checks.py verifies 101 exact rational fourth-order identities and
48 deterministic tilted-disk cases of (JD2.3) with fallback (JD2.5).
The disk values have numerical quadrature error and are diagnostic; the
algebraic fourth-order identity is exact. The formulas have direct proofs
above. No numerical observation is used to infer global angular occupation.

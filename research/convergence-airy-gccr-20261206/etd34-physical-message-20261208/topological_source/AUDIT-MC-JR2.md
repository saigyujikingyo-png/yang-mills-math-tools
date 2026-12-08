# Scoped cold audit: MC1, MC3.8 and JR2

Reviewer: /root/topological_source34. Date: 2026-12-08.
Same-model cross-agent review; zero new ETD events.
These are independent reconstructions within this agent team, not an
outside-model audit or a formal/interval proof.

## MC1 — all finite-source thermal energy

Read MC1-THERMAL-SOURCE.md in full. No blocker found.

1. In a fixed angular sector, the degree bound is n=L−ell and the
   positive radial weight is exactly
   r^(ell+1/2)e^(−r)(1−r/(2h))^(ell+1/2) on (0,2h).
   Constants cancel in the energy quotient. Angular orthogonality for
   any radial multiplier removes cross-sector interference; within
   each sector the full complex polynomial coefficient vector remains.
2. For a monic degree-N polynomial p_N and l_j=p_N/(r−x_j),
   differentiating the zero orthogonality integral ∫p_N l_j w=0
   gives the displayed zero derivative identity. In particular
   ∂p_N(x_j)=−p_N'(x_j)x_j', and Gauss quadrature evaluates
   ∫(∂p_N)l_j w=−λ_j[p_N'(x_j)]²x_j'. The remaining
   derivative of l_j is orthogonal to p_N. Subtracting the
   constant log-weight derivative at x_j is legal because
   ∫(r−x_j)l_j²w=∫p_Nl_jw=0.
3. The logarithmic derivative alpha log(1−r/R) is decreasing.
   Hence every zero moves left as the factor's exponent increases.
   The logarithmic singularity at the finite endpoint is integrable
   against the truncated Gamma weight, including parameter zero;
   moment differentiability and the positive Gram matrices suffice.
4. Moving the Gamma upper endpoint b yields the positive derivative
   (b−x_j)l_j(b)²w(b) divided by λ_j[p_N'(x_j)]².
   Fixed moments converge to the full Gamma moments, so the zeros
   converge to the Laguerre zeros. This justifies both comparisons.
5. Laguerre diagonal 2k+alpha+1 and off-diagonal
   sqrt(k(k+alpha)) satisfy the stated row-sum bound.
   With n=L−ell, alpha=ell+1/2, its value is at most
   4n+2alpha+2=4L−2ell+3≤4L+3.
6. The MGF proof freezes the same source while varying v.
   From −∂_v log N_F(v)≤C_L/v, integration over
   [(1−theta)h,h] gives exactly C_L log(1/(1−theta)).
   The h=0 limit has r=0. Arbitrary original exterior coefficients
   may be chosen before that integral; changing them during it would
   be invalid and is explicitly excluded in the draft.

Scope: actual single-link conditional thermal radius. No mismatch
6β−h, class balance, infinite-degree source, or full physical gap is paid.

## MC3.8 — actual global source-weighted domino occupation

Read the complete MC3 proof and same-round adapter, plus the JR3
conditional source theorem it invokes. No blocker found under the
stated inherited partition and source-norm contracts.

The partition constants check algebraically: n−m=4 and
log C+(3/2)log2=(1/2)log(16/pi), so the displayed A/2
is exactly the logarithm of the inherited upper/lower ratio.
The entropy argument adds 2H_F; it does not multiply the source-free
energy by the full source envelope. The prior is fixed while β changes.

For a selected link pair, its five external corrected staples give
5−|A|≤5−u·A, exactly the sum of its five nonshared deficits.
If either field has norm below4, the ten nonshared deficits exceed1.
For a family with distinct selected links, each plaquette belongs to
at most four of these link-incidence deficit sums. Thus #bad≤4Delta.

With all four periods even, bases having all four coordinates even,
and selected links (x,mu),(x+nu,mu), form V/16 disjoint pairs.
The pairs remain disjoint at periodic wrap because N_nu is even.
Consequently Markov gives exactly 64/(epsilon V) times E Delta,
as in MC3.8. These pairs can interact through other faces; no
independence is used or needed.

A gauge-invariant source of fixed degree per original link restricts
to a polynomial of that degree on each conditional pair. Rotations
absorbing frozen shared transporters preserve that degree. A
conditionally zero section has zero tilted marginal mass. Therefore
JR3 may be applied on every good conditional block, with its actual
joint source normalization.

The full-lattice source space has 3V+1 chords after a spanning tree.
Its log source price is O_L(V log beta), so the stated volume-averaged
occupation is O_L(log beta/beta), under the explicit bounds on
log beta/V and −log pi0/V. Neither this nor JR3 estimates the
fully integrated signed boundary message.

Minor wording recommendation, sent to the author: say
“pairwise link-disjoint two-link dominoes” to distinguish the selected
link pairs from the possibly overlapping boundary-edge sets of their
eleven surrounding faces. The proof uses the former condition.

## JR2 — coherent conditional family and exact response

Read JR2-BOUNDARY-MESSAGE.md in full; also read JR3 for the adapter
scope. No blocker found in this scoped JR2 reconstruction.

Let the two selected mu-links start at x and x+nu. The external
opposite parallel links for the first are at x−nu and x±rho
for rho outside {mu,nu}; those for the second are at x+2nu
and x+nu±rho. These ten links are distinct when all periods are
at least4. Their three-edge face paths contain just that one
parallel mu-link and two transverse links. Set all those transverse
links to I. Choosing the ten parallel links appropriately realizes
five identical corrected staple vectors n and five m. Fixed central
face signs can be absorbed in those choices; a negative shared
central sign can be absorbed in one selected integration coordinate.
Other faces affected by these assignments are frozen exterior action,
and must be retained when the parameters vary, as the draft states.

The exact shared-face identity is
u·v=Re(uv^{-1}). Therefore the integral is a threefold convolution
with probability-Haar factors F0(5beta)^2 F0(beta), not an asserted
Haar exterior law. Schur orthogonality gives multiplier
c_n(5beta)^2c_n(beta) with full character multiplicity.

For the response identity, simultaneous rotation invariance gives
Z(n,m)=Z(n·m). Rotate n and m by independent angles theta,phi in
the same tangent plane. At the aligned point n·m=cos(theta−phi),
so the mixed derivative of log Z equals the angular stiffness.
Direct differentiation of the actual joint integral gives
25 beta² Cov(u1,v1); both transverse means vanish. A twice-only-m
derivative gives 5beta E v0−25beta²E v1². Thus both forms of
equation(6) agree without a Gaussian substitution.

At aligned endpoints the unique maximum has action11 and tangent
precision [[6,−1],[−1,6]] per color, determinant35. At opposite
endpoints it has action9 and precision [[4,−1],[−1,4]], determinant15.
The normalized Haar constants cancel, giving exactly the displayed
Laplace prefactor (35/15)^(3/2)=(7/3)^(3/2) and exponent−2beta.
The stiffness limit is 25 times the cross covariance1/35, namely5/7.

Scope: the actual finite conditional block and its message function.
This review does not make a statement about a typical original
exterior, the retained endpoint law, or a global physical gap.


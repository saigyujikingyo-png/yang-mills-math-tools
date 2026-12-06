# DL3 — Raw beta|w|-weighted repairs have a divergent surface-probe price

Date 2026-12-06. Baseline 77edb4232bcd94bec19a7022147ae99233cd4fc2.
Status PROVED-DRAFT. This theorem concerns the unconditioned, ordinary
periodic, untwisted SU(2) Wilson law. It is not asserted for a marked-source
law, a fixed endpoint bridge, or an arbitrary effective action.

## Trigger, new retrieval, and operation distilled

DL2 rules out a small exterior-uniform upper conditional charge bound.
Merely counting charges from DL1 also does not show that weighted repairs
are expensive: a repair could pass through faces with nearly zero |w_p|.
DL3-TRIGGER.json records this unresolved weighted escape before retrieval.

SciSpace located Faria da Veiga–O'Carroll, arXiv:2205.07376. We read the
primary v2 (26 August 2024), §VI, Lemma 2 and Theorem 1 proofs, PDF pp.33–34:
a quadratic upper action bound yields a lower partition bound, including
periodic boundaries. Below we independently prove a rough SU(2) small-ball
bound sufficient for one-plaquette energy concentration. No UV construction
or mass-gap theorem is imported from this paper.

We also read Dennis–Kitaev–Landahl–Preskill (2002), §V A–B, eqs.(44)–(49),
pp.4477–4478: weighted repair minimizes among chains with the same syndrome;
successful homology decoding concerns the combined error/repair cycle,
not vanishing total repair length. We use only this algebraic distinction,
not their independent-noise model or threshold.

## 1. A robust version of the actual two-link insertion

The compact-cover proof in DL1 can retain a positive margin on each of the
three varying cube traces. At the strict charged point x_p, all factors

  u·v, b·u, c·v

are nonzero. Shrink its product neighborhood so their absolute values are
at least delta_p>0, in addition to the energy inequality. A finite cover of
the same compact parameter space then gives constants c_epsilon>0 and
delta_epsilon>0, independent of exterior, beta and volume, such that

  P(M_c=1 AND all three varying |w_p|>=delta_epsilon | exterior)
    >= c_epsilon exp[-(C*+epsilon) beta],
  C*=11-5sqrt(2).                                      (DL3.1)

This does not impose a margin on the three fixed faces: they belong to
the conditioned exterior. The next step pays their likelihood under the
actual unconditioned Wilson law. Both constants remain existence-certified,
not numerically optimized.

## 2. Actual Wilson control of the three fixed face margins

Let V be the number of vertices of a rectangular periodic 4D lattice with
periods at least 3. There are 4V links and 6V plaquettes. Use normalized Haar
and write

  S_0(U)=sum_p(1-w_p(U)),  Z_0(beta)=integral exp[-beta S_0(U)] dU,
  F(beta)=-log Z_0(beta).

The measure is exactly the ordinary Wilson measure; only a constant
exp(6 beta V) has been removed from its partition function.
F(0)=0, F'(beta)=E_beta S_0, and F''(beta)=-Var_beta S_0<=0.
Consequently beta E_beta S_0 <= F(beta).

For beta>=1 set r=beta^{-1/2}<=1. The normalized SU(2) Haar mass of
the geodesic ball theta<=r about I is

  (2/pi) integral_0^r sin^2(theta) dtheta >= r^3/24.

For example sin theta>=theta/2 on [0,1] and pi<4 give this lower bound.
If every link lies in this ball, the bi-invariant triangle inequality
gives the principal plaquette angle at most 4r, hence
1-w_p<=8r^2. This remains true when 4r exceeds pi because the principal
angle is no larger and 1-cos theta<=theta^2/2.
Therefore

  Z_0(beta) >= (r^3/24)^(4V) exp[-48 beta V r^2],
  E_beta S_0 / V <= A_beta,
  A_beta=(6 log beta+4 log 24+48)/beta -> 0.             (DL3.2)

Translation invariance makes the expectation of 1-w_p the same within
each orientation. Nonnegativity then gives E(1-w_p)<=A_beta for EVERY
orientation, even on a rectangular torus; no axis-permutation symmetry
is needed. Markov's inequality yields

  P(|w_p|<1/2) <= P(w_p<1/2) <= 2 A_beta.

For the three fixed faces of a selected cube, let E_ext be their common
|w_p|>=1/2 event. It is measurable outside the selected two links, and

  P(E_ext) >= 1-6 A_beta.                              (DL3.3)

This is an actual marginal estimate. It is not an upper conditional
sparsity bound, and is fully compatible with DL2.

## 3. A robust charged cube forces positive weighted repair cost

Put delta=min(1/2,delta_epsilon) and define the robust event

  R_c={M_c=1 and |w_p|>=delta for every p in boundary c}.

Condition first outside the selected links. Equations (DL3.1)–(DL3.3)
give the uniform actual-law marginal lower bound

  P_beta(R_c) >= [1-6 A_beta]_+ c_epsilon
                         exp[-(C*+epsilon) beta].        (DL3.4)

Here [x]_+=max(x,0). The order of operations matters: the exterior margin
probability multiplies the conditional insertion probability. We do not
subtract an O(log beta/beta) error from an exponentially small insertion
probability.

Let z_p=1_{w_p<0}, m=delta z, and let eta be ANY Z2 plaquette cochain
repair satisfying delta eta=m. Such a repair exists (eta=z is one);
the claim includes globally optimal, nonlocal or randomized repairs.
Take selected cubes c_1,...,c_M with pairwise disjoint plaquette boundaries,
and let F_S be the union of those boundaries. If R_c occurs, then

  sum_(p in boundary c) eta_p = 1 mod 2,

so the repair uses at least one face there. Each such face has weight
J_p=beta|w_p|>=beta delta. Summing over the disjoint boundaries gives the
PATHWISE bound

  sum_(p in F_S) beta|w_p| eta_p
    >= beta delta sum_(i=1)^M 1_(R_ci).                 (DL3.5)

The inequality is independent of the repair choice. Taking the infimum
over all repairs BEFORE expectation is therefore legitimate. Combining
with (DL3.4),

  E_beta inf_(delta eta=m) sum_(p in F_S) beta|w_p| eta_p
    >= beta delta M [1-6 A_beta]_+ c_epsilon
                             exp[-(C*+epsilon) beta].    (DL3.6)

If a convention assigns energy 2J_p rather than J_p to a repair face,
multiply both sides by 2. The result is about the absolute additive repair
weight, not the signed change of the Wilson action.

## 4. Surface scaling and the repaired research target

In a fixed physical two-dimensional probe region, a bounded-spacing
array of internal cubes has M>=c a^{-2} and pairwise disjoint full link
supports, hence disjoint face boundaries. Along any stipulated tuning
with beta(a)->infinity and

  limsup beta(a)/log(1/a) < 2/(C*+epsilon),

the right-hand side of (DL3.6) tends to infinity. In particular, the leading
SU(2) tuning B=11/(3pi^2) permits epsilon=1/4 by DL1's exact exponent check.
Thus choosing the lightest beta|w_p| repair does not produce an O(1) total
raw repair budget even in a microscopic neighborhood of a fixed physical
two-dimensional probe. The failure persists after optimizing the repair.

This is only an EXPECTATION lower bound. It does not establish a typical
cost asymptotic or a high-probability divergence of robust charges. Nor
does it imply a decoding failure or an uncontrolled marked response.
Many small local repairs can preserve the correct global cohomology.

What it rules out is a proposed source-relative proof that pays a fixed
positive absolute beta|w|-price for every microscopic repair touching a
surface and claims a uniform total budget. A viable replacement must
cancel repairs common to numerator and denominator, charge only connected
repair clusters that reach the marked support, or coarse-grain the repair
object before summing its cost. Those connected, actual-law estimates are
the remaining P1-MARKED-RENORMALIZED-RESPONSE input; they are not supplied
by this theorem. No non-Abelian class balance or mass gap is proved.

## 5. Checks and independent review boundary

The standard-library checker validates the cubical incidence, quaternion
normalization and DL2 complement, the rational exponent inequalities,
and exhaustive finite weighted-syndrome inequalities. Compact-cover
existence and differentiation of a finite compact integral are proved
analytically above, not certified by floating-point sampling. The broad
primary-paper results and decoding thresholds were not independently
reproved or imported. External Fable/Neon review and Lean replay have not
occurred.

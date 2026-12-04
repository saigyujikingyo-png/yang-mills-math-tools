# COL-27 — Full-gauge connection inverse, local Gaussian holonomy witnesses and a relative spectral cap

2026-12-04. Continue COL-24/25 after a targeted literature/proof extraction cycle. Standard connection-Laplacian geometry: [Bandeira–Singer–Spielman, arXiv:1204.3873](https://arxiv.org/abs/1204.3873), SIAM J. Matrix Anal. Appl. 34 (2013), 1611–1630. Motivation from the weighted square-root matrix algebra of OpenAI family 093 and critical SK spectral cap/orbit weighting in family 227; see METHOD-CARDS-M42-M45.md. We derive the actual quaternion Gaussian-observation estimate, not assume a spectral gap for the gauge connection or the physical Hamiltonian. No world-first assertion.

## 1. Full gauge orbit matrix at the actual observation

Use the ordinary finite-space SU(2) physical pair X,Y, S=X+Y, z=Z_t=t S+B_t, t>0, exactly COL-21. Spatial torus even-sided, side lengths >=4. Each real quaternion z_e transforms as a link. For infinitesimal gauge parameters xi_v in Im H (R^3), define
    (D_z xi)_e=xi_v z_e-z_e xi_u   (edge e:v->u),
    F_z=D_z* D_z.
For z_e!=0 write z_e=r_e U_e with U_e unit; its edge energy is r_e²|xi_v-Ad(U_e)xi_u|². Hence F_z is the full weighted SO(3) connection Laplacian (not the physical H). Reversal uses conjugation and leaves energy unchanged. All z_e are nonzero a.s. by independent Gaussian noises conditional on the actual S.

We do not use a uniform positive lower bound on the smallest eigenvalue of F_z. Instead, three disjoint short holonomy witnesses give local diagonal inverse control, even under source-square weighting.

## 2. Three local loops, with no global gauge fixing

At each vertex v choose the three rooted elementary plaquettes in coordinate directions (+1,+2),(-1,+3),(-2,-3), where a pair indicates the successive steps around the oriented square. They have no common edges (share only their root, or harmless vertices), including for periodic lengths>=4. Each loop has four distinct edges; the translated family uses a fixed edge at most 12 times (one translate for each oriented edge position in the three patterns).

Write U_i for the ordered loop holonomy based at v, m_i=min_{e in loop i} r_e, b_i=m_i Im U_i in R^3. Let
    A_v=sum_{i=1}^3 (|b_i|² I-b_i b_i^T),
    alpha_v=lambda_min A_v.
Telescoping parallel transport round loop i and Cauchy with four edge differences give
    |xi_v-Ad(U_i)xi_v|² <=4 sum_{e in i}|(D_z xi)_e|²/r_e².
Since |xi-Ad(U)xi|²=4|xi cross Im U|², 
    alpha_v |xi_v|² <= sum_{i=1}^3 sum_{e in i}|(D_z xi)_e|².
The right side is a subset of the global energy (the three loops are edge-disjoint). Also summing over v gives
    F_z >= (1/12) diag_v(alpha_v I_3).
These are deterministic, original-coordinate inequalities, no connection flatness or small-field approximation. When all alpha_v>0, F_z is invertible. By the variational formula for inverse quadratic forms, the stronger individual inequality gives
    (F_z^-1)_{vv} <= alpha_v^-1 I_3.
Using only the diagonal global bound would have cost the unnecessary factor 12 here.

## 3. Conditional Gaussian small-ball bound at a single vertex

Hold the ENTIRE original hidden path fixed. The standardized z_e/sqrt(t) are independent N(mu_e,I_4), mu_e=sqrt(t)S_e, |mu_e|<=2sqrt(t). This remains true under any reweighting by the original source |w(X)|². Let R_e=|z_e|/sqrt(t). Then
    E R_e²<=4+4t,
    E R_e^-2<=1/2.
The inverse moment follows from the Laplace integral for 1/R² and the noncentral Gaussian formula E exp(-s R²)=(1+2s)^-2 exp(-s|mu|²/(1+2s)).

Given R_e=R, the link direction has tilted Haar law with tilt norm <=2sqrt(t) R. Its density relative to Haar is <=32(1+2sqrt(t)R)². For completeness, the cap of angular radius (1+kappa)^-1/2 on S³ has probability >=(1+kappa)^-3/2/16 and within it exp[-kappa(1-cos theta)]>=exp(-1/2). Thus the maximum normalized tilt density <=16 exp(1/2)(1+kappa)^3/2<=32(1+kappa)^2. This is conservative and needs no asymptotic Bessel expansion.

For any ONE loop and fixed unit imaginary direction a, let b=m Im U as above. Condition on all four radii and the directions of three edges, leaving a designated private edge e*. The loop holonomy is an orthogonal Haar transformation (possibly conjugating) of the remaining unit quaternion. The two imaginary coordinates perpendicular to a under Haar on S³ are uniform in the unit disk. Therefore
    Pr(|Proj_(a^perp)b|² <= t x | radii, other directions, S)
      <= min(1, x L(R_*)/min_e R_e²),
    L(R)=32(1+2sqrt(t)R)^2.
Averaging and using 1/min R_e²<=sum R_e^-2 and independence of radii conditional S,
    E[L(R_*)/min R_e² | S]
      <= 128+1792 t+1536 t² <= C(t)=2048(1+t)^2.
Detailed accounting: L<=64+256tR², private term <=32+256t, each of the other three terms <=32+512t+512t². Thus the one-loop transverse square has small-ball probability <=min(1,C(t)x), uniformly S and a. This is a bound on the noisy holonomy with its smallest-edge radius included, avoiding an uncontrolled product of two inverse moments.

For two b's, lambda_min[(|b|²+|b'|²)I-bb^T-b'b'^T] >= |b cross b'|²/(|b|²+|b'|²); by the exact two-vector eigenvalue formula. If |b|>=|b'| this is >=(1/2)|Proj_(b^perp)b'|². Choose among the three loops the one with largest |b| (ties deterministic). If alpha_v<=t delta, each of its two pair constraints has minimum <=t delta; hence BOTH remaining loops have transverse square <=2t delta relative to that anchor. For a fixed candidate anchor, condition on its entire loop and S, then the other loops' observations are independent. The event of being largest may be dropped for the probability upper. A union over three possible anchors yields
    Pr(alpha_v/t<=delta | entire original path)
        <= min(1,12 C(t)^2 delta^2)
        <= min(1,(B(t)delta)^2), B(t)=4 C(t).
All zero/parallel exceptional cases have measure zero by the continuous conditional law; the same bound by limit covers them.

Integrating this tail gives the ACTUAL source-uniform local inverse moment:
    E[(t/alpha_v)^p | original path] <= [2/(2-p)] B(t)^p, 0<p<2.
In particular E[t ||(F_z^-1)_{vv}||op | original path]<=2 B(t). This holds for every vertex, independently of spatial volume, under arbitrary actual beta and t, not only a typical Wilson field. The numerical polynomial B(t)=8192(1+t)^2 is very conservative. The mechanism is three independent noisy loops rather than a single smallest connection eigenvalue. The exponent 2 arises because two independent transverse pairs of real components must become small; two loops alone need not give an integrable reciprocal.

## 4. Source-square reweighting and full vertical spectral caps

Let w be any normalized actual physical L² source, Q^w the law of the path and observation reweighted by |w(X)|². Because the estimates hold conditional on the entire hidden path, they hold under Q^w with the SAME constants. For any event measurable in z,
    E[v_w(t,z) 1_event] <= Q^w(event),
    v_w=Var(w|Z_t=z).
More generally E[v_w f(z)]<=E^w f(z) for f>=0. This pays exceptional geometry in the true source-square measure, not by assuming ordinary typicality. It does not automatically give the relative budget E[v_w f]/V_w(t) when V_w(t) is tiny.

Let Pi_delta=1_(0,t delta](F_z). Since Pi_delta<=t delta F_z^-1,
    E^w tr(Pi_delta)/(3|vertices|)<=min(1,2 B(t)delta).
The same rank-density bound holds without source tilt. Moreover F_z >=diag alpha/12 gives
    Q^w(lambda_min F_z<=t delta) <= min(1, |vertices| [12 B(t)delta]^2).
Thus a pointwise spectral cap plus a source-relative exceptional probability can be chosen explicitly. At a growing spatial volume the resulting minimum-eigenvalue threshold may be very small; this union bound must not be sold as a dimension-free lower of F_z. The local inverse moment and averaged rank density are preferable.

For the true mixed covariance c=grad_z h, T=Hess_z h with h=E[w|Z_t=z], differentiated full Ward identity gives
    T D_z=D_c.
Define exact full vertical V_full=D_z F_z^-1 D_z* and smooth-in-spectrum regularized vertical
    V_delta=D_z(F_z+t delta I)^-1 D_z*.
All are pointwise geometric operators. For complex w apply to real and imaginary parts. By Ward,
    tr(T V_delta T*)=tr[D_c(F_z+t delta I)^-1 D_c*]
      <=6 ||c||²/(t delta),
because tr D_c*D_c=6||c||² (two endpoints times three imaginary generators). NO spatial volume factor in this paid term. Also
    tr(V_full-V_delta)=tr[t delta(F_z+t delta I)^-1],
and its source-weighted expectation per gauge generator <=2 B(t)delta. This is the precise new full-gauge spectral cap: the regularized vertical part is paid in derivative energy, the remaining vertical near-kernel has small relative dimension in the averaged actual geometry. Keep its tensor energy as an unresolved term:
    E||T||² = E tr[T (I-V_delta) T*]+E tr[T V_delta T*]
       <= E tr[T (I-V_delta) T*]+6 R_w(t)/(t delta).
A small rank-density does NOT bound the energy of T in that subspace. One needs an actual weighted tensor estimate (as in the 093 method), not an ordinary rank count. In particular a tiny rank can carry the full response of a normalized source. No claim that this inequality improves the constants of COL-25 for the half-gauge subgroup, nor that it gives a bounded full-horizontal rate.

Alternative exact pointwise bound retaining local weights:
    ||T V_full||_HS² <=6 sum_v alpha_v^-1 sum_{e incident v}|c_e|².
Indeed each edge row of D_c F^-1/2 has two endpoint contributions; use squared triangle with factor 2 and the diagonal inverse estimate. The new inverse moment is not a bound on this gradient-weighted sum, because c depends on the same observation. A crude truncation explicitly exhibits the issue: on alpha_v>=t eta, contribution <=12 R/(t eta); on bad vertices sum |c_e|²<=24 v_w(t,z) and E^w[(t/alpha_v)1_(alpha_v<t eta)]<=2 B(t)^2 eta, giving total bad upper <=288 |vertices| B(t)^2 eta/t. This is volume-expensive and NOT adequate at the desired scale. Need a source-directional weighted Hardy/relative budget on actual gradient concentration, or a cap transport that pays the near-kernel tensor. Do not multiply an ordinary inverse-moment estimate by an unrelated source gradient norm.

## 5. Meaning for nonperturbative research

We have now actually paid local inverse singularity moments of the COMPLETE noisy gauge orbit under every source-square tilted law, using only original Gaussian channel and quaternion geometry. This is a genuine quantitative advance over assuming a good angle between even/odd vertical subspaces. It is NOT a physical gap, a uniform bound on the original K_w, or a bound on the remaining horizontal/near-null tensor. It isolates a real possible route: separate a spectrally small unresolved gauge part, prove its actual aligned tensor cost, and apply Riccati negative drift. All original physical, thermal/phase and continuum identifications remain as in COL-21. No new Wilson production chain or Lean in this note.

## 6. Stronger uniform-in-t small-ball price (supersedes the polynomial constant in §3)

The previous C(t) is valid, but the dependence on t is unnecessary. The key is to use a TWO-DIMENSIONAL CENTERED small ball on S³, not the maximum four-coordinate density, and select the edge of minimum radius AFTER conditioning on the radii (before sampling directions).

### Tilted sphere projected small ball
Let q have law exp(h·q)/Z4(kappa) on S³, kappa=|h|. For any 2D linear subspace E, 
    Pr(|Proj_E q|²<=x) <= min(1,256(1+kappa)x), x>=0.        (SB)
Indeed the un-tilted projection u is uniform on the unit disk. Write a=|Proj_E h|, b=|Proj_(E^perp) h|. Its tilted disk density relative to uniform disk is exp(h_E·u) I0(b sqrt(1-|u|²))/Z4(kappa), with I0(s) the normalized circle integral. For |u|<=1/2:
- If b>=kappa/4, put s=b sqrt(1-|u|²)>=kappa/8. The elementary circle bound I0(s)<=2 e^s/sqrt(1+s) follows from 1-cos theta>=2 theta²/pi² on [0,pi] and the Gaussian integral (combine with I0<=e^s for small s). Thus numerator <=6 exp(kappa)/sqrt(1+kappa) by Cauchy in the 2D norm pair.
- If b<kappa/4, numerator <=exp(3kappa/4).
The cap bound from §3 gives Z4(kappa)>= exp(kappa)/[32(1+kappa)^3/2]. Since sqrt(1+kappa) exp(-kappa/4)<=2 (elementary derivative), both density bounds on the central half-disk are <=256(1+kappa). Its uniform-disk probability for squared radius x<=1/4 is exactly x. For x>1/4 use probability<=1. This proves (SB). A density upper of order 1+kappa on the ENTIRE disk would be false; only the centered small ball was needed.

### Adaptive private edge and exact noncentral inverse moment
Condition on all radii of one four-edge loop. Select e* attaining their minimum (deterministic ties). Given the other three directions and the hidden signal, Proj_(a^perp) Im U is a two-coordinate orthogonal projection of the chosen unit quaternion. Apply (SB) with kappa=|mu_e*| R_e* and x=delta/R_e*². This selection depends only on the already conditioned radii, so the chosen direction still has its genuine tilted Haar law. Thus
    Pr(|Proj_(a^perp)b_loop|²<=t delta | original path)
      <=256 delta E[R_*^-2 + |mu_*|/R_*].
In dimension four the same Laplace integral in §3 evaluates exactly:
    E R_e^-2 = (1-exp(-|mu_e|²/2))/|mu_e|²
with limit 1/2 at zero. In particular |mu_e| E R_e^-1 <=1 by Cauchy, and E R_e^-2<=1/2. Bounding the chosen-edge expectation by sum over four edges gives
    Pr(|Proj_(a^perp)b_loop|²<=t delta | original path)
      <=min(1,1536 delta).
This constant is UNIFORM in t, in the signal, and in the bare beta. The radius scale of the smallest edge precisely compensates the angular tilt. In this argument the Gaussian noise is genuine conditional on the hidden path, not an assumed distribution of normalized links in the original Wilson action.

Using the same independent three-loop anchor argument in §3, we may everywhere replace C(t) by C0=1536 and B(t) by B0=6144. In particular
    Pr(alpha_v/t<=delta | original path) <=min(1,(6144 delta)^2),
    E[(t/alpha_v)^p | original path] <= [2/(2-p)] 6144^p, 0<p<2.
The inverse block, source-square reweighted and cap-rank statements of §4 now have no polynomial t factor; e.g. E^w[t ||(F_z^-1)vv||op]<=12288. The constants remain conservative. This still does NOT pay the actual tensor energy in near-null gauge directions or the horizontal collective rate. In particular no independence of c(z) and alpha_v is used. The uniform inverse moments are genuine partial geometric inputs to the attack, not a claim of physical coercivity.

## 7. New weighted local Hardy comparison: pay the correlation of the inverse and the gradient

The uniform inverse moments in §6 are not enough to multiply by a random posterior-gradient energy. We can nevertheless obtain a *true weighted form comparison*, at the price of local derivatives of that gradient. This uses the same Gaussian noise and the same three rooted loops, without an additional moment assumption on w.

For one v, fix an anchor loop i whose |b_i| is largest, and let j,k be the other two. The two-vector bound of §3 applied to (i,j) and (i,k) and added gives
    alpha_v >= (1/4)(|Proj_(b_i^perp)b_j|²+|Proj_(b_i^perp)b_k|²).
On each of the two non-anchor loops select its minimum-radius edge e_j,e_k. On the region of these choices, b_j is the imaginary part of a unit left/right multiplication (possibly conjugation) of the UNNORMALIZED quaternion z_(e_j), since its radius equals m_j. Similarly for b_k. Therefore the two transverse squares in the lower bound for alpha_v are exactly squared lengths of two rank-two real orthogonal linear projections of z_(e_j),z_(e_k). Their projection frames depend only on the anchor and all other edges, not on the two selected variables. This last property is why the edge-disjoint loop choice matters.

For a smooth scalar or vector f(z), on each of the 3*4²=48 possible regions,
    |f|²/alpha_v <=4 |f|²/|u|²,
where u comprises the four projected real coordinates of those two private edges. Drop the region indicator on the right when integrating; it is a nonnegative upper. Conditional on the entire true hidden path, all other observed edges and the complementary two coordinates of each private edge, u is exactly a four-dimensional Gaussian with covariance t I and arbitrary mean mu. No conditional independence of f and alpha is asserted.

For any smooth F on R^4 (scalar or vector), the ordinary Euclidean Hardy inequality in dimension 4, applied to F times the square root of the Gaussian density, gives
    ∫ |F(u)|²/|u|² dN(mu,t I)
      <= ∫ |grad_u F|² dN(mu,t I)
          +(2/t) ∫ |F|² dN(mu,t I).
For clarity, the Euclidean Hardy constant is 1, directly by integrating div(u/|u|²)=2/|u|² and Cauchy. The exact square-root density differentiation identity is
    ∫ |grad(F sqrt p)|² du
       = ∫ [|grad F|² + (2/t)|F|²
                           - |u-mu|² |F|²/(4t²)] p du.
Discard only the nonpositive term. This proves the shifted Gaussian version with a constant independent of mu. By closure/truncation it holds on the weighted Sobolev domain; actual posterior derivatives at finite volume have sufficient Gaussian-tail integrability. The integration is legitimate even if f concentrates on the region of small alpha. No inverse-moment/gradient independence or bounded source assumption is used.

Each edge in the 12-edge loop set of v is a private edge in exactly 8 of the 48 possibilities (two other choices of anchor, four choices on the remaining loop). Thus summing the region bounds gives the following actual local relative form inequality:
    E[|f(z)|²/alpha_v]
       <= 32 sum_(e in loopset(v)) E|grad_e f|²
          +(384/t) E|f|².                              (WH)
It holds conditional on every true hidden path, and hence also for the actual observed distribution or under any source-square reweighted path law. The source f may be a posterior derivative (a function of z), not a fixed independent probe. This pays precisely the previously missing correlation in the inverse moment estimate, by transferring its cost to nearby Hessian blocks.

In particular put f=c_e for each e incident to v, use the actual full Ward trace bound in §4, and define
    N={(e,f): some v is incident to e and f belongs to loopset(v)}.
Each ordered edge pair in N occurs at most twice in the sum over v (the two endpoints of output edge e). With T_{ef} the 4x4 mixed block of the actual Hessian,
    E||T V_full||_HS²
        <=384 E sum_((e,f) in N)||T_{ef}||_HS²
             +(4608/t) R_w(t).                         (FV)
Therefore the entire tensor satisfies
    E||T||_HS²
       <= E||T H_full||_HS²
           +384 E sum_N ||T_{ef}||_HS²
           +(4608/t) R_w(t),
where H_full=I-V_full now really is the full gauge-horizontal projection. There is NO factor of spatial volume. The paid geometry leaves a finite-neighborhood mixed tensor production and a genuinely full-horizontal production, rather than the random reciprocal gauge-Laplacian times the same gradient.

This is a different tradeoff from COL-25. The large constants in (FV), especially 4608/t, are conservative; one cannot absorb the local tensor term into the left merely because its support is finite range. Nor can one integrate the displayed Riccati drift from zero using t^-4608 as if the initial g=O(t) sufficed. Use (FV) away from zero, or a separately paid early regime (e.g. the even-subgroup Ward-Hardy and angular cycle selection). For a volume-independent bound on the actual local mixed blocks, even a finite-neighborhood coefficient could be useful, but that remaining source-relative bound is not proved. This section is a substantive full-gauge weighted estimate, not closure of the original K_w bound.

# Actual Wilson information, positive source truncation, and stable cycle reserve

2026-12-08. Initial live baseline `a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`.
Five returns R1–R5; draft proofs, with executable diagnostics reported separately.
The results concern the literal finite positive Wilson law and explicitly
stated positive kernel reductions. They do not prove an actual mesoscopic
row occupation, class balance, a physical spectral gap, or a continuum limit.

## Contract and conventions

Use normalized Haar on each original SU(2) link, identified with the unit
three-sphere. Our bi-invariant metric has
`-Delta chi_n = n(n+2) chi_n`; in particular `Delta Re U = -3 Re U`.
The finite four-dimensional periodic lattice has periods at least four, so
each original link occurs once in each of six incident plaquettes. The
action exponent is

\[
S_m(U)=\sum_p\beta_p W_{p,m}(U),\qquad
W_{p,m}=\tfrac12\operatorname{Tr}(z_{p,m}U_p),\quad z_{p,m}\in\{\pm1\}.
\]

All couplings are nonnegative. Original twist labels, actual exterior
weights, and all plaquettes are retained. A source independent of the
differentiated links may be included in the base positive measure. Such a
source may depend on other links; no independence of the latter is used.
For differentiated links touched by a source, R1 gives a separate paid
Sobolev budget. A frozen coordinate is never differentiated as if it were
still Haar-integrated. Global projective quotients can be lifted to Haar
with their actual invariant functions; no product SO(3) replacement occurs.

Write `TV(mu,nu)=sup_A |mu(A)-nu(A)|`, half the L1 density distance.
All class masses below are their actual masses, not equalized reference
normalizers. Every expectation is in the indicated single positive law.

## R1. The actual Wilson Ward budget and the price of a source

**Obstacle.** The pointwise estimate `|grad_e S| <= 6 beta` pays beta squared
in a derivative estimate. The finite-source completion from ETD30 needs to
know which stronger, averaged bound the actual law supplies. Compact-group
integration by parts, as in Chirikjian [S1, Theorem 5.1 proof], is the
mechanism; the following Wilson specialization is derived here.

For any original link `e` still integrated with Haar,

\[
\mathbb E|\nabla_e S|^2=-\mathbb E\Delta_e S
=3\sum_{p\ni e}\beta_p\mathbb E W_{p,m}
\le3\sum_{p\ni e}\beta_p.                                      \tag{1.1}
\]

**Proof.** Haar integration of `div(exp(S) grad_e S)` is zero. Every
incident plaquette is a linear quaternion function of that link or its
inverse, so its Laplacian is minus three times itself. Finally `W<=1`.
This works for each fixed twist label and fixed allowed exterior, hence
also for their actual positive mixture. QED.

For a set `X` of `q` original differentiated links and isotropic coupling,

\[
\mathbb E|\nabla_X S|^2\le18\beta q.                            \tag{1.2}
\]

The marginal score is a conditional mean of the full score. Jensen gives
the same upper bound on the Fisher information of any marginal retaining
these original coordinates and any subset of the labels. No reflection
positivity, weak-coupling expansion, joint defect tail, or assumption about
the plaquette mean is required.

### A source touching X

Let `F` be a complex H1 source amplitude, `Z_F=integral |F|^2 exp(S)>0`,
and define

\[
D_F=Z_F^{-1}\int e^S|\nabla_XF|^2,\qquad
\Psi=Z_F^{-1/2}F e^{S/2}.
\]

Integration by parts of the cross term gives the exact ground-state identity

\[
\|\nabla_X\Psi\|_2^2
=D_F-\tfrac12\mathbb E_F\Delta_XS
       -\tfrac14\mathbb E_F|\nabla_XS|^2
\le D_F+9\beta q.                                                \tag{1.3}
\]

For smooth `F`, expand the square and use
`Re(Fbar grad F)=(grad |F|^2)/2`; the H1 extension follows by approximation.
Kato's inequality bounds the square-root density derivative by that of
`Psi`, so the Fisher information of the full source law, and of its
marginals, is at most `4 D_F+36 beta q`. For a source independent of X,
(1.1) is sharper and yields `18 beta q`.

**Scope.** An averaged score is not a uniform operator bound on arbitrary
L2-normalized sources. In a conditional operator the relevant essential
supremum can contain a second posterior draw; applying (1.1) to that
two-leg quantity is invalid. The FC chain makes this distinction explicit.
The cost `D_F` and the number `q` can grow in physical refinement.

## R2. Posterior Fisher decomposition without rare-class normalization

**Obstacle.** A pooled marginal Fisher bound does not say how the actual
class posterior varies. Reopen Louis [S2, Section 3.1 and Appendix] on
conditional scores and Wibisono–Jog [S3, Lemma 4 and its proof] on backward
Fisher information. The return is an exact identity for the Wilson label,
not an assumption about its prior.

Let `rho(s,x,y)` be the normalized full positive density, with `s=+1,-1`,
retained original links `x`, and hidden variables `y`. Put

\[
w_s(x)=\int\rho(s,x,y)dy,\quad
\pi=w_++w_-,\quad p_s=w_s/\pi,\quad b=p_+-p_-,
\quad a=\nabla_x\log\rho.
\]

The scores `u_s=grad log w_s=E[a|s,x]` and
`g=grad log pi=E[a|x]` give an orthogonal conditional-variance decomposition:

\[
\boxed{\mathbb E|a|^2
=I(\pi)+\int\pi\frac{|\nabla b|^2}{1-b^2}
 +\mathbb E\operatorname{Var}(a\mid s,x).}                       \tag{2.1}
\]

Indeed first split `a=u_s+(a-u_s)` and then `u_s=g+(u_s-g)`.
The middle term is

\[
\sum_s\int\pi p_s|\nabla\log p_s|^2
=4\int\pi\sum_s|\nabla\sqrt{p_s}|^2
=\int\pi|\nabla\arcsin b|^2.                                   \tag{2.2}
\]

Equivalently `grad b=Cov(s,a|x)`. Formula (2.2), or the unnormalized
form `w_+ w_- |u_+-u_-|^2/pi`, handles very small class masses without
separate divisions by their global normalizers. At finite positive Wilson
couplings both class weights are positive; degenerate limits use the
square-root expression and lower semicontinuity.

In the source-independent contract, the middle term in (2.1) is at most
`18 beta q`. It measures variation of the class posterior across the
retained observation. It gives no bound on the constant
`b_0=integral pi b=P(s=+)-P(s=-)`: the posterior can equal any such constant
and have zero derivative. All original class partition functions survive.

## R3. Positive square-root truncation with a paid source envelope

**Obstacle.** Cutting a density's Fourier series can destroy positivity,
and finite matrices can miss concentrated sources. The square-root sphere
map in Khesin–Lenells–Misiolek–Preston [S4, Theorem 3.1 and Corollary 4.2]
suggests a positive approximation of the actual marginal law.

Set `h_s=sqrt(w_s)` in the direct sum of two Haar L2 spaces on `SU(2)^q`;
`sum_s ||h_s||^2=1`. Let `P_D` keep every Peter–Weyl representation with
highest weight `0<=n_e<=D` on each link. With

\[
\tau=\sum_s\|(I-P_D)h_s\|_2^2,\qquad
\Lambda_D=(D+1)(D+3),
\]

the spectral energy inequality and R1 give

\[
\tau\le\frac{\sum_s\|\nabla h_s\|_2^2}{\Lambda_D}
\le\frac{9\beta q}{2\Lambda_D}.                                 \tag{3.1}
\]

For a source amplitude touching X, replace the numerator by
`D_F+9 beta q`. The full per-link dimension of this cutoff is
`(D+1)(D+2)(2D+3)/6`, not just the number of characters. On q links its
power q is the raw dimension; a justified symmetry reduction can decrease
it. A central one-link diagnostic below does not replace this full basis.

If `tau<1`, define the normalized positive law

\[
d\nu_D(s,x)=\frac{|P_Dh_s(x)|^2}{1-\tau}\,dx.                    \tag{3.2}
\]

No positivity of `P_D h_s` is assumed. The Bhattacharyya coefficient obeys

\[
\sum_s\int h_s\frac{|P_Dh_s|}{\sqrt{1-\tau}}
\ge\frac{\operatorname{Re}\langle h,P_Dh\rangle}{\sqrt{1-\tau}}
=\sqrt{1-\tau}.
\]

Cauchy–Schwarz applied to `(sqrt(p)-sqrt(q))(sqrt(p)+sqrt(q))` proves

\[
\boxed{\operatorname{TV}(\mu,\nu_D)\le\sqrt\tau.}                \tag{3.3}
\]

This is a finite positive density approximation with an explicit error,
not a computation of its actual coefficients.

### Paid positive sources

For the same measurable source `0<=G<=M`, let `z=E_mu G>0` and
`alpha=M/z`. If `alpha sqrt(tau)<1`, then `E_nuD G>0` and

\[
\operatorname{TV}(\mu_G,(\nu_D)_G)\le\alpha\sqrt\tau,
\qquad |\mathbb E_{\mu_G}s-\mathbb E_{(\nu_D)_G}s|
\le2\alpha\sqrt\tau.                                           \tag{3.4}
\]

To see the normalization cost precisely, let the positive and negative
parts of `G(mu-nu)` have masses `P,N`. Both are at most `M TV(mu,nu)`.
After normalization the positive part is at most `P/z` if `P>=N`, and
the negative part at most `N/z` otherwise. This proves (3.4).
An arbitrarily concentrated source can have unbounded alpha and is not
covered for free. With `G=1`, individual removed masses `tau_s` also give
`b_D=(b_0-tau_++tau_-)/(1-tau)` and
`|b_D-b_0|<=2 tau/(1-tau)`.

**Return.** A fixed physical source with a paid derivative or envelope
budget has a certified positive representation tail. This does not give a
single cutoff for all normalized L2 sources, nor a cutoff independent of
q and beta. FC and WH address the stronger operator question separately.

## R4. Exact observation heat flow and the surviving scalar

**Obstacle.** Erasing a retained topological detector by smoothing its
observation can look like class balance. The compact-group de Bruijn proof
[S1, Theorem 5.1] and the conditional information identity [S3, Lemmas 1,
3, 4 and proofs] give the exact accounting.

Apply the Haar heat semigroup only to the retained coordinates:
`partial_t w_s,t=Delta w_s,t`. Write `pi_t=w_+,t+w_-,t`,
`b_t=(w_+,t-w_-,t)/pi_t` and fixed masses `p_s=integral w_s,t`.
This is an auxiliary observation channel. Its time is not physical
Yang–Mills transfer time and it changes the observation law.

For a twice differentiable convex function f, integration by parts gives

\[
\frac d{dt}\int\pi_t f(b_t)
=-\int\pi_t f''(b_t)|\nabla b_t|^2.                              \tag{4.1}
\]

For completeness `b_t` satisfies
`partial_t b=Delta b+2 grad log pi · grad b`; substituting it and
`partial_t pi=Delta pi` in the derivative makes the cross terms cancel.
For the binary mutual information,

\[
\mathcal I_t=\sum_s\int w_{s,t}
\log\frac{w_{s,t}}{p_s\pi_t},\qquad
\boxed{\mathcal I_t'=-\int\pi_t\frac{|\nabla b_t|^2}{1-b_t^2}.}   \tag{4.2}
\]

Also `(d/dt) E_pi_t b_t^2=-2 E_pi_t |grad b_t|^2`. The compact group
heat kernel converges to Haar, so `w_s,t -> p_s`, `I_t -> 0`, but

\[
b_t\longrightarrow p_+-p_-=b_0,\qquad
\int\pi_t b_t=b_0\quad\hbox{for every }t.                       \tag{4.3}
\]

The non-Abelian group does not change this conservation law.
Convolution with the central heat kernel decreases the total Fisher
information (conditional-score Jensen, cf. [S1, Theorem 4.2 proof]);
therefore R1 and (4.2) imply

\[
0\le\mathcal I_0-\mathcal I_t\le18\beta q\,t.                   \tag{4.4}
\]

Use `4 D_F+36 beta q` for the paid source variant. The bound controls the
information removed by a short observation smoothing, not the time needed
to decorrelate a physical field. No unconditional convexity of mutual
information in t is claimed; the log-concavity assumptions in some
Euclidean results cannot be silently dropped.

## R5. Stable actual phase-cycle reserve under positive relative error

**Obstacle.** ASR20 RO5 supplies an actual four-cycle loss, while a finite
Wilson approximation changes its conditional bridge denominator and both
marginals. Additive approximation of a signed kernel is insufficient when
that denominator is small. Cohen–Fausti [S5, Theorem 5.1 and Corollary
5.2.1 with proofs] supply the Hilbert-oscillation/TV comparison. The new
return is a dimension-free perturbation theorem for the entire actual
four-cycle, not a rereading of the ASR20 theorem.

### 5.1 Lifted positive pair laws

Let `p_+(x,y),p_-(x,y)>0` be the actual normalized parity pair densities
on fixed reference spaces, including every actual source, message and
class weight. Let `p=p_++p_-`, `o=p_+-p_-`, `a(x)=integral p(x,y)dy`,
`b(y)=integral p(x,y)dx`. A tilde denotes a second positive pair law with

\[
e^{-\epsilon}\le\widetilde p_s/p_s\le e^\epsilon
\quad(s=+,-).                                                    \tag{5.1}
\]

The lifted signs are the same physical label on both sides. If instead
unnormalized positive weights are compared within `exp(+-t)`, their
normalizations give (5.1) with `epsilon<=2t`. Marginalization preserves
these positive comparisons; no rare-class normalization is introduced.

Define reference-density functions

\[
r(y,z)=\int\frac{p(x,y)p(x,z)}{a(x)}dx,\quad
r_B(y,z)=\int\frac{o(x,y)o(x,z)}{a(x)}dx,
\]
\[
r_2(y,z)=\int\frac{r(y,v)r(v,z)}{b(v)}dv,\qquad
c=o/p,\quad u=r_B/r.
\]

For the actual conditional operators `Q,T`, the kernels relative to the
true marginal `pi(dy)=b(y)dy` are
`D=Q*Q=r/(b b')`, `B=T*T=r_B/(b b')`; hence `u=B/D`.
The ASR20 row loss and negative-cycle correction are

\[
d(y)=1-\int\frac{r(y,z)}{b(y)}|u(y,z)|dz,
\quad\ell=d+\kappa_4/8.
\]

The positive four-cycle joint density relative to reference `dy_0...dy_3`
is exactly

\[
w_4=\frac{r_{01}r_{12}r_{23}r_{30}}{r_{2,02}b_1b_3}.             \tag{5.2}
\]

Its root marginal is b. Its conditional expectation of
`F(u_0,u_1,u_2,u_3)=(product |u_j|-product u_j)/2` is `kappa_4`.
This is the normalized ASR20 law, not a trace-normalized cycle substitute.

### 5.2 Propagating relative errors

If two unnormalized positive densities have log-ratio in `[-t,t]`,
their normalized TV is at most `tanh(t/2)`; normalization adds a constant
to the log-ratio and cannot change its oscillation. A direct two-set
proof or [S5] establishes this on general measurable spaces. Our TV is
half the paper's TV norm.

Positive comparisons in (5.1) imply ratios within `exp(+-epsilon)` for
a,b,p, within `exp(+-3epsilon)` for r, within `exp(+-7epsilon)` for r2,
and within `exp(+-21epsilon)` for w4 in (5.2). At fixed root y0 the
normalizing factor b0 is constant, so the conditional cycle TV is at most
`tanh(21epsilon/2)`, with no inverse lower bound on r2.

For the binary posterior `c`, the two lifted probabilities imply
`|c-c_tilde|<=2 tanh(epsilon/2)`. The X-bridge at fixed (y,z) has
unnormalized density `p(x,y)p(x,z)/a(x)`, so its TV changes by at most
`tanh(3epsilon/2)`. Since
`u(y,z)=E_bridge[c(x,y)c(x,z)]`,

\[
|u-\widetilde u|\le\gamma_\epsilon,
\quad\gamma_\epsilon=
\min\{2,4\tanh(\epsilon/2)+2\tanh(3\epsilon/2)\}.                \tag{5.3}
\]

The true D-row distribution has unnormalized density r(y,z), so its TV
error is also at most `tanh(3epsilon/2)`. Since `|u|` lies in [0,1],

\[
|d-\widetilde d|\le\gamma_\epsilon+\tanh(3\epsilon/2).            \tag{5.4}
\]

The sign-free function F is [0,1]-valued and 1-Lipschitz in each of its
four coordinates. Indeed after freezing the other three, it equals
`(A|t|-Ct)/2` with `A=|C|<=1`. Therefore

\[
|\kappa_4-\widetilde\kappa_4|
\le4\gamma_\epsilon+\tanh(21\epsilon/2),
\]
\[
\boxed{|\ell-\widetilde\ell|\le E(\epsilon):=
\min\left\{1,\tfrac32\gamma_\epsilon+\tanh(3\epsilon/2)
+\tfrac18\tanh(21\epsilon/2)\right\}.}                          \tag{5.5}
\]

In particular `E(epsilon)=(165/16)epsilon+O(epsilon^3)` near zero.
If the actual even pair law Q is unchanged and only
`sup |c-c_tilde|<=delta`, the same proof improves this to

\[
\boxed{|\ell-\widetilde\ell|\le\min(1,3\delta).}                \tag{5.6}
\]

These estimates include sign changes of B: F avoids differentiating a
discontinuous sign, and zero B-edges cause no singularity.

### 5.3 Returning to occupation and full-source completion

ASR20's actual theorem is `I-T*T >= M_ell`, proved by signed telescoping
around the normalized four-cycle and its exact edge marginals. If
`tilde ell>=lambda+E(epsilon)` outside a specified set A, (5.5) proves
`ell>=lambda` outside that same set. The actual bad-row mass satisfies
`pi(A)<=exp(epsilon) tilde pi(A)`.

For the SAME raw finite function frame phi, its actual bad-set Gram
concentration is

\[
\theta=\sup_{v\ne0}
\frac{\int_A|v\cdot\phi|^2d\pi}{\int|v\cdot\phi|^2d\pi}
\le e^{2\epsilon}\widetilde\theta.                              \tag{5.7}
\]

Zero denominators are removed by quotienting the frame's null space.
This comparison does not automatically apply to different law-dependent
frames; they must be transported explicitly. Together with a paid
preceding regularizer, these quantities feed FC5's full-L2 two-step
certificate. WH supplies positive separator approximations with a true
operator error; actual finite Gram entries and the good-row occupation
still have to be estimated from Wilson dynamics.

## Primary sources and exact reading scope

- **S1:** G. S. Chirikjian, *Information-Theoretic Inequalities on Unimodular
  Lie Groups*, [arXiv:0906.0330v1](https://arxiv.org/abs/0906.0330).
  Theorems 4.2 and 5.1 and their full displayed proofs read. We use compact
  bi-invariant trace Fisher and Haar integration by parts, not a claimed
  physical logarithmic Sobolev inequality.
- **S2:** T. A. Louis, *Finding the Observed Information Matrix when Using
  the EM Algorithm* (1982), [primary PDF](https://markirwin.net/stat221/Refs/louis1982.pdf#page=3).
  Section 3.1 equations (3.1)–(3.3) and Appendix derivation read. Its
  conditional-score mechanism is rederived for the group coordinates.
- **S3:** A. Wibisono and V. Jog, *Convexity of mutual information along
  the heat flow*, [arXiv:1801.06968v2](https://arxiv.org/abs/1801.06968).
  Section II-C/D, Lemmas 1, 3, 4 and Appendix B/C proof passages read.
  The compact-group heat identity is proved here; Euclidean convexity
  hypotheses are not transferred. A SciSpace TLDR overstatement was not
  used as a theorem.
- **S4:** B. Khesin, J. Lenells, G. Misiolek, S. C. Preston, *Geometry of
  diffeomorphism groups, complete integrability and geometric statistics*,
  [arXiv:1105.0643v1](https://arxiv.org/abs/1105.0643).
  Theorem 3.1 proof and Corollaries 4.1–4.2 read. The positive spectral
  approximation and source normalization estimates above are our explicit
  adaptations, not a theorem attributed verbatim to that paper.
- **S5:** S. N. Cohen and E. Fausti, *Hyperbolic contractivity and the
  Hilbert metric on probability measures*,
  [arXiv:2309.02413v2](https://arxiv.org/abs/2309.02413).
  Theorem 5.1, its Lemma 5.2 proof mechanism, Theorem 5.1 proof and
  Corollary 5.2.1 proof read. The factor-of-two TV convention is accounted
  for explicitly. It supplies the relative-density comparison, not the
  new Wilson/cycle theorem.
- **Inherited ASR20:** `actual-signed-reserve-twenty-20261208/row_occupation/REPORT.md`
  at `a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`, Git blob
  `18e327674daea70a196a087cc7ebd9a39a00699c`. Entire report read;
  RO5 normalization and quadratic-form proof checked. This intake counts
  zero new events. Its original scripts were not independently replayed
  by the root for this chain; our new finite checks reconstruct the
  relevant cycle from its defining positive joint law.

## Remaining obligations

The first four returns give exact regularity/information accounting for
actual finite Wilson measures. R5 makes actual phase-cycle reserve stable
under an explicitly paid positive approximation. None bounds the
mesoscopic probability of useful reserve, proves a uniform finite frame
size along refinement, makes all source costs bounded, or removes the
original class scalar. Full source coverage, spectrum matching, spatial
extension and the continuum Yang–Mills construction remain OPEN.

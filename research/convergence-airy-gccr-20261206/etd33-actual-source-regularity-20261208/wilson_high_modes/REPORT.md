# ETD33-HM — Wilson high modes and an actual-marginal separator frame

Date: 2026-12-08. Status: analytic lemmas with executable diagnostic checks; no external audit, Lean verification, interacting four-dimensional Gibbs calculation, or mass-gap claim.

## Scope and inherited work

The initial incoming head is `a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`. The actual signed reserve report ASR20 and its coarea/tail appendix were read before this work. Their finite-source reweighting bound and mean energy theorem are intake, not new results here. In particular, an unconditional energy estimate cannot be inserted into a source-conditioned or two-leg posterior estimate without paying that change of law.

ETD12 SW3 already proves the positive Wilson polynomial envelope, its Poisson tail certificate, stability of class integrals, a same-Haar-space Perron-normalized operator estimate, and finite boundary polynomial range under explicit source assumptions. We reuse those statements and do not count their rediscovery. The new operator step below holds the **original actual marginals** fixed, then applies the envelope only on an **interior separator**, producing exact half-block message functions. These functions need not be polynomial in the observed endpoint fields.

All Haar measures are normalized. An SU(2) irrep is indexed by its nonnegative integer degree `n=2j`, dimension `d_n=n+1`, and Casimir `n(n+2)` for the unit-three-sphere Laplacian convention. Statements about the original discrete class label retain that label explicitly. If a class is instead imposed by a nonlocal continuous-field indicator, its factorization is an additional hypothesis, not a free consequence of Wilson locality.

## HM1. Casimir-scale tails for a true one-link Wilson conditional

### The precise conditional law

On a nondegenerate four-dimensional hypercubic lattice, freeze all original links except `e`. Each of its six incident Wilson plaquettes is linear in the unit quaternion `u_e`. Thus, including fixed center twists and arbitrary nonnegative plaquette couplings bounded by `beta`,

\[
 p_H(u)=\frac{e^{H\cdot u}}{F_0(h)},\qquad
 h=|H|\le 6\beta,\qquad F_0(h)=2I_1(h)/h.
 \tag{HM1.1}
\]

The limit at `h=0` is Haar. A nonnegative cap independent of this link may be kept in the frozen weight. An arbitrary cap that depends on `u_e` invalidates (HM1.1).

If some of the remaining links are then integrated out, the conditional law of `u_e` given the retained exterior is a positive mixture of (HM1.1). Indeed, write the full weight as `w_0(z) exp(H(z)·u)`. Its marginal is

\[
 p(u)=\int p_{H(z)}(u)\,
 \frac{w_0(z)F_0(|H(z)|)}{\int w_0F_0}\,dz.
 \tag{HM1.2}
\]

This exact identity uses the actual Wilson mixture, with no independent sampling of its exterior.

For a fixed `H`, a group translation reduces the density to a central one. Its degree-`n` Fourier coefficient is a unitary matrix times

\[
 q_n(h)=I_{n+1}(h)/I_1(h),\qquad q_0=1.
 \tag{HM1.3}
\]

Consequently the operator norm of that Fourier coefficient in any mixture (HM1.2) is at most `q_n(6 beta)`.

### A self-contained ratio bound

Let `R_nu(h)=I_(nu+1)(h)/I_nu(h)`, `nu>=0`, `h>0`. The Bessel integral representation makes `R_nu` the mean of `t` under a tilted measure on `[-1,1]`; its derivative is the strictly positive variance. The Bessel differential equation also gives

\[
 R_\nu'=1-R_\nu^2-\frac{2\nu+1}{h}R_\nu.
 \tag{HM1.4}
\]

Its positivity implies

\[
 R_\nu(h)<\exp\{-\operatorname{arsinh}((\nu+1/2)/h)\}.
 \tag{HM1.5}
\]

For the lower comparison put `g=h/(nu+1+sqrt(h^2+(nu+1)^2))`. The series at zero gives `R_nu-g>0` near zero. At any hypothetical first crossing, (HM1.4) gives `R_nu'=g/h`, whereas `g'=(g/h)(nu+1)/sqrt(h^2+(nu+1)^2)<g/h`; a downward crossing is impossible. Hence

\[
 \exp\{-\operatorname{arsinh}((\nu+1)/h)\}<R_\nu(h).
 \tag{HM1.6}
\]

These are standard Amos-type bounds; the primary source and the exact scope of the reading are recorded in SOURCES.md. Multiplying (HM1.5)–(HM1.6) for `nu=1,...,n`, and using `t/(1+t)<=arsinh(t)<=t`, yields the useful elementary form

\[
 \boxed{
 e^{-n(n+3)/(2h)}\le q_n(h)
 \le e^{-n(n+2)/(2(h+n+1/2))}.}
 \tag{HM1.7}
\]

All constants here concern the actual conditional staple field `h`, not a heat-kernel approximation. Monotonicity in `h` follows from the variance argument for each ratio.

### A computable uniform density tail

For the Peter–Weyl projection `P_<=N` of any mixture with `h<=H`,

\[
 \|p-P_{\le N}p\|_\infty
 \le\delta_N(H):=\sum_{n>N}(n+1)^2q_n(H).
 \tag{HM1.8}
\]

Set `m=N+1`, `a=m+1`,

\[
 r=\exp[-\operatorname{arsinh}((N+5/2)/H)].
\]

The successive ratio bound and three elementary geometric sums give

\[
 \delta_N(H)\le
 e^{-m(m+2)/(2(H+m+1/2))}
 \left\{\frac{a^2}{1-r}+\frac{2ar}{(1-r)^2}
 +\frac{r(1+r)}{(1-r)^3}\right\}.
 \tag{HM1.9}
\]

For a simpler, conservative cutoff, take `H>=1`, `0<delta<=1`, and

\[
 L=\log\frac{2048(H+1)^3}{\delta},\qquad
 N+1\ge4\sqrt{(H+1)L}+4L.
 \tag{HM1.10}
\]

Then `delta_N(H)<=delta`. To verify the constant, put `f(n)=n(n+2)/(2(H+n+1/2))`. Splitting at `H+1` gives

\[
 \sum_{n\ge0}(n+1)^2e^{-f(n)/2}
 \le8(H+1)^3+\sum_{n\ge0}(n+1)^2e^{-n/8}
 <2048(H+1)^3.
\]

Here `exp(-1/8)<=8/9` and the last geometric sum is at most `1377`. The choice (HM1.10) ensures `f(N+1)/2>=L`.

The local absolute-density cutoff is therefore

\[
 N=O\big(\sqrt{\beta\log(\beta/\delta)}+\log(\beta/\delta)\big).
 \tag{HM1.11}
\]

This is a local conditional smoothing statement. It does not imply a full-source transfer norm bound in the actual weighted Hilbert space.

## HM2. Why a relative positive source certificate has a different cutoff

### A sharp projection can become negative

The degree-one projection of the central density is `1+4 q_1(h)t`. At `t=-1` it is negative whenever `q_1(h)>1/4`. Formula (HM1.7) already guarantees this for `h>2/log 4`. Thus a small absolute spectral tail is not, by itself, a positive Wilson replacement or a multiplicative certificate for rare configurations.

### An elementary degree lower bound

Suppose a real polynomial `p` of degree at most `N` satisfies

\[
 e^{-\epsilon}e^{ht}\le p(t)\le e^\epsilon e^{ht},
 \qquad -1\le t\le1.
 \tag{HM2.1}
\]

Its supremum on `[-1,0]` is at most `exp(epsilon)`, while `p(1)>=exp(h-epsilon)`. Chebyshev extrapolation from that interval gives

\[
 |p(1)|\le T_N(3)\sup_{[-1,0]}|p|
 \le e^{N\operatorname{arcosh}3}\sup_{[-1,0]}|p|.
\]

For completeness, the extrapolation inequality follows from alternation: after mapping `[-1,0]` to `[-1,1]`, a polynomial exceeding `T_N` at an exterior point would, after rescaling, differ from `T_N` with alternating strict signs at its `N+1` extrema and also vanish at the exterior point. That forces more than `N` zeros. Therefore

\[
 \boxed{N\ge\frac{h-2\epsilon}{\operatorname{arcosh}3}.}
 \tag{HM2.2}
\]

A general real positive SU(2) Peter–Weyl polynomial with maximal degree `N` obeys the same lower bound for a relative approximation to the central density. Conjugation averaging preserves its degree and the envelope, and the resulting central function is a polynomial in `t`, since `chi_n(t)=U_n(t)` has degree `n`. A translated density is reduced to this case by translation.

There are flat frozen Wilson exterior configurations with `h=6 beta`. Hence a relative, all-exterior, positive polynomial certificate of fixed accuracy can require `N=Omega(beta)`. This proves that the beta-scale cutoff in the existing positive Taylor envelope is not merely an artifact of the old Poisson upper bound.

The all-source issue is exact: if `kappa integral Fw <= integral Fq <= integral Fw` is required for every nonnegative measurable cap `F`, then `kappa w<=q<=w` almost everywhere, by testing indicators of the violating sets. Smooth positive weights make this a pointwise condition. A weaker class of physically regular sources may have a cheaper cutoff, but its restriction and its regularity cost must be stated.

The interval hypothesis in the Chebyshev step matters. A community discussion of Remez inequalities was checked as a scope warning, and the proof above uses genuine intervals; no inequality on arbitrary separated measurable sets is assumed.

## HM3. Relative approximation on the original actual marginals

This closes the normalization gap that ETD12 SW3 left explicit.

Let `w(x,y,z)>=0` be an integrable positive unnormalized weight; `z` includes all hidden fields and any discrete labels. Let `sigma(x,y,z)` be measurable, complex if necessary, with `|sigma|<=1`. Define

\[
 W(x,y)=\int w(x,y,z)\,dz,\quad
 W_\sigma(x,y)=\int\sigma(x,y,z)w(x,y,z)\,dz,
\]

and the actual marginals `W_X(x)=integral W(x,y)dy`, `W_Y(y)=integral W(x,y)dx`. Their common mass is `Z`. Assume

\[
 \widetilde w=rw,\qquad \kappa\le r\le1,
 \qquad0<\kappa\le1.
 \tag{HM3.1}
\]

Use `Q`, `Q_sigma`, `Q_X`, `Q_Y` for the corresponding truncated integrals.

The actual signed conditional operator on `L2(mu_Y)->L2(mu_X)`, `mu_X=W_X dx/Z`, is

\[
 (T_\sigma f)(x)=\frac1{W_X(x)}\int W_\sigma(x,y)f(y)\,dy.
 \tag{HM3.2}
\]

After the **exact** unitary changes `f -> sqrt(W_Y/Z) f`, its Haar/reference-space kernel is

\[
 B_\sigma(x,y)=\frac{W_\sigma(x,y)}{\sqrt{W_X(x)W_Y(y)}}.
 \tag{HM3.3}
\]

There is no remaining partition function in (HM3.3). The positive kernel `B_+=W/sqrt(W_X W_Y)` has operator norm one: it is the conditional expectation contraction in these unitary coordinates.

### Keep the true marginals: the strongest simple bound

Define

\[
 B_\sigma^\sharp=\frac{Q_\sigma}{\sqrt{W_XW_Y}}.
 \tag{HM3.4}
\]

The pointwise domination

\[
 |B_\sigma-B_\sigma^\sharp|
 \le(1-\kappa)B_+
\]

implies, by applying `B_+` to the modulus of the input,

\[
 \boxed{\|B_\sigma-B_\sigma^\sharp\|_{2\to2}\le1-\kappa.}
 \tag{HM3.5}
\]

In the original actual Hilbert spaces the approximating operator is `f -> integral Q_sigma f / W_X`; it is a sub-Markov signed operator. It need not itself be the conditional expectation for a new probability measure. This distinction removes the need to compare two changing weighted spaces.

The bound applies to every `L2` endpoint source, including unbounded ones, by density and continuity. It never divides by a class probability. The total positive actual marginals remain in all inner products.

### If the truncated law is separately normalized

Its canonical unitary kernel is `B_tilde=Q_sigma/sqrt(Q_X Q_Y)`. Set `d=sqrt((Q_X/W_X)(Q_Y/W_Y))`, so `kappa<=d<=1`. At each hidden configuration `r/d` lies in `[kappa,kappa^-1]`. Integrating after taking the modulus gives

\[
 \boxed{\|\widetilde B_\sigma-B_\sigma\|_{2\to2}
 \le\kappa^{-1}-1.}
 \tag{HM3.6}
\]

This bound requires neither selfadjointness nor Perron normalization. For applications below (HM3.5) is preferable.

### Centered and odd sectors

Let `P_X^0`, `P_Y^0` denote the orthogonal complements of the actual constants, which become `sqrt(W_X/Z)` and `sqrt(W_Y/Z)` in the reference coordinates. Applying these same true projectors to both kernels preserves (HM3.5). The rank of `P_X^0 B_sigma^sharp P_Y^0` is no larger than the rank of `B_sigma^sharp`.

For a required center-odd sector, use its actual unitary involution and compress both operators with the same odd projectors. If the truncation must intertwine a finite symmetry group, average the truncated weight over that exact symmetry. The envelope survives, with at most the finite group order multiplying the feature rank. Neither centering nor an odd projection permits deletion of the original discrete class scalar.

## HM4. Truncate only an interior separator; integrate both bulk regions exactly

### Geometric and source hypotheses

Partition the complete set of unfrozen original links into `L` and `R`. Let the observed endpoint variables be `X subset L`, `Y subset R`. Let `C` be every original plaquette containing a link on each side. Keep all plaquettes entirely on one side exactly as they are. Fixed external links may appear in any plaquette and do not change this classification.

For each fixed original discrete label, write the full Wilson weight as

\[
 w(U_L,U_R)=w_L(U_L)w_R(U_R)
 \prod_{p\in C}e^{\beta_p t_p(U_L,U_R)}.
 \tag{HM4.1}
\]

Nonnegative endpoint caps or internal source weights entirely within one side may be included in `w_L,w_R`, subject to integrability. An additional source coupling both sides needs its own finite separated expansion or a separate error bound. An arbitrary nonlocal class indicator has the same obligation.

If an exterior is conditioned on, the statement is uniform in that frozen exterior. Retaining it as an observed variable gives a direct integral of these operators; marginalizing it is a further compression of that conditional construction, not automatically a finite-rank operator. To obtain a global finite rank, partition that exterior as well and include all resulting crossing plaquettes in `C`. This prevents hidden outside paths from being discarded.

### The inherited positive polynomial, applied at a new location

Use the ETD12 SW3 polynomial

\[
 p_{\beta,J}(t)=e^{-\beta}\sum_{k=0}^J
 \frac{[\beta(1+t)]^k}{k!},\qquad
 r_p=\Pr\{\operatorname{Pois}(2\beta_p)>J_p\}.
 \tag{HM4.2}
\]

It satisfies `(1-r_p) exp(beta_p t)<=p<=exp(beta_p t)` for `-1<=t<=1`, including center-twisted plaquettes. Replace only factors in `C` and put

\[
 \kappa=\prod_{p\in C}(1-r_p),\qquad
 1-\kappa\le\sum_{p\in C}r_p.
 \tag{HM4.3}
\]

No plaquette wholly inside either half-block is modified. In particular, the error budget counts the separator, not the length or total four-volume of the block.

### Exact message rank

Let `S_L,S_R` be the links occurring in crossing plaquettes. The product of crossing polynomials is a finite Peter–Weyl polynomial with per-link degree

\[
 D_e=\sum_{p\in C:p\ni e}J_p\le6\max_{p\in C}J_p.
 \tag{HM4.4}
\]

Its finite separated expansion can be written

\[
 \prod_{p\in C}p_{\beta_p,J_p}(t_p)
 =\sum_{\alpha,\gamma}C_{\alpha\gamma}
 \phi_\alpha(U_{S_L})\overline{\psi_\gamma(U_{S_R})}.
 \tag{HM4.5}
\]

The side feature dimensions are bounded by

\[
 D_L=\prod_{e\in S_L}\sum_{n=0}^{D_e}(n+1)^2,
 \qquad D_R=\prod_{e\in S_R}\sum_{n=0}^{D_e}(n+1)^2.
 \tag{HM4.6}
\]

Integrate the entire two sides with their exact Wilson weights:

\[
 L_\alpha(x)=\int w_L(x,\eta_L)\phi_\alpha\,d\eta_L,
 \quad R_\gamma(y)=\int w_R(y,\eta_R)\psi_\gamma\,d\eta_R.
 \tag{HM4.7}
\]

Fubini then proves

\[
 Q(x,y)=\sum_{\alpha,\gamma}C_{\alpha\gamma}
 L_\alpha(x)\overline{R_\gamma(y)},
 \quad \operatorname{rank}Q\le\min(D_L,D_R).
 \tag{HM4.8}
\]

This is the actual integrated half-block message frame. The messages are generally not polynomial in `x,y`; exact interior Wilson interactions and arbitrary one-side caps remain inside them.

The same statement holds for `Q_sigma` when the phase has a finite separated representation compatible with the retained discrete labels. For the original explicit binary label with `sigma=(-1)^m`, retain the two `m` contributions as a finite direct sum, or sum them with their actual signs; a factor of at most two suffices if each fixed-`m` density has (HM4.1) and the other discrete labels remain fixed or retained. Pooling further discrete labels adds their feature count. This does not force the two classes to have equal mass. A phase with unbounded separated rank is not covered by this rank claim, although (HM3.5) still holds.

### An exact finite-matrix full-source certificate

Set `l_alpha=L_alpha/sqrt(W_X)` and `r_gamma=R_gamma/sqrt(W_Y)`, retaining the **original** marginals. Let `G_L=(<l_alpha,l_beta>)`, `G_R=(<r_gamma,r_delta>)` with reference Haar/counting measures. These features belong to `L2` for a finite Wilson block with integrable one-side nonnegative caps: `|L_alpha(x)|` is bounded by a constant times `integral w_L(x,eta_L)d eta_L`, whereas `W_X(x)` is bounded below by a positive fixed-lattice constant times that same integral. Integration proves square integrability. This existence argument does not use that coarse comparison as an error estimate. Polar decomposition now gives

\[
 \|B_\sigma^\sharp\|=\|G_L^{1/2}C_\sigma G_R^{1/2}\|.
 \tag{HM4.9}
\]

Null Gram directions are removed, or simply retained as zero directions. Centering or taking an odd sector amounts to forming the Gram matrices of the correspondingly projected features. Therefore an exact or certified estimate

\[
 \|G_L^{1/2}C_\sigma G_R^{1/2}\|\le q
\]

implies the genuine full-source bound

\[
 \boxed{\|T_\sigma\|\le q+1-\kappa.}
 \tag{HM4.10}
\]

It also supplies two-sided range-tail bounds: if the actual orthogonal projectors contain the ranges of the truncated operator and its adjoint, both omitted operator tails are at most `1-kappa`. No finite list of matrix entries alone was assumed to control the missing sources.

### What remains dynamical

The exact messages and actual Gram entries in (HM4.7)–(HM4.9) contain the interacting dynamics. We have not bounded their signed finite-matrix norm below one, nor proved uniformity under all required exteriors. Finite rank by itself gives compactness at a fixed lattice and no physical spectral gap.

For a fixed physical three-dimensional separator, normally `|C|,|S_L|,|S_R|=O(a^-3)`. Taking `r_p<=delta/|C|`, the inherited Poisson certificate permits

\[
 J=O(\beta+\log(|C|/\delta)).
 \tag{HM4.11}
\]

Along `beta=O(log(1/a))`, with fixed or polynomially small `delta`, this is `J=O(log(1/a))`. The explicit rank upper bound can nevertheless be as large as

\[
 \exp\{O(a^{-3}\log\log(1/a))\}.
 \tag{HM4.12}
\]

This is a quantitative full-source reduction with a visible complexity cost, not a claim of a tractable numerical solution. Also, distributing HM1's absolute error over `O(a^-3)` links makes its logarithm of inverse error of order `log(1/a)`; the local square-root-beta improvement does not automatically improve the physical many-link cutoff.

## HM5. Exact Wilson-rotor rank obstruction and gauge-invariant control

The positive convolution operator `C_h` with density `exp(h t)/F0(h)` on `L2(SU(2))` has the exact eigenvalues `q_n(h)` with multiplicity `(n+1)^2`. This is the single-link factor appearing in the primary transfer-matrix character argument. It is not the whole interacting four-dimensional transfer operator.

For any rank-`D` approximation `A`,

\[
 \|C_h^w-A\|\ge s_{D+1}(C_h^w).
 \tag{HM5.1}
\]

Here is the needed proof without importing an uninspected singular-value theorem. The span of any `D+1` eigenvectors intersects `ker A` nontrivially. On that span `C_h^w` has norm from below at least the smallest selected eigenvalue. Applying `C_h^w-A` to a unit vector in the intersection gives (HM5.1); truncating the largest eigenvalues attains it.

Thus, if `0<delta<1`, every rank approximation with error at most `delta` must include at least the sum of the multiplicities of degrees satisfying

\[
 n(n+3)<\frac{2h}{w}\log(1/\delta),
 \tag{HM5.2}
\]

by the lower bound in (HM1.7). For unrestricted source functions and fixed `w,delta`, the necessary rank grows as `Omega(h^(3/2))`.

For **conjugation-invariant** sources the multiplicity is one per character, not `(n+1)^2`. The lower bound then grows only as `Omega(sqrt(h))`. In the center-odd sector retain odd `n` only; both growth orders remain, with different constants. This distinction prevents importing gauge-coordinate multiplicities into a physical source count.

For a control consisting of `M` independent rotors, a tensor with fundamental degree on exactly `k` coordinates has eigenvalue `q_1(h)^(wk)`. Its multiplicity is `binom(M,k) 4^k` on unrestricted functions and `binom(M,k)` on functions invariant under separate conjugations. Under simultaneous center flip it is odd exactly when `k` is odd. Every such collection with eigenvalue greater than `delta` contributes to the necessary rank. No factorization of an actual Wilson block into independent rotors is asserted.

The U(1) control has eigenvalues `I_|n|(h)/I_0(h)` and nonzero-frequency multiplicity two, giving a square-root-`h` mode count at fixed `w,delta`. The relative Chebyshev argument also applies after symmetric trigonometric averaging. Hence none of HM1–HM5 separates non-Abelian confinement from Abelian smoothing; the missing signed finite-matrix contraction in (HM4.10) is still the dynamical target.

## Validation and status

Run `python check_high_modes.py` in this directory. The script checks ratio inequalities, the explicit infinite-tail majorant, the negative sharp projection, exact rational character expansions of the positive polynomial, actual-marginal signed operator comparisons on varying positive finite joint laws, a continuous SU(2) convolution separator with exact spectral integration, and the rotor mode counts. Floating-point checks are diagnostics, not interval-certified integration of the interacting Wilson measure. Counts and maxima are written to `CHECKS.json` and `CHECKS.log`.

The distinct returns are: a sharper actual conditional tail, a necessary degree price for relative all-source approximation, an actual-marginal full-operator bridge, a separator-based exact message frame, and a Wilson-rotor rank obstruction that distinguishes unrestricted from invariant sources. Old positive Taylor coefficients, old SW3 source stability, and the three public lab artifact refreshes have zero novelty count. The events ledger records the primary reading scope and the source-access limitations of each return.

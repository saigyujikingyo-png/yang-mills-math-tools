# WA0 — Independent same-model audit of the complete Wilson window input

Status: **AUDIT-PASS-WITH-STATED-SCOPE**, not promotion to independently established theorem. Baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`. All inherited documents retain PROVED-DRAFT status. This pass checks an actual chain, rather than testing only individual eigenstates or a replacement Gaussian model.

## 1. Model and exact scope

Work on the original untwisted SU(2) spatial torus, with probability Haar and all original spatial and temporal Wilson factors. Restrict to the complete Gauss physical Hilbert space. For this audit the inherited SD5 domain is dyadic spatial periods at least eight; the separate closed-cube extension permits every even spatial period at least four. No pinning, magnetic twist, conditioned bridge, or arbitrary source law is imported.

Write the magnetic deficit multiplier as

\[
 M=\exp[-\beta D_{\rm sp}/2],\quad
 A=MKM,\quad G=K^{1/2}M^2K^{1/2},\quad V=K^{1/2}M.
\]

The original report sometimes uses `exp(beta sum W/2)` instead of this deficit convention. They differ by a common positive scalar; the actual windows and all relative spectral assertions agree. On the physical space, `A=V*V`, `G=VV*`. The kinetic eigenvalues per original link are

\[
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\quad c_0=1.
\]

Let `lambda` denote the common **global** physical Perron root. Define

\[
 E_\theta=1_{[\theta\lambda,\lambda]}(A),\qquad
 F_\theta=1_{[\theta\lambda,\lambda]}(G),\quad0<\theta\le1.
\]

Every electric-sector component lying in this window is included. The statement does not replace `lambda` by each sector's own Perron root. A sector entirely below the global cutoff is simply outside this window. The finite spatial graph is fixed while the thermal trace length tends to infinity; no continuum/time-volume interchange is used.

## 2. The closing-tree partition estimate really leaves only four free holonomies

The key source-free estimate is ETD30 `R1-PERIODIC-TREE-ENERGY.md`. The earlier BA0 cold audit explicitly had not independently checked this step. Here it is checked combinatorially.

For a d-dimensional periodic grid of volume V, tree gauge leaves

\[
 n=(d-1)V+1
\]

independent Haar coordinates. Let direction zero be the recursive direction and let the remaining torus have volume `V_s`. Put every open zero-direction link at times `0,...,N0-2` in the gauge tree and add a recursive spanning tree in time slice zero. This is indeed a spanning tree: each vertex has a unique path down its zero-coordinate and then recursively to the base root.

Choose all `(0,j)` faces with lower zero-coordinate below `N0-1`, the closing `(0,j)` face for every edge of the recursive base tree, and the recursively chosen base faces. The count is

\[
 (d-1)(N_0-1)V_s+(V_s-1)+(d-2)(V_s-1)
 =(d-1)(V-1)=n-d.
\]

Crucially, these are original Wilson faces. After tree gauge, let `H_x` be the closing zero-link. A leaf `x` of the remaining base tree occurs in exactly one remaining selected closing face. Its occurrence is a single factor `H_x` or its inverse. Integrating this Haar variable gives

\[
 f(t)=\int e^{-t(1-\frac12\mathrm{Tr}U)}dU
 =e^{-t}\frac{2I_1(t)}t,
\]

regardless of the other fixed links. Remove that face and continue toward the root. The root holonomy remains free. Next, each remaining open chain of spatial links can be integrated backwards from slice `N0-1` to slice one, again eliminating exactly one selected face per link. Recursion in the base slice leaves d free Haar holonomies in total.

This is not a factorization of the actual interacting law: only after dropping the other nonnegative deficits for an **upper partition bound** are these integrations performed. The potentially problematic unselected closing faces have already disappeared from that upper bound. No uncontrolled Jacobian arises from tree gauge with probability Haar.

For a fixed prescribed central plaquette sign, Haar translation absorbs the sign at the elimination step. The lower estimate needed here uses only the untwisted model. On that model, restricting all n residual links to the cap of geodesic radius `beta^(-1/2)` gives

\[
 c^n\beta^{-3n/2}e^{-8P}\le z_\beta
 \le f(\beta)^{n-d},\quad
 c=\frac8{3\pi^3},\quad P=\frac{d(d-1)}2V.
\]

The Haar cap estimate follows from `sin t >= 2t/pi` for `0<=t<=1`. Four such links give face deficit at most `8/beta` by the group metric triangle inequality. Also `f(t)<=sqrt(2/pi)t^(-3/2)`. Both inequalities hold for every finite allowed graph, beta at least one.

For four dimensions, `n=3V+1`, `m=n-4=3V-3`, `P=6V`. It follows that

\[
 \log\frac{z_{\beta/2}}{z_\beta}
 \le K_0 V+6\log\beta
 -\frac32\log\frac{16}\pi-\log c,
\]

where

\[
 K_0=48+\frac32\log\frac{16}\pi-3\log c.
\]

The unmatched power of beta is four-dimensional and **not proportional to V**. This is the decisive normalization fact.

`checks.py` independently reconstructs the original faces, the complete tree, and the ordered eliminations. It verifies that every eliminated residual link lies in exactly one remaining selected face, not merely that the counts match.

## 3. Physical trace normalization: no hidden sector sum or extensive beta cost

At temporal length N the exact original Gauss-projected transfer trace is

\[
 \mathrm{Tr}_{\rm phys}(A_{t,\beta}^{,N})
 = f(\beta)^{-3NV_s}Z_N(t,\beta).
\]

Here the first coupling is spatial and the second temporal. The common normalization occurs because `p_beta(U)=exp[-beta(1-Re U)]/f(beta)` on each of the `3NV_s` temporal plaquettes after inserting the Gauss integrals. The Gauss integrals are exactly the temporal link variables. This is a trace over the complete physical Hilbert space, not a neutral-only trace and not a trace divided by an unknown ground-state weight.

Since the temporal deficits are nonnegative,

\[
 Z_N(\beta/2,\beta)\le z_{\beta/2},\qquad
 Z_N(\beta,\beta)=z_\beta.
\]

Take Nth roots with beta and the spatial graph fixed. Positivity and trace class imply `Tr(A^N)^(1/N) -> ||A||`. The harmless `6 log beta` and other graph-independent scalar terms vanish after division by N. Thus

\[
 \frac{\|A_{\beta/2,\beta}\|}{\|A_{\beta,\beta}\|}
 \le e^{K_0V_s}.
\]

This is the paid SD4 global free-energy price. It does not yet give a local estimate; SD5 is needed to remove the extensive `V_s` from a local observable.

## 4. Whole-window admission is stronger than checking every eigenstate

For a bounded nonnegative multiplication `D`, put `A_s=e^{sD/2}Ae^{sD/2}`, `Lambda_s=||A_s||`, and `C=e^{-sD/2}`. Then

\[
 \theta\lambda E_\theta\le A=CA_sC\le\Lambda_s C^2.
\]

Congruence by the bounded inverse of C gives

\[
 C^{-1}E_\theta C^{-1}\le
 \frac{\Lambda_s}{\theta\lambda}I.
\]

The operators `C^{-1}E` and `EC^{-1}` have the same norm. Consequently

\[
 E_\theta e^{sD}E_\theta
 \le\frac{\Lambda_s}{\theta\lambda}E_\theta.
\]

This direct proof is equivalent to SD3's Douglas-factorization argument. It controls **every coherent linear combination**, hence all off-diagonal source-Gram entries by form order. A bound on only diagonal eigenstate expectations would not be enough: the matrix `[[1,1],[1,1]]` has both diagonal entries one and operator norm two. The audited proof avoids that mistake.

The inverse of C is bounded at any fixed graph because D is a finite sum of bounded face deficits. No inverse of A or of a rare sector mass occurs in this admission lemma.

## 5. Spatial reflection positivity is applied to the source-free law

For a spatial site reflection on an even torus, no original link or plaquette meets both open halves. Boundary links are held fixed. Haar variables and the Boltzmann weight factor into positive and reflected negative half contributions with a positive boundary weight. For half-supported complex functions,

\[
 \int F\overline{\Theta G}\,d\mu
 =Z^{-1}\int db\,w_0(b)I_F(b)\overline{I_G(b)}.
\]

The orientation reversal of normal links includes inversion, preserving Haar measure and the real Wilson trace. The full temporal column can be included in the local variable algebra. This establishes site-reflection positivity at each finite N. No reflection positivity is asserted for `|psi|^2 dU`.

SD5 then uses the exact chessboard inequality for reflected translates of strict-interior spatial blocks. Its subset of faces sums to at most `D_sp`, so the disseminated insertion is bounded by the fully halved spatial-coupling partition function. Taking the thermal trace limit first gives `Lambda_I/lambda <= exp(K0 q ell^3)`. Only after this step does the full-window admission lemma apply.

This is logically valid and pays the volume factor: `V_s` is multiplied by the block fraction `q/(V_s/ell^3)`. The physical sources are admitted after the source-free localization. The eight shifted meshes cover every original spatial face at `ell=4`; this is a geometric covering, not a source-dimension union bound.

The dyadic/interior restriction is sufficient but stronger than needed. The companion closed-cube proof removes it by paying overlap exactly. It does not remove the untwisted, unpinned, even-period restrictions.

## 6. ETD36 kinetic-image input survives a separate check

The needed kinetic-image law concerns `Vf/||Vf||`, not bare Fourier coefficients of f. Its proof first tilts selected **original links** from beta to `2 beta` while leaving all magnetic factors unchanged. With `z(t)=e^{-t}2I1(t)/t`, the substitution in its Haar integral gives `z(2 beta)>=2^(-3/2) z(beta)`. Positive-kernel domination therefore bounds the tilted Perron root by `2^(3|S|/2) lambda`. This is not incorrectly asserted to be a quadratic-form comparison of pointwise ordered kernels.

For `h_nu=x I_nu'/I_nu`, the Bessel ODE gives `x h_nu'=x^2+nu^2-h_nu^2`. The increasing nullcline bounds `h_nu<=sqrt(x^2+nu^2)<=x+nu`. The difference `h_(n+1)-h_1` stays above `n(n+2)/(2x+n+2)` by the first-crossing argument. Integrating its logarithmic derivative from beta to `2 beta` gives

\[
 \frac{c_n(2\beta)}{c_n(\beta)}\ge2^{\Phi_\beta(n)},\quad
 \Phi_\beta(n)=\frac{n(n+2)}{4\beta+n+2}.
\]

The comparison is now diagonal and genuinely in form order, before magnetic multiplication. It yields, for any normalized f with `<f,Af> >= theta lambda`,

\[
 \mathbb E_{Vf/\|Vf\|}
 2^{\sum_{e\in S}\Phi_\beta(n_e)}
 \le\theta^{-1}2^{3|S|/2}.
\]

The representation tail is actual, includes full magnetic interactions and all admitted electric sectors, and has no bulk-volume price. Monotone convergence justifies unbounded label weights.

## 7. A to G transport: what is paid and what is not

ETD39 correctly chooses, for a unit f in `E_theta`,

\[
 g=A^{-1/2}f,\quad h=Mg,\quad \psi=K^{1/2}h=Jf.
\]

Both g and Ag lie in the original window. If `||E d_p E||<=L_theta/beta`, then

\[
 \operatorname{Re}\langle h,d_pKh\rangle
 =\operatorname{Re}\langle g,d_pAg\rangle
 \le\frac{L_\theta}{\beta\sqrt\theta}.
\]

It is legitimate to use the compressed positive observable here even though `d_p A` need not be positive. The proof estimates its real bilinear form by the norm of `E d_p E`, followed by `||g|| ||Ag|| <= theta^(-1/2)`.

The four original plaquette edges are distinct. Fundamental multiplication changes each doubled spin by plus or minus one, with at most sixteen neighboring four-tuples. The exact symmetric commutator coefficient is `cosh((log k_r-log k_s)/2)-1`, where `k_r` contains only these four link weights. All outside links are spectators; their kinetic factors cancel in this coefficient.

The kinetic-image tail applies to `g/||g||` since its Rayleigh quotient is at least `theta lambda`, while `Vg=psi` is normalized. Thus the commutator remainder is actually paid under the correct G-window law. The separate `KINETIC-TRANSPORT.md` gives a simpler second-moment estimate. The original higher-moment estimate is also valid. Both give

\[
 \|F_\theta(1-W_p)F_\theta\|
 \le \frac{C_*}{\theta\beta}
\]

with a finite volume-independent constant. The finite-window inverse never claims to be a globally bounded inverse on the full Hilbert space.

## 8. Boundaries of the audit

1. A mixed-sign background, pinned kernel, odd spatial period, or arbitrary conditioned/posterior source is not admitted by this proof. The source-free vacuum-only alternative is a separate statement and was not needed here.
2. The complete-window estimate is center-even local ultraviolet information. Its Abelian counterpart does not distinguish massless Maxwell from a massive theory. No physical contraction follows from it alone.
3. The full-window conclusion is uniform in volume but carries explicit `theta^(-1)`. When theta tends to zero it cannot be treated as a uniform fixed constant.
4. The exact source-free and geometry arguments were audited, not all later ETD39–42 entropy/rank/coherence results. Their use of this inherited local estimate may now cite this scoped verification, but is not thereby fully audited.
5. No actual four-dimensional transfer matrix was diagonalized. The checker certifies finite combinatorics and floating matrix identities; analytic proofs carry the all-volume conclusions.

**Result:** no fatal flaw was found in the requested inheritance. The serious remaining dynamical uncertainty is still the boundary coherence/Rayleigh and fixed-physical-time residual problem, not a hidden rare-category denominator or missing full-window cross term in this chain.

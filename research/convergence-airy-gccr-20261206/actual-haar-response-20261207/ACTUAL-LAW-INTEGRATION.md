# Actual-law integration: two paid finite branches, one open physical gate

Date 2026-12-07. Base `5cf5d30cb3be4117c765938f6e792a708ee44cdf`.
This is the typed join to the other head's [ETD13 CMH2 / CF1 / CFR1](../ETD13-ROUTE-B-COARSE-MARKS.md) and the preceding [original-score packet](../neon-scale-response-20261207/README.md). Joining and review are not new ETD cycles.

## 1. The topology-preserving branch: AM3 → CMH2

**Input.** Original finite isotropic-coupling Wilson plaquette action on an even periodic N0×N1×N2×N3 graph, with distinct period-two parallel links, fixed temporal twists k, magnetic coclosed 23-stacks, and a nonnegative retained-link source invariant under the prescribed center moves. H=1 qualifies; any nonnegative retained SO(3) function qualifies. An arbitrary fundamental, private-link or time-dependent source does not qualify by assertion.

**Actual integration.** The STAR1 selected links occur exactly once in each plaquette. Their independent Haar integration gives a product of Bessel factors while leaving every exterior variable in the true outer measure. Selected winding stacks at even-even 23-positions meet distinct stars. Thus

\[
W(Q,k,s)=W_0(Q,k)\exp\Big(\sum_{j=1}^K h_j(Q,k)s_j\Big),\quad
|h_j|\le A H_\beta.
\]

W0 contains all mark-independent factors and each marked pair's geometric mean. The actual marginal is proportional to W0 product_j(2 cosh h_j). Center relocation acts on retained links, so allocation dependence only through total parity after full integration is compatible with singleton fields before that integration.

**Paid output.** For this one step, CMH2 has no mixed terms and has the deterministic budget

\[
D=\sum_j-\log\tanh(AH_\beta)=K[-\log\tanh(AH_\beta)].
\]

All labels and endpoint normalizations are retained. It gives the actual finite certificates, not a fitted beta_eff. A positive neutral sum over k preserves the absolute bound. A signed electric-sector projector requires separate analysis.

**Remaining physical price.** On n^4, A=n² and K=n²/4, so D tends to zero. One bare Haar erasure is not an RG spacing-doubling map. A subsequent integration generates mixed terms unless proved otherwise. It must return a usable actual budget on a fixed physical block, with the complete source, priors and twist scalar. The mechanism also exists in U(1), so the paid finite bound is not the non-Abelian infrared distinction.

## 2. The source-response branch: OM → R10 → original-score envelope

**Input.** An actual finite Wilson law w_t(y,u) with compact private SU(2) coordinates u; fixed observation Y measurable in retained y; all physical labels and scalars; fixed nonnegative retained source. Define the original score S_t=partial_t log w_t and L_t=Delta_u+grad_u(log w_t) dot grad_u.

**Paid analytical adapter.** For H_j=L_t f_j, E_t[H_j|Y]=0. A configuration-independent m and Y-measurable a_j give

\[
I_Y(t)\le E_t[(S_t-m-\sum_j a_j H_j)^2].
\]

The constant m may be chosen separately for each deterministic t or path cell; it may not be a function of Y. A source with private dependence changes the generator, and a hard private restriction creates a boundary term. Neither is free.

With the previously certified positive all-spin envelope kappa_t w_t<=w_J,t<=w_t, use the **original** S_t and H_j inside the square:

\[
I_Y(t)\le\kappa_t^{-1}E_{J,t}[(S_t-m-\sum_j a_jH_j)^2].
\]

No centering identity under the surrogate is required. The nonnegative square permits multiplicative transfer, avoiding the additive oscillation price for this particular adapter. It does not make unknown moments known.

**Paid finite evaluation.** The two-link conditional with all eleven incident plaquettes has

\[
w_s(u,v)=\exp\{(4+s)\beta u_0+\beta u\cdot v+5\beta v_0\},\quad s\in[-1,1].
\]

All other links are fixed to identity and the free links share exactly one plaquette. The source is precisely exp(5 beta v0), fixed along s. Period-two geometries with two shared plaquettes are excluded. R10 evaluates full-path residual moments by positive series, exact rational tails and cellwise likelihood control. OM2 independently encloses the same actual scalar with direct fiber intervals.

**Unpaid global input.** This sign is a local insertion. It is not a global cocycle. The retained observation is an observable relative to the fixed boundary frame; no complete physical observable algebra is identified. The actual thermal exterior, allowed endpoint source, global twist path, prior and continuous physical thickness still need payment.

## 3. Prior and normalization cannot be projected away

For two endpoint masses Z+ and Z-, define b=(Z+−Z-)/(Z++Z-), normalized observed laws p±, normalized affinity H_Y=int sqrt(p+ p-), and common-mixture affinity

\[
A_Y=\frac{2\sqrt{Z_+Z_-}}{Z_++Z_-}H_Y=\sqrt{1-b^2}\,H_Y.
\]

At beta=1 in the eleven-face conditional, L_Y<0.064913 and H_Y>0.997893, while b_local≈0.603137. The scalar is explicitly present. OM3 amplifies a common label over Dirichlet-separated actual containers: normalized length tends to zero while b tends to one. These controls rule out a normalization-losing inference, not a theorem which also controls actual priors.

## 4. R10-JOINT: one positive budget for scalar and observed response

This is an immediate integration of R10, checked during the concurrent ETD14 join; it adds **zero** new ETD cycles. Keep the original positive unnormalized path w_t, source and observation fixed as above. Let m_t be configuration-independent and choose conditionally centered controls. Write

\[
Q_t=E_t(S_t-m_t-\sum_j a_{j,t}H_{j,t})^2,\quad
F=\log(Z_1/Z_0),\quad M=\int_0^1m_t\,dt,\quad
\mathcal E=\int_0^1\sqrt{Q_t}\,dt.
\]

All statements are invariant under reparametrizing the path, including the [-1,1] local interpolation. Conditional Jensen actually gives the stronger simultaneous inequality

\[
I_Y(t)+(E_tS_t-m_t)^2\le Q_t.
\]

Since partial_t log Z_t=E_t S_t, Minkowski in R² yields

\[
\boxed{(F-M)^2+4\mathscr L_Y^2\le\mathcal E^2.}
\tag{R10-JOINT}
\]

In particular, if mathcal E<pi, the common-mixture affinity obeys

\[
A_Y\ge\operatorname{sech}\!\left(\frac{|M|+\mathcal E}{2}\right)
\cos\!\left(\frac{\mathcal E}{2}\right).
\]

A stronger computable bound is the minimum, over 0<=x<=mathcal E, of
sech((|M|+x)/2) cos(sqrt(mathcal E²−x²)/2). This uses the same budget once rather than assigning its full size separately to each error. The simpler displayed bound already keeps the scalar explicit.

If kappa_t w_t<=w_J,t<=w_t, replace Q_t by its positive certified upper bound kappa_t^-1 E_J,t(original residual)^2. No surrogate derivative or scalar deletion occurs. This is a genuine joint adapter to `P1-MARKED-SCALAR-RENORMALIZED-COLLECTIVE`; actual physical smallness of both the integrated center M and the residual mathcal E is **not** established by the finite examples. In particular adding a pure t-dependent scalar to log w_t changes M; conditional controls cannot erase its contribution to F.

## 5. The new boundary obstruction and the exact next target

SE1 expands the actual CI2 cross-section to2×4, but the certified longitudinal side becomes98 at beta=.5 and920 at beta=.75. SE2 proves that this Ising sufficient upper envelope tends to one under isotropic scaling. It is not a lower bound on actual Wilson b.

SE3 rules out a uniform pointwise quarter-coupling improvement over the allowed anisotropic frozen-boundary class. At lambda=10^7,J=log2,n3=4 the actual neutral conditional ratio is >.93208, whereas the proposed quarter reference is <=.1296. The boundary's probability under the physical source-weighted common law is **unpaid**. Thus a distribution-averaged improvement remains a legitimate target.

The next physical attack must provide at least one of:

1. **Actual thick marked action:** after legitimate fixed-physical private integration, retain all coefficients and prove CMH2 D>=kappa K on an actual source-weighted event with controlled complement; or prove a directly signed parity estimate retaining the same law.
2. **Actual thick response plus prior:** construct private controls on an admissible physical cut, certify a small integrated positive residual under the actual source, and separately control the endpoint masses/relative cut refund. The eleven-face certificate supplies a template, not that physical estimate.

Boundary pinning, detector collars and mixed higher marks are explicit adversarial cases for both routes. P2 requires the interacting neutral/all-required-sector spectral comparison at fixed positive physical time; P3 requires the specified continuum and spatial limits. None is discharged here.

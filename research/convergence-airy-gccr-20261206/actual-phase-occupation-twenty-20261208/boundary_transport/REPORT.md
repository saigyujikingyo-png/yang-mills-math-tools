# Boundary transport: true joint dominoes and the actual cost of independent-star replacement

**Five sequential ETD returns, 2026-12-08.** Baseline at entry: `10e058e3b34d2b09ab4b1ede226e79eb94182a45`. Additive work only; no branch mutation, publishing, or external messages were performed by this agent.

## Result and present gate

The original two-link implementation defect can be repaired exactly, with all eleven incident Wilson faces, the true nonlinear marginal message, the updated second conditional, and the full Haar Jacobian. Under a concrete strong-staple condition, that nonlinear message has a normalized correction bounded uniformly in beta; a fraction tending to one of a legal family satisfies the condition under the actual Wilson mean-energy estimate.

A further actual-law theorem explains why this still does not justify replacing the joint blocks by separate stars. Even if the exact correlated exterior marginal and all original class masses are supplied, **every conditionally independent single-link replacement of a growing family of these blocks becomes asymptotically separated from the real law in total variation**. This stronger obstruction uses the actual mean-energy bound and a uniform six-dimensional compact Laplace argument. It does not depend on the old joint bad-face tail.

The gate `P1-ACTUAL-COLLECTIVE-QUOTIENT-TRANSPORT` remains **OPEN**. The missing ingredient is a move of the retained detecting boundary with controlled total outer action and joint-block normalizers. None of the results below establishes the target phase occupation or the physical mass gap.

## 1. Exact joint transport of the full Wilson domino

For two parallel direction-2 links one direction-3 step apart, freeze their complement and all original central labels. A Haar-preserving frozen rotation brings their single shared plaquette to `c u·v`, with `c=β`. The other ten faces remain as two five-staple fields:

\[
 p_{a,b,c}(u,v)=Z(a,b,c)^{-1}
 \exp\{c\,u\cdot v+a\cdot u+b\cdot v\},
 \qquad |a|,|b|\le5\beta.
\]

The first-link marginal and the updated second conditional are exactly

\[
 p^u(u)=\frac{e^{a\cdot u}F_0(|b+cu|)}{Z(a,b,c)},
 \qquad
 p(v\mid u)=\frac{e^{(b+cu)\cdot v}}{F_0(|b+cu|)}.
\]

The factor `F0(|b+cu|)` is the message missed by the old-neighbor composition. The new map first transports this true marginal, then transports the conditional using the **new** target value `u′`. Successive spherical conditional CDFs make the map explicit. A probability-Haar auxiliary frame resolves degenerate axes without pretending a frame-free deterministic equivariant selection exists. The augmented map is SO(4)-equivariant; integrating the frame gives a covariant transport kernel on the original variables.

For source parameters θ, target parameters θ′, and their exact action Sθ,

\[
 \log J_T=S_\theta(u,v)-S_{\theta'}(u',v')
            -\log Z(\theta)+\log Z(\theta').
\]

If an exterior involution F is supplied, the lifted work is exactly

\[
 S_0(z)-S_0(Fz)
 +\sum_i\bigl[\log Z_i(z)-\log Z_i(Fz)\bigr]
 -\log J_F(z).
\]

Thus no block mass, source scalar, cap, or exterior Jacobian is silently removed. The explicit Bessel formulas require sources outside the two links; an internal source must be retained in the joint density and changes these formulas. See [BT1](BT1-JOINT-TWO-LINK.md).

## 2. A normalized message estimate in the actual compact law

Let φ(H)=log F0(|H|), and let m be its gradient. The true Haar covariance and a Bessel-Riccati barrier give

\[
 0\preceq\nabla^2\varphi(H)\preceq |H|^{-1}I,
 \qquad H\ne0.
\]

If

\[
 \theta_0=\frac{c^2}{(|a|-c)(|b|-c)}<1,
 \qquad |a|,|b|>c,
\]

there is a unique self-consistent axis

\[
 u_0=\frac{a+c\,m(b+cu_0)}{|a+c\,m(b+cu_0)|}.
\]

Set h=|a+c m(b+c u0)| and κ=c²/(|b|−c). The true marginal has the exact representation

\[
 p^u(u)=p_{h u_0}(u)\frac{e^{r(u)}}{R},
 \qquad
 0\le r(u)\le\kappa(1-u\cdot u_0),
\]

with

\[
 1\le R\le\left(\frac{h}{h-\kappa}\right)^{3/2},
 \qquad
 p^u\ge (1-\theta_0)^{3/2}p_{h u_0}.
\]

At |a|,|b|≥4β and c=β, the contraction parameter θ0 is at most 1/9. The correction satisfies

\[
 0\le\log R\le\frac32\log\frac98,
 \qquad
 p^u\ge\left(\frac89\right)^{3/2}p_{h u_0}.
\]

The exact scalar decomposition remains

\[
 \log Z=
 \varphi(b+cu_0)-c\,m(b+cu_0)\cdot u_0
 +\log F_0(h)+\log R.
\]

This is an actual compact conditional theorem, derived without assuming a globally convex Euclidean Wilson remainder. A finite log R per block does not bound the sum of all scalar changes caused by a boundary move. See [BT2](BT2-STRONG-FIELD-MESSAGE.md).

## 3. Actual occupation of the strong-field certificate

Mark direction-2 dominoes at bases with x0,x1 even and x3=0 modulo 4, pairing x with x+e3. On the stated compatible periods there are n=V/16 blocks. Every face contains either no marked link, one, or the two links of one block. Therefore distinct blocks have no common incident plaquette and their joint pair conditionals factor exactly after the retained variables are fixed.

For the first five-staple field,

\[
 |a|\ge\beta\left(5-\sum_{j=1}^5d_{p_j}\right),
 \qquad d_p=1-W_p.
\]

If either field is smaller than 4β, one of ten external faces must have deficit greater than 1/5. Under the actual input E[d_p]≤C_E/β,

\[
 \mathbb P\{\text{more than }\epsilon n\text{ inadmissible blocks}\}
 \le\frac{10C_E}{\epsilon\beta}.
\]

This is a statement under the true retained marginal, including its block normalizers. It does not require independent frozen fields. The prior ASR20 AT2 estimate gives C_E=O(1) in its specified refinement regime.

With the stronger inherited joint-face input one also gets a Chernoff tail from specified-subset witness bounds. That version remains **CONDITIONAL**. A zero-count late corollary uses incoming ETD30B R2 only on its dyadic, uniform-coordinate-twist-prior, source-free law; its conservative base is p_eff=p_new^(1/1536). The two constants and scopes are kept distinct. See [BT3](BT3-ACTUAL-DOMINO-OCCUPATION.md).

This occupation is of a local message certificate. It does not establish any target-class flip or signed phase reserve.

## 4. The smallest joint block has irreducible continuous dependence

At the actual flat exterior, the eleven-face law is

\[
 p_\beta(u,v)\propto
 e^{\beta u\cdot v+5\beta u_0+5\beta v_0}.
\]

It has a unique nondegenerate maximum at u=v=I. In each of its three tangent colors the rescaled pair converges to a Gaussian with precision

\[
 Q=\begin{pmatrix}6&-1\\-1&6\end{pmatrix},
 \qquad
 Q^{-1}=\frac1{35}\begin{pmatrix}6&1\\1&6\end{pmatrix}.
\]

The tangent correlation is ρ=1/6, independent of beta. Consequently the smallest KL defect over **all** independent products tends to

\[
 \inf_{q,r}D(p_\beta\Vert q\otimes r)
 =I_\beta(u;v)
 \longrightarrow\frac32\log\frac{36}{35}
 =0.042256315450\ldots.
\]

The minimum is achieved by the exact marginals. Its Hellinger affinity tends to

\[
 h_*=
 \frac{(1-\rho^2)^{3/4}}{(1-\rho^2/4)^{3/2}}
 =0.989381623488\ldots.
\]

This calculation includes the full probability-Haar prefactor of Zβ, and the entropy limit is checked from the exact log likelihood rather than inferred from weak convergence alone. It differs from RT6's test of one particular wrong map and from G4–G6's antipodal zero modes. See [BT4](BT4-IRREDUCIBLE-DOMINO-INFORMATION.md).

## 5. A full actual-law separation theorem

The flat-exterior control can be promoted to a genuine actual-law obstruction. Consider the real disintegration

\[
 P_\beta(dz,du,dv)=\mu_{{\rm out},\beta}(dz)
                  \prod_{i=1}^n p_{i,z}(u_i,v_i)\,du_i\,dv_i.
\]

Compare it to any law

\[
 Q_\beta(dz,du,dv)=\mu_{{\rm out},\beta}(dz)
                  \prod_{i=1}^n q_{i,z}(u_i)r_{i,z}(v_i)\,du_i\,dv_i.
\]

The factors q,r may depend on every retained variable and beta. The outer law is exactly the original one, including all class weights. The explicit eleven-face conditionals require any additional source or cap to be supported in the retained variables. The cited mean-energy bound and the resulting unconditional Wilson separation instance are source-free; retaining an exterior source/cap does not automatically transfer that energy bound. A tilted law needs its own proved energy/occupation price.

For the limiting Gaussian, the square-root-density integral operator has largest singular value

\[
 a_*=
 \left(\frac{2\sqrt{35/36}}{1+\sqrt{35/36}}\right)^{3/2}
 =0.989454717028\ldots<1.
\]

This bounds affinity with every product density. The value is proved using an explicit positive Gaussian eigenfunction and weighted Cauchy–Schwarz. It is slightly larger than h_*, because maximizing affinity and minimizing KL are different optimizations.

The local compact Laplace approximation is uniform for parameter pairs a/β,b/β approaching a common five-staple direction. Every block with total eleven-face deficit D_i≤δ has such parameters, since

\[
 \inf_{n_0\in S^3}
 \left(\left|\frac a\beta-5n_0\right|
       +\left|\frac b\beta-5n_0\right|\right)
 \le\sqrt{70D_i}.
\]

Use the actual mean-energy input and Markov's inequality to pay the retained fraction not in this parameter neighborhood. Fix any constant a_bar strictly between a_* and 1, any γ in (0,1), and δβ tending to zero. Once beta is sufficiently large,

\[
 \boxed{
 H(P_\beta,Q_\beta)
 \le \frac{11C_E}{\gamma\beta\delta_\beta}
       +\bar a^{(1-\gamma)n}.}
\]

The exact identity behind this estimate is

\[
 H(P_\beta,Q_\beta)=
 \mathbb E_{\mu_{{\rm out},\beta}}
 \prod_i H(p_{i,z},q_{i,z}\otimes r_{i,z}).
\]

There is no factorization of the actual outer marginal. Taking δβ=β^(−1/2), C_E=O(1), beta and n tending to infinity gives

\[
 H(P_\beta,Q_\beta)
 \le O(\beta^{-1/2})+\bar a^{(1-\gamma)n}\to0,
 \qquad
 \|P_\beta-Q_\beta\|_{\rm TV}\to1.
\]

The older C_E=O(log β) input also suffices. No growing-dimensional saddle approximation or joint-tail input is involved: the six-dimensional local estimate is uniform, and the true outer occupation is paid afterward. See [BT5](BT5-ACTUAL-LAW-PRODUCT-OBSTRUCTION.md).

This theorem concerns the full joint law. Because P and Q have the same retained marginal, every retained observable, including the target label when retained in z, has the same expectation. The theorem does not by itself imply a wrong value for the class bias. It rules out uniform joint-law comparison and independent-star implementations of the collective operation. The dependence also has an Abelian analogue and is not presented as a signature of non-Abelian confinement.

## Verification and review

The executable [checks.py](checks.py) completed with exit code zero; [checks.log](checks.log) and [checks.json](checks.json) record the run. These are finite incidence checks and continuous quadrature diagnostics, not full Wilson Gibbs samples.

| Check | Actual scope | Outcome |
|---|---|---|
| Original four-dimensional incidence | 10,752 plaquettes, 112 dominoes, three periodic geometries | Every incidence and eleven-face count passed |
| Quaternion action reduction | Eight frozen exteriors with genuine closed center coboundaries; 96 continuous pair tests | Maximum action discrepancy 4.00 × 10⁻¹⁵ |
| True joint CDF transport | Six parameter pairs, inverse and simultaneous SO(4) rotation tests | Maximum inverse discrepancy 3.73 × 10⁻¹⁴; covariance discrepancy 1.89 × 10⁻¹⁴ |
| Full Haar Jacobian | Six numerical six-dimensional tangent determinants | Maximum log-Jacobian discrepancy 1.03 × 10⁻⁸ |
| Actual nonlinear message | 50 strong-field parameter pairs, 6,400 continuous remainder checks | All analytic inequalities passed |
| Continuous Haar integral | Eight concentrations through 240 | Maximum log-integral discrepancy 4.50 × 10⁻¹⁶ |
| Information and optimal affinity | Nine concentrations through 256; 180/260-node comparison | Largest quadrature refinement change 3.39 × 10⁻¹⁴ |
| Correlated outer disintegration | 32 positive finite laws; 192 joint states per law | Direct and conditional-product affinity formulas agreed within 5.56 × 10⁻¹⁶ |

The coordinator reports a separate same-team proof audit of BT1–BT5 with no blocking issue found at that stage. This agent's zero-count review of SP1–SP3 and SP5 appears in [REVIEW-SP3-SP5.md](REVIEW-SP3-SP5.md); its scope includes the original-conditional iteration and source-graph chord pricing. The signed_admission agent also cold-checked BT5’s operator norm, uniform local Hessian/Laplace argument, and deficit witness; its source/cap scope clarification has been incorporated. None of these is an external expert, different-model, or Lean certification.

## Reproducibility and next mathematical task

The complete five-step causal sequence is in [TRIGGERS.md](TRIGGERS.md) and [EVENTS.md](EVENTS.md). [SOURCES.md](SOURCES.md) distinguishes proof texts actually read, discovery metadata, inherited manuscripts, and failed fetches. It also records the exact scope of the late R2 substitution. No tests, source retries, interface translations, or reviews were counted as additional ETD cycles.

The next constructive task is to build an actual retained-boundary transformation F and control

\[
 S_0(z)-S_0(Fz)+\sum_i\log\frac{Z_i(z)}{Z_i(Fz)}-\log J_F(z)
\]

on a suitable set of the real outer law, while verifying that it changes the intended detecting boundary and respects the complete source/target-class experiment. The joint domino construction gives a local unit with its true message exposed. The separation theorem makes clear why the independent-star shortcut cannot supply that collective step.

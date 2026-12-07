# NC3 — Preserve local side weights by charging only covered handles

**Status:** PROVED-DRAFT; the finite transfer-matrix/full-tail arithmetic is EXACT-FINITE-CERTIFICATE. An actual four-dimensional fresh-arm realization and its support/clock budget remain OPEN.

## Trigger and primary-source reading

`NC3-trigger.json` records the failure of a uniform side-density comparison: a thirteen-handle reference near the target leaves only order10⁻⁵ global log-ratio slack, while ordinary side interactions have order1 or larger total oscillation. Reweighting fresh noises also destroys NC2's simple joint-convolution form.

Primary source retrieved: R. G. Edwards and A. D. Sokal, *Generalization of the Fortuin–Kasteleyn–Swendsen–Wang representation and Monte Carlo algorithm*, Phys. Rev. D38 (1988), 2009–2012, DOI10.1103/PhysRevD.38.2009. The search service returned the **actual first-page text**, including Eq1a–b, conditional bond rule(iv), and the beginning of the general product-weight model Eq4, from the author-uploaded PDF <https://www.researchgate.net/profile/Robert-Edwards-25/publication/13330658_Generalization_of_the_Fortuin-Kasteleyn-Swendsen-Wang_representation_and_Monte_Carlo_algorithm/links/53e656c20cf21cc29fd2e1b6/Generalization-of-the-Fortuin-Kasteleyn-Swendsen-Wang-representation-and-Monte-Carlo-algorithm.pdf>. Publisher PDF access failed; the tool exposed screenshot placeholders without readable image payload; a direct download returned403. **Only the actually returned first-page formulas are claimed read**, not the subsequent general algorithm proof. Our adaptation below is proved in full and uses no ferromagnetism, FKG, or source theorem about four-dimensional gauge theory.

The distilled operation is an exact positive enlargement with conditionally independent auxiliary activations. Its use here is to retain the original interaction weights and expose the support of the correlations they create.

## NC3.1 — Exact common side-weight enlargement

Fix the actual retained exterior/latent variables R and a product prior over g handle variables `Y_i=(A_i,B_i)` as in NC1 or NC2. In the latter case R includes **all** correlated heat centers and fixed inter-handle transporters. Let ν_R^0 be that product fresh-noise law. The prescribed, class-independent source and side factors have a displayed factorization

\[
W_R(Y)=\prod_{e\in E}w_e(Y_{S_e};R),\quad
0<a_e(R)\le w_e\le M_e(R)<\infty,
\tag{NC3.1}
\]

where each support S_e is the set of entire handles on which the factor depends. A constant factor has empty support. No source is changed to achieve this factorization. An arbitrary global source may have support all handles; if its infimum is zero, use a_e=0 and declare that factor always active (which can remove all useful contraction).

Introduce N_e∈{0,1} with unnormalized joint measure

\[
\nu_R^0(dY)\prod_e
 \big[a_e(R)\mathbf1_{N_e=0}
      +(w_e(Y_{S_e};R)-a_e(R))\mathbf1_{N_e=1}\big].
\tag{NC3.2}
\]

Summing over N returns **exactly** `W_R ν_R^0`. Normalize by
`z_W(R)=∫W_R dν_R^0` to obtain the original source-weighted augmented prior Q_R; do not replace it by unweighted independent bonds. Conditional on all Y,R, the N_e are independent and

\[
P(N_e=1\mid Y,R)=1-a_e/w_e\le
p_e^*(R):=1-a_e/M_e.\tag{NC3.3}
\]

Let `F(N)=∪_{e:N_e=1}S_e` be the covered handles. Conditional on R,N and all variables Y_i with i∈F(N), the untouched variables remain mutually independent with their **original product prior**. To verify this, every active residual in (NC3.2) depends only on the covered variables, and every inactive factor is the constant a_e(R). Their joint mass and normalizing denominator therefore do not depend on the untouched coordinates. The posterior on R and covered variables changes, and is retained in Q_R.

## NC3.2 — Full-matrix coverage estimate

Let the displayed core word be `G_0 C_1 G_1⋯C_g G_g`, `C_i=[A_i,B_i]`, with G_i depending only on R, and let each untouched handle satisfy

\[
\|E_{\nu^0_R}D_d(C_i)\|_{op}\le\rho_{i,d}(R)\le1.
\]

For the **original normalized side-weighted prior** `ν_R^W=W_Rν_R^0/z_W`,

\[
\boxed{\|E_{\nu_R^W}D_d(G_0 C_1G_1\cdots C_gG_g)\|_{op}
 \le E_{Q_R}\prod_{i\notin F(N)}\rho_{i,d}(R).}\tag{NC3.4}
\]

**Proof.** Condition on R,N and all covered variables. The remaining matrices average to their independent full means in the correct word order. Covered commutators and fixed transporters remain unitary. Their product's operator norm is bounded by the product of the untouched norms. Average this bound under the exact Q_R. No conditional partition weight was dropped. □

The coverage function on the right is increasing in N because all ρ≤1. The conditional law (NC3.3) can be coupled below independent Bernoulli variables `N_e^*~Bern(p_e^*)` using independent uniforms, even though the **unconditional** law of N is correlated. Therefore

\[
E_{Q_R}\prod_{i\notin F(N)}\rho_{i,d}
 \le E_{N^*}\prod_{i\notin F(N^*)}\rho_{i,d}.
\tag{NC3.5}
\]

The right side is a computable finite support-covering partition function. It is not an approximation to the actual normalization. It is an upper bound under a pointwise stochastic domination constructed only after all original variables are fixed.

For any resulting bound A_d(R) on (NC3.4), insert R_d=A_d in NC1.5. The exact conditional masses are

\[
K_m(R)=c(R)z_W(R)
 E_{\nu_R^W}H_T((-I)^mG_0C_1G_1\cdots C_gG_g).
\]

Both original positive scalars c,z_W are retained, and global averaging uses `Q(dR)∝(K_0+K_1)ρ_ext(dR)`. A class-dependent exterior factor is not covered by this formula and must remain in K_m, with its relative scalar paid separately. Twisted faces or sources may be put in W only when their original prescribed factors are common to the two displayed core-sign classes.

## NC3.3 — Exact cyclic pair-interaction bound

Suppose there is one side factor per edge of the cyclic handle graph C_g, each depending on its two adjacent handles, and `p_e^*≤p<1`; additional constant/exterior factors are allowed. Assume `ρ_{i,d}≤ρ<1` for every nontrivial d. A vertex is untouched exactly when its two incident edges are inactive. Under dominating independent bonds, writing q=1−p,

\[
A_d\le C_g(\rho,p):=
 E\rho^{\#\{i:N^*_{i-1}=N_i^*=0\}}
 =\operatorname{tr}
 \begin{pmatrix}q\rho&p\\q&p\end{pmatrix}^{g}.
\tag{NC3.6}
\]

The transfer formula is an exact sum over cyclic binary words, not a thermodynamic-limit replacement. The two eigenvalues are

\[
\lambda_\pm=\frac{q\rho+p\pm
 \sqrt{(q\rho+p)^2+4pq(1-\rho)}}2,
\quad C_g=\lambda_+^g+\lambda_-^g.
\]

For 0≤p<1 and 0≤ρ<1, `λ_+<1`. In particular no tiny global density-ratio error is needed to obtain a decay with handle count. This is a theorem for a graph of side-factor supports, not a claim that an actual four-dimensional block already has this graph.

**Exact positive correlated-side certificate.** Take g=100, T=1/16, fresh arm times s_i=t_i=1, arbitrary latent centers/interspersed transporters, and arbitrary positive side factors on the cycle satisfying

\[
\operatorname{osc}\log w_e\le\log2
\quad\Longrightarrow\quad p_e^*\le1/2.
\]

Put `ρ=(111/200)²` from NC1 and compute the rational matrix power in (NC3.6). Using the full-tail bound `H_(1/16)(I)<83`, the checker proves

\[
\boxed{|b|\le
 \frac{83\,C_{100}(\rho,1/2)}
      {1-83\,C_{100}(\rho,1/2)}
 <1.48216\,10^{-5}<1/40000.}\tag{NC3.7}
\]

This allows each of one hundred side factors to have logarithmic oscillation as large as log2. The total allowed oscillation can be100log2; no false cancellation of that total in a uniform density sandwich is used. The statement is uniform over the actual shapes of these factors subject to their support and pointwise range, and it includes nonscalar, potentially signed representation coefficients through the denominator lower bound.

A Wilson-shaped side factor `exp[h f(Y_i,Y_j)]`, |f|≤1, fits when `2|h|≤log2`. Here h is a specified coupling in this finite reference/adapter. It is not identified with a physical renormalized Wilson coupling by assertion.

## Weak-scale cost and controls

For p=1−q with q↓0, `1−λ_+=(1−ρ)q²+O(q³)`. If the only range bound for a side factor is the bare Wilson bound `osc log w≤2β`, then q=e⁻²β and the sufficient cycle length from this coarse coverage estimate grows like e⁴β for a fixed tolerance, even with already order-one arm smoothing. Known microscopic face prefixes do not provide those arm times. Thus the adapter does not silently close the UV–IR gap.

For U(1), all commutators are1, the base nontrivial representation contraction isρ=1 and `C_g(1,p)=1`; the construction gives no class balance. A factor with support all handles and a_e=0 makes the coverage bound1, correctly exposing arbitrary-source concentration. Correlated reset laws in NC2 need not have a product prior plus this bounded local-support factorization at affordable p; their smooth positivity alone does not meet the theorem.

## Returned physical target

The physical gate is now sharper: derive a genuine four-dimensional joint fresh-arm decomposition (or prove the indicated matrix contractions after conditioning on R, N and **all covered variables**, retaining product independence of untouched handles; chronological mean bounds alone are insufficient by NC2) and record the supports/ranges of all remaining source, side-face and transporter-dependent factors. Then estimate the **actual positive coverage law**, optionally improving its Bernoulli envelope. This is a meaningful replacement for asking the entire source-relative correction to be uniformly10⁻⁵. It does not establish that Wilson coarse blocks have thirteen or one hundred legal fresh handles, that their auxiliary arm times are order1, or that an ambient cocycle has only the displayed core support. P1/P2/P3 remain OPEN.

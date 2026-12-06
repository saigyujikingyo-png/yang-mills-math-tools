# Full-gauge Gaussian witnesses and sparse tensor production

Independent audit and finite-lattice follow-up to COL-27 at commit 5481dd799e8ec0e9a4586f20ca04286618bba294. The minimum-edge representation in §7 gives a direct proof of the small-ball bound in §6, with smaller local inverse and spectral-cap constants. A separate sparsity estimate charges the two local–collective cross terms in the neighborhood from (FV) to the frozen source variance.

## 1. Read scope and audit

- Read every section of [COL-27, Full-gauge connection inverse](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/FULL-GAUGE-CAP.md). The witness inequality and local inverse block bound in §2, the Gaussian moments and anchor argument in §3, and the differentiated Ward identity and trace estimates in §4 are valid. The §6 central-disk density estimate is valid on its stated central disk. In §7 the Hardy calculation is under a shifted isotropic Gaussian, and the constants in (WH) and (FV) follow from the stated counting.
- Read every section of [COL-25, Ward–Hardy control](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/gauge-orbit-fibre-1204/WARD-HARDY.md). The exact even-subgroup Ward trace and the 24-dimensional radial Hardy argument are valid. The radial sign uses gauge-center evenness at the fixed star and convexity of the observation likelihood factor. The exponent \(3/11\) is compatible with the fixed-volume start \(g(t)=O(t)\). The two parity projections would need a separate angle estimate to control the full gauge orbit.
- Read [PRE-01, Fixed terminal augmentation](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/FIXED-TERMINAL.md), [PRE-02, Mixed response Riccati](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/RICCATI-HERMITE.md) and [COL-29, Exact swap reserve](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/SWAP-RESERVE.md) for the fixed-augmentation tensor decomposition and the relation between the remaining source variance and physical loss.

The original use of the rough overlap factor \(12\) is valid. For these particular patterns the exact factor is \(4\). An edge of any fixed coordinate direction occurs in two of the three plaquette patterns, in two oriented positions per pattern. Each position gives one translate containing a prescribed unoriented edge. The four translates are distinct even at side length four. Thus \(F_z\succeq\operatorname{diag}_v(\alpha_v I_3)/4\). The individual-site inverse block bound \((F_z^{-1})_{vv}\preceq\alpha_v^{-1}I_3\) uses the stronger nonsummed inequality. Apply the variational formula to maximize \(2a\cdot\xi_v-\langle\xi,F_z\xi\rangle\) over \(\xi\) and bound the energy below by \(\alpha_v|\xi_v|^2\).

## 2. Direct Gaussian bound for a single holonomy witness

Fix \(t>0\), the entire original hidden path, an oriented four-edge loop \(C\), and a unit imaginary direction \(a\). Write \(U_C\) for its ordered unit holonomy, \(m_C=\min_{e\in C}|z_e|\), and \(b_C=m_C\operatorname{Im}U_C\). Each positively oriented edge variable is the original \(z_e=tS_e+B_{t,e}\) in \(\mathbb R^4\), and these variables are independent under this conditioning. A reversed traversal uses quaternionic conjugation. Put \(E_a=\{q\in\operatorname{Im}\mathbb H:q\cdot a=0\}\), a two-dimensional subspace of \(\mathbb R^4\).

For a fixed candidate edge \(e\), freeze the other three observations and let \(L_e\) be left and right multiplication by their ordered unit-quaternion products, composed with conjugation when traversal reverses \(e\). Thus \(L_e\) is orthogonal and independent of the free edge variable under this conditioning. On the region where \(e\) is the chosen minimum-radius edge, with deterministic ties, \(m_C=|z_e|\) and hence
\[
m_C U_C=L_e z_e,\qquad
\|\operatorname{Proj}_{a^\perp} b_C\|^2
 =\|P_e z_e\|^2,\qquad P_e=L_e^*\operatorname{Proj}_{E_a}L_e .
\]
Here \(\operatorname{Proj}_{a^\perp}\) in the left expression acts within the imaginary subspace. Edge observations of radius zero have conditional probability zero. Once the identity is applied on the candidate region, drop the minimum-radius requirement on the positive probability upper bound. Express \(P_e z_e/\sqrt t\) in an orthonormal frame of its range. Under the conditioning on the other edges it is a two-dimensional Gaussian with covariance \(I_2\) and some mean. Its density is bounded by \(1/(2\pi)\), and a disk of squared radius \(\delta\) has area \(\pi\delta\). The candidate event therefore has conditional probability at most \(\delta/2\). Summing the four candidate bounds proves
\[
\Pr\{\|\operatorname{Proj}_{a^\perp}b_C\|^2\le t\delta\mid\mathrm{path}\}
\le \min(1,2\delta).
\tag{1}
\]
The argument uses neither a bound on the conditional Gaussian mean nor an angular-density estimate.

## 3. Three witnesses and the original source-square law

Let \(b_1,b_2,b_3\) be the three rooted witnesses of COL-27. Pick the largest-norm candidate \(b_i\). For each \(j\ne i\), the two-witness matrix satisfies
\[
\lambda_{\min}\!\left(\sum_{k\in\{i,j\}} (|b_k|^2 I-b_kb_k^*)\right)
\ge \frac{|b_i\mathbin{\times} b_j|^2}{|b_i|^2+|b_j|^2}
\ge \tfrac12\|\operatorname{Proj}_{b_i^\perp}b_j\|^2.
\]
The first lower bound follows from the determinant and trace of the two-dimensional block spanned by the two witnesses. Each pair matrix is bounded above by the three-witness matrix. On \(\{\alpha_v\le t\delta\}\), the two non-anchor transverse squares are consequently at most \(2t\delta\). For each fixed anchor choice, condition on its observed edges and the hidden path, then discard the restriction that it is largest. The other loops are edge-disjoint, so their events are independent under this conditioning and (1) bounds each probability by \(4\delta\). A zero anchor is a conditional null event. Conditional on all loop radii and three directions, the remaining direction has an absolutely continuous sphere law, and real loop holonomy requires it to lie at two prescribed points. Union over the three possible anchors gives
\[
\Pr\{\alpha_v/t\le\delta\mid\mathrm{path}\}\le\min(1,48\delta^2).
\tag{2}
\]

Set \(B=4\sqrt3\). To integrate the tail of \(Y=t/\alpha_v\), split \(p\int_0^\infty y^{p-1}\Pr(Y>y\mid\mathrm{path})\,dy\) at \(y=B\). This gives
\[
\mathbb E[(t/\alpha_v)^p\mid\mathrm{path}]
 \le \frac{2}{2-p}(4\sqrt3)^p,\qquad 0<p<2.
\tag{3}
\]
The source-square law first reweights the original path by \(|w(X)|^2\) for normalized \(w\), then generates independent Gaussian observation noise as before conditional on the path. Thus (2) and (3) apply to the original source-square law, including highly concentrated sources. In particular,
\[
\begin{aligned}
\mathbb E^w[t\|(F_z^{-1})_{vv}\|_{\mathrm{op}}]&\le 8\sqrt3,\\
\mathbb E^w\!\left[\frac{\operatorname{tr}\mathbf 1_{(0,t\delta]}(F_z)}{3|\Lambda|}\right]&\le\min(1,8\sqrt3\,\delta,768\delta^2),\\
\mathbb Q^w\{\lambda_{\min}(F_z)\le t\delta\}&\le\min(1,768|\Lambda|\delta^2).
\end{aligned}
\]
The linear rank bound uses \(\mathbf1_{(0,t\delta]}(F_z)\preceq t\delta F_z^{-1}\). For the quadratic rank bound, apply the eigenvalue min–max principle to \(F_z\succeq\operatorname{diag}_v(\alpha_v I_3)/4\). Its sharp cap has dimension at most three times the number of sites with \(\alpha_v\le4t\delta\). Apply (2) to each such site and use the union bound for the minimum-eigenvalue statement. The regularized cap \(V_{\rm full}-V_\delta\) has expected trace density at most \(\min(1,8\sqrt3\,\delta)\) by \(t\delta(F_z+t\delta I)^{-1}\preceq t\delta F_z^{-1}\). The rank estimate leaves open how much of the mixed tensor is carried by the capped subspace.

There is also an exponential tail around the quadratic hard-rank bound. Color the roots by their triple of coordinate parities, using that the side lengths are even. Any two distinct roots whose loop sets meet have displacement in \(\{-1,0,1\}^3\) modulo the respective side lengths. This follows from the four roots per edge listed in §5, whose coordinate ranges each have length at most one after translation. Thus the loop sets of a single color are pairwise edge-disjoint. Conditional on the full hidden path the bad-site indicators in each color are independent Bernoulli variables with probabilities bounded by \(p_\delta=768\delta^2\). For \(0<p_\delta<1\), apply Hölder with exponent eight across the eight colors and the conditional Bernoulli generating function within each color. The total bad-site count \(N_\delta\) satisfies
\[
\mathbb E[e^{sN_\delta}\mid\mathrm{path}]
\le (1-p_\delta+p_\delta e^{8s})^{|\Lambda|/8},\qquad s\ge0.
\]
For \(p_\delta<x\le1\), Chernoff optimization bounds the probability that hard-rank density is at least \(x\) by \(\exp[-|\Lambda|\operatorname{KL}(x\Vert p_\delta)/8]\), where \(\operatorname{KL}\) is the binary relative entropy. The probability bound is uniform in the path and so holds under the same source-square law. Shared edges between colors need no independence.

## 4. Weighted Hardy audit

On each of the \(3\cdot4^2=48\) choices of anchor and minimum edges on the other two loops, the pair-minimum bounds give \(\alpha_v\ge |u|^2/4\), where \(u\in\mathbb R^4\) collects two projected coordinates from each minimum edge. Adding the pair bounds counts the anchor matrix twice, which accounts for the factor \(1/4\). Freeze the entire path, all other observed edges, and two complementary coordinates of each candidate private edge. The private-coordinate frames use only observations already frozen. Both private observations have covariance \(tI_4\) before restriction to the chosen region. Thus \(u\) is a shifted \(N(\mu,tI_4)\) after conditioning also on the complementary coordinates. Dropping the region on the positive right-hand side permits the shifted Gaussian Hardy argument in this unrestricted law.

For a scalar or vector \(f\), apply Euclidean Hardy to \(f\sqrt p\) for the Gaussian density \(p\) in dimension four:
\[
\int \frac{|f|^2}{|u|^2}p\le \int |\nabla(f\sqrt p)|^2
=\int\left(|\nabla f|^2+\frac2t|f|^2-\frac{|u-\mu|^2}{4t^2}|f|^2\right)p.
\]
The Euclidean constant follows by integrating \(\operatorname{div}(u/|u|^2)=2/|u|^2\) and using Cauchy–Schwarz. The second identity follows by integration by parts on the cross term. A cutoff proof and weighted Sobolev closure cover posterior derivatives. These have at most exponential growth in \(z\) at fixed finite volume by bounded signal and \(w\in L^2\). Every loop-set edge is a private edge in exactly eight regions. The derivative along its rank-two projected coordinates costs at most the full four-coordinate derivative. Thus (WH) has derivative coefficient \(4\cdot8=32\) and lower-order coefficient \(4\cdot48\cdot2=384\). After the Ward trace estimate each ordered block in (FV) is counted at most twice, giving \(6\cdot32\cdot2=384\) for the Hessian blocks and \(6\cdot384\cdot2=4608\) for \(R/t\). Those weighted form coefficients stay as in COL-27. Applying (3) directly to posterior gradient energy would ignore their common observation dependence.

## 5. A paid component of the actual sparse tensor production

Use the fixed augmentation \(H\) from PRE-02, including the original terminal observation. Conditional on \(H\), the central links are independent tilted \(S^3\) variables, and the earlier observation adds no information about the hidden path. For \(0<t\le\beta\), let \(\ell=\mathbb E\operatorname{Var}(w\mid H)\le d\), \(u=\mathbb E[w\mid H]\), \(m=\mathbb E[S\mid H]\), \(A_H=\operatorname{Cov}(S\mid H)\), and \(c_H=\operatorname{Cov}(w,S\mid H)\). Set \(d_m=m-\mathbb E_t m\) and \(\delta_u=u-\mathbb E_tu\), with \(\mathbb E_t\) denoting conditional expectation given \(Z_t\). PRE-02 gives the exact tensor identity
\[
T=\mathbb E_t T_H+\mathbb E_t[\delta_u(A_H+d_md_m^{\mathsf T})]
  +\mathbb E_t[c_Hd_m^{\mathsf T}]+\mathbb E_t[d_mc_H^{\mathsf T}].
\]
The ordinary transpose in the tensor identity also covers complex \(w\). Hilbert–Schmidt norms use complex conjugates. The conditional product estimate gives \(\mathbb E\|T_H\|_{\rm HS}^2\le\ell\). For every frozen coefficient vector, conditional Cauchy–Schwarz and the block-diagonal tilted-link covariance upper \(I_4/4\) give the full Gram bound \(c_Hc_H^*\preceq\operatorname{Var}(w\mid H)I/4\), hence \(\mathbb E\|c_H\|^2\le\ell/4\). The \(Y\) links do not contribute to \(c_H\) because \(w=w(X)\) and \(X,Y\) are conditionally independent.

Write \(\mathsf M_N\) for the mask retaining exactly the ordered edge blocks in (FV). Each mask row and column has exactly \(21\) retained blocks. For an edge \(f=(0,i)\) oriented in positive coordinate direction \(i\), the roots of loop sets containing \(f\) are as follows, with \(e_i\) denoting unit lattice vectors.

| Direction \(i\) | Roots \(v\) such that \(f\in L_v\) |
| --- | --- |
| 1 | \(-e_2,0,e_1-e_3,e_1\) |
| 2 | \(-e_1,0,e_2,e_2+e_3\) |
| 3 | \(0,e_3,e_2+e_3,e_1\) |

In each case the four roots induce three lattice edges. The union of their incident edge sets has \(4\cdot6-3=21\) edges, giving the column count. For each positive \(e=(0,i)\), the intersection \(L_0\cap L_{e_i}\), listed by positively oriented base and direction, is

| Direction \(i\) | \(L_0\cap L_{e_i}\) |
| --- | --- |
| 1 | \((0,1),(0,3),(e_1,2)\) |
| 2 | \((-e_3,3),(0,2),(e_2,1)\) |
| 3 | \((-e_1+e_3,1),(-e_2,2),(0,3)\) |

This gives the row count \(2\cdot12-3=21\). The coordinate ranges in these comparisons introduce no additional coincidences or adjacencies on periodic sides of length at least four. The weaker upper bound \(24\) on both degrees also follows directly from the loop lengths and four-fold overlap.

Conditional Cauchy–Schwarz and \(|m_f|\le2\) give
\[
\|\mathbb E_t[(c_H)_e(d_m)_f^{\mathsf T}]\|_{\rm HS}^2
\le \mathbb E_t\|(c_H)_e\|^2\,\mathbb E_t\|(d_m)_f\|^2
\le 4\mathbb E_t\|(c_H)_e\|^2.
\]
Summing over rows and then integrating gives \(\mathbb E\|\mathsf M_N\mathbb E_t[c_Hd_m^{\mathsf T}]\|_{\rm HS}^2\le21\ell\). The column count proves the same bound for the transposed cross term. With
\[
B_N(t)=\mathbb E\big\|\mathsf M_N\mathbb E_t[\delta_u(A_H+d_md_m^{\mathsf T})]\big\|_{\rm HS}^2,
\]
Jensen and Minkowski yield
\[
\mathbb E\sum_{(e,f)\in N}\|T_{ef}\|_{\rm HS}^2
\le\left[(1+2\sqrt{21})\sqrt{\ell}+\sqrt{B_N(t)}\right]^2.
\tag{4}
\]
The bound holds also when \(\ell=0\). Inserting (4) into (FV) charges the frozen tensor and both local–collective terms in the vertical Hardy budget to \(\ell\), without a volume factor or a bound on the dense latent covariance operator. The sparse collective quadratic term \(B_N\) and the full-horizontal production remain open. The sparse estimate applies to the fixed mask, while the full-horizontal projection can be dense. Since \(\ell\le d=V_w(\beta)\le V_w(t)\), the paid terms are bounded relative to the original \(V_w(t)\). On a positive swap denominator \(V_+(t)\) the corresponding bound is \(\ell/V_+(t)\le2\), by \(V_+(t)\ge d/2\).

## 6. Finite deterministic checks

Run **python3 check_exact.py** to regenerate **CHECKS.json**. The exercises use exact rational arithmetic or finite graph counting. They verify the oriented minimum-edge projection identity with mixed quaternion frames, the loop and mask multiplicities and eight parity classes on three tori, and the Gaussian square-root differentiation identity on noncentral polynomial examples. A finite scalar mixture with product conditional slices checks the expanded tensor identity and both sparse cross-term inequalities. The constants and the probabilistic and source-relative conclusions above are analytic. The checks use no Wilson samples.

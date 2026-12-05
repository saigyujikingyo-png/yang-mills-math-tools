# A finite cell-label reduction with a Wilson physical-loss price

The ordinary \(SU(2)\) Wilson path can be compressed to the exact cell labels of a finite time slab. The part of a physical source omitted by this observation has squared norm bounded by a common constant times its original one-step physical loss. The same labels reduce the full signed tensor response to a finite conditional matrix with an additional physical-loss price. Neither statement requires a Wilson spectral gap, and neither controls the remaining interactions between different cell labels.

## 1. Exact Wilson conditionals inside cells

Work on the stationary raw temporal-representative Wilson path of a finite spatial torus with nondegenerate plaquette incidence. Denote its normalized positive transfer on the invariant source space by \(P\); where the physical Hamiltonian representation is used, write \(P=e^{-aH_{\rm phys}}\). The source estimates below use only the positive contraction, including at \(\beta=0\). Write \(d=\langle w,(I-P)w\rangle\), \(N\) for the number of spatial links, \(X=X_0\), \(Y=X_1\), \(S=X+Y\), and \(Z_t=tS+B_t\), \(0\le t\le\beta\). Use the ordinary probability Haar reference. Partition \(S^3\) into finitely many positive-Haar-mass cells of chord diameter at most \(\eta\), using the same partition for all links. For example uniform bins of the Hopf variables \(u,\theta,\varphi\) have rational Haar masses. The chord diameter is at most \(2\sqrt{\Delta u}+\Delta\theta+\Delta\varphi\), so \(O(\eta^{-4})\) bins suffice. The cell boundaries can be assigned consistently without changing any conditional probability.

Let \(I=[-R,R+1]\), let \(C_I\) be the complete vector of raw cell labels on that slab, and let \(E\) be the actual raw exterior. Given \(C_I,E\), the finite Gibbs law uses the original Wilson interactions and the product of Haar restricted to the specified cells. Given \(C_I,E,Z_t=z\), it additionally has the original common linear field on the central slices and the central electric coefficient \(\beta-t\). This follows by multiplying the same Wilson law by the true Gaussian likelihood. Nearest exterior slices suffice for the raw conditional specification. All conditional measures below refer to this same stationary path and clock.

Let \(n_{ij}\) count terms that contain both distinct raw links \(i,j\); its row and column sums are at most \(g=14\). The mixed difference of one plaquette half trace under changes \(q_i\to q'_i\), \(q_j\to q'_j\) is bounded by \(|q_i-q'_i||q_j-q'_j|\): expand the ordered product, retaining the two differences, and use that multiplication by every other unit quaternion and conjugation are isometries. The dot-product term has the same bound. Consequently changing \(q_j\) within its cell changes the exponent as a function of the variable at \(i\) by a function of oscillation at most \(\beta n_{ij}\eta^2\). This applies with all other variables fixed, including during comparisons of constrained laws. Neither arbitrary external fields nor the current observation enter that oscillation. By interpolating the two exponents, the derivative of the probability of an event is its covariance with the exponent difference, bounded by one fourth of its oscillation. The conditional total-variation influence is at most
\[
 a_{ij}=\beta n_{ij}\eta^2/4,\qquad
 \alpha=14\beta\eta^2/4 .
 \tag{1}
\]
Assume \(\alpha\le1/2\). The conditional rate-one heat-bath sum then has centered gap at least \(1-\alpha\). For completeness, couple the same coordinate updates by maximal coupling. Summing mismatch probabilities contracts expected Hamming distance at rate at least \(1-\alpha\) by the column bound. This bounds the difference of transition means of bounded functions at rate \(1-\alpha\) with a finite prefactor. The covariance estimate, positive self-adjoint semigroup and density of bounded functions give the asserted \(L^2\) gap by the spectral theorem. Equivalently, on each fixed-label/fixed-exterior law,
\[
 \operatorname{Var} F\le (1-\alpha)^{-1}\sum_i\mathbb E\operatorname{Var}_i F .
 \tag{2}
\]

The raw interaction graph has a coloring with \(K=15\) colors. The preceding raw heat-bath support and Chebyshev argument applies to the cell-restricted laws: noninteracting coordinate projections still commute, color updates enlarge raw support by at most one interaction step, and (2) supplies the auxiliary gap. More explicitly, for one color sweep \(Q_{\rm hb}\) the squared norm loss dominates the final heat-bath energy divided by \(g^2\), by summing the later noncommuting update errors over at most \(g\) neighbors per site. Thus \(Q_{\rm hb}^*Q_{\rm hb}\) acts on centered functions with spectrum in \([0,r_0]\) for \(r_0=(1+(1-\alpha)/g^2)^{-1}\). When the supports are separated by more than \(2Km\), their matrix elements against every power up to \(m\) are unchanged by the sweep because the retained update operators fix the first observable. Chebyshev interpolation at \(1\) therefore bounds the absolute covariance by \(\sqrt{\operatorname{Var}F\operatorname{Var}G}/T_m(2/r_0-1)\). At \(m=g=14\), this denominator is at least \(2\) since \(2/r_0-1\ge1+1/g^2\) and \(T_m(1+h)\ge1+m^2h\). The latter follows by retaining the first two nonnegative terms of the binomial formula for \(\big[(x+\sqrt{x^2-1})^m+(x-\sqrt{x^2-1})^m\big]/2\) at \(x=1+h\). We can therefore take the fixed time separation
\[
 s_*=2Kg+1=421
 \tag{3}
\]
for maximal correlation at most \(1/2\), including between entire slices, in every fixed-label/fixed-exterior law. This is an auxiliary restricted law. Its gap has no implication for covariance between the cell labels until further information is supplied.

## 2. Remove the exterior with a relative central marginal bound

Fix the finite label vector and optionally fix \(Z_t=z\). For two exterior assignments \(e,e'\), interpolate linearly in their outer fields. The change of action is a sum over the two inner boundary slices \(-R,R+1\). Its oscillation in each boundary variable, within its fixed cell, is at most \(2\beta\eta\). Fix all variables on a central time block \(J\) twice, at configurations \(u,v\) in their specified cells, and consider the two conditional laws of the rest along this interpolation. The effect on a site at graph distance at least \(L\) from \(J\) in a common maximal-update coupling is at most \(\alpha^L/(1-\alpha)\). One direct derivation starts the two laws at stationarity for their respective boundaries. The mismatch vector satisfies the differential componentwise bound
\(p'\le -p+A p+b\), where \(A=(a_{ij})\) on free sites and \(b_i=\sum_{j\in J}a_{ij}\). The transient vanishes by the row bound, and the limiting comparison is the path sum \(\sum_{n\ge0}A^n b\). Terms of path length less than \(L\) vanish and the row bound controls the remainder. This uses only changes inside the same cells at the fixed block. Exterior values themselves can be arbitrary.

The derivative of the log unnormalized central marginal density at a fixed central assignment is the expectation of the exterior-action difference. Provided \(J\) is disjoint from the two inner boundary slices, the preceding bound at the boundary gives oscillation of that derivative over central assignments at most \(4\beta\eta N\alpha^L/(1-\alpha)\). Integration in the interpolation parameter bounds the oscillation of the unnormalized log ratio. The normalization gives a density ratio in \([e^{-\xi},e^\xi]\) with the same oscillation bound \(\xi\). For \(J=[-1,2]\) one may take \(L=R-1\), and for a subblock the same bound applies by marginalization. Thus choose \(R\ge s_*\) and
\[
 \xi=\frac{4\beta\eta N\alpha^{R-1}}{1-\alpha}\le\frac14 ,
 \tag{4}
\]
interpreting the expression as zero at \(\beta=0\). This needs only \(R=O(1+\log(1+\beta\eta N))\) with absolute constants. The density ratio also holds between a fixed-exterior central law and the law after integrating out the exterior, since that law is a mixture of the same central conditional densities. The statement holds uniformly in the actual observation. It is a relative inequality on central marginal laws, so it can be applied to arbitrary \(L^2\) sources without converting a small total-variation error into a source-weighted error.

## 3. Physical price and finite observation

Apply the separated covariance bound of §1 to \(w(X_j),w(X_{j+s_*})\) conditional on \(C_I,E\), for \(j=0,1\). Since \(2\sqrt{uv}\le u+v\), the conditional squared difference has expectation at least \(\tfrac12(\operatorname{Var}(w(X_j)\mid C_I,E)+\operatorname{Var}(w(X_{j+s_*})\mid C_I,E))\). The differing conditional means only increase it. Average over the same stationary path. Positivity of the ordinary transfer gives
\[
 \mathbb E|w(X_j)-w(X_{j+s_*})|^2
 =2\langle w,(I-P^{s_*})w\rangle\le 2s_*d .
\]
Consequently \(\mathbb E\operatorname{Var}(w(X_j)\mid C_I,E)\le4s_*d\). The argument does not assume exchange symmetry or stationarity inside a particular label cylinder.

To remove \(E\), for any density ratio \(r\in[e^{-\xi},e^\xi]\) of the fixed-exterior central law to the mixed law, Cauchy–Schwarz gives
\[
 |\mathbb E[w(X_j)\mid C_I,E]-\mathbb E[w(X_j)\mid C_I]|^2
 \le (e^\xi-1)^2\operatorname{Var}(w(X_j)\mid C_I).
\]
Total variance and \(e^\xi\le4/3\) imply the common loss estimate
\[
 \boxed{\mathbb E\operatorname{Var}(w(X_j)\mid C_I)\le C_*d,\qquad
 C_*=\tfrac92 s_*,\qquad j=0,1.}
 \tag{5}
\]
For \(W=(w(X)+w(Y))/2\), convexity gives the same estimate. Adding \(Z_t\) to the conditioning can only decrease the integrated residual, even though it changes individual posteriors.

In particular \(Qw=\mathbb E[w(X)\mid C_I]\) is a finite observation of the stationary path with \(I-Q^*Q\preceq C_*(I-P)\) on the centered physical slice space. Its Hilbert adjoint is \(Q^*f=\Pi_{\rm phys,0}\mathbb E[f(C_I)\mid X]\), where \(\Pi_{\rm phys,0}\) projects off the vacuum and onto gauge-invariant functions in the stationary slice space. The raw cell labels need not respect this symmetry. In particular, \(Q\) is a map into the finite label space and not a projection onto functions of a single slice. A transfer matrix formed from this observation at two times uses independent conditional label-window draws given the two endpoint slices, which need not coincide with two label windows on one raw trajectory.

For an example involving the actual nonlinear Wilson plaquettes, take \(\beta=8\), spatial period \(4\), \(N=192\), and Hopf cells of diameter \(\eta=1/16\). Then \(\alpha=7/64\), \(N\eta^2=3/4\), and \(R=421\) satisfies (4); the proof gives \(C_*=3789/2\) on this actual Wilson law. It also applies with every allowed exterior and every observation \(z\) in the posterior estimates below. This is an analytical finite-source error certificate at that parameter, with no measurement of the collective response matrix. The bounds concern the omitted source contribution rather than the cardinality of the label table, which can be prohibitive.

## 4. Keep all signed response cross terms

At fixed \(z\) let \(m=\mathbb E[S\mid C_I,z]\), \(\mu=\mathbb E[S\mid z]\), \(u=\mathbb E[W\mid C_I,z]\), \(v=\operatorname{Var}(W\mid C_I,z)\), and \(c_{\rm in}=\operatorname{Cov}(W,S\mid C_I,z)\). The conditional response to a feature \(\phi\) has the exact split
\[
 \operatorname{Cov}(W,\phi\mid z)=
 \operatorname{Cov}\big(u,\mathbb E[\phi\mid C_I,z]\mid z\big)
 +\mathbb E[\operatorname{Cov}(W,\phi\mid C_I,z)\mid z].
 \tag{6}
\]
One can use the first term as the finite joint feature measurement. The integrated variance of \(u\) given \(Z_t\) is bounded by \(V_+(t)\), and \(\mathbb E v\le C_*d\).

### Dense horizontal tensor and actual orbit drift

The central marginal law given labels and \(z\) has density ratio at most \(e^\xi\) relative to any fixed-raw-exterior law of the central block. Var is the minimum centered square integral, so (2) and this comparison imply
\[
 \operatorname{Cov}(S\mid C_I,z)\preceq C_1\eta^2 I,\qquad
 C_1=e^\xi/(1-\alpha).
 \tag{7}
\]
Indeed an individual resampling changes its contribution to a linear test by at most \(\eta|a_e|\), and there are two central copies per link. For the quadratic test \(q_D=(S-m)^*D(S-m)\) with symmetric \(D\), the resampling difference at a link is bounded by \(\eta\big(|(D(S-m))_e|+|(D(S'-m))_e|\big)\). Sum the squared-difference bound over both central copies. To use \(m\) for the label-only mean rather than the reference mean, compare the integral of \(\|D(S-m)\|^2\) back to the label-only law using \(e^\xi\) once more. This and (7) give
\[
 \operatorname{Var}(q_D\mid C_I,z)\le C_2\eta^4\|D\|_{\rm HS}^2,\qquad
 C_2=4e^{3\xi}/(1-\alpha)^2 .
 \tag{8}
\]
The estimate is for arbitrary dense tests. Complex source components can be treated through the real and imaginary parts.

For the feature \((S-\mu)(S-\mu)^*H_F\) the within-label term of (6) comprises the centered tensor from (8), as well as the cross
\(\mathbb E[(m-\mu)c_{\rm in}^*+c_{\rm in}(m-\mu)^*\mid z]\) for real sources before multiplying by \(H_F\). For complex sources take the complex-linear extension of this real identity. By duality against an arbitrary Hilbert–Schmidt matrix, this cross has squared norm bounded by
\[
 4\|\operatorname{Cov}(m\mid z)\|\,\mathbb E[\|c_{\rm in}\|^2\mid z]
 \le 16N C_1\eta^2\,\mathbb E[v\mid z] .
\]
Here \(\|\operatorname{Cov}(m\mid z)\|\le4N\), and the last inequality uses (7). Choosing \(N\eta^2\le1\) gives a common price with just polynomial per-link mesh resolution. A better bound on this **actual** coarse-mean covariance directly permits a coarser mesh. Combining the two terms by the squared triangle inequality gives a full horizontal tensor error at most \((2C_2\eta^4+32N C_1\eta^2)C_*d\). The orbit feature \(\sqrt2\,\bar A^{1/2}(S-\mu)\), with the original shape covariance held fixed, similarly has a within-label response squared at most \(8N C_1\eta^2 C_*d\), using the general bound \(\|\bar A\|\le4N\). This does not require restricting the shape to avoid nearly singular holonomies.

### Terminal sparse collective feature

Use the original PRE-01 terminal augmentation with both magnetic slices split by COL-22. For each retained ordered block \((e,f)\) of \(\Pi_N Q_H\), the uncentered block feature is a bounded function of the raw links of \(J=[-1,2]\), independent local Gaussian marks, and the fixed \(z,\mu(z)\). In detail \(m_{H,e},A_{H,ee}\) use the outer links with spatial label \(e\), the scalar-time continuation mark in \(Z_{\beta,e}=z_e+(\beta-t)S_e+\sqrt{\beta-t}\,G'_e\), and the \(Q,R\) marks of the four incident spatial plaquettes in each central slice. Given the raw path the basic Gaussian seeds for distinct links and plaquettes can be chosen independent. The formulas are symmetric under reversal of the two central slices, their exterior neighbors and their magnetic marks. Thus the standard swap-equivariant augmentation can be implemented with the same values of these signal moments; there is no shared orientation noise in these features. This locality statement uses the explicit magnetic auxiliary kernel, rather than an arbitrary enlargement of \(H\).

The block norm is bounded by \(b=20\) using \(\|A_{H,ef}\|_{\rm HS}\le4\), \(|m_{H,e}-\mu_e|\le4\). The inherited mask has row and column degree at most \(21\). Each block uses at most \(k_r=56\) raw links because at most \(13\) central raw links in each of two slices and two outer links can affect a given edge's moments. Each raw link affects at most \(L_r=546=13\cdot42\) retained blocks. Group all seeds of a single plaquette in a single independent mark. Each output block then uses at most \(k_m=18\) marks and each mark affects at most \(L_m=168=4\cdot42\) output blocks. Boundary or duplicate incidences only reduce these upper counts.

For dual block coefficients \(a_j\), changing any input \(i\) changes the scalar test by at most \(2b\sum_{j:i\ {\rm used\ by}\ j}\|a_j\|\). Summing the individual conditional variances gives at most \(2b^2 L k\sum_j\|a_j\|^2\) for input type with load \(L\) and support size \(k\). Conditional on the raw path the marks are product, so the product variance inequality gives this bound for the mark variance. The conditional mark mean is still a bounded local function with the same raw supports. Use (2) for its variance in a fixed exterior law and multiply by \(e^\xi\) to transfer to the mixed central raw law given labels and \(z\). Total variance gives
\[
 \left\|\operatorname{Cov}(\operatorname{vec}(\Pi_NQ_H)\mid C_I,z)\right\|
 \le C_H=2b^2\left(L_m k_m+\frac{e^\xi}{1-\alpha}L_r k_r\right).
 \tag{9}
\]
It follows that the within-label response of this entire sparse feature in (6) has integrated squared norm at most \(C_H C_*d\). The collective label response and its interaction with the horizontal tensor are retained.

### Signed conclusion conditional on the label margin

Denote the original joint positive and drift responses by \(F,D\), with the positive sparse feature scaled by \(\sqrt{384(1+\delta_N)}\) as in the baseline. Let \(\widehat F,\widehat D\) be their label terms in (6). The preceding exact split gives \(F=\widehat F+E_F\), \(D=\widehat D+E_D\), and
\[
 \begin{aligned}
 \|E_F\|^2&\le C_F d,\quad
 C_F=C_*\big(2 C_2\eta^4+32N C_1\eta^2+384(1+\delta_N)C_H\big),\\
 \|E_D\|^2&\le C_D d,\quad
 C_D=8C_* N C_1\eta^2 .
 \end{aligned}
\]
All norms here include observation averaging. Under (1), (4) and \(N\eta^2\le1\) the constants are bounded independently of volume, coupling and precision for fixed \(\delta_N\). The cross terms may be evaluated in the common joint law. A conservative sufficient certificate, for fixed \(0<\epsilon<1\), is
\[
 (1+\epsilon)\|\widehat F\|^2-(1-\epsilon)\|\widehat D\|^2\le A^2 V_+(t).
\]
It implies the original signed inequality with the extra source-relative price \([(1+\epsilon^{-1})C_F+(\epsilon^{-1}-1)C_D]d\) by applying Young's inequality to both signed cross terms. If a finite retained certificate separately bounds \(\|\widehat F\|\) and \(\|\widehat D\|\) by common multiples of \(\sqrt{V_+}\), the exact signed expansion also allows a price proportional to \(\sqrt{dV_+}+d\) with the original signed weights. Both types of error fit the earlier physical-loss integral comparison. At each fixed observation \(z\) the conditional feature moments for \(\widehat F,\widehat D\) are defined on a finite vector of cell labels and the actual conditional source \(u(C_I,z)\). The previous finite Schur test can be applied there to the scaled retained features or used in a joint integrated Gram. The full \(V_+\) is a valid upper budget by projection. This structural reduction does not prove the retained margin nor give a feasible uniform bound on the table cardinality.

### Radius bounds after conditioning on labels

The preceding uniform estimate for \(\Pr(|S_e|\le\rho\mid Z_t,\mathrm{ext}_e)\) is an estimate before the two active link cells are specified. It cannot be multiplied into (7)–(9) uniformly over label vectors. For any unit \(q\), choose the cells containing \(q\) and \(-q\) for \(X_e,Y_e\); every pair in those cells has \(|S_e|\le2\eta\). Such labels have positive probability at every finite box with positive-Haar-mass cells, also under the actual posterior, by strict positivity of the raw Wilson densities and the observation likelihood. The small-radius event is then certain. This observation applies to simultaneously constrained star links as well. A rare-radius saving requires an average with the appropriate actual source weight on the finite labels. The within-label estimates above require no such saving, and the collective feature on each retained label remains in the signed test.

## 5. Verification scope

Run **python3 -I -B check.py** to reproduce **CHECKS.json**. The exact controls cover the true quaternion plaquette mixed differences, cell geometry and slab constants, a finite comparison/hyperbolic certificate, relative variance arithmetic, and signed covariance and cross terms. The analytic high-resolution example uses the actual ordinary Wilson specification and no simulation. No weak-coupling label margin, statistical Wilson estimate, or continuum physical match is claimed.

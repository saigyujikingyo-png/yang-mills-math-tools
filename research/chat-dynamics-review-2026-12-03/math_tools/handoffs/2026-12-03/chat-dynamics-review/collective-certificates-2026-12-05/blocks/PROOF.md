# A weighted finite-volume criterion for physical-scale Wilson innovation

Let \(a>0\) be the physical time step, \(P=e^{-aH_{\rm phys}}\) the normalized ordinary Wilson transfer and \(D_1=I-P,\ D_2=I-P^2\). A weighted conditional heat-bath spectrum on one finite scale of the raw spacetime DLR law gives a strict, explicit criterion for a physical transfer gap. It also gives a two-projection innovation at physical time depth when the certified margin is of order \(a^2\). The proof covers the full gauge-invariant slice space, verifies the criterion in a Wilson strong-coupling region and checks its scale in massive and massless Gaussian controls. The weak-coupling Wilson certificate remains open. The cyclic-time variant uses full cubes and retains the transfer estimate and a same-law slab innovation.

## 1. Raw finite windows and explicit margin

Use ordinary Wilson \(SU(2)\) in its temporal representative on the spatial three-torus of period \(L\). A variable \(i=(u,\nu)\) is a raw link based at spacetime point \(u=(t,x)\), with spatial direction \(\nu\). Declare \(i\sim j\) when a spatial plaquette or a temporal link-pair term contains both. The graph degree is at most \(g=14\) and \(\|u_i-u_j\|_\infty\le1\) for neighbors using periodic lifts. Each raw space-time single-link action has at most four spatial plaquettes and two electric neighbors. The action terms are \(\beta\operatorname{Re}U_p\) and \(\beta x_e(t)\cdot x_e(t+1)\). Fixing the raw exterior gives positive conditional densities relative to product Haar. This includes conditionals inside fixed-boundary finite-time intervals.

For an integer \(b\ge3\), define the tent
\[
w_b(u)=\frac{2}{b+1}\min_{1\le j\le4}\{u_j,b+1-u_j\}
\quad (u\in\{1,\ldots,b\}^4),\qquad
w_b(u)=0\text{ otherwise}.
\]
Put \(c_0=\sum_u w_b(u)^2,\ c_\Sigma=\sum_u w_b(u)\) and
\[
d_\delta=\tfrac12\sum_u(w_b(u)-w_b(u+\delta))^2,\qquad
B_b=\frac{\max_i\sum_{j\sim i} d_{u_j-u_i}}{c_0}
\ \le\ \frac{g}{c_0}\max_{\|\delta\|_\infty\le1}d_\delta .
\]
Either the exact \(B_b\) or its upper bound can be used in the criterion. Assume \(L\ge b+2\). Translate over all lattice points, clipping in time to the active interval. In a Dirichlet spatial box the same proof clips in the other axes as well.

For each nonempty clipped window \(W\) with translate origin \(z\), certify a lower bound \(\lambda_b\) on the weighted variance gap, uniformly in its shape and its touching raw exterior. Here \(\Pi_i\) is conditional expectation given all variables except \(i\) under that conditional law:
\[
\sum_{i\in W}w_b(u_i-z)\|(I-\Pi_i)F\|_2^2
 \ \ge\ \lambda_b\operatorname{Var}(F). \tag{1}
\]
The strict test is
\[
\boxed{\qquad \gamma=\frac{c_\Sigma}{c_0}\lambda_b-B_b>0.\qquad} \tag{2}
\]
For \(b+1\) divisible by four, the central half of the cube has \(w_b\ge1/2\), so \(c_0\ge(b+1)^4/64\). The difference with any \(\|\delta\|_\infty\le1\) is supported in a cube of side \(b+1\) and has pointwise magnitude at most \(2/(b+1)\). Thus \(B_b\le128g/(b+1)^2\). Exact shift sums give a smaller penalty. In the full Wilson torus each link has two neighbors at the same base point, ten at axial shifts and two at shifts with two unit components. For each transverse spatial direction the two incident plaquettes give one same-base, four axial and one two-component neighbor. The two temporal neighbors are axial. Writing \(d_j\) for any shift with \(j\) unit components, \(B_b=(10d_1+2d_2)/c_0\) is valid; clipped boxes can only remove neighbor terms. For exact evaluation put \(n_\ell=b+2-2\ell\) for \(1\le\ell\le\lfloor(b+1)/2\rfloor\). Then
\[
c_\Sigma=\frac{2}{b+1}\sum_\ell n_\ell^4,\qquad
c_0=\frac{4}{(b+1)^2}\sum_\ell(2\ell-1)n_\ell^4,\qquad
d_j=\frac{4}{(b+1)^2}\sum_\ell\bigl(n_\ell^4-n_\ell^{4-j}(n_\ell-1)^j\bigr).
\]
Indeed the tent is the sum of the scaled indicators of nested cubes. A unit shift leaves every intersection of cubes at distinct levels the same size; only identical-level overlaps change.

**Weighted window inequality.** In the global \(L^2\) of a finite active set with fixed raw exterior let \(h_i=I-\Pi_i,\ H_{\rm hb}=\sum_i h_i\), and \(B_z=\sum_i w_b(u_i-z)h_i\). When \(i,j\) share no interaction, their two-site conditional factors and the projections commute. Disintegrate over the complement of a window in (1). It follows that \(B_z^2\ge\lambda_b B_z\), with kernel the functions of its complement. The common kernels of coordinate updates are exactly the functions of the variables never updated. To see this, the finite measure is equivalent to the product reference law, where the coordinate measurability conditions can be intersected by commuting reference-measure conditional expectations. One can use bounded truncations for this measurability argument.

The coefficient of the diagonal \(h_i\) in \(\sum_z B_z^2\) is \(c_0\), and that of the anticommutator \(\{h_i,h_j\}\) is \(c_{ij}=\sum_z w_b(u_i-z)w_b(u_j-z)\). Clipping leaves these identities intact since only the active sites enter. For spatial neighbors the periodic coefficients are the same shift sums since \(L\ge b+2\). For all pairs \(0\le c_{ij}\le c_0\). For a neighbor pair \(c_0-c_{ij}=d_{u_j-u_i}\) and \(\{h_i,h_j\}\ge-(h_i+h_j)\) follows from \((h_i+h_j)^2\ge0\). For other pairs \(\{h_i,h_j\}=2h_i h_j\ge0\). Thus
\[
\lambda_b c_\Sigma H_{\rm hb}
 \le\sum_z B_z^2
 \le c_0 H_{\rm hb}^2+\sum_i h_i\sum_{j\sim i}d_{u_j-u_i}.
\]
Equation (2) therefore gives \(H_{\rm hb}^2\ge\gamma H_{\rm hb}\). Its kernel is the constants, so its gap is at least \(\gamma\) for every fixed-boundary active region in scope. All projections are on the original conditional measure.

**How to certify the finite input.** Partition \(SU(2)=S^3\) into cells of diameter at most \(\eta\) and explicitly known Haar masses. For example, equal bins in the uniform Hopf parameters \(u,\theta,\varphi\) of \((\sqrt u\,e^{i\theta},\sqrt{1-u}\,e^{i\varphi})\) have rational masses and diameter at most \(2\sqrt{\eta_u}+\eta_\theta+\eta_\varphi\). Replace both inside and touching exterior links by cell representatives when evaluating the local action. If there are \(N\) inside links, the uniform action error is at most \(\varepsilon=24|\beta|N\eta\). Each inside link touches at most six interactions, each term has at most four slots, and unit-quaternion products are Lipschitz by telescoping those slots.

For a fixed exterior label, the discrete Gibbs law has the exact cell masses as reference weights. Form its weighted single-site heat-bath matrix and certify its smallest nonzero eigenvalue from below by \(\lambda_{\rm labels}\). In the piecewise constant continuous law, let \(R_i\) average a link within its current cell. The \(R_i\) commute with each other and with all piecewise single-link projections \(\widetilde\Pi_j\), by the product within-cell Haar law given labels. The sector with every \(R_i=I\) is the label space. In any other sector some \(R_i=0\), hence \(\widetilde\Pi_i=0\) there by \(\widetilde\Pi_i=\widetilde\Pi_iR_i\). Its weighted gap is at least \(\min_{i\in W}w_b(u_i-z)\). Conditional and unconditional variances are squared distances to fixed measurability subspaces. Compare their unnormalized variational integrals under the true and approximating densities to get a loss of at most \(e^{-2\varepsilon}\) in the gap ratio, with the two normalizations canceling. In (1) one can therefore use the minimum over shapes and exterior labels of
\[
 e^{-2\varepsilon}\min\{\lambda_{\rm labels},\min_{i\in W}w_b(u_i-z)\}. \tag{3}
\]
This reduces a strict test at any fixed mesh to finite positive-definiteness checks on the nonconstant label space, with interval enclosures for the interaction weights. The test can be expensive. Its inequality directions and mesh error are explicit.

## 2. Refined detectability and covariance

Color the interaction graph with \(K=15\) colors, padding with empty colors as needed. Each color is an exact simultaneous conditional projection because its conditional is product. Let \(Q\) be a sweep of those projections and \(R=Q^*Q\). Resolve the color sweep into its commuting individual updates. For \(F_j=\Pi_j F_{j-1}\), set \(v_j=\|h_j F_{j-1}\|\). The exact norm loss is \(\sum_j v_j^2=\|F\|^2-\|QF\|^2\). Just after its own update \(h_i F_i=0\), and a later commuting update cannot increase the norm of \(h_i F_j\). A noncommuting update \(j\) increases it by at most \(v_j\), using \(\Pi_j=I-h_j\). Hence \(\|h_i QF\|\le\sum_{j>i:j\sim i} v_j\). Summing its square and applying the degree bound twice gives
\[
 \gamma\|QF\|^2\le \langle QF,H_{\rm hb}QF\rangle
 \le g^2(\|F\|^2-\|QF\|^2),\qquad F\perp1 .
\]
It follows that \(R\) has spectrum in \([0,r]\) on centered functions, with \(r=(1+\gamma/g^2)^{-1}\).

Each color layer enlarges the support of an observable by at most one interaction-graph step. Inactive updates of the color can be put first and removed, and the conditional laws of the active ones only need their raw neighbors. If two observables \(F,G\) are supported at distance at least \(s\) and \(2Kk<s\), applying this to the \(2Kk\) layers of \(R^k\) gives \(\langle F,R^kG\rangle=\langle F,G\rangle\). Every retained update is disjoint from the support of \(F\) and can be moved across the inner product to fix \(F\). This first holds for bounded observables and extends by truncation to the same support classes in \(L^2\). Whole time slices are allowed, with no support-size prefactor.

Set \(m_s=\lfloor(s-1)/(2K)\rfloor\) for \(s\ge1\), and \(\vartheta=\operatorname{arsinh}(\sqrt\gamma/g)\). The Chebyshev polynomial \(p_m(x)=T_m(2x/r-1)/T_m(2/r-1)\) satisfies \(p_m(1)=1\) and \(\sup_{[0,r]}|p_m|\le\operatorname{sech}(2m\vartheta)\). The preceding matrix-element identity therefore gives
\[
 |\operatorname{Cov}(F,G)|
 \le \epsilon_s\sqrt{\operatorname{Var}F\,\operatorname{Var}G},
 \qquad \epsilon_s=\operatorname{sech}(2m_s\vartheta). \tag{4}
\]
Distance and support here refer to raw spacetime links. The polynomial is an \(L^2\) estimate and does not represent a stochastic scan.

## 3. Physical transfer and two actual updated sources

At fixed spatial volume the raw transfer kernel is
\[
 K_\beta(x,y)=\exp\!\left[\frac\beta2(S(x)+S(y))+\beta\sum_e x_e\cdot y_e\right],
\]
where \(S\) sums the real spatial plaquettes. The kernel is continuous, strictly positive and positive semidefinite for \(\beta\ge0\) by the power series of the electric factors. Its positive Perron eigenfunction gives the stationary reversible path law and the ground-state transform \(P\) on slice \(L^2\). The Perron vector is gauge-invariant by uniqueness and simultaneous gauge invariance of the kernel. On gauge-invariant slice functions the temporal-link gauge projection acts as the identity. Thus this restriction is the ordinary physical transfer.

For fixed spatial volume, compactness, positivity and simplicity of the Perron eigenvalue give convergence of normalized powers toward its rank-one projector. Splitting off one kernel factor on each side of a large power makes kernel convergence uniform by Cauchy–Schwarz and the uniformly bounded norms of kernel sections. The Perron function has positive minimum on the compact slice. Finite conditional boxes with fixed end slices therefore converge on cylinders to the stationary law, whose raw DLR conditionals are those of §1. Apply this to (4) with bounded observables and then truncate for \(L^2\) observables. The limit is taken at each fixed spatial volume. The limiting covariance bound keeps the same constants for all such volumes.

For a centered source \(w\) take \(F=w(X_0)\) and \(G=w(X_s)\), whose temporal separation is a lower bound on interaction-graph distance. Then \(\langle w,P^s w\rangle\le\epsilon_s\|w\|^2\). Positivity and self-adjointness of \(P\) give, by taking \(s\)-th roots and sending \(s\) to infinity,
\[
 \|P|_{1^\perp}\|\le e^{-\vartheta/K},\qquad
 D_j|_{1^\perp}\ge (1-e^{-j\vartheta/K})I\quad (j=1,2). \tag{5}
\]
In particular the physical energy gap is at least \(\vartheta/(Ka)\). The statement covers the full gauge-invariant slice space. A matched continuum reconstruction and its spectral coverage require separate inputs.

For a time interval \(A\) write \(\Pi_A\) for conditional expectation given the raw stationary path outside \(A\), with all spatial links included at each indicated time. For \(s\ge2\), set \(\Lambda=[-s+1,s-1]\). For \(F=w(X_0)\) the Markov path law identifies \(\Pi_\Lambda F=\mathbb E[F\mid X_{-s},X_s]\), so (4) implies \(\|\Pi_\Lambda F\|\le\epsilon_s\|F\|\) when \(w\) is centered. For \(0\le h<s-1\), take \(A=[-s+1,h]\), \(B=[-h,s-1]\). At fixed raw exterior of \(\Lambda\), the complements of \(A\) and \(B\) inside \(\Lambda\) are separated by at least \(2h+2\) time steps. The covariance estimate (4) bounds the maximal correlation between the centered subspaces measurable on those complements. The norm of the product of their orthogonal projections equals their maximal correlation. This gives \(\|\Pi_B\Pi_A-\Pi_\Lambda\|\le\epsilon_{2h+2}\) by disintegration.

Set \(F_1=\Pi_A F\), \(F_2=\Pi_BF_1\). Orthogonality and the contraction just proved give the actual accumulated loss bounds
\[
\begin{aligned}
(1-\epsilon_{2h+2}^2)(1-\epsilon_s^2)\|w\|^2
 &\le \|F-F_1\|^2+\|F_1-F_2\|^2
 =\|F\|^2-\|F_2\|^2\\
 &\le \|F\|^2-\|\Pi_\Lambda F\|^2
 \le \langle w,(I-P^{2s})w\rangle\\
 &\le s\langle w,D_2w\rangle
 \le 2s\langle w,D_1w\rangle . \tag{6}
\end{aligned}
\]
For the second line, conditioning on only \(X_s\) gives the larger residual variance \(\|w\|^2-\|P^s w\|^2\), by reversibility. The last line is the scalar geometric sum for \(0\le P\le I\). In particular, both updated sources live on the same raw path. These two blocks span the spatial slice and have finite physical **temporal** depth. The finite criterion of §1 is local in four axes.

For explicit depth, take \(m\ge1\) with \(2m\vartheta\ge\operatorname{arcosh}(2)\), \(s=2Km+3\), \(h=\lfloor s/2\rfloor\). The loss is at least \(9\|w\|^2/16\). When \(\gamma\ge c a^2\) with fixed \(c>0\), \(sa\) can be bounded using only \(c,g,K\) and an upper bound on \(a\). This uses two exact block conditionals and pays the physical price (6) with no all-links erasure probability. It is a transfer-aligned alternative to an auxiliary Gaussian-clock reserve.

## 4. Full-window variant with cyclic time

The mass estimate (5) and a same-law source innovation require only the uncut \(b^4\) window certificate. Keep the spatial torus and use a temporal ring of length \(T\ge b+2\) with density proportional to \(\prod_{t\in\mathbb Z/T\mathbb Z}K_\beta(X_t,X_{t+1})\). This is an auxiliary cyclic law for the raw kernel. Its local action has the same raw spatial plaquettes and temporal link-pair terms as the stationary representative. It uses the raw transfer trace; a gauge-projected physical trace is unnecessary. Every translated window on this ring is a full window. Suppose (1) holds for these full conditional cubes, uniformly over touching raw exterior. All coefficient and noncommutation bounds in §§1–2 now work without clipped windows. The same \(\gamma\), \(g\) and \(K\) give (4) with cyclic temporal separation; in particular a pair of slices \(0,s\) has distance at least \(s\) when \(T\ge 2s\).

For fixed spatial volume, the joint marginal of successive slices \(X_0,\ldots,X_s\) in the cyclic law has density
\[
 \frac{\bigl(\prod_{t=0}^{s-1}K_\beta(x_t,x_{t+1})\bigr)
       K_\beta^{T-s}(x_s,x_0)}
      {\operatorname{Tr}K_\beta^T}
\]
against product Haar. The trace identity holds for \(T\ge2\), by the Hilbert–Schmidt kernel composition and positivity. The uniform Perron kernel convergence from §3 gives convergence of this density to the corresponding stationary cylinder law. One can first pass (4) for bounded functions and then for \(L^2\) functions. Sending \(T\) to infinity for each \(s\) gives the stationary estimate and hence the same (5) as \(s\to\infty\). It also gives (4) for finite collections of time slices whose temporal supports are separated, by using a cyclic period larger than twice the span. The proof uses the same stationary raw transfer for all the physical budgets.

In particular \(\|F\|^2-\|\Pi_\Lambda F\|^2\ge(1-\epsilon_s^2)\|w\|^2\) for \(F=w(X_0)\) centered and \(\Lambda=[-s+1,s-1]\). This single slab innovation is still bounded by \(s\langle w,D_2w\rangle\le2s\langle w,D_1w\rangle\). One can also use the same two overlapping actual projections \(A=[-s+1,h]\), \(B=[-h,s-1]\). The first now pays a lower bound by itself because its two raw boundary slices are at distance at least \(h+1\) from time zero. Indeed \(\Pi_A F=\mathbb E[F\mid X_{-s},X_{h+1}]\) and the stationary estimate (4) bounds its norm by \(\epsilon_{h+1}\|F\|\). As \(\Pi_\Lambda\) is a subprojection of \(\Pi_A,\Pi_B\),
\[
(1-\epsilon_{h+1}^2)\|w\|^2
 \le \|F-\Pi_A F\|^2+\|\Pi_A F-\Pi_B\Pi_A F\|^2
 \le s\langle w,D_2w\rangle.
\]
This statement needs no norm bound on \(\Pi_B\Pi_A-\Pi_\Lambda\) for arbitrary fixed exterior. For example choose \(h=2Km,\ s=2h+3\) with \(2m\vartheta\ge\operatorname{arcosh}(2)\) as before. The actual scan loss is at least \(3\|w\|^2/4\) on centered physical slice sources. It is still a statement about exact conditional updates and finite physical temporal width. The stronger fixed-exterior overlap bound in §3 needs the clipped-window certificate. A direct lower bound for the cyclic auxiliary heat-bath gap would also suffice for this variant without applying the weighted-window test.

## 5. Verified regions and scale controls

**Wilson strong coupling.** The raw heat bath of any finite conditional box has Dobrushin row sum \(\alpha\le14\tanh\beta\). Replacing one neighbor in a single interaction changes the log-likelihood by an oscillation at most \(4\beta\). For a likelihood ratio in \([m,M]\), applying the convex secant bound to its positive excess over one gives total variation at most \((1-m)(M-1)/(M-m)\). Maximizing with \(M/m\le e^\Delta\) gives \(\tanh(\Delta/4)\). Compare one interaction at a time and add its influence.

For the random single-link update on an \(N\)-link box, the sum of coordinate oscillations contracts by at most \(1-(1-\alpha)/N\). Changing input \(i\) for an update at \(j\ne i\) costs the original \(i\)-oscillation plus the Dobrushin influence times the \(j\)-oscillation. An update at \(i\) removes its own coordinate oscillation. The Markov operator is positive and self-adjoint, so its correlation decay for bounded centered functions yields spectral radius at most that contraction coefficient on centered \(L^2\), by spectral Jensen, \(n\)-th roots and density. Thus the unweighted sum of the projection complements has gap at least \(1-\alpha\). Equation (1) holds with \(\lambda_b=2(1-14\tanh\beta)/(b+1)\), and (2) passes at large fixed \(b\) whenever \(14\tanh\beta<1\). This is the actual strong-coupling Wilson law. For example, \(\beta=1/28,\ b=34,\ L\ge36\) give \(\lambda_b\ge1/35,\ B_b=6391/75398\) and \(\gamma\ge14/37699\) by the exact shell sums and \(\tanh\beta\le\beta\).

**Massive Gaussian control.** Take scalar nearest-neighbor Gaussian precision \(J=\mu^2I+\Delta_4\), \(0<\mu\le1\), graph degree eight and Dirichlet exterior. Exterior data only shift the mean. Let \(W=\operatorname{diag}(w_b)\) and \(\kappa=8+\mu^2\). On first Gaussian chaos the conditional complement direction is \((J\phi)_i/\sqrt\kappa\). The weighted gap is the least eigenvalue of \(W^{1/2}JW^{1/2}/\kappa\). On symmetric tensor powers the conditional expectation is \(p_i^{\otimes k}\), where \(p_i\) is its first-chaos projection. This follows, for example, by applying the conditional expectation to the Gaussian Wick exponential. The inequality \(I-p_i^{\otimes k}\ge (I-p_i)\otimes I^{\otimes(k-1)}\) gives the same lower gap on every nonconstant chaos. Hence the exact weighted gap is the infimum of \(f^T J f/(\kappa\sum_x |f_x|^2/w_b(x))\).

Extend \(f\) by zero for any clipped coordinates and put \(d(x)=(b+1)w_b(x)/2\). The one-sided discrete Hardy inequality with constant \(6\) follows along each coordinate line by the Schur test for \(j^{-1}{\bf1}_{i\le j}\) using weights \(i^{-1/2}\): the weighted row and column factors are at most \(2\) and \(3\). Apply it to both faces of each axis, then sum to obtain \(\sum_x |f_x|^2/d(x)^2\le12 E_\nabla(f)\), with \(E_\nabla(f)=f^T\Delta_4f\). Cauchy–Schwarz gives
\[
 \sum_x |f_x|^2/w_b(x)
 \le \frac{(b+1)\sqrt{12}}{4\mu} f^T J f .
\]
Thus \(\lambda_b\ge4\mu/[\kappa\sqrt{12}(b+1)]\ge\mu/[8(b+1)]\). Take \(b+1\) divisible by four and at least \(16384/\mu\). Then \(B_b\le1024/(b+1)^2\) and \(\gamma\ge\mu/[16(b+1)]\). The least such window size is \(O(1/\mu)\). At \(\mu=a m_{\rm phys}\) this certifies \(\gamma\gtrsim a^2m_{\rm phys}^2\) and physical depth \(O(1/m_{\rm phys})\). Each spatial mode of Laplacian eigenvalue \(\lambda_{\rm sp}\) has exact transfer rate \(2\operatorname{arsinh}(\sqrt{\mu^2+\lambda_{\rm sp}}/2)\) in lattice units. This follows from the scalar temporal covariance recurrence \(r+r^{-1}=2+\mu^2+\lambda_{\rm sp}\) and the Hermite spectrum of an autoregressive transition. On a massive torus the zero spatial mode attains \(m_{\rm phys}\) in the scaling limit.

**Massless control.** With \(\mu=0\), use growing Dirichlet boxes to avoid the unconstrained massless torus zero mode. The lowest sine mode of the unweighted heat bath already has first-chaos quotient \(\lambda_{\min}(\Delta_4)/8=O(b_{\rm box}^{-2})\) in a cube. A strictly positive (2) at fixed window side uniform over its clipped shapes would contradict these trial functions. The physical transfer rate of the lowest spatial mode likewise tends to zero with the spatial Dirichlet box size.

**Microscopic sweep scale obstruction.** In the stationary one-dimensional massive Gaussian time chain with precision \((2+\mu^2)I-\mathrm{adjacency}\), the normalized single-time linear source has energy \(2\operatorname{arsinh}(\mu/2)/a\). Its normalized covariances are \(r^{|u-v|}\), with \(r=e^{-2\operatorname{arsinh}(\mu/2)}\). Under an update at \(u\), \(\phi_u\) is replaced in the observable by \((\phi_{u-1}+\phi_{u+1})/(2+\mu^2)\). After \(n\) alternating even/odd sweeps, the source is therefore evolved by \(k\le2n\) active simple random-walk steps with coefficient multiplier \(\sigma^k\), \(\sigma=2/(2+\mu^2)\). Its squared norm is \(\sigma^{2k}\mathbb E r^{|S_k-S'_k|}\) for independent symmetric walks. Its actual cumulative loss is at most
\[
 k\mu^2+\mu\sqrt{2k},
\]
using \(1-\sigma^{2k}\le k\mu^2\), \(-\log r\le\mu\) and Cauchy–Schwarz. When \(\mu=a m_{\rm phys}\) and \(n=O(a^{-1})\), this is \(O(\sqrt a)\) for a genuine finite physical energy source in a theory with positive mass. Thus standard microscopic sweeps at that scan length alone cannot give the block bound in general.

## 6. Remaining Wilson input

On the matched weak-coupling trajectory, the finite certificate asks for a uniformly positive \(a^{-2}((c_\Sigma/c_0)\lambda_b-B_b)\) on \(b\asymp a^{-1}\) windows, or another local criterion giving a comparable auxiliary margin. The cyclic variant restricts this test to full windows, although it still asks for a uniform lower bound over touching raw exteriors of those windows. The finite error, projection loss and physical conversion above do not settle the sign of this Wilson certificate.


**Thin-layer scope.** A clipped active interval of exactly one time slice contains all three orientations of the raw spatial links in that slice. Its conditional action at raw end slices \(x_-,x_+\) is
\[
 \beta S(x)+\beta\sum_e x_e\cdot(x_{-,e}+x_{+,e}).
\]
It contains no dynamical temporal transition links. In the full gauge-field variables, a different conditioning freezes both adjacent spatial slices to identity while leaving the temporal links \(g_x\) between them active. The resulting temporal plaquettes give \(\beta\sum_{\langle x,y\rangle}\operatorname{Re}(g_xg_y^{-1})\), the three-dimensional \(O(4)\) spin action. Those active variables are absent from the raw update graph used here. More generally, to use an ordered conditional-layer counterexample against (1), its active and fixed variables must be identified with a permitted raw cube or clip. Fixing additional variables inside a window generally yields a different conditional variance problem. If an allowed active-family counterexample has an order parameter of variance at least \(c>0\) and coordinate oscillations \(O(1/N)\) on \(N\) updated variables, testing \(H_{\rm hb}\) on that order parameter gives a gap upper bound \(O(1/N)\) and rules out a uniform positive \(\gamma\) for that family. The particular earlier shear-layer construction has not been identified with the clipped class here. The cyclic variant removes that class of temporal cuts from its hypotheses.

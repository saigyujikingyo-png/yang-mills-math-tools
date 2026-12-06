# A same-cutoff obstruction to physical-scale Wilson cross-ratio pivots

The original gauge-averaged electric kernel has a uniform quantitative relation between its diagonal cross ratio and the squared chord distance of two spatial gauge orbits. On an even periodic \(SU(2)\) lattice, any parent label formed from links transported along even-length straight spatial paths misses a center modification with exact orbit distance squared \((4-2\sqrt2)V\) from the identity. This forces its original-kernel worst-parent log cross ratio to grow like \(\beta V\). The argument extends to all straight block spacings at least two and to labels formed from any collection of paths with insufficient independent center-parity constraints. A further witness with small magnetic energy shows that the same failure can remain after a spatial plaquette-density cutoff. These constructions exclude the corresponding sufficient pivot test in COL-67 at physical scales. The actual target-energy Schur pivot and invariant cube Poincaré inequality are separate problems.

## 1. A uniform electric kernel estimate

Let \(\mathcal G=SU(2)^V\) act on the \(N\) oriented spatial links by \((gx)_{uv}=g_u x_{uv}g_v^{-1}\). Use the unit-quaternion Euclidean norm throughout. The original gauge-averaged electric kernel and its diagonal log cross ratio are
\[
 \overline K_\beta(x,y)
 =\int_{\mathcal G}\exp\!\left(\beta\sum_e x_e\cdot(gy)_e\right)\,dg,
 \qquad
 \mathcal L_\beta(x,y)
 =\log\frac{\overline K_\beta(x,x)\overline K_\beta(y,y)}
                  {\overline K_\beta(x,y)^2}.
\]
Gauge Haar is normalized. This kernel is separately invariant under the two endpoint gauge actions, positive and continuous. The same ratio is obtained from the stationary physical-transfer density because the factors of one endpoint, including the magnetic multiplier and the Perron vector, cancel. The relevant orbit metric is
\[
 d_2([x],[y])^2=\min_{g\in\mathcal G}\sum_e\|x_e-(gy)_e\|^2.
\]
Its minimizing gauge exists by compactness. The maximum of the electric score in the integral is \(M=N-d_2^2/2\).

For \(\beta\ge1\), set \(\eta=\beta^{-1/2}\). A normalized Haar cap \(\|h-1\|\le\eta\) in \(S^3\) has mass at least \(\eta^3/48\). The imaginary-coordinate ball of radius \(\eta/2\) lies inside the chord cap, its surface Jacobian is at least one, and the total area of \(S^3\) is \(2\pi^2\). Fix a maximizing gauge \(g^\star\), write \(z=(g^\star y)\), and perturb by \(g=h g^\star\), with \(\|h_v-1\|\le\eta\) at every vertex. Put \(v_u=\operatorname{Im}h_u\). Then
\[
 h_u-1=v_u-\tfrac12\|h_u-1\|^2,\qquad
 h_u^{-1}-1=-v_u-\tfrac12\|h_u-1\|^2 .
\]
For edge \(uv\), the linear imaginary term in \(h_u z_{uv}h_v^{-1}-z_{uv}\) is \(v_u z_{uv}-z_{uv}v_v\). Its sum after testing by \(x_{uv}\) vanishes, by differentiating the maximizing score along \(h_u(t)=\exp(t v_u)\) at \(t=0\). The two scalar remainders and the product of the two first differences have norm sum at most \(2\eta^2\) per edge. Thus the score on this product cap is at least \(M-2N\eta^2\). Translation by \(g^\star\) preserves Haar, so
\[
 \beta M-2N-V(\tfrac32\log\beta+\log48)
 \ \le\ \log\overline K_\beta(x,y)\ \le\ \beta M.
\]
The same estimate for the two diagonal terms, with \(M=N\), gives the two-sided bound
\[
 \boxed{\quad
 |\mathcal L_\beta(x,y)-\beta d_2([x],[y])^2|
 \le 4N+3V\log\beta+2V\log48 .
 \quad} \tag{1}
\]
In particular the fixed-cutoff Laplace limit is \(d_2^2\), and the error in \(\mathcal L_\beta/(\beta V)\) is \(O((1+\log\beta)/\beta)\) uniformly in the volume for \(N=3V\). No nondegeneracy of the maximizer or gauge slice is assumed.

## 2. An invisible center field with exact orbit distance

Take the spatial three-torus \((\mathbb Z/L\mathbb Z)^3\) with even \(L\ge4\), and \(V=L^3\). Let \(\mathbf1\) denote the identity field. Define the central link field
\[
 \sigma_1(n)=(-1)^{n_2}\mathbf1,\qquad
 \sigma_2(n)=\sigma_3(n)=\mathbf1.
\]
Every \(12\) plaquette of \(\sigma\) equals \(-\mathbf1\), and the \(13\) and \(23\) plaquettes equal \(+\mathbf1\).

For four unit quaternions of product \(-\mathbf1\), their sum of real parts is at most \(2\sqrt2\). Indeed, if the first pair has product \(p\), then the sum of its real parts is at most \(\|\mathbf1+p\|=\sqrt{2+2\operatorname{Re}p}\). This follows by writing the second factor of the pair as the inverse of the first times \(p\) and applying Cauchy–Schwarz to the resulting linear function of the first. The remaining pair has product \(-p^{-1}\), so its bound is \(\sqrt{2-2\operatorname{Re}p}\). The sum is at most \(2\sqrt2\) by concavity. Hence the sum of four squared chords to the identity is at least \(8-4\sqrt2\). The conclusion is unchanged for links traversed backwards, since inversion leaves real part unchanged.

Each direction-1 or direction-2 link lies in exactly two \(12\) plaquettes. The gauge transform of \(\sigma\) still has plaquettes \(-\mathbf1\) there, so summing the preceding inequality and dividing by two gives \(d_2([\mathbf1],[\sigma])^2\ge(4-2\sqrt2)V\). For equality take \(g_n=\exp(i\varphi_{n_1\bmod2,n_2\bmod2})\) constant in \(n_3\), with
\[
 \varphi_{00}=0,\quad
 \varphi_{10}=\pi/4,\quad
 \varphi_{01}=-\pi/4,\quad
 \varphi_{11}=\pi/2 .
\]
Here \(i\) is a fixed unit imaginary quaternion. Every signed transformed link along the first two axes then has real part \(1/\sqrt2\), and the third-axis links are identity. Thus
\[
 d_2([\mathbf1],[\sigma])^2=(4-2\sqrt2)V. \tag{2}
\]

**The labels agree on entire positive-measure families.** Let \(\tau_\sigma x\) multiply each raw link by \(\sigma_e\). Because these signs are central, the ordered product along any path changes by just the product of its center signs, even if any links are inverted or repeated. Every even-length straight path in any axis direction has product of signs \(+1\). This holds at every fine base point, for every input \(x\). Consequently any finite label \(C(x)\) measurable in any collection of these path products satisfies \(C(\tau_\sigma x)=C(x)\). One can in particular apply coarse gauge averaging or any deterministic finite partition to those products. No continuity of the labels or interior condition at the identity label is needed.

To see the effect on **essential** cross ratios, pull the stationary slice law back to raw link variables using its positive Perron density relative to product Haar. The map \(\tau_\sigma\) preserves product Haar, hence preserves null sets of that actual law. It also commutes with the spatial gauge action. The ratio of four electric kernels is continuous and positive on the raw compact product. For any \(\varepsilon>0\), choose an open neighborhood \(U\) of \(\mathbf1\) sufficiently small that every choice of two raw arguments from \(U\) and the corresponding two from \(\tau_\sigma U\) gives log cross ratio at least \(\mathcal L_\beta(\mathbf1,\sigma)-\varepsilon\), with the diagonal terms in the numerator. Since \(U\) has positive probability, some label \(c\) meets \(U\) in positive probability. Then \(U\cap\{C=c\}\) and its image under \(\tau_\sigma\) are both positive-probability sets in the same parent. They can be used independently in each argument of the cross ratio. This proves the original-kernel within-parent essential cap is at least \(\mathcal L_\beta(\mathbf1,\sigma)\) at its worst parent. For a finite label space, at least one parent attains this lower bound on its essential cap by choosing a recurring label as \(\varepsilon\) tends to zero. The proof also yields the common supremum lower bound for a countable label space. It works even if both columns as well as both rows are required to lie in that parent.

**All integer straight block spacings.** Let \(b\ge2\) divide \(L\). For odd \(b\) choose a \(b\)-periodic \(f:\mathbb Z\to\{0,1\}\) with \(b-1\) ones per period, and replace \(\sigma_1(n)\) by \((-1)^{f(n_1)n_2}\); for even \(b\) take \(f=1\). Any \(b\)-step first-axis path has an even number of exponents \(f=1\), regardless of its fine origin. The other axes have no changed links. Thus every straight path of length a multiple of \(b\) is invisible to this transformation. The fraction
\[
 p_b=\frac{2\lfloor b/2\rfloor}{b}\ge\frac23
\]
of all \(12\) plaquettes now equal \(-\mathbf1\). Each link belongs to at most two of these plaquettes. The same local proof gives \(d_2^2\ge (4-2\sqrt2)p_b V\). Therefore an odd integer block factor does not remove the obstruction. Exact attainment is only used and established in (2) for the all-\(12\)-plaquettes field.

## 3. A path-parity test beyond straight links

This obstruction extends to any fixed collection of open or closed fine paths, with no restrictions on their length, shape or intersections. Use additive \(\mathbb F_2\) notation for a center field \(s\in\mathbb F_2^{E}\). Let \(A_{\rm paths}\) take \(s\) to the parity of its signs along the specified paths (inversion has the same parity). Set \(r=\operatorname{rank}A_{\rm paths}\). The hidden signs form \(\ker A_{\rm paths}\), and every measurable function of the specified path products is invariant under all these sign changes.

Let \(d:\mathbb F_2^{E}\to\mathbb F_2^{\mathcal P}\) be the spatial edge-to-plaquette coboundary. On the cubic torus \(\operatorname{rank}d=2V-2\). To check this directly, lift a zero-flux field to the universal cubical cover. Zero flux gives path-independent integration on the cover because contractible loops are generated by elementary square moves and cancellations. Its three period holonomies give independent binary choices. At zero period holonomy the field is the coboundary of a periodic vertex function, of dimension \(V-1\). The \(3V\) edge variables therefore leave rank \(3V-(V-1+3)=2V-2\). Restricting the domain to \(\ker A_{\rm paths}\) lowers this rank by at most \(r\).

In any linear subspace of plaquette fields, uniform averaging gives one half per nonzero coordinate projection, and the number of such coordinates is at least the subspace dimension. It follows that a hidden center field has at least \((2V-2-r)_+/2\) negative plaquettes. Every raw spatial link belongs to at most four plaquettes. Applying the local chord inequality of §2 to all the negative plaquettes and dividing by four certifies an invisible pair with
\[
 d_2^2\ \ge\ \frac{2-\sqrt2}{2}(2V-2-r)_+. \tag{3}
\]
The same positive-measure argument applies to this pair. For example any collection of \(o(V)\) fixed paths is insufficient, including a bounded number per physical coarse cell of nonvanishing physical side. The actual count in (3) is **rank of fine path parities**, not the number of final coarse observables. A feature formed from many path products is covered by the parities of all paths used. A statistic which separately observes unselected fine curvature is not covered by this condition.

## 4. The obstruction survives a magnetic-density cutoff for sparse paths

There is also a much smoother actual Wilson witness that makes a high magnetic-energy dismissal insufficient for a worst-case cross-ratio proof. It uses a stronger sparsity condition on the paths than the rank condition in §3, and works without any divisibility of the coarse block size.

Write \(E_{\rm sp}(x)=\sum_{p}(1-\operatorname{Re}U_p(x))\) for the original spatial plaquette deficit. Choose even \(q\ge64\), \(L\ge4q\). Define \(f(y)\) on the second axis by filling \(\lfloor L/q\rfloor\) periods of the triangular wave \(f(k)=\min(k,q-k)\), \(0\le k<q\), and putting zero on the remaining coordinates. This is periodically Lipschitz with nearest-neighbor differences at most one. On a fixed imaginary quaternion axis set
\[
 Y_1(n)=\exp(i f(n_2)/q),\qquad Y_2(n)=Y_3(n)=\mathbf1 .
\]
All nonidentity plaquettes are in the \(12\) plane and their angles have magnitude at most \(1/q\). Therefore \(E_{\rm sp}(Y)\le V/(2q^2)\).

Set \(r_q=\lfloor\sqrt q\rfloor\). Use all translates of the \(r_q\times r_q\) square loops in the \(12\) plane whose second-axis interval stays in a monotone piece of a full period. In each full period at least \(q-2r_q\) origins work, so there are at least \(V/2\) such loops once \(L\ge4q\). Their holonomies have angle \(r_q^2/q\in[1/2,1]\); the sign of the angle is immaterial. The squared chord of each holonomy to identity is at least \(1/16\) using \(\sin u\ge u/2\) for \(0\le u\le1/2\). Any gauge transform conjugates the closed holonomy and preserves this chord. Telescoping and Cauchy–Schwarz along a loop of perimeter \(4r_q\) therefore force a sum of link chord squares at least \(1/(64r_q)\) around that loop. Each link belongs to at most \(2r_q\) of the selected translates. Summing the bounds and taking the infimum over gauge gives
\[
 d_2([\mathbf1],[Y])^2\ge \frac{V}{256r_q^2}\ge\frac{V}{256q}. \tag{4}
\]

Let \(S\) be the union of all fine raw links used by the chosen paths, irrespective of orientation or repetitions. Define \(\widehat Y\) by setting \(Y_e\) to identity on \(S\). For every raw input \(x\), the bijection \(x_e\mapsto\widehat Y_e x_e\) preserves its complete list of path products exactly, because it leaves each of their links fixed. This bijection preserves product Haar on raw variables. It does not have to descend to the orbit space, since the label is already invariant and the positive-measure argument compares its raw pullbacks. On the tiled side-\(b\) straight coarse skeleton \(b\mid L\), for example, \(|S|=3V/b^2\).

One altered link touches at most four plaquettes, and each deficit can increase by at most two. Also \(d_2([Y],[\widehat Y])\le2\sqrt{|S|}\). If \(|S|\le V/(4096q)\), triangle inequality and (4) therefore give
\[
 E_{\rm sp}(\widehat Y)\le \frac{V}{2q^2}+8|S|,
 \qquad
 d_2([\mathbf1],[\widehat Y])^2\ge\frac{V}{1024q}. \tag{5}
\]
Suppose now \(\beta\to\infty\), \(L/\sqrt\beta\to\infty\), and \(|S|=o(V/\beta)\). For any fixed \(u>0\), choose \(q\) even with \(q\asymp_u\sqrt\beta\) and \(q\ge\sqrt{\beta/u}\), ensuring \(L\ge4q\). Then (5) gives \(\beta E_{\rm sp}(\widehat Y)/N<u\) for all sufficiently large \(\beta\); the identity has zero deficit. The two witness neighborhoods from §2 can be chosen wholly inside \(\{\beta E_{\rm sp}/N<u\}\) by continuity. Multiplication by \(\widehat Y\) maps the first neighborhood to the second, keeps the path label, and preserves null sets. So the common essential log cap remains at least
\[
 V\left\{\frac{\beta}{1024q}-12-3\log\beta-2\log48\right\}
 =\Omega_u(V\sqrt\beta) \tag{6}
\]
even when **all four** compared arguments satisfy the fixed magnetic-density cutoff. At logarithmic \(\beta(a)\) and \(aL\ge\ell>0\), this also dominates the physical-energy threshold in the next section. In particular \(|S|=3V/b^2=o(V/\beta)\) at a physical straight block size \(ab\to h>0\). This test requires small total fine path support; it does not extend by counting only low parity rank when the selected paths use a substantial fraction of links.

For the standard straight skeleton with block side \(b\mid L\), one can keep every fine plaquette small without any reset. Fill the triangular periods within each coarse second-axis strip of length \(b\) and put zero on its remainder. If \(b\ge4q\), the same count of good square loops in each strip gives (4). All coarse first-axis paths now lie at values \(f=0\); paths along the other axes never use a modified link. Thus the original multiplier \(Y\) preserves the coarse data, and all its fine plaquette angles are at most \(1/q\). In particular, for \(b\gtrsim a^{-1}\) and logarithmic \(\beta(a)\), one can choose
\[
 \sqrt\beta\ll q\ll\beta/\log\beta,\qquad q\ \text{even},
\]
for example \(q\asymp\beta^{3/4}\). Then \(\beta E_{\rm sp}(Y)/N\to0\) and the maximum plaquette angle is \(o(\beta^{-1/2})\), but (1) and (4) give \(\mathcal L_\beta(\mathbf1,Y)/V \ge \beta/(256q)-O(\log\beta)\to\infty\). Both witness neighborhoods can lie inside any prescribed fixed positive multiple of the \(\beta^{-1/2}\) plaquette-angle cutoff, and the same lower leading rate excludes (8) at physical volume. This is a uniform very-small-plaquette version for the standard straight skeleton. For the arbitrary path reset in (5), only the energy density and the plaquettes disjoint from reset edges have the stated smallness.

## 5. Physical-scale pivot exclusion and scope

Let \(\Delta_{\rm parent}\) be a common within-parent log cross-ratio cap for the original physical \(P\) kernel as used in COL-67, and \(\theta=\tanh(\Delta_{\rm parent}/4)\). Equations (1)–(2) force
\[
 \Delta_{\rm parent}
 \ \ge\ V\{(4-2\sqrt2)\beta-12-3\log\beta-2\log48\}
 \tag{7}
\]
for the even straight labels. For general straight block spacing multiply the coefficient \(4-2\sqrt2\) in (7) by \(p_b\). For path labels use coefficient \((2-\sqrt2)(2V-2-r)_+/(2V)\) from (3).

At a fixed positive physical energy target \(m_*\), the sufficient pivot inequality is \(\theta<\zeta=e^{-a m_*}\). It requires
\[
 \Delta_{\rm parent}<4\operatorname{artanh}(e^{-a m_*})
 =2\log\coth(a m_*/2)=2\log(1/a)+O_{m_*}(1).
 \tag{8}
\]
Suppose \(\beta(a)\to\infty\), and \(b(a)\ge2\) divides even \(L(a)\). If \(aL(a)\ge\ell>0\), then \(V(a)\ge(\ell/a)^3\); consequently (7) dominates (8). This includes admissible sequences with \(a b(a)\to h>0\), including fixed physical volume and growing physical volume. No matched perturbative law for \(\beta\) is needed for this conclusion. More generally, with coefficient bounded below by \(c>0\), the same exclusion follows whenever \(\liminf_{a\downarrow0}\beta(a)V(a)/\log(1/a)>2/c\). For a logarithmic trajectory \(\beta(a)\sim\kappa\log(1/a)\) the fixed-\(L\) exclusion condition is \(c\kappa V>2\). On the conventional \(SU(2)\) trajectory \(\kappa=11/(3\pi^2)\) this holds for every even \(L\ge4\) in the straight-path examples. This last observation treats the running relation as an input.

Equation (3) gives a necessary rank budget for a path-based cap certificate. Combining (1), (3) and (8), even before asking for a positive margin, gives
\[
 \frac{2-\sqrt2}{2}(2V-2-r)_+
 \ <\
 \frac{V(12+3\log\beta+2\log48)+
          4\operatorname{artanh}(e^{-a m_*})}{\beta}.
 \tag{9}
\]
At logarithmic weak coupling and \(aL\ge\ell>0\), this requires \(r\ge2V-o(V)\). It is a necessary condition for this **worst-parent original-kernel test**, not a sufficient rank condition. An extensive path library can still fail (9)'s underlying metric requirement.

Both the rough and small-plaquette examples compare the actual kernel at **one** cutoff without composing thin path measures across cutoffs. Neither bounds the actual omitted compression \(OPO\) from below. A positive reversible two-state control makes the distinction exact: take \(P=r_0 I+(1-r_0){\bf1}\pi^T\) with \(r_0\in(0,1)\), \(\pi=(1-\epsilon,\epsilon)\), and retain just the constant label. The centered omitted norm is \(r_0\) for every \(\epsilon\). The density relative to \(\pi\) has off-diagonals \(1-r_0\) and diagonals \(1-r_0+r_0/\pi_i\); its diagonal log cross ratio tends to infinity as \(\epsilon\to0\). Thus the cross-ratio bound can fail at a fixed target \(\zeta>r_0\) while the true omitted pivot stays positive. Positive conditional probability suffices for the cap obstruction, while neither the equilibrium weights nor the conditional return costs of the witness neighborhoods are estimated. A source-weighted form comparison that resolves such sets could still bound the actual pivot. Simply discarding configurations beyond a fixed inverse-\(\beta\) magnetic density leaves the sparse-path obstruction (6). An improved cap of an already powered or compressed effective kernel in COL-68 is also not addressed: (1) is for the original one-step kernel.

## 6. What the invariant cube route can bypass

The averaged invariant cube Poincaré input of Bhattacharjee–Bhattacharya–Lockwood–Romanov v7, Definition 62, uses the actual Wilson expectation of \(\|(I-\Pi_V)F\|^2\), with \(F\) gauge invariant and \(\Pi_V\) a raw block conditional. It neither pins every coarse parent nor uses any path-statistic map. It is therefore unaffected as an inference by the original-kernel cross-ratio counterexample. Their Corollary 74(i) verifies \(BP(n,1-\alpha_n)\) on cubic even periods \(L\ge2n+4\), for \(SU(2)\) in the half-trace Wilson convention, with
\[
 \alpha_n=\frac{|\beta_W|(18n-3)}{(4-18|\beta_W|)n^2}<1,
 \qquad |\beta_W|<2/9 .
\]
This is an actual strong-coupling comparison only. Section X.G–H also bounds the best full-sector \(BP\) constant at fixed cube size and very weak coupling on tori of side \(2n+4\), using center-charged winding observables. Remark 81 states that this exclusion does not reach the matched \(n\asymp a^{-1},\,\beta_W\asymp\log(1/a)\) scale, and that \(BP\) outside their strong-coupling ranges along the tuning remains unproved. That winding-charge obstruction and the hidden plaquette-flux fields above are different tests.

The independent round-14 sparse exact-block argument propagates any actual \(BP(b,\varpi)\) on the compatible rectangular family to a physical bound of order \(\sqrt{\varpi}/(ba)\). Obtaining this input uniformly at weak coupling, or instead proving the original target Schur pivot and collective positivity in a path label adapted beyond (9), remains open. The present results identify a route that cannot pay the worst-case price solely from a sparse library of Wilson transports.

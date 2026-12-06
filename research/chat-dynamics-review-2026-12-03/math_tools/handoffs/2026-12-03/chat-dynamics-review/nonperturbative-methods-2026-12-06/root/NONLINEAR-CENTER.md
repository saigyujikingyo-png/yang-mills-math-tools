# A nonlinear original-link estimate with the center field retained

2026-12-06. This note combines the actual random adjoint-anchor estimate in COL-84 with a deterministic inequality for complete SU(2) links. It does not assume that all links lie in small exponential-coordinate caps. It keeps the entire local center-sign field, the inter-fiber mismatch, and the original ground normalization.

## 1. Input and exactly what is new

Use two adjacent periodic spatial planes of the original four-dimensional Wilson lattice, with horizontal directions 1 and 2 and connecting links in direction 3. The same deterministic argument applies to two compact fibers. Declare the two coordinate frames using allowed retained data. Let \(A^L_e,A^R_e\) be their horizontal links, \(U_y\) the connecting links, and

\[
 2S=\sum_{e=(y,z)}|U_yA^R_e-A^L_eU_z|^2,
 \qquad M=\sum_e|A^L_e-A^R_e|^2.
\]

Each positive horizontal edge is counted once. Quaternion norm is Euclidean; \(S\) is the actual sum of the mixed Wilson plaquette terms. No twist or added potential is introduced. Define

\[
 D^2=\sum_e|U_y-\operatorname{Ad}(A^L_e)U_z|^2
 \le(\sqrt{2S}+\sqrt M)^2.
 \tag{1}
\]

The inequality follows by multiplying each mixed residual on the right by \((A^L_e)^{-1}\) and using the triangle inequality on the complete edge vector. The notation \(\operatorname{Ad}\) here acts by quaternion conjugation and fixes the real component.

Suppose the actual adjoint covariant Laplacian on the left plane satisfies

\[
 \sum_e|w_y-\operatorname{Ad}(A^L_e)w_z|^2
 \ge\mu\sum_y|w_y|^2\quad(w_y\in\operatorname{Im}\mathbb H),\qquad\mu>0.
 \tag{2}
\]

This is the previously established deterministic consequence of the COL-84 good-block event; it is an input, not a physical Hamiltonian gap. The new conclusion controls complete compact variables modulo their local center signs.

## 2. Full nonlinear links modulo a retained center field

Write \(U_y=r_y+w_y\). Set \(\sigma_y=\operatorname{sign}(r_y)\in\{\pm1\}\), with a fixed measurable convention at zero. Retain all these signs. If \(\theta_y=\arccos r_y\in[0,\pi]\), define

\[
 Q_{\rm cen}=\sum_y\min(\theta_y,\pi-\theta_y)^2.
\]

Scalar and imaginary edge residuals are orthogonal. Thus (1) and (2), and \(\sin t\ge2t/\pi\) for \(0\le t\le\pi/2\), give

\[
 \boxed{Q_{\rm cen}\le\frac{\pi^2}{4\mu}D^2
 \le\frac{\pi^2}{4\mu}(\sqrt{2S}+\sqrt M)^2.}
 \tag{3}
\]

There is no condition that every link is already in a small cap. The norm measures distance to the **two** centers at each site. The individual signs have not been collapsed to one global sign. In particular the argument has no scalar whole-plane Poincare factor proportional to its diameter squared.

Let \(W\) count horizontal edges with \(\sigma_y\ne\sigma_z\). On each such edge,

\[
 |U_y-\operatorname{Ad}(A^L_e)U_z|^2
 \ge (r_y-r_z)^2\ge r_y^2+r_z^2
 =2-|w_y|^2-|w_z|^2.
\]

The degree of the square plane is four. Therefore

\[
 \boxed{W\le\frac12D^2+2\sum_y|w_y|^2
 \le\left(\frac12+\frac2\mu\right)(\sqrt{2S}+\sqrt M)^2.}
 \tag{4}
\]

These estimates are covariant under a common site gauge transformation of both frames. \(S\) and \(\mu\) are independently gauge invariant; \(M\), \(Q_{\rm cen}\), and the sign labels require the declared matched frames. A later physical use must construct those frames from legal data and retain or integrate their full cost. Neither (3) nor (4) is a Poincare inequality for arbitrary source functions or a proof that the center field mixes.

## 3. The good adjoint geometry under the genuine two-ended source law

Here the old input is [COL-84b,c at 2cf0bc2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2cf0bc228cd628e93e958390f31fe7f0933288a5/research/frontier-method-distillation-2026-12-03/gccr-random-holonomy-guarded-blocks-1205/MATH.md). On one fixed complete horizontal plane, tile compatible periods into \(B\times B\) blocks. Let \(A_{\rm bad}\) mean that at least one block fails its actual two-loop anchor test. With the exact definitions and conservative constants there,

\[
 \langle g,1_{A_{\rm bad}}g\rangle_
 {L^2(\pi)}\le196\delta_B\|g\|^2+392d_1(g),
 \quad \delta_B=\min(1,M_Be^{-B^2}),
 \tag{5}
\]

where \(M_B\) counts the tested blocks and \(d_1(g)=\langle g,(I-P)g\rangle\). On the complementary event the actual plane has

\[
 \mu=\left(5B^2/4+16\beta/\varepsilon_0^2\right)^{-1},
 \qquad\varepsilon_0=e^{-196}/100.
 \tag{6}
\]

For clarity, (5) extends to uncentered invariant functions. The original proof releases one conflict color, retains a whole adjacent time slice, and bounds its conditional probability by \(\delta_B\). For its conditional expectation \(Q_c\),
\(\|Jg-Q_cJg\|^2\le\langle g,(I-P^2)g\rangle\le2d_1(g)\)
uses no centering. Applying the triangle inequality on the color exception, squaring with factor two, and summing 98 colors gives (5). This also licenses testing the constant function.

Now let \(\mathbb P\) be the genuine stationary Wilson path law on \([-m,m]\), \(f\ge0\), \(\|f\|_2=1\), and

\[
 c=\langle f,P^{2m}f\rangle=\|P^mf\|^2\ge1/2,
 \qquad d\nu_{\rm bd}=c^{-1}f(X_{-m})f(X_m)d\mathbb P.
\]

For the midpoint event in (5), the Markov property and reversibility give exactly

\[
 \nu_{\rm bd}(A_{\rm bad})
 =c^{-1}\langle P^mf,1_{A_{\rm bad}}P^mf\rangle
 \le196\delta_B+392\frac{d_1(P^mf)}c.
 \tag{7}
\]

Since \(0\le P\le I\), spectral calculus gives
\(d_1(P^mf)\le\max_{0\le x\le1}x^{2m}(1-x)\le1/(2m+1)\).
Consequently

\[
 \boxed{\nu_{\rm bd}(A_{\rm bad})\le196\delta_B+\frac{784}{2m+1},
 \qquad\mathbb P(A_{\rm bad})\le196\delta_B.}
 \tag{8}
\]

This pays the actual anchor exception for **every** nonnegative boundary source satisfying the stated normalization. No small \(d_1(f)\) or positive physical gap was assumed. At fixed positive physical buffer \(am\), the second term tends to zero. On compatible planes of fixed or polynomially growing physical size choose \(B^2\) larger than \(\log M_B\) by a growing margin. The original conservative constants are enormous; this is an analytic scale statement, not a practical numerical estimate.

Equation (8) first concerns the single whole plane used in COL-84. Summing it over \(O(a^{-1})\) planes could spend the whole error budget. The following conflict-color argument avoids that extra multiplicity.

## 4. Extension to all horizontal planes of the entire spatial slice

Let the spatial torus have periods \(L_1,L_2,L_3\ge4\), with \(B\) dividing \(L_1,L_2\). Test all \(B\times B\) horizontal blocks on every z-plane of the fixed midpoint slice. Their total count is \(M_{\rm tot}=L_3(L_1/B)(L_2/B)\). Let \(A_{\rm bad}^{\rm all}\) be their bad-block union, with the same local threshold as COL-84.

Color the horizontal base-point graph joining toroidal \(\ell^\infty\) distance at most three using at most 49 colors. Independently properly color the periodic z-cycle using two colors for even \(L_3\) and three for odd \(L_3\). The product uses at most

\[
q=98\quad(L_3\text{ even}),\qquad q=147\quad(L_3\text{ odd}).
\]

The two private links at a base v are positive direction-one links at \(v+e_2\) and \(v-e_1-e_2\). Both loops read only their own horizontal plane. Within a product color they are distinct, no two share an original plaquette, and no loop reads another test's private link. In one plane this is the original separation argument. Across planes a shared plaquette would have directions 1 and 3 and adjacent z-layers; proper cycle coloring excludes it, including at the periodic seam. A time-space plaquette reads only one spatial link on this fixed time slice.

Given all other fields, the private links of one product color are independent under their exact Wilson conditional laws. Their nonanchor probabilities are bounded by the already proved \(p_0=e^{-392}\). A bad block has at least \(\lceil B^2/2\rceil\) nonanchors and contains at most 49 horizontal colors, all with the same z color. One product color therefore contributes at least \(\lceil B^2/98\rceil\). For that color the subset union bound on a block is

\[
2^{B^2}p_0^{\lceil B^2/98\rceil}
\le e^{-(4-\log2)B^2}\le e^{-B^2}.
\]

Union over all blocks gives the conditional exception bound \(\delta_{\rm all}=\min(1,M_{\rm tot}e^{-B^2})\) for each product color. Its conditioning retains the complete adjacent time slice. The all-source argument of (5), now summing q colors only once, yields

\[
\boxed{1_{A_{\rm bad}^{\rm all}}\preceq
2q\delta_{\rm all}I+4q(I-P).}
\tag{11}
\]

The form is on actual full gauge-invariant \(L^2(\pi)\), including constants. Under the same symmetric two-ended law,

\[
\boxed{\nu_{\rm bd}(A_{\rm bad}^{\rm all})
\le2q\delta_{\rm all}+\frac{8q}{2m+1},\qquad
\mathbb P(A_{\rm bad}^{\rm all})\le2q\delta_{\rm all}.}
\tag{12}
\]

There is **no multiplicative \(L_3\) in the source-loss term**. The total block count remains inside \(\delta_{\rm all}\).

On the good event, each horizontal plane has the same lower bound (6). Their direct sum controls imaginary fields at every spatial vertex; adding direction-three covariant differences preserves it. Apply (3) to every neighboring pair of z-planes, sum, and use Cauchy–Schwarz to get the same nonlinear bound for all direction-three links, total mixed energy and total mismatch. The wall bound (4) also sums with degree four. This covers an entire link orientation on the full spatial slice; it does not eliminate the retained center field or give a physical transfer gap.

At polynomial volume growth along a cutoff family, \(B^2\) may exceed \(\log M_{\rm tot}\) by a suitable multiple of \(\log(1/a)\), while \(am\) stays positive. However, \(\mu\) depends on \(B,\beta\). At fixed a and arbitrarily growing volume the all-good event is not uniform for fixed B. This is complete spatial coverage with an explicit size budget, **not** a volume-independent positive mass.

## 5. Combined two-law error budget

The companion [source review proof](../source_review/PROOF.md) transfers the earlier original-Wilson high-total-action operator bound to the same two-ended law. If \(K\) interior time slices have at least one transfer step to both endpoints, the high-field exception costs at most \(2K\kappa^2\), with

\[
 \kappa=e^{-n_s(\beta u/2-A_0)},\quad A_0=10+\log48,
 \quad B_u=\{\mathcal V\ge un_s\},\quad\beta\ge1.
\]

Thus the union of this exception and the all-plane anchor exception has probability under **both** true laws at most

\[
 \delta=\min\left(1,2K\kappa^2+2q\delta_{\rm all}+\frac{8q}{2m+1}\right).
 \tag{9}
\]

For any eventual comparison of the two restricted good laws, if the exact unnormalized density ratio has logarithmic oscillation at most \(2\epsilon\), their full total variation is at most

\[
 \delta+(1-\delta)\tanh(\epsilon/2).
 \tag{10}
\]

This may be applied to full window laws and then pushed to the declared observation, or directly to the exact pushforwards of the restricted laws. At \(\delta\le1/16\) and \(\epsilon\le1/8\), (10) is at most \(31/256<1/8\). The **retained good-law density comparison is still missing**. Equations (3), (8), and (9) do not supply it.

## 6. The remaining physical question is exposed more accurately

The local non-Abelian adjoint geometry has an original-law contribution, even after genuine boundary reweighting. Its nonlinear use controls distance to a local center field. It leaves the actual aligned mismatch \(M\), collective center signs, long holonomies, and all retained effective interactions. Formula (4) only counts the energy cost of walls in a fixed field; it does not establish a Peierls probability estimate or subtract the full ground energy.

To turn this into dynamics one must construct legal coarse variables retaining those degrees of freedom and prove a quantitative comparison on their **actual** effective law. Source-weighted relative errors and coverage must survive volume growth, cutoff removal, and the same physical limit. A favorable coordinate-energy estimate cannot replace that estimate. In the U(1) adjoint shadow there is no positive \(\mu\) from these anchors; in ordinary SU(2) this distinction still does not by itself establish a mass gap.

## Verification

The root independently derived these formulas; a separate gpt-6.2-sol / ultra agent cold-checked the nonlinear, wall-count, two-ended and full-slice coloring arguments. The checkers test rational quaternion center/wall algebra, the spectral smoothing inequality, the TV budget and actual periodic plaquette/private-link incidence in five spatial geometries including odd z periods. These finite controls accompany the analytic proof; they do not verify the full COL-84 continuous probability argument or the remaining effective dynamics.

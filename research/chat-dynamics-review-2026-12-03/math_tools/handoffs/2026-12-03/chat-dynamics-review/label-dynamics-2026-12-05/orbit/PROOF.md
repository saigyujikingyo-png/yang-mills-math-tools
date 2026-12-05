# Source-weighted control of the transported conjugation directions

Work with the ordinary finite Wilson Perron pair \(X,Y\), \(S=X+Y\), and the original observation \(Z_t=tS+B_t\) with \(B_t\sim N(0,tI)\). The spatial torus has side lengths at least four. Let \(W_+=(w(X)+w(Y))/2\) for a real physical source. Write
\[
h(z)=E[W_+\mid Z_t=z],\qquad c=\nabla_z h,\qquad T=\nabla_z^2h,\qquad R(t)=E\|c\|^2.
\]
The proof uses the same \(c,T\) if \(W_+\) is replaced by \(w(X)\), by swap symmetry. Real and imaginary parts give the complex version. Euclidean norms use real quaternion coordinates and imaginary units with length one. All expectations that involve \(c,T\) use the original source and observation.

## 1. A source-specific Ward identity on the full shape posterior

For \(e:v\to u\) set \((D_z \xi)_e=\xi_v z_e-z_e\xi_u\) and let \(V_F\) be the projection onto its range. Gauge invariance of \(h\) implies \(T D_z=D_c\). Let \(L=[S]\) be the full signal orbit, \(u(L)=E[W_+\mid L]\), \(m_L(z)=E[S\mid L,z]\), and \(A_L(z)=\operatorname{Cov}(S\mid L,z)\). Conditional on \(L\), the invariant prior makes \(S\) Haar on the orbit even given \(W_+\). The Gaussian likelihood therefore makes \(E[W_+\mid L,z]=u(L)\), and the conditional Haar orbit law is proportional to \(e^{z\cdot gs}\,dg\).

For a fixed generator \(\xi\) write \(A_\xi q=D_q\xi\) for its skew action and \(X_\xi\) for differentiation of \(q\mapsto \exp(rA_\xi)q\). Orbit integration by parts gives \(E[(A_\xi z)\cdot q\mid L,z]=0\) and
\[
A_\xi m_L
 =E[X_\xi q\mid L,z]
 =E[q ((A_\xi z)\cdot q)\mid L,z]
 =A_L A_\xi z .
\]
Thus \(D_{m_L}=A_L D_z\). With
\[
\mathsf C(z)=E[(u(L)-h(z))A_L(z)\mid z],\qquad \bar A(z)=E[A_L(z)\mid z],
\]
conditional total covariance gives \(c=\operatorname{Cov}(u,m_L\mid z)\), \(D_c=\mathsf C D_z\), and the operator identities
\[
T V_F=\mathsf C V_F,\qquad V_F T=V_F\mathsf C.                 \tag{1}
\]
These include singular strata without an inverse. For any nonnegative matrix \(P\preceq V_F\), conditional Cauchy–Schwarz implies
\[
\|T P^{1/2}\|_{\rm HS}^2
 \le\operatorname{Var}(u\mid z)\,
   \operatorname{tr}\big[P\,E((A_L-\bar A)^2\mid z)\big].       \tag{2}
\]
Indeed \(P\preceq V_F\) puts the range of \(P^{1/2}\) inside \(V_F\). Also \(\operatorname{Var}(u\mid z)\le \operatorname{Var}(W_+\mid z)\). Equation (2) puts small-mode source cost on variations of the orbit covariances, with no shape-mean cross term. By itself it supplies no uniform upper bound on a collective trace.

## 2. A transported conjugation frame on the original observation

Choose a deterministic spanning tree \(\mathcal T\) of the spatial vertex graph. For every observed tree edge of nonzero radius, choose vertex gauge frames \(k_v\) by parallel transport from a fixed root so that \(k_v^{-1}z_e k_u=|z_e|\) for \(e\in\mathcal T\). Tree observations are nonzero almost surely under the Gaussian observation. When they are fixed, all frame changes on the other links are fixed orthogonal linear maps. In these frames let \(K\) be the subgroup with a common rotation at all vertices. Its infinitesimal action on a link is conjugation, so its observation tangent vanishes on tree coordinates and on all real coordinates. Write \(V_K\) for the orthogonal projector onto this tangent space, as an ambient operator. It depends on \(z\) and satisfies \(V_K\preceq V_F\).

Let \(q_e=\operatorname{Im}(k_v^{-1}z_e k_u)\) on the non-tree links, indexed by \(1\le e\le M\) with \(M=2|\Lambda|+1\ge129\). The real entries of these links are held fixed when differentiating \(q\). Put
\[
Q=\sum_{e=1}^M q_e q_e^{\mathsf T},\qquad W=\operatorname{tr}Q,\qquad
\alpha=W-\lambda_1(Q),\qquad D_M=\frac{3M-18}{8}>0 .
\]
Let \(P_{\rm im}\) be projection onto these \(3M\) non-tree imaginary coordinates, expressed in the original orthogonal link coordinates. Then \(P_{\rm im}-V_K\) is an orthogonal projection. The main estimate is
\[
\boxed{\quad
E\|T V_K\|_{\rm HS}^2
 \le \frac{14}{D_M^2}\,E\|T(P_{\rm im}-V_K)\|_{\rm HS}^2
             +\frac{8}{tD_M}R(t).
\quad}                                                        \tag{3}
\]
In particular the derivative price uses directions orthogonal to the conjugation tangent. On a \(4^3\) box, \(8/D_M=64/369<1\), and the coefficient decreases with volume. The same theorem applies to any deterministic vertex frame with no tree conditioning, by taking all links active and \(M=N_\ell\). In that case the global conjugation subgroup in the original coordinates is one permitted choice.

### 2.1 Conjugation geometry and integrability

For a constant imaginary generator \(\xi\) in these frames its variation on a link is \(2\,\xi\times\operatorname{Im} z_e\). Parameterizing the three generators by ordinary \(\mathbb R^3\), the observation Gram on \(K\) is \(4(W I-Q)\). The corresponding trace of the gradient Gram is \(8\sum_{e}|\operatorname{Im}(k_v^{-1}c_e k_u)|^2\), with all links allowed in this sum. The Ward identity therefore gives
\[
\|T V_K\|_{\rm HS}^2\le \frac{2\|c\|^2}{\alpha} .             \tag{4}
\]
All posterior means and derivatives in these formulas are finite at fixed \(t\) and finite volume. The inverse on the right is finite almost surely. One can see this already from the conditionally nonsingular Gaussian law of \(q\) given \(S\) and the observed tree.

Here is an integrability proof with the true source-dependent weight. For \(W>0\) set
\[
\omega_j=|q_j|^2/W,\qquad a_j=q_j/|q_j|,\qquad
R_j=\sum_{i\ne j}|P_{a_j^\perp}q_i|^2.
\]
Choices at null anchors do not affect the integrals. We have
\[
\sum_j\omega_j R_j=W-\operatorname{tr}(Q^2)/W\in[\alpha,2\alpha],
\qquad
\alpha^{-1}\le2\sum_j\omega_j/R_j.                            \tag{5}
\]
The interval follows from \(\lambda_1^2\le\operatorname{tr}(Q^2)\le\lambda_1 W\), and the inverse inequality is Jensen's. Condition on \(S\), the tree observations, \(q_j\) and all axial components of \(q_i\) along \(a_j\). The \(2(M-1)\) remaining transverse coordinates are independent Gaussians with covariance \(tI\) and arbitrary means. The real off-tree coordinates can also be held fixed. For any dimension \(d>2\) and any shifted Gaussian of variance \(tI\),
\[
E\frac{\|f\|^2}{|x|^2}
 \le \frac{4}{(d-2)^2}\left(E\|\nabla f\|_{\rm HS}^2+\frac{d}{2t}E\|f\|^2\right).
                                                               \tag{6}
\]
To prove this, apply the Euclidean Hardy inequality to \(f\sqrt p\), with \(p\) the Gaussian density. Integrating \(\|\nabla(f\sqrt p)\|^2\) gives the bracket on the right minus \(E[\|f\|^2|x-\mu|^2/(4t^2)]\). The Euclidean Hardy constant \(4/(d-2)^2\) follows by integrating \(\operatorname{div}(x/|x|^2)=(d-2)/|x|^2\) and applying Cauchy–Schwarz.

Apply (6) to \(\sqrt{\omega_j}f\) in the transverse coordinates of anchor \(j\). The derivative satisfies
\[
\|\nabla_{\perp,j}\sqrt{\omega_j}\|^2=\omega_j R_j/W^2,\qquad
\sum_j\|\nabla_{\perp,j}\sqrt{\omega_j}\|^2\le 1/W.
\]
Summing the weighted gradient terms loses at most \(2E\|\nabla_q f\|^2+2E\|f\|^2/W\), by the product rule, \(\sum_j\omega_j=1\) and contraction of the coordinate projections. Apply (6) again to the full \(3M\)-dimensional \(q\). More explicitly, with \(d=2(M-1)\), \(d_0=3M\),
\[
E\frac{\|f\|^2}{\alpha}
 \le \frac{8}{(d-2)^2}
 \left[\left(2+\frac{8}{(d_0-2)^2}\right)E\|\nabla_q f\|_{\rm HS}^2+
       \left(\frac d2+\frac{4d_0}{(d_0-2)^2}\right)\frac{E\|f\|^2}{t}\right].
                                                               \tag{7}
\]
This holds for any vector \(f(z)\) with the indicated conditional Gaussian Sobolev bounds, after integration in the variables held fixed. In particular it holds for \(f=c\); posterior derivatives of a finite-volume \(L^2\) source are bounded by an exponential in \(|z|\) at fixed precision, by the likelihood formula with bounded \(S\). There is no independence assumption between \(c\) and either denominator.

### 2.2 A horizontal vector field in the conditional observation law

The original observation density is proportional to
\[
\exp(-|z|^2/(2t))\Psi_t(z),\qquad
\Psi_t(z)=E\exp(z\cdot S-t|S|^2/2).
\]
The function \(\log\Psi_t\) is convex and invariant under the full gauge group. Given the observed tree and the real off-tree coordinates, the density on \(q\) is proportional to \(\exp(-W/(2t))\Psi_t(z(q))\). The frame is fixed in this conditional density. Common conjugation in the transported frame fixes the given tree and real coordinates, so \(\log\Psi_t(z(q))\) is still invariant under a common rotation of the \(q_e\).

Where \(r=\alpha/W<1/4\), let \(a\) be a leading unit eigenvector of \(Q\) and \(U_e=P_{a^\perp}q_e\). The projection \(aa^{\mathsf T}\) is smooth there and independent of the sign of \(a\). Then
\[
\nabla\alpha=2U,\quad |U|^2=\alpha,\quad U\cdot q=\alpha,\quad
\operatorname{div}U
 =2M-\sum_{j=2}^3\frac{\lambda_1+\lambda_j}{\lambda_1-\lambda_j}
 \ \ge 2M-4 .                                                \tag{8}
\]
For the divergence, the second variation of the simple eigenvalue in a coordinate direction \(q_{e,k}\) is
\[
2(a\cdot e_k)^2+
 2\sum_{j=2}^3
 \frac{|a_j^{\mathsf T}(e_k q_e^{\mathsf T}+q_e e_k^{\mathsf T})a|^2}
      {\lambda_1-\lambda_j}.
\]
On summing over \(e,k\), the squared numerator for each \(j\) sums to \(\lambda_1+\lambda_j\). Subtract half this Laplacian of \(\lambda_1\) from half the Laplacian of \(W\). The lower bound follows since \(r<1/4\) gives \(\lambda_1\ge3W/4\) and \(\lambda_j\le W/4\).

Both \(q\) and \(U\) are orthogonal to the conjugation tangent. For \(q\) this follows link by link. For \(U\), the cross product sum vanishes since \(\sum_e(a\cdot q_e)U_e=Qa-\lambda_1 a=0\). Define the piecewise linear function \(\chi(r)\) to be one on \(r\le1/8\), zero on \(r\ge1/4\), and linear in between, and the ambient off-tree imaginary vector field
\[
\mathcal X=\chi(r)U/\alpha+q/W .
\]
The first term is set to zero where \(\chi=0\). It follows that \(\mathcal X\) lies in \(\operatorname{ran}(P_{\rm im}-V_K)\), and
\[
|\mathcal X|^2\le\frac{7}{4\alpha},\qquad
0\le q\cdot\mathcal X=1+\chi\le2,\qquad
\operatorname{div}\mathcal X\ge D_M/\alpha .                   \tag{9}
\]
For the norm use \(U\cdot q=\alpha\) and \(r\le1/4\) where \(\chi\ne0\). For the divergence, \((U/\alpha)\cdot\nabla r=2(1-r)/W\). The derivative of the cutoff costs at most \(16/W\). The term \(\chi\,\operatorname{div}(U/\alpha)\) is at least \(\chi(2M-6)/\alpha\), and \(\operatorname{div}(q/W)=(3M-2)/W\). On \(r\le1/8\) the cutoff derivative vanishes and \(2M-6\ge D_M\). On \(r>1/8\) the sum is at least \((3M-18)/W\ge D_M/\alpha\).

The likelihood derivative along \(\mathcal X\) is nonnegative. Along \(sq\), invariance under all common rotations forces the gradient at \(q=0\) to vanish, and convexity gives the sign at \(s=1\). For the \(U\) term at any fixed \(q\) with \(\chi\ne0\), split \(q_e=(a\cdot q_e)a+U_e\). Rotation by \(\pi\) about \(a\) leaves the first term fixed and negates the second. Thus the likelihood logarithm along this affine line is even and convex, and its derivative in the \(U\) direction has the required sign. Consequently for the actual conditional observation density \(p(q)\),
\[
\mathcal X\cdot\nabla_q\log p\ge-2/t .                         \tag{10}
\]
This argument applies to the conditional observation density, with the hidden signal integrated out. It does not assert evenness of a Gaussian with fixed arbitrary hidden mean.

### 2.3 Integration with the actual gradient

Set \(I=E[\|c\|^2/\alpha]\) and \(J=E\|T(P_{\rm im}-V_K)\|_{\rm HS}^2\). Apply divergence integration by parts on the conditional \(q\) density to \(\|c\|^2\mathcal X\). This is justified by a cutoff in \(\alpha/\epsilon\) vanishing below one and equal to one above two, and a cutoff at \(\|q\|\sim R_0\). For the first cutoff, \(|\mathcal X|\,|\nabla\alpha|\le\sqrt7\) almost everywhere. Its boundary term is bounded by a constant times \(E[\|c\|^2/\alpha\,{\bf1}_{\epsilon<\alpha<2\epsilon}]\), which vanishes by (7). For the second cutoff, \(q\cdot\mathcal X\le2\) bounds its derivative contribution by \(O(R_0^{-2})E\|c\|^2\). The cutoff in (9) is Lipschitz and the field has no jump at its two breakpoints, so its weak divergence is the stated piecewise divergence. Where the top eigenvalue is not simple the first term is identically zero in its support complement. Gaussian tails and (7) also give integrability of the retained terms.

With those cutoffs removed, (9)–(10) give
\[
D_M I\le -2E\langle c,T\mathcal X\rangle +2R(t)/t
       \le\sqrt7\,\sqrt{I J}+2R(t)/t .
\]
The derivative in this expression is \(T\mathcal X\) in original coordinates because the tree frame is fixed throughout the conditional differentiation. In particular it uses the stated horizontal projection in \(J\). Young's inequality gives \(I\le 7J/D_M^2+4R(t)/(tD_M)\). Combining with (4) proves (3).

## 3. What remains after removing the conjugation block

At each fixed observation, let \(\mathfrak k\) be the gauge algebra of constants in the transported tree frame, and let
\[
B=(I-V_K)D_z\big|_{\mathfrak k^\perp},\qquad V_\perp=\operatorname{Proj}(\operatorname{ran} B).
\]
The full vertical projection splits exactly as \(V_F=V_K+V_\perp\) with orthogonal ranges. Since \(V_K\) vanishes on tree rows,
\[
B^*B\succeq F_{\mathcal T}\big|_{\mathfrak k^\perp},
\qquad
\langle \xi,F_{\mathcal T}\xi\rangle
  =\sum_{e:v\to u\in\mathcal T}|z_e|^2|\xi_v-\xi_u|^2           \tag{11}
\]
in the transported gauge coordinates. The right-hand side is strictly positive on \(\mathfrak k^\perp\) if the tree radii are nonzero. Thus the residual projection requires no holonomy lower bound. In exact terms, with \(E_\perp=(D_c-T V_KD_z)|_{\mathfrak k^\perp}\),
\[
\|T V_\perp\|_{\rm HS}^2
 =\operatorname{tr}\big[E_\perp(B^*B)^{-1}E_\perp^*\big]
 \le\sum_{e\in\mathcal T}\sum_{a=1}^3
      \frac{\|E_\perp\,\eta_{e,a}\|^2}{|z_e|^2}.              \tag{12}
\]
Here \(\eta_{e,a}\) is the centered step function equal to an imaginary basis vector on one component of the tree cut at \(e\), and zero on the other, before subtracting its vertex average. Signs can be chosen either way. Its tree incidence is a unit basis vector up to sign. The tree incidence map from mean-zero vectors is simply invertible, which yields the inverse decomposition in (12). The remaining term uses tree radii and cut sizes, and retains the exact cross correction \(T V_KD_z\). No volume-uniform control of this term follows from (3).

With \(V_+(t)=E\operatorname{Var}(W_+\mid Z_t)\) and \(\Delta_{\rm full}=E[c^*\bar A c]\), the full orbit decomposition gives \(E[c^* C_t c]\ge \Delta_{\rm full}+R^2/V_+\), as in the previous proof. For \(g=R/V_+\), (3) consequently gives
\[
g'+g^2-\frac{8g}{tD_M}
 \le \frac{E\|T(I-V_K)\|_{\rm HS}^2+
            14D_M^{-2} E\|T(P_{\rm im}-V_K)\|_{\rm HS}^2-
            2\Delta_{\rm full}}{V_+}.                        \tag{13}
\]
Thus the conjugation block has \(O(M^{-2})\) tensor cost and an \(O(M^{-1})/t\) coefficient on the actual source derivative. At fixed finite box the initial behavior \(g(t)=O(t)\) allows an integrating factor with this coefficient below one. A uniform weak-coupling bound on the remaining signed numerator is still required.

For the previous all-real fixed support shape and the lifted global directions, take the deterministic identity frame and use all links in (3). Its conjugation tangent is exactly the three-dimensional subspace \(D_b(\{\xi:\xi\text{ constant}\})\) at the earlier noisy observation. The prior pointwise obstruction remains valid for its deterministic probe. Equation (3) instead pays the full subgroup block in the true averaged law for one globally invariant actual predictor.


The \(M^{-1}\) scale in the \(R/t\) coefficient can already be detected in actual Wilson initial data for the deterministic identity frame. In the previous finite-volume expansion let \(T_0=\operatorname{diag}_e(a_e I_4)\), with a centered incident-plaquette source giving \(T_0\ne0\) at sufficiently small positive bare coupling. The expansion gives \(T_t\to T_0\) in \(L^2\), \(Z_t/\sqrt t\to G\) with ambient standard Gaussian \(G\), and \(R(t)/t\to\|T_0\|_{\rm HS}^2\). The deterministic-frame conjugation projection is scale invariant and continuous wherever \(W I-Q\) is invertible, which holds for \(G\) almost surely. It has rank three and its diagonal link-block traces have the same expectation by Gaussian permutation invariance. With \(M=N_\ell\),
\[
\lim_{t\downarrow0}E\|T_t V_K(Z_t)\|_{\rm HS}^2
   =\frac{3}{4M}\|T_0\|_{\rm HS}^2 .
\]
In particular when the Hessian price remains of order \(M^{-2}\), the other coefficient in a version of (3) valid down to zero precision cannot be \(o(M^{-1})\) uniformly over the true finite-volume family and sources. The small-coupling choice here may depend on the box.

## 4. A finite-block forest variant

For a deterministic partition into connected vertex blocks, use a tree in each block and the subgroup \(K_{\mathcal F}\) of independently constant rotations in the transported block frames. For each block \(B_0\) let \(U_{B_0}\) be its internal non-tree links and \(E_{B_0}\) all links touching the block. Let \(M_{B_0}=|U_{B_0}|\) and assume \(M_{B_0}\ge m>2\). On the internal off-tree imaginary coordinates form \(\alpha_{B_0}\) as in §2. The Gram of \(K_{\mathcal F}\) is bounded below by the block diagonal matrix of the internal conjugation Grams \(4(W_{B_0}I-Q_{B_0})\). Cross-block rows add a positive semidefinite Gram. The trace of the source-gradient Gram contributed by the three generators of a block is at most \(8\|c_{E_{B_0}}\|^2\): internal rows have the conjugation formula and a boundary row has at most \(3|c_e|^2\). Hence
\[
\|T V_{K_{\mathcal F}}\|^2\le2\sum_{B_0}\|c_{E_{B_0}}\|^2/\alpha_{B_0}.
\]
Apply the shifted-Gaussian anchor estimate (7) conditionally on the hidden signal and forest observations. The smallest permitted \(m\) gives valid larger derivative and norm coefficients \(a_m,b_m\), where \(a_M=16(2+8/(3M-2)^2)/(2M-4)^2\) and \(b_M=16(M-1+12M/(3M-2)^2)/(2M-4)^2\). This gives
\[
E\|T V_{K_{\mathcal F}}\|^2
 \le a_m E\sum_{B_0}\sum_{e\in E_{B_0},\,f\in U_{B_0}}\|T_{ef}\|_{\rm HS}^2
             +\frac{2b_m}{t}R(t).                            \tag{14}
\]
The functions of \(M\) in these expressions decrease for \(M>2\), by their displayed rational factors. Each input link \(f\) belongs to at most one internal set, and each output link appears in at most two \(E_{B_0}\). There is no volume factor. For example a cube of side \(\ell\) with its ordinary internal edges has \(2\ell^3-3\ell^2+1\) internal non-tree links. Formula (11) applies with the forest metric on the complement of blockwise constants, and (12) uses cut vectors in those blocks. The anchor proof also permits frames chosen from the hidden shape or from exterior observations, conditional on the hidden signal and the frame-defining observations, if the active internal Gaussian coordinates are untouched by that choice. The horizontal-field proof of (3) requires the corresponding conditional observation symmetry and is used only in §2.

## 5. Reproduction and remaining scope

Run **python3 check.py** to regenerate **CHECKS.json**. The tests check the anchor polynomial identity, eigenvalue divergence and horizontal vector field, and the transported tree Gram and projector on a \(4^3\) torus. These are deterministic controls. No Wilson chain or continuum estimate is used. The analytical estimates use the actual observation law, and neither (12) nor (13) has a supplied uniform weak-coupling upper bound.

# Finite-precision full gauge orbit covariance

We work on the finite ordinary \(\mathrm{SU}(2)\) spatial Wilson torus with side lengths at least four. Let \(S=X+Y\) for the stationary Wilson Perron pair and \(Z_t=tS+B_t\) for independent \(B_t\sim N(0,tI)\). The identities use the actual full posterior for all \(t>0\) and all bare couplings. In the transfer comparison the terminal precision is \(t=\beta\). Constants in the local estimate do not grow with volume.

For a real physical source write \(h(z)=E[w(X)\mid z]\), \(c=\nabla h(z)\), \(T=\nabla^2 h(z)\), \(D_y\xi=(\xi_v y_e-y_e\xi_u)_{e:v\to u}\), and \(F_y=D_y^*D_y\). Invariance gives \(D_z^*c=0\) and \(T D_z=D_c\). Write \(V_y\) for the orthogonal projection onto \(\operatorname{ran}D_y\). For complex \(w\), use both real components and add their squared forms.

## 1. Actual posterior and orbit scores

The simultaneous gauge action on the hidden history preserves its Wilson law. Conditional on the full orbit label \([S]\), the law of \(S\) is Haar on that orbit. Indeed, inserting the Haar average into a bounded test preserves its joint expectation against any bounded function of \([S]\), and the averaged test depends only on \([S]\). The likelihood \(e^{z\cdot S-t|S|^2/2}\) therefore gives, on any representative \(s\) of a shape, the law
\[
q=gs,\qquad d\nu_{s,z}(g)=\frac{e^{\phi(g)}}{\int e^\phi\,dg}dg,\qquad \phi(g)=z\cdot q.
\]
All conditional moments below are independent of the representative. This formulation includes singular orbits. Let \(m=E_{\nu_{s,z}}q\), \(A_s(z)=\operatorname{Cov}_{\nu_{s,z}}(q)\), and
\[
\Delta_{\rm orb}(t)=E_{Z_t}E_{[S]\mid Z_t}\,c(Z_t)^*A_s(Z_t)c(Z_t).
\]
The law of total covariance gives \(E[c^*C_t c]\ge\Delta_{\rm orb}(t)\). The vector \(c\) stays fixed with \(z\) in every inner expectation.

The full orbit label is a function of the even-subgroup orbit label. Applying conditional total covariance through these two labels gives \(\bar A_{\rm full}(z)\succeq\bar A_{\rm even}(z)\) for the corresponding conditional averages. This uses actual shape probabilities after observing \(z\).

For the swap source \(W_+=(w(X)+w(Y))/2\), Haar averaging with a bounded function of \(W_+\) shows that \(S\) is conditionally Haar on its full orbit even given \(W_+\). Thus \(W_+\) and \(Z_t\) are conditionally independent given \([S]\). Set \(u=E[W_+\mid[S]]\), \(b=E[S\mid[S],Z_t]\) and \(V_+(t)=E\operatorname{Var}(W_+\mid Z_t)\). Swap symmetry gives the same \(h,c,T\) as for \(w(X)\). Total covariance gives \(c(z)=\operatorname{Cov}(u,b\mid z)\) and \(C_t(z)=\bar A_{\rm full}(z)+\operatorname{Cov}(b\mid z)\). In particular
\[
\|c(z)\|^4
 \le\operatorname{Var}(u\mid z)\,
                 c(z)^*\operatorname{Cov}(b\mid z)c(z)
 \le\operatorname{Var}(W_+\mid z)\,
                 c(z)^*\operatorname{Cov}(b\mid z)c(z).
\]
Conditional and then unconditional Cauchy–Schwarz therefore give \(E[c^*C_t c]\ge\Delta_{\rm orb}(t)+R(t)^2/V_+(t)\), where \(R(t)=E\|c\|^2\) and \(V_+(t)>0\). With \(g=R/V_+\), the original differentiation identities \(V_+'=-R\) and \(R'=E\|T\|^2-2E[c^*C_t c]\) imply
\[
g'+g^2\le\frac{E\|T\|_{\rm HS}^2-2\Delta_{\rm orb}(t)}{V_+(t)}.
\]
The lower bound on orbital drift thus keeps the same signed Riccati denominator. In (7) the appearance of \(T_{ee}\) once per link costs a diagonal subset of the original mixed tensor. Applying a sparse or collective upper estimate to that cost still requires its own source-relative bound.

Index the gauge algebra by a vertex and one of three orthonormal imaginary quaternions. The real skew operator \(A_i\) denotes its infinitesimal action on links, while \(X_i f(g)=\left.\partial_r f(\exp(r i)g)\right|_{r=0}\). Thus the order on a linear observable is
\[
X_{i_1}\cdots X_{i_k}(b\cdot q)=b\cdot A_{i_k}\cdots A_{i_1}q .
\]
For a gauge vector \(a\) and a symmetric real gauge matrix \(M\), write \(X_a=\sum a_i X_i\), \(X_M=\sum M_{ij}X_iX_j\), and define
\[
S_a=-X_a\phi,\qquad
G_M=e^{-\phi}X_Me^\phi
     =\sum M_{ij}\bigl[X_iX_j\phi+(X_i\phi)(X_j\phi)\bigr].
\]
Haar integration makes \(X_i\) skew adjoint and \(X_M\) self-adjoint. Consequently both scores are centered, and for \(f=c\cdot q\) their exact cross moments are
\[
E[f S_a]=a^{\mathsf T}D_m^*c,\qquad
E[f G_M]=-\langle M,\operatorname{sym}(D_m^*D_c)\rangle_{\rm HS}.
\tag{1}
\]
The first equalities before evaluating the linear observable are \(E[fS_a]=E[X_af]\) and \(E[fG_M]=E[X_M f]\).

Take any finite list of scores of both orders. Let \(G\) denote the Gram matrix of these centered functions, and let \(r\) be their vector of cross moments in (1). Projection of \(f-Ef\) onto their span yields
\[
c^*A_s(z)c\ \ge\ r^{\mathsf T} G^\dagger r .
\tag{2}
\]
In particular the bound from one score is its squared cross moment divided by its second moment, with zero used when the score vanishes. The pseudoinverse follows because \(r\) annihilates the Gram kernel. One may choose scores measurably from \((z,[s],c)\) in a pointwise application of (2).

### Gram entries use derivatives of one link at a time

Let \(K_{ik}=-X_iX_k\phi\), whose matrix need not be symmetric pointwise. All expectations in the following formulas are under \(\nu_{s,z}\):
\[
\begin{aligned}
E[S_a S_b]&=-E[X_a X_b\phi],\\
E[S_a G_N]&=\sum_{kl}N_{kl}\,E[(X_a X_k X_l-2X_l X_a X_k)\phi],\\
E[G_M G_N]&=2E\,\operatorname{tr}(M K N K^{\mathsf T})
           +\sum_{ijkl}M_{ij}N_{kl}\,
                  E[(X_iX_jX_kX_l-2X_lX_iX_jX_k)\phi].
\end{aligned}
\tag{3}
\]
For the second identity start with \(E[X_aG_N]\) and use \(E[(X_l\phi)Y]=-E[X_lY]\) on the differentiated products. For the third, start with \(E[X_MG_N]\). The two terms with a single derivative on each of \(X_k\phi,X_l\phi\) give \(2\sum M_{ij}N_{kl}E[K_{ik}K_{jl}]\). The two other product terms give \(-2E[X_lX_iX_jX_k\phi]\) after symmetry of \(N\). This keeps the order of every derivative. In particular \(2\operatorname{tr}(M K N K^{\mathsf T})\) need not be nonnegative by itself.

For each third or fourth derivative of \(\phi\), each of its link contributions vanishes unless all the participating vertices are endpoints of that same link. Its mean is a linear function of \(m_e\). The first term in the third line of (3) uses only orbit second moments, each tested by two local quadratic derivative factors of \(\phi\). Thus (2) can use signed Gram cross entries without third or fourth moments of the signal. The positivity in (2) comes from the actual score Gram.

## 2. A finite-precision estimate with no global inverse

For each link and vertex set
\[
b_e=|z_e||s_e|,\qquad d_v=\sum_{e\ni v}b_e .
\]
For every \(z,s,c\), including singular shapes,
\[
c^*A_s(z)c
 \ge 8\sum_{e:v\to u}
      \frac{|m_e|^2|c_e|^2}{16d_v d_u+108 b_e},
\tag{4}
\]
where an entry with zero denominator is zero.

To prove it, use a symmetric \(M\) whose only blocks are its off-diagonal \(3\)-by-\(3\) blocks \(M_e=M_{vu}\) and their transposes on links. The lattice has no loop or parallel edges under the side-length assumption. Infinitesimal left or right multiplication by a vector of imaginary quaternions on a link has norm equal to the length of the vector. Thus the \(v,v\) block of \(K\) has operator norm at most \(d_v\) and the \(v,u\) block has operator norm at most \(b_e\) for neighbours. All other blocks are zero. The symmetric nonnegative scalar majorant with diagonal \(d_v\) and off-diagonal \(b_e\) has row sums \(2d_v\). Set \(L_v=2d_v I_3\). Its normalization by the scalar row sums has norm at most one, by Cauchy–Schwarz on every row followed by summation, using symmetry. Applying this to block vector norms gives \(\|L^{\dagger/2}K L^{\dagger/2}\|_{\rm op}\le1\). The zero rows and columns of \(L\) also vanish in \(K\). The quadratic term of (3) for \(M=N\) is therefore at most
\[
2\|L^{1/2}ML^{1/2}\|_{\rm HS}^2
 =16\sum_{e:v\to u}d_v d_u \|M_e\|_{\rm HS}^2 .
\]
The fourth-derivative term uses only the pair of blocks on the same link. For that link its absolute value is at most \(3b_e(2\sum_{ab}|(M_e)_{ab}|)^2\le108b_e\|M_e\|_{\rm HS}^2\). These estimates give a diagonal upper bound on the score variance, even when scores on different links are correlated.

For \(B=D_m^*D_c\) and a link \(e:v\to u\), the \(v,u\) block of \(B\) equals the transpose of its \(u,v\) block since the distinct vertex generators commute. If \(m_e\ne0\), put \(c_e=a m_e\) for the quaternion \(a=a_0+\mathbf a\). In the imaginary coordinate frames the block is, up to sign, \(|m_e|^2(a_0 I_3+[\mathbf a]_\times)\operatorname{Ad}(m_e/|m_e|)\), where \([\mathbf a]_\times b=\mathbf a\times b\). Indeed its entries are \(-\langle i m_e,c_e j\rangle\) for imaginary unit basis vectors \(i,j\). It follows that
\[
\|B_{vu}\|_{\rm HS}^2=|m_e|^4(3a_0^2+2|\mathbf a|^2)
 \ge 2|m_e|^2|c_e|^2 .
\]
Equation (1) gives response \(-2\sum_e\langle M_e,B_{vu}\rangle_{\rm HS}\). If a denominator \(16d_vd_u+108b_e\) is zero, the score bound for a test supported on \(e\) forces \(B_{vu}=0\). Otherwise use \(M_e=B_{vu}/(16d_vd_u+108 b_e)\) simultaneously. Applying the one-score case of (2) and the diagonal Gram bound gives (4).

### Averaging with the actual source-dependent weight

Let \(y=z/t\), \(\kappa_v=1+\sum_{f\ni v}|y_f|^2\), \(\omega_e=1/(\kappa_v\kappa_u)\), and \(L(t)=384+216/t\). Degrees are six and \(|s_e|\le2\), so \(d_v\le 2t\sqrt{6\kappa_v}\) and \(16d_vd_u+108b_e\le t^2 L(t)/\omega_e\). Averaging (4) over true shapes yields
\[
t^2\Delta_{\rm orb}(t)\ \ge\
 \frac{8}{L(t)}E\sum_e \omega_e |c_e|^2 E_{[S]\mid Z_t}|m_e|^2 .
\tag{5}
\]
In (5), \(|m_e|^2\ge |y_e|^2/2-E_{\nu_{s,z}}|q_e-y_e|^2\). After averaging shapes the last term becomes \(E[|B_{t,e}/t|^2\mid Z_t]\), preserving the factor \(\omega_e|c_e|^2\). For any differentiable vector \(J(z)\) with the indicated finite moments, the true conditional Gaussian integration by parts at fixed \(S\) gives
\[
E|J(Z_t)|^2 |B_{t,e}/t|^2
 \le \frac8t E|J(Z_t)|^2+4 E\|\nabla_{z_e}J(Z_t)\|_{\rm HS}^2.
\tag{6}
\]
Indeed \(E[|J|^2|B_{t,e}|^2]=4t E|J|^2+2tE[\langle J,(\nabla_{z_e}J)B_{t,e}\rangle]\), and the last term is at most half the left-hand side plus \(2t^2E\|\nabla_{z_e}J\|_{\rm HS}^2\). Take \(J=\sqrt{\omega_e}c_e\). Since \(|y_e|(\kappa_v^{-1}+\kappa_u^{-1})\le1\), the product rule gives
\[
\|\nabla_{z_e}J\|_{\rm HS}^2
 \le 2\omega_e\|T_{ee}\|_{\rm HS}^2+2t^{-2}|J|^2.
\]
Finite-volume posterior derivatives have the required Gaussian integrability since \(S\) is bounded and \(w\in L^2\). Combining these inequalities gives the true-source estimate
\[
t^2\Delta_{\rm orb}(t)\ \ge\
 \frac{8}{L(t)}E\sum_e\omega_e
 \left[\left(\frac{|y_e|^2}{2}-\frac8t-\frac8{t^2}\right)|c_e|^2
               -8\|T_{ee}\|_{\rm HS}^2\right].
\tag{7}
\]
This uses only a diagonal Hessian cost and local observation weights. The bound is valid even when the weight \(c_e(z)\) concentrates on atypical noise. It is a signed lower bound and may be weaker than zero.

## 3. Regularized comparison with the full Ward block

For a given \(\delta>0\) set \(H=F_y+\delta I\), \(P=H^{-1/2}F_yH^{-1/2}\) and \(V_\delta=D_yH^{-1}D_y^*\). Write
\[
B(q)=H^{-1/2}\operatorname{sym}(D_q^*D_c)H^{-1/2},\qquad
E(q)=t^{-1}H^{-1/2}K(q)H^{-1/2}-P,\qquad M=B(y).
\]
These objects depend on \(s,z,c,\delta\) only as indicated. In particular \(K(y)=tF_y\) by skew adjointness and \(z=ty\), with \(K(q)\) extended linearly in \(q\). The Ward identity implies \(D_y^*D_c=tD_y^*TD_y\), so
\[
N=\|M\|_{\rm HS}^2=t^2\|V_\delta^{1/2}T V_\delta^{1/2}\|_{\rm HS}^2.
\tag{8}
\]
For the equality, \(D_yH^{-1/2}\) has left Gram matrix \(V_\delta\), and trace cyclicity equates the squared Hilbert–Schmidt norms.

For \(N>0\), define the mean response deficit, directional frame error and explicit fourth-derivative cost by
\[
\begin{aligned}
\epsilon_s&=\big[1-\langle M,B(m)\rangle_{\rm HS}/N\big]_+,\\
\gamma_s&=\frac{E_{\nu_{s,z}}[\|ME(q)\|_{\rm HS}^2+\|E(q)M\|_{\rm HS}^2]}{2N},\\
u_s&=\frac{54}{t^2N}\sum_e b_e\|
           (H^{-1/2}M H^{-1/2})_{I_e,I_e}\|_{\rm HS}^2,
 \qquad I_e=\{\hbox{six gauge coordinates at the endpoints of }e\}.
\end{aligned}
\]
Here \([\,\cdot\,]_+\) denotes positive part. Testing with \(t^{-1}G_{H^{-1/2}M H^{-1/2}}\) gives
\[
2t^2\,c^*A_s(z)c \ \ge\
 N\,\frac{(1-\epsilon_s)_+^2}{1+2\sqrt{\gamma_s}+\gamma_s+u_s}.
\tag{9}
\]
The right-hand side is zero for \(N=0\). To verify the denominator, the fourth term of (3) is bounded in absolute value by \(108\sum_e b_e\|(H^{-1/2}M H^{-1/2})_{I_e,I_e}\|_{\rm HS}^2\) before dividing by \(t^2\). This uses \(\sum_{ij\in I_e}|Q_{ij}|\le 6\|Q_{I_e,I_e}\|_{\rm HS}\). The quadratic term after whitening has the integrand \(2\operatorname{tr}(M(P+E)M(P+E)^{\mathsf T})\). Its pure \(P\) term is at most \(2N\) since \(0\preceq P\preceq I\). The two cross terms are equal, and each without the overall factor two has absolute value at most
\(\|M\|_{\rm HS}\min(\|ME\|_{\rm HS},\|EM\|_{\rm HS})\) by cyclicity and transposition. The term quadratic in \(E\) has absolute value at most \((\|ME\|_{\rm HS}^2+\|EM\|_{\rm HS}^2)/2\). The response in (1) is \(-t^{-1}\langle M,B(m)\rangle_{\rm HS}\). These estimates prove (9) by (2).

In particular averaging (9) pays the regularized vertical-to-vertical Ward term with a precise signed residual. Put \(J_\delta=\|V_\delta^{1/2}T V_\delta^{1/2}\|_{\rm HS}^2\). Since \(1-(1-\epsilon)_+^2/(1+\eta)\le\min(1,2\epsilon+\eta)\) for \(\epsilon,\eta\ge0\), the result is
\[
E\|T V_y\|_{\rm HS}^2-2\Delta_{\rm orb}(t)
\le E\!\left[\|T V_y\|_{\rm HS}^2-J_\delta
       +J_\delta E_{[S]\mid Z_t}\min(1,2\epsilon_s+2\sqrt{\gamma_s}+\gamma_s+u_s)\right].
\tag{10}
\]
The first difference on the right contains both the horizontal-output term and the regularization loss. Both are nonnegative because \(V_\delta\preceq V_y\) and \(V_\delta,V_y\) commute. No global inverse appears even at singular \(F_y\) for \(\delta>0\). The choice \(\delta=0\) is also allowed wherever \(F_y\) is invertible. Bounds on the actual weighted residual in (10) would still require keeping the real posterior source and geometry together.

The regularized Ward block itself has a local deterministic lower comparison. Put \(\ell_v=\delta+2\sum_{e\ni v}|y_e|^2\) and \(\mathcal L=\operatorname{diag}(\ell_v I_3)\). The quadratic form \(H\preceq\mathcal L\) follows by estimating each edge difference by twice its two endpoint squares. Thus \(\mathcal L^{-1/2}H^{1/2}\) is a contraction. Apply the quaternion off-diagonal identity of §2 to \(D_y^*D_c\) and use (8) to obtain
\[
t^2 J_\delta\ge
 \|\mathcal L^{-1/2} D_y^*D_c\,\mathcal L^{-1/2}\|_{\rm HS}^2
 \ge 4\sum_{e:v\to u}\frac{|y_e|^2|c_e|^2}{\ell_v\ell_u}.
\tag{11}
\]
Equations (4) and (7) are genuine local lower bounds even without (11). The direction of (11) does not bound the full Ward block above by local mass.

## 4. Precision checks and an obstruction in the mixed block

**Fixed regular shape.** Let \(z=ts+\sqrt{t}\,b_t\) with bounded \(b_t\), \(D_z^*c_t=0\) and bounded \(c_t\). If \(F_s>0\), the fixed-shape chart argument in the previous packet gives \(E_{\nu_{s,z}}|q-s|^2=O_s(t^{-1})\), uniformly for this bounded noise. Consequently \(E_{\nu_{s,z}}|q-y|^2=O_s(t^{-1})\) and \(F_y^{-1}\) stays bounded. In (9) take \(\delta=0\). The directional frame error tends to zero because \(K(q)/t-K(y)/t\) is linear in \(q-y\) with bounded finite-dimensional coefficients; the quartic cost is \(O_s(t^{-1})\). Also \(B(m)-B(y)\to0\). Along any convergent subsequence of \((b_t,c_t)\) on which \(N\) limits to a positive value, \(\epsilon_s\to0\); where \(N\to0\) the claimed liminf is immediate from nonnegativity. This reproduces the finite-volume noisy lower limit of the prior packet. For aligned \(z=ts\), its matching limiting upper value follows from the centered quadratic Gaussian variance in that packet. The strict matching coefficient here comes from the second score Gram leading coefficient two.

**Initial precision in the true Wilson model.** Let \(T_0=\operatorname{diag}_e(a_e I_4)\), where \(a_e=\frac14E[w(X)|S_e|^2]\) for a centered source. As proved in the preceding gauge packet, along \(Z_t=\sqrt{t}G+tS\) one has \(c_t/\sqrt{t}\to T_0G\) and \(T_t\to T_0\) in \(L^2\) at fixed volume, with \(G\) a standard ambient Gaussian. At zero field the conditional orbit mean is zero for every shape by rotating one endpoint of each link. The posterior orbit-averaged covariance therefore tends, as \((t,z)\to(0,0)\), to \(C_0=\operatorname{diag}_e(E|S_e|^2 I_4/4)\). Bounded \(S\) gives continuity by dominated convergence and a uniform fixed-volume bound. Distinct link blocks vanish by gauge-center signs, and each same-link block is isotropic by endpoint rotations. Hence
\[
\lim_{t\downarrow0}\frac{\Delta_{\rm orb}(t)}t
 =E[(T_0G)^* C_0(T_0G)]
 =\sum_e a_e^2\,E|S_e|^2.
\]
The cubic full Ward tensor tends to \(\|T_0\|_{\rm HS}^2/4\) by the previous result. Its centered incident-plaquette source at sufficiently small true positive \(\beta\) has \(T_0\ne0\). Thus the actual orbital drift has order \(t\), while the initial Ward term stays positive. No finite-field score bound resolves this discrepancy by full initial compensation.

**Mixed output.** Fix an edge \(e\) and a Wilson support shape \(s\) with \(s_e=0\) whose remaining nonzero links give \(D_s\) full column rank. Such shapes exist on the cubic torus. Choose the links other than \(e\) to have nonzero modulus. Assign noncommuting imaginary holonomies on two edge-disjoint plaquettes based at a common vertex, both avoiding \(e\), by giving one edge of each its chosen unit quaternion and all other edges identity. The connected graph with \(e\) deleted transports any parallel vector from that base vertex, where two nonparallel rotation axes force a zero vector. The signal is in Wilson pair support since any single-link quaternion of norm at most two is a sum of two unit quaternions. The Wilson pair density is positive there in the support sense.

Take \(c\ne0\) supported on \(e\). It is horizontal at \(s\), and \(c\cdot gs=0\) throughout the orbit, so \(c^*A_s(z)c=0\) at all \(z\). In contrast \(D_c\ne0\) is supported on \(e\), and \(\operatorname{ran}D_s\) vanishes there. Thus \(V_sD_c=0\) and \(\|(I-V_s)D_cF_s^{-1/2}\|_{\rm HS}^2>0\). Replace \(s_e\) by \(\varepsilon c_e/|c_e|\) to obtain full-rank nearby shapes with all radii positive and the same horizontal \(c\). The aligned high-precision limiting compensation divided by the full vertical-input Ward target tends to zero as \(\varepsilon\to0\), by continuity of the Ward matrices and the previous fixed-shape variance result. This statement concerns deterministic horizontal directions at full-support shapes. It does not assert that a particular actual Wilson source realizes those directions or that the between-shape covariance fails to pay them.

**Failure of the noisy full frame at a fixed singular support shape.** On the \(4^3\) periodic box, take \(s_e=1\) on every link. Take \(b_e=i\) on the direction-one links, \(b_e=j\) on the direction-two links and \(b_e=0\) otherwise. Put \(z_t=ts+\sqrt t\,b\) and \(c=b\). The divergence of this quaternion field vanishes because opposite incidence in each fixed direction has the same coefficient. Thus \(D_s^*b=0\), and \(D_b^*b=0\) by skew adjointness. The observation-horizontal condition \(D_{z_t}^*c=0\) holds exactly. For \(t>1\), the periodically winding holonomies in the first and second coordinate directions have nonzero imaginary parts along \(i,j\), respectively. Indeed their unit link factors have angle \(\theta=\arctan(t^{-1/2})\) and \(0<4\theta<\pi\). An infinitesimally parallel gauge vector must commute with both holonomies and hence vanishes by connectedness. Therefore \(F_{z_t}\) has full rank.

For the three-dimensional space of constant gauge parameters \(\xi\), \(D_s\xi=0\) and \(D_b\xi\) is injective because a common imaginary vector cannot commute with both \(i\) and \(j\). The Ward map on \(\operatorname{ran}D_{z_t}\) is the unique linear map defined by \(D_{z_t}\xi\mapsto D_c\xi\). On the three-dimensional subspace \(D_b(\{\xi:\xi \text{ constant}\})\) it acts by \(t^{-1/2}\) and has vertical output. Thus
\[
\|V_{z_t}D_c F_{z_t/t}^{-1/2}\|_{\rm HS}^2\ge 3t.
\tag{12}
\]
Indeed \(D_{z_t}F_{z_t}^{-1/2}\) is an isometry onto the vertical range and \(F_{z_t/t}=t^{-2}F_{z_t}\).

On the other hand \(2t^2 c^*A_s(z_t)c=O_s(1)\). The orbit of \(s\) is the compact smooth homogeneous manifold obtained by dividing by the diagonal stabilizer. On this manifold \(q=s\) is the unique maximum of \(s\cdot q\), and the quadratic term of \(|q-s|^2\) is positive definite in a local transverse chart. The normalized Haar quotient density in that chart is smooth and positive. With \(z_t=ts+\sqrt t\,b\), the chart coordinate scaled by \(\sqrt t\) has all fixed moments bounded by a Gaussian with a bounded linear tilt, and the compact complement has exponentially small probability. Since \(c=b\) is horizontal at \(s\), \(b\cdot(q-s)\) is of second order in the chart coordinate. Its second moment is \(O_s(t^{-2})\), which also bounds its variance. This gives an unbounded gap in the fixed-shape noisy comparison even with just the vertical output retained. The small modes are created by observing near a signal with a continuous stabilizer. The deterministic statement uses a Wilson support shape and a horizontal probe, without claiming realization by an actual source or positive posterior mass of the exact singular shape. For each fixed sufficiently large \(t\), the strict comparison gap persists on an open neighbourhood of \((s,z_t)\) by continuity of the Haar integral and the full-rank observation projection, using the continuously projected horizontal probe. Both the prior signal law and the observation conditional have positive mass on such neighbourhoods, with no lower bound on this mass as \(t\) grows. All signal link radii are one, so a small-radius tail does not address this obstruction. A physical comparison needs a regularized or stratum-sensitive projection together with a source-weighted bound on approximate stabilizers.

## 5. Scope and reproduction

Equations (3), (4), (7) and (9) are finite-precision results on the ordinary orbit in the true posterior. Equation (7) has no volume or global minimum-eigenvalue factor. Equations (9) and (10) isolate the unresolved directional frame and regularization costs. Neither lower bound establishes a source-relative weak-coupling bound on the complete vertical or horizontal tensor or a continuum mass estimate.

Run **python3 check.py** to regenerate **CHECKS.json**. The checks use deterministic compact-group quadrature, an explicit cubic gauge matrix, and leading-coefficient arithmetic. The Wilson posterior estimates and limiting claims are analytic. The checks do not sample Wilson histories.

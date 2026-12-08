# ETD35-ST — Actual toron orbits and the finite source price

**Base:** `afbccabc773be13c5164844eda5b67dc888bc015`, 2026-12-08.  
**Gate:** `P1-ACTUAL-PAIRED-TORON-SIGNED-REJECTION`.  
**Status:** all analytical returns below are **PROVED-DRAFT**. The numerical and exact finite checks have their separate scopes in `CHECKS.json`. No external-model review, Lean verification, interacting Wilson Gibbs sampling, physical contraction, or continuum mass gap is claimed.

The five linked returns are: a genuine flat-holonomy obstruction to the inherited QT2 proposal; an exact integration coordinate system for the entire collective two-seam orbit; optimal conditional eigenframe alignment; a finite accepted-flux matrix identity which pays moving sources; and an explicit full Wilson conditional showing why that source price cannot be dropped. Triggers were recorded before their primary-source retrievals in `TRIGGERS.md`. Literature retrieval, checks, review, and publication are not additional cycles.

## 0. Original law, labels, and inherited inputs

Let \(\Lambda=\prod_{\mu=0}^3\mathbb Z/N_\mu\mathbb Z\), with \(N_\mu\ge4\), and put an independent normalized SU(2) Haar measure on every positively oriented link. Write a unit quaternion as \(u=u_0+u_1i+u_2j+u_3k\), so \(\tfrac12\operatorname{Tr}u=u_0\). The original, complete isotropic Wilson score is

\[
 S_s(U)=\beta\sum_{p}\tau_s(p)\operatorname{Re}U_p,\qquad \beta\ge0.
\]

The target bit is the \((2,3)\) twist, \(s=(-1)^m\). Thus \(\tau_s(p)=s\) on the stack of \((2,3)\) faces based at \(x_2=N_2-1,x_3=N_3-1\), multiplied by any other fixed cocycle signs. Whether this is called electric or magnetic depends on the subsequently chosen transfer-time direction; the finite statements here do not select that direction. All other twist bits are fixed; the explicit flat and conditional controls below set them to zero. The two target labels have equal prior counting mass. The actual positive common law is

\[
 d\mu(s,U)=Z^{-1}e^{S_s(U)}dU,
 \qquad Z=\sum_{s=\pm1}\int e^{S_s(U)}dU.
\]

Every original plaquette remains in this law. Conditioning is disintegration of this same finite law. No independent-link substitute or independently redrawn exterior is used.

Let \(X\) consist of all direction-2 links at \(x_2=N_2-1\), and \(Y\) all direction-3 links at \(x_3=N_3-1\). They are disjoint sets of links. Delete these links and choose a fixed spanning tree of the remaining graph. Tree transporters put the seam links in a common root frame. Their frame construction depends only on the retained exterior, so, conditional on that exterior, each seam link still has its original Haar prior. A gauge change conjugates all framed seam variables at the tree root.

We inherit, without recounting, ETD31B QT2: with one auxiliary Haar frame \(h\), set \(a=hih^{-1}\), \(b=h jh^{-1}\). The map \(T_h\) left-multiplies every \(X\) link by \(a\), every \(Y\) link by \(b\). Using \(T_h\) in the plus label and its inverse in the minus label gives a prior-preserving involution \(F\) that flips \(s\). Its Metropolis acceptance is

\[
 a_F=\min\{1,e^{S\circ F-S}\},\qquad
 \nu=a_F\mu,
\]

where the auxiliary frame measure is included. The finite positive measure \(\nu\) is \(F\)-invariant. Hence \(\mathbb E_\mu[s a_F]=0\) and

\[
 b=\mathbb E_\mu s=\mathbb E_\mu[s(1-a_F)].
\]

QT2's previous source adapter required pointwise invariant amplitudes. ETD28B already supplied abstract signed source matrices and an off-diagonal counterexample. ETD33 already paid infinitesimal seam-source motion and exposed holonomy stabilizer/capacity obstructions. Those facts are reused, not rediscovered. Our new finite-displacement statement is §4.

## 1. ST1 — Exactly flat torons can make every QT2 axis exponentially bad

### 1.1 Complete-action formula

Set every non-seam link to the identity and set every \(X\) seam link to
\(X=\exp(\alpha n)\), every \(Y\) seam link to \(Y=\exp(\gamma n)\), for one unit imaginary quaternion \(n\). With \(s=+1\), all original plaquettes are exactly the identity: the two seam holonomies commute.

Let \(a,b\) be any orthogonal unit imaginary quaternions, \(c=a\times b\), and expand \(n=xa+yb+zc\). Write \(A=\sin\alpha\), \(B=\sin\gamma\), \(D=\sin(\gamma-\alpha)\). The outputs \(P=aX\), \(Q=bY\) have

\[
 P_0=-Ax,\qquad Q_0=-By,\qquad
 \operatorname{Im}P\cdot\operatorname{Im}Q=Dz-ABxy.
\]

For unit quaternions,

\[
 \operatorname{Re}[P,Q]
 =1-2|\operatorname{Im}P\times\operatorname{Im}Q|^2.
\]

This is the SU(2) form of the commutator trace identity in Goldman, Eq. (2.2.8). Direct quaternion multiplication also proves it. Therefore, with

\[
 f=1-|\operatorname{Im}P\times\operatorname{Im}Q|^2,
\]

one obtains the exact quartic

\[
 \boxed{f=A^2x^2+B^2y^2+D^2z^2-2ABDxyz.}
 \tag{ST1.1}
\]

Every non-corner face remains the identity after the move. Each of the \(M=N_0N_1\) corner faces becomes \([P,Q]\) and its cocycle changes sign. Thus the complete original action, not a truncated seam action, satisfies

\[
 \boxed{\Delta S=-2\beta M f,
 \qquad a_F=e^{-2\beta M f}.}
 \tag{ST1.2}
\]

### 1.2 A uniform obstruction over the whole auxiliary frame

Let \(m_*=\min(A^2,B^2,D^2)\). Then

\[
 \boxed{f\ge m_*/6,
 \qquad a_F\le e^{-\beta M m_*/3}.}
 \tag{ST1.3}
\]

**Proof.** Put \(p=\operatorname{Im}P,q=\operatorname{Im}Q\). Then
\(f=P_0^2+Q_0^2-P_0^2Q_0^2+(p\cdot q)^2\), so \(f\ge P_0^2\), \(f\ge Q_0^2\), and \(f\ge(p\cdot q)^2\). Also \(0\le f\le1\). Since \(Dz=p\cdot q+P_0Q_0\),
\(|Dz|\le\sqrt f+f\le2\sqrt f\). Therefore
\(A^2x^2+B^2y^2+D^2z^2\le6f\). The left side is at least \(m_*\), because \(x^2+y^2+z^2=1\). ∎

For example, \(\alpha=\pi/2,\gamma=\pi/4\) gives \(m_*=1/2\) and \(a_F\le e^{-\beta M/6}\) for **every** auxiliary frame. Optimizing or averaging this frame cannot repair this member of the proposal family.

### 1.3 Exact continuous axis average in a degenerate case

If \(\gamma=0\), then \(f=\sin^2\alpha(1-y^2)\). Under the common Haar auxiliary frame, \(y=b\cdot n\) is uniform on \([-1,1]\). For \(c_*=2\beta M\sin^2\alpha\),

\[
 \boxed{\mathbb E_h a_F
 =\int_0^1 e^{-c_*(1-u^2)}du
 =\frac{\operatorname{Dawson}(\sqrt{c_*})}{\sqrt{c_*}}
 \sim\frac1{2c_*}.}
 \tag{ST1.4}
\]

At \(c_*=0\) the ratio is defined as one. The formula follows from DLMF 7.2.5. For the asymptotic, substitute \(v=c_*(1-u)\); then \(c_*\) times the integral is \(\int_0^{c_*}e^{-2v+v^2/c_*}dv\to1/2\), by dominated convergence using \(e^{-2v+v^2/c_*}\le e^{-v}\) on this interval.

**Scope.** This is a flat, gauge-invariant holonomy obstruction to QT2's particular orthogonal-halfturn move. It is not raw gauge-coordinate locking, a typical-law probability statement, or a no-go for general toron transports. Ho–Jeffrey–Selick–Xia's flat-connection commutator fibers motivate varying the whole root holonomy, which leads to ST2.

## 2. ST2 — Exact full collective two-seam integration

### 2.1 Haar coordinates and the original outer measure

Conditional on the retained exterior in the tree frame, choose one root seam link in each seam. Write

\[
 X_i=P r_i,\quad r_o=1;\qquad
 Y_j=Q t_j,\quad t_o=1.
\]

This is a bijective change of coordinates. Left Haar invariance, applied successively to each non-root link, gives

\[
 \prod_i dX_i\prod_jdY_j
 =dP\,dQ\prod_{i\ne o}dr_i\prod_{j\ne o}dt_j.
 \tag{ST2.1}
\]

Denote the retained exterior together with all shapes \(r_i,t_j\) by \(z\). Integrating \(P,Q\) is exactly the full independent collective-left action on the two seams. It does not integrate the shapes. Those shapes may retain strong class information, and their actual marginal must be retained.

### 2.2 A finite exact action tensor

Each original plaquette contains either zero or two \(X\)-seam links and either zero or two \(Y\)-seam links. Quaternion multiplication is real-bilinear and inversion on the unit sphere is real-linear conjugation. A non-corner face is therefore constant or quadratic in one of \(P,Q\); a corner face is biquadratic. Homogenize lower degrees using \(|P|^2=|Q|^2=1\). Consequently there is a unique tensor

\[
 C^{(s)}(z)\in\operatorname{Sym}^2(\mathbb R^4)
 \otimes\operatorname{Sym}^2(\mathbb R^4)
\]

such that, on \(S^3\times S^3\),

\[
 \boxed{S_s(P,Q;z)
 =\sum_{a,b,c,d=0}^3 C^{(s)}_{ab,cd}(z)P_aP_bQ_cQ_d.}
 \tag{ST2.2}
\]

It has **100 real coordinates**, independent of lattice size. This is a compression of the exact orbit score, not a truncation of the original field or its outer law. Uniqueness follows because a homogeneous polynomial of bidegree \((2,2)\) vanishing on the two unit spheres vanishes on all pairs of nonzero vectors by homogeneity.

A constructive extraction uses the ten points \(e_a\) and \((e_a+e_b)/\sqrt2\), \(a<b\), on each sphere. A quadratic form is determined by its ten values on these points; evaluating the complete action at their 100 pairs determines the whole tensor. The checker separately evaluates the original plaquettes at fresh continuous \(P,Q\) values and compares with this tensor.

### 2.3 Actual Bingham kernels, with all scalar masses

For fixed \(Q,z,s\), define

\[
 M_s(Q,z)_{ab}=\sum_{cd}C^{(s)}_{ab,cd}(z)Q_cQ_d,
 \qquad \mathcal Z(M)=\int_{S^3}e^{p^TMp}dp.
\]

Then the actual conditional law of \(P\) is the Bingham law

\[
 p_s(dP\mid Q,z)=\frac{e^{P^TM_s(Q,z)P}}{\mathcal Z(M_s(Q,z))}\,dP,
\]

and the exact class kernel is

\[
 \boxed{K_s(z)=\int_{S^3}\mathcal Z(M_s(Q,z))dQ.}
 \tag{ST2.3}
\]

If \(d\zeta(z)\) is the prior exterior/shape measure, its common posterior is proportional to \((K_+(z)+K_-(z))d\zeta(z)\). Conditional on \(z\), the common \(Q\) density is proportional to \(\mathcal Z(M_+(Q,z))+\mathcal Z(M_-(Q,z))\). Replacing either of these by Haar would change the law.

Kume–Walker's squared-coordinate/Dirichlet reduction suggests a particularly small exact integral. Let \(\lambda_1,\ldots,\lambda_4\) be the eigenvalues of \(M\), set \(a=(\lambda_1+\lambda_2)/2\), \(b=(\lambda_1-\lambda_2)/2\), \(c=(\lambda_3+\lambda_4)/2\), \(d=(\lambda_3-\lambda_4)/2\). Then

\[
 \boxed{\mathcal Z(M)=\int_0^1 e^{ar+c(1-r)}
 I_0(br)I_0(d(1-r))\,dr.}
 \tag{ST2.4}
\]

**Proof.** Orthogonal invariance reduces to diagonal \(M\). In Hopf coordinates, a uniform \(S^3\) point has the form
\((\sqrt r\cos\theta,\sqrt r\sin\theta,\sqrt{1-r}\cos\varphi,\sqrt{1-r}\sin\varphi)\), with \(r\) uniform on \([0,1]\) and the two angles independently uniform. The two angular integrals are the displayed \(I_0\)'s. ∎

Sources independent of \(P,Q\) factor through the kernels. A source depending on a root must remain inside the integral or be paid by ST4. Neither (ST2.3) nor favorable normalized Bingham conditionals balance the unnormalized class kernels. The coherent single-commutator special case is the old ETD28 control, whose bias tends to one; it is not a new result here and remains a guard against mistaking full root integration for class balance.

## 3. ST3 — Exact optimal conditional eigenframe alignment

Fix \(Q,z\), put \(A=M_+(Q,z)\), \(B=M_-(Q,z)\), and let \(a_1\ge\cdots\ge a_4\), \(b_1\ge\cdots\ge b_4\) denote their eigenvalues. Consider maps \(P\mapsto OP\), \(O\in O(4)\), with \(Q,z\) unchanged. These preserve normalized \(S^3\) Haar measure. Use \(O\) in the plus label and \(O^T\) in the minus label to obtain a genuine prior-preserving label-flip involution. The map can be chosen in \(SO(4)\), because changing one eigenvector sign changes the determinant without changing either diagonalized matrix.

### 3.1 Two exact optimizations

Let \(p_A(x)=e^{x^TAx}/\mathcal Z(A)\). In an eigenbasis of \(A\), let \(r_i=\mathbb E_A x_i^2\). Then

\[
 \boxed{\min_O D(O_*p_A\Vert p_B)
 =\sum_i r_i(a_i-b_i)+\log\mathcal Z(B)-\log\mathcal Z(A).}
 \tag{ST3.1}
\]

The same ordered-eigenframe alignment maximizes the Hellinger affinity:

\[
 \boxed{\max_O\operatorname{Aff}(O_*p_A,p_B)
 =h_*:=\frac{\mathcal Z(\operatorname{diag}((a_i+b_i)/2))}
 {\sqrt{\mathcal Z(A)\mathcal Z(B)}}.}
 \tag{ST3.2}
\]

**Proof of (ST3.1).** The moment matrix of \(p_A\) is diagonal in this basis. Moreover \(a_i\ge a_j\) implies \(r_i\ge r_j\): pair each point with the point exchanging coordinates \(i,j\); the difference of the corresponding integrands has the sign of
\((x_i^2-x_j^2)(e^{(a_i-a_j)(x_i^2-x_j^2)}-1)\), which is nonnegative. Expanding the KL divergence gives
\(\operatorname{Tr}(R_AA)-\operatorname{Tr}(R_AO^TBO)+\log\mathcal Z(B)-\log\mathcal Z(A)\). The squared entries of an orthogonal change of eigenbasis form a doubly stochastic matrix. Rearrangement maximizes the second trace at \(\sum_i r_i b_i\), attained by aligned ordered eigenframes. ∎

**Proof of (ST3.2).** The affinity is \(\mathcal Z((A+O^TBO)/2)/\sqrt{\mathcal Z(A)\mathcal Z(B)}\). Ky Fan's variational principle gives
\(\lambda(A+O^TBO)\prec (a_i+b_i)_i\): for each rank-\(k\) orthogonal projector, split the trace into the two matrices and bound each by its top \(k\) eigenvalues; equality of total traces completes majorization. The function \(\lambda\mapsto\int e^{\sum_i\lambda_i x_i^2}dx\) is symmetric and convex, hence Schur-convex. This gives the upper bound, attained by the aligned matrices. ∎

These are optima within the stated conditional orthogonal family, not among arbitrary nonlinear toron transports. They need no nondegenerate spectra. A measurable choice of eigenframes suffices; smoothness at degeneracies is not asserted.

### 3.2 Gauge-covariant auxiliary implementation

A deterministic eigenframe algorithm need not be covariant. This can be fixed without changing the target law. Adjoin an independent Haar root frame \(h\); write quaternion coordinates in that frame, diagonalize the framed matrices by a fixed measurable rule, align there, and transform back. Under a root gauge change \(g\), transform \(h\mapsto gh\). The framed matrices are unchanged, and the output rotates covariantly. The label involution leaves \(Q,z,h\) unchanged and uses mutually inverse conditional orthogonal maps, so the prior Jacobian is exactly one even if the map varies measurably with the frozen data. No free state-dependent transformation of those data is being assumed.

### 3.3 The class scalar remains in the actual acceptance

Set \(\ell=\log[\mathcal Z(A)/\mathcal Z(B)]\). For the aligned map, the actual two-label acceptance conditional on \(Q,z\) is

\[
 \alpha(Q,z)=\frac{2\int_{S^3}
 \min\{e^{x^TAx},e^{x^TO^TBOx}\}\,dx}
 {\mathcal Z(A)+\mathcal Z(B)}.
\]

The exact affinity optimum gives the useful lower bound

\[
 \boxed{\alpha(Q,z)\ge
 1-\sqrt{1-\operatorname{sech}^2(\ell/2)h_*^2}.}
 \tag{ST3.3}
\]

**Proof.** For positive unnormalized densities \(f,g\), Cauchy–Schwarz gives
\(\int|f-g|\le\sqrt{(\int f+\int g)^2-4(\int\sqrt{fg})^2}\). Subtract from the sum and divide by it. ∎

The outer expectation of this bound uses the actual \((\mathcal Z(A)+\mathcal Z(B))\)-weighted \(Q,z\) law in ST2. Even if \(A=B+cI\), so the normalized conditionals coincide and \(h_*=1\), acceptance is only \(1-|\tanh(c/2)|\). This equality case prevents discarding an unfavorable original class mass. Unequal prescribed class priors can be retained as scalar matrix shifts; root-dependent physical sources generally cannot.

**Remaining obstacle:** the map moves root-dependent source amplitudes. Scalar acceptance alone does not control their signed Gram matrix.

## 4. ST4 — The finite accepted-flux source matrix and a paid contraction criterion

This section applies to any genuine prior-preserving class-flip involution of the actual augmented Wilson law, including QT2 and ST3, and also to a conditional law. Let \(F^2=1\), \(s\circ F=-s\), and let \(\nu=a_F\mu\) be its accepted measure. Take a finite row of complex, target-label-independent source amplitudes \(\Phi=(\phi_1,\ldots,\phi_d)\in L^2(\mu)\); a source may depend on links moved by \(F\). Augmentation variables are included in the measure, while original physical amplitudes are independent of the artificial frame.

Define

\[
 B=\mathbb E_\mu[\Phi^*\Phi],\qquad
 A=\mathbb E_\mu[s\Phi^*\Phi],\qquad
 R=\mathbb E_\mu[(1-a_F)\Phi^*\Phi],
\]

and \(R_s\) by inserting \(s\) in \(R\). The exact finite-displacement identity is

\[
 \boxed{A=R_s+\frac12\mathbb E_\nu\left[
 s\{\Phi^*\Phi-(\Phi\circ F)^*(\Phi\circ F)\}\right].}
 \tag{ST4.1}
\]

**Proof.** Split \(\mu=(1-a_F)\mu+\nu\). Since \(\nu\) is \(F\)-invariant and \(s\) changes sign, the accepted signed expectation equals the negative of the same expectation with \(\Phi\) pulled back by \(F\). Averaging the two equalities proves (ST4.1). Pullbacks are square-integrable under \(\nu\) by this invariance, even if they are not under all of \(\mu\). ∎

The Metropolis involution theorem underlying accepted flux is classical; see Tierney's Proposition 1/Theorem 2 and Andrieu–Lee–Livingstone's Theorem 3. The following source-matrix payment is our application to the actual finite-displacement interface.

Put \(\Phi_\pm=(\Phi\pm\Phi\circ F)/2\), and define

\[
 G_\pm=\mathbb E_\nu[\Phi_\pm^*\Phi_\pm],\qquad
 H=\mathbb E_\nu[s\Phi_+^*\Phi_-].
\]

Invariance and parity give

\[
 \boxed{B=R+G_++G_-,\qquad A=R_s+H+H^*.}
 \tag{ST4.2}
\]

Indeed the unsigned mixed-parity integral vanishes, whereas the signed same-parity integrals vanish. For every coefficient vector \(c\),

\[
 \boxed{|c^*Ac|\le c^*Rc+
 2\sqrt{(c^*G_+c)(c^*G_-c)}.}
 \tag{ST4.3}
\]

This is the triangle inequality on the rejected part and Cauchy–Schwarz on the two accepted parity components. It controls every interference term in the source span, not just the basis diagonals.

### 4.1 Quantitative Loewner contraction

Suppose constants satisfy \(0\le\varepsilon<\alpha\le1\) and, on the whole required finite source span,

\[
 G_+\succeq\alpha B,\qquad G_-\preceq\varepsilon B.
\]

Then

\[
 \boxed{-qB\preceq A\preceq qB,
 \qquad q=1-(\sqrt\alpha-\sqrt\varepsilon)^2<1.}
 \tag{ST4.4}
\]

The same conclusion holds with the two parity signs exchanged. To prove it, normalize \(c^*Bc=1\), write \(x=c^*G_+c\), \(y=c^*G_-c\), and use (ST4.3) in the form
\(1-x-y+2\sqrt{xy}=1-(\sqrt x-\sqrt y)^2\). The hypotheses give the required gap between the square roots. Null vectors of \(B\) cause no singularity: their amplitudes vanish \(\mu\)-almost surely, hence also both ways along \(\nu\). One can equivalently work on the support of \(B\).

A directly payable version uses the finite accepted source-displacement matrix

\[
 D_F=\mathbb E_\nu[(\Phi-\Phi\circ F)^*(\Phi-\Phi\circ F)]=4G_-.
\]

If \(\delta,\varepsilon\ge0\) and

\[
 R\preceq\delta B,\qquad D_F\preceq4\varepsilon B,
 \qquad \delta+2\varepsilon<1,
\]

then

\[
 \boxed{-qB\preceq A\preceq qB,\qquad
 q=\delta+2\sqrt{\varepsilon(1-\delta-\varepsilon)}<1.}
 \tag{ST4.5}
\]

This follows from \(G_+=B-R-G_-\succeq(1-\delta-\varepsilon)B\). For pointwise invariant amplitudes \(D_F=0\), it reduces to the inherited rejected-source bound. Purely odd amplitudes have invariant squared products and are handled by exchanging the parity roles. Mere stability of the source *space* under \(F\) is insufficient, as ST5 shows.

No small rare-class denominator appears. Every matrix is computed in the single actual common law or its accepted submeasure. The new open input is a source-uniform budget for both \(R\) and \(D_F\) on the correctly admitted physical source frame, at the required physical time and refinement order. This is a conditional interface, not that input's proof.

## 5. ST5 — Perfect acceptance can coexist with a nearly maximal source matrix in an actual Wilson conditional

### 5.1 Explicit complete four-dimensional exterior

Fix \(N_\mu\ge4\), zero non-target twist bits, and the target link

\[
 e=((0,0,N_2-1,N_3-1),2),\qquad U_e=u.
\]

All links not mentioned below are the identity. On the direction-2 sheet \(x_2=N_2-1,x_3=N_3-1\), set all links to \(i\), except at the following transverse positions \((x_0,x_1)\):

| Position | Direction-2 link |
|---|---|
| \((0,0)\) | variable \(u\) |
| \((1,0)\) | \(1\) |
| \((N_0-1,0)\) | \(-1\) |
| \((0,1)\) | \(-i/2+\sqrt3j/2\) |
| \((0,N_1-1)\) | \(-i/2-\sqrt3j/2\) |

Also set the direction-2 link at \((0,0,N_2-1,N_3-2)\) to \(i\). These links are distinct. All direction-0,1,3 links are the identity.

The target link belongs to six original faces. Its five non-target staples are

\[
 1,\ -1,\ -i/2+\sqrt3j/2,\ -i/2-\sqrt3j/2,\ i,
\]

whose quaternion sum is zero. The remaining target-stack staple is the identity. Moreover, the bare traces of every other target-stack face sum to zero: the two real special links cancel and all other such links are purely imaginary. Therefore the **complete** Wilson score is

\[
 \boxed{S_s(u)=C+\beta s u_0,}
 \tag{ST5.1}
\]

with \(C\) independent of \(s,u\). This conclusion includes all \(6|\Lambda|\) plaquettes; nothing outside the six incident faces is dropped, and the other target-stack scalar is explicitly zero.

The actual conditional common law is consequently

\[
 d\mu(s,u)=\frac{e^{\beta s u_0}}{2F_0(\beta)}du,
 \qquad F_0(\beta)=2I_1(\beta)/\beta.
 \tag{ST5.2}
\]

The map \(F(s,u)=(-s,-u)\) preserves its prior and full density. Thus \(a_F\equiv1\) and \(b=0\). This is a legal local label-flip conditional control, **not** a claim that the original QT2 map or the full unconditional ensemble has acceptance one.

### 5.2 A target-independent gauge-invariant source and its full matrix

Let \(G(U)=\operatorname{Re}U_{23}(0,0,N_2-1,N_3-1)\) be the bare target-face half-trace. It is gauge-invariant and target-label independent; on this exterior \(G=u_0\). It lies in \(x_0=0\) and would be a spatial plaquette if time were chosen as direction 0. In the concurrent physical-source/transfer channel, however, **the transfer-time direction is \(\tau=2\)**: this \((2,3)\) face is temporal and is **not** an admitted one-slice spatial source there. Thus this conditional control must not be promoted to a counterexample inside that admitted physical source space. Under \(F\), \(G\mapsto-G\), so the abstract gauge-invariant source space spanned by \(1,G\) is exactly stable.

Put

\[
 A_\beta=I_2(\beta)/I_1(\beta),\qquad
 q_\beta=1-3A_\beta/\beta,
\]

with continuous values \(A_0=0,q_0=1/4\). Differentiating the actual integral \(F_0\), using DLMF 10.29 and 10.32, gives
\(F_0'=2I_2/\beta\) and \(F_0''=2I_3/\beta+2I_2/\beta^2\).
The recurrence \(I_1-I_3=4I_2/\beta\) therefore gives
\(\mathbb E_{+}u_0=F_0'/F_0=A_\beta\) and
\(\mathbb E_{+}u_0^2=F_0''/F_0=q_\beta\). For \(\Phi=(1,G)\),

\[
 \boxed{B=\begin{pmatrix}1&0\\0&q_\beta\end{pmatrix},
 \qquad A=\begin{pmatrix}0&A_\beta\\A_\beta&0\end{pmatrix}.}
 \tag{ST5.3}
\]

Hence

\[
 \boxed{\|B^{-1/2}AB^{-1/2}\|
 =\frac{A_\beta}{\sqrt{q_\beta}}
 =1-\frac{3}{4\beta^2}+O(\beta^{-3})\longrightarrow1.}
 \tag{ST5.4}
\]

For the expansion, DLMF 10.40.1 gives
\(A_\beta=1-3/(2\beta)+3/(8\beta^2)+O(\beta^{-3})\) and hence
\(\sqrt{q_\beta}=1-3/(2\beta)+9/(8\beta^2)+O(\beta^{-3})\).
Strict Cauchy–Schwarz gives a ratio below one at every finite \(\beta\). Both separate signed square expectations, for \(1\) and \(G\), vanish exactly. The entire obstruction is the off-diagonal interference. Here \(R=0\), \(G_+=\operatorname{diag}(1,0)\), \(G_-=\operatorname{diag}(0,q_\beta)\), so no accepted parity dominates the whole source span as required by (ST4.4).

**Scope and controls.** This constructs an original isotropic Wilson conditional at an explicitly fixed exterior. It asserts no probability lower bound for that exterior, and exact conditioning at a point is understood through the continuous positive conditional density. At fixed finite \(\beta\), nearby exteriors give nearby conditional quantities, but no uniform neighborhood or probability is claimed. A U(1) version can choose four non-target phases \(i,-i,e^{2\pi i/3},e^{-2\pi i/3}\) and a fifth staple \(1\), again summing to zero. Keep all other target-sheet links at \(i\), except set the additional remote transverse position \((2,2)\) to \(1\); this cancels the other target-stack trace sum \(-1\). The complete conditional is then \(e^{\beta s\cos\theta}\), with the same perfect-acceptance/source-interference phenomenon. The failure is therefore a source-adapter issue, not evidence of nonabelian confinement. Gaussian and rare-mode controls do not receive new dynamical claims from these finite identities.

## 6. What is now paid, and the remaining named input

The original QT2 all-identity zero-cost pair does not extend uniformly over commuting flat holonomies. Exact full collective orbit integration is nevertheless possible with a 100-coordinate action tensor and one-dimensional conditional Bingham normalizers. Conditional orientation mismatch can be removed optimally without changing the exterior, shape, or class scalar. Moving a source through that transport leaves a finite accepted-flux defect, and ST4 specifies a matrix budget that would suffice to pay it. ST5 proves that dropping that budget fails even inside a complete Wilson conditional with perfect acceptance.

The proposed refined missing input is:

`P1-ACTUAL-ORBIT-ALIGNED-SOURCE-PARITY-BUDGET`

For actual two-seam orbit data at the required physical scale, control the original class scalar and spectral mismatch under their true outer law, and prove a common finite-source-span rejection/displacement budget such as (ST4.5), uniform in the cutoff. One must also supply source-space coverage, Perron normalization, the physical-time/volume limit order, and continuum matching. This packet proves none of those physical uniform estimates. P1, P2, P3, and the continuum physical mass gap remain **OPEN**.

## 7. Evidence and source map

- `TRIGGERS.md`: prelookup obstacles.
- `EVENT-LEDGER.json`: five returns, with distinct contribution and overlap records.
- `SOURCES.md`: primary URLs, exact reading scopes, blocked retrievals, and the separation of inherited versus new claims.
- `checks.py`, `CHECKS.json`, `RUN.log`: finite exact rational identities and continuous numerical diagnostics; no interacting-law samples.
- `FAILURES-AND-OPEN-INPUTS.md`: the precise rejected shortcuts and unresolved physical payment.
- `ROOT-REVIEW.md`: root's same-model separate-task analytical review; its explicit-parameter and transfer-time clarifications are incorporated.
- `REVIEW-TG1-TG2-PS4.md`: this stream's scoped analytical review of two root adjoint returns and the other source stream's heat-diagonal interface; this adds zero events.

The root ETD35 integration supplies the common public OpenAI/Anthropic/Google DeepMind/community methodology refresh. This stream's primary mathematical retrievals are documented individually; it does not claim five new independent laboratory reviews.

## Coordinator final integration count

All five local research processes were executed. After late concurrent
repository deduplication, this stream contributes 5 new counted events;
parallel reconstructions excluded: none. The authoritative final count
is16 for the complete packet; see [aggregate ledger](../EVENT-LEDGER.json)
and [late intake](../LATE-INTAKE.md). No external review is implied.

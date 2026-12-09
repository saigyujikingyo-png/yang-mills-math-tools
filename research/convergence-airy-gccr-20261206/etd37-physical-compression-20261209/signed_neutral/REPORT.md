# ETD38 / SN — actual physical sources and quotient bridge information

Baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`. All new analytic
claims in this file are **PROVED-DRAFT**, pending independent audit.
The fixed physical time gap, source coverage in the continuum and spatial
extension remain **OPEN**. No auxiliary sampler time is physical time.
The working directory retains its initial ETD37 name after concurrent
ETD37 boundary-charge research arrived; root publishes this round as
ETD38. The baseline and trigger history are unchanged.

## 0. Exact law and normalization

Let \(\mathcal X=SU(2)^{E_s}\) be a finite spatial slice, with product
normalized Haar measure \(dU\). We identify each group factor with the
**unit** round sphere \(S^3\); its Laplacian has eigenvalue
\(n(n+2)=4j(j+1)\) on spin \(j=n/2\). Thus our gradient is twice the
gradient for the Casimir convention with eigenvalues \(j(j+1)\).

Write
\[
 k(x,y)=\prod_{e\in E_s}\frac{e^{\beta x_e\cdot y_e}}{F_0(\beta)},
 \quad (Kf)(x)=\int k(x,y)f(y)\,dy,
 \quad M(x)=\exp\left\{\frac\beta2\sum_{p\subset\Sigma}
       (\tfrac12\operatorname{Tr}U_p(x)-1)\right\}.
\]
The harmless scalar convention in \(M\) can be changed consistently.
For positive \(\beta\), \(A_0=MKM\) has a smooth strictly positive
kernel. Both \(K\) and \(M\) commute with simultaneous spatial gauge
transformations and with the global center transformations appropriate
to the chosen periodic spatial geometry. Its unique positive normalized
Perron vector \(\Omega\) is therefore gauge invariant and center even.
Its Perron eigenvalue is the same as the one of
\(A=P_GA_0P_G\) restricted to the physical gauge invariant space.
This uses positivity and uniqueness, not a comparison of different vacua.

Put \(\pi(dx)=\Omega(x)^2dx\), \(v=M\Omega\), and let
\[
 Pf=\frac{A_0(\Omega f)}{\lambda_0\Omega},\qquad
 D(x)=(Kv)(x)=\lambda_0\frac{\Omega(x)}{M(x)}.
\]
The stationary **actual** temporal-gauge pair is
\[
 d\gamma(x,y)=\lambda_0^{-1}v(x)k(x,y)v(y)\,dx\,dy,
 \qquad \gamma_X=\gamma_Y=\pi.
 \tag{0.1}
\]
In particular
\[
 P(x,dy)=\frac{k(x,y)v(y)}{D(x)}dy.
 \tag{0.2}
\]
No independence of spatial links in this conditional law is asserted:
the complete magnetic/vacuum factor \(v(y)\) is present. The temporal
gauge lift is convenient for differentiation. On physical invariant
functions it is exactly the same operator as the Gauss projected transfer.
All center sectors remain in this space; they have not been quotiented
away. Let \(H=-a^{-1}\log P\) on that physical space, with the vacuum
eigenvalue removed only when explicitly stated.

## SN1 — a complete physical low-energy source gradient budget

### Theorem SN1

For every \(f\in L^2(\pi)\) and every original spatial link \(e\),
\[
 \int |\nabla_e Pf|^2\,d\pi
 \le\beta^2\bigl(\|f\|_\pi^2-\|Pf\|_\pi^2\bigr).
 \tag{1.1}
\]
The same assertion holds for complex sources, with Hermitian norms. If
\(F\) lies in the **entire** physical spectral subspace
\(\mathbf1_{[0,E]}(H)L^2(\pi)\), then
\[
 \boxed{\int |\nabla_e F|^2\,d\pi
 \le \beta^2(e^{2aE}-1)\|F\|_\pi^2.}
 \tag{1.2}
\]
This is a uniform form estimate on that subspace, not an assertion only
about individual eigenvectors. Thus it includes arbitrary source
interference, the neutral centered subspace and every electric sector.

### Proof

Fix \(x\) and identify \(T_{x_e}S^3\) with its Euclidean tangent
subspace. Let \(Z_e(y)=\operatorname{Proj}_{x_e^\perp}y_e\).
Differentiating the true normalized conditional (0.2), with its full
denominator, gives the vector identity
\[
 \nabla_e Pf(x)=\beta\,\mathbb E_{P(x,\cdot)}
      [(f-Pf)(Z_e-\mathbb E Z_e)].
 \tag{1.3}
\]
The derivative of \(v(x)\) in the pair cancels on conditioning; the
factor \(v(y)\) remains inside every expectation. Since \(|Z_e|\le1\),
\[
 \mathbb E|Z_e-\mathbb E Z_e|^2
 =\mathbb E|Z_e|^2-|\mathbb E Z_e|^2\le1.
\]
Hilbert-valued Cauchy--Schwarz, including complex \(f\), yields
\[
 |\nabla_e Pf(x)|^2
 \le\beta^2\{P|f|^2(x)-|Pf(x)|^2\}.
 \tag{1.4}
\]
This uses the **trace** covariance of the single tangent score, and has
no factor three. Integrate using the exact stationarity of \(\pi\) to
obtain (1.1). Smoothness and boundedness of the compact positive kernel
justify differentiation for \(L^2(\pi)\) sources, or equivalently one
can first use bounded sources and then density.

On the finite positive spectral window set \(g=P^{-1}F\). Then
\(F=Pg\), \(\|g\|\le e^{aE}\|F\|\), and (1.1) gives (1.2).
No inverse on the complete infinite-dimensional space is used. The
spectral theorem also proves the assertion for every linear combination
in the window. Gauge transformations act orthogonally on the link
tangent spaces, so the form descends to physical functions. Center
transformations are isometries. This completes the proof.

### Scale, novelty and boundary

For fixed physical \(E\) and \(\beta=O(\log(1/a))\), the coefficient
is \(O(a\beta^2E)\). Summing (1.2) over a set \(S\) costs \(|S|\):
there is no unproved dimension-free total-gradient estimate. This
controls \(F=\psi/\Omega\) under its correct law \(\Omega^2dU\),
which differs from ETD36's kinetic-image label law and the sibling
ETD37 raw \(\psi\) estimate in Haar measure. The score identity and
conditional Cauchy--Schwarz mechanism are classical; the return is the
actual complete physical spectral-window estimate and its one-step
physical-scale factor. It does not imply a Poincare inequality for
\(\pi\), small rank, or a physical gap.

Primary retrieval: Baudoin--Eldredge, *Transportation inequalities for
Markov kernels and their applications*, arXiv:2004.02050v4, Theorems
3.4/3.7 and the proofs in Section 3.2. Their centering and positive-kernel
mechanism motivates (1.4); the Wilson bound is proved directly above.
No curvature assumption from their examples is imported.

## SN2 — removing gauge information before paying collective source derivatives

### Actual quotient score

Let \(\mathcal G\) be the compact site gauge group, with normalized
Haar measure. Let \(q:\mathcal X\to\mathcal X/\mathcal G\) be its
Borel quotient. Quotienting this group does **not** quotient the global
electric center group. Define
\[
 k_G(x,y)=\int_{\mathcal G} k(x,g\cdot y)\,dg.
 \tag{2.1}
\]
It is invariant in each argument under site gauge transformations.
For invariant \(v\), \(\int k_G(x,y)v(y)dy=D(x)\). It follows that
\[
 P_G(x,dy)=\frac{k_G(x,y)v(y)}{D(x)}dy
 \tag{2.2}
\]
has the same action as \(P\) on every physical source and is stationary
for the same \(\pi\). Its score is
\[
 \ell(x,y)=\nabla_x\log k_G(x,y)-\nabla_x\log D(x).
 \tag{2.3}
\]
The derivative of \(\log k_G\) is the actual posterior average of
\(\beta(\operatorname{Proj}_{x_e^\perp}(g\cdot y)_e)_e\), with
posterior proportional to \(k(x,g\cdot y)dg\). It is not a gauge
choice selected by maximizing the action.

Let \(r(x,y)=\nabla_x\log k(x,y)-\nabla_x\log D(x)\) under the
raw row (0.2). Disintegration of Haar measure along compact group
orbits gives
\[
 \ell(x,q(y))=\mathbb E[r(x,Y)\mid q(Y)=q(y),X=x].
 \tag{2.4}
\]
Stabilizers create no missing factor: the normalized orbit measure is
the pushforward of group Haar, and (2.1) is precisely its integral.
Both scores are centered in their respective actual rows.

Define the finite matrix on \(T_x\mathcal X\)
\[
 I_G(x)=\mathbb E_{P_G(x,\cdot)}\ell\ell^{\mathsf T},
 \quad I_{\rm raw}(x)=\mathbb E_{P(x,\cdot)}rr^{\mathsf T}.
\]
Then the exact positive decomposition is
\[
 \boxed{I_{\rm raw}(x)=I_G(x)+
  \mathbb E[\operatorname{Cov}(r\mid q(Y),X=x)].}
 \tag{2.5}
\]
For every vertical gauge tangent \(z\),
\(z^{\mathsf T}\ell(x,y)=0\), so \(I_G(x)z=0\).
Thus all vertical raw Fisher information is removed, without guessing
that it was a physical fluctuation. Horizontal null vectors can remain;
no positive lower eigenvalue is asserted.

### Theorem SN2: an actual collective form without a link-count loss

Let \(I_G^\dagger\) denote its Moore--Penrose inverse. For every
physical source \(f\),
\[
 \nabla Pf(x)\in\operatorname{Ran}I_G(x),\qquad
 (\nabla Pf)^*I_G^\dagger\nabla Pf
 \le P|f|^2-|Pf|^2.
 \tag{2.6}
\]
Consequently every source \(F\) in the complete physical window
\([0,E]\) satisfies
\[
 \boxed{\int(\nabla F)^*I_G^\dagger\nabla F\,d\pi
 \le(e^{2aE}-1)\|F\|_\pi^2.}
 \tag{2.7}
\]
The metric is the actual collective bridge information, including all
spatial correlations and the full Perron/magnetic weight. Equation
(2.7) is not a constant-coefficient Euclidean derivative bound.

### Proof

Differentiate (2.2): \(\nabla Pf=\mathbb E[(f-Pf)\ell]\).
If \(z\in\ker I_G\), then \(z\cdot\ell=0\) almost surely, hence
\(z\cdot\nabla Pf=0\). For \(d=\nabla Pf\), choose
\(z=I_G^\dagger d\). Cauchy--Schwarz gives
\[
 |z^*d|^2\le(P|f|^2-|Pf|^2)\,z^*I_Gz.
\]
Since \(d\) is in the range, \(z^*d=z^*I_Gz=d^*I_G^\dagger d\).
Divide if this number is positive; if it is zero there is nothing to
prove. This proves (2.6), including complex sources. Integrate under
\(\pi\) and use \(f=P^{-1}F\) as in SN1. Formula (2.5) is the
orthogonal conditional covariance decomposition, and vertical
annihilation follows by differentiating gauge invariance of both
\(k_G\) and \(D\).

### Continuous pure-gauge control

For a graph consisting of one open link and its two endpoints, with no
spatial plaquette, the gauge quotient is a point. Thus \(k_G=1\),
\(\Omega=M=D=1\), \(I_G=0\), and the physical space consists only of
constants. In contrast the raw vMF row has
\[
 I_{\rm raw}=\beta\frac{I_2(\beta)}{I_1(\beta)}\,\mathrm{Id}_{T_xS^3}.
 \tag{2.8}
\]
Indeed its three tangent second moments are each
\(I_2(\beta)/(\beta I_1(\beta))\). Thus the raw information is
strictly positive and of order \(\beta\), while the physical
information vanishes exactly. This is a continuous Haar control, not a
finite-group replacement, and it checks that (2.5) removes genuine
coordinate information.

Primary retrieval: Pollard, *A note on insufficiency and the preservation
of Fisher information*, arXiv:1107.3797v2, Theorem 7 and its complete
proof in Section 5, pp. 8--11. The source contributes the conditional
score/orthogonal projection mechanism. The matrix, gauge-nullspace and
actual physical spectral-window conclusions are the adaptation proved
here. Existing ETD13/14/33 Fisher/missing-information identities receive
zero event credit; the new claim is (2.7) in the true physical quotient
bridge. A bound or usable compression for this full matrix remains
unpaid.

## SN3 — Perron recursion pays actual physical source occupation

### Theorem SN3a: the true conditional row is a bounded-field mixture

Let \(S\) be a set of spatial links such that no spatial plaquette
contains two links in \(S\). In spatial dimension three, each such link
belongs to at most four spatial plaquettes. For each fixed initial slice
\(x\), condition the actual row \(P(x,dy)\) on all \(y_{S^c}\).
Its remaining law is a positive mixture of product distributions
\[
 \prod_{e\in S}\frac{e^{H_e\cdot y_e}}{F_0(|H_e|)}\,dy_e,
 \qquad |H_e|\le6\beta.
 \tag{3.1}
\]
The mixing variables and weights remain correlated and are not replaced
by independent samples. In particular its density with respect to
\(dy_S\) is at most
\[
 c_\beta^{|S|},\qquad c_\beta=\frac{e^{6\beta}}{F_0(6\beta)}
 \le \frac{3\pi e}{4}(1+6\beta)^{3/2}.
 \tag{3.2}
\]
The same mixture representation holds for the conditional of the true
vacuum measure \(\pi\) on \(S\).

### Proof

Use the exact Perron equation, not a comparison with a reference vacuum:
\[
 \Omega(y)=\frac{M(y)}{\lambda_0}\int k(y,z)v(z)dz.
\]
Substitution into the unnormalized actual row gives
\[
 k(x,y)v(y)
 =\lambda_0^{-1}k(x,y)M(y)^2\int k(y,z)v(z)dz.
 \tag{3.3}
\]
Retain \(z\) as a positive latent configuration. Given \(x,z,y_{S^c}\),
all terms involving \(y_S\) split into linear quaternion exponents,
because the marked links are noncofacial. The four spatial staples from
\(M^2\) have total magnitude at most \(4\beta\), while the temporal
links to \(x_e\) and \(z_e\) contribute at most \(\beta\) each.
This proves the field bound and conditional independence in (3.1).
The normalized mixture weights include every factor \(F_0(|H_e|)\).
Integrating \(z\) after normalization preserves positivity and the
bound. For \(\pi=\Omega^2\), use two independent integration variables
\(z,z'\) in the square of the Perron formula. The exponent has
\(M^2\) and the two temporal staples, again a total field of at most
\(6\beta\). These latent integration variables are not independent
under the final conditioned mixture; no such claim is needed.

For one factor, its maximum is \(e^h/F_0(h)\). This is nondecreasing
in \(h\) because its logarithmic derivative is
\(1-\mathbb E_h u_0\ge0\). The continuous Haar formula is
\[
 F_0(h)=\frac2\pi\int_{-1}^1 e^{ht}\sqrt{1-t^2}\,dt.
\]
Restrict to \(t=1-z\), \(0\le z\le(1+h)^{-1}\). On this interval
\(e^{-hz}\ge e^{-1}\) and \(\sqrt{2z-z^2}\ge\sqrt z\), hence
\(F_0(h)\ge[4/(3\pi e)]e^h(1+h)^{-3/2}\). This proves (3.2).
The Haar integral and this elementary bound are inherited continuous
group facts; the new step is their validity **inside the actual Perron
row** for sources depending on all private links.

### Theorem SN3b: an operator bound for the entire source window

For any nonnegative measurable \(W\), if
\[
 \sup_x PW(x)\le C_W,
\]
then every physical source \(F\in\mathbf1_{[0,E]}(H)L^2(\pi)\)
satisfies
\[
 \boxed{\int W|F|^2d\pi\le e^{2aE}C_W\|F\|_\pi^2.}
 \tag{3.4}
\]
Indeed write \(F=Pg\), \(\|g\|\le e^{aE}\|F\|\), use
\(|Pg|^2\le P|g|^2\), and then reversibility:
\[
 \int W|F|^2d\pi\le\int W P|g|^2d\pi
   =\int(PW)|g|^2d\pi\le C_We^{2aE}\|F\|^2.
\]
Truncation proves the assertion for unbounded \(W\). This argument
holds for all linear combinations in the window. For any finite family
of such sources it is the matrix inequality
\(H_W\preceq e^{2aE}C_W G\), in the **actual** source Gram \(G\).
The unfiltered operator version is \(P M_WP\preceq C_W I\). This
also controls true two-sided physical insertion forms. It does not
automatically control arbitrary pointwise tensor-product sources under
the joint two-endpoint law normalized by their possibly ill-conditioned
joint Gram.

If an event \(B\) has conditional fiber-Haar measure at most
\(\epsilon_B\) uniformly in \(y_{S^c}\), (3.2) gives
\[
 \int_B|F|^2d\pi\le
   e^{2aE}c_\beta^{|S|}\epsilon_B\|F\|^2.
 \tag{3.5}
\]
This is a local event bound, not a global density bound on
\(|F|^2\pi\), nor a global intrinsic-ultracontractivity assertion.

### Paying the previously excluded Perron source in TG4

Use exactly the ETD35 TG4 geometry: two separated spatial plaquette
pairs with four pairwise noncofacial private links, and the fixed
private-link-avoiding stem bringing their adjoint frames to one root.
Let \(H_{\mathrm{patch}}\) be its four-holonomy Gram matrix and
\(w=\lambda_{\min}(H_{\mathrm{patch}})^{-1}\). Its singular set is
Haar null. Put \(C_\beta=32(1+6\beta)\). For \(0<p<2\), define
\[
 J_p=\int_0^1\int_0^1(u+v)^{-p}\,du\,dv
 =\frac{2^{2-p}-2}{(1-p)(2-p)}\quad(p\ne1),
 \qquad J_1=2\log2.
\]
TG3/TG4 proves, uniformly for every product of four vMF laws with
concentrations at most \(6\beta\),
\(\mathbb E w^p\le J_p C_\beta^p\). Its independent-law assumption
is satisfied **conditional on the latent variable and exterior in
(3.3)**. Mixing therefore proves the actual row bound
\[
 Pw^p(x)\le J_pC_\beta^p\quad\hbox{for every }x.
\]
Equation (3.4) yields the new full physical-source statement
\[
 \boxed{\int w^p|F|^2d\pi
    \le e^{2aE}J_pC_\beta^p\|F\|^2,\qquad 0<p<2.}
 \tag{3.6}
\]
In particular the mean inverse is \(O(\beta)\) even with the actual
physical source depending on the private variables. ETD35 explicitly
left that source dependence unpaid. We do not recount its local inverse
proof or geometry as new. No sampler gap or physical mass gap follows
from this adjoint inverse.

Primary retrieval: Davies--Simon, *Ultracontractivity and the heat kernel
for Schrodinger operators and Dirichlet Laplacians*, JFA 59 (1984),
pp. 339--347: Lemma 2.1 and Theorems 3.1--3.2 with their proofs. The
transplanted mechanism is positive-kernel source domination after the
ground-state change of measure. The one-step local source bound and the
exact bounded-field Perron recursion above are proved directly; none of
their global ultracontractivity assumptions is asserted for Wilson.

## SN4 — the mixed inverse-frame/source derivative is paid

Separate bounds for \(\int w^p|F|^2d\pi\) and
\(\int|\nabla F|^2d\pi\) do not bound their product. In particular
the private links defining the inverse frame can also carry the source
derivative. The following estimate retains this dependence exactly.

### Theorem SN4

Let \(w\ge0\), and suppose that the **actual** row satisfies
\(Pw^p\le K_p\) for some \(p>1\). Let
\(\delta=e^{2aE}-1\) and \(\Theta=e^{2aE}=1+\delta\). For every
physical source in the entire window \([0,E]\), every original link
\(e\), and every threshold \(R>0\),
\[
 \int w|\nabla_eF|^2d\pi
 \le\beta^2\{R\delta+\Theta K_p R^{1-p}\}\|F\|^2.
 \tag{4.1}
\]
If \(E>0\), optimizing the threshold gives
\[
 \boxed{\int w|\nabla_eF|^2d\pi
 \le\beta^2 p(p-1)^{1/p-1}
       (\Theta K_p)^{1/p}\delta^{1-1/p}\|F\|^2.}
 \tag{4.2}
\]
The bound is zero for the vacuum window \(E=0\). For the exact TG4
inverse \(w\) admitted in SN3, any \(1<p<2\) is allowed and
\(K_p=J_pC_\beta^p\). Define
\[
 B_p(a,E,\beta)=\beta^2 C_\beta\,
 p(p-1)^{1/p-1}(\Theta J_p)^{1/p}
 \delta^{1-1/p}.
 \tag{4.3}
\]
Then the left side of (4.2) is at most \(B_p\|F\|^2\). At fixed
physical \(E\), this is
\(O(\beta^3 a^{1-1/p})\), hence tends to zero on the stated logarithmic
coupling path. One can take \(p=3/2\), so
\(J_{3/2}=4(2-\sqrt2)\) and the physical power is \(a^{1/3}\).
No claim at the divergent endpoint \(p=2\) is made.

### Proof

Set \(g=P^{-1}F\) on the window, so \(\|g\|^2\le\Theta\|F\|^2\).
On \(w\le R\), the pointwise SN1 inequality and stationarity give
\[
 \int_{w\le R}w|\nabla_e Pg|^2d\pi
 \le R\beta^2(\|g\|^2-\|Pg\|^2)
 \le R\beta^2\delta\|F\|^2.
\]
On the complementary set, discard only the nonnegative subtraction in
the conditional variance. Reversibility and the pointwise bound
\(w\mathbf1_{w>R}\le R^{1-p}w^p\) give
\[
 \begin{aligned}
 \int_{w>R}w|\nabla_e Pg|^2d\pi
 &\le\beta^2\int w\mathbf1_{w>R}P|g|^2d\pi\\
 &=\beta^2\int P(w\mathbf1_{w>R})|g|^2d\pi\\
 &\le\beta^2 K_pR^{1-p}\Theta\|F\|^2.
 \end{aligned}
\]
This proves (4.1) with no decoupling. Its optimum is attained at
\(R=[(p-1)\Theta K_p/\delta]^{1/p}\), which proves (4.2). When
\(\delta=0\), take \(R\to\infty\). Monotone truncation justifies
unbounded \(w\).

For a vector field \(V\) supported on a fixed set \(T\) of links with
\(|V|^2\le Lw\), Cauchy--Schwarz and (4.2) give the complete-source
form bound
\[
 \int |VF|^2d\pi\le L|T|B_p\|F\|^2.
 \tag{4.4}
\]
Thus an actual redundant-Gram inverse can be used **inside a source
derivative** with a vanishing physical-scale price. This does not yet
control its finite flow, action change, Jacobian, or a sign flip.

Primary retrieval: Hedberg, *On certain convolution inequalities*,
Proc. AMS 36 (1972), 505--510, the preliminary lemma and complete proof
of Theorem 1 on pp. 505--506. The mechanism is to split the singular
part at a tunable threshold and optimize the two costs. The original
paper's text was read via its public scan/OCR mirror after the AMS PDF
endpoint failed; no unseen full PDF is claimed. Its convolution theorem
is not applied to Wilson. Equations (4.1)--(4.4) are the direct actual
row adaptation, with the previously missing mixed source dependence
and all constants retained.

## SN5 — a smooth actual Gram-response step with its law and source price

The singular inverse in SN4 is not a globally defined vector field.
Nor does an infinitesimal estimate pay the density change along its
flow. Both problems can be repaired for a concrete local step.

### Construction on original links

Keep the four-private-link TG4 patch and its fixed stem. With the
nonprivate links held as parameters, the four based holonomies
\(A_1,\ldots,A_4\) are independent Haar coordinates for the four
original private links: each is a fixed left/right translate or inverse
of its private link. The stem contains none of them. This is an exact
coordinate change, not a replacement of their law by Haar.

At the common root put
\[
 B_i=I-\operatorname{Ad}A_i,\qquad
 B=[B_1\ B_2\ B_3\ B_4],\qquad H=BB^{\mathsf T}.
\]
For a rotation \(R\),
\((I-R)(I-R)^{\mathsf T}=(I-R)^{\mathsf T}(I-R)\), so this is the
same \(H_{\mathrm{patch}}\) as in SN3/TG4. Take the explicit smooth
adjoint vector \(b=\operatorname{Im}A_1\), with \(|b|\le1\), and
for \(0<\epsilon\le1\) define
\[
 R_\epsilon=(H+\epsilon I)^{-1},\qquad
 v=B^{\mathsf T}R_\epsilon b.
 \tag{5.1}
\]
The four blocks \(v_i\) give left-trivialized velocities of \(A_i\),
and hence, by the exact coordinate changes, a vector field
\(V_\epsilon\) on the four original private links. All other links
have velocity zero. Under a site gauge transformation the four based
holonomies and \(b\) transform by the same adjoint rotation. Thus the
field is gauge covariant. Contractible holonomies and the field also
respect the global electric center transformations. No desired sign
reversal has been asserted by this construction.

### Theorem SN5

The field is smooth on the complete compact configuration space,
including \(\det H=0\), and its flow \(T_t\) exists for every real
\(t\). For every source in the full physical window \([0,E]\),
\[
 \int |Bv-b|^2|F|^2d\pi
 \le\Theta J_p(\epsilon C_\beta)^p\|F\|^2,
 \qquad 1<p<2,
 \tag{5.2}
\]
\[
 \int |V_\epsilon F|^2d\pi\le4B_p(a,E,\beta)\|F\|^2.
 \tag{5.3}
\]
The derivative price (5.3) is uniform in the ridge \(\epsilon\).
The exact stationary-law price of the finite map is
\[
 e^{-D_\epsilon|t|}\le
 \frac{d(T_t)_*\pi}{d\pi}\le e^{D_\epsilon|t|},
 \qquad
 D_\epsilon=\frac{30}{\epsilon}
               +\frac{6+6\beta}{\sqrt\epsilon}.
 \tag{5.4}
\]
Consequently the actual full-source displacement satisfies
\[
 \boxed{\|F\circ T_t-F\|_\pi^2
  \le4t^2e^{D_\epsilon|t|}B_p(a,E,\beta)\|F\|_\pi^2.}
 \tag{5.5}
\]
All four estimates are valid for arbitrary linear combinations in the
admitted physical window; no fixed polynomial degree is assumed.

### Proof: the ridge and its response defect

The elementary singular-value bounds are
\[
 \|B^{\mathsf T}R_\epsilon\|\le\frac1{2\sqrt\epsilon},
 \quad\|R_\epsilon\|\le\epsilon^{-1},
 \quad 0\preceq I-B^{\mathsf T}R_\epsilon B\preceq I.
 \tag{5.6}
\]
Thus \(|v|^2\le(4\epsilon)^{-1}\), and away from the Haar-null
singular set also
\[
 |v|^2=b^{\mathsf T}R_\epsilon H R_\epsilon b
 \le b^{\mathsf T}H^{-1}b\le w.
\]
Furthermore \(Bv-b=-\epsilon R_\epsilon b\), so
\(|Bv-b|\le\min(1,\epsilon w)\). Since
\(\min(1,z^2)\le z^p\) for \(0<p\le2\), SN3 gives (5.2).
The support has four original links and the coordinate changes are
isometries. Equation (4.4) gives (5.3). This step crucially uses SN4;
separate inverse and derivative means would not suffice.

### Proof: the true vacuum score and Jacobian

The Perron equation also gives an explicit bound on the *unknown*
vacuum's score. For each spatial link,
\[
 \nabla_e\log\Omega=\nabla_e\log M+\nabla_e\log(Kv),
 \qquad |\nabla_e\log\Omega|\le2\beta+\beta=3\beta.
 \tag{5.7}
\]
The first term uses all four spatial staples; the second is the mean
of a tangent vector of norm at most \(\beta\) under the actual
positive latent conditional. Thus no pointwise approximation of
\(\Omega\) is involved.

For a unit tangent derivative in one holonomy coordinate,
\(\|dB\|\le2\) in the unit-\(S^3\) convention, and
\(|db|\le1\). Differentiation of (5.1) in a fixed left invariant
orthonormal frame gives the exact stable identity
\[
 dv=(I-B^{\mathsf T}R_\epsilon B)(dB)^{\mathsf T}R_\epsilon b
       -B^{\mathsf T}R_\epsilon(dB)v
       +B^{\mathsf T}R_\epsilon db.
 \tag{5.8}
\]
Using (5.6) gives
\(|dv|\le5/(2\epsilon)+1/(2\sqrt\epsilon)\).
The twelve left invariant vector fields are Haar divergence free, so
summing their diagonal derivatives bounds
\[
 |\operatorname{div}_{\mathrm{Haar}}V_\epsilon|
 \le30/\epsilon+6/\sqrt\epsilon.
\]
The exterior-dependent coordinate changes do not add a divergence
term: the field has no exterior component and the private-coordinate
Haar Jacobian is one. Equation (5.7) and
\(\sum_{i=1}^4|v_i|\le2|v|\le\epsilon^{-1/2}\) imply
\[
 |2V_\epsilon\log\Omega|\le6\beta/\sqrt\epsilon.
\]
Hence \(|\operatorname{div}_\pi V_\epsilon|\le D_\epsilon\).
The volume-form differentiation formula along the smooth flow gives
\[
 \frac{d(T_t)_*\pi}{d\pi}(T_tx)
 =\exp\left\{-\int_0^t
    \operatorname{div}_\pi V_\epsilon(T_sx)\,ds\right\},
\]
which proves (5.4) with its full true-vacuum density and Haar Jacobian.

Finally integrate \(\frac d{ds}F(T_sx)=V_\epsilon F(T_sx)\).
Cauchy--Schwarz in \(s\), (5.4), and (5.3) prove (5.5).
There is no assumption that \(F\circ T_s\) stays in the physical
energy window; the change of law is paid before using the original
source derivative bound.

### A concrete refining admissible step, and its limit

For \(\beta\ge1\), take \(\epsilon=\beta^{-2}\) and
\(|t|\le c\beta^{-2}\). Then \(D_\epsilon|t|\le42c\),
the response-defect quadratic form is \(O(\beta^{-p})\), and (5.5)
is \(O(\beta^{-1}a^{1-1/p})\) for fixed physical \(E,c,p\).
At \(p=3/2\), the **norm** source displacement is
\(O(\beta^{-1/2}a^{1/6})\). This constructs a real local
gauge-covariant map with a bounded true-law price and vanishing admitted
source error.

Its displacement time is small, and \(b=\operatorname{Im}A_1\) is a
particular adjoint response. No macroscopic transport, target-category
exchange or center-odd loss is proved. Repeating enough steps to obtain
an order-one map can accumulate the displayed law price; that cost is
not removed by (5.5). This is the remaining transport problem, not a
physical gap theorem.

There is a precise Abelian scope control. If all four holonomies lie
in a fixed embedded \(U(1)\), the common adjoint axis is in \(\ker H\).
For \(b=\operatorname{Im}A_1\) along this axis, \(v=0\) and
\(Bv-b=-b\) for every ridge. The positive \(SU(2)\) mixture/inverse
moment argument cannot be transplanted to that lower-dimensional law.
This establishes non-Abelian content of the local frame repair, not
confinement or a group-specific physical spectral gap.

Primary retrieval: Moser, *On the volume elements on a manifold*,
Trans. AMS 120 (1965), 286--294, the full alternate proof of Theorem 2,
pp. 292--293, especially equations (11)--(12). It supplies the exact
flow/volume-form derivative mechanism. The explicit ridge field,
Perron-score estimate, quantitative law bound and complete physical
source admission above are the actual Wilson adaptation. We do not
invoke existence of an unpriced volume-preserving transport.

## 6. Verification, late intake and remaining scope

`check.py` passed. It checks 24,576 original four-dimensional faces for
the private/stem geometry; five continuous one-open-link gauge controls;
eight continuous one-plaquette physical transfer quadratures at two
resolutions, including complete source-form and quotient Fisher matrix
inequalities; 96 ridge differential controls; and a continuous
four-\(SU(2)\) finite-flow Jacobian/density comparison. The largest
observed normalized spectral change between the two transfer quadratures
was \(5.56\times10^{-17}\); the independent finite-difference flow
log-Jacobian differed from the integrated divergence by
\(1.55\times10^{-10}\). These are **NUMERICAL-DIAGNOSTIC**, not interval
spectral certificates or interacting Wilson Gibbs samples. Original
integer incidence is exact. The four-group flow fixture is a local
positive vMF law with the stated score bound, not a substitute for the
full Perron law in the proof. No continuum inference is made from it.

Late concurrent intake at root's head `1bdbe96` preserved the incoming
ETD36-LER proof `4c4a477a` and ETD37 boundary-charge proof `20f6f7c`.
Their top reports, the LER TC2 complete source proof and the LER
OPEN-INPUTS were read. LER TC2 already proves the general physical
source envelope with actual thermal-diagonal law and its \(Z_t\) price;
that fact is not claimed anew here. SN3 instead pays a particular
nonnegative local Gram weight by a uniform **true vacuum-Doob row**
bound, obtained from the exact Perron recursion, and needs no global
heat-trace hypothesis. The source-window Cauchy--Schwarz adapter is
zero-credit; the new occupation estimate is (3.6). ETD37's conditional
maximal-correlation spatial gluing and boundary-charge budgets are
distinct from SN1/SN2's normalized-source derivative/Fisher forms and
SN4/SN5's inverse-weighted local transport. No incoming event, check,
source refresh or same-team review is added to the five-event count.

The primary unpaid step is now a physically useful finite transport or
signed cancellation estimate: the short Gram-response step must be
connected to the actual signed marker, with its full source and law
price through all steps. Neither adjoint invertibility, a tiny source
derivative, nor its small smooth flow establishes that sign reversal.
The neutral physical complement and all electric sectors remain in the
norm target, and physical scale, spatial extension and continuum
matching are not discharged.

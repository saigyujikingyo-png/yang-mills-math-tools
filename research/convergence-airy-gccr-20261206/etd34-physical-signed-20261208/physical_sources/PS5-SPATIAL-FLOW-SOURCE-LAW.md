# ETD34-PS5 — Spatial flow preserves the physical Hilbert space, with an explicit source price

**Status:** PROVED-DRAFT. Actual finite isotropic SU(2) Wilson transfer and its own positive vacuum law. The derivative bound is a coordinate Sobolev bound, not a physical Hamiltonian estimate. Continuum source admission remains OPEN.

**Novelty boundary:** the general invertibility and physical unitary conjugacy
were already proved in ETD16 `joint-circuit-source-20261207/physical/PS1-FLOW-INFORMATION.md`.
Sections 1–2 and the general change-of-variables mechanism are inherited and
count zero. The new return is the actual three-dimensional SU(2) Jacobian
coefficient, volume-independent Hessian bound, and explicit refinement cost
of differentiable physical sources in §§3–5.

**Trigger:** PS4 excludes an unconditional positive-transfer interpretation of observables smoothed across physical time. Restrict smoothing to a time slice. Does that repair the physical source law without changing the spectrum, and what constants must a finite-message approximation pay? The trigger was recorded in `TRIGGERS.md` before retrieval.

**Sources distilled:** M. Lüscher, *Trivializing maps, the Wilson flow and the HMC algorithm*, [arXiv:0907.5491v3](https://arxiv.org/pdf/0907.5491v3), §§2.1–2.3 and 3.1–3.2: finite compact gauge-field flow gives an invertible smooth coordinate map and requires its Jacobian. Keita Sakai and Shoichi Sasaki, [arXiv:2211.15176v2](https://arxiv.org/pdf/2211.15176v2), §II.B, equations (3)–(4): spatial-only flow provides the relevant source construction. Neither source supplies the continuum uniform source bounds below; the SU(2) constants and physical normalization are derived here.

## 1. Geometry and physical normalization

Let the spatial lattice be a finite periodic three-dimensional cubic lattice, with periods at least four. Let \(E_s\) and \(P_s\) denote its spatial edge and plaquette sets. Set

\[
X=SU(2)^{E_s}\cong(S^3)^{E_s},\qquad
\mathcal E_k(U)=\sum_{p\in P_s}\left(1-w_p(U)\right),\qquad
w_p(U)=\eta_{k,p}\,\tfrac12\operatorname{ReTr}U_p.
\]

Here \(k\) is a fixed static spatial central twist, \(\eta_{k,p}\in\{\pm1\}\), and every factor \(S^3\) has the unit round metric. Haar measure is normalized product Haar measure. No temporal twist is inserted into the flow action. We use dimensionless flow time \(\tau\) and the convention

\[
\dot U=-\nabla\mathcal E_k(U),\qquad U(0)=U_0,
\qquad \Phi_\tau U_0=U(\tau).
\tag{PS5.1}
\]

An action multiplied by \(\beta\), or generators normalized differently, rescales \(\tau\); the constants below refer exactly to (PS5.1).

Let \(A_k\) be the actual gauge-projected positive physical transfer operator of PS1. Its positive Perron eigenfunction \(\Omega_k\) is Haar normalized, \(A_k\Omega_k=\lambda_{0,k}\Omega_k\), and

\[
\pi_k(dU)=\Omega_k(U)^2dU,\quad
P_k f=\Omega_k^{-1}(A_k/\lambda_{0,k})(\Omega_k f),\quad
H_k=-a^{-1}\log P_k.
\tag{PS5.2}
\]

These are fixed-sector vacuum normalizers. A mixture over static \(k\) must retain \(k\) and its actual mixture weights; nothing below replaces the separate \(\lambda_{0,k}\) by a common scalar.

The physical space consists of functions invariant under all local spatial gauge transformations. The commuting spatial center transformations \(C_h\), indexed by closed dual two-cycles, define the usual electric projectors

\[
\Pi_e=|\mathcal C|^{-1}\sum_{h\in\mathcal C}(-1)^{e\cdot h}C_h.
\]

The neutral vacuum complement is \(\operatorname{Ran}\Pi_0\cap1^\perp\); nonzero \(e\) sectors contain no vacuum component. No non-Gauss state is included as a physical source.

## 2. Exact physical source-law conjugacy

**Theorem PS5.1.** At every finite lattice and every finite real \(\tau\), \(\Phi_\tau\) is an orientation-preserving smooth diffeomorphism. It commutes with local gauge transformations and all \(C_h\). Define the actual pushforward law

\[
\pi_{k,\tau}=(\Phi_\tau)_*\pi_k,
\qquad
(\mathcal C_\tau f)(U)=f(\Phi_\tau U).
\]

Then \(\mathcal C_\tau:L^2(\pi_{k,\tau})\to L^2(\pi_k)\) is unitary, preserves constants and centering, and intertwines the physical Gauss and electric projections. Consequently

\[
P_{k,\tau}=\mathcal C_\tau^{-1}P_k\mathcal C_\tau,
\qquad H_{k,\tau}=\mathcal C_\tau^{-1}H_k\mathcal C_\tau
\tag{PS5.3}
\]

are the same physical dynamics in flowed coordinates. Every sector spectrum, positive-time norm, and centered source correlation is unchanged under this exact source-law map.

**Proof.** A smooth vector field on the compact finite-dimensional manifold \(X\) is complete. Unique solutions exist for all real times and \(\Phi_{-\tau}\) is the inverse of \(\Phi_\tau\). Smooth dependence on the initial state gives a diffeomorphism; its Jacobian starts at one and never vanishes, so it preserves orientation. Local gauge and center transformations are isometries of \(X\) and preserve \(\mathcal E_k\): a closed center operation multiplies every plaquette by an even number of signs, including the fixed central background. For each such isometry \(R\), \(\nabla\mathcal E_k(RU)=DR\nabla\mathcal E_k(U)\). Uniqueness of (PS5.1) yields \(R\Phi_\tau=\Phi_\tau R\).

The pushforward identity gives
\(\|\mathcal C_\tau f\|_{\pi_k}^2=\|f\|_{\pi_{k,\tau}}^2\), and invertibility makes the isometry onto. It sends one to one and preserves integrals. Equivariance gives the projector statements. Unitary conjugation proves (PS5.3), including the functional calculus for \(H_k\). Positivity preservation and the Markov property transfer because composition with a bijection preserves positive functions. For every pair of admitted sources,

\[
\langle f,e^{-tH_{k,\tau}}g\rangle_{\pi_{k,\tau}}
=\langle f\circ\Phi_\tau,e^{-tH_k}(g\circ\Phi_\tau)\rangle_{\pi_k}.
\]

In particular, every reflected source still depends only on its own physical time slice. This avoids the support failure of PS4. ∎

**What this does and does not repair.** Spatial flow is a legal exact source map. It is not a strict contraction on the full \(L^2\) source space: it is unitary when the actual law is transported. Functions of a few flowed coarse holonomies can depend on many original fine links, so the sparse bare-graph hypothesis of PS1 need not hold. That is a possible escape from PS1's source restriction, but no theorem here proves that those particular flowed sources have nonvanishing overlap with all low-energy physical states.

## 3. Exact Haar Jacobian and Perron factors

Write \(j_\tau(U)=\det D\Phi_\tau(U)>0\), relative to the product Riemannian/Haar volume. The Haar representation of the flowed vacuum is

\[
\Omega_{k,\tau}(V)
=\Omega_k(\Phi_{-\tau}V)\,j_{-\tau}(V)^{1/2}.
\tag{PS5.4}
\]

Thus \(\pi_{k,\tau}(dV)=\Omega_{k,\tau}(V)^2dV\), with norm one. If \(A_k(U,U')\) denotes the Haar kernel, its exactly conjugated kernel is

\[
A_{k,\tau}(V,W)
=A_k(\Phi_{-\tau}V,\Phi_{-\tau}W)
\sqrt{j_{-\tau}(V)j_{-\tau}(W)}.
\tag{PS5.5}
\]

It has the same Perron eigenvalue \(\lambda_{0,k}\), the same traces of powers when finite, and the same electric-sector decomposition. The square roots are necessary. Dropping them changes both the law and the physical inner product.

**Theorem PS5.2 (exact SU(2) Jacobian).** In the convention (PS5.1),

\[
\boxed{\log j_\tau(U)
=-12\int_0^\tau\sum_{p\in P_s}w_p(\Phi_v U)\,dv,\qquad
|\log j_\tau(U)|\le12|P_s||\tau|.}
\tag{PS5.6}
\]

**Proof.** The divergence of \(-\nabla\mathcal E_k\) is \(-\Delta\mathcal E_k\). A coordinate of a unit \(S^3\) satisfies \(\Delta x_\alpha=-3x_\alpha\). Each signed normalized plaquette trace is linear in each of its four distinct link quaternions, with all other links held fixed. Consequently
\(\Delta w_p=-12w_p\) and \(\Delta\mathcal E_k=12\sum_p w_p\). Liouville's formula for the flow Jacobian gives the equality in (PS5.6), including negative times by oriented integration. Since \(|w_p|\le1\), the bound follows. ∎

The full density can therefore carry a volume-dependent Jacobian even though each local flow force is bounded. No cancellation against the actual vacuum factor is assumed.

## 4. A volume-independent differential source budget

**Theorem PS5.3.** In three spatial dimensions,

\[
\boxed{\|\operatorname{Hess}\mathcal E_k(U)\|_{\rm op}\le16,\quad
e^{-16|\tau|}\|v\|\le\|D\Phi_\tau(U)v\|\le e^{16|\tau|}\|v\|.}
\tag{PS5.7}
\]

The constants are independent of the number of spatial sites, the static central background, and \(\beta\) in convention (PS5.1).

**Proof.** For a product-metric geodesic with initial velocity \(v=(v_e)\), each link quaternion has first derivative of norm \(\|v_e\|\) and second derivative \(-\|v_e\|^2U_e\). Quaternion multiplication by a unit quaternion is an isometry, and conjugation is an isometry. Applying the product rule twice to a plaquette gives

\[
\left|\operatorname{Hess}(1-w_p)(v,v)\right|
\le\sum_{e\in p}\|v_e\|^2
+2\sum_{\{e,f\}\subset p}\|v_e\|\|v_f\|
=\left(\sum_{e\in p}\|v_e\|\right)^2
\le4\sum_{e\in p}\|v_e\|^2.
\]

Each spatial edge lies in four spatial plaquettes, so summing yields
\(|\operatorname{Hess}\mathcal E_k(v,v)|\le16\|v\|^2\). The Hessian is self-adjoint, proving the operator bound. A variation field along the flow obeys the covariant linearization
\(\nabla_\tau Y=-\operatorname{Hess}\mathcal E_k\,Y\). Grönwall bounds its norm by \(e^{16|\tau|}\|Y(0)\|\). Apply the same argument to the inverse flow to obtain the lower bound. ∎

For every differentiable source \(f\) of finite coordinate gradient norm, (PS5.7), the chain rule, and the exact pushforward law imply

\[
\boxed{
e^{-32|\tau|}\mathbb E_{\pi_{k,\tau}}\|\nabla f\|^2
\le\mathbb E_{\pi_k}\|\nabla(f\circ\Phi_\tau)\|^2
\le e^{32|\tau|}\mathbb E_{\pi_{k,\tau}}\|\nabla f\|^2.}
\tag{PS5.8}
\]

The same inequalities extend by closure to the corresponding first-order Sobolev domains. The norm here is the product-group coordinate gradient, **not** \(\langle f,H_k f\rangle\). A relation to physical energy would require a separate comparison and its constants.

## 5. Refinement consequence and exact remaining gate

A fixed positive physical smoothing radius requires lattice flow time of order \(\tau\asymp\sigma^2/a^2\) for a diffusive spatial-flow convention. Therefore the elementary estimate (PS5.8) permits a source-derivative price \(\exp[O(\sigma^2/a^2)]\). It is finite at every lattice, but does not yield a refinement-uniform finite-message or Peter–Weyl source approximation.

The repaired gate is precise: use the exact flowed physical law \(\pi_{k,\tau}\), preserve all necessary Gauss/electric sectors and source Gram factors, and prove actual-law low-energy overlap plus a controlled finite-source tail at the chosen physical radius. Spatial-only flow removes the time-support obstruction of PS4. Its invertibility, the Jacobian, and the explicit derivative budget prevent it from being mistaken for a proof of a physical mass gap or of uniform source admission.

## 6. Scope and event accounting

This is one source-return event: PS4's time-support failure triggers an explicit original-law spatial construction, an exact unitary source/transfer map, and the quantitative SU(2) constants \(12\) and \(16\). The quoted general flow facts, equivariance corollaries, Jacobian and derivative estimates are not counted as separate cycles. Proof review, executable finite diagnostics and source lookup all contribute zero extra cycles. No Wilson Gibbs sample, Lean run, external-model review, or physical mass-gap claim is made.

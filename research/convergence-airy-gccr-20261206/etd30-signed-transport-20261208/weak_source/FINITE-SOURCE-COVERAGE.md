# ETD30-W4/W5 — actual source matrices, envelopes, and a paid coverage limit

2026-12-08. Status: **PROVED-DRAFT finite-source and approximation adapters**. All matrices and norms use the same actual source law. Actual Wilson bounds for these matrices, envelopes, and approximation errors along refinement are **OPEN**.

## 1. W4 obstacle: bounded basis elements do not control their normalized span

The source-compressed Gram criterion in ETD28B is retained: a Hermitian signed source matrix must be bounded relative to its actual Gram matrix. Checking only individual sources can miss interference. The new question is how a bounded-marker weak-reserve estimate can **supply** such a matrix bound for an entire specified physical span.

**Retrieved mechanism.** Cohen–Migliorati, [arXiv:1608.00512v1](https://arxiv.org/pdf/1608.00512v1), section 1, equations (8)–(9), define the basis-independent sum of squared orthonormal functions and record that its integral equals the dimension. Their weighted sampling measure is not substituted for the actual Wilson measure here. The envelope below is used only to price normalized sources under the unchanged actual law.

Let `rho` be the actual outer law and `b_omega=E[s|omega]` as in `SOURCE-LIFT.md`. Choose a finite family of **legal exterior** functions `phi_j`, independent of the target label and depending only on links outside both private seam strips. Write the row vector `Phi=(phi_1,...,phi_d)` and

\[
G=E_\rho[\Phi^*\Phi],\qquad
H=E_\rho[b_\omega\Phi^*\Phi],\qquad
A_E=E_\rho[\mathbf1_E\Phi^*\Phi].
\tag{1.1}
\]

All null functions are removed before taking inverses. Equivalently, work on the support of `G`. For `f=Phi c`, the exact physical square-source response is

\[
b_{|f|^2}=\frac{c^*Hc}{c^*Gc}.
\tag{1.2}
\]

This is direct conditioning under the original measure. It agrees with the prior orbit-invariant source formula whenever that formula applies to this legal source; there is no new assertion that every retained detector or every quotient function is a legal source.

### Theorem W4.1 — exceptional-set matrix pays all interference

If `0<=a<=1`, `|b_omega|<=a` on `E^c` and `|b_omega|<=1` everywhere, then in Hermitian order

\[
-aG-(1-a)A_E\ \preceq\ H\ \preceq\ aG+(1-a)A_E.
\tag{1.3}
\]

Consequently the worst normalized bias in the entire source span satisfies

\[
q_V:=\|G^{-1/2}HG^{-1/2}\|_{\rm op}
\le a+(1-a)\vartheta_V(E),
\quad
\vartheta_V(E)=\|G^{-1/2}A_EG^{-1/2}\|_{\rm op}\in[0,1].
\tag{1.4}
\]

The matrix `A_E` is positive and `A_E<=G`; (1.3) follows by integrating the scalar pointwise bounds against `|Phi c|^2` for every complex `c`. Thus (1.4) includes every cross term and does not rely on diagonal tests.

The actual Christoffel envelope of the span is

\[
K_V(\omega)=\Phi(\omega)G^{-1}\Phi(\omega)^*
=\sum_{j=1}^d|e_j(\omega)|^2,
\quad E_\rho K_V=d,
\tag{1.5}
\]

where `(e_j)` is any actual `L^2(rho)` orthonormal basis. Cauchy–Schwarz gives `|f(omega)|^2<=K_V(omega)` for every unit vector `f in V`. Hence

\[
\vartheta_V(E)\le
\min\left\{1,\int_E K_V\,d\rho\right\}
\le\min\left\{1,\inf_{R>0}
\left[R\rho(E)+\int K_V\mathbf1_{\{K_V>R\}}\,d\rho\right]\right\}.
\tag{1.6}
\]

In particular, an essential bound `K_V<=K_*` yields `vartheta_V(E)<=min(1,K_*rho(E))`. The trace bound in (1.6) can be loose; the exact matrix norm in (1.4) is the stronger finite certificate.

If W1 supplies only the integrated certificate `||b_omega||_2<=tau`, then W3 instead gives the valid uniform bound

\[
q_V\le\min\left\{1,\inf_{R>0}
\left[R\tau+\int K_V\mathbf1_{\{K_V>R\}}\,d\rho\right]\right\}.
\tag{1.7}
\]

Thus the earlier exact Gram criterion is now connected to a concrete weak-reserve event and to a measurable source-envelope budget.

### A separate terminal-transport matrix

For a finite terminal insertion span under `pi_n`, define `G` there, and put

\[
H^{\rm tr}_{ij}=\langle S\phi_i,S\phi_j\rangle_{\pi_0}.
\]

If `B` is a bounded-cap certificate for `S` from W1, the clipping argument gives

\[
0\preceq H^{\rm tr}\preceq\chi_V^2G,
\qquad
\chi_V=\min\left\{1,\inf_{A>0}
\left[A\sqrt B+
\left(\int K_V\mathbf1_{\{K_V>A^2\}}\,d\pi_n\right)^{1/2}\right]\right\}.
\tag{1.8}
\]

If `K_V` is essentially bounded, `chi_V<=sqrt(B||K_V||_infinity)` after truncating at that cap. This positive transport matrix is **different** from the signed exterior-source matrix `H` in (1.1). A physical observable can use (1.8) only after its correct endpoint insertion representation is established.

### Exact rare-span control

On a probability space with an event `E` of probability `p in (0,1)`, take

\[
\phi_1=1,\qquad \phi_2=1+\varepsilon\mathbf1_E,
\quad \varepsilon\ne0.
\]

Both bare functions are bounded by two when `0<epsilon<=1`. Nevertheless their span contains `1_E/sqrt(p)`, and its envelope is exactly

\[
K_V=\frac{\mathbf1_E}{p}+\frac{\mathbf1_{E^c}}{1-p}.
\tag{1.9}
\]

For `b_omega=1_E`, the two individual bare source biases tend to zero with `p`, while the span has `q_V=1` and `vartheta_V(E)=1`. The actual Gram determinant is `epsilon^2 p(1-p)`. Small coordinates or nearly coincident raw basis functions do not make the normalized source span small. This is an exact finite inference test, not a physical Wilson realization.

## 2. W5 obstacle: finite certificates and a dense union do not imply a uniform gap

Increasing the representation cutoff or the number of basis sources changes both the actual Gram matrix and the source envelope. Density alone cannot justify moving a supremum over normalized sources through a continuum or long-chain limit.

**Retrieved mechanism.** Baez, [arXiv:gr-qc/9411007v1](https://arxiv.org/pdf/gr-qc/9411007v1), section 2, Lemmas 1–3, constructs the fixed-graph gauge-invariant spin-network basis using Peter–Weyl and vertex intertwiners. We use only this finite-graph source construction. The continuum generalized Haar space in that paper is not the interacting Wilson continuum theory, and no physical Hamiltonian or spectral conclusion is imported.

### Proposition W5.1 — a legitimate finite physical source class

Let `Gamma` be a fixed finite graph consisting entirely of links outside both original private seam strips. Choose closed gauge-invariant Wilson-loop polynomials or finite spin-network functions on `Gamma`, with fixed representation labels and intertwiners, and with no explicit target-label dependence. They are bounded continuous functions and hence define legal nonnegative square sources `g=|f|^2`. Their arbitrary finite linear span is covered by (1.1)–(1.7), after quotienting actual null functions.

For a fixed finite lattice, finite coupling, and the original positive pooled twist prior, the marginal law of the retained graph has a strictly positive continuous density relative to graph product Haar measure. To see this, integrate the positive continuous finite Wilson density over compact omitted links and sum the finite positive prior. The resulting density is continuous and strictly positive on a compact space, so its minimum and maximum are finite and nonzero. Gauge invariance is preserved by integrating omitted links. The finite-graph spin-network span is therefore dense in the actual gauge-invariant `L^2` space on that graph: apply fixed-graph Peter–Weyl density and equivalence of the two finite-volume norms.

This argument pays only **fixed-volume qualitative density**. Its upper and lower density bounds depend on the lattice and coupling; they provide no useful uniform comparison along refinement. In particular, Haar orthogonality does not make `G=I` in the actual measure. The graph restriction also does not assert coverage of sources that cross the integrated seams, charged/electric sectors, or every physical operator.

### Theorem W5.2 — the explicit approximation budget

Let `C` be a specified family of normalized legal exterior functions in the actual Hilbert space. For an actual finite source span `V_d`, let `P_d` be its actual orthogonal projection and set

\[
\eta_d=\sup_{f\in C}\|f-P_df\|_2.
\tag{2.1}
\]

If its full source certificate is `q_{V_d}`, then

\[
\sup_{f\in C}\left|E[b_\omega |f|^2]\right|
\le\min\{1,q_{V_d}+2\eta_d\}.
\tag{2.2}
\]

Indeed, multiplication by `b_omega` is an `L^2` contraction. With `v=P_df` and `e=f-v`,

\[
|\langle f,M_bf\rangle-\langle v,M_bv\rangle|
\le\|e\|_2(\|f\|_2+\|v\|_2)\le2\eta_d,
\]

while `|<v,M_bv>|<=q_{V_d}||v||_2^2<=q_{V_d}`. For the distinct terminal-transport problem, the analogous bound is

\[
\sup_{f\in C}\|Sf\|_2\le\min\{1,\chi_{V_d}+\eta_d\}.
\tag{2.3}
\]

All projections and errors are under the actual measure; an unpriced Haar projection cannot replace them.

Along varying lattices of spacing `a`, let `alpha_a` be the good-outer conditional marker bound, `epsilon_a` the actual failure probability, `K_{d,a}` the actual source envelope, and `eta_{d,a}` the actual approximation error. A sufficient source-uniform route is an explicitly chosen `d(a)` and `R_a` for which

\[
\alpha_a\longrightarrow0,\qquad
R_a\epsilon_a+\int K_{d(a),a}\mathbf1_{\{K_{d(a),a}>R_a\}}\,d\rho_a
\longrightarrow0,\qquad
\eta_{d(a),a}\longrightarrow0.
\tag{2.4}
\]

Equations (1.4), (1.6), and (2.2) then give uniform bias decay on that **specified** source class. The same formula works with `R_a tau_a` instead of `R_a epsilon_a` when using (1.7). Every scale-dependent term is displayed; none is supplied by formal density alone.

On one fixed Hilbert space, a compact normalized source family and a nested dense sequence of subspaces have `eta_d->0` uniformly: cover the compact family by a finite norm net, approximate that net, and use the contraction of `I-P_d`. This is a source-family compactness assumption, not compactness of the whole unit sphere, nor a proof uniform in lattice spacing.

### Exact strong-versus-norm diagnostic

On `L^2([0,1],dx)`, let `M_n f=1_[0,1/n] f`. Then `||M_n||_{2->2}=1`, while

\[
\sup_{|f|\le1}\|M_nf\|_2\le n^{-1/2}\longrightarrow0
\]

and `M_n f->0` for every fixed `L^2` function by absolute continuity of its squared integral. The normalized rare sources `sqrt(n) 1_[0,1/n]` retain unit norm after `M_n`. This is an operator-level logical counterexample; `M_n` is not claimed to be a positive-density Wilson conditional kernel.

The executed finite controls also use the strictly positive five-state even kernels of W1, with the trap mass tending to zero and small cross-block mixing. They exhibit the same distinction: a small bounded-cap transport certificate can coexist with a near-unit odd `L^2` norm, and the source envelope detects exactly the rare direction. These finite kernels are interface diagnostics, not interacting Wilson samples.

## 3. What this chain has and has not advanced

W1 replaces a fixed error-floor bookkeeping device by a profile evaluated at the amplitude/accuracy being claimed. W2 and W3 identify the exact likelihood/tail price of changing from that bounded marker to normalized sources. W4 turns the price into a full actual Gram inequality for a concrete finite physical source span. W5 supplies an explicit criterion for extending the span while retaining control.

The resulting actual-law program still needs mesoscopic profile/reserve estimates, actual source Gram or tail estimates, and a justified refinement approximation budget. Full neutral/electric spectral coverage, physical-time identification, spatial extension, and continuum construction remain open. No inference from a finite or bounded-source estimate to a physical mass gap is made.

# BC1 — Thermal carrier dimensions force large boundary Schmidt rank

**PROVED-DRAFT; actual Wilson application CONDITIONAL on CONTRACT (PW).**
This is a necessary admission result for a trial across the prescribed
original-link cut. It does not estimate a physical spectral gap.

## Obstacle and source return

ETD39 identifies a necessary charge scale but does not identify the
representation carriers or the multiplicity wave functions. Merely listing
thermal labels is not a low-rank construction. Donnelly's complete
representation/partial-trace derivation, arXiv:1109.0036v2, Section II,
equations (14)–(32), and the original-edge version in Van Acoleyen et al.,
arXiv:1511.04369v2, Appendix A, supply the decomposition mechanism.
We apply it to the actual **kinetic-image** full spectral window and retain
arbitrary correlations between vertices and all multiplicity spaces.

## 1. Exact representation decomposition on the original cut

Let \(S=\{x_1,\dots,x_s\}\) be any chosen set of mixed boundary vertices.
Partial actions at distinct vertices commute, including on a shared link,
because they are left and right actions there. Decompose
\[
\mathcal H_L=\bigoplus_{\mathbf m}
 V_{\mathbf m}\otimes\mathcal M_{L,\mathbf m},\quad
\mathcal H_R=\bigoplus_{\mathbf m}
 V_{\mathbf m}^*\otimes\mathcal M_{R,\mathbf m},\qquad
d_{\mathbf m}=\prod_{i=1}^s(m_i+1).
\tag{1}
\]
Zero multiplicity means the summand is absent. The other boundary and
interior constraints remain in the multiplicity spaces; no independence
or tensor factorization of those spaces is asserted.

A normalized physical vector has the unique form
\[
\psi=\sum_{\mathbf m}\sqrt{p_{\mathbf m}}
       \omega_{\mathbf m}\otimes\zeta_{\mathbf m},\qquad
\omega_{\mathbf m}=d_{\mathbf m}^{-1/2}
       \sum_{j=1}^{d_{\mathbf m}}e_j\otimes e_j^*,
\quad \|\zeta_{\mathbf m}\|=1.
\tag{2}
\]
Phases can be absorbed into \(\zeta_{\mathbf m}\). This follows from Schur's
lemma: the invariant subspace of
\(V_{\mathbf m}\otimes V_{\mathbf n}^*\) is zero unless
\(\mathbf m=\mathbf n\), and is then the one-dimensional singlet.
The countable sum converges in Hilbert norm. Taking a partial trace gives
\[
\rho_L=\bigoplus_{\mathbf m}p_{\mathbf m}
       \frac{I_{d_{\mathbf m}}}{d_{\mathbf m}}
       \otimes\sigma_{L,\mathbf m},\qquad
\sigma_{L,\mathbf m}=\operatorname{Tr}_{\mathcal M_R}
 |\zeta_{\mathbf m}\rangle\langle\zeta_{\mathbf m}|.
\tag{3}
\]
This identity is unconditional group kinematics; its Wilson consequences
below use the actual occupation input.

## 2. Collective carrier bound without independent vertices

Suppose a normalized \(\psi\in\operatorname{ran}F_\theta\) satisfies
\(\Pr_\psi(m_i+1<t)\le\epsilon\) at every selected vertex, with
\(t\ge1\). For \(0<\delta<1\), let \(B\) be the event that more than
\(\delta s\) vertices violate this inequality. Summing indicator
expectations and applying Markov gives
\[
\Pr_\psi(B)\le\epsilon/\delta.
\tag{4}
\]
On \(B^c\), \(d_{\mathbf m}\ge t^{(1-\delta)s}\). Split (3) into bad
and good positive operators. The bad part has trace at most
\(\epsilon/\delta\); every good-block eigenvalue is at most
\(t^{-(1-\delta)s}\), since \(p_{\mathbf m}\le1\) and
\(\|\sigma_{L,\mathbf m}\|\le1\). Therefore the sum of the largest
\(R\) eigenvalues obeys
\[
\boxed{\quad
 K_R(\rho_L)\le
 \min\{1,\epsilon/\delta+R\,t^{-(1-\delta)s}\}.
 \quad}
\tag{5}
\]
The estimate remains true with perfectly correlated charges. It uses no
tail estimate for a product of independently sampled boundary labels.

For every normalized vector \(v\) of Schmidt rank at most \(R\),
\(|\langle\psi,v\rangle|^2\le K_R(\rho_L)\). A direct proof: the left
Schmidt support of \(v\) is a projection \(P\) of rank at most \(R\),
so Cauchy–Schwarz gives
\(|\langle\psi,v\rangle|^2\le\|(P\otimes I)\psi\|^2
=\operatorname{Tr}(P\rho_L)\), bounded by the largest-eigenvalue sum.
The usual truncated Schmidt vector attains the bound. This proof also
works for separable infinite-dimensional Hilbert spaces because
\(\rho_L\) is positive trace class and \(P\) is finite rank.

Using (PW), one can set
\[
\epsilon=C_{\rm PW}\theta^{-1}
                    (t/\sqrt\beta)^{6/5}.
\tag{6}
\]
At a fixed tolerated \(\epsilon\) and fixed \(\theta>0\), choose
\(t=c\sqrt\beta\) with
\(C_{\rm PW}\theta^{-1}c^{6/5}\le\epsilon\). Then a nonvanishing
fidelity requires
\[
R\gtrsim(c\sqrt\beta)^{(1-\delta)s}
\tag{7}
\]
provided the desired fidelity is greater than \(\epsilon/\delta\).
This is a lower bound on the **total raw-cut Schmidt rank**. An invariant
tensor implementation can store the fixed singlets symbolically; the bound
does not say that the same number of independent variational parameters
must be stored.

## 3. Entropy consequence and its physical limitation

The exact entropy decomposition is
\[
S(\rho_L)=H(p)+\sum_{\mathbf m}p_{\mathbf m}\log d_{\mathbf m}
                +\sum_{\mathbf m}p_{\mathbf m}S(\sigma_{L,\mathbf m}).
\tag{8}
\]
With the same one-vertex lower occupation,
\[
\boxed{S(\rho_L)\ge(1-\epsilon)s\log t.}
\tag{9}
\]
The result is valid also if the left side is infinite. At
\(t=c\sqrt\beta\), its compulsory carrier contribution is of order
\(s\log\beta\). The entropy convention is the original-link tensor
factorization before the shared Gauss constraint. It is not a claim about
operationally distillable entanglement, an invariant continuum entropy,
or a mass scale.

For U(1), every irreducible carrier has dimension one, so this particular
carrier lower bound disappears. Charge-distribution and multiplicity
entropy can remain. The non-Abelian carrier degeneracy identifies a real
representation difference; no dynamical contraction follows from it.

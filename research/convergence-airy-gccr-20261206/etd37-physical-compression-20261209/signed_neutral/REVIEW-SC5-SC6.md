# Scoped cold review of SC5 and SC6

**Reviewer:** `signed_neutral37`, same-model cross-agent mathematical review.
**Review date:** 2026-12-09 UTC.
**Event credit:** zero. This review is not a new obstacle–retrieval–return event, an independent external-model audit, or a formal verification.

## Scope and disposition

I read the complete saved proofs in:

- `../spatial_compression/SC5-FULL-WILSON-MAGNETIC-CONTROL.md`;
- `../spatial_compression/SC6-CROSSED-THETA-CUTOFF-OBSTRUCTION.md`.

I also read SC1 and SC4 to check which cut representation and which retained operator the new fixed-graph controls concern. SC5 is the shared-vertex figure-eight. The shared-edge theta covariance and spectrum are in SC6, not an unstated extension of SC5.

**No blocking mathematical issue found in the displayed fixed-graph claims.** One local wording correction was sent to the author: SC6's normalized spectral threshold must avoid the normalized products obtained from (6.18), rather than its unnormalized eigenvalues. No new numerical test was needed: the relevant risks were exact Haar normalizations, the full-kernel domination, the singlet projection, and the distinction between interface charge and normal-coordinate angular momentum. These can be checked directly from the proofs.

The novelty boundary in the amended SC5 introduction is appropriate: the incoming exact graph reduction and angular fusion rules count zero. This review does not independently recertify the event ledger or the retrieved external papers. It checks the supplied mathematical arguments and their scope.

## 1. SC5: normalized local limit and global Hilbert–Schmidt control

Probability Haar in the quaternion exponential chart has exactly

\[
j_\beta(x)=\frac{\beta^{-3/2}}{2\pi^2}
\left(\frac{\sin(|x|/\sqrt\beta)}{|x|/\sqrt\beta}\right)^2.
\]

Together with
\(z_\beta\sim\sqrt{2/\pi}\,\beta^{-3/2}\), this gives the one-increment density coefficient
\((2\pi)^{-3/2}\), not an arbitrary rescaling of the covariance. The finite-\(L\) final-convolution argument establishes the local density limit, including compact-uniform convergence. It uses a fixed number of increments; no result uniform in growing path length is implicit.

The global step is sufficient for operator convergence. Probability convolution gives
\(\|p_\beta^{*L}\|_\infty\le C\beta^{3/2}\), the two square-root Haar factors contribute at most a constant times \(\beta^{-3/2}\), and each exact magnetic half factor satisfies

\[
m_\beta(\exp(x/\sqrt\beta))
\le \exp(-|x|^2/\pi^2).
\]

Consequently the complete transformed kernel, including the far part of the growing chart, has the claimed common Gaussian majorant. Its square is integrable on \(\mathbb R^6\). This proves Hilbert–Schmidt, hence operator-norm, convergence of the full zero-extended operator. It is strong enough to cover a beta-dependent normalized source; it is not merely convergence of finitely many matrix elements.

The embedding is exactly equivariant for conjugation, whose adjoint action is ordinary \(SO(3)\) rotation of the chart. Thus the same fixed diagonal-rotation projector can be used before and after taking the limit. The projection and tensor-product steps preserve operator-norm convergence. The positive raw Perron vector is gauge invariant by uniqueness, so the limiting Perron normalization is the actual physical one.

## 2. SC5: complete Hermite and singlet spectra

For the one-dimensional Gaussian kernel, the constants in the generating-function calculation obey

\[
a=\frac{L+2}{4L},\quad b=\frac1L,\quad
\gamma=\sqrt{4a^2-b^2},\quad d=a+\gamma/2,
\]

\[
\frac{b}{2d}=\rho_L,\qquad
(2Ld)^{-1/2}=\sqrt{\rho_L},
\qquad
\rho_L=\frac{L+2-\sqrt{L^2+4L}}2.
\]

Completing the square therefore gives the complete Hermite eigenvalues \(\rho_L^{n+1/2}\). In three dimensions the degree \(2k+\ell\) harmonic component has eigenvalue \(\rho_L^{3/2+2k+\ell}\). An invariant in two angular irreducibles exists exactly when their \(\ell\)'s agree, and then has multiplicity one. This yields

\[
\lambda_\infty=\rho_L^3,\qquad
\operatorname{spec}(A_\infty/\lambda_\infty)
=\{\rho_L^{2(k_1+k_2+\ell)}\}.
\]

The first non-Perron level is \(\rho_L^2\), with the two radial excitations and the paired \(\ell=1\) singlet giving its three states. The level multiplicity \((n+1)(n+2)/2\) follows by counting triples. The spectrum is complete because the Hermite basis is complete, not because selected low modes happened to match a quadratic approximation.

The charge \(q=2\ell\) at the shared vertex is the partial conjugation representation. Its projector is unchanged under the rotation-equivariant embedding. Consequently the complement-norm limit in (5.14) controls all radial multiplicities and all higher angular channels together. The beta-independent cutoff conclusion is valid for each fixed requested tail tolerance. It does **not** bound individual raw Peter–Weyl edge labels.

## 3. SC6: exact theta kernel and tangent covariance

The path lengths \(3,3,1\) and variables \(U=AC^{-1}\), \(V=BC^{-1}\) give an exact reduced Markov action

\[
(U,V)\longmapsto(aUg,bVg),
\]

with independent central laws \(p_\beta^{*3}\), \(p_\beta^{*3}\), and \(p_\beta\). Solving for the two independent left increments, cycling their central densities, and replacing \(g\) by \(g^{-1}\) gives the displayed kernel (6.2). This checks the shared-edge orientation and the normalization of its common integral. The commuting positive kinetic factors also justify the positive path spectrum \(c_n^3c_m^3c_l\) without a truncated spin calculation.

At tangent scale, the two increments are \(a+g\) and \(b+g\), with independent variances \(3I_3,3I_3,I_3\). Thus

\[
\Sigma=\begin{pmatrix}4&1\\1&4\end{pmatrix}\otimes I_3.
\]

The sign of the common increment in the final-convolution integral is immaterial because its centered Gaussian law is symmetric, but its shared occurrence is essential: replacing the covariance by \(4I_6\) would be incorrect. The chart coefficient in (6.15) is exactly \((2\pi^2)^2\). The upper bound \(\|k_\theta\|_\infty\le C\beta^3\) cancels the six-dimensional endpoint Haar scale, and the four magnetic half factors supply an integrable squared majorant on \(\mathbb R^{12}\). Therefore the full theta Hilbert–Schmidt limit is paid, including remote chart regions and arbitrary normalized sources.

The orthogonal normal coordinates have variances \(3\) and \(5\). They preserve both the magnetic quadratic form and simultaneous rotations. Hence the limiting physical spectrum is exactly

\[
(\rho_3\rho_5)^{3/2}
\rho_3^{2k_3+\ell}\rho_5^{2k_5+\ell}.
\]

Since \(\rho_3>\rho_5\), the largest non-Perron normalized value is \(\rho_3^2\), rather than the paired angular value \(\rho_3\rho_5\). The text's first-ratio value is correct.

## 4. SC6: actual charge deletion and true Perron payment

For the specified spatial cut, the right block is the complete length-three \(B\) path. Its representation label is \(m\) at both mixed vertices, so the retained projector is the full \(V\)-coordinate Peter–Weyl projector. This is distinct from the normal-coordinate angular \(\ell\) of the limiting oscillator.

The exact addition formula gives

\[
\|P_{m\le J}m_\beta\|_{\mathrm{HS}}^2=d_Jz_\beta.
\]

Because the kinetic operator is a positive contraction commuting with the projector, and \(M=m_\beta\otimes m_\beta\), the operator bound
\(\|A_{\theta,J}\|\le d_Jz_\beta\) follows on the full physical domain. This is an upper bound on the complete retained positive operator, not a numerical statement about a few source vectors.

I checked the cap-trial powers and exponent in (6.10). The three-fold density uses two cap volumes, two small increments and a third increment of angle at most \(5r\), giving the exponent \(27a^2/2\). The shared-edge integral then contributes one more cap volume and one increment. The two endpoint magnetic factors and the normalized product-cap trial yield

\[
c_*=c_H^7a^{21}C_z^{-7}\exp(-57a^2/2).
\]

Thus the beta-uniform positive lower bound for the actual Perron root is proved without using the subsequent asymptotic spectrum. Since \(d_J=O((J+1)^3)\) and \(z_\beta\asymp\beta^{-3/2}\), every \(J=o(\sqrt\beta)\) makes the relative retained norm vanish. The formula for \(w_\beta\) is correctly normalized, and its projected norm is exactly the retained-transfer expectation in the true Perron vector. The maximal omitted-tail conclusion therefore concerns a genuine physical operator, not merely failure of a sufficient bound.

## 5. Limits that must remain visible in any synthesis

- The fixed-graph conclusions do not extend uniformly to growing spatial volume, increasing path lengths, spatial gluing, or torus winding sectors. Neither graph has the target's noncontractible electric sectors.
- SC5's beta-independent transmitted angular cutoff applies at fixed error tolerance. If a later \(N\)-step argument demands a tolerance shrinking with the lattice spacing, the cutoff and the convergence threshold can both vary. The present fixed-\(J\) limit gives no uniform estimate for that regime.
- A fixed normalized spectral threshold has a finite limiting count away from limiting eigenvalues. In SC6 these excluded values are the **normalized** products \(\rho_3^{2k_3+\ell}\rho_5^{2k_5+\ell}\). The initial saved wording referred to the unnormalized display (6.18); the author was asked to correct it.
- The low-energy count and the charge obstruction are compatible. A small number of actual low-energy vectors can spread over an increasing number of raw representation labels. No rank claim for retained bulk multiplicities follows from either result.
- The analogous Abelian controls are necessary and properly restrict the physical interpretation. Neither local contraction nor the raw-charge obstruction alone detects non-Abelian confinement.
- The beta limit should be called the large-beta limit; in Wilson terminology this is the weak bare-coupling regime. This terminological point does not change any proof.

No mass gap, continuum limit, uniform physical-time source compression, or finite matrix certificate for the target lattice is established by this review.

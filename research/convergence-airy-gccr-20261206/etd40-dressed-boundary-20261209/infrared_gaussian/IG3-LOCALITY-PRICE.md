# IG3 — a local magnetic action is not a local vacuum precision

2026-12-09. **PROVED-DRAFT**. Complete massive scalar Gaussian controls, not estimates under the Wilson measure. All oscillator modes are kept. This return distinguishes finite spatial precision range, finite covariance range, and Euclidean integration depth.

## 1. Trigger and primary proof read

IG2 produces a nonlocal boundary action by integrating a local slab. It does not justify replacing that action by a fixed-range magnetic ansatz, nor identify the resulting preparation with a fixed-depth spatial circuit.

After recording IG3, read Cramer–Eisert, *Correlations, spectral gap, and entanglement in harmonic quantum systems on generic lattices*, [arXiv:quant-ph/0509167v3](https://arxiv.org/pdf/quant-ph/0509167): covariance derivation (12)–(20), range-of-powers lemma and proof of theorem1 in section3.1, and the complete analytic matrix-function proof of theorem6 in section3.4, pp.15–17. The proof pays matrix-function tails using polynomials of a finite-range interaction. Its decay constants depend on the spectral interval; they are not automatically cutoff-uniform.

Here a direct Fourier/heat-integral calculation gives the relevant continuum scale, and an all-mode determinant gives an obstruction rather than silently using a lattice-uniform correlation length.

## 2. The required square root has a genuine physical range

For the continuous-time massive scalar in three spatial dimensions,

\[
 D=-\Delta+m^2,\qquad W=\sqrt D,\qquad
 \langle\phi(x)\phi(y)\rangle=\tfrac12 W^{-1}(x,y).
\]

The half-space integration of IG2 gives \(W\), not \(D\). For \(r=|x-y|>0\), Schwinger integration gives

\[
 \boxed{\tfrac12W^{-1}(x,y)=\frac{m}{4\pi^2 r}K_1(mr),\qquad
 W(x,y)=-\frac{m^2}{2\pi^2r^2}K_2(mr).}
\tag{1}
\]

To prove the first formula, use
\(W^{-1}=\pi^{-1/2}\int_0^\infty s^{-1/2}e^{-sD}\,ds\)
and the heat kernel \((4\pi s)^{-3/2}e^{-r^2/(4s)}\). For the second, use

\[
 W-mI=\frac1{2\sqrt\pi}\int_0^\infty
               e^{-m^2s}(I-e^{s\Delta})s^{-3/2}\,ds.
\]

The defining integral
\(\int_0^\infty s^{-\nu-1}e^{-m^2s-r^2/(4s)}ds
 =2(2m/r)^\nu K_\nu(mr)\)
then gives (1). These equalities are off diagonal; no omitted diagonal contact term is used as an operator identity.

At short distance the covariance is \(1/(4\pi^2r^2)\) and the precision kernel is \(-1/(\pi^2r^4)\). At long distance both have the massive exponential \(e^{-mr}\) with their respective powers of \(r\). The physical scale is \(m^{-1}\), corresponding to \(O((ma)^{-1})\) lattice steps. A lattice band independent of \(a\) does not approximate this whole vacuum simply because the underlying action has nearest-neighbor couplings. For \(m=0\) the power laws persist to long distance.

## 3. Any fixed-range translation-invariant precision loses full Rayleigh reserve

Use the **actual nearest-time** model of IG2, with \(L,m>0\) fixed and \(a=L/n\). Write

\[
 \Gamma_a(k)=a^{-1}\gamma_{ma}(k/n),\qquad
 \gamma_\mu(q)=2\sqrt{S(q)+\mu^2/4}\sqrt{1+S(q)+\mu^2/4},
 \quad S(q)=\sum_i\sin^2(\pi q_i).
\]

Let \(B_a>0\) be any translation-invariant real symmetric precision whose range is at most a fixed integer \(R\) lattice links. Its scaled symbol \(b_a(q)=aB_a(q)\) lies in a fixed finite-dimensional space \(\mathcal T_R\) of trigonometric polynomials. The coefficients may depend on \(a\) without restriction.

### IG3.1 — fixed-range precision obstruction

There exists \(c_R>0\), depending only on the allowed finite range, such that every such family satisfies

\[
 \liminf_{a\to0}\frac{-\log\mathcal F(B_a)}{n^3}\ge c_R>0.
\tag{2}
\]

Consequently, for every fixed positive physical time,

\[
 \mathcal F(B_a)\to0,\qquad \mathcal R_t(B_a)\to0.
\tag{3}
\]

**Proof.** Let \(g(r)=\log\cosh(\frac12\log r)\). The exact cost is

\[
 \frac{-\log\mathcal F(B_a)}{n^3}
 =\frac1{n^3}\sum_{k\in\mathbb Z_n^3}
                   g\!\left(\frac{b_a(k/n)}{\gamma_{ma}(k/n)}\right).
\tag{4}
\]

One can take

\[
 c_R=\inf_{b\in\mathcal T_R,\ b\ge0}
          \int_{[-1/2,1/2]^3}g\!\left(\frac{b(q)}{\gamma_0(q)}\right)dq,
\tag{5}
\]

with the nonnegative extended integral convention; the zero polynomial has infinite cost. We prove its positivity and the lower limit together.

For a sequence of polynomials with bounded average cost, their coefficient norms must be bounded. Otherwise normalize by the diverging norm and pass to a nonzero limiting trigonometric polynomial \(p\). Positivity on increasingly dense grids implies \(p\ge0\). It is strictly positive on an open set of positive measure. On a compact subregion of that set the ratio to the bounded target \(\gamma_{ma}\) tends to infinity, forcing the average cost to diverge, a contradiction. The identical argument works for the integral in (5).

With bounded coefficients, take a uniformly convergent subsequence \(b_a\to b\). Bounded cost also excludes the zero limiting polynomial: on any positive-measure compact region away from \(q=0\), the ratios would tend uniformly to zero and \(g\) would tend to infinity. On compact regions avoiding the zero sets of the resulting nonzero \(b\) and \(\gamma_0\), the summands converge uniformly and their grid averages converge to the integral. Taking an increasing exhaustion of these regions and using nonnegativity yields the lower semicontinuity needed for (5). A nonzero trigonometric polynomial has zero set of measure zero. If the infimum in (5) were zero, its limiting polynomial would agree with \(\gamma_0\) almost everywhere and hence everywhere by continuity. This is impossible: \(\gamma_0(q)=2\pi|q|+o(|q|)\) at the origin, whereas a trigonometric polynomial is smooth. Thus \(c_R>0\). This proves (2). The actual fixed-box heat factor in IG1(3) is uniformly finite by IG2, giving (3). ∎

This theorem concerns fixed **lattice** range, not a fixed physical range or a range growing with refinement. It also does not assert the optimal growth rate of \(R(a)\). The exact aggregate criterion remains IG1(4).

### A concrete local magnetic ansatz

Consider \(B_a=\alpha a(-\Delta_a+m^2)\), which is the scalar Gaussian counterpart of multiplying by a local magnetic action. Even allowing \(\alpha\) to be reoptimized separately at each cutoff, the complete \(L=4,m=1,t=1\) calculation gives:

| \(n\) | Optimized \(\alpha\) | \(-\log\mathcal F\) per mode | \(\log\mathcal R_1\) |
| ---: | ---: | ---: | ---: |
| 8 | 0.663491 | 0.00217171 | −1.083010 |
| 16 | 0.670416 | 0.00275123 | −11.197046 |
| 32 | 0.672338 | 0.00298205 | −97.593739 |
| 64 | 0.672836 | 0.00305486 | −800.648941 |

This **NUMERICAL-DIAGNOSTIC** illustrates (2); the positive asymptotic constant is not interval-certified here. The actual physical gap tends to \(1\) throughout.

## 4. Fixed-depth local Gaussian circuits: a different obstruction

A precision of finite range can have covariance of infinite range. In this paragraph all trial means are zero. A finite-depth spatial Gaussian unitary circuit generated by quadratic forms without linear displacement terms, applied to a centered product Gaussian state has **exactly finite covariance range**: transformed canonical variables only depend on their finite backward neighborhoods. If the depth and gate diameter are fixed in lattice units, there is a fixed \(R\) such that its position covariance \(\Sigma_a'\) has \((\Sigma_a')_{xy}=0\) whenever the lattice distance exceeds \(R\). Translation invariance of the circuit is not needed.

The true position covariance is \(\Sigma_a=(2\Gamma_a)^{-1}\). For a fixed lattice displacement \(h\),

\[
 (\Sigma_a)_{x,x+h}=a\kappa_h+o(a),\qquad
 \kappa_h=\int_{[-1/2,1/2]^3}
             \frac{e^{2\pi i q\cdot h}}{2\gamma_0(q)}\,dq>0.
\tag{6}
\]

The integral is finite in three dimensions. Its strict positivity follows by representing
\(1/\sqrt{S(1+S)}\) as a positive Laplace mixture of \(e^{-uS}\): the Fourier coefficients of the latter are positive products of modified Bessel functions. The corresponding lattice Riemann limit is valid despite the integrable \(1/|q|\) singularity; the massive \(k=0\) term is \(O(n^{-2})\) after scaling. Taking any fixed \(h\) of distance larger than \(R\) gives

\[
 \|\Sigma_a'-\Sigma_a\|_{\rm HS}^2
 \ge (1+o(1))\frac{L^3\kappa_h^2}{a}.
\tag{7}
\]

This is not an independence assertion: it is a sum of exact matrix-entry errors. Since \(\|\Sigma_a\|\le1/(2m)\), the relative covariance \(C_a=\Sigma_a^{-1/2}\Sigma_a'\Sigma_a^{-1/2}\) satisfies

\[
 D_a:=\|C_a-I\|_{\rm HS}^2\ge4m^2\|\Sigma_a'-\Sigma_a\|_{\rm HS}^2.
\]

For the squared classical Gaussian affinity \(\mathcal A_a\), put
\(S_a=-\log\mathcal A_a=\sum_jg(\lambda_j(C_a))\).
For every positive eigenvalue, \(\lambda\le4e^{2g(\lambda)}\) and
\(\lambda+\lambda^{-1}-2=4(e^{2g(\lambda)}-1)\). Hence

\[
 D_a\le16e^{2S_a}(e^{2S_a}-1)\le16e^{4S_a}.
\]

Equations (7) and this elementary inequality give

\[
 \boxed{\mathcal A_a\le C_{m,L,R}\,a^{1/4}\longrightarrow0.}
\tag{8}
\]

A complex Gaussian trial has a positive Gaussian modulus with this same position covariance. The quantum vacuum fidelity is no larger than \(\mathcal A_a\). Positivity of the scalar Mehler kernel gives
\(\langle\psi,P_t\psi\rangle\le\langle|\psi|,P_t|\psi|\rangle\).
Apply IG1(3) to its modulus to obtain

\[
 \boxed{\langle\psi_a,P_t\psi_a\rangle
          \le \mathcal Z_a(2t)^{1/2}\mathcal A_a
          =O(a^{1/4}).}
\tag{9}
\]

The rate is deliberately nonoptimal, but it excludes every such fixed-depth Gaussian circuit, including circuits whose squeezings depend on the cutoff. It makes no claim for non-Gaussian circuits, gates with growing physical range, continuous-time evolution with exponentially small nonzero tails, multiscale constructions, or nonunitary integration/postselection. Those are genuinely different operations.

## 5. Return and numerical checks

The square-root precision and inverse-square-root covariance have different but unavoidable nonlocal tails. An actual Euclidean slab integrates local interactions into those tails; replacing it with fixed-range precision discards a positive cost per ultraviolet mode. A fixed-depth Gaussian unitary has a separate missing-covariance problem.

`checks.py` evaluates all modes for the local magnetic ansatz and independently checks (1) by 18 convergent Schwinger integrals (maximum absolute error \(1.16\times10^{-10}\)). The analytic fixed-range/circuit no-go is not inferred from those floating checks.

The missing Wilson input is not “more accurate local charge widths.” It is a controlled genuinely joint boundary amplitude, with a total error budget at the growing number of physical modes, followed by a separate actual nonvacuum contraction. These Gaussian controls cannot supply the non-Abelian dynamical mass.

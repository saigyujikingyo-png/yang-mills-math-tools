# FM10 — finite-lattice flat-twist ultraviolet subtraction

Date: 2026-12-06. Baseline: `77edb4232bcd94bec19a7022147ae99233cd4fc2`.
Status: PROVED-DRAFT for the stated finite-difference heat operators; Gaussian reference only for Yang–Mills. No interacting Wilson remainder, source likelihood, infinite-volume gap, or Lean replay is claimed.

## One ETD cycle, not several

The trigger was recorded in `FM10-TRIGGER.json` before retrieval. The failed transfer was to treat the nonzero-curvature reference in ETD10 R6–R9 as a necessary ultraviolet price of the magnetic center sector. That reference correctly has a local curvature-squared logarithm; the same SU(2) center twist also has a flat adjoint representative. These are distinct reference backgrounds.

SciSpace located Friedli's *The bundle Laplacian on discrete tori* and Chinta–Jorgenson–Karlsson's heat-kernel work. Its extraction returned insufficient text for the requested formulas; it was not used as proof verification. The primary Friedli PDF, Proposition 3.1, Proposition 3.3, and Proposition 4.2, and Dowker's primary §4, equations (13)–(16), were then read. The return is the explicit finite-cutoff bound below, plus a zero-mode correction to its scope. The old `NEON-DC01-DC02.md` already contains continuum winding/Casimir subtraction; neither that mechanism nor the existence of twist-eaters is counted as new here.

## 1. Frozen objects and original-Wilson realization

Take a rectangular four-torus with physical periods (L_i=N_i a), (i=0,1,2,3), integers (N_i\ge3), and (V=\prod_iL_i). The magnetic twist is (m_{23}=1), all other twists zero. Put (\Gamma_2=i\sigma_2), (\Gamma_3=i\sigma_3) on the corresponding wrapping links and identities elsewhere. The SU(2) commutator of the two wrapping matrices is (-I), while their adjoint matrices commute. Multiplying the corner 23 plaquettes by the twist sign gives (\eta_p U_p=I) on every plaquette. This is an exact zero-action configuration of the original twisted Wilson action.

In the adjoint color basis the three boundary shifts, in coordinates (0,1,2,3), are

\[
\alpha_1=(0,0,\tfrac12,\tfrac12),\qquad
\alpha_2=(0,0,0,\tfrac12),\qquad
\alpha_3=(0,0,\tfrac12,0).
\]

Let (\mathcal L^a_\alpha) be the scalar nearest-neighbor covariant Laplacian with these flat boundary phases. Its eigenvalues are exactly

\[
\lambda_a(k,\alpha)=\frac4{a^2}\sum_{i=0}^3
 \sin^2\!\left(\frac{\pi(k_i+\alpha_i)}{N_i}\right),
\quad 0\le k_i<N_i.
\tag{F1}
\]

Set (K^a_\alpha(s)=\operatorname{Tr}e^{-s\mathcal L^a_\alpha}),

\[
D_a(s)=\sum_{c=1}^3K^a_{\alpha_c}(s)-3K^a_0(s),\qquad
\Gamma_a(\ell)=-\int_{a^2}^{\ell^2}D_a(s)\,\frac{ds}{s}.
\tag{F2}
\]

We assume (a\le\ell\le L_{\min}/8). All scalar modes, including the three periodic constant color modes, remain in (F2). This is a finite proper-time ultraviolet window, not a ratio of primed full determinants.

At a flat background the background-Feynman-gauge vector Hessian is four scalar copies and the complex ghost contributes one negative scalar log determinant. Thus (\frac12\cdot4-1=1) gives (F2) as the corresponding one-loop ultraviolet heat reference, after a common kinetic normalization. This identifies a quadratic reference, not a positive interacting path measure. Periodic collective coordinates and gauge stabilizers require separate treatment.

## 2. Exact cancellation before any continuum limit

Write (t=s/a^2) and (p_t(n)=e^{-2t}I_n(2t)). The exact discrete image formula gives

\[
D_a(s)=\left(\prod_iN_i\right)
 \sum_{w\in\mathbb Z^4}\Xi(w)\prod_{i=0}^3p_t(w_iN_i),
\tag{F3}
\]

where

\[
\Xi(w)=(-1)^{w_2+w_3}+(-1)^{w_3}+(-1)^{w_2}-3
=\begin{cases}0,&w_2,w_3\text{ both even},\\-4,&\text{otherwise}.
\end{cases}
\tag{F4}
\]

In particular the zero-winding contribution vanishes exactly at every lattice spacing. Since (p_t(n)\ge0), (D_a(s)\le0). These facts do not require a small-field expansion or a limit of a determinant theorem.

For completeness, the scalar image formula follows by expanding the exponential of the signed cycle adjacency matrix into walks. A walk returning modulo (N_i) has displacement (w_iN_i) and phase (e^{2\pi i\alpha_iw_i}); summing its Poisson-weighted walk count yields (p_t(w_iN_i)). Taking the tensor product and color difference proves (F3). The exact checker compares signed adjacency traces with the integer winding counts.

## 3. A uniform elementary heat bound

For every integer (n) and (t>0),

\[
p_t(n)\le t^{-1/2}
 \exp\left[-\frac18\min\!\left(\frac{n^2}{t},|n|\right)\right].
\tag{F5}
\]

Proof. By symmetry take (n\ge0). Shift the Fourier contour for (p_t(n)) by (-i\lambda), where (\lambda=\min(n/(4t),1)). Entire periodicity gives

\[
p_t(n)\le e^{-n\lambda+2t(\cosh\lambda-1)}p_{t\cosh\lambda}(0).
\]

The elementary inequality (1-\cos u\ge2u^2/\pi^2), (|u|\le\pi), gives (p_v(0)\le\sqrt\pi/(4\sqrt v)\le v^{-1/2}). Also (\cosh\lambda-1\le\lambda^2) for (0\le\lambda\le1). For (n\le4t) the exponent is at most (-n^2/(8t)); for (n>4t) it is at most (-n/2). Both imply (F5), including (n=0).

Let (c=L_{\min}/8). For (a^2\le s\le\ell^2\le L_{\min}^2) and (w_i\ne0),

\[
\frac{(w_iN_i)^2}{t}=\frac{w_i^2L_i^2}{s}
 \ge\frac{|w_i|L_{\min}}{\sqrt s},\qquad
|w_iN_i|\ge\frac{|w_i|L_{\min}}{\sqrt s}.
\]

Thus ((\prod N_i)\prod p_t(w_iN_i)\le Vs^{-2}e^{-c\|w\|_1/\sqrt s}). Put (q=e^{-c/\sqrt s}\le e^{-1}<1/2). The exact geometric sum is

\[
\sum_{w\ne0}q^{\|w\|_1}
=\left(\frac{1+q}{1-q}\right)^4-1
=\frac{8q(1+q^2)}{(1-q)^4}\le160q.
\]

Combining this with (|\Xi|\le4) proves the cutoff-independent estimate

\[
0\le-D_a(s)\le640\,V\,s^{-2}e^{-c/\sqrt s}.
\tag{F6}
\]

Consequently

\[
0\le\Gamma_a(\ell)\le
\frac{1280V}{c^4}e^{-x}(x^3+3x^2+6x+6),\qquad x=c/\ell.
\tag{F7}
\]

Indeed substitute (u=c/\sqrt s) into the integral of (F6). The constant is deliberately coarse. This is a uniform ultraviolet existence bound, not a useful numerical H3 threshold.

## 4. Continuum limit and the zero-mode trap

For fixed (s>0), choose centered momentum representatives with (|k_i+\alpha_i|\le N_i/2). Since \(\sin u\ge2u/\pi\) on ([0,\pi/2]),

\[
\lambda_a(k,\alpha)\ge16\sum_i\frac{(k_i+\alpha_i)^2}{L_i^2},
\]

and (\lambda_a\to4\pi^2\sum_i(k_i+\alpha_i)^2/L_i^2). A summable Gaussian majorant therefore proves convergence of each heat trace to its continuum counterpart. Extend the integrand in (F2) by zero for (s<a^2); (F6) is integrable after division by (s), so dominated convergence proves a finite limit of (\Gamma_a(\ell)). No convergence rate is asserted.

The periodic reference has three constant color modes and the twisted reference has none. If one deletes only the periodic zero modes inside this ultraviolet window, the trace difference becomes (D'_a=D_a+3), hence

\[
\Gamma'_a(\ell)=\Gamma_a(\ell)-3\log(\ell^2/a^2).
\tag{F8}
\]

This artificial term shows why a primed determinant cannot be substituted for (F2) without its collective-coordinate normalization. Friedli's full determinant asymptotic has a nontrivial-holonomy hypothesis; it is not silently applied to the periodic zero-mode reference here. A common positive infrared regulator preserves (F6), but does not settle the physical zero-mode integral.

## 5. Return to the live gate

ETD10 R6–R9 correctly compute the ultraviolet price of a smooth nonzero (F_{23}) reference. Formula (F7) proves that this price is not a necessary property of the center topology: the matched flat-adjoint one-loop reference has exact cancellation of the local zero-winding term. The useful next target is an actual Wilson relative expansion around matched flat representatives, with interactions, source weights, boundary labels, and exceptional configurations retained.

The missing estimate is the normalized remainder of that expansion under the actual thermal-row or smoothed-source law. This result does not bound it, exchange limits of physical partition functions, or make an all-orders cancellation claim. It also does not remove the periodic toron/center-sector entropy obstruction.

U(1) check: the image-sum identity is group-independent and cannot prove confinement. The original-Wilson realization used here is specifically the pair of SU(2) matrices with central commutator (-I) and commuting adjoint holonomies. U(1) has no such zero-action realization of the nontrivial magnetic center twist. A neutral U(1) adjoint Laplacian comparison is not the magnetic Wilson partition-function ratio.

## Sources and verification scope

- Fabien Friedli, *The bundle Laplacian on discrete tori*, primary [published PDF](https://www.numdam.org/item/10.4171/aihpd/66.pdf), Propositions 3.1, 3.3, 4.2; [arXiv:1607.01566](https://arxiv.org/abs/1607.01566). SciSpace ID `the-bundle-laplacian-on-discrete-tori-1fa0r3oi4c`. Supplies the exact image/spectral relation and context; the explicit bound (F5)–(F7) is proved above.
- J. S. Dowker, *Heat-kernels on the discrete circle and interval*, [arXiv:1207.2096v2](https://arxiv.org/pdf/1207.2096), §4 equations (13)–(16). Independent primary check of the twisted-cycle normalization.
- A. Ramos, *The gradient flow running coupling with twisted boundary conditions*, [arXiv:1409.1445](https://arxiv.org/pdf/1409.1445), §2.1 and §3.2. Read for color momenta, flat twist matrices, and the distinction from periodic non-Gaussian zero modes. Its numerical running-coupling results are not imported.
- `fm10_flat_twist_checks.py`: exact integer/quaternion and rational polynomial checks; optional floating heat diagnostics are identified separately. A finite check is not a proof of the continuum theorem.

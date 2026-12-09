# IG4 — full compact Maxwell control, including torons and fluxes

2026-12-09. **PROVED-DRAFT** for the explicitly defined free continuum theory. This is not the compact U(1) Wilson lattice model and is not a comparison theorem for SU(2).

## 1. Trigger and primary source

The inherited TC5 control removed the spatial harmonic zero modes and clearly limited its conclusion to radiation. That restriction cannot silently become a claim about a complete physical vacuum. In noncompact Maxwell theory a zero-frequency noncompact oscillator has no normalized vacuum; inserting \(\omega=0\) into IG2 is invalid.

After recording IG4, read Dolan–Sun, *Electric-magnetic Duality of Abelian Gauge Theory on the Four-torus, from the Fivebrane on T2 x T4, via their Partition Functions*, [arXiv:1411.2563v2](https://arxiv.org/pdf/1411.2563), the complete U(1) zero-mode quantization (3.5)–(3.9), pp.6–7, and the transverse oscillator/Hamiltonian/Fock calculation (4.23)–(4.31), pp.12–13. The useful mechanism is separate quantization of harmonic Wilson loops, integral fluxes, and transverse oscillators. No six-dimensional duality or regularized vacuum-energy formula is imported.

## 2. Fully stated compact free theory

Take a cubic spatial torus of side \(L\), a compact U(1) gauge field, zero theta angle, and action convention

\[
 S=\frac1{4e^2}\int F_{\mu\nu}F_{\mu\nu}\,d^4x.
\]

The physical Hilbert space, including all magnetic bundles, is

\[
 \mathcal H=\bigoplus_{b\in\mathbb Z^3}
 L^2((\mathbb R/2\pi\mathbb Z)^3,d\theta/(2\pi)^3)
 \otimes\mathcal F_{\rm transverse}.
\tag{1}
\]

The three toron angles are the harmonic Wilson loops \(\theta_i=L A_i^{\rm harm}\). Their Lagrangian is \(L\sum_i\dot\theta_i^2/(2e^2)\), giving the electric energies \(e^2|n|^2/(2L)\), \(n\in\mathbb Z^3\). A magnetic flux vector \(b\) has \(B_i=2\pi b_i/L^2\), giving energy \(2\pi^2|b|^2/(e^2L)\). All nonzero spatial momenta carry two transverse polarizations after the Gauss constraint.

After subtracting the actual oscillator vacuum energy at each finite regulator and then taking the Fock limit, the **complete** excitation energies are

\[
 \boxed{E(n,b,N)=\frac{e^2}{2L}|n|^2+
                \frac{2\pi^2}{e^2L}|b|^2+
       \sum_{k\in\mathbb Z^3\setminus\{0\},\lambda=1,2}
                \frac{2\pi|k|}{L}N_{k,\lambda}.}
\tag{2}
\]

Our factors follow from the displayed action convention; no factor in a different source convention is copied without deriving it. The unique full ground state is constant in the toron angles, in the \(b=0\) bundle, and the oscillator vacuum. Magnetic bundles are superselection sectors; including their direct sum means that they are still part of the full norm comparison, not that local dynamics changes the bundle.

The exact complete centered ratio is

\[
 \boxed{\|e^{-tH}\!\upharpoonright\Omega^\perp\|
 =\exp\!\left[-\frac{t}{L}
       \min\left\{\frac{e^2}{2},\frac{2\pi^2}{e^2},2\pi\right\}\right].}
\tag{3}
\]

In a fixed magnetic bundle \(b=0\), delete only the magnetic competitor in the minimum. If one explicitly also restricts to zero electric flux, the radiative ratio is \(e^{-2\pi t/L}\). Every one of these stated physical-sector choices tends to one as \(L\to\infty\). Thus an exact joint vacuum and exact Gauss projection still do not manufacture a mass gap.

## 3. The complete finite-time normalization is finite at fixed \(L\)

The full Perron-normalized thermal trace is

\[
 \mathcal Z_{\rm Max}(s)=
 \left(\sum_{r\in\mathbb Z}e^{-s e^2r^2/(2L)}\right)^3
 \left(\sum_{r\in\mathbb Z}e^{-s2\pi^2r^2/(e^2L)}\right)^3
 \prod_{k\ne0}(1-e^{-s2\pi|k|/L})^{-2}.
\tag{4}
\]

Every factor is finite for \(s>0\), with no omitted toron. The oscillator convergence is the inherited TC5 mechanism, zero new credit. The new completion is the exact harmonic/flux law and its role in the same physical normalization. Formula (4) is not a noncompact zero-mode counterterm or a renormalization of an infinite free-particle volume.

## 4. A genuinely integrated toron trial and what its Rayleigh quotient does not say

Let \(\kappa=e^2/(2L)\), and define

\[
 Z_{\rm el}(s)=\sum_{n\in\mathbb Z^3}e^{-s\kappa|n|^2}.
\]

The actual heat evolution from the point \(\theta=0\), normalized in the probability-Haar Hilbert space, is

\[
 \psi_\ell(\theta)=Z_{\rm el}(2\ell)^{-1/2}
       \sum_{n\in\mathbb Z^3}e^{-\ell\kappa|n|^2}e^{in\cdot\theta}.
\]

Consequently its exact toron fidelity and Rayleigh quotient are

\[
 \boxed{\mathcal F_{\rm tor}(\ell)=Z_{\rm el}(2\ell)^{-1},\qquad
 \mathcal R_{{\rm tor},t}(\ell)
             =\frac{Z_{\rm el}(2\ell+t)}{Z_{\rm el}(2\ell)}.}
\tag{5}
\]

One may instead choose the exactly known constant toron vacuum, giving both equal to one. That is an explicitly known state in this free theory, not a removal of the electric sectors from the operator.

Combining (5), the fully integrated radiative state from IG2, and the \(b=0\) trial component yields an actual full-space joint trial. Its squared fidelity and Rayleigh are the products of the separately displayed factors. The magnetic excited sectors still participate in (3), although the chosen vacuum trial has zero amplitude there.

At fixed \(\ell,t,e\), Poisson summation gives, as \(L\to\infty\),

\[
 Z_{\rm el}(s)\sim\left(\frac{\pi}{s\kappa}\right)^{3/2},\quad
 \mathcal F_{\rm tor}(\ell)\sim
           \left(\frac{2\ell\kappa}{\pi}\right)^{3/2}\to0,
 \quad
 \mathcal R_{{\rm tor},t}(\ell)\to
           \left(\frac{2\ell}{2\ell+t}\right)^{3/2}>0.
\tag{6}
\]

This also exposes a separate normalization trap: a nonzero trial Rayleigh reserve by itself need not identify a good deflation direction when many genuinely low physical modes accumulate. In IG1 the fidelity–Rayleigh comparison had a **paid** heat budget; here that budget grows with \(L\), and its absence cannot be ignored.

For \(e=1,t=1\), the complete ratios from (3) are \(0.778801,0.882497,0.939413,0.969233,0.984496\) at \(L=2,4,8,16,32\). The executed toron sums are floating diagnostics; (2)–(6) are exact analytical formulas. No finite photon/flux truncation is used in their proofs.

## 5. What remains non-Abelian

The Maxwell control has an explicit correct joint vacuum, complete Gauss constraints, nonlocal square-root boundary covariance, finite fixed-box heat budgets, and an actual integrated preparation with positive cutoff reserve. It still has the exact gapless spatial extension (3).

The incoming Gram/Ward packet contains genuine non-Abelian information on a **fixed one-site commutator cell**: its complete quartic neutral spectrum and electric upper tunneling bounds. Those results are inherited at zero credit and are not discarded by this control. Their fixed-cell geometry and lack of a growing-volume lower tunneling estimate prevent them from supplying the missing original4D input.

The outstanding task is to turn the actual non-Abelian cross-boundary dynamics into a uniform full physical-time contraction after a coherent vacuum construction. A thermally admissible boundary representation, a square-root covariance repair, or a local Ward identity supplies no such lower mass scale on its own.

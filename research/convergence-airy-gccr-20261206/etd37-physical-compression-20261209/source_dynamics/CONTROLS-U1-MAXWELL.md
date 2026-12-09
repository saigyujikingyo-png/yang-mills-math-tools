# Abelian and radiative scope controls

Status: PROVED-DRAFT controls, **zero new event credit**. No Gaussian law is substituted for Wilson in SD1–SD5.

## Actual compact U(1) Wilson analogue of the paid magnetic estimate

The selected-face closing-tree integration and maximal-tree Haar reduction used in SD4 are group-geometric operations. For compact U(1) the normalized one-face deficit integral is
\[
 f_1(t)=e^{-t}I_0(t)=\frac1\pi\int_0^\pi e^{-t(1-\cos x)}dx
 \le C_1t^{-1/2},\qquad C_1=\sqrt{\pi/8}.
\]
The inequality follows from \(1-\cos x\ge2x^2/\pi^2\) and the Gaussian integral. A residual-link cap \(|x|\le\beta^{-1/2}\), for \(\beta\ge1\), has probability \(c_1\beta^{-1/2}\), with \(c_1=1/\pi\). Every original plaquette on this cap has deficit at most \(8/\beta\). With the same original periodic counts \(n=3V+1,m=3V-3,P=6V\), the inherited closing-tree upper and cap lower mechanisms therefore give
\[
 \log\frac{z(\beta/2)}{z(\beta)}
 \le K_1V+2\log\beta-3\log(C_1\sqrt2)-\log c_1,
 \qquad
 K_1=48+\frac92\log\pi-3\log2.
\]
This control inherits the closing-tree theorem's PROVED-DRAFT dependency, just as SD4 does. The measure is never replaced by the cap law.

Keep the temporal coupling fixed at beta and decrease only the spatial magnetic coupling. The true projected cyclic trace has the same temporal normalization in numerator and denominator. Take its temporal period to infinity at fixed lattice before refinement. The exact Douglas magnetic-source argument then yields, for every compact-U(1) physical source in the strict window \([\theta\lambda_0,\lambda_0]\),
\[
 \mathbb E_{|\psi|^2dU}e^{\beta D_{\rm sp}/2}
 \le\theta^{-1}e^{K_1V_s}.
\]
The original source-free site-plane reflection proof similarly gives
\[
 \mathbb E_{|\psi|^2dU}
 e^{(\beta/2)\sum_{b\in I}D_b}
 \le\theta^{-1}e^{K_1|I|\ell^3}
\]
for SD5's admissible block geometry. All compact-U(1) charge sectors remain. This is an actual compact Wilson control; it does not assert the phase or continuum limit of that theory. It shows that the magnetic geometric occupation mechanism alone cannot identify a specifically non-Abelian spectral effect.

## Inherited radiative Maxwell control and the ordered limits

Late ETD36-LER TC5, read in full, already specifies the exact noncompact radiative Gaussian Maxwell control. Its spatial harmonic zero modes are explicitly removed; their normalized vacuum and free heat trace would not exist. Compact torons or other flux sectors are not silently identified with this model.

For \(a=L/n\), each nonzero Fourier momentum has two physical transverse polarizations, and the actual nearest-time transfer excitation energy is
\[
 E_a(k)=\frac2a\,\operatorname{asinh}
 \sqrt{\sum_i\sin^2(\pi k_i/n)}.
\]
This is not the naive spatial oscillator frequency. Its exact vacuum-normalized heat trace is
\[
 Z_a^{\rm rad}(t_a)=\prod_{k\ne0}
 [1-e^{-t_aE_a(k)}]^{-2},
 \qquad t_a=2a\lceil t/(2a)\rceil\to t>0.
\]
TC5 proves a refinement-uniform trace bound at each fixed \(L,t\), using the summable domination \(E_a(k)\ge c|k|/L\). Yet
\[
 E_{\min,a}(L)\longrightarrow 2\pi/L,\qquad
 e^{-t E_{\min,a}(L)}\longrightarrow e^{-2\pi t/L}
 \longrightarrow1\quad(L\to\infty).
\]
Thus a finite fixed-box thermal budget and source admission do not prove a spatially uniform physical gap. The complete original SU(2) problem must still prove its dynamical margin and perform spatial extension and source-spectrum matching. TC5's full proof and primary-source audit remain in the incoming packet; no duplicate control event or new read of its cited papers is claimed here.

## Relation to the present estimates

SD4/SD5 concern center-even equal-time magnetic geometry. SD1/SD2 concern raw physical wavefunctions and Haar marginal regularity. Neither family proves a center-odd loss or neutral physical mixing. The sibling actual Perron-source inverse-Gram estimates have different non-Abelian content, but also require a paid finite signed transport to reach the gap objective.

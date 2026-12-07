# DS5 — A finite exact certificate under an actual six-staple conditional law

Status: EXACT-FINITE-CERTIFICATE for the polynomial inequalities and ensuing one-link conditional factor interval; PROVED-DRAFT for the displayed embedding/scope. No Monte Carlo, physical spectrum, exterior typicality, or continuum conclusion.

## Original four-dimensional conditional object

In a periodic four-dimensional lattice with side lengths at least 3, one link has six incident plaquettes. Set the retained links to I. With five unchanged plaquette signs and one flipped incident sign, the private-link factors at beta=1 are

\[
w_0(U)=e^{6x},\quad w_1(U)=e^{4x},\qquad x=\tfrac12\operatorname{tr}U.
\]

The five-staple common factor `W=e^(5x)` is retained. This restriction can occur within a representative of a genuine global magnetic cocycle; compensating twisted plaquettes lie outside the private link. Their exterior factors C_m(R) remain necessary in the **global** pair. The certified quantity below is `(K_0-K_1)/(K_0+K_1)` for these six incident factors, not `(C_0K_0-C_1K_1)/(C_0K_0+C_1K_1)` and not the integrated global class bias. CV4 in the parallel chain records the full exterior bookkeeping.

The radial Haar law is `(2/pi)sqrt(1-x^2)dx`. For density proportional to `e^(hx)` the invariant radial generator is

\[
L_h f=(1-x^2)f''+\{h(1-x^2)-3x\}f'.
\]

Indeed, it is `rho_h^(-1) d/dx[(1-x^2)rho_h f']`. Its integral vanishes for polynomial f because the boundary factor is proportional to `(1-x^2)^(3/2)e^(hx)f'`, which vanishes at both endpoints. This pays the source score and the chart boundary explicitly.

The two bounded anchors are `h_0=1/(1+e^(2x))` under mu_6 and `h_1=1/(1+e^(-2x))` under mu_4. For `g=c+L_hf`, the relative residual is exactly

\[
\frac{h_m-g}{h_m}=1-(1+e^{2s_m x})g(x),\quad s_0=1,\ s_1=-1.
\]

## Finite proof object

`poisson_candidate.json` contains two degree-24 rational polynomials f and rational constants c. `generate_poisson_candidate.py` only proposes these data by 80-digit Chebyshev collocation and rational rounding; no floating-point fit enters the proof.

`ds_checks.py` reads the rational data and uses only Python integer/Fraction arithmetic for every assertion. It replaces `exp(2s x)` by its degree-32 Taylor polynomial E and proves, uniformly for |x|<=1,

\[
|e^{2sx}-E(x)|\le
\frac{2^{33}}{33!}\frac1{1-2/34}.
\]

This is the absolute power-series tail, bounded by its first term times a geometric series. On each of 16 closed dyadic subintervals, the exact Bernstein coefficients enclose the full range of `1-(1+E)g`. An additional Bernstein enclosure of g pays the exponential tail. All endpoints are included. Thus

\[
\delta_m=\max_{\text{all cells, coefficients}}|b_j[1-(1+E)g]|
+\text{TaylorTail}\max_{\text{all cells, coefficients}}|b_j[g]|
\]

is a rigorous relative residual bound; both deltas are below `10^(-8)` (the actual stored rational bounds are substantially smaller). DS4 and DS2 then give

\[
\boxed{0.61466230202218 <
\frac{K_0-K_1}{K_0+K_1}
<0.61466230202266.}
\]

An independent rational positive-series enclosure of
`Z4(h)=sum_(k>=0) (h^2/4)^k/[k!(k+1)!]`
is wholly contained in the Poisson certificate interval. The checker records 171 exact assertions across DS1–DS5, including the conditional-variance gain `13090/9399`, arbitrary sector-rescaling controls and the outward decimal bounds displayed above. These assertions are verification work, not extra ETD cycles.

## Primary-source return

Read Adm–Garloff–Titi–Elgayar, *Bounding the Range of a Sum of Multivariate Rational Functions*, Section 2 Eq. (2) and Section 3 Theorem 1 (polynomial special case q=1):
https://www.cs.utep.edu/vladik/coprod.21/garloff.pdf

Read the exponential definition DLMF 4.2.19:
https://dlmf.nist.gov/4.2.E19

The simpler uniform Taylor-tail bound and univariate Bernstein proof are also reproduced above. Two author-hosted JCAM/1993 PDF URLs failed to open; no unread theorem from them is relied on. Rational enclosure does not certify the provenance or correctness of the floating generator; it independently verifies the final rational candidate.

## What changed and what remains

DS1's missing class-mass equation now has a bounded original-weight anchor and a finite rigorous expectation-certification route. The actual coherent Wilson boundary passes the certificate and remains strongly imbalanced, as it should. It is therefore an adversarial baseline for larger-block/source integration, not evidence for small physical b.

The next unsolved input is a certificate for source-weighted retained configurations or a real multi-block coarse law whose class anchors become comparable. Its dimension, rare-overlap cost, class-changing topology and physical scaling are still unpaid. U(1) is not excluded by these integration identities; group-specific dynamics must enter through that input.

# MC1 — exact finite-source thermal energy, uniform in the staple field

Status: **PROVED-DRAFT**. This is an original Wilson conditional theorem, not a Gaussian replacement.

Let probability Haar be used on SU(2)=S3 and let
\[
 d\mu_H(u)=e^{H\cdot u}du/F_0(h),\quad h=|H|,\quad r_H(u)=h-H\cdot u.
\]
For nonzero complex F in the complete quaternion polynomial space V_L (degree at most L), write \(\mu_H^F=|F|^2\mu_H/E_H|F|^2\). Denote by \(z_{n,\alpha}\) the largest zero of the degree n generalized Laguerre polynomial, for weight \(r^\alpha e^{-r}\) on the positive half-line. Define
\[
 C_L=\max_{0\le\ell\le L}z_{L-\ell+1,\ell+1/2}.
\]
Then
\[
 \boxed{E_H^F r_H\le C_L\le4L+3,\qquad
 E_H^F e^{\theta r_H}\le(1-\theta)^{-C_L},\quad0\le\theta<1.}\tag{MC1.1}
\]
In particular C_0=3/2. The result is simultaneous over every coefficient vector, including cancellations between constant and nonconstant sources. h=0 is interpreted by r_H=0. For an original isotropic Wilson link h≤6β; neither bound depends on β or on the frozen exterior.

## Proof

Rotate H=he_0. The spherical harmonic decomposition reused from APO20 SP2 gives
\[
 F(t,\omega)=\sum_{\ell,a}(1-t^2)^{\ell/2}p_{\ell,a}(t)Y_{\ell,a}(\omega),
 \qquad \deg p_{\ell,a}\le L-\ell.
\]
Different angular terms are orthogonal for every radial multiplier. In a fixed angular sector put n=L−ell, α=ell+1/2, R=2h and r=h(1−t). The quotient defining the energy is a convex combination of Rayleigh quotients of multiplication by r on degree≤n polynomials with positive weight
\[
 w_{h,\alpha}(r)=r^\alpha e^{-r}(1-r/R)^\alpha\mathbf1_{(0,R)}(r).
\]
Constants from the substitution cancel. The maximum Rayleigh quotient is the largest zero of the monic degree n+1 orthogonal polynomial: the matrix of compressed multiplication is its Jacobi matrix. This also follows directly from positive Gauss quadrature, exact for degrees through 2n+1.

Here are the two comparisons, with proof details retained. For a positive smooth weight w(r,τ) on a fixed interval, let p_N be its monic orthogonal polynomial, x_j a zero and l_j=p_N/(r−x_j). Differentiated orthogonality and positive Gauss quadrature give
\[
 \lambda_j[p_N'(x_j)]^2\,x_j'(\tau)
 =\int (r-x_j)\{\partial_\tau\log w(r,\tau)-\partial_\tau\log w(x_j,\tau)\}
 l_j(r)^2w(r,\tau)dr.\tag{MC1.2}
\]
Thus a decreasing logarithmic weight derivative moves every zero to the left. Apply this to \(r^\alpha e^{-r}(1-r/R)^{\tau\alpha}\), 0≤τ≤1. The required moments and their derivatives are locally dominated including τ=0; approximation from positive τ supplies the endpoints. Therefore each zero for w_(h,α) is no larger than the corresponding zero of the truncated Gamma weight \(r^\alpha e^{-r}\mathbf1_{(0,R)}\).

For that weight, increasing the upper integration endpoint b moves every zero to the right. Indeed differentiating the Gauss identity, or the same orthogonality identity, gives
\[
 \lambda_j[p_N'(x_j)]^2\frac{dx_j}{db}
 =(b-x_j)l_j(b)^2w(b)>0.\tag{MC1.3}
\]
As b tends to infinity all fixed moments converge and the positive moment matrices remain nonsingular, so the zeros converge to the Laguerre zeros. This proves the comparison with z_(n+1,α).

For completeness the Laguerre Jacobi matrix has diagonal 2k+α+1 and neighboring entries sqrt((k+1)(k+α+1)), k=0,…,n. Since sqrt(k(k+α))≤k+α/2, its largest row sum is at most 4n+2α+2≤4L+3. This proves the first bound, while retaining the smaller exact C_L is allowed.

To prove the second, fix the direction and F and set \(N_F(v)=\int e^{-v(1-t)}|F|^2du\). The first part at every v>0 gives \(-d\log N_F(v)/dv\le C_L/v\). Hence
\[
 \log E_H^F e^{\theta r_H}
 =\log\frac{N_F((1-\theta)h)}{N_F(h)}
 \le C_L\log\frac1{1-\theta}.
\]
The source is frozen while varying v; its coefficients may have been chosen from the original exterior. This does not differentiate a source chosen anew along v. QED.

## Exact scope

The new control concerns the radial thermal fluctuation around the *actual* conditional field. For an isotropic six-staple star,
\[
 \beta\sum_{p\ni e}\delta_p=(6\beta-h_e)+r_e.
\]
The first term contains staple mismatch. It is not bounded by MC1, and it can depend on all other links and the actual twist label. The theorem gives no target class balance or signed phase occupation. Infinite-degree sources are outside its scope.

## Sources actually inspected

- K. Castillo, M.S. Costa, F.R. Rafaeli, *On Markov's theorem on zeros of orthogonal polynomials revisited*, Coimbra preprint17–43 (2017), https://www.mat.uc.pt/preprints/ps/p1743.pdf, Theorem2.1 and Section2 proof steps(i)–(iv), equations(2.7)–(2.13), and Corollary3.1. Mechanism: differentiated orthogonality gives the sign of a zero derivative. We give the continuous-weight specialization in (MC1.2).
- W. Gautschi and G.V. Milovanovic, *Binet-type polynomials and their zeros*, ETNA50(2018),52–70, https://www.mi.sanu.ac.rs/~gvm/radovi/pp52-70.pdf, Theorem2.6 and its complete proof, pp56–57. Mechanism: vary an integration endpoint in a positive Gauss formula; (MC1.3) is that mechanism for the Gamma weight.
- NIST DLMF18.9(i), https://dlmf.nist.gov/18.9, Laguerre recurrence coefficients, and18.2(vi), https://dlmf.nist.gov/18.2. This is formula verification, not an extra event.

SciSpace supplied discovery leads; primary PDFs were opened before the return. The angular decomposition and exact original heatbath were inherited at zero count. No claim of mathematical novelty for Markov monotonicity or quadrature is made.

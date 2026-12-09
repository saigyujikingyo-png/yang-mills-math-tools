# T1 — all-spin Wilson kinetic clock, with the quadratic obstruction

**PROVED-DRAFT.** Original normalized SU(2) Wilson temporal factor;
probability Haar. This is a kinetic theorem, not a magnetic or physical gap.

Let

\[
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\quad
 d_\beta(n)=-\log c_n(\beta),\quad C_n=n(n+2),\qquad n=0,1,\ldots.
\]

The unit-round-S3 positive Laplacian has eigenvalues `C_n` on every matrix
coefficient of the `(n+1)`-dimensional irreducible representation. This
fixes the clock convention; a convention using spin `j=n/2` divides the
Casimir by four and must change the clock accordingly.

## Theorem T1.1

For every beta>0 and integer n>=1,

\[
 \sum_{j=1}^n\operatorname{arsinh}\frac{j+1/2}{\beta}
 \le d_\beta(n)
 \le\sum_{j=1}^n\log\frac{j+1/2+\sqrt{\beta^2+(j+3/2)^2}}\beta.
 \tag{T1.1}
\]

In particular

\[
 -\frac{C_n(2C_n+3)}{48\beta^3}
 \le d_\beta(n)-\frac{C_n}{2\beta}
 \le\frac{n(n+3)}{2\beta^2},
 \tag{T1.2}
\]

and

\[
 d_\beta(n)\ge \frac{C_n}{2(\beta+n+1/2)}. \tag{T1.3}
\]

The equality n=0 is included by empty sums. T1.2 is an absolute logarithmic
error bound, useful at low labels and still valid when its lower bound is
negative. It is not a uniform small *relative* error at all n.

### Proof

Set `r_j=I_(j+1)/I_j`. The full proof of Ruiz-Antolin--Segura,
arXiv:1606.02008v1, Theorem 2 and recurrence (17)/Theorem 4, gives

\[
 \frac{x}{j+1/2+\sqrt{x^2+(j+3/2)^2}}
 <r_j(x)<\frac{x}{j+1/2+\sqrt{x^2+(j+1/2)^2}}.
\]

The upper bound is the increasing positive Riccati nullcline; the lower
bound follows by inserting the upper bound for the next ratio into
`r_j=1/[2(j+1)/x+r_(j+1)]`. Thus it does not assume a fixed-order
asymptotic. Multiply the ratios from j=1 to n and take minus logarithms.

For `a=j+1/2`, the difference of the two displayed logarithmic barriers is

\[
 \log\left(1+
 \frac{2a+1}{[\sqrt{\beta^2+(a+1)^2}+\sqrt{\beta^2+a^2}]
                 [a+\sqrt{\beta^2+a^2}]}\right)
 \le (a+1/2)/\beta^2.
\]

Use `x-x^3/6 <= asinh x <= x` for x>=0 and the exact sums

\[
 \sum_{j=1}^n(j+1/2)=C_n/2,\quad
 \sum_{j=1}^n(j+1/2)^3=C_n(2C_n+3)/8,\quad
 \sum_{j=1}^n(j+1)=n(n+3)/2.
\]

This proves T1.2. Finally `asinh x >= x/(1+x)`; apply it termwise and
enlarge every denominator to beta+n+1/2 to obtain T1.3. All elementary
scalar inequalities follow by differentiating the difference from zero.

## The failed global inference is genuinely false

For fixed beta, no positive constant c can satisfy
`d_beta(n) >= c C_n/(2 beta)` for every n. The Bessel positive series gives

\[
 I_{n+1}(\beta)\ge(\beta/2)^{n+1}/(n+1)!,
\]

so `d_beta(n)=O_beta(n log(n+1))`; division by `C_n` tends to zero.
Equivalently this agrees with DLMF 10.41.1's fixed-argument large-order
asymptotic. A gauge-invariant cycle carrying representation n on every
edge already realizes the failure on the physical Gauss space. Thus
discarding Gauss-null modes cannot repair the proposed global lower
quadratic form comparison. This is not a failure of low-energy or
semigroup comparison: T2 proves a different, smoothing-sensitive result.

**New price exposed:** the kinetic logarithm is not globally comparable
below to the continuum Casimir. Whole-spectrum Hamiltonian substitution
needs smoothing, a paid admitted window, or another argument.

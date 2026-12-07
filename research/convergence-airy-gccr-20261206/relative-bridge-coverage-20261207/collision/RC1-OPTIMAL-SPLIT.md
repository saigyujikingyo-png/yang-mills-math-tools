# RC1 — an exact optimized-collision obstruction

Status: **PROVED-DRAFT**. Synthetic positive carrier only; actual Wilson gate **OPEN**.
Base: `46e71df7fa4911b84a6ff346eccd738662285e98`.

## Trigger and source operation

See `RC1-TRIGGER.md`, written before retrieval. ETD18 R10 only tested the equal-third split. We tried optimizing every spectral/evaluation time allocation. Retrieved Keller–Lenz–Vogt–Wojciechowski, [arXiv:1101.0373v2](https://arxiv.org/pdf/1101.0373), Section 1, printed p3, spectral-measure Laplace formula and Theorem 1.1 proof; and Grigor'yan, [Heat kernels and function theory](https://www.math.uni-bielefeld.de/~grigor/hkmma.pdf), Definition 2.1, symmetry and semigroup identity. The imported operation is the positive spectral Laplace representation, not their large-time or geometric estimates. All optimizer statements below are derived here.

## Exact theorem

Use probability Haar on SU(2), generator Delta/2, and

\[
h_e(t)=\tfrac12[H_t(I)+H_t(-I)]
=\sum_{d\ge1,\ d\text{ odd}}d^2e^{-\lambda_dt},\qquad
\lambda_d=(d^2-1)/2.
\]

Let `nu` be the ETD18 positive probability carrier uniform on even-parity central points of SU(2)^K. Its positive center projection is `nu_+=xi_+`. For u,v>0, s>=0, u+v+s=t, the Cauchy–Schwarz/odd-gap bound is exactly

\[
\mathcal U_K(u,v,s)
=\left[e^{-3s/2}\frac{\sqrt{h_e(2u)h_e(2v)}}{h_e(t)}\right]^K.
\tag{RC1.1}
\]

Put `f=log h_e` and `E(t)=-f'(t)`. The positive spectral series gives
`f''(t)=Var_t(lambda)>0`, and `E(t)` strictly decreases from infinity to zero. There is a unique `t_c>0` with `E(t_c)=3/2`. The exact optimum is

\[
\inf\mathcal U_K=
\begin{cases}
1,&t\le t_c,\\
\left[e^{-3(t-t_c)/2}h_e(t_c)/h_e(t)\right]^K,&t>t_c.
\end{cases}
\tag{RC1.2}
\]

The minimizing split is `u=v=t/2,s=0` in the first case, and `u=v=t_c/2,s=t-t_c` in the second. If the desired convention insists on s>0, the first value is an infimum approached at zero. In particular,

\[
t\le\frac{\log15}{4}\quad\Longrightarrow\quad
\inf\mathcal U_K=1.
\tag{RC1.3}
\]

This includes the rational interval `0<t<=2/3`; the checker certifies `exp(8/3)<15`. Therefore all sufficiently small bare prefixes `t=1/(16 beta)` are in a regime where **no choice of the three times gives even a strict bound below one on this carrier**, at any K.

### Proof

For fixed s, strict log-convexity gives
`[f(2u)+f(2v)]/2 >= f(t-s)`, equality iff u=v. The remaining logarithm per coordinate is
`F_t(s)=f(t-s)-f(t)-3s/2` with derivative `E(t-s)-3/2`, strictly increasing in s. Its unique constrained minimum is exactly (RC1.2). The endpoint limits of E follow from the positive spectral series at infinity and its elementary d~t^(-1/2) Riemann-sum asymptotic at zero.

For the explicit interval set `S=sum_{odd d>=3}d^2 exp(-lambda_d t)`. Since every nonzero even-sector eigenvalue is at least 4,

\[
E(t)\ge\frac{4S}{1+S}\ge
\frac{36e^{-4t}}{1+9e^{-4t}}\ge\frac32
\]

whenever `exp(4t)<=15`. Higher representations can only improve this lower bound. Nothing was truncated.

## Anisotropic variant

Allow each coordinate its own total `t_j`, split `(u_j,v_j,s_j)`, and use the sharp odd gain `exp[-(3/2)sum_j s_j]`. Exact factorization of this specified carrier reduces the optimizer to the product of the one-coordinate optima. If all `t_j<=log(15)/4`, the optimum is still exactly one. Merely selecting fewer such stacks or reassigning their small clocks cannot evade this obstruction. This is not a claim about arbitrary time covariances or arbitrary carriers.

## Numerical diagnostic and next obstacle

50-digit summation gives `t_c≈0.6885719189606323678075830980542493`; it is **NUMERICAL-DIAGNOSTIC**, not needed in (RC1.3). For t=1 the optimum per coordinate is about 0.849717704; for t=2 about 0.220215323. The exact all-spin proof and rational interval are independent of these numbers.

The physical implication is narrowly scoped: the inherited Haar L2 split cannot infer balance from positivity/topology alone. It does not refute a Wilson-specific bound. RC2 therefore retains both endpoint factors inside the actual common heat bridge instead of optimizing the same absolute norms again.

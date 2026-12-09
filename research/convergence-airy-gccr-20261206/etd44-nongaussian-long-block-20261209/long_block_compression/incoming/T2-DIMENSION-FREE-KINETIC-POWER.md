# T2 — whole kinetic powers converge without a link-count penalty

**PROVED-DRAFT.** This is the product of the original temporal kinetic
factors, not the interleaved magnetic Wilson transfer. T3 pays that next
step on a fixed spatial lattice.

On any finite number `b` of original SU(2) links, let

\[
 K_\beta=\bigotimes_{e=1}^b k_\beta,\qquad
 D=\sum_{e=1}^b(-\Delta_e),\qquad t=N/(2\beta),\quad N\ge1.
\]

The common scalar `F0(beta)^b` has already been divided out of the
kinetic convolution. Its constant eigenfunction has eigenvalue one.

## Theorem T2.1

For beta>=1 and every finite b, with no relation between b and beta,

\[
 \boxed{\|K_\beta^N-e^{-tD}\|
 \le\min\{1,E_\beta(t)\}},
\]

\[
 E_\beta(t)=\frac{10}{3e\beta}
 +\frac{25}{12e^2t\beta^2}
 +\frac{5}{16e\beta^2}
 +2e^{-2t\beta^2/7}. \tag{T2.1}
\]

The same estimate holds after restriction to the actual Gauss space and
any electric-center sector: both operators commute with those orthogonal
projections. No cutoff in representations, state-count factor or inverse
vacuum appears. In particular, at any fixed t>0 the error is O(1/beta)
uniformly in the number of links.

### Proof: sum the generator first, then use decay

By Peter-Weyl the two operators are simultaneously diagonal. Fix an
arbitrary complete label tuple and put `C=sum_e C_(n_e)`. If every
`n_e <= beta`, T1.3 gives

\[
 \sum_e d_\beta(n_e)\ge C/(5\beta).
\]

Also `n(n+3) <= (4/3)C_n` for n>=1 and
`sum C_n^2 <= C^2`. T1.2 therefore gives

\[
 \left|\sum_e d_\beta(n_e)-\frac C{2\beta}\right|
 \le\frac{2C}{3\beta^2}
       +\frac{2C^2+3C}{48\beta^3}.
\]

The mean-value inequality
`|exp(-x)-exp(-y)| <= |x-y| exp[-min(x,y)]` bounds the corresponding
power-multiplier difference by

\[
 \left[\frac{4tC}{3\beta}
       +\frac{tC^2}{12\beta^2}
       +\frac{tC}{8\beta^2}\right]e^{-2tC/5}. \tag{T2.2}
\]

Taking the supremum over C>=0 uses
`sup C exp(-cC)=1/(ce)` and
`sup C^2 exp(-cC)=4/(c^2 e^2)`. These give exactly the first three
terms in T2.1. Taking a sum of separate link errors would have lost this
dimension-free conclusion.

If some n_e>beta, let `n0=floor(beta)+1`. Monotonicity in the integer
order gives `d_beta(n_e)>=d_beta(n0)`; T1.3, `n0>=beta`,
`n0<=beta+1`, and beta>=1 imply `d_beta(n0)>=beta/7`. Hence the
Wilson power is at most `exp[-2t beta^2/7]`, and its heat comparator is
at most `exp[-t beta^2]`. Their absolute difference is bounded by the
last term of T2.1. These two cases cover all labels. Both multipliers
lie in [0,1], which gives the additional bound one. QED.

## Uniform kinetic-run error for magnetic insertions

For every integer j>=1, T2.1 implies

\[
 \|K_\beta^j-e^{-jD/(2\beta)}\|\le\delta_\beta,
\]

\[
 \delta_\beta=
 \min\left\{1,
 \frac{10/(3e)+25/(6e^2)}\beta
 +\frac{5}{16e\beta^2}+2e^{-\beta/7}\right\}. \tag{T2.3}
\]

This is uniform over run length and spatial link count. It is the useful
input for T3's insertion expansion, where one replaces entire uninterrupted
kinetic runs rather than accumulating one-step errors N times.

## Scope at the physical gate

This removes a genuine whole-spectrum *kinetic* clock obstruction. It
does not remove magnetic interactions by fiat and does not identify
`1/(2 beta)` with the physical spacing a on the isotropic path.
At beta=O(log(1/a)), those are distinct quantities. A kinetic-only
convergence statement has no vacuum-energy subtraction or information
about magnetic slow modes. T3 records the exact additional price.

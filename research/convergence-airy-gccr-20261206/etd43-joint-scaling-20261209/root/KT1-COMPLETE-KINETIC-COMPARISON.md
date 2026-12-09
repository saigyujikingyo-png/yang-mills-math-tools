# KT1 — complete kinetic propagation admits a volume-uniform heat comparison

Status: **PROVED-DRAFT**. This is an original Wilson *kinetic-factor*
comparison on every finite graph, with complete representation spaces. It
does not compare the Perron-normalized magnetically interacting transfer.

## 1. Statement and exact scope

Let beta>=1. Use probability Haar on every original SU(2) link and the
normalized Wilson convolution `k_beta`, whose degree-n multiplier is
`c_n(beta)=I_(n+1)(beta)/I_1(beta)`. For any finite set E of original links put

`K_W= tensor_(e in E) k_beta`,

`K_H=exp[-sum_(e in E) C_e/(2 beta)]`,

where `C_e=-Delta_(S3,e)` has eigenvalues n(n+2). Both commute with every
original Gauss projection and all global center/electric-sector projectors.
For every real t>=1,

**`||K_W^t-K_H^t|| <= min(1,2/beta)`.**

The same bound holds on any simultaneous reducing physical/sector space.
There is no dependence on |E|, t, maximal spin, or multiplicity. It is an
absolute norm estimate; the common kinetic Perron root is exactly one.
Here t is a power parameter, not a claim about interacting physical time.

## 2. Uniform Bessel barrier, with its proof

Write `R_nu(x)=I_(nu+1)(x)/I_nu(x)`, nu>=0, and `a=nu+1/2`.
The recurrence and differential equation give

`R'=1-(2a/x)R-R^2`.

The two Amos barriers are

`x/[a+sqrt(x^2+(a+1)^2)] <= R_nu(x) <= x/[a+sqrt(x^2+a^2)]`.

For completeness the upper function u is the positive nullcline of the
Riccati equation and has u'>0. The positive Bessel series starts R below u
at zero, so upward contact is impossible. For the lower function l, direct
differentiation, with S=sqrt(x^2+(a+1)^2), gives

`[1-(2a/x)l-l^2]-l'=(a+1)[S-(a+1)]/[S(a+S)^2]>=0`.

The series at zero has R-l>0 to order x^3 (equivalently integrate the
linear equation for R-l from zero with the positive displayed forcing).
Comparison proves the lower barrier on the whole positive axis. These are
the bounds in Hornik–Gruen section3, reproved here to fix the exact range.

For integer k>=1 and beta>0, logarithms imply

`asinh((k+1/2)/beta) <= -log R_k(beta)`

`<= asinh((k+1/2)/beta)+(k+1)/beta^2`.

For the last inequality rationalize the two square roots and use
`log(1+y)<=y`. The elementary global inequalities
`x-x^3/6 <= asinh(x) <= x` and
`asinh(x)>=x/sqrt(1+x^2)` apply for x>=0.

Set `h_n=n(n+2)/(2 beta)` and `e_n=-log c_n`. Summing k=1,...,n gives

`h_n-h_n^2/(6 beta)-h_n/(8 beta^2) <= e_n`

`<= h_n [1+4/(3 beta)]`.

The exact identity used here is
`sum_(k=1)^n(k+1/2)^3=[n(n+2)/2]^2+3n(n+2)/8`.
A second lower bound, valid without a quadratic remainder, is

`e_n >= h_n/sqrt(1+2h_n/beta+1/(4 beta^2))`.

Indeed `(n+1/2)^2 <= n(n+2)+1/4`, so every term in the asinh sum has at
most the displayed common denominator.

## 3. Complete product spectrum, including arbitrarily large total energy

For an arbitrary product label set put H=sum_e h_(n_e) and E0=sum_e e_(n_e).
There is no assumption on the allowed spin-network intertwiners. The scalar
bounds above give

`E0 >= H-H^2/(6 beta)-H/(8 beta^2)`,

`E0 <= H[1+4/(3 beta)]`,

`E0 >= H/sqrt(1+2H/beta+1/(4 beta^2))`.

For the last estimate each h_e<=H, hence one common denominator bounds
the sum from below. The function on its right is increasing in H.

If H<=beta, then E0>=H/2 and

`|E0-H| <= (35/24)H/beta+H^2/(6 beta)`.

With x=tH and t>=1, the mean-value theorem yields

`|exp(-tE0)-exp(-tH)|`

`<= beta^(-1) [(35/24)x+x^2/6] exp(-x/2)`

`<= beta^(-1) [35/(12e)+8/(3e^2)] < 2/beta`.

If H>beta, the other lower bound gives E0>=beta/2. Therefore the
absolute difference is at most exp(-beta/2)<=2/(e beta)<2/beta.
The zero label is equality. Taking the supremum over the *entire* product
spectrum proves the theorem; restriction by the physical and sector
projectors cannot increase the norm.

## 4. Sharp scale and the unpaid magnetic price

The 1/beta scale cannot be replaced by o(1/beta) uniformly in all powers.
On a physical four-link cycle take the degree-one character. The fixed-order
Bessel expansion gives `e_1=3/(2 beta)+3/(4 beta^2)+O(beta^-3)`.
At t=beta/6 its two kinetic multipliers differ by
`e^(-1)/(2 beta)+O(beta^-2)`.
This is a zero-count sharpness corollary, not another event.

For an original magnetic multiplier 0<M<=1 the one-step absolute consequence
is `||M(K_W-K_H)M||<=2/beta`. Dividing by the true interacting Perron root
can destroy the estimate when the graph grows. KT2 tests that issue on a
fully retained, connected original magnetic graph. No product law for
interacting links and no volume-uniform magnetic relative comparison is
asserted here. Analogous Abelian kinetic comparisons are possible; this
theorem alone is not a non-Abelian mass-generation mechanism.

## Sources and novelty

- K. Hornik and B. Gruen, *Amos-type bounds for modified Bessel function
  ratios*, JMAA408(2013),91–101, doi:10.1016/j.jmaa.2013.05.070,
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/ . Read definitions,
  Riccati/barrier mechanism and the two exact inequalities in section3.
  The full short barrier argument needed here is supplied above.
- NIST DLMF10.40.1, fixed-order expansion, used only for the physical-cycle
  sharpness check: https://dlmf.nist.gov/10.40 . It is not used uniformly
  in growing order.
- ETD17's Hartman–Watson representation, ETD36's kinetic conventions and
  ETD42's physical-time warning are inherited with zero novelty credit.

The new project return is the total-energy split paying the *complete*
product/power operator norm without a volume or time factor. All claims
remain proof drafts pending an independent audit.

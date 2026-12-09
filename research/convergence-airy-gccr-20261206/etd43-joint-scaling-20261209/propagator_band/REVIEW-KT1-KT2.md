# Same-team cold review of root KT1 and KT2

Reviewer: `physical_power`, 2026-12-09. Read the complete root drafts
`KT1-COMPLETE-KINETIC-COMPARISON.md` and
`KT2-MAGNETIC-PERRON-PRICE.md` after deriving PB1/PB2 independently. This
is a scoped same-model/team review, not an external audit, and counts zero
ETD events. No source theorem beyond the drafts' explicit derivations is
independently certified here.

## KT1

Recomputed the Riccati lower-barrier residual directly:

`F(l)-l'=(a+1)(S-a-1)/(S(a+S)^2)`.

The leading cubic coefficient of R-l is positive. The upper nullcline
barrier and contact direction have the correct signs. Rationalizing the
two square roots indeed gives the logarithmic slack `(k+1)/beta^2`.

The exact cubic sum is
`[n(n+2)/2]^2+3n(n+2)/8`; dividing by `6 beta^3` gives exactly
`h_n^2/(6 beta)+h_n/(8 beta^2)`. The upper multiplier bound uses
`(n+3)/(n+2)<=4/3`. These identities justify the complete total-energy
bounds after summing over links, with `sum h_e^2<=H^2`.

For H<=beta, the lower bound is actually at least `(17/24)H`, so H/2
is safe. The mean-value estimate gives the displayed `35/24` and `1/6`
coefficients; maxima `sup x e^(-x/2)=2/e` and
`sup x^2 e^(-x/2)=16/e^2` yield a constant below 2. For H>beta the
monotone lower bound exceeds beta/2, and the difference of the two
exponentials is bounded by their maximum, not their sum. This justifies
the claimed volume/time-uniform absolute norm estimate on the complete
product spectrum and its reducing Gauss/electric subspaces.

The physical-cycle sharpness factor is consistent: four edges and
t=beta/6 give leading exponent one and correction `1/(2 beta)`.

## KT2

The matched heat denominator matters. Recomputed from the Fourier
integral with x=(n+1)/sqrt(beta): numerator correction is
`(x^4-6x^2+3)/(24 beta)`; dividing by I_1 and by the heat coefficient
removes the constant and gives `f=(x^4-6x^2)/24`. Squaring both kinetic
sides gives exactly `2(F_b G_0+G_0 F_b)`. The fixed clock shift contributes
`b x^2/2` to F_b, with the stated positive sign.

The scaled domination is viable, rather than an unsupported fixed-spin
asymptotic. For n<=beta, KT1 implies the polynomial-Gaussian difference
bound after the mean-value theorem. For n>beta, the prefix can be made
explicit: when beta>=2 and m=floor(beta), h_m>=beta/8 and KT1 gives
e_m>=beta/16. For k>m one has `(k+1/2)/beta>1`. Consequently
`e_n>=beta/16+(n-m)asinh(1)>=n/16`.
Thus `c_n<=exp(-n/16)` uniformly there; the extra beta is at most n and
is absorbed by a weaker exponential. Together with the elementary
`sqrt(beta)|B_nm|` bound, this supplies the square-integrable envelope
needed for the first-order Hilbert–Schmidt comparison. Adding this
explicit prefix line to the root proof would improve readability; no
contradiction was found.

Independently recomputed the two oscillator moment pairs:
`(3/(4sqrt(2)),15/32)` and `(7/(4sqrt(2)),75/32)`.
They give
`a0=5/64-3/(4sqrt(2))`, `a1=5/16-1/sqrt(2)`.
The clock terms are `3b/(2sqrt(2))` and `sqrt(2)b`. Substitution of
`b*=1/2-5sqrt(2)/96` cancels the first and leaves exactly `5/24` in
the ratio derivative.

The comparison is between two operators converging to the same compact
limit. Their difference has a controlled first order in operator norm,
so integrating the simple-eigenvalue derivative along their segment is
legitimate and does not differentiate the moving charge embedding.
The first excited ratio is explicitly the class-space one; it is not
silently identified with every rooted relative-angular sector.

Finally the exact finite-beta connected-cactus Perron factorization
precedes the cell asymptotic. Thus its `o(1)` is genuinely independent of
M/tree, and the conclusion for M/beta->infinity, including beta~log M,
does not exchange unordered limits. The magnetic interaction geometry is
still the stated cactus, not the original three-dimensional torus. The
actual all-sector contraction and target four-dimensional mass gap remain
unproved, exactly as the root drafts state.

## Outcome

No mathematical contradiction was found in the read scope. Suggested
clarification: include the explicit high-spin prefix bound above in KT2.
This review does not establish an external or formal verification status.

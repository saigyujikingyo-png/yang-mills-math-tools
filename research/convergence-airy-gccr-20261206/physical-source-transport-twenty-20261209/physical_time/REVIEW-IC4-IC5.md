# Scoped adversarial review of IC4 and IC5

2026-12-09. Reviewer: sibling agent `physical_time`, same model family.
This is an internal analytic review, not an external-model or human
audit. It adds **zero ETD-event credit**. Only IC4, IC5 and the needed
inherited theta/ETD36 formulas were read for this task. No other
agent's file was edited by the reviewer, and no extra numerical
parameter sweep was requested or run.

**Conclusion: one rational-certification direction defect was found and
repaired by the author during review; no remaining blocking defect was
found in the scoped arguments.** The physical gap and uniform
fixed-physical-time contraction remain open.

## Finding IC5-R1 — radical rounding direction, repaired

After IC5 equation(6), the first draft said that an upper rational
bound on the radical certified a lower fusion cost. That direction
was reversed. In the nontrivial branch,

\[
\Phi^*(y)=b+c(1-y)-2\sqrt{bc(1-y)}.
\]

An upper radical bound gives a lower bound on the conjugate, and
subtracting that bound gives an **upper** dual objective; it cannot
certify the needed lower cost. A **lower** radical bound gives an
**upper** bound on the conjugate and therefore a certified **lower**
dual cost. The exact equations(5) and(6) were correct; the numerical
rounding instruction was the defective part.

The issue was sent to root and the author immediately. The author
replaced the sentence with the correct directions, and the reviewer
re-read the repaired paragraph. The author also reported adding an
exact opposite-direction regression example; this review does not
claim an independent execution of that new check.

## IC4: actual high-charge square slowdown

The reduced boundary-charge multiplicity space is the stated actual
four-link square with charge2L at its opposite vertices. The spectator
line records external representation indices and adds no kinetic
factor. The basis constraints `a=n+m`, `b=n+2L-m` are exactly the
triangle/parity conditions with fixed charge2L. Automatic external
matrix-index degeneracy is not used to manufacture the slow pair.

The four original kinetic factors are `c_a^2 c_b^2`. The inherited
paired-endpoint recoupling coefficients preserve `m+p=2L`; their
normalized consecutive `n=0` entry is

\[
\frac12\sqrt{\frac{p(m+1)}{(p+1)(m+2)}}.
\]

I checked the normalization from forward and reverse transition
coefficients. The matrix represents the actual bounded multiplication
operator w, hence its full-space spectrum is in[-1,1].

The positive Bessel-series coefficient formula gives strict discrete
log-concavity, including the displayed coefficient ratio for
`I_(N-1) I_(N+1)` versus `I_N^2`. Combined with `I_2/I_1<1`, this
makes the complete kinetic maximum `c_L^4` at `(n,m)=(0,L)`.
The upper bound on the full transfer norm follows from
`exp[beta(R-I)]<=I`; it is not a bound from a finite representation
compression.

Both tent vectors have squared norm `w0(2w0^2+1)/3` and neighboring
overlap `S-w0`. They are separated by one unused m value, so the
quadratic form of R has no cross term between their supports. Matrix
elements leaving n=0 remain in the operator. Applying the global
spectral inequality `exp[beta(R-I)]>=I+beta(R-I)` is legitimate and
does not replace the full exponential by its compression.

The factorial comparison has denominator `L+2-d`: the final factor
in the log estimate indeed has that smallest denominator. The lower
numerator Bessel-series factors and the upper two denominator factors
produce the stated correction `beta^2/(L+2)` after squaring. Finally,
the finite support of the tents makes `K^(-1/2)F` a valid two-dimensional
test space. With `beta delta<1`, the full compact-operator min--max
principle proves the lower bound on lambda1, while the complete
kinetic maximum bounds lambda0 above.

Consequently the ratio tends to one at fixed beta as L tends to
infinity. This is correctly scoped to a charged block normalized by
its own largest eigenvalue. It says nothing about the block's weight
relative to the full physical vacuum: that weight can be very small.
The proof does not assert slow dynamics of the full four-dimensional
Wilson model or typicality of the high charges.

## IC5: fusion cost and relative tail

At distinct vertices, partial endpoint gauge actions commute even
when they touch the same original link: one acts on its left index
and the other on its right index. Their Casimir projectors preserve
the original link labels, commute with the kinetic product and full
Gauss projection, and need not commute with M. The proof correctly
keeps them inside the actual magnetic feature sandwich.

For an original label tuple, setting `x_e=n_e` makes the fusion-cost
constraints feasible. A bad charge sector therefore lies inside the
joint original kinetic tail. The positive operator domination survives
the same M sandwich. The inherited ETD36 relative error then applies
without a new vacuum denominator or full-volume factor.

The convex identity
`Phi(x)=x-b+bc/(x+c)` gives the displayed positive second derivative
and its derivative at0 equal to2/c. Direct optimization yields the
stated conjugate, including the finite limiting value b at y=1 and
infinite value for y>1. The dual inequality only needs Fenchel's
inequality and nonnegative multipliers; it assumes no strong-duality
theorem or numerical optimization certificate.

Jensen at each mixed vertex and the at-most-two endpoint incidences
of an original edge give exactly the factor1/2 in the elementary
cost lower bound. This accounts for a shared kinetic budget and does
not count the two endpoints independently.

## IC5: operator Schmidt rank and magnetic factors

For fixed fused charges, the mixed-vertex gauge average is the tensor
product singlet projector on the representation factors, with identity
on both untruncated multiplicity spaces. Its matrix-unit expansion has
`D(q)^2` terms. The kinetic operators and internal Gauss projections
act on the appropriate multiplicity spaces and can be absorbed into
the side factors. Summing the finitely many retained charge tuples
therefore bounds **operator Schmidt rank**, while leaving Hilbert-space
rank and bulk spectral complexity unrestricted.

The error for the magnetic polynomial sandwich uses
`tilde A_u=D_M A_u D_M`, `||A_u||<=lambda0` and
`||I-D_M||<=eta`. The two norm differences cost at most2eta lambda0.
The text correctly avoids claiming `tilde A_u<=A_u` or pointwise
positivity of a Fourier-truncated kernel.

Here eta must be the **combined** relative error of all crossing
half multipliers. If a single face has Poisson error epsilon, an
explicit permissible choice is
`eta=1-(1-epsilon)^c_cross<=c_cross epsilon`. The displayed D_M
condition already makes this the needed interpretation; the reviewer
sent this wording clarification to the author.

For each crossing degree-D polynomial, at most two original links lie
on its smaller side of the cut. Their product polynomial space has
dimension at most `d_D^2`. Two magnetic sandwiches therefore give
the displayed `d_D^(4 c_cross)` factor. No internal plaquette or bulk
multiplicity is discarded by this counting argument.

## IC5: entropy estimate and planar counts

The exponential rank bound follows by inserting `2^(u-C(q))` into
the retained sum and using the additive cost lower bound. For beta>=1,
the two elementary bounds for Phi give respectively
`exp[-(log2)q^2/(14d beta)]` and `2^(-q/14)`.
Extending each part to all nonnegative q is an upper bound. The
integral comparison with `(x+2)^2 exp(-t x^2)` and the geometric
sum `(1+r)/(1-r)^3` give the stated C-star, including all constants.

For the specified planar link partition, the two mixed vertex planes
have L-incidence counts5 and1. Original transverse links in the
first plane are incident to two mixed vertices and must only be
counted once in S. This gives `s=4 A_cut`, while the four crossing
plaquette layers give `c_cross=4 A_cut`; `|W|=2 A_cut`.
Thus `2^(3s/2)=64^A_cut` and the product degree factor is
`5^(3 A_cut/2)`. The rank estimate(11) has the correct powers of
beta, C-star and the interface area.

No rank estimate here controls the signed residual dynamical norm or
eliminates the boundary-charge slowdown. Those remaining obligations
are stated explicitly and are essential to composing this result with
the physical-time or signed-transport streams.

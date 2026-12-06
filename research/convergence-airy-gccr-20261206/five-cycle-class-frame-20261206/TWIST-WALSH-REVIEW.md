# Directed independent review of the full-twist Walsh filter

2026-12-06. Reviewed the root draft
`five-cycle-walsh-work/TWIST-WALSH-FILTER.md`, TW1–TW12, against the supplied
baseline `52a56fa0f82c8cab32da432da231fa4862b282c2` and the definitions in
CB-Z2/ETD-05. This was a separate direct algebraic review; the root's new
enumeration program was not rerun by this reviewer. No external model
session, external percolation proof, or physical Wilson sampling is implied.

## Verdict

**The finite identities and the displayed conditioning bound pass.** The
correct denominator is A_0; the true full common q law remains in every
expectation; the projected numerator has exactly four characters and its
denominator has one constant plus three nonconstant characters. The
amplitude–class countercontrol is valid and is correctly kept separate from
the actual SU(2) Haar-induced joint law.

One scope clarification is recommended: optimality of TW10 means sharpness
over probability data with only A, B and delta specified. Its bad point-mass
equality control is not itself a finite-coupling Wilson kernel, whose twist
probabilities are all positive. This does not change the theorem or bound.

## 1. Original center law and shift, TW1–TW4

Measurable lifts and independent uniform center bits give the exact
conditional partition with the factor 2^(-|E|). The full twist sum has
the separate prior 2^(-6). Conditioning that actual joint law on
H=<01,02,03,23> recovers the original comparison because all q and twist
normalizations remain common.

On the closed-sign event, the finite torus cohomology statement
`z=D sigma0+T zeta` gives the partition shift by a single change of the
summed center bits. No continuum interpretation of zeta is required.
Consequently `P(tau|q)=K_J(tau+zeta)` is correct. The shifted argument does
not remove correlations between J(q) and zeta(q) in the true q marginal.

## 2. Positive conditional Fourier kernel, TW5–TW6

The finite product expansion keeps precisely `D^T eta=0` after summing
sigma, with coefficient `prod tanh J_p`. Grouping by `T^T eta=s` yields
the stated A_s. Summing all 64 twists kills every s except zero:

    sum_u Z_J^+(u)=64 (prod_p cosh J_p) A_0(J).

Thus the coefficients of K are exactly A_s/A_0, not A_s/sum A_s.
The empty current proves A_0>=1. Their nonnegativity follows from the
current expansion; their upper bound one follows from their being ±1
character expectations under a positive probability kernel. There is no
unjustified positivity assertion for the frustrated q-averaged law.

## 3. H projection and all seven selected moments, TW7–TW9

The annihilator is L={0,12,13,12+13}. Character orthogonality gives

    1_H(tau)=(1/4) sum_(s in L) chi_s(tau).

Multiplying by chi_23 shifts the index set to 23+L. Conditional use of
TW4 therefore yields d=4 P(H|q) and n=4 E[chi_23 1_H|q]. All factors
of four in the displayed projected ratio are correct. The target sets
are disjoint and 23+L contains no zero character. On the good event
`0<d<=4` and `|n|<=d` follow pointwise at finite coupling.

This verifies the exact scope: seven weighted character corrections
suffice for the one stated H-conditioned magnetic comparison, not all
electric sectors or the physical spectrum.

## 4. Bad-set robustness, TW10

Let A=D_g/4, B=N_g/4, bad H mass a, and bad signed H mass y. Then
`0<=a<=delta`, `|y|<=a`, `|B|<=A`, and

    |b| <= (|B|+a)/(A+a).

The derivative in a is `(A-|B|)/(A+a)^2>=0`, so a=delta gives precisely
`(|N_g|+4delta)/(D_g+4delta)`. This is stronger than simply putting the
bad mass in the numerator while omitting it from the denominator.
The statement covers A=0 whenever the actual conditional quantity is
defined; when delta=A=0 the conditional comparison has no positive mass
and must not be formed.

For the independent sharpness control, uniform good twists with total
mass 9/10 have A=9/40, B=0. A bad point mass 1/10 inside H with positive
sign gives `(1/10)/(9/40+1/10)=4/13`. As noted in the verdict, this is
sharpness in the unrestricted probability class. It is not a new claim
about a finite-temperature Wilson measure attaining the extremum.

## 5. The actual-cell current space and correlation countercontrol

The stated 24-face support has an elementary proof independent of rank
software. In any one of its six coordinate two-tori, an edge parallel to
one coordinate with its other coordinate equal to one belongs to no
other chosen two-torus. Closure at such edges forces equality between
the two face coefficients across that direction. Applying this in both
directions forces all four face coefficients on that torus to coincide.
Thus every closed support is a union of the six whole two-tori. They are
independent and each carries its distinct standard homology generator.
The boundary rank is therefore 24-6=18, and A_0=1 on this restricted
activity support.

The conditional kernel factorization follows exactly:

    K_J(u)=prod_i (1+r_i chi_i(u))/2.

Uniform zeta gives uniform output coordinates away from 23, independently
of the 23 output, because all other r_i are fixed and the input bits are
independent. Thus conditioning tau_12=tau_13=0 changes no 23 expectation.
The remaining expectation is

    (1/2)[(1/2)^4-(1/3)^4]=65/2592.

Every r_i lies strictly between zero and one, so all conditional twist
probabilities are positive. The finite binary gauge kernels are genuine
conditional models on the stated four-dimensional cells. The chosen
uniform-label, label-dependent-amplitude mixing law is explicitly a
constructed countercontrol and is not identified with the original
SU(2) q measure. This distinction is essential and is present in the draft.

## 6. Dense approximation and remaining physical input

Replacing a_s by one yields the geometric H indicator. The constant
denominator character already has a_0=1 and contributes no error; the
three other denominator errors and four numerator errors are bounded by
the seven displayed expectations of 1-a_s. Their signs and good-set
normalization are correct. The dilute, dense and intermediate descriptions
are different uses of one finite identity, without a convergence theorem
being assumed.

The unrepaired physical input is correctly identified: actual amplitude-
conditional class balance or the seven weighted moments, a paid bad-q
probability, and a nonvanishing conditioned mass at the physical scale.
No property of uniform class marginals alone supplies these inputs.

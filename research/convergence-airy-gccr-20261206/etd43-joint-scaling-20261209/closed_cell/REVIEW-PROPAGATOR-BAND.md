# Scoped cold review of PB1/PB2

Reviewer: sibling closed-cell stream, same-model team. This is not outside-model
independent audit or formal verification. Review adds zero research events.

Read the complete `../propagator_band/REPORT.md`, then the full original
CBDV `boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md` through its atom bound,
and the ETD42 BW1 kinetic-tilt provenance. No blocking issue was found under
the displayed inherited assumptions. The following are the actual checks.

## PB1

1. The partial charge atom estimate is used correctly. BA3's normalized
   adjacent-block norm 1/2 yields a discrete Dirichlet form bounded by 2d;
   the two-ended telescope gives `p_m<=sqrt(2d)`. PB1 substitutes only the
   actual Perron vector's curvature deficit. It does not need BA3's
   all-window claim. The underlying vacuum curvature remains an inherited
   draft input, not independently re-proved by this review.
2. A nonnegative Fourier-polynomial density of degree W factors by
   Fejer–Riesz. The kth shift splits into residue chains of at most
   `floor(W/k)+1` vertices. Taking the phase-rotated real part gives the path
   adjacency spectrum with maximum `cos(pi/(floor(W/k)+2))`. This also
   gives zero for k>W; complex coefficients do not invalidate the modulus
   bound.
3. `Pr(|m-n|<h)<=(2h-1)alpha` is an algebraic product of one scalar marginal
   with itself. It introduces no spatial independence assumption. The
   weighted pair sums for the actual rank-one Perron projector retain every
   multiplicity and remain legitimate countable absolutely convergent sums.
4. The purity bound gives `||sigma||<=sqrt(Tr sigma^2)`, and the state is
   trace one because this is a genuine probability phase average. The
   lower constants in (12)–(13) follow from
   `1-cos x>=2x^2/pi^2`, `floor(W/h)+2<=W/h+2`,
   `1-r^2>=1-r`, and `1-sqrt(1-y)>=y/2`.
5. The choice `h=floor(1/(8alpha))`, alpha<=1/16, has
   `h>=1/(16alpha)` and zeta>=3/4. The stated thermal lower scale is
   therefore valid with constants depending on the inherited C_vac.
6. `X_t<=q_t I+(1-q_t)P` is a spectral inequality, not a gap proof.
   Applying the unital positive map yields (15). The report explicitly
   keeps the needed actual q_t margin unpaid.

## PB2

1. All N_x commute, and the joint arithmetic–geometric mean inequality is
   a pointwise nonnegative spectral-calculus inequality. Its use in the
   quadratic form of X_t^(1/2) is valid; separate charge moment bounds
   suffice for each mixed monomial at fixed total order.
2. In a 2r-fold commutator term, k charge multiplications lie on the left
   and 2r-k on the right. The X_t^(1/2) factorization bounds this term by
   `sqrt(M_(2k) M_(4r-2k)) beta^r`. Counting choices gives exactly (17),
   including repeated switch labels. The endpoints use M_0=1.
3. The even second difference contributes a factor one-half. Its second
   moment bound 2 pi^2/w^2 therefore gives pi^2/w^2 per E_x. Repeating r
   times yields the factor pi^(2r), with the stated mixed commutator.
4. The telescoping maps C_x commute with all E_y and are contractions.
   Thus the expansion of `(I-Phi)^r` produces the rth power of
   `sum_x w_x^-2`, with no hidden independence and no exponential boundary
   count. The high-order constant remains visible, so r must be fixed.
5. `B_r=I-(I-Phi)^r` preserves the endpoint band: a zero joint multiplier
   remains zero under `1-(1-z)^r`; a diagonal multiplier one stays one.
   Its norm as a map is at most 2^r-1 by the binomial expansion. This is
   separate from positivity, which fails.
6. Independently evaluated the displayed 3-by-3 determinant using Python
   `Fraction`: `1-2(8/9)^2+2(8/9)^2(11/36)-(11/36)^2`
   is exactly `-2225/11664`. The actual character-space Perron vector has
   positive coefficients because the complete compact matrix is strictly
   positivity improving in that basis. Congruence by its first three
   positive coefficients preserves the negative determinant. Norm
   convergence of fixed-graph powers to that Perron projector transfers
   nonpositivity to sufficiently long finite powers.

The complete-domain argument uses bounded charge moments and commuting
finite-charge compressions. Multiplicity spaces need not have finite rank;
the strong-limit bounded-form argument remains valid. PB0 is correctly
credited zero as a substantive but direct inherited refinement. PB1 and PB2
address distinct positivity and cancellation obstructions. Neither calculates
the complete interacting block, changes Maxwell dispersion, or proves an
infrared Wilson margin.

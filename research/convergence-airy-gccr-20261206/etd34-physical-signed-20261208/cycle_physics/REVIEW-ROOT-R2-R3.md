# Scoped cold review of root R2 and R3

Reviewer: sibling agent `cycle_physics`, same model family, 2026-12-08 project date.
This is a **zero-cycle proof review**, not independent external-model validation,
Lean verification, or a computational certificate of the Wilson spectrum.

Reviewed the complete drafts `root/R2-PHYSICAL-CENTER-QUOTIENT.md` and
`root/R3-PAID-PERRON-CAP.md`, with `root/R1-SINGLE-CUT-PHYSICAL-SPECTRUM.md`
read for the definition of the original physical operator and finite cut.

## R2: exact physical electric admission

No substantive defect found in the displayed claims.

1. The full center group acts freely on raw link configurations. Taking the
   quotient before the local-gauge quotient avoids any unstated absence of
   gauge-orbit stabilizers. Center invariance gives the uniform finite-orbit
   disintegration with exactly the factor `1/|H|`.
2. In the positive lifted pair measure, summing the relative center gluing
   gives the actual Markov row and both actual quotient marginals. The
   signed character transform has the same scalar and actual marginals.
3. Substitution into the Markov action proves the asserted unitary
   equivalence on the full character-equivariant raw Hilbert space. Its
   non-Gauss summand is killed by the original endpoint projections, so it
   adds only zero modes. The nontrivial character norms are exactly the
   physical electric norms. The neutral `Q-Pi_1` includes the complete
   physical neutral excited space, as well as harmless zero modes.
4. The trace statement is valid for the trace-class original block with its
   specified invariant diagonal representative. It does not identify a
   capped pair expectation with the original periodic twist ratio.
5. Section changes conjugate by multiplication by a character-valued sign.
   Norms, absolute rows of every signed operator power, and closed cycle
   signs are invariant. Raw replica-link discrepancies do not enter.

## R3: actual cap normalization and physical eigenvalues

No substantive defect found in the displayed claims.

1. Multiplying the pointwise envelope by the positive Perron cap gives
   `a0 <= Lu/u <= a0/kappa` without a spectral-gap premise or a bound on
   the distance between the cap and the original vacuum.
2. The actual marginal is `u^2 r / Z_u`. Multiplication by its square root
   conjugates the conditional operator exactly to
   `r^(-1/2) L r^(-1/2)`. Dropping the row ratio would be incorrect; the
   draft retains it.
3. Generalized Rayleigh quotients give
   `r_min s_j <= l_j <= r_max s_j` separately in every electric sector.
   This argument does not require the multiplication by `r` to commute
   with `L`. In the neutral sector it compares the ordered second
   eigenvalues, so the different vacuum vectors do not get identified.
4. Combining the row and Perron brackets gives the factor `kappa^-1` in
   the physical upper bound and `kappa` in the lower bound. The largest
   of all seven nontrivial electric norms and the second neutral norm is
   the required complete physical excited-space certificate.
5. For the actual capped quotient law, set `T=S_chi,u`, `B=T*T=S_chi,u^2`
   and `D=Q_u*Q_u=Q_u^2`. These satisfy CP1's original-law hypotheses.
   An almost-everywhere reserve for `|B^k|` gives the exponent `1/(2k)`
   for the norm of `S_chi,u`. The strict electric acceptance threshold
   `eta > 1-kappa^(2k)` is therefore correct. A mean reserve does not
   imply the required operator bound without a separate source completion.

The drafts explicitly leave physical phase occupation, the neutral bound,
uniform continuum estimates, and cost of evaluating the finite-cut Gram
matrix OPEN. This review makes no claim to have computed those inputs.

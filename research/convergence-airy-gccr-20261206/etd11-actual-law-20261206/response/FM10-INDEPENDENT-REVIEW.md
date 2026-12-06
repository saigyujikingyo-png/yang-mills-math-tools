# Independent audit of FM10 flat-twist UV subtraction

Reviewer `/root/dressed_response`; date 2026-12-06. Reviewed the parent draft `FM10-FLAT-TWIST-UV.md` and ran `fm10_flat_twist_checks.py` without modification. This is an independent child-agent review, not an external model session or Lean replay; it is not a new ETD cycle.

**Verdict: PASS for the stated finite-difference heat operators and Gaussian reference scope.** No interacting Wilson-law bound is supplied or implied.

## Checked derivations

1. **Color shifts.** Conjugation by `iσ2` fixes color 2 and reverses colors 1,3; conjugation by `iσ3` fixes color 3 and reverses colors 1,2. The three listed shifts are correct. Although the SU(2) lifts anticommute, the adjoint seam holonomies commute. The lattice corner sign correctly makes the reference a zero-action original twisted-Wilson configuration.
2. **Image coefficient and sign.** Summing the three adjoint characters minus three periodic copies gives `Ξ=0` when both relevant winding numbers are even and `Ξ=−4` otherwise. Every image factor is nonnegative. Hence `D_a≤0`, and the zero-winding contribution cancels at each finite cutoff. No determinant asymptotic is needed for this cancellation.
3. **Contour estimate F5.** For the Fourier integral of `p_t(n)`, shifting by `−iλ` gives `exp(−nλ+2t(coshλ−1)) p_(t coshλ)(0)` after taking absolute values. Integer `n` and periodicity cancel the vertical sides. The Gaussian integral from `1−cos u≥2u²/π²` gives `p_v(0)≤sqrt(π)/(4sqrt(v))≤v^(−1/2)`. For `λ=min(n/(4t),1)`, the two regimes give respectively `−n²/(8t)` and at most `−n/2`; both imply F5. The `n=0` and small-`t` cases are also covered.
4. **Uniform image sum.** Since `a≤sqrt(s)≤Lmin`, both terms in the minimum are at least `|w_i|Lmin/sqrt(s)` for nonzero winding. Multiplying four prefactors gives exactly `V s^(−2)`. Under the narrower actual hypothesis `ell≤Lmin/8`, `q≤e^(−1)<1/2`, and the geometric sum divided by `q` is at most 160. Thus the coarse constant 640 in F6 is valid.
5. **Integral.** Substitution `u=c/sqrt(s)` in `640 V∫s^(−3)e^(−c/sqrt(s))ds` gives `1280 V c^(−4)∫u³e^(−u)du`. The displayed cubic polynomial and sign in F7 are correct.
6. **Continuum passage.** Centered momentum representatives obey the stated `16|k+α|²/L²` lower bound; Gaussian domination gives convergence at fixed positive proper time. F6, divided by `s`, is integrable down to zero and supplies domination for the cutoff integral. This is a heat-operator limit, not an exchange of physical Wilson volume and continuum limits.
7. **Zero-mode subtraction.** There are three periodic constant color modes and no twisted constants. Deleting only the former gives `D'_a=D_a+3`, hence `Γ'_a=Γ_a−3log(ell²/a²)`. The sign in F8 is correct. It is necessary to keep this qualification when linking to primed determinants or collective-coordinate integrals.
8. **Gaussian scope.** At a flat reference the four vector components and one complex ghost yield coefficient `1/2×4−1=1`. This is the background-gauge one-loop heat reference, not a positive interacting distribution. The explicit zero-mode/stabilizer qualification is adequate.

## Replay result and boundary of the checks

The unmodified checker passed: 486, 864 and 1536 exact corrected-flat faces on its three geometries; 238 signed-cycle trace identities; 36 direct four-dimensional walk equalities; exact color-parity coefficients, local-moment cancellation and rational constants. Script SHA-256: `aa8c946938f3c787257da0705a1ec08cda6760fbc300e83c236a370fd9b24ed2`.

The small test geometries need not have a nonempty UV interval satisfying `a≤ell≤Lmin/8`; they check the algebraic identities, not F6 numerically. This is already consistent with the stated evidence scope. No repair is required for the analytic theorem. U(1) lacks the same zero-action magnetic twist realization, while the abstract heat image identity itself is group-independent and proves no confinement statement.

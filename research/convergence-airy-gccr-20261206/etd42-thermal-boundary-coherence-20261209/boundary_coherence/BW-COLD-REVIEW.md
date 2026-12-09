# Cold review of the parent's two coherence-band proofs

Reviewer: the separate `boundary_coherence` research agent, 2026-12-09.
This is an in-session independent derivation, **not external peer review**,
not an independent model claim, and not a Lean kernel replay. Reviewed the
complete BW1/BW2 drafts and re-read ETD36 R1–R3 and ETD39 R2–R4.
The reviewed files are `../root/BW1-SUBTHERMAL-COHERENCE-NOGO.md` and
`../root/BW2-POSITIVE-COHERENCE-BAND.md`.

## Outcome

No mathematical error found in the displayed deductions under their
explicit inherited assumptions. The upper construction does not use the
full-window reflection positivity assumption; the lower impossibility
statement does. No actual infrared contraction has been proved by either.

## Checks actually performed

1. **The actual weighted form.** On a simultaneous edge-Casimir/partial
   charge block, Gauss invariance forces the two sides to carry dual
   irreps of common doubled spin `m`. Their individual edge-label sums
   are each at least `m`. For `c=4 beta+2`,
   `Phi(n)=n+2-c+c(c-2)/(n+c)` has nonnegative second derivative.
   Jensen on the six distinct incident original edges therefore gives
   `sum Phi(n_e)>=6 Phi(m/3)`. All these Casimirs commute. ETD36's
   coefficient inequality before the magnetic sandwich gives, first for
   finite positive sums and then by monotone convergence,
   `V* 2^[6 Phi(N/3)] V <= A^S <= ||A^S|| I <=512 lambda I`.
   The middle inequality here is the elementary PSD norm bound. It is
   **not** an invalid inference of form order from pointwise kernel order.

2. **Tail as whole-operator norm.** For a high-charge projection `Q`,
   `QGQ=(QV)(QV)*`. The weighted-form estimate bounds `||QV||^2`,
   hence `||QGQ||`, on all physical input vectors. No unknown Perron
   density occurs, and the common normalization is the full `lambda`.

3. **Subthermal bins.** The dimension bound
   `D_I<=w(R+w+1)^2` is valid for a bin starting below `R`; a bin
   starting at least `R` is handled by the tail. With
   `epsilon=w/sqrt(beta)` and
   `R=ceil(sqrt(beta) epsilon^(-1/4))`, `w>=1` implies
   `R=O(beta^(5/8))`, so `R/(3 beta)->0`. The finite-set dimension
   ratio tends to zero like `O(epsilon^(1/2))`; the tail exponent
   tends to infinity like `epsilon^(-1/2)`. Both inputs are needed.

4. **All infinite bins and positive band maps.** Orthogonal block
   sums have norm the supremum of block norms, even with infinitely
   many bins. The shifted partition count gives the exact Fejer
   coefficient. A probability phase average with Fourier range `w`
   has only three adjacent length-`w` block diagonals. For a positive
   block matrix, Cauchy–Schwarz for its quadratic form bounds each
   off-diagonal block by the geometric mean of the diagonal norms.
   The scalar tridiagonal bound `3 alpha` follows by testing finite
   block vectors and taking their dense limit. The estimate on
   `||G-Phi(G)||` also has the asserted upper bound `lambda`, since
   both operators lie between `0` and `lambda I`.

5. **Moments and the unbounded charge generator.** For
   `m<=3 beta`, `6 Phi(m/3)>=2m^2/(21 beta)`; for `m>3 beta`,
   it is at least `2m/7`. Maximizing
   `m^(2k) exp(-a0 m^2/beta)` and
   `m^(2k) exp(-b0 m)` yields the stated `B_k`; the second bound
   is multiplied by `beta^k>=1`. Thus the stated forms make
   `N^k V` bounded for `k=1,2`. Polar decomposition gives
   `G^(1/2)=V U*`, hence the same bounds for `N^k G^(1/2)`.
   This proves the bounded extensions of `N^2G`, `GN^2`, and `NGN`
   separately, with constants `sqrt(M4) beta lambda`,
   `sqrt(M4) beta lambda`, and `M2 beta lambda`.

6. **Double-commutator domain.** On `P_L=1_[0,L](N)`, the generator
   is bounded, while its multiplicity spaces need not be finite.
   The ordinary second-difference identity applies to `P_L G P_L`,
   and its double commutator is `P_L [N,[N,G]] P_L`. These operator
   bounds pass to `G` by strong convergence. This is a valid way
   around an unstated differentiability domain for the full unbounded
   `N`. The same finite-compression proof bounds the first difference
   using `||[N,G]||<=2 sqrt(M2 beta) lambda`; consequently the phase
   orbit is actually norm continuous. The probability integral can
   be defined weakly/strongly first, or as this norm-continuous
   integral. Adding this sentence would improve exposition, but is
   not a missing mathematical hypothesis.

7. **Jackson constants.** Direct convolution gives
   `Z_w=w^2+2 sum_(j=1)^(w-1)j^2=(2w^3+w)/3` and Fourier range
   `2w-2`. Using `|D_w(t)|<=min(w,pi/|t|)` gives
   `(1/pi)[w^4(pi/w)^3/3+pi^4(w/pi-1/pi)]
   <=4pi^2 w/3` for the unnormalized second moment.
   Dividing by `Z_w` gives `2pi^2/w^2`. The even-kernel
   second-difference identity contributes a factor `1/2`, so the
   claimed `C_J=2pi^2(sqrt(M4)+M2)` is consistent.

8. **Several vertices and physical time.** Partial group actions
   at different vertices commute even on their shared edge, where
   they act on opposite sides. Their central spectral multipliers
   therefore commute. Contractive telescoping costs the sum of the
   one-vertex norm errors without any independence assumption. If
   `||G-T||<=epsilon lambda` and `||T||<=lambda`, normalization
   changes the bound to at most `2epsilon`; `N_phys` contraction
   powers cost at most `2 N_phys epsilon`. No fixed physical-time
   conclusion follows by simply leaving `epsilon` fixed.

## Limits of this review

The inherited ETD36 Bessel comparison was read in full and its use was
checked. This review did not re-prove every inherited Wilson existence,
trace-class, SD5/RP, or free-energy input. It did not establish optimality
of the moment constants or the `sqrt(s)` sufficient multiple-switch
cost. It gives no computational tractability of contracting the surviving
infinite-rank bulk, and no complete nonvacuum spectral bound.

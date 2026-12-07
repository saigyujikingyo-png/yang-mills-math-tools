# Cold review of JD1–JD3

Reviewer: `/root/physical_source_cycles`, a separate internal agent in this group. Date: 2026-12-07. **Review only: zero new ETD cycles.** This is not an external Fable review, a Lean replay, or an independent construction of the physical theory.

Reviewed the completed JD1, JD2, JD3 proof files and `jd_checks.py` in `/workspace/scratch/1b8bce5f82c8/joint-direction-work/`. The source and event ledgers were also read for scope. The present review checks the new conditional-law composition and scalar certificate; the final projected-ratio conclusion inherits the historical ETD15 rank comparison, GR1 and MT1 assumptions rather than re-proving their entire transfer setup.

## Verdict

**SCOPED PASS. No additional mathematical correction was found.** The direction-dependent loss is paid under the actual white marginal, with its original conditional normalizers. The selected-group argument permits shared unselected neighbors and does not require white-spin independence. The period-two exclusion, the factor `s^(-1/2)` and the two-sided oscillation cost are necessary and are present.

The exact scalar certificate improves the stated finite bare sufficient window from `J=0.343` to `J=0.352`. This does not assert an optimal threshold, a fixed-physical-scale RG entry theorem, an all-source transfer estimate, or a continuum mass gap. Those gates remain open.

## JD1: actual one-coordinate law and directional kernel

With the opposite color, exterior and seam labels conditioned, the reoriented Wilson pair action gives the literal one-spin law `nu_h(du)=exp(h.u)dH(u)/Z4(|h|)`, where `|h|<=6J`. The genuine frozen exterior enters through orthogonal transports and is not replaced by an independent field. Conditional black independence is used only for the pure pair action; JD3 separately pays the additional interaction case.

The disk formula has the correct normalization. The first two coordinates of uniform `S^3` have density `1/pi` on the unit disk. At fixed coordinates, the remaining two coordinates form a uniform circle, whose tilted integral is `I0(r sqrt(1-x^2-y^2))`. Division by `Z4(|h|)` retains the conditional normalizer. Simultaneous coordinate inversion justifies the displayed `cosh` version. The collinear case allows any second orthogonal coordinate.

The moment matrix used is the **raw** second moment, not the covariance. Its transverse and longitudinal eigenvalues are

`m_perp=I2(r)/(r I1(r))`, `m_parallel=1-3 m_perp`,

with the correct `r=0` limit `1/4`. Cauchy–Schwarz and arithmetic–geometric mean give the two Gram-sensitive quadratic bounds. The coefficient of `m_parallel` in the final eigenvalue bound is nonnegative; the absolute-coordinate likelihood ratio shows its required monotonicity in `r`. The attained aligned case prevents a pointwise strict improvement uniform over frozen directions, exactly as the document states.

## JD2: strict angular loss without discarding its law

For an even nonnegative function `g`, inversion gives

`E_(nu_h) g = E_H[g cosh(h.u)]/Z4(|h|) >= E_H g/Z4(6J)`.

This bound is uniform in the actual conditional field. The `1/Z4(6J)` factor cannot be omitted.

The identity

`q_J(c)=1/2 E_H(f(a.u)-f(b.u))^2=m0-E_H f(a.u)f(b.u)`

is correct. Each tilted square moment is bounded by the aligned value `B`: a layer-cake proof uses antipodal cap superlevel sets, whose overlap is at most the smaller cap measure, attained for aligned axes. Increasing the tilt magnitude then increases the aligned even moment. Together with the even lower bound for the squared difference, this gives `M_h(a,b)<=B-q_J(|a.b|)/Z`.

The absolute-product formula on `S^3`, including its constants, is

`E_H |a.u||b.u|=(sqrt(1-c^2)+c asin(c))/(2 pi)`.

The derivative lower bound for `tanh(Jx)` yields the stated explicit quadratic angular loss. Independently, the fourth-degree identity

`E_H[((a.u)^2-(b.u)^2)^2]=(1-c^2)/6`

gives the local four-direction improvement with coefficient `J^2 tanh(J)^2 sech(J)^4/(12Z)`. No global two-circuit occupation result is inferred from this local statement.

Fubini gives the exact orientation average `qbar=m0-m1^2`. Concavity `tanh(Jx)>=x tanh(J)` on `[0,1]` gives `q_J(c)<=qstar=m0-tanh(J)^2/(2 pi)` without assuming unproved monotonicity of `q_J(c)`. The averaged absolute-direction constant `1/2-32/(9 pi^2)` is also correct.

## JD3: conditional mixture and shared-dependency tower

### Actual conditional marginal

Fix every white variable except `u_y`. If all black variables and labels are additionally conditioned, `u_y` has the original bounded-field tilted Haar law. Removing that further conditioning produces a positive mixture of such laws. Its weights contain the genuine partition normalizers, and the uniform even-function lower bound survives this mixture. Orthogonal transports and a distinct conditioned white neighbor give

`E[q_J(|A u_y . B u_z|) | other whites] >= qbar/Z`.

The same conclusion survives posterior label mixing. It is not an assertion that the white marginal is Haar or independent.

### Two-loss grouping

After conditioning the whites and integrating the black variables, a simple circuit of length `L` yields

`B^(L/2) E_white prod_x(1-k q_x)`, with `k=1/(BZ)`.

Suppressing black vertices gives a cycle on `L/2` distinct white vertices. A nonadjacent set of `floor(L/4)` white vertices has pairwise edge-disjoint incident groups. The two factors in one group obey

`(1-k q1)(1-k q2) <= 1-k(1-k qstar/2)(q1+q2)`.

Each selected coordinate therefore removes its group at cost at most

`s=1-k(2-k qstar) qbar/Z`.

Other groups may share its **unselected** neighbors, but are measurable off the currently integrated selected coordinate. This is enough for repeated conditional expectation. Independence is unnecessary. For an odd compressed cycle the leftover factor is at most one. For a compressed two-vertex cycle, its parallel edges still connect two distinct original white variables, and one valid two-factor group remains.

Consequently the claimed original-law moment bound

`E_mu prod_(e in C) t_e <= B^(L/2) s^floor(L/4)`

follows. Nonnegativity of the factors and `0<k qstar<1` hold for the exact quantities and are separately checked for the outward certificate inputs.

### Geometry and prefactor

A period-two original parallel-edge circuit can use the same white variable twice with identical transport, giving identically zero angular loss. It cannot be admitted into the strengthened estimate. The stipulated even transverse periods at least four and simple original circuits of length at least four prevent this error. They do not prohibit the harmless compressed two-vertex cycle just discussed.

For even `L`, `floor(L/4)>=L/4-1/2`. Thus with `v=sqrt(B) s^(1/4)`, the bound is `s^(-1/2) v^L`. The prefactor is required for `L=2 mod 4`; replacing it by one is not justified. The document retains it in the unchanged nonbacktracking sum and all numerical certificates.

The factor four from the inherited projective denominator comparison remains present. Restoring the global imbalance via `b<=r_slab^N2` still requires genuine MT1 and its actual static positive trace weights. No independence of physical slices is assumed.

## Even-background and source scope

For a common additional log weight `Psi` with coordinate oscillation at most `omega`, comparison of normalized positive conditional densities gives the black upper factor `exp(omega)` and the white lower factor `exp(-omega)`. Both are required. They lead to exactly

`s_omega=1-exp(-omega) k(2-k qstar) qbar/Z`,

`v_omega=exp(omega/2) sqrt(B) s_omega^(1/4)`.

Even if `Psi` couples black variables, each circuit factor depends on only its own black coordinate once the whites are conditioned. A uniform conditional bound can therefore be applied sequentially. The same normalized-density comparison followed by a positive mixture justifies the white lower bound. An upper rational bound `E>=exp(omega)` is conservative in both places.

This adapter requires independence of `Psi` from each erased center sign and changed seam label, as stated. A center-sensitive loop or source cannot be absorbed into `Psi` without accounting for its change. Sources supported only in the frozen exterior cost nothing in the **conditional** calculation; that fact alone does not establish arbitrary original-source compatibility when reassembling a globally projected transfer expression. Likewise an arbitrary coarse `Psi` may not preserve MT1. The global conclusion inherits its genuine transfer and source conditions, and the text does not claim a new unconditional coarse transfer construction.

## Exact checker and outward arithmetic

Independently executed

`OPENBLAS_NUM_THREADS=1 python joint-direction-work/jd_checks.py`

and saved the output as `JD-REPLAY.json` in this review directory. Exit code was zero. Parsed JSON is exactly equal to the completed `JD-CHECKS.json`.

The following certificate primitives were checked independently:

- The alternating Machin enclosure for `pi`, the positive Bessel/moment series and its geometric tail are outward bounds.
- `Q(x)=x-x^3/3<=tanh(x)<=P(x)=x-x^3/3+2x^5/15` on the used interval, with `Q>=0`. The Riccati residual for `P` is positive; the derivative proof for `Q` is valid.
- Signed polynomial moment coefficients use the proper lower or upper interval endpoint. The Haar odd moments used in `E P(J|w|)` have the correct coefficients.
- The lower bound for `qbar` and upper bound for `qstar` have the correct subtraction directions. Ceiling/floor rational rounding and the exponential tail are conservative.
- Replacing `B,Z,qstar` by upper bounds and `qbar` by a lower bound can be justified by rerunning the conditional proof with those constants; it does not require a blanket monotonicity assertion for the composite expression `s(J)`.

At `J=44/125`, the exact rational comparison is `625 B^2 s=0.9868604038617168...<1`; independent bounds give `5v<0.997` and `s^(-1/2)<1.07`. The separately certified old-gate lower bound `25 B_true>1.06048508853...` confirms a real improvement at this point. The large-torus certificate `<0.391624<1/2` is an analytic finite bound, not a simulated `8192^4` lattice.

At `J=0.3, omega=0.37`, `625 B^2 E^2 s_E=0.9766252318564874...<1`, while the old paid-background gate has lower bound `25 B_true exp(omega)>1.052521478719...`. This is a genuine gain in the specified oscillation budget.

The floating disk quadratures remain diagnostics only; their residual tolerances do not enter exact acceptance. A failure of this certificate at `J=0.353` is not a counterexample to the exact theorem or to Yang–Mills theory.

## Limits retained

As `J` grows, the guaranteed gain vanishes and `5v` tends to five, so this argument supplies no weak-coupling entry bridge. Analogous angular occupation on `S^1` prevents interpreting this finite strong-coupling improvement as the required non-Abelian versus Coulomb-phase discriminator. An actual fixed-physical coarse action, its source costs, and the all-mode physical spectral estimate remain unpaid.

Review and replay add **zero** ETD cycles. PS1–PS3 remain the only three research returns in this workstream.

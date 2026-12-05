# Cold audit of the label-loss inequality `I - Q*Q <= C_*(I - P)`

Independent Claude Fable 5.2 session, 2026-12-05. Audited text: PR #1 head `53b26a3`,
`math_tools/handoffs/2026-12-03/chat-dynamics-review/label-dynamics-2026-12-05/signed/PROOF.md`, sections 1–3
(eqs. (1)–(5) and the paragraph after (5)). This is the item "cold-audit the strongest reduction
`I-Q*Q<=C(I-P)`, especially true DLR conditional support, relative exterior mixture, physical gauge
projection and cyclic-to-Perron limit" of `convergence-audit-1205/CONVERGENCE-AUDIT.md` §6.

**Verdict.** No error found in sections 1–3. Under the stated hypotheses the inequality holds with
`C_* = (9/2) s_* = 3789/2`. It is, however, a purely local (ultraviolet) statement: it does not reduce the
mass-gap problem, it restates it at the level of labels (section C below).

**Not audited:** `signed/PROOF.md` §4 (signed response cross terms, eqs. (6)–(9)) and §5; the `root/` and
`orbit/` notes of the same round; `COL-63/64` of `observed-frame-label-semigroup-1205` (the P0 ticket of
`CODEX-FABLE-HANDOFF.md` is **not done**).

Evidence tags: `[H]` re-derived by hand in this session; `[T]` exact matrix computation in a toy model
(`label_audit/`, written by a subagent of this session, core code read and three scripts re-run by me);
`[I]` inferred, not checked in detail.

---

## A. Statement and hypotheses

Stationary raw temporal-gauge `SU(2)` Wilson path on a finite spatial torus with `N` spatial links, positive
transfer operator `P`, `d = <w,(I-P)w>`. Every link's `S^3` is cut into cells of chord diameter `<= eta`;
`I = [-R, R+1]`, `C_I` = all cell labels on the slab, `Q w = E[w(X_0) | C_I]`. Claim:

    E Var(w(X_j) | C_I) <= C_* d   (j = 0, 1),     i.e.   I - Q*Q <= C_* (I - P)  on centred slice functions,

with `C_* = (9/2) s_*`, `s_* = 2Kg + 1 = 421` (`g = 14`, `K = 15`), provided

    (H1)  alpha = 14 beta eta^2 / 4 <= 1/2,
    (H2)  R >= s_*,
    (H3)  xi = 4 beta eta N alpha^(R-1) / (1 - alpha) <= 1/4.

## B. Step table

| # | Step | Check | Result |
|---|------|-------|--------|
| S1 | Mixed difference of a plaquette half-trace (and of the temporal dot product) under `q_i -> q_i'`, `q_j -> q_j'` is at most `\|dq_i\|\|dq_j\|` | `[H]` the term is real-multilinear in the four quaternions and unit multiplication is an isometry | holds |
| S2 | TV influence `a_ij <= beta n_ij eta^2/4`; row/column sums `<= alpha` | `[H]` `d/ds P_s(A) = Cov_s(1_A, Delta)`, `\|Cov\| <= (osc Delta/2) * 2p(1-p) <= osc Delta/4`; link count `4*3 + 2 = 14`; `[T]` actual/claimed influence `<= 0.9996` | holds, nearly sharp |
| S3 | Cell-restricted heat-bath gap `>= 1 - alpha`, eq. (2) | `[H]` Dobrushin–Wu Poincaré inequality with the trivial metric (row and column sums bounded); `[T]` `gap - (1-alpha) >= 0.028` on all sampled slabs satisfying (H1) | holds |
| S4 | Detectability `r_0 = (1 + (1-alpha)/g^2)^-1`, finite propagation, Chebyshev `T_14(1 + 1/196) >= 2`, hence maximal correlation `<= 1/2` at lag `s_* = 421` in every fixed-label/fixed-exterior law | `[H]` `2/r_0 - 1 = 1 + 2(1-alpha)/g^2 >= 1 + 1/g^2`, `T_m(1+h) >= 1 + m^2 h`, graph distance of two slices = time lag; `[T]` actual correlations are below `3e-7` already at lag 8 (toy `s_* = 9` or `13`) | holds, very slack |
| S5 | `E Var(w(X_j) \| C_I, E) <= 4 s_* d` | `[H]` `E\|w(X_j) - w(X_{j+s})\|^2 >= (Var_a + Var_b)/2` conditionally; `= 2<w,(I-P^s)w> <= 2 s d` since `1 - x^s <= s(1-x)` on `[-1,1]`; needs `j + s_* <= R+1`, i.e. (H2) | holds |
| S6 | Exterior removal: central density ratio in `[e^-xi, e^xi]`; `\|E[w\|C,E] - E[w\|C]\|^2 <= (e^xi - 1)^2 Var(w\|C)`; total variance gives the factor `[1 - (e^xi-1)^2]^-1 <= 9/8` | `[H]` boundary oscillation `2 beta eta` per boundary link, `2N` boundary links, Dobrushin decay `alpha^(R-1)/(1-alpha)` to `J = [-1,2]`; `e^(1/4) < 4/3`; `[T]` log-ratio oscillation always below the packet's `xi` | holds |
| S7 | `C_* = 4 * 421 * 9/8 = 3789/2`; example `beta = 8`, period 4, `N = 192`, `eta = 1/16`: `alpha = 7/64`, `N eta^2 = 3/4` | `[H]` arithmetic | holds |

The four points named in the audit request:

* **True DLR conditional support.** Conditioning the stationary path on a product event (each link in its
  cell) and on the exterior gives the Wilson specification with Haar restricted to the cells; only the two
  nearest exterior slices enter because spatial plaquettes live in one slice. `[H]` correct.
* **Relative exterior mixture.** S6. The bound is relative (a density ratio), so it applies to arbitrary
  `L^2` sources; no total-variation-to-`L^2` conversion is hidden. `[H]` correct.
* **Physical gauge projection.** For gauge-invariant centred `w`, `<w,(I - Q*Q)w> = E Var(w(X)|C_I)` and the
  raw transfer operator coincides with the physical one, so the inequality on the physical space is the
  restriction of the raw one. The labels are not gauge invariant; this does not matter for the inequality
  (it does matter for anything built from `Q P^s Q*`, as the packet says). `[H]` correct.
* **Cyclic-to-Perron limit.** Sections 1–3 are formulated on the stationary Perron path (infinite time
  extent), so no limit is taken there. A measurement on a time-periodic lattice must pay the trace
  correction separately. `[H]` no gap in the proof; a caveat for numerics.

Remark on S5: positivity of `P` is not needed for the inequality itself (`1 - x^s <= s(1-x)` for `|x| <= 1`).
It is needed for the two-sided sandwich of section C: `[T]` with `P = diag(-0.9, 0.5)`, `Q = (0,1)`, `C = 1`
the lower bound fails.

## C. What the inequality does and does not give

Let `rho = ||P||` on centred functions and `r_s = ||Q P^(s/2)||^2` (label-observed correlation at lag `s`).

1. **Sandwich.** For `P >= 0`: `rho^s [1 - C_*(1 - rho)]_+ <= r_s <= rho^s`. `[H]`; `[T]` 40 000 random
   instances, no violation, sharp in dimension one.
2. **Trivial range.** For any contraction `Q` whatsoever, `I - Q*Q <= I <= C_*(I-P)` as soon as
   `1 - rho >= 1/C_* = 5.28e-4`. The inequality carries information only when the lattice gap is below
   `5.3e-4` in lattice units. `[H]`
3. **Restated, not reduced.** By the sandwich, a bound `r_s <= r_* < 1` at a fixed physical lag
   `s = t/a`, uniform in `a` and `N`, is *equivalent* to a mass gap (`m >= -log r_*/t` up to `1 + O(a)`).
   The remaining input is therefore exactly as hard as the original problem; what has been gained is that
   the observable may be taken to be a function of finitely many labels. `[H]`
4. **Ultraviolet nature.** The proof uses only multilinearity of the action in unit-norm variables, the
   interaction graph and positivity of `P`. It applies verbatim to any compact nearest-neighbour model of
   this form — in particular to compact `U(1)` in four dimensions, which has no uniform gap at weak
   coupling. So no refinement of sections 1–3 alone can produce a gap. `[I]`
5. **Mesh.** (H1) forces `eta <= (7 beta)^(-1/2)`: the number of cells per link grows like a power of `beta`
   and the label vector lives on `2(R+1)N >= 844 N` links. At fixed mesh the true best constant grows
   linearly in `beta eta^2` until it reaches the trivial cap `1/(1-rho)`. `[T]` tables below.

## D. Toy numerics `[T]`

Model: `Z_n` rotors on `N <= 5` "links" per slice with a Wilson-form transfer kernel
`K(x,y) = exp[beta/2 (S(x)+S(y)) + beta sum_e x_e.y_e]`, labels = arcs of `m` points; everything is an explicit
matrix, the best constant is a generalised eigenvalue (`label_audit/toy.py`). This is not `SU(2)` and not
many-body; it tests the logic of the chain, not Wilson.

| Regime | Result |
|--------|--------|
| hypotheses satisfied (`alpha <= 1/2` with the toy degree), `N = 1..5`, `beta` up to 2000 | best constant `1.00–1.33` (proved for Wilson: `1894.5`); independent of `N` on product slabs |
| nontrivial instance `beta = 2000`, `rho = 0.99975`, `C_*(1-rho) = 0.47` | best constant `1.002` at `R = 2`; sandwich verified at `s = 1, 100, 2000` |
| adversarial single-link potentials (hill climbing) | best constant `<= 1.33` |
| coarse labels, `beta eta^2 = 6.6, 28, 60, 92` (`N = 1`, `beta = 32`, Monte Carlo slabs up to `R = 421`) | `1.29, 2.9, 5.5, 8.9` — about `0.1–0.2 beta eta^2` |
| very coarse labels (two or one cell per link) | equals the trivial cap `1/(1-rho)` |

Files: `sandwich_test.py`, `proof_steps.py`, `coarse_N2.py`, `product_N.py`, `adversarial_potential.py`,
`nontrivial_packet_constant.py`, `mc_long_slab.py`, `run_toy.py` with their `.out`/`.json` outputs. Run from
`label_audit/` with `python3 -B <script>`; `sandwich_test.py`, `coarse_N2.py` and
`nontrivial_packet_constant.py` were re-run from that directory and reproduce their stored outputs
exactly; `product_N.py` takes about four minutes.

## E. Reading for the critical path

The label reduction is sound and its constant is very far from tight (three orders of magnitude in the
toy). Tightening it is not worth effort: by C.2–C.4 the constant is irrelevant to the open question, which
is the decay of label-observed correlations at a fixed physical lag. That question is infrared and needs a
collective input of the kind discussed in `MATH.md` (FWA-5, FWA-7) or a block statement at physical scale.

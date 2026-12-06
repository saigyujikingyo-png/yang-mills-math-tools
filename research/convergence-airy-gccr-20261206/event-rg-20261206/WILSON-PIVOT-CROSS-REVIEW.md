# Independent cross-review: Wilson double winding and pivot/local-bad composition

2026-12-06. Read-only review of the following completed drafts:

- `/workspace/scratch/1b8bce5f82c8/event-rg-winding-work/WILSON-DOUBLE-WINDING.md`
- `/workspace/scratch/1b8bce5f82c8/yang-mills-math-tools/research/convergence-airy-gccr-20261206/event-rg-20261206/PIVOT-LOCAL-BAD-COROLLARY.md`

No repository changes and no additional computations or test reruns were performed for this cross-review. The SU(2) sharpness example in the winding draft was assigned to another reviewer and is not independently certified here. This review checks the finite-order cancellation, the KP quantitative bound, their stated scope, and the second draft's composition with the local-bad theorem.

## Decision

Both proof chains pass within their stated assumptions. No blocking sign, normalization, multiplicity, or measure-scope error was found.

The only suggested clarification is to exclude zero projected parity rows from the pivot detector's marker bookkeeping without deleting their contribution to the original action or changing the actual common law. In particular, an empty projected filling should not become an empty-footprint marker. The existing requirement to satisfy all local-bad hypotheses already excludes that misuse.

## 1. Wilson formal cancellation below `A+2N_0`

Let `A=N_2N_3` and let `n` count face **occurrences**, including repetitions. The coefficient expansion of `log Z` in the original plaquette couplings is the Haar joint-cumulant expansion. Its occurrence counting is correctly kept separate from the distinct-face polymer support used later.

### 1.1 Link-center parity applies to cumulants themselves

For a fixed underlying link, the Haar-preserving map `U_e→−U_e` multiplies each occurrence variable by its own sign. Multilinearity of the joint cumulant multiplies the cumulant by the product of those signs. If the total occurrence parity at this link is odd, the cumulant is therefore zero.

This is stronger than the statement that a full joint moment vanishes. A vanishing full moment alone would not generally imply a vanishing cumulant. The draft uses the correct cumulant selection rule and so handles repeated faces and nontrivial moment partitions.

Even link parity makes the binary occurrence chain closed. The magnetic-sector difference retains only tuples with odd pairing against the spatial twist. Projection to the 23 torus then forces at least `A` occurrences of 23 faces. Repeated occurrences may cancel in the binary chain but cannot reduce the number of occurrences needed to realize its nonzero projected cycle.

### 1.2 The time-good matching accounts for cover collisions

The support must be the full cellular support, including all its links and vertices. For a link-connected tuple, that support is connected. Trivial time-double-cover monodromy on all support loops makes its preimage two disjoint copies of the same cell complex.

Each such base tuple has exactly two connected consistent lifts. Repeated occurrences of the same base face must lie in the same copy in a connected lift. Both lifts preserve the underlying shared Haar variables, orientations, all occurrence multiplicities, and the spatial twist sign. The corresponding cumulants therefore agree.

Conversely, any link-connected cover tuple with a time-good projected support lies in a single copy of that projected support. In that copy projection is injective on cells. Thus no distinct cover faces can collide under projection in this matched class. The unmatched class correctly includes projected supports with odd time monodromy, including periodization collisions; they have not been discarded by assuming all cover tuples are naive lifts.

The ordered-tuple `1/n!` normalization is the same before and after the matching. Exactly two lifts cancel the factor two multiplying the base logarithm.

### 1.3 The `2N_0` temporal cost is valid, including period two

An odd time-winding loop of the projected support uses a temporal edge in every base time slab. Every such support edge belongs to a temporal face occurrence.

In each slab, identify a vertex with an underlying positive-direction temporal link at a spatial position. A `0i` face occurrence is an edge joining the two temporal links at `x` and `x+i`. Even Haar link parity gives even multigraph degree at every vertex. Repeated faces and distinct faces with the same endpoints are retained as separate edge occurrences.

For every spatial period at least two, these graph edges are not self-loops. A nonempty even-degree multigraph therefore has at least two edge occurrences. Summing the `N_0` nonempty slabs gives at least `2N_0` temporal occurrences.

Period-two positive-direction links are distinct lattice variables even when they connect the same pair of sites in opposite geometric directions. The draft explicitly retains them; no illegal identification with the inverse of the other link is used. This convention also preserves the face-incidence degree bounds below.

For a cover tuple the two lifted link parities are both even, so their projected sum is even. Applying the slab argument to the projected occurrence multiset is legitimate. The cost is `2N_0`, not an unsupported `4N_0`: projected odd monodromy need not mean a full winding around the doubled time circle.

Since 23 faces and temporal faces are disjoint types, every unmatched nonzero contribution has

\[
n\ge A+2N_0.
\]

Consequently the proposed vanishing of all lower-degree multivariate coefficients passes. The requirement `N_i≥2` is essential and is not dispensable under cell aliasing.

## 2. KP convergence and the factor `8N_0N_1Q_r`

The draft correctly uses a separate polymer representation only for analyticity and a uniform bound. It does not infer that every finite-beta polymer has `A+2N_0` distinct faces.

Set `s_r=e^r−1`, `v_r=e s_r`, and

\[
Q_r=\frac{v_r}{1-80v_r}.
\]

### 2.1 Exact Wilson reduction and rooted count

Expansion of `∏_p(1+f_{p,m})`, with `f_{p,m}=e^{β(-1)^{mt(p)}w_p}−1`, assigns each face subset to its components under shared-link adjacency. Different components use disjoint Haar variables, so their integrals factor exactly. This gives the claimed hard-core gas of connected distinct-face sets.

For `|β|≤r`, the activity is bounded by `s_r^{|γ|}`. In four dimensions a face has at most twenty distinct face neighbors sharing a link. Repeated geometric adjacency when a period is two can only lower the number of distinct neighbors. A canonical rooted spanning-tree enumeration gives at most `4^{n−1}20^{n−1}=80^{n−1}` connected sets of size `n` containing a fixed root face. Hence the fixed-face activity sum weighted by `e^{|γ|}` is at most `Q_r`.

The closed face-neighborhood of a polymer `γ_0` has at most `21|γ_0|` faces. Every incompatible polymer contains a face in this neighborhood. Therefore

\[
\sum_{\gamma\not\sim\gamma_0}|z_\gamma|e^{|\gamma|}
\le21Q_r|\gamma_0|.
\]

The condition `21Q_r≤1` is exactly `v_r≤1/101`, giving the stated open disk

\[
r_0=\log(1+1/(101e)).
\]

The KP criterion and its pinned bound were independently checked in Fernández–Procacci, *Cluster expansion for abstract polymer models. New bounds from an old approach*, [math-ph/0605041v2](https://arxiv.org/pdf/math-ph/0605041), §2, especially Eqs. (2.7), (2.11)–(2.15). Their criterion includes self-incompatibility. With `a(γ)=|γ|`, it gives `|z_γ|Π_γ≤|z_γ|e^{|γ|}`. The Wilson-specific `20`, `80`, `21`, and `101` constants above are the draft's elementary counting application, not a claim that the source proves this Wilson result.

### 2.2 Why the fixed-face pinned bound has no extra volume factor

Summing `|z_γ|Π_γ` over polymers containing a fixed face `p` counts every absolute log-cluster whose union contains `p` at least once. Multiple polymers or repeated polymer occurrences containing `p` overcount that cluster, which is harmless for an upper bound. Thus the absolute cluster sum pinned to `p` is at most `Q_r`; no missing factorial or `|γ|` multiplier is required.

A cluster missing the magnetic stack has exactly the same activities in both spatial magnetic sectors. It cancels in `F_N`. There are `R=N_0N_1` root faces on the base stack, so

\[
|F_N|\le2RQ_r.
\]

The doubled box has `2R` stack faces, giving `|F_{2N}|≤4RQ_r`. Therefore

\[
|2F_N-F_{2N}|\le8RQ_r
\quad (|\beta|\le r<r_0).
\]

This accounts for the factor eight exactly.

### 2.3 Passing from the formal order to the actual analytic bound

The KP disk supplies a nonvanishing partition function and the logarithm branch fixed by `log Z(0)=0`. The formal cumulant coefficients are those of this analytic branch. The quotient `V_N(β)/β^{A+2N_0}` has a removable singularity at zero.

Maximum modulus on the radius-`r` circle gives

\[
|V_N(\beta)|\le
8N_0N_1Q_r\left(\frac{|\beta|}{r}\right)^{A+2N_0}.
\]

No geometric-series denominator is needed, and no identification of Taylor multiplicity with polymer support cardinality is made.

The rational calibration also passes: at `r=1/1000`, `e<3` and `e^r−1≤r/(1−r)` give `v_r<1/333`, then `Q_r<1/253`. The two displayed box specializations follow from this bound with the correct `A`, `N_0`, and stack root count.

## 3. Marked-polymer and temporal-projection scope

The draft's conditional connected-expansion extension explicitly assumes equality of the actual matched weights, not merely equal geometric supports. This is necessary when constraints, local integrations, normalization factors or retained variables read more of the field than a polymer's nominal support.

The separate projected-support test on cover clusters is correct. In the tail formula, a single magnetic Fourier charge may be assigned only when the activity has actually been resolved into that character; the draft properly uses the odd Fourier part otherwise.

The bound with two cost parameters requires an actual occurrence ledger with the stated closure and support properties. Its `M_time≥2N_0` cost cannot be inferred just from the number of coarse polymers. The draft explicitly retains this requirement.

Finally, the unconditional Wilson theorem here has ordinary periodic time and one spatial twist. It does not cover the logarithm of the temporal-twist average. In general,

\[
\log\sum_k Z_k\ne\sum_k\log Z_k.
\]

A neutral-projection cover identity requires its own sector-valued bookkeeping. Pulling back a nontrivial temporal twist under a double cover also changes the topological sector bookkeeping, so “apply the same theorem to each k and sum” is not an available shortcut. The draft's first paragraph and final scope section adequately prevent this extrapolation.

## 4. Second review node: strong pivots followed by the local-bad theorem

This composition passes as a deterministic witness projection plus an upper bound under the unchanged original probability law.

Let the strong-row/pivot-column block `D_{S,I}` be invertible. For each residual row define `c_i` so that `D_{i,I}=c_iD_{S,I}`, and use the full projected fillings

\[
\widetilde F_i=F_i+\sum_{s\in S}c_{i,s}F_s.
\]

For an original active witness `y`, its pivot-column equation implies

\[
y_S=\sum_{i\notin S}y_i c_i.
\]

Substitution yields

\[
\sum_{i\notin S}y_i\widetilde D_i=0,
\qquad
\sum_{i\notin S}y_i\widetilde t_i=1.
\]

A strong-only witness is impossible because the pivot block is invertible. These equations remain valid if some strong rows are inactive: their original witness coefficients are then zero, which only restricts the possible residual coefficients further. Thus original detection implies projected residual detection; equality is not claimed or needed.

The residual activations are the original ones. Given the original `(q,x,m)`, they remain independent Bernoulli draws with probabilities determined by the original row matches. Grouping those draws still gives the upper envelope

\[
1-\exp[-2\sum_{i\in I_g}|a_i(q)|].
\]

The local-bad proof only needs this conditional envelope, the joint bad-event bound in the original actual q law, and the projected full filling geometry. It does not need a newly constructed projected Gibbs action or new projected match probabilities. The proposed argument correctly avoids asserting either.

Accordingly the local-bad theorem gives the advertised bound on the original `|b|` once its incidence budget holds for the projected footprints. Strong amplitudes need not be small in that budget. They have not disappeared from the actual common q marginal, so their effects on the required joint bad-event prices remain fully present.

### Scope checks

- A projected row with zero ordinary boundary but nonzero magnetic bit is retained, as required. Its entire possibly macroscopic filling pays the geometric cost.
- Fixed pivots give deterministic projected fillings. For q-dependent pivots, fixed valid footprint envelopes or typed markers with actual joint prices are required. The draft explicitly imposes this safeguard. Group indexing and activation envelopes must satisfy the same local-bad hypotheses under that choice.
- Erased links after exact star integration are unavailable as independent pivot bits. The draft correctly restricts pivots to retained ordinary links and retains the temporal/magnetic variables.
- The quoted rank `rank δ_1=3V−3` for the original four-torus is consistent with `dim C^1=4V`, `rank δ_0=V−1`, and `dim H^1=4`. It prevents elimination of all `6V` bare plaquette rows using independent ordinary center columns.
- If `(\widetilde D_i,\widetilde t_i)=(0,0)`, the row is irrelevant to projected detection and may be omitted from the witness/marker ledger. This is not permission to erase its original action factor or reweight the original law. For `\widetilde F_i=0`, removing the empty marker is the natural way to satisfy the local-bad theorem's nonempty-footprint hypothesis.

The composition is therefore valid but conditional. It does not produce a useful local pivot family, small residual coefficients, a joint large-field estimate, neutral purity, or the physical mass gap.

## 5. Review provenance

The cited KP source was independently opened and read through its pinned-series definitions and criterion. The rest of this review is direct checking of the displayed mathematical arguments and their stated hypotheses. No sharpness-witness audit, new code experiment, new Wilson simulation, or formal verification is being claimed.

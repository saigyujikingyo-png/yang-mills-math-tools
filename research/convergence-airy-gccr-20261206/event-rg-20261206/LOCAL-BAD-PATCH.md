# Local bad patches: a volume-stable conditional CB-3A gate

2026-12-06. This is a finite-lattice theorem conditional on the actual coarse action and on a joint large-field probability bound. It does not construct that action or prove the probability bound for the four-dimensional Wilson trajectory. It replaces a single global good-field event by local bad patches. All probabilities below belong to the same exact common twist ensemble.

## 1. Result and the new input it requires

The earlier RG-WALSH estimate uses a global event on which all local center oscillations are controlled. In a growing box, the probability that at least one local potential violates its small-field bound can tend to one. This is not itself an obstruction to a local Peierls argument.

The replacement is to count two kinds of covering objects:

- a good activation with a deterministic probability bound and a specified filling footprint;
- a whole bad patch with a joint-inclusion probability bound and its entire face footprint.

Let `N_μ≥2` be the four coarse periods and set

\[
A=N_2N_3,\qquad R=N_0N_1.
\]

For good markers `g`, let `P_g` be their deterministic nonempty face footprints, `s_g=|P_g|`, and `\bar p_g` their probability envelopes. For bad markers `b`, let `P_b` be deterministic nonempty patches, `s_b=|P_b|`, and assume

\[
\mu_q\{C_b(q)=1\text{ for every }b\in S\}
\le\prod_{b\in S}r_b
\quad\text{for every finite set }S. \tag{LB1}
\]

Here `μ_q` is the **actual common q marginal**, after summing the compared magnetic bit and all retained temporal/center bits. The bad field need not be independent. Its marginal probabilities alone are not enough.

For a patch `P`, let `E(P)` be the set of lattice edges belonging to at least one face of `P`. This is its geometric edge footprint, not only the algebraic boundary of the face chain. Fix `κ,α>0`. Define

\[
H=\sup_e\left[
\sum_{g:e\in E(P_g)}\bar p_g e^{(\kappa+\alpha)s_g}
+\sum_{b:e\in E(P_b)}r_b e^{(\kappa+\alpha)s_b}
\right]. \tag{LB2}
\]

Under the exact filling and bad-cover hypotheses specified below,

\[
\boxed{\quad H\le\alpha/4
\quad\Longrightarrow\quad
|b|\le\Pr(\mathrm{Det})\le
\min\{1,\;R H e^{-\kappa A}\}.\quad} \tag{LB3}
\]

The more precise bound uses the actual sum over markers meeting the fixed magnetic stack, instead of `RH`. A general weighted-tree supersolution is also given below and can improve (LB2).

No term `Pr(any bad patch)` occurs in (LB3). Bad patches may occur with positive density and with probability tending to one somewhere in the box. Their connected, topologically relevant covers are what the estimate suppresses.

## 2. Exact common law and the coverage hypotheses

### 2.1 Original active constraints

Let `D=(δ_1,t_{01},t_{02},t_{03})`, let `t=t_{23}`, and write `x=(σ,k)`. Assume a finite family of center-sensitive interactions indexed by `i`, each with a specified nonempty binary filling `F_i` made of coarse faces. Its actual binary row is

\[
d_i=\langle F_i,D\rangle,\qquad t_i=\langle F_i,t\rangle.
\]

The exact coarse weight has the form

\[
e^{-S_0(q)}\prod_i
\exp\!\left(a_i(q)(-1)^{d_i x+t_i m}\right), \tag{LB4}
\]

with all sector normalizations retained. The common background `S_0` is independent of **all** binary variables being summed or compared, including temporal `k` and magnetic `m`. The common joint law `μ(dq,x,m)` averages the original uniform binary priors against (LB4). In particular, its q marginal is not generally the background law proportional only to `e^{-S_0(q)}dq`.

Use the positive active expansion of each factor. With

\[
p_i(q)=1-e^{-2|a_i(q)|},\qquad
(-1)^{z_i(q)}=\operatorname{sgn}a_i(q),
\]

the active indicators `A_i` are, conditional on the actual `(q,x,m)`, independent and have probabilities

\[
p_i(q)\,\mathbf1_{\{d_i x+t_i m=z_i(q)\}}. \tag{LB5}
\]

For the active row set `\mathcal A`, define

\[
\mathrm{Det}=\{t_{\mathcal A}\notin\operatorname{im}D_{\mathcal A}\}.
\]

The exact center integration gives

\[
b=\frac{Z_0-Z_1}{Z_0+Z_1}
=\mathbb E[\chi\mathbf1_{\mathrm{Det}}],
\qquad |b|\le\Pr(\mathrm{Det}). \tag{LB6}
\]

All auxiliary constructions below preserve this active law. They merely enlarge its geometric support for an upper bound.

### 2.2 Good groups, including groups of Walsh characters

Partition the interaction indices into deterministic disjoint groups `I_g`. Different groups may occupy overlapping physical regions; only the interaction-index assignment must be disjoint. Choose a fixed footprint

\[
\bigcup_{i\in I_g}\operatorname{supp}F_i\subset P_g.
\]

Let `A_g^*=1` mean at least one member of the group is active. Given `(q,x,m)`, these group indicators are independent. Their probabilities `π_g(q,x,m)` satisfy the useful envelope

\[
\pi_g(q,x,m)
\le\rho_g(q):=1-\exp\!\left(-2\sum_{i\in I_g}|a_i(q)|\right). \tag{LB7}
\]

A group may consist of a single interaction, in which case `ρ_g=p_i` and its footprint can be the precise filling. Grouping all Walsh characters from one local potential preserves the oscillation estimate of §6.

### 2.3 Whole-footprint bad cover

Choose deterministic envelopes `\bar p_g∈[0,1]` and the bad events `C_b(q)` in (LB1). Require, `μ_q`-almost surely,

\[
\rho_g(q)>\bar p_g
\quad\Longrightarrow\quad
P_g\subset\bigcup_{b:C_b(q)=1}P_b. \tag{LB8}
\]

One bad patch can cover many groups, and several patches can collectively cover one group. Overlaps are permitted. A common sufficient special case assigns each potentially bad group to a bad block whose patch contains the entire group footprint.

It is **not** enough that a large interaction intersects a bad block. Every face of the filling used in the topological argument must be covered. A long loop or a pure-twist term cannot be charged to a tiny patch at one of its intersections. If a local bad region can spoil an interaction whose filling extends outside that region, enlarge the bad footprint or explicitly include additional covering patches.

The patches and group footprints here are deterministic. If their shapes are chosen adaptively, index all allowed shapes as distinct marker types and prove the required joint bounds for those typed events, or provide a separate proof. A random shape cannot be silently treated as a fixed local patch when computing (LB2).

## 3. Coupling lemma: mixed joint bounds without bad-field independence

### Lemma 3.1

On an extension of the original probability space, there exist independent Bernoulli variables `G_g` with parameters `\bar p_g`, independent of the entire base `(q,x,m)`, such that

\[
\bigcup_{i:A_i=1}\operatorname{supp}F_i
\subset
\left(\bigcup_{g:G_g=1}P_g\right)
\cup\left(\bigcup_{b:C_b(q)=1}P_b\right). \tag{LB9}
\]

For any sets `J` of good-marker types and `S` of bad-marker types,

\[
\Pr(G_g=1\ (g\in J),\ C_b=1\ (b\in S))
\le\prod_{g\in J}\bar p_g\prod_{b\in S}r_b. \tag{LB10}
\]

**Proof.** Sample the actual base law `μ(dq,x,m)`. Conditional on that base, sample independent uniforms `V_g`. Realize the group indicators as

\[
A_g^*=\mathbf1_{\{V_g\le\pi_g(q,x,m)\}},
\qquad G_g=\mathbf1_{\{V_g\le\bar p_g\}}.
\]

For each group, sample its member activation pattern from the original conditional product Bernoulli law conditioned on its group indicator. This reconstructs exactly the original conditional law (LB5); impossible group outcomes need no conditional definition. The independent group uniforms remain independent of the base law.

If `ρ_g≤\bar p_g`, then `A_g^*≤G_g`. Otherwise (LB8) covers the whole group footprint by bad patches. This proves (LB9). Since every `C_b` is measurable with respect to the base q field, the good Bernoulli variables are independent of the bad field. Thus the left side of (LB10) equals `∏_{g∈J}\bar p_g` times the bad joint probability, and (LB1) finishes the proof. ∎

For single-interaction groups the construction is even more direct: use independent uniforms for (LB5), and define `G_i` using the same uniform with the fixed threshold `\bar p_i`.

This is geometric support domination, not a claim that the actual active field itself is an independent percolation process. The bad markers can have arbitrary dependence consistent with (LB1). If bad events depend on the newly introduced activation uniforms, the factorization in (LB10) need not hold; one must then assume or prove the mixed joint bound directly.

## 4. Topological marker-cover lemma

Let the marker index set be the disjoint union of good and bad types. For a marker `a`, write

\[
(v_a,P_a,s_a)=
\begin{cases}
(\bar p_g,P_g,|P_g|),&a=g,\\
(r_b,P_b,|P_b|),&a=b.
\end{cases}
\]

Markers are adjacent when their face footprints have a common lattice edge. Identical or overlapping footprints are allowed, and different marker types remain different vertices. Let `\mathcal T` be the fixed magnetic 23 stack: one 23 face at fixed `(x_2,x_3)` for each `(x_0,x_1)`. It contains `R=N_0N_1` faces. Let

\[
\mathcal R=\{a:P_a\cap\mathcal T\ne\varnothing\}
\]

be the possible root types.

### Lemma 4.1

If detection occurs, the present markers contain a connected finite set `C` such that

\[
C\cap\mathcal R\ne\varnothing,
\qquad \sum_{a\in C}s_a\ge A. \tag{LB11}
\]

**Proof.** Detection gives a subset `Y` of active interactions with

\[
\sum_{i\in Y}d_i=0,
\qquad\sum_{i\in Y}t_i=1.
\]

The binary face chain `F=\sum_{i∈Y}F_i` is closed and has odd magnetic pairing. Decompose its support into components connected through shared edges. Each component is itself closed: different components have disjoint sets of incident edges, so boundary cancellation cannot occur between them. At least one component `γ` has odd magnetic pairing.

Project this component by the cellular map onto the 23 torus. The projection is a closed binary 2-chain with nonzero pairing against the base magnetic face. A nonzero closed binary 2-chain in the connected 2-torus cellulation is its full fundamental cycle. Thus at least one face of `γ` lies over each base plaquette, and

\[
|\gamma|\ge N_2N_3=A.
\]

It also meets `\mathcal T`. The temporal neutrality of the original chain need not hold componentwise; it is not needed for this area bound.

By (LB9), every face of `γ` is covered by a present marker. Fix a total order of marker types and assign each face to the first present marker containing it. Let `C` be the set of owners, with repetitions removed. Along any edge-adjacent path in `γ`, the two owner markers either agree or share that edge. Therefore `C` is connected in the marker graph. The owner of a stack face is a root. Finally,

\[
\sum_{a\in C}|P_a|\ge\left|\bigcup_{a\in C}P_a\right|
\ge|\gamma|\ge A.
\]

This proves (LB11). ∎

No patch-connectivity assumption is required for this lemma. A disconnected footprint is still charged by all of its faces; it can create additional marker-graph connections, which the tree bound must pay. The patch must not be replaced by its algebraic boundary: a large closed filling has empty boundary but nonempty area and edge footprint.

### Why overlaps do not create a hidden factor

Each bad patch is selected at most once as a marker. Its probability cost is `r_b`, even if it covers many faces or interactions. It is never charged as `r_b` once per face. The canonical owner choice avoids summing over all possible assignments. Conversely, overlapping patches can overcount area in `∑s_a`; this only weakens the upper bound and does not invalidate the implication `∑s_a≥A`.

## 5. Weighted-tree estimate and proof of the local incidence criterion

Set

\[
w_a=v_a e^{\kappa s_a}.
\]

By Lemma 4.1, the union bound, and (LB10),

\[
\Pr(\mathrm{Det})
\le e^{-\kappa A}
\sum_{a\in\mathcal R}
\sum_{\substack{C\ni a\\ C\text{ connected}}}
\prod_{c\in C}w_c. \tag{LB12}
\]

### Theorem 5.1: general supersolution

If a finite nonnegative family `X_a` satisfies

\[
X_a\ge w_a\prod_{c\sim a}(1+X_c), \tag{LB13}
\]

then

\[
\boxed{\quad |b|\le\Pr(\mathrm{Det})
\le e^{-\kappa A}\sum_{a\in\mathcal R}X_a.\quad} \tag{LB14}
\]

**Proof of the cluster bound.** Give every connected set containing a root its canonical rooted spanning tree. Each node chooses distinct child labels from its neighbors. Allowing the same graph label to recur in different tree nodes enlarges the nonnegative tree sum. If `W_a^{(0)}=w_a` and

\[
W_a^{(n+1)}=w_a\prod_{c\sim a}(1+W_c^{(n)}),
\]

then `W_a^{(n)}` counts these rooted trees of bounded height. Induction using (LB13) gives `W_a^{(n)}≤X_a`. Every finite connected set appears through its canonical spanning tree with exactly the product of its distinct vertex weights. Monotone passage to all finite heights proves that its connected-set sum is at most `X_a`. Insert this in (LB12). ∎

### Corollary 5.2: explicit edge-incidence test

Choose

\[
X_a=v_a e^{(\kappa+\alpha)s_a}.
\]

Every face has four edges, so `|E(P_a)|≤4s_a`. The quantity `H` in (LB2) obeys

\[
\sum_{c\sim a}X_c
\le\sum_{e\in E(P_a)}\sum_{c:e\in E(P_c)}X_c
\le4s_aH\le\alpha s_a.
\]

Consequently

\[
w_a\prod_{c\sim a}(1+X_c)
\le w_a\exp\!\left(\sum_{c\sim a}X_c\right)
\le v_a e^{(\kappa+\alpha)s_a}=X_a.
\]

To bound the root sum, choose one incident edge `e(f)` of each stack face `f`. Then

\[
\sum_{a\in\mathcal R}X_a
\le\sum_{f\in\mathcal T}\sum_{a:f\in P_a}X_a
\le\sum_{f\in\mathcal T}\sum_{a:e(f)\in E(P_a)}X_a
\le RH.
\]

This proves (LB3). The only volume dependence is in the root factor and the required winding area. The criterion is sufficient, not a sharp critical threshold.

For pure single-face good markers with common envelope `\bar p`, and bad patches of at most `S` faces with at most `B_e` patches incident to an edge, the convenient sufficient test is

\[
6\bar p\,e^{\kappa+\alpha}
+B_e r\,e^{(\kappa+\alpha)S}\le\alpha/4. \tag{LB15}
\]

The factor six counts plaquettes incident to a four-dimensional edge. Keeping the actual nonuniform sums in (LB2), or solving (LB13), is often substantially stronger.

## 6. Local-bad RG-WALSH corollary

Let the exact coarse action be written as local potentials `R_P(q,v)` satisfying the local twist-covariance hypothesis

\[
v=L_P(x,m),\qquad L=(D,t).
\]

On `V_P=im L_P`, let `r_P=dim V_P` and Fourier-expand

\[
R_P(q,v)=a_{P,0}(q)+\sum_{\gamma\ne0}a_{P,\gamma}(q)(-1)^{\gamma(v)}.
\]

Fix a deterministic representing filling for each character, contained in `P`. Remove the trivial character into the common bit-independent background. Define the oscillation

\[
\Omega_P(q)=\max_{v\in V_P}R_P(q,v)-\min_{v\in V_P}R_P(q,v).
\]

Parseval, the range bound for variance, and Cauchy–Schwarz give

\[
\sum_{\gamma\ne0}|a_{P,\gamma}(q)|
\le\frac{\sqrt{2^{r_P}-1}}2\,\Omega_P(q). \tag{LB16}
\]

Group all Walsh interactions arising from this one potential. Given `(q,x,m)`, the exact probability that at least one group member is active is

\[
1-\exp\!\left[-2\sum_{\gamma:\,\gamma(L_P(x,m))=z_{P,\gamma}(q)}
|a_{P,\gamma}(q)|\right].
\]

It is bounded by

\[
\rho_P(q)\le
1-\exp\!\left[-\sqrt{2^{r_P}-1}\,\Omega_P(q)\right]. \tag{LB17}
\]

Choose thresholds `ω_P≥0` and define

\[
\bar p_P=1-\exp[-\sqrt{2^{r_P}-1}\,\omega_P]. \tag{LB18}
\]

If each event `Ω_P>ω_P` implies that the whole `P` is covered by the bad patches, and (LB1) holds for those patches in the actual q marginal, then (LB2) applies with good weights (LB18).

In the simple choice of one bad marker per potential,

\[
C_P=\{\Omega_P>\omega_P\},\quad P_b=P,
\]

a sufficient criterion is

\[
\boxed{\quad
\sup_e\sum_{P:e\in E(P)}
\left[1-e^{-\sqrt{2^{r_P}-1}\omega_P}+r_P^{\rm bad}\right]
e^{(\kappa+\alpha)|P|}\le\alpha/4.\quad} \tag{LB19}
\]

Here `r_P^{bad}` denotes the joint-probability envelope and is distinct from the binary rank `r_P`. One may rename the bad weights to avoid this typographic collision in implementation.

This preserves the `√(2^{r_P}−1)` oscillation factor and does not interchange `sum sup_q` with `sup_q sum`. The fixed good probability is obtained by grouping the exact character activations and applying a deterministic oscillation threshold. If the whole filling of a global twist-only term is large, its corresponding footprint and weight remain in the ledger. It cannot be absorbed into a background merely because it has zero edge boundary.

An alternative is the more detailed single-character form with sharper individual fillings. It may improve the area charges if the individual coefficient envelopes are actually known. The grouped form is useful when only the local potential's oscillation is available.

### What a usable bad-field estimate can look like

The required joint bound is stronger than small one-block marginals, but weaker than independence. For example, uniform upper bounds on each bad event conditional on arbitrary preceding bad events imply (LB1) by repeated conditioning.

Another sufficient conversion is a union-size estimate. Suppose deterministic reference regions `Q_b` have overlap multiplicity at most `M`, and the actual law satisfies

\[
\Pr(S\subset C)\le\exp\left[-h\left|\bigcup_{b\in S}Q_b\right|\right].
\]

Then `|∪_{b∈S}Q_b|≥M^{-1}∑_{b∈S}|Q_b|`, so (LB1) holds with

\[
r_b=\exp[-h|Q_b|/M].
\]

The covered face area `|P_b|` must still be paid in (LB2). The probability estimate must be for the actual interacting common law, not an unweighted Gaussian proposal or the bare `SO(3)` background.

## 7. Volume example: almost surely some bad patch, yet a small detector

Consider an illustrative marker family on an `N^4` torus. Every plaquette has one good marker of weight `1/1000` and an independent bad singleton marker of probability `1/1000`. This is an example satisfying the probability assumptions, not an output of the Wilson RG.

Take `κ=α=log 2`. Then the exact exponential weight for a singleton is four, and

\[
H=6(1/1000+1/1000)4=6/125<1/8\le(\log2)/4.
\]

The actual root sum is `N²(2/1000)4`, hence

\[
\Pr(\mathrm{Det})\le \frac{N^2}{125}\,2^{-N^2}. \tag{LB20}
\]

Meanwhile

\[
\Pr(\text{at least one bad plaquette})
=1-(999/1000)^{6N^4}\longrightarrow1.
\]

The script checks `2·999^1000<1000^1000`, giving the rational lower bound `1−2^{-floor(6N^4/1000)}` for that bad-event probability.

| `N` | Certified lower bound for at least one bad patch | Detector upper bound |
|---:|---:|---:|
| 4 | `1/2` | `1/512000≈1.953125×10^-6` |
| 8 | `1−2^-24` | `≈2.77555756×10^-20` |
| 12 | `1−2^-124` | `≈5.16574666×10^-44` |

This is the precise sense in which the local theorem avoids the growing-volume failure of the global-good-event estimate. If the same budgets hold at a fixed physical coarse spacing `ℓ`, the area exponent is `κ/ℓ²`; proving those actual uniform budgets remains the physical input.

## 8. Necessary-condition counterexamples

### 8.1 Small bad marginals are not the joint bound

On a 23 plane of four plaquettes in an actual `2^4` cell complex, let one common binary q variable turn all four couplings on or off. Give that q variable bad probability `r=1/100` under the actual common law. In the bad state, set each plaquette coupling to `log 3`; in the good state set it to zero. A positive q-dependent common scalar can enforce the stated q marginal exactly.

The magnetic bit completes the four plaquette rows to full rank. At fixed bad q, the four fluxes are independent under the common law, and the marginal activation probability of each is `tanh(log 3)=4/5`. Therefore

\[
\Pr(\mathrm{Det})=\frac1{100}\left(\frac45\right)^4
=\frac{64}{15625}.
\]

Every one-face bad marker has marginal `1/100`, but the probability that all four are bad is `1/100`, not `10^-8`. Inserting the four marginals as product weights violates (LB1). This is an exact positive finite center-action example, not an assumed independence approximation.

### 8.2 An intersecting patch cannot pay a whole extended filling

Take one interaction whose filling is the full closed four-face 23 plane. Its binary row has `d_i=0,t_i=1`: it is a pure magnetic-twist term. Let the same rare q event of probability `1/100` switch its coupling from zero to `log 3`. Its actual detection probability is `1/125`.

If one incorrectly replaces its full filling by one intersecting plaquette, the fictitious one-marker tree bound with `κ=log 2` gives `r·2/2^4=1/800`, smaller than the true result. The failure is entirely in (LB8), not in the tree estimate. A global twist term must keep its actual topological filling.

### 8.3 A patch is one correlated event, not independent face failures

A single bad patch that contains a four-face plane appears with probability `r`. Its four faces are then covered together with probability `r`. Charging `r` four times changes this to the unsupported value `r^4`. The marker theorem charges one weight `r`, with a four-face area cost.

### 8.4 The wrong q measure can greatly understate bad probabilities

Let the bare background assign q's bad state probability `1/100`. Suppose that state turns on eight independent binary couplings `log 3`. Its center-averaged partition weight is `(5/3)^8=390625/6561`. The actual common q bad probability becomes

\[
\frac{(1/100)(5/3)^8}{99/100+(1/100)(5/3)^8}
=\frac{390625}{1040164}>0.37.
\]

A large-field estimate under only the bare background does not certify (LB1).

### 8.5 Bad markers cannot reuse the good auxiliary randomness without a new estimate

If `G` and `C` are both the same Bernoulli event of probability `1/10`, their joint probability is `1/10`, not `1/100`. Defining `C_b(q)` before drawing the independent good-marker uniforms is what makes (LB10) valid. More general constructions must prove the mixed joint bound itself.

## 9. Executed finite controls

Run

```bash
python -I -B local_bad_checks.py
```

The standard-library script uses exact fractions and binary linear algebra. It rejects execution with assertions disabled. It produces `LOCAL-BAD-CHECKS.json`.

Completed controls:

- Two positive finite center-action models on the four-face 23 plane embedded in a `2^4` torus. The actual bad fields have positive correlations, but satisfy conservative product envelopes. Their patches overlap in one case and are disconnected in another. All **4,976** conditional base/uniform states were checked for geometric domination.
- All **128** mixed-marker subset inclusion probabilities were calculated exactly and bounded by the products of good and bad weights.
- In both models, direct magnetic partition bias equals the enumerated detection probability. The connected-cover union bound, exact finite connected-set sums, weighted-tree supersolutions, and local edge-incidence tests all pass.
- **256** generalized filling/detection cases; **50** detected cases yield the required closed winding plane and connected marker-owner cover. No assumption of a smooth embedded surface is used.
- **16** exact grouped activation identities and **128** exact Walsh oscillation/ℓ1-squared bounds through binary rank four.
- Exact rational countercontrols for all five missing-hypothesis failures in §8, plus the growing-volume illustration in §7.

These computations verify finite constructions and guard against wrong probability factoring, footprint loss, and area charging. The general theorem is proved in §§3–5. No Monte Carlo confidence interval, numerical RG coupling, or four-dimensional SU(2) large-field estimate is claimed.

## 10. Remaining interface and limit conditions

The finite theorem needs the following from an actual RG construction:

1. An exact or separately certified coarse action with the correct common sector normalizations and deterministic compatible fillings for every retained center-sensitive interaction.
2. A choice of local oscillation thresholds or direct good activation envelopes, and deterministic footprints covering every exceptional filling.
3. A joint bad-set estimate in the actual common q law, uniform in the intended volume and refinement regime.
4. The weighted local budget (LB2), including extended loops, topological terms, and all remainder terms charged as markers.

The theorem is stated for finite interaction and patch families. Infinite polymer families require a justified truncation limit, convergence of the positive measures/partition ratios, and uniform versions of the displayed budgets; mere formal absolute convergence of an unrelated series is not a substitute.

This endpoint is still group-independent once the positive binary representation and its probability estimates are given. The non-Abelian task is to obtain those estimates along the actual SU(2) trajectory without making a false assertion for the weak-coupling U(1) trajectory. A small magnetic imbalance also remains only one ingredient: all required electric sectors, actual neutral heat traces, compatible transfer operators, and spatial extension are separate obligations.

The structural progress is the removal of the global exceptional-probability bottleneck: one now pays local bad patches by their joint activity and geometric footprint, so their mere existence somewhere in a large box is not counted as failure.

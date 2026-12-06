# Independent concurrent review: ETD11 local repair, R7–R10

Date: 2026-12-06. Reviewer: `/root/dressed_response`.
Reviewed file: `research/convergence-airy-gccr-20261206/ETD11-LOCAL-REPAIR-TOPOLOGY.md` at live HEAD `403467411b6585fae37b682c702cdd14626f7e10`, following mathematical packet `e0ff0c9b0774a49aab374fc32fb5020e9df379cf`.

This is an independent mathematical audit and concurrent assistance. It is **not** a new ETD cycle. The other session's ZIP/checker logs were not replayed or independently reproduced here. This review uses R1–R3's actual coordinate-subgroup averaged-law local-stochastic envelope as an explicit dependency; it does not independently certify their reflection-positivity proof. The parent reports a separate analytic review of those sections in `DL-REVIEW`.

## Verdict

**R7–R10's finite mathematical implications pass conditional on R1–R3 and the quoted closed-surface count. Two refinement hypotheses must be made explicit.**

- For the mesoscopic persistence statement feeding R8, require diverging coarse periods, equivalently `aL→0` at fixed positive physical side lengths. The inequality `L^4 log β/β→0` alone does not imply this under arbitrary coupling schedules.
- R9's example `t_p≤C a^4 β^k ⇒ ε→0`, and the statement that an `O(1)` cost per physical sheet face is not paid by the crude rate, should explicitly use the stipulated logarithmic refinement `β(a)=(b+o(1))log(1/a)`, with fixed positive physical periods and `b=11/(3π²)`. They are not statements for all arbitrarily fast divergent `β(a)`.

Under that logarithmic refinement, both repairs hold. These are scope corrections; the exact finite Stokes, observation-channel, exponential-moment and entropy inequalities below are not invalidated.

## R7 — straight blocking and non-Abelian Stokes

### Ordered identity

Let `H_r` be the transporter along the path after the `r`th adjacent elementary swap transforming `i^L j^L` into `j^L i^L`. The ratio `H_(r−1) H_r^(−1)` is the appropriate elementary plaquette conjugated by the shared prefix. Multiplying these ratios **in their actual order** telescopes to the coarse boundary transporter. Replacing each elementary face by its central-sign-corrected version multiplies the total only by the product of those central signs. No commutation of non-Abelian face matrices is used. Bi-invariant angle obeys the product triangle inequality, which is the only subsequent estimate required.

The coarse twist is the sum of fine cocycle signs on its tiled face. This is the cellular blocking map and preserves the six coordinate cohomology classes. Distinct coarse faces have disjoint constituent fine faces even though links can be shared; different orientations cannot coincide as fine faces. Therefore choosing one witness among `L²` fine faces for every coarse face gives exactly the stated local-stochastic rate

\[
p_L\le \min\{1,L^2p_\beta(\delta_L)\},\qquad
\delta_L=1-\cos\frac\pi{4L^2}\ge\frac1{8L^4}.
\]

The last inequality follows from `1−cos x≥2x²/π²`. R1 supplies simultaneous specified-face probabilities, so sharing links introduces no unproved independence. The decoder uses the inherited error envelope; it does not require reflection positivity of a blocked effective action.

### Rate and geometry

Since `log p_L≤2log L−β/(32L^4)+O(log β)` before clipping, the stated condition `L^4 log β/β→0` implies `p_L→0`. At fixed positive physical periods and the logarithmic refinement, this condition restricts `L` to a subpower of `1/a`; hence `aL→0`, the coarse distance diverges, and the coarse decoder error tends to zero. In particular the proposed dyadic `L≤β^(1/8)` works.

Without a coupling-schedule assumption, `aL→0` is not a consequence of that rate condition. For example take dyadic `a=2^(−m)`, `N_i=1/a`, `L=N_i/2` and `β=exp(1/a)`. Then `L^4 log β/β→0` but every coarse period equals 2. This does not damage the finite noise estimate, but it forbids presenting diverging coarse distance as a theorem under the rate condition alone.

**Disposition:** PASS for ordered Stokes and rate inheritance; PASS for mesoscopic persistence with explicit `aL→0`, automatically satisfied by the stated logarithmic refinement. No assertion about physical-scale blocking with fixed `ell=aL>0` follows.

## R8 — a forward heat observation, not inverse heat divisibility

With generator `Δ/2` and Casimir `j(j+1)`, the normalized fundamental character has expectation `exp(−3t/8)`. Markov's inequality and `1−cos(π/16)≥1/128` give

\[
\xi\le\frac{1-e^{-3t/8}}{1-\cos(\pi/16)}\le48t.
\]

Changing one factor in a four-link plaquette changes its angle by at most the inserted noise angle, with the same statement for inverse factors. Thus the original corrected margin `π/4` plus four noise angles below `π/16` stays below `π/2`. This validates the inclusion of all new negative faces in the union of the old coarse bad-angle set and the noisy-link incidence set.

For a specified set of `s` faces, choosing a noisy witnessing edge costs at most `4^s` choices. Any edge is incident to at most six faces, so at least `s/6` distinct noise edges are required. Independence is used **only for the deliberately independent observation noise**, not for the Wilson faces. It yields `Pr(S⊂I)≤4^s ξ^(s/6)`. This noise incidence set is independent of the original coarse event. Expanding the union assignments therefore gives rate `p_L+4ξ^(1/6)`.

The numerical constants are consistent: `48×10^(−25)×4000^6<1`, hence `4ξ^(1/6)≤1/1000`. Eventually the total rate is at most `1/500`, and `(2×7.59)^2/500<1`. With diverging coarse distance as above, the decoder error tends to zero even at this fixed positive `t`. On a fixed finite coarse lattice, a fixed positive noise level does not supply vanishing error; the geometry qualifier is essential.

### Compatibility with this branch's MR3

There is **no contradiction** with MR3. R8 defines a *new noisy observation* by applying an independent heat channel to the original field. MR3 proves that the *unmodified* finite-step Wilson electric kernel (and a non-Haar actual Wilson one-link conditional) cannot be represented as `H_t*ν` with a finite measure `ν`. A forward smoothing operation is always definable; a backwards positive deconvolution need not exist. R8 makes no such backwards assertion, and proves only that sufficiently weak forward noise does not erase an error-correctable global label.

**Disposition:** PASS with the R7 mesoscopic-geometry qualification. No physical dynamics or RG interpretation is assigned to the tiny auxiliary noise time.

## R9 — exact likelihood budget under the actual pooled law

Write `Y=Σ_p t_p 1_(p∈U)`, with deterministic `t_p≥0`. The product expansion

\[
e^Y=\prod_p[1+(e^{t_p}-1)1_{p\in U}]
\]

and the actual R3 local-stochastic bound give the stated moment inequality term by term. Neither independence of repair components nor a change of their law is introduced.

If `|R|≤Y` and `ε=uΣ_p(e^{t_p}−1)`, then

\[
E|R|\le EY\le u\sum_pt_p\le\varepsilon,
\qquad
-\varepsilon\le E R\le\log E e^R\le\varepsilon.
\]

For `ν=e^R μ/Ee^R`,

\[
D(\mu\|\nu)=\log Ee^R-E R\le2\varepsilon.
\]

Pinsker with the standard `TV=(1/2)||μ−ν||_1` convention gives `TV≤sqrt(ε)` and an absolute sign-expectation error at most `2sqrt(ε)`. All constants and the direction of KL are correct. These bounds use the actual normalized joint law `μ` in R1–R3. They are not automatically bounds after arbitrary endpoint reweighting, fixing a rare static background, or conditioning on a particular `q`.

### Necessary refinement qualification

At fixed physical periods, `P=O(a^(−4))`. Under logarithmic refinement, `max t_p≤Ca^4β^k→0`, so

\[
\varepsilon\le 2u\sum_pt_p
\le C' u\beta^k\longrightarrow0,
\qquad u=e^{-\beta/8+O(\log\beta)}.
\]

A somewhat weaker sufficient condition is `max t_p=o(β)`: use `e^t−1≤t e^(max t)` and `Σt_p=O(β^k)`. But the bare condition `t_p≤Ca^4β^k` alone is not sufficient for arbitrary schedules. For instance `β=a^(−5)`, `k=2`, and `t_p=a^(−6)` satisfy it, while `uP(e^{t_p}−1)` diverges. The text should explicitly restrict its example to the actual logarithmic trajectory (or state a sufficient extra bound).

Likewise the observation that order-one weights on `O(a^(−2))` sheet faces are not paid by this envelope is a statement about the logarithmic trajectory: there `u a^(−2)` diverges because `b/8<2`. A sufficiently faster coupling schedule can change that conclusion.

**Disposition:** exact likelihood theorem PASS; example and unpaid-sheet statement PASS after explicit logarithmic-refinement scope. This remains a sufficient bound conditional on a genuine marked residual with the stated deterministic weights; it does not construct that residual.

## R10 — small-support class exchange forces rare bad-surface output

The cochains `z+e` and `z'+e'` are closed and have the respective true classes, so their sum `c` is a closed nonzero-class cochain. Every connected component of its support is closed under the specified shared-dual-edge adjacency. A nonzero-class component `C` therefore exists and has size `A≥d`.

Because `supp c⊂D∪E∪E'` and `|D|≤d/2≤A/2`, at least `A/2` faces of `C` belong to `E∪E'`; one of the two sets contains at least `A/4`. The nontrivial closed surface is part of the configuration-wide existential event `Bad4`, so it is immaterial that `J` and its support are chosen adaptively. This proves

\[
1\le 1_{Bad4}(X)+1_{Bad4}(JX)
\]

on the assumed always-successful flip-and-small-support domain. Averaging yields `ν(Bad4)≥1−μ(Bad4)≥1−ε4`. The closed-surface union bound with local-stochastic rate `p` has the stated factor `2^A p^(A/4)` and hence the displayed `ε4`.

The TV estimate follows by testing this single event. For the KL bound, if `q=ν(Bad4)` and `p0=μ(Bad4)`, binary data processing gives

\[
D(\nu\|\mu)\ge D_{bin}(q\|p_0)
\ge q\log(1/p_0)-\log2
\ge(1-\varepsilon_4)\log(1/\varepsilon_4)-\log2.
\]

The `p0=0,q>0` case is infinite KL. No Haar preservation or absolute continuity assumption is concealed. The probabilistic-success variant correctly weakens the output event bound to `r0−ε4`. Changing at most `d/12` SO(3) links implies at most `d/2` changed plaquette signs because each link touches at most six faces; fixed measurable lift conventions make that incidence argument well defined.

**Disposition:** PASS, conditional on the R1 tail/surface count. This forbids the specified small-support always-class-changing maps with uniformly bounded KL. It does not forbid area-scale or nonlocal physical transports, and does not lower-bound physical vortex free energy.

## Compatibility with MR1–MR3, FM10 and AS3

- **MR1/MR2:** Those results retain the exact action of tree/common-axis or distributed-axis boundary rotations. Their flat twisted backgrounds are compatible with zero corrected-negative support and a perfectly recoverable nonzero class. They do not claim that keeping `q` fixed while changing the true topological label has small entropy. An intermediate boundary rotation at a fixed label need not satisfy R10's class-flip hypothesis; a sufficiently collective final exchange need not satisfy its small-support hypothesis. A zero price for one spatial part does not cancel the remaining temporal/common-law price.
- **MR3 versus R8:** Forward observation noise and backwards finite-measure heat factorization are different operations, as explained above. Both results can hold simultaneously.
- **FM10:** Its finite-cutoff zero-winding cancellation is for a matched flat-adjoint Gaussian heat reference. It says nothing about decoding from the actual fine `q`, class fairness or the probability of a class-changing map. R7–R10 do not contradict that subtraction; FM10 does not supply their missing interacting residual.
- **AS3:** A high-probability common density event does not erase a recoverable class, remove an entire winding sheet, or provide a balanced reference conditioned on fine `q`. For the same original `μ`, conditioning on an event of mass at least `1−δ` transfers a decoder-error bound as `ε_dec/(1−δ)`. Thus an affordable AS3 density truncation remains compatible with the fine-record entropy obstruction. Its arbitrary positive exterior-source uniformity does **not** automatically transfer the RP/local-stochastic bound to every source-tilted measure. In particular R9 cannot be upgraded to AS3's source class without an actual conditional or relative-likelihood estimate.

The useful combined target remains genuine physical-scale private integration or a collective transport with its real relative weights paid. Neither topology recovery nor sparsity alone closes P1. All physical mass-gap and continuum gates remain OPEN.

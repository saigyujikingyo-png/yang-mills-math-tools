# Late review of CB-4 §6: Haar witness bounds and boundary adjacency

2026-12-06. Limited independent review of `research/convergence-airy-gccr-20261206/CB4-AFFINE-BLOCK-PAIR.md`, §6, after the concurrent `227cb15` update. No other sections, production simulations or large test suites are audited here. The only numerical work below is one small exact-rational evaluation of the stated acceptance gate.

## Decision

**PASS**, conditional on the inherited STAR1 partition: even periods at least two, distinct positive-direction links retained at period two, exactly one erased link per face, and six faces per erased-link star. The actual `4^3×8` example satisfies these conditions.

The new shared-**algebraic-boundary** adjacency is legitimate for these exact witness fillings. It does not contradict the full-geometric-footprint requirement in the local-bad covering theorem. The latter has arbitrary covering patches rather than an exact sum of filling chains with zero boundary.

## 1. Conditional Haar inclusion formula and `p_2,p_4,p_6`

Conditional on all retained SU(2) links and all twist labels, the erased links are independent across stars. Each star has conditional density proportional to

\[
\exp\left(\beta\sum_{i=1}^6u\cdot v_i\right),\qquad u,v_i\in S^3.
\]

For a specified nonempty face subset `C`, multiply that density by the original positive-expansion activation probabilities. A selected face contributes

\[
e^{\beta u\cdot v_i}
\bigl(1-e^{-2\beta u\cdot v_i}\bigr)\mathbf1_{u\cdot v_i>0}
=(2\sinh(\beta u\cdot v_i))_+.
\]

This proves the displayed ratio using the **original** conditional law. The denominator is at least one by Jensen and `E_Haar u=0`.

The spherical layer-cake comparison is valid: every factor is nonnegative and nondecreasing in its own scalar product. At each collection of layer thresholds, the cap intersection has measure at most the smallest cap measure. Common aligned axes attain that upper bound by nested caps. Thus the aligned one-coordinate integral is an upper bound without any independence assumption on the staple axes.

For `z≥0`, coefficient comparison gives `sinh z≤z exp(z²/6)`. The exact half-coordinate moments on `S^3` are

\[
E[u_+^2]=\frac18,\qquad
E[u_+^4]=\frac1{16},\qquad
E[u_+^6]=\frac5{128}.
\]

Bounding the remaining exponent on `0≤u≤1` gives

\[
\begin{aligned}
p_2&=\frac{\beta^2}{2}e^{4\beta+\beta^2/3},\\
p_4&=\beta^4 e^{2\beta+2\beta^2/3},\\
p_6&=\frac{5\beta^6}{2}e^{\beta^2}.
\end{aligned}
\]

All three constants and exponents are correct. The product inclusion estimate is legitimate for one specified subset in each distinct star because the conditional star variables factor. Averaging those uniform conditional bounds retains the same product bound under the actual common law.

## 2. Why algebraic-boundary adjacency works here

A closed active witness selects an even number `k=2,4,6` of faces at each used star. Its central erased edge cancels in the binary boundary. Each selected face has only three other edges, hence

\[
|\partial A|\le3k.
\]

Build a graph of selected candidates using shared edges of their **binary algebraic boundaries**. Distinct graph components have disjoint boundary-edge supports. Since the entire family has zero summed boundary, the sum of fillings within each component is closed. A component with odd magnetic pairing therefore has a nontrivial projected 23 cycle, total filling area at least `N_2N_3`, and at least one face on the fixed magnetic stack.

This proof uses that the candidates are the actual filling chains selected by the witness. An arbitrary bad patch that merely covers some witness faces need not satisfy any such boundary-sum relation; replacing geometric adjacency by its algebraic boundary in the local-bad theorem would still be unjustified. The CB-4 argument supplies the extra structure needed for the sharper adjacency.

## 3. Probability scope, `3kL`, and the root factor `L/6`

Only valid families, with at most one candidate subset per star, enter the probability union bound. For them the event probability is at most the product of the appropriate `p_k` values. One then enlarges the resulting **nonnegative numerical sum** to all connected candidate sets. Invalid sets with several candidates from one star are used only for this combinatorial upper bound; no product probability estimate is asserted for them. This order of operations is valid.

Let `X_A=p_k e^{(α+κ)k}` for a size-`k` candidate and define

\[
L=6\sum_{k=2,4,6}\binom5{k-1}p_k e^{(\alpha+\kappa)k}.
\]

For a retained edge `e`, a candidate with `e∈∂A` contains at least one of the at most six faces incident to `e`. Each such face belongs to one star and to exactly `binom(5,k−1)` size-`k` candidates there. Therefore

\[
\sum_{A:e\in\partial A}X_A\le L,
\qquad
\sum_{B\sim A}X_B\le |\partial A|L\le3kL.
\]

If `L≤α/3`, the weighted-tree supersolution with `w_A=p_ke^{κk}` follows from `∏_{B~A}(1+X_B)≤exp(3kL)≤exp(αk)`.

For a fixed stack face, the unique-star property removes the factor six: its candidate weight sum is exactly `L/6`. Charging each root candidate to a stack face, with harmless multiple counting when necessary, gives

\[
\sum_{A\text{ meets stack}}X_A\le N_0N_1L/6.
\]

Thus the claimed magnitude bound follows:

\[
|b|\le\frac{N_0N_1L}{6}e^{-\kappa N_2N_3}.
\]

The nonnegativity `b≥0` uses the previously established original-Wilson comparison; it is not supplied by this unsigned counting argument itself.

## 4. The `β=77/2500` gate

An independent small exact-rational calculation used 80-term positive Taylor lower bounds for each exponential, with the remaining positive tail bounded geometrically. For `β=77/2500`, `α=21/50`, `κ=129/200`, it certifies

\[
L<0.139558759891071<0.14=\alpha/3.
\]

On `N_0=8`, `N_1=N_2=N_3=4`, the resulting upper bound is strictly below the displayed upward-rounded value

\[
\frac{32L}{6}e^{-16\kappa}
<2.453786520371453\times10^{-5}
<\frac1{40000}.
\]

The induced `b/(1+b)` bound is below `2.453726311165983×10^-5`. All acceptance comparisons used fractions, not floating comparisons; decimals here only summarize the certified comparisons. No large test suite was rerun.

This remains a strong-coupling estimate for the stated original-law magnetic imbalance. It does not by itself give neutral heat-trace purity, all electric-sector controls, a weak-coupling RG bridge, or a physical mass gap.

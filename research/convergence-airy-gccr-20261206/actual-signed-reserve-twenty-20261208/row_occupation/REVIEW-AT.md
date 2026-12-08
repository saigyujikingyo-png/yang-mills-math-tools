# Independent internal red-team: AT2 normalization and AT3 whole-route bound

2026-12-08. Reviewer: sibling workstream agent `row_occupation`, reviewing root's `coarea_tail/REPORT.md` in the shared checkout. This is an actual separate internal agent derivation, not an outside-model review or formal verification. **Zero additional ETD cycles.**

## Scope and outcome

Read the complete AT report, then independently reconstructed AT2.1–AT2.5, AT3.1–AT3.4, the no-RP mean consequence and the displayed entropy consequence. **No mathematical error found in those displayed arguments under their stated assumptions.** The inherited corrected-field closed-cell chessboard theorem and its label/reflection gluing were not independently proved here. Consequently AT3 remains conditional exactly as the author states. AT4/AT5 were not subjected to a complete independent audit in this review.

## AT2: upper normalization

The non-wrapping links in one direction form a disjoint forest with V−V/N edges. Fixing them to identity is a Haar-preserving gauge reduction for gauge-invariant Wilson observables, leaving independent probability Haar on the unfixed variables. On retaining only temporal-transverse plaquettes between consecutive non-wrapping time slices, every transverse positive link position has a chain of N variables and N−1 factors. There are 3V/N such positions, giving exactly

\[
n_-=3(V-V/N).
\]

Successive integration from a chain end produces z(beta) at each step. A central sign in a retained face is absorbed by a Haar translation, so the bound holds separately for each original label. Discarding other nonnegative deficits increases the integrand; averaging unchanged priors is legitimate. No boundary interaction was dropped in a claimed equality for the full partition function: deletion is used only for the upper bound.

The SU(2) scalar-coordinate density gives

\[
z(\beta)=\frac2\pi\int_0^2e^{-\beta x}\sqrt{x(2-x)}dx
\le\sqrt{2/\pi}\,\beta^{-3/2}.
\]

This last estimate is valid for every positive beta, which is needed when applying it at (1−u)beta.

## AT2: lower normalization and energy

A maximal tree leaves 4V−(V−1)=3V+1 links. For r=beta^(−1/2)<=1, normalized Haar mass of the geodesic cap is

\[
\frac2\pi\int_0^r\sin^2t\,dt\ge\frac{r^3}{6\pi}.
\]

On the zero-label term every plaquette is a product of at most four such links/inverses. Its geodesic distance is at most 4r, and 1−cos(distance)<=distance²/2 gives d_p<=8/beta. Hence beta A<=48V. The factor p0 is retained. The difference between n+ and n− is 1+3V/N; its logarithmic beta cost in F_beta(u) is therefore correctly

\[
\left(\frac{3}{2V}+\frac{9}{2N}\right)\log\beta.
\]

Convexity of log Z gives beta E A/2 <=log Z(beta/2)−log Z(beta). Corrected translations within each fixed twist class justify equal expectation across the V positions of any one orientation, with no assumption of rotational symmetry between orientations. This yields the stated conservative per-face C*/beta bound. The text correctly does not assert a beta-uniform constant with lattice size held fixed. The response factor 144/5 is consistent with R<=4D/5 and D<=6 times the sum of the six incident deficits.

## AT3: closed-cell multiplicity and ratio normalization

A plaquette in orientation mu-nu can lie in a closed unit four-cell whose lower vertex differs by 0 or −1 in each of the other two coordinate directions. The two in-plane lower coordinates are fixed. Thus exactly 2²=4 cells can contain that physical face on the period-at-least-four torus. Reflection of a local marked-face set is injective within one cell; there is no additional multiplicity from its distinct marked faces. Therefore a single disseminated exponential obeys

\[
t\sum_{\text{disseminated marks}}d_p\le4t\mathcal A,
\quad t=u\beta/4.
\]

Subject to the inherited same-prior corrected-field chessboard theorem, its expectation is bounded by Z((1−u)beta)/Z(beta), and the V-th root is bounded by exp F_beta(u). Multiplying one such factor for each occupied cell gives exp[b(S)F_beta(u)]. This step needs exactly the stated closed-cell RP/gluing input; the new partition estimate cannot establish that input.

## AT3: actual posterior route and constants

For an Lw-bond antipodal sewn path in one column, transporting into the common frame gives 2<=sum_j sqrt(2d_j), whence sum_j d_j>=2/(Lw). Summing M columns gives the displayed total threshold 2M/(Lw). Each leg contributes Mw distinct longitudinal faces; dependence between different restored legs is immaterial.

Generalized Hölder with exponent L is applied to the full actual joint experiment **after averaging the actual exterior**. Only then are the full-leg marginals the original common Wilson law, as assumed. It gives

\[
\mathbb E e^{\frac{u\beta}{4L}\sum E_\ell}
\le\prod_\ell(\mathbb E e^{\frac{u\beta}{4}E_\ell})^{1/L}
\le e^{MwF_\beta(u)}.
\]

Multiplying the threshold by u beta/(4L) produces u beta M/(2L²w), agreeing with AT3.3. For u=1/2 and L=4, the leading term is beta/(64w); Fw²<=beta/128 leaves beta/(128w), agreeing with AT3.4. There is no lost extra factor of L and no independence assumption.

The weaker no-RP bound follows by Markov from E sum E_ell<=LMw C*/beta and the same threshold: C*(Lw)²/(2beta). It does not justify a growing-band sum and is correctly separated from the exponential estimate.

Finally, delta_bar<=2e^(−A) implies K(1−delta_bar)>=A−o(1), since K(1−2e^(−A))=(1−2e^(−A))[A+log(1−e^(−A))]. The mincut probability at threshold theta A follows from E exp(−2Ccut)<=delta_bar and is at most 2 exp[−(1−2theta)A]. Both displayed entropy consequences have the correct direction.

## What this review does not promote

No claim of reflection positivity for arbitrary sources, frozen exteriors or fixed nonzero labels is obtained. No inequality in this review controls the typical mesoscopic negative phase-cycle occupation from RO5. The physical gap and continuum matching remain open. No new numerical checker was needed for this audit; the factors above were reconstructed analytically, and the author's execution counts are not counted as this review's own.

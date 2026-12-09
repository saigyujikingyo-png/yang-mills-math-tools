# ETD38 — full physical source regularity and magnetic occupation

Status: **PROVED-DRAFT**. Working directory and executed checks retain their original ETD37 name after the late concurrent intake. Baseline: fec2cdf76673dd65e90b7c738928c70026acb23c. Five linked candidate events, with final adjudication by root; no check, inherited lemma, control or review is counted.

## Main result

For the original untwisted unpinned SU(2) Wilson transfer on a finite spatial torus, beta at least one, let
\[
 A=M P_G K_\beta M,\qquad M=e^{-\beta D_{\rm sp}/2},\qquad
 Q_\theta={\bf1}_{[\theta\lambda_0,\lambda_0]}(A).
\]
Every vector in this **complete physical window**, including arbitrary interference and all electric sectors, satisfies a paid local exponential magnetic form bound. For any selected set I of SD5's admissible dyadic blocks,
\[
 Q_\theta
 \exp\!\left[\frac\beta2\sum_{b\in I}D_b\right]Q_\theta
 \preceq\theta^{-1}e^{K_0|I|\ell^3}Q_\theta,
\]
where
\[
 K_0=48+\frac32\log(16/\pi)-3\log[8/(3\pi^3)]
 \simeq57.80186947.
\]
The price is local to the selected blocks, with **one** window factor theta inverse. For a physical cutoff E, theta equals exp(-aE). Each D_b sums only original spatial plaquettes with vertices strictly inside its closed block. The proof first bounds the source-free original Wilson tilted Perron ratio by reflection; only then does the operator factorization return it to all sources. It never assumes reflection positivity of an arbitrary source-modified law.

The same argument globally gives
\[
 \mathbb E_{|\psi|^2dU}D_{\rm sp}
 \le \frac2\beta(K_0V_s+aE).
\]
Late incoming TC1 already proves full physical mean-energy source admission with a cap-based O(log beta/beta) geometric mean. That fact is inherited zero credit. The new return here is the exponential matrix law, its O(1/beta) strict-window mean, and its local joint version. Arbitrary finite-mean-energy states are not claimed to satisfy this exponential bound.

## Five linked proof returns

| Event | Paid obstacle and actual return | Proof |
| --- | --- | --- |
| SD1 | Turn inherited kinetic-image label moments into O(beta) coordinate electric Sobolev per original edge of every physical-window wavefunction; weighted IMS and raw Perron cancellation remove a false volume denominator | SD1-KINETIC-TO-PHYSICAL-SOBOLEV.md |
| SD2 | Improve a linear O(beta) entropy price to explicit O(number of source edges times log beta) local Haar entropy by sharp nonlinear sphere Sobolev | SD2-NONLINEAR-PHYSICAL-SOURCE-ENTROPY.md |
| SD3 | Haar-smallness does not pay magnetic curvature; actual magnetic congruence gives exponential source matrix order with its true tilted Perron ratio visible | SD3-MAGNETIC-TILT-SOURCE-WINDOW.md |
| SD4 | Match original periodic partition upper/lower beta powers and take the temporal Perron limit to pay the ratio at exp(K0 V_s) | SD4-PAID-PHYSICAL-MAGNETIC-OCCUPATION.md |
| SD5 | Localize that source-free ratio by original Wilson spatial reflections and return it to arbitrary full-window sources, including joint bad-block events | SD5-LOCAL-JOINT-PHYSICAL-OCCUPATION.md |

SD1 gives, in the unit-S3 metric,
\[
 \|\nabla_e\psi\|_2^2
 \le \beta(6+16\sqrt2/\theta^2)\|\psi\|_2^2.
\]
This is the coordinate electric derivative of psi in Haar measure, not the original physical H and not the derivative of psi/Omega. SD2's entropy reference is a local Haar marginal; incoming TC6's entropy reference is the actual thermal diagonal with its heat-trace price. They must not be conflated.

## Scope and true normalization

SD1/SD2 and the unpriced SD3 magnetic factorization retain any fixed static sign background in their stated setting. The explicit SD4/SD5 payment is untwisted. All temporal normalizations remain identical through the magnetic coupling decrease. The temporal trace period tends to infinity at fixed beta and fixed spatial lattice before refinement; this extracts a Perron ratio and is not a substitute for a fixed-physical-time decay estimate.

The periodic closing-tree partition theorem remains an inherited PROVED-DRAFT input. The cap event is used only to bound the original partition function; no cap source law replaces the original prior. The complete neutral complement and all electric sectors remain in the target. Four-spatial-staple Gram consequences are inherited from incoming TC1 and are not a claim about all six-staple temporal defects of ETD27.

The transported signed posterior source has not been proved to lie in the physical window. Signed cancellation, neutral mixing, a physical mass gap, spatial extension and full continuum source-spectrum matching remain open. CONTROLS-U1-MAXWELL.md gives the actual compact-U1 analogue and the inherited exact radiative Maxwell scope test at zero event credit.

## Verification and audit artifacts

checks.py completed with PASS; full results and execution output are in checks.json and checks.log. The executed packet label is retained for provenance. Verification consists of:

- 375,075 scalar Casimir cases, with the separate analytic bound covering all beta at least one and all labels;
- 50 continuous-S3 weighted IMS/nonlinear-entropy cases, maximum relative IMS discrepancy 3.57e-15;
- 12 exact rational positive-matrix fixtures, with 180 nonnegative principal-minor checks;
- six continuous SU(2) isolated-square full-interaction transfer quadratures and 24 source-form comparisons, maximum 48-versus-96 resolution discrepancy 4.22e-15;
- 60 partition-matching algebra cases;
- four original spatial block geometries and 77,184 reflected-face images, including disjoint interiors and eight shifted-mesh coverage;
- 1,024 pointwise four-staple identities, maximum floating discrepancy 1.42e-14.

The isolated square is an explicitly stated continuous model control, not the four-dimensional torus. The frozen quaternion checks are not Wilson Gibbs draws. No interval spectrum certificate, Lean proof, outside-model review, interacting Wilson Gibbs sampler or gap proof is claimed.

TRIGGERS.md records the pre-search obstacles. SOURCE-INDEX.md records actual primary proof reads. EVENTS.json records the five proposed linked events and zero-credit items. LATE-ETD36-LER-DEDUP.md documents the concurrent intake. REVIEW-ROOT.md, REVIEW-SN.md and REVIEW-SC.md are zero-credit same-team cold reviews with explicit scope.

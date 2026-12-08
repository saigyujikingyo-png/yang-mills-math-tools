# Scoped internal review of CR3 and the CR5 loop realization

2026-12-08. Reviewer: sibling workstream `row_occupation`. Read the CR contract, CR3.1–CR3.5 and CR5.1–CR5.2 and independently reconstructed the following points. **No mathematical error found in this scope.** This is an internal analytical review, not an outside-model or Lean check; **zero additional ETD cycles**. CR2's inherited probabilistic tail and CR4's frozen scalar construction were not fully audited here.

## Conditional independence and the geometry

If no original plaquette contains two private links, then after conditioning on the full complement and original labels every variable Wilson factor contains only one private variable. The action therefore splits as a sum of separate private-link actions plus an exterior scalar. The six staples and their normalized directions are complement-measurable. Thus the displayed probability-Haar conditional distributions are genuinely independent, even though their parameters and the exterior scalar may have arbitrarily strong correlations before conditioning.

Consecutive collinear direction-0 links cannot both lie in a unit plaquette: the two direction-0 sides of such a plaquette are parallel links offset in one other coordinate, not consecutive segments of one line. Marked sides separated by at least two transverse lattice steps also cannot share a unit face. The stated N1>=8 geometry keeps the four x1 positions separated by two even around the periodic boundary. The other period/length restrictions prevent a marked side from closing on itself. Frozen paths can connect the four basepoints at the lower x0 slice without using a marked direction-0 edge. Conditional on those paths, the four based loop variables depend on disjoint private sets. Shared root and overlapping frozen stems create no conditional dependence.

## The all-representation bound

For r_nu=I_(nu+1)/I_nu, substitution of u=h/(h+nu+1/2) into the Riccati right side yields −(nu+1/2)^2/(h+nu+1/2)^2, while u' is positive. Together with the small-h slope this proves the barrier used in CR3. At h<=6 beta, every factor is bounded by 4 beta/(4 beta+1). The central heatbath matrix expectation is a_n(h) I, a_n=I_n/I_1; multiplying independent residuals multiplies these coefficients. The trace bound |chi_n|<=n gives the stated absolutely convergent sum of n² z^(n−1), retaining all representations.

The adjoint bound also has the correct direction: the Bessel recurrence gives a_3=h r_2/(4+h r_2)<=h/(4+h), since 0<=r_2<1. Nothing in these steps makes the frozen parameters independent.

## Loop orientation and the new probe

A loop with each selected private link occurring once has matrix expectation equal to the product of the private scalar Fourier factors times the loop obtained by replacing each private link by its normalized staple. Reversal gives the inverse staple. Fixed intervening matrices do not obstruct successive integration because each expectation supplies a scalar times the relevant staple matrix. The resulting law is a translated central convolution; it need not itself be central for its density to lie between 1−delta and 1+delta.

For four conditionally independent loops, the complete input density comparison is (1±delta)^4 relative to Haar^4. Pushforward through the double-commutator preserves that comparison. Combining it with the inherited Haar odds bound 1/2<=p2(U)/p2(−U)<=2 gives

\[
\frac{g(U)}{g(-U)}\le2\left(\frac{1+\delta}{1-\delta}\right)^4,
\]

and hence exactly tanh[atanh(1/3)+4 atanh(delta)]. Inserting a common terminal W_z(sigma C) for a **new probe sign**, changing variable U=sigma C, and integrating the unchanged positive exterior scalar are legal. An identification of this probe with the original twist would change the task and is expressly not made. The review therefore does not promote the probe inequality to a topological-bias or physical mass-gap result.

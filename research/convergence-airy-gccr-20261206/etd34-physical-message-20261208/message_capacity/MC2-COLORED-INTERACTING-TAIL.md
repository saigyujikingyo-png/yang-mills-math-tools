# MC2 — source-weighted thermal concentration under the full interacting law

Status: **PROVED-DRAFT**. All measures below are original positive Wilson measures or their exact source tilts. The color classes are not asserted independent in the joint law.

Let S be a set of unfrozen original links in a finite Wilson lattice with no repeated link in an original plaquette. A common complex source F has finite degree at most L_e in every selected link e. Its dependence on unselected links may be arbitrary, provided the source norm is finite and nonzero. Let \(d\mu^F=|F|^2d\mu/E_\mu|F|^2\), let H_e be the actual conditional staple field including all couplings and fixed/twist labels, and put r_e=|H_e|−H_e dot u_e. Suppose S can be partitioned into q sets P_j such that each original plaquette contains at most one link of each P_j. Set \(R_S=\sum_{e\in S}r_e\), \(C_S=\sum_{e\in S}C_{L_e}\), with C_L from MC1.

Then
\[
 \boxed{E_{\mu^F}e^{\theta R_S}\le(1-q\theta)^{-C_S/q},\quad0\le\theta<1/q.}\tag{MC2.1}
\]
Consequently, for x>C_S,
\[
 \mu^F(R_S\ge x)\le
 \exp\left[-\frac{x-C_S-C_S\log(x/C_S)}q\right].\tag{MC2.2}
\]
The bound is simultaneous over all source coefficients and keeps their cross terms. No rare-class denominator occurs. Arbitrarily dependent external coefficient functions are allowed here because the local bound is uniform conditional on that exterior; this does not extend APO's pointwise source envelope to arbitrary events.

## Proof of the private-set matrix inequality

Condition on all links outside one P_j and on all twist labels. Since no original plaquette contains two selected links, the exact *unweighted* conditional law is a product of the p_(H_e) laws. Its fields are measurable in that fixed exterior. Write the full source as a coefficient vector c in the tensor polynomial basis, with arbitrary exterior-dependent entries. MC1 holds for every scalar polynomial, hence as a positive matrix inequality
\[
 G_{e,\theta}:=\int\Phi_e^*\Phi_e e^{\theta r_e}d\mu_{H_e}
 \preceq(1-\theta)^{-C_{L_e}}G_{e,0}.
\]
Tensor products preserve the order of positive matrices. Contracting with c, including every interference term, proves
\[
 E_\mu\left[|F|^2 e^{\theta\sum_{e\in P_j}r_e}\mid\mathrm{outside}\right]
 \le(1-\theta)^{-\sum_{e\in P_j}C_{L_e}}
 E_\mu[|F|^2\mid\mathrm{outside}].\tag{MC2.3}
\]
Integrate the original exterior marginal. This proves the same exponential bound for the P_j sum under the one fixed global measure μ^F. The source need not factor and in fact generally destroys independence within P_j under μ^F.

Apply ordinary Hölder with q equal exponents in μ^F:
\[
 E_{\mu^F}\prod_j e^{\theta R_{P_j}}
 \le\prod_j\left(E_{\mu^F}e^{q\theta R_{P_j}}\right)^{1/q}.
\]
Use (MC2.3) at qθ to obtain (MC2.1). Optimizing exponential Markov at \(q\theta=1-C_S/x\) gives (MC2.2). The mean bound E R_S≤C_S also follows directly from one-link conditioning or by differentiation at zero. QED.

## Actual four-dimensional geometry

When all periods are even, the eight colors
\[
 \mathrm{color}(x,\mu)=(\mu,\sum_\nu x_\nu\bmod2)
\]
are valid. The two μ links in a plaquette have opposite parity, as do the two ν links; different directions have different colors. Periodic wrapping preserves this when the periods are even. Thus q=8 works for every subset S.

For arbitrary periods at least four, use the graph connecting two original links whenever they share a face. Each link meets six faces with three other links per face, so its degree is at most18. A deterministic greedy coloring gives q≤19. This is only an incidence graph used to find private conditional sets; it is not a dependency graph of the Wilson random variables.

## What remains unpaid

All r_e are local radial thermal defects. They do not control the external mismatch \(b_e-|H_e|\), with b_e=sum of adjacent couplings, and hence do not alone control Gram geometry or the signed target class. The result also does not identify source coefficients before and after a source-dependent physical transfer. Those are distinct gates.

## Primary source and adaptation

S. Janson, *Large deviations for sums of partly dependent random variables*, Random Structures and Algorithms24(2004),234–248, original Newton Institute preprint NI02024 (dated19September2002), https://api.newton.ac.uk/website/v0/events/preprints/NI02024, Section3, proof of Theorem2.1, equations(3.1)–(3.3), was read. The useful mechanism is to split an exponential moment into controlled color classes before the final convexity/optimization step. Its independence hypotheses are not imported into the Wilson law. We supply the stronger-source conditional matrix bound (MC2.3), then use Hölder on the full actual law. The Uppsala author PDF failed to open; the Newton Institute primary PDF succeeded. SciSpace results were discovery only.

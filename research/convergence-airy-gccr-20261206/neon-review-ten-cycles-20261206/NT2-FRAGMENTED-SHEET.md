# NT2 — Small repair components do not control the class likelihood

Date: 2026-12-06 (project clock). Baseline: `c189657eb3f7e2cd2400d4bf42d21093aaf1bb56`.
Evidence: **PROVED-DRAFT**, with exact finite algebra checks. This is an adversarial disorder construction, not a statement that the actual SU(2) common law generates these disorders with appreciable probability. Realizability of every chosen (eta,J) pair by a Wilson SO(3) background is not asserted; additional restrictions specific to that actual support would have to be stated and proved.

## Trigger → primary retrieval → return

The recorded first attempt was to turn NT1's locally supported repair into a low-noise RPGM bound using small ambient defect density and bounded component diameter. The obstruction was that a competing topological class tests the defect fraction on a two-dimensional witness, not its four-volume fraction. The primary proof read after recording that obstruction was Dennis–Kitaev–Landahl–Preskill, *Topological quantum memory*, §IV C–D and §V A–C, especially the same-syndrome class posterior and the minimal-weight competing-chain argument, Eqs. (10), (49) and the following probability estimate. Their probabilistic estimate uses an independent noise model. Here only the exact coset and energy comparison are transferred.

A separate primary-source calibration is necessary: Duivenvoorden–Breuckmann–Terhal, arXiv:1708.09286, §III A and §V B, describes independent phenomenological errors and reports a finite-size numerical RG-decoder estimate of 7.3±0.1% for the tesseract code. The authors explicitly do not prove an analytic threshold. That number is neither a theorem for correlated defects nor a bound for the periodic Wilson-induced 4D RPGM.

## NT2.1 Exact fragmented-sheet obstruction

Let K be an isotropic cubical four-torus of side L≥2, with all cochains over F2. Write V=L^4 and N2=6V. Let t be the 23-oriented cocycle supported at x2=x3=0 and every (x0,x1). Its dual is a nontrivial 01 sheet of area A=L².

For each fixed (x0,x1), the primal 23 coordinate torus contains exactly one face of t. These A coordinate tori have disjoint face sets. Every coboundary has even pairing with each such torus.

Select a subset eta⊂t containing a fraction alpha>1/2 of its faces. In the signed plaquette model with constant J>0,

\[
 Z_J^\eta(\tau)=\sum_{\sigma\in C^1(K)}
 \exp\!\left[J\sum_p(-1)^{\eta_p+(\delta\sigma)_p+\tau_p}\right].
\]

Then both coset minima are exact:

\[
 \min_\sigma|\eta+\delta\sigma|=\alpha A,
 \qquad
 \min_\sigma|\eta+t+\delta\sigma|=(1-\alpha)A.
 \tag{NT2.1}
\]

**Proof.** In the first coset, each of the alpha A coordinate 23 tori whose marked face belongs to eta has odd pairing and hence contains at least one error face. Since these torus face sets are disjoint, every representative has at least alpha A errors. The representative eta attains it. In the second coset the odd witnesses are exactly the complementary (1−alpha)A tori; eta+t attains the corresponding bound. Equivalently, the nontrivial coset t+im δ has minimum weight A and the triangle inequality with eta+t proves the first bound, while that with eta proves the second. ∎

The rank of δ:C¹→C² is r=3V−3: connectedness gives rank δ0=V−1, and b1(T4)=4 gives dim ker δ1=V+3. Each exact two-cochain has the same gauge multiplicity. Therefore

\[
 \frac{Z_J^\eta(t)}{Z_J^\eta(0)}
 \ge 2^{-(3V-3)}
 \exp\!\left[2J(2\alpha-1)A\right].
 \tag{NT2.2}
\]

For every fixed finite L this ratio tends to infinity as J tends to infinity. The zero twist is the wrong low-temperature reference class for this disorder.

### Bounded local components and vanishing ambient density

On the dual 01 sheet, occupy D×D square patches separated by g vacant rows and columns, with L divisible by D+g. Then

\[
 \alpha=\frac{D^2}{(D+g)^2},\qquad
 \frac{|\eta|}{6V}=\frac{\alpha}{6L^2}\longrightarrow0.
\]

Each connected support component has D² faces and graph diameter 2(D−1); its syndrome δeta is the boundary loop of that patch. Both support and syndrome components have bounded diameter independent of L. For D=8 and g=3, alpha=64/121>1/2. Each patch can be placed in a bounded contractible four-dimensional support box with a proper one-cell collar; the gaps allow the boxes to be chosen with disjoint interiors. For L≥44 the component diameter is less than L/2. The familiar D=3,g=1 pattern gives alpha=9/16; the wider-gap choice removes a collar ambiguity without changing the mechanism.

This refutes a deterministic theorem uniform in J based only on small ambient defect density, bounded connected component diameter, and contractible local repair boxes. A bound on an unspecified “local density” is not meaningful until its test sets are specified. The relevant obstruction here is a high defect fraction on one logical surface, even though volume densities vanish.

### Quantifier boundary

The crude finite-state entropy factor 2^(3V−3) in (NT2.2) proves the fixed-L, J→∞ statement, and a joint family when J grows sufficiently fast relative to L². It does **not** prove reversal at a fixed large J as L→∞, and it does **not** establish reversal along the physical Wilson trajectory J=O(log L). No such physical claim is made. What fails is the proposed deterministic inference from geometry alone, uniformly in the high-activity parameters.

## Consequence for the actual common measure

For a real q, eta(q) is not sampled independently and Jp(q)=beta|hp(q)| is correlated with it and with the skeleton and endpoints. The correct task is to bound an actual-law event or conditional likelihood that controls weighted overlap with *each relevant topological witness*. Replacing it by an independent 7.3% noise threshold would erase precisely the correlation in this construction.

No conclusion about b_geom follows from successful local repair alone. NT1 provides a class label and an exact disorder shift; NT2 shows why an extra source-relative probabilistic or deterministic overlap condition is indispensable.

## Next obstacle / NT3

The direct perturbation bound charges the total support norm sum_eta Jp and therefore grows with the number of harmless local patches. The new target is an exact positive-law comparison charging eta only where it intersects a competing nontrivial surface, while retaining the actual full-twist normalization. The required repair is a signed Peierls removal argument, not ferromagnetic FKG or an imported independent-noise threshold.

## Primary sources

- E. Dennis, A. Kitaev, A. Landahl, J. Preskill, *Topological quantum memory*, https://www.preskill.caltech.edu/pubs/preskill-2002-memory.pdf ; proof locations §IV C–D and §V A–C.
- K. Duivenvoorden, N. P. Breuckmann, B. M. Terhal, *Renormalization group decoder for a four-dimensional toric code*, https://arxiv.org/pdf/1708.09286 ; §III A and §V B. The numerical threshold is used only to correct its scope.

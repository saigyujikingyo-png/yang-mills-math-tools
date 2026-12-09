# SC3 — one positive approximation for every cut of a spatial hierarchy

**PROVED-DRAFT; actual simultaneous-interface compression.** This repairs SC2's incompatible-cut obstruction. It is not a ground-state tensor-network theorem or a spectral-gap bound. The original unpinned Wilson object, true Perron normalization and electric sectors are those of SC1.

## Compatible charges

Choose a rooted binary tree whose leaves partition the original link set into disjoint spatial blocks. A node α denotes the union L_α of all links in its descendant blocks. These sets are laminar: any two are disjoint or one contains the other. At every mixed vertex v, let Q_(v,α)(J) be the projector onto partial highest weight at most J for the incident links belonging to L_α.

All these projectors commute. To prove this, work first in a finite edge-spin sector. Write J_S=∑_(e∈S) J_e for the Lie algebra generators of the incident-end gauge actions. For disjoint S,T all generators commute. If S⊂T, J_T=J_S+J_(T\S); J_S² commutes with every component of J_S and with every component of J_(T\S), hence [J_S²,J_T²]=0. Thus all Casimirs in the laminar family are simultaneously diagonalizable on that finite sector. The orthogonal Peter–Weyl direct sum proves strong commutation on the full Hilbert space. Opposite endpoint actions on one link commute, so different vertices create no extra condition. All cutoffs also commute with G, K and the electric-center projections.

For finite thresholds define the genuine orthogonal projection

    Π_T=∏_(v,α) Q_(v,α)(J_(v,α)),
    A_T=M G K Π_T M.                                  (3.1)

This preserves a full physical subspace, including infinite bulk multiplicity spaces when present. It is a positive operator satisfying 0≤A_T≤A. By the commuting projection union inequality and SC1,

    ||A-A_T||/λ0(A)
      ≤ δ_T:=∑_(v,α) min(1,2^[3m_(v,α)/2
                    −m_(v,α) Φ_beta((J_(v,α)+1)/m_(v,α))]),  (3.2)

where m_(v,α) is the smaller number of incident ends on the two sides. No tensor-product distribution of charges is assumed.

## The number of distinct local prices is linear in volume

At a vertex of degree d, intersecting the global hierarchy with its d incident links gives a laminar family of subsets of a d-element set. Remove empty/full subsets and repeated subsets, using the smallest threshold when a subset is repeated. Such a family has at most 2d−2 members: adding all singleton sets and the full set can only enlarge it, and the resulting inclusion tree has at most d leaves and at most d−1 nonsingleton nodes. Hence the number s of distinct nontrivial charge conditions obeys

    s≤∑_v(2d_v−2)_+≤10 |V|                           (3.3)

on the cubic graph. It does not pay an extra factor for the depth of the global hierarchy. Complementary sets may further reduce s on G H, but this improvement is not needed. Applying SC1's explicit threshold with log2(s/δ) gives δ_T≤δ.

## Simultaneous interface rank: the ancestor issue

Fix any node α and consider the cut L_α|L_α^c. Its own mixed-vertex charge cutoffs give SC1's singlet rank ∏_(v∈∂L_α)d_(J_(v,α)). Every other node β is one of three types.

* If L_β⊂L_α, its cutoff is supported on the L_α factor.
* If L_β∩L_α=∅, its cutoff is supported on the other factor.
* If L_α⊂L_β, use Gauss invariance to replace the charge on L_β by the equal charge on its complement L_β^c. That complement is wholly contained in L_α^c.

The last replacement is an operator identity after G, since the two complementary total angular momenta pair into a singlet. Thus all additional cutoffs act locally on one side of the chosen cut after the boundary Gauss projector. Multiplication by local bounded operators cannot increase operator Schmidt rank. This proves, for the *same* operator G K Π_T and every hierarchy cut α,

    OSR_(L_α|L_α^c)(G K Π_T)
      ≤∏_(v∈∂L_α)d_(J_(v,α)).                       (3.4)

Repeated or complementary caps can be replaced by their minimum effective threshold in this bound. This ancestor argument is necessary: merely saying that the charges are organized on a tree would not prove (3.4).

## Magnetic plaquettes and source prices

Let P_cross be the set of original magnetic plaquettes whose four link coordinates are not all in one leaf block. Keep every other magnetic factor exactly. Replace each factor in P_cross in the two magnetic halves by the inherited positive degree-D Wilson polynomial. Choose the Poisson tail allowance so the relative error of their product per half is at most η_m. Call the resulting single operator A_(T,D). It retains all original spatial interactions, with only this explicitly bounded approximation. Then

    ||A-A_(T,D)||/λ0(A)≤δ_T+2η_m,
    OSR_(L_α|L_α^c)(A_(T,D))
      ≤ [∏_(v∈∂L_α)d_(J_(v,α))] d_D^(4c_α),        (3.5)

where c_α is the number of plaquettes crossing that particular cut. Factors approximated because of a finer cut but lying wholly on one side of α are local at α and do not enter c_α.

Every source remains admitted through an operator-norm error; no overlap with an approximate vacuum or favorable boundary measure is assumed. Normalize all comparisons by the true λ0(A). The inherited normalized eigenvalue/time-power adapter pays O(N(δ_T+2η_m)); if a fixed physical time has N≈a^(-1), the relative one-step allowance must be O(a), not fixed. With |V|≈a^(-3), beta=O(log(1/a)) and δ,η_m chosen of this order, (3.3) and SC1 give J=O(log(1/a)). The crossing magnetic degree also needs its inherited volume and time allowance; it is not fixed for free. These sufficient budgets do not give efficient contraction of the remaining infinite local factors, a low-energy state count or any spectral gap.

On U(1) every partial charge commutes, so the laminar restriction is unnecessary; a bounded charge range transmits one-dimensional irreps. The non-Abelian structural cost d_J and SC2's crossing obstruction disappear. The dynamical problem remains in both cases.

## Primary proof mechanism actually read

Singh–Vidal, arXiv:1208.3919v1, Appendix C.1–C.2, PDF pp.27–28: the fusion/splitting identity resolution and conversion between tree decompositions were read in full (extracted lines 4725–4902, plus the equation continuation). The proof is a unitary representation construction; no approximation/error theorem is taken from it. The compatible Casimir proof, physical complement replacement, bound (3.3), and actual Wilson errors (3.2), (3.5) are derived above.

The search also located Singh–Vidal, arXiv:1307.1522, about symmetric tree bond dimensions. Only its introductory statement was inspected. Its minimal-bond theorem is **not used**, and is not listed as proof retrieval. The new result does not claim a minimal bond dimension.

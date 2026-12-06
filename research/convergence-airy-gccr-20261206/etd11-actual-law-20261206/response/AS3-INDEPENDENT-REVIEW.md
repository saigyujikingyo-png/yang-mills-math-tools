# Independent audit of AS3 actual-density reference

Reviewer `/root/dressed_response`; client date 2026-12-06. Reviewed `etd11-affinity-work/AS3-ACTUAL-DENSITY-REFERENCE.md` independently of its author. This review is not an ETD cycle, external Fable/Neon review, or Lean replay.

**Verdict: PASS for eligible genuinely integrated four-dimensional blocks and the stated positive exterior/endpoint-source class.** The argument does not pay center balance, defect geometry, or physical affinity.

## Points checked

1. **Boundary-face count.** For an oriented `μν` plane, a mixed face can cross either of its two boundaries normal to `μ` or either normal to `ν`; the counts are `2(nν−1)` and `2(nμ−1)` times the other two lengths. Faces displaced outside the block in another coordinate have no free edge. This verifies `P_b` and the square-block ratio `4/(n−1)`.
2. **Partition cap for arbitrary frozen data.** On the product identity caps, every untwisted internal face has deficit at most `8/β`. Every mixed face and twisted internal face costs at most 2 without a boundary assumption. The sharper price `8(P−T)+2β(P_b+T)` is bounded by the displayed common `C`. The Haar cap lower bound is valid for `r≤1`. All free-link Haar measures are normalized, so the missing-volume prefactor has not been dropped.
3. **Tail and mean under the actual law.** For fixed exterior and labels, `E exp(βS)=1/Z` is exact. Consequently `Pr(βS≥C+t)≤e^(−t)`. The secant bound on `log Z` gives `E S≤C/β`. The cap's β-dependent radius is used only to bound `Z` after differentiation; it introduces no derivative error.
4. **Common event.** `Nε` uses `1−|w_p|` and is independent of the central signs. A single uniform `T_*` makes `C`, `δ_t`, and hence `G_t` literally common across the retained label/sector family. Dense or noncanonical sign fields are not free: their actual `T_*` remains in the estimate.
5. **Sector scalar and source factors.** The conditional bound holds before averaging the true exterior. Thus it survives arbitrary positive weights measurable with respect to that exterior, including actual sector-dependent scalar factors. None may be silently replaced by 1. Interior-dependent sources are correctly excluded. The chosen block must actually contain only the declared free links and avoid frozen endpoint links or identifications that repeat a link in one plaquette.
6. **No factor two.** Writing `qσ=Zσ^G/Zσ`, both `log qσ` lie in `[log(1−e^(−t)),0]`; their difference lies in an interval of radius `−log(1−e^(−t))`. The relative-entropy identity `D(ν_H^G||ν_H)=−log ν_H(G)` and the TV identity are also exact.
7. **Hellinger addition.** With the same event, the affinity splits into the two disjoint supports with coefficients `A=sqrt(q+q−)` and `B=sqrt((1−q+)(1−q−))`. Since `A≥1−δ`, `B≤δ`, and both conditional affinities lie in `[0,1]`, `H≥(1−δ)H_G` and `−δ≤H−H_G≤δ`. There is no additional factor two. This remains a separately normalized full-law affinity; the explicit warning about CA2's different mixture normalization and marginalization is necessary and correct.
8. **Physical refinement.** For a fixed positive physical four-block, `P_b/P=O(a)`, `T_*/P=O(a²)`, `E/P=O(1)` give the displayed vanishing density threshold with `t=β`. A one-spacing layer does not satisfy this geometry and is not covered. A growing number of blocks requires an explicit union cost. A winding rough sheet can survive the density cap, so no topological or infrared conclusion follows.

## Minor wording recommendation

The phrase “the number of allowed rough faces is still extensive” is potentially ambiguous: its fraction tends to zero, so it is not `Θ(P)` in the strict thermodynamic use of “extensive.” Along logarithmic refinement the allowed count diverges and can be nearly volume order, `P×O(log β/β)` (with the stated boundary corrections). “Diverging, despite a vanishing fraction” states the proven content more precisely. This is a wording issue, not a failure of any displayed estimate.

No mathematical repair is needed for the stated conditional theorem. The actual common-law restriction and paid scalar transfer are useful progress while P1 remains OPEN.

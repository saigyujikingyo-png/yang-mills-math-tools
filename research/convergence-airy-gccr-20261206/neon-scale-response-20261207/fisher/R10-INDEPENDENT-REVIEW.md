# Independent child review of root R10

Reviewer: `/root/scale_fisher_coarse`, 2026-12-07, separate child task from the root author. Read `/workspace/scratch/1b8bce5f82c8/scale-root-work/R10-CUT-PROJECTION.md` in full. This is a scoped analytical review, not an external Fable/Neon run, a Lean replay or another ETD cycle.

**PASS under the displayed common-law hypotheses:** the conditional score identity, missing-information decomposition, half-normalized Fisher length, deleted-seam private compensation identity, pair-product control, and the constrained Z2 cube control are consistent. In particular the pair-product path length is sqrt(n) asin(tanh(beta)^2), while endpoint marginals agree exactly; deleting one cube-face action leaves the face sign constrained by the other five.

**One explicit-prior clarification requested:** R10.3's first expression uses unweighted endpoint factors w_cut exp(±beta S). If separate external class priors pi_+,pi_- are then introduced, its numerator acquires sqrt(pi_+pi_-):

  A_Y=2 sqrt(pi_+pi_-) Z_cut E_nu,Y C_beta /
      [pi_+ Z_+ +pi_- Z_-].

The normalized formula A_Y=sech((log Z'_+-log Z'_-)/2) H_Y remains correct with Z'_±=pi_±Z_±. This clarification was sent to root before final integration. Unequal sector masses arising from the displayed family itself already obey R10.3 without additional factors.

No stronger Wilson conclusion is certified: neither a score-projection lower bound nor small actual observed length is supplied by these finite identities. The report correctly keeps this distinction.

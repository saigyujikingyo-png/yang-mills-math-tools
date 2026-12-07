# Concurrent ETD13: scoped independent analytical review and FR/R10 adapter

Reviewer `/root/scale_fisher_coarse`, 2026-12-07. Live repository HEAD confirmed as `c04b5db83c1d8f2bdf0c2735df1235d62ce7164c`. Read the complete 94-line `ETD13-ROUTE-B-COARSE-MARKS.md`, and the fair-reference normalization in `ETD12-CAPABILITY-CHAIN-CALIBRATION.md`. This is review/integration work, **not a new ETD cycle**. It does not replay the other head's scripts, audit its external sources, or certify CI2's larger anisotropic Wilson calculations. The archive named in that report is absent from the inspected repository file list; hashes alone do not supply its executable bytes.

## Verdicts

| Claim | Verdict | Exact accepted scope |
| --- | --- | --- |
| CF1 improved Fisher bound | PASS, finite common exponential family | Fixed common source and observation, endpoints w exp(±X), all changed amplitudes and label-dependent scalars included in |X|<=A. |
| CMH2 signed XOR net budget | PASS, finite conditional binary hypergraph | Conditional law and homologous-mark adapter as displayed; r_i depend only on conditioned variables, not private selected marks; all non-singleton terms retained. |
| CFR1 relative cut refund | PASS, finite actual conditional law | The midpoint law is the actual common cut law, the observation and source are fixed, and class priors are carried by the endpoint densities. |
| CMH1 setup used by CMH2 | PASS as an algebraic conditional adapter | Homologous columns differ by ordinary center changes preserving the retained labels; source/observation is invariant or transformed explicitly. No physical local-support or coefficient estimate inferred. |
| CI2 reported original-Wilson numerical certificates | NOT REVIEWED / NOT REPLAYED here | Its GR1/MT1 geometry and transfer implementation need their own original proof/script audit; passing CF1/CMH2/CFR1 does not certify CI2. |

No mathematical correction is required for CF1, CMH2 or CFR1 under those displayed hypotheses. The following details fix how they compose with this round.

## 1. CF1 improves FR1's unconditional amplitude bound

Let mu_s proportional to w exp(sX), -1<=s<=1. The fixed-observation score projection and Cauchy–Schwarz give

  L_Y² <= (1/2) integral_-1^1 Var_mu_s(X) ds
         = [E_mu_+ X-E_mu_- X]/2.

Normalized full endpoint affinity is Z(0)/sqrt(Z(1)Z(-1)). By AM–GM it is at least 2Z(0)/(Z(1)+Z(-1)), which is at least sech A. The elementary affinity/TV inequality therefore gives TV(mu_+,mu_-)<=tanh A. Since osc(X)<=2A,

  E_mu_+ X-E_mu_- X <=2A tanh A,
  L_Y<=sqrt(A tanh A).

All constants and the half-length convention match FR1 and R10. The earlier L<=A is valid but weaker for A>0. The numerical root A*tanh A=pi²/4 is approximately 2.500821750488226. This is a sufficient amplitude budget, not an exact path threshold, a volume-uniform theorem or an RG assertion. On A=beta*N_seam, it exceeds beta=.44 only for sufficiently small cuts. The conditional covariance budget beta sqrt(chi*N_seam) from FR1 remains a different potentially sharper route when its actual chi is paid.

The direct common-mixture affinity bound A_Y>=sech A and imbalance bound |b|<=tanh A also pass. The optimized fair-reference KL is -log A_Y under the inherited PE8 definition, so its cost bound log cosh A has the correct factor. An external label prior is legitimate only after including its half log-ratio in X (and its common geometric factor in w), or using an explicitly weighted numerator/denominator. The document already requires label-dependent prefactors to be retained.

### New integration adapter, not another cycle

CF1 also admits a simpler SW3 endpoint certificate when a full-score upper bound is enough. Suppose kappa w_±<=w_{J,±}<=w_± with kappa>=1-delta, and retain ORIGINAL X as an insertion. The normalized endpoint laws have TV error at most delta, hence

  |E_mu_± X-E_mu_J,± X|<=2A delta.

Therefore

  L_Y² <= (E_mu_J,+ X-E_mu_J,- X)/2 +2A delta.       (E13-FR)

This can be intersected with A tanh A. It requires certified endpoint moments but no differentiation of the approximation and no path quadrature. It bounds the full-score path before projection and therefore misses a potentially large private refund. If this bound is too large, FR3's projected ORIGINAL-score integral remains the sharper observation-sensitive certificate:

  L_actual<=kappa^-1/2 L_probe,J +2beta N_seam delta.

An approximate law varying with s need not itself be an exponential family in ORIGINAL X. Thus one must not apply the integrated-variance identity directly to its surrogate Fisher score without additional structure. Formula (E13-FR) compares only the original endpoint moments and is safe.

## 2. CMH2 signs, XOR and denominator all check

For the independent singleton reference, E_0 chi_T=prod_(i in T)b_i. A chosen residual subset B inserts chi_(XOR_B S_r). Multiplication by total parity leaves the complementary set, giving exactly the document's numerator. The denominator uses the XOR set itself.

Each factor 1+tanh(c_r)chi_(S_r) is at least 1-v_r pointwise. This proves the denominator floor even for negative couplings and repeated supports. For n_i the number of chosen residual supports containing i, the numerator factor inequality compares exponents

  1_(n_i even) >= 1-n_i

for bases 0<r_i<=1. This proves

  prod_(i not in XOR) r_i
  <= prod_i r_i prod_(r in B) prod_(i in S_r)r_i^-1.

Summing the residual subsets yields the stated product bound. There is no deletion of signed residuals from the actual law; taking absolute values is confined to this sufficient bound. The net D budget can be extensive, and its probability must be measured under the actual augmented law including the q-dependent center partition factor. Neither local adjoint absorption nor a product surrogate pays that probability.

The example K=24, r_i=1/2 and no more than 24 pair terms with v_r<=1/20 gives (12/19)^24<1/40000 by exact integer comparison. Strong terms with genuinely empty mark support may remain in the common law, but any pure mark scalar, induced multi-mark character or observation/source transformation must be charged. A selected r_i or support choice depending on the selected private bits invalidates the conditional factorization and is excluded.

Independent checks written for this review enumerate 64 signed repeated-hyperedge systems in exact Fraction arithmetic, verifying the numerator/denominator XOR sums and the bound. This is **not** replay of the other head's claimed 384 cases. This interface is complementary to FR3.4: exact integration generates multi-center terms, and CMH2 supplies a legitimate budget for them once their actual coefficients and supports have been certified.

## 3. CFR1 is R10's exact compensation in logarithmic form

In R10 notation with X=beta S,

  exp(C_y)=sqrt(E_mu0[e^X|Y=y] E_mu0[e^-X|Y=y])
          =C_beta(y).

Hence CFR1's A_Y=e^-C_cut E_mu0 exp(C_Y) is exactly R10.3 under the same endpoints, common source and prior convention. Its extra triangular-kernel identity follows by applying Taylor's integral remainder to g_y(1) and g_y(-1); the linear terms cancel:

  C_y=(1/2) integral_-1^1 (1-|s|) g_y''(s) ds,
  g_y''(s)=Var_mu_s(.|Y=y)(X).

The nonnegative private cumulant and the good-event bound A_Y>=p_*exp(-C_*) are correct. The event probability is in the actual cut marginal (or an event implying the displayed Y-condition), not an arbitrary reference or an endpoint mixture. With Y constant the remaining cost is log cosh([log Z(1)-log Z(-1)]/2), exactly the scalar class-prior cost. Conditional X↔-X symmetry gives equal marginal endpoint weights and A_Y=1 only when that symmetry holds for the actual conditional law including source and scalar effects.

Thus a raw cut cost can be large and its private refund equally large. That observation does not prove the cancellation occurs in Wilson theory. CFR1 and R10 should be identified as overlapping independent derivations; they are not two independent physical estimates and review integration should not count them as additional cycles.

## Executed scope and surviving gate

`concurrent_etd13_review_checks.py` / `CONCURRENT-ETD13-REVIEW-CHECKS.txt` contain the independently generated 64 exact signed-hypergraph checks, exact 24-mark example, and separately labelled floating logarithmic refund/threshold diagnostics. No production Wilson MC or original archive replay was performed.

The combined actionable inputs are now: (i) actual original-score endpoint moments for (E13-FR), or projected response insertions for FR3; (ii) actual conditional mixed-mark fields/supports for CMH2; and (iii) the actual private conditional cumulant C_Y relative to C_cut for CFR1/R10. P1 still needs their correct physical law and uniform source/scale/volume budgets; P2 and P3 remain separate.

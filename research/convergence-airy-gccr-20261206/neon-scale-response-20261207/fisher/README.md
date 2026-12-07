# Coarse Fisher return: FR1–FR3

Three linked new ETD cycles for P1-COARSE-FORCED-LABEL-OVERLAP, baseline `f9e888ab0687965b25f1b01fd4976a2c72aab90d`. User-facing physical target remains OPEN. This workstream did not change the repository or run production Monte Carlo.

## Actual gain

1. `FR1-COARSE-FISHER.md` replaces an unspecified beta_F threshold by a complete actual covariance/support budget. For A unit-amplitude varied terms and G_Y<=chi I, beta sqrt(A chi)<pi/2 is sufficient for the chosen normalized path. At A=16 and beta=.5, the missing sufficient input is chi<.6168502751; it is not automatically supplied by the adjoint background.
2. `FR2-BACKGROUND-SUSCEPTIBILITY.md` separates conditional-center mixing from the actual background response. It supplies a two-level sufficient certificate and an exact shared-background control with C=0 but variance proportional to A². The repository's prior arbitrary-background Z2 envelope remains intact.
3. `FR3-CERTIFIED-RESPONSE.md` turns a positive all-spin weight envelope into a new original-score Fisher certificate:

   L_actual <= kappa^(-1/2) L_probe,J +2 beta A(1-kappa).

   The approximate positive law is used to integrate the ORIGINAL Wilson score; its own differentiated score is not substituted. This gives a concrete way to certify a future coarse-response calculation while preserving the common source, scalar, twists and observation.

`EVENT-RETURNS.json`, the three pre-retrieval trigger files and `SOURCE-LEDGER.md` record the three actual events. The separate R10 review is not counted. `coarse_fisher_checks.py` and `COARSE-FISHER-CHECKS.txt` distinguish exact rational controls from analytic-formula floating diagnostics.

## Next minimum actual input

Before scanning a fitted beta_eff, freeze ONE actual four-dimensional block/container and the P1-admissible retained observation Y, its fixed source, boundary/twist/center labels and chosen interpolation. The observation must preserve the downstream source/overlap interface; it cannot be made constant merely to obtain Fisher information zero. Use the same original Wilson law on both endpoints.

The smallest useful data return is a certified family of two conditional score insertions plus the scalar masses. Under the positive polynomial law define

  M_0(t,y)=integral_fiber w_J,t,
  M_1(t,y)=integral_fiber S_t w_J,t,
  Z_J(t)=integral M_0(t,y)dy.

Then

  I_hat_J(t)=[integral M_1(t,y)^2/M_0(t,y)dy]/Z_J(t)
             -[integral M_1(t,y)dy/Z_J(t)]^2.

This identity uses the actual original score insertion S_t and keeps every conditional denominator. A rigorous upper enclosure over the t integral, together with the endpoint log-mass ratio and an SW3 kappa, is sufficient to return an actual normalized-length and common-prior certificate. A finite t grid needs a proved between-grid modulus/quadrature error; a regression of E[S|Y] needs a bias bound. Merely reducing mean-square prediction error on training samples supplies neither.

If the first block is only a diagnostic, report its actual law and geometry and compare SU2 with U1 on that same specification. A finite result can determine whether the proposed retained observation leaves a manageable response and whether background mixing dominates; it cannot locate a universal beta_F threshold or replace a physical RG transfer. For a target additive all-spin response-tail tolerance epsilon, set 1-kappa<=epsilon/(2 beta A); the supplied rational Poisson test pays that error without any fixed-spin assumption.

The next requested deliverable should therefore be **one certified M_0/M_1/endpoint-mass block at the actual target source**, rather than a broad beta scan under an unverified Wilson effective-action fit. If its length budget fails, inspect V_q and the actually projected covariance from FR2 to distinguish shared-background response from conditional-center fluctuations. No additional source search is needed until that specific failure is observed.

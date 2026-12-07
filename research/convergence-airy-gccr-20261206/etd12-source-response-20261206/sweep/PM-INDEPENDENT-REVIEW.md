# Independent scoped review of ETD12 PM1–PM3

Reviewer: separate agent `/root/etd12_sweep_rank`. Authoring agent's files were read from `/workspace/scratch/1b8bce5f82c8/etd12-pertmatch-work`. This review is **not** an ETD cycle, an independent external model session, or a Lean replay.

## Disposition

**PASS WITH THE EXISTING HYPOTHESES RETAINED.** No substantive mathematical error was found in PM1's finite-measure rectangle identity, PM2's martingale fluctuation interface, or PM3's finite Wilson-star cubic comparison. The physical coarse-class gate remains OPEN.

## Analytical checks

1. **PM1:** Direct differentiation gives F_st=Cov(A+tD,B+sD)-E D. Integrating the unit rectangle has the stated sign. Field-independent constants in B disappear; a common skeleton-dependent function stays inside the covariance. The finite two-state example gives an exact multiplicative rectangle ratio 10/9 for exp(-a)=exp(-b)=1/2. This tests cancellation algebra only, not Wilson dynamics.
2. **PM2:** For |x|<=c, exp(x)<=1+x+B(c)x², with B(c)=(exp(c)-1-c)/c². The compensated exponential supermartingale, together with the deterministic conditional bound on total predictable variance, proves the stated moment bound without independence. Sector means remain inside the retained weights; the affinity and log-ratio prices are respectively exp(-k) and k. The summable h_j^-2 budget is correct. Local centered terms may not be Doob increments; the warning about a whole connected future response is essential.
3. **PM3 covariance:** DLMF 10.32.15 was independently retrieved and checked. Taking index pairs (2,2) and (1,3) gives the displayed nonnegative integral with coefficient 4/pi. The recurrences in DLMF 10.29.1–2 imply A'=1-A²-3A/r and A/r=(1-I3/I1)/4. The Turan inequality then gives 0<=A'<=A/r<=1/4, and A<1 gives the additional 1/r bound. The r=0 limit is consistent.
4. **PM3 cubic constant:** The third directional derivative is a centered third moment; |Y-EY|<=2|delta| and Var(Y)<=|delta|²/4 give |third derivative|<=|delta|³/2. Taylor's remainder integrates to 1/6, yielding 1/12. The r_* improvement and generic positive-density 1/3 substitute are correct under their stated scopes.
5. **Actual Wilson step:** No plaquette containing two selected links is sufficient for exact conditional product structure after freezing all other links. Multipliers depending only on that skeleton stay outside the free-link integration. The common factor product Z(h_e) has correctly been retained inside the later skeleton integration. A coupled source, repair indicator or good-event indicator can destroy factorization, as the author explicitly notes.
6. **Scaling:** Given the additional uniform marked-staple hypothesis |delta h|<=K beta a², M<=C V a^-4 gives an error O(beta³a²). The four geometric-series coefficients in the UV sum are correct. No assertion has been established that the physical repaired topological mark satisfies that perturbation hypothesis, or that successive exact decimations remain Wilson stars.

## Independent reproduction

The author's checker was copied to the reviewer's scratch subdirectory and executed there, avoiding modification of the author's outputs. It passed. Exact checks include the 10/9 example and geometric-series coefficients. The dependent coin-tree and 35 Haar-star cases use 60-digit arithmetic and are diagnostics, not rigorous interval proofs. Observed mixed-derivative error was about 1.41e-61; S3 integral/log-Bessel discrepancy about 1.24e-60. These numerical residuals do not upgrade the evidence level.

## Unpaid physical inputs

- A genuine connected conditional-variance bound for the complete eliminated Wilson remainder.
- A representation of the actual repaired center mark by eligible curvature-sized staple perturbations, uniformly under the relevant source law.
- A nonabelian lower bound on the overlap of the retained, mean/linear/quadratic matched weights.

The same finite tools have abelian analogues; that is consistent with their role as UV/certification interfaces, not an infrared mass-gap proof.

## Independently checked primary formulas

- https://dlmf.nist.gov/10.32.E15
- https://dlmf.nist.gov/10.29.E1
- https://dlmf.nist.gov/10.29.E2

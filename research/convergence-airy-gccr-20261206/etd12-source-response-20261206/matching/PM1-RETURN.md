# PM1 return — genuine normalized marked response, not separated-field matching
Status: source scope audit + newly derived exact finite-measure lemma (PROVED-DRAFT).

The inspected public declarations `AllOrdersStatement`, `Measurement`, and `Correlations` fix a continuum refinement, then take its short-distance radius to zero. Their order, arity, insertion degrees and separated compact set are fixed before a constant is selected. The actual `Measurement` structure supplies only a leading one-loop running limit. Those declarations do not themselves supply uniform exponentiated endpoint sources, contact-extension matching, finite-a twisted partition ratios, or our source-uniform Wilson block marginal remainder. This is specifically a scope statement about those public declarations, not about the entire submission.

Full-text refinement after obtaining the November 15 manuscript: sections 63–64 DO contain actual local marked-representation RG remainders on a common vacuum, including `||E_i||_rep <= C_delta g_i^(p+1-delta)` and `d_(i-1) <= L_i^(-gamma) d_i + C_delta g_i^(p+1-delta)` for registered fixed finite analytic marked requests, with complete support, forcing partners, gas labels and reset conventions. These are recorded in `SOURCE-AUDIT.md`. What remains unpaid is the identification of our global center-twist / repaired-class / moving-screen source with that admissible representation, its scalar normalization and uniform envelope. The present rectangle is a small independently proved interface for that missing identification, not a replacement for the manuscript's local theorem.

## PM1.1 — normalized source/shell rectangle
Let nu be the *actual common finite Wilson base measure*, including the frozen boundary and any common positive endpoint source H. Let A,B,D be bounded real functions. At finite lattice cutoff define
  Z(s,t)= integral H exp[-S0-s A-t B-st D] dHaar,
  mu(s,t)=Z(s,t)^(-1) H exp[-S0-s A-t B-st D] dHaar.
No Gaussian replacement is used. For exact Wilson sector interpolation, A is the actual twist-action difference; B is an exact unmarked integrated-shell remainder, and D the difference of its marked and unmarked counterparts. Arbitrary logarithmic source ratios can instead be included in A when finite.

The normalized change of marked free energy produced by the shell is
  R=log Z(1,1)-log Z(1,0)-log Z(0,1)+log Z(0,0)
   = integral_[0,1]^2 {Cov_mu(s,t)(A+tD,B+sD)-E_mu(s,t) D} ds dt.
Proof: differentiate log Z twice, retaining the mixed derivative of the action: F_st=Cov(S_s,S_t)-E S_st, then integrate the rectangle. All differentiation is justified by boundedness on the finite compact link product. For unbounded effective remainders this requires an integrable domination hypothesis, not automatic analytic continuation.

This gives the paid bound
  |R| <= integral_[0,1]^2 [|Cov(A+tD,B+sD)|+|E D|] ds dt.
A field-independent vacuum constant added to B cancels exactly. A common skeleton-dependent term C(Q) DOES NOT cancel: it contributes Cov(A+tD,C(Q)). This is the precise extra input missing from a normalized local-field perturbative expansion. The contact term -E D must be retained and cannot be inferred from separated-field correlations.

## Adversary and repair
Take q in {0,1}, S0=0, H=1, A=a q, B=b q, D=0. Then R=log[(1+exp(-a-b))*2/((1+exp(-a))*(1+exp(-b)))], generically nonzero although B is identical in both sectors. Thus subtracting a common *function* before integrating the skeleton changes the normalized target. The repair is to retain B in mu(s,t) and estimate the connected response on that actual law. This finite exact control is not a Wilson counterexample; it refutes the generic cancellation implication.

## Explicit next obstacle
The rectangle is not yet a useful UV bound: its covariance involves a full raw remainder. Absolute local cost diverges by ETD11 DL3, and applying a global Cauchy-Schwarz bound can reproduce volume divergence. PM2 must exploit conditional centering / connected fluctuations without silently dropping the mean or tilting the source law.

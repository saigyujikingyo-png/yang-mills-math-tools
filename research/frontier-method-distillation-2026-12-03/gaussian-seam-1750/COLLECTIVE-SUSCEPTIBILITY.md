# COL-23 — Separate the paid local part from the genuinely collective localization susceptibility

2026-12-04. This uses COL-21's exact physical localization clock and COL-22's Gaussian decomposition of magnetic action. The new point is a source-relative split on the ORIGINAL two-slice posterior, not merely a covariance bound for a differently sampled auxiliary model. No asserted uniform upper for the remaining collective part, no worldwide novelty claim.

## 1. Exact augmented posterior at every localization strength

Fix the true ordinary stationary path and the observation Z_t=t(X0+X1)+B_t for 0<=t<=β from COL-21. Given Z_t=z and all other original path slices, the original central pair (X,Y) has unnormalized action
    β(S_sp(X)+S_sp(Y)) + (β-t) X·Y + β X_-1·X + β Y·X_2 + z·(X+Y).
Overall scalars (including -tn) have no effect on conditional laws. This follows directly from multiplying the original finite segment transfer density by the Gaussian likelihood. Introduce the exact two-stage spatial Q,R on BOTH central slices as in COL-22. Split the remaining nonnegative electric coupling β-t using a further Gaussian seam; at t=β it is zero. Let F_t contain all these auxiliaries and all original other-time slices, with z given separately. Then conditional on (Z_t,F_t), ALL 2n central links are independent tilted S³. No restriction on exterior, no appeal to approximate equality of posterior and original Wilson vacuum. The outer law of F_t given z can be extremely correlated.

Denote \bar X=E[X|Z_t,F_t], \bar Y similarly, m=\bar X+\bar Y, \bar w=E[w(X)|Z_t,F_t]. Let V_loc(z)=E[Var(w(X)|Z_t,F_t)|Z_t=z], V_col(z)=Var(\bar w|Z_t=z). Law of total variance gives V(z)=V_loc+V_col. For the signal S=X+Y,
    Cov(S|Z_t=z)= E[diag_e(C_X,e+C_Y,e)|z]+Cov(m|z),
where every tilted C_e≤I_4/4. Thus the first term is ≤I/2 uniformly in beta and volume. All cross-link covariance of S is in the second term, explicitly a covariance of Gaussian-auxiliary conditional means. This is an exact identity, not an approximation that ignores cross terms.

## 2. Stronger source-relative split and horizontal bound

Use horizontal orthogonal projection H_z onto complement of infinitesimal gauge orbit (COL-21). The total covariance vector c_w(z)=Cov(w(X),S|z) lies in that horizontal space. From total covariance,
    c_w(z)=E[Cov(w(X),S|z,F_t)|z] + Cov(\bar w,m|z).
The first term is particularly cheap: given z,F_t, X,Y independent, w(X) reads only X, so Cov(w,Y)=0. Conditional Cov(X) block diagonal ≤I/4. Directional covariance Cauchy and Jensen show
    ||H_z E[Cov(w,S|z,F_t)|z]|| ≤ (1/2) sqrt(V_loc(z)).
Put
    k_t(z)=|| H_z Cov(m|z) H_z ||_op.
The collective covariance term has horizontal norm≤sqrt(k_t(z) V_col(z)). Both estimates apply to complex w via the complex directional covariance norm (or real/imag splitting). Thus
    ||c_w(z)||² ≤ [ (1/2) sqrt(V_loc(z)) + sqrt(k_t(z)V_col(z)) ]².
At the integrated scale define
    \ell_w(t)= E V_loc(Z_t),
    b_w(t)= E V_col(Z_t),
    K_w(t)= E[k_t(Z_t) V_col(Z_t)] / b_w(t)
if b_w>0 (take 0 if b_w=0). Let r_w=b_w/(ell_w+b_w)=b_w/V_w. Minkowski in L² and scalar Cauchy yield
    R_w/V_w ≤ [(1/2) sqrt(1-r_w)+sqrt(K_w r_w)]² ≤ 1/4 + K_w.       (S)
The first inequality is better if the collective component is small. Every V uses the same actual w and actual observation law. A large unweighted probability of small k does NOT pay K_w. Conversely bad-region covariance may be very large but negligible in source-weighted V_col; the exact expectation in K_w is the right quantity. Full matrix use requires simultaneous control over every frozen coefficient combination; never optimize only the diagonal and claim a Loewner estimate.

Combining with COL-21,
    <w,(I-P)w>/||w||² ≥ exp[-β/4 -∫_0^β K_w(t) dt].
For a fixed nonvacuum soft state with E small, necessarily
    ∫_0^β K_w(t) dt ≥ -log(1-exp(-aE)) - β/4.
Therefore the entire local part of this exact localization comparison is paid at cost at most β/4, with NO multiplier proportional to n. A uniform remaining upper ∫K_w(t)dt≤log(1/a)-β/4+C would suffice for positive physical mass. Along the conventional matched β/log(1/a)≈11/(3π²), this permits mean remaining rate ~3π²/11-1/4; the actual quantitative trajectory must be paid independently. This is the new precise collective target, not a derived estimate on it. If desired use the sharper r_w bound in (S) instead of the sum. On gauge-invariant targets H_z may remove large pure gauge correlations; it does not magically remove all long-distance physical correlations.

## 3. Relation to the original problem, and concrete way to attack

The missing estimate is now on the conditional covariance of explicit vectors m_e=u(|h_e|) h_e/|h_e| under the true positive augmented posterior. All local factors are known and sampleable in ideal arithmetic. Unlike a covariance matrix of bare long Wilson loop readers, this lives in the genuine conditional representation of the full physical transfer and does not require selecting a finite set of readout words. It can expose collective redundant modes among latent fields and/or the outside slices. The original magnetic and intercolor difficulty has been isolated, not removed.

At a chosen t, a valid diagnostic of k uses independent entire F_t worlds conditional on the same Z_t=z, with all original path and source conditioning preserved. Then 1/2 E[(m-m')(m-m')^T|z] is its covariance. To target an actual late wave w=P^N W, its mean and V_col also need independently reconditioned physical future worlds. The finite raw-shear pilot in COL-22 only measures local conditional variance for a one-slice update; it is not a measurement of K_w or uniform full late response. One must not substitute one finite MCMC scan from a common parent for independent F_t samples given z. No new exact full conditional sampler obtained.

A useful research hypothesis is that physical gauge-horizontal covariance of the latent means has a multiscale decomposition with a bounded INTEGRATED source-relative rate even if pointwise operator norms are large. Candidate techniques: same-source coarse fibre (COL-18), conditional independence for local pieces, variance conservation/localization schemes, posterior heat trace and relative normalization. Any claimed estimate must pay actual outer posterior correlations and possible rare-state concentration. Generic covariance bounds on all links may scale with volume; the entire proof would fail if that factor were hidden.

Negative controls: COL-21's aligned binary pair has exponentially tiny physical loss and exact latent product at final time; local conditional covariance can be small while collective hidden information is huge. The massive Gaussian scan obstruction and prior bad-column erase examples remain relevant. Finite local Haar smoothness, auxiliary Gaussian fields, and exact conditioning are not evidence that the collective susceptibility is bounded.

No new Wilson production late states, independent mathematical audit, Lean, or continuum proof. All comparisons are actual finite ordinary Wilson physical (given the standard transfer identification). Need uniform matched cutoff/volume and full spectral coverage for final mass gap.

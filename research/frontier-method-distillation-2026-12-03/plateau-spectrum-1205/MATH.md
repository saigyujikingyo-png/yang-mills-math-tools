# COL-51–53: finite physical spectral localizers, one-path/multilevel signed margin, normalized exterior-square trace

2026-12-05 UTC. Fixed parent 390b33c221c9b180dee1d4f36693050b2e871639; actual original ordinary finite-space SU(2) Perron Wilson physical representative, not an arbitrary auxiliary transfer. P=e^(-aH), 0<=P<=I, simple invariant vacuum at each finite box, and source W vacuum orthogonal. Retain original COL-23, the actual uniform collective coercivity problem, continuum existence/phase/volume matching and full coverage. These are not solved. No global novelty claim.

## COL-51 — Replace an exponentially weak late denominator by a bounded low-energy detector

Let Q=P^b for integer b>=1, G0=W*W for a frozen finite source table W, with matrix spectral measure M(dx)=W* E_Q(dx) W. Work on its actual Gram quotient when needed. Choose 0<r<s<1, rho=1-r. For any real polynomial p on [0,1] with |p(x)|<=u on x<=r and |p(x)|>=v>0 on x>=s, define F=p(Q)W, Gp=F*F, Dp=F*(I-Q)F, Ms=M([s,1]). There is no assumed gap. Set c=(s-r)v², l=r u². The pointwise inequalities
    p(x)^2 >= v² 1_[s,1](x),
    (x-r)p(x)^2 >= c 1_[s,1](x)-l 1_[0,s)(x)
hold (the interval (r,s) contributes nonnegatively). Therefore
    Ms <= Gp/v²,
    (c+l)Ms <= F*(Q-r)F + l G0.
If a valid lower witness Bp<=Dp is certified with Bp>=rho Gp-epsilon G0, epsilon>=0, then
    (c+l)Ms <= (epsilon+l) G0.                         (51.1)
This is an additive-error spectral-mass certificate measured in the ORIGINAL source Gram, not an inverse or relative error in a potentially tiny Gp. If a directional or common Gp upper already proves the desired Ms bound, there is no need to construct the innovation witness on that direction. Conversely a small/zero Bp alone does not prove that the mass is small. Use complete matrices, including the cross terms. One can combine valid upper matrices on Ms only via their actual Loewner implications, not coordinatewise minima. If only a lower bound G0^-<=G0 is known, using -epsilon G0^- as the lower margin is conservative. A frozen known coordinate norm upper/lower may be used with the appropriate inequality direction.

### Explicit plateau polynomial and matched physical limit

Take t=(r+s)/2, k=ceil(mt), and
    p_m(x)=sum_(j=k)^m binom(m,j) x^j (1-x)^(m-j).
It is an increasing polynomial on [0,1] (its derivative is m binom(m-1,k-1) x^(k-1)(1-x)^(m-k)); 0<=p<=1, p(0)=0, p(1)=1. It equals the upper binomial tail at threshold k. Hoeffding's inequality gives u=p_m(r)<=delta_m, v=p_m(s)>=1-delta_m where delta_m=exp[-m(s-r)^2/2]. The rounding is safe: success implies Bin/m>=t, failure implies Bin/m<t. Use exact rational endpoint polynomial evaluations when r,s rational; the exponential bound is only a convenient degree forecast. Unlike Q^N, the detector remains near unit on the entire fixed low-energy interval even as m increases. The unfiltered norm can still be small if the source itself is poorly normalized or matched; that is not removed.

Let a b(a)->h>0, and suppose the same normalized vacuum-orthogonal mother measures converge to the specified physical energy measure. Fix r=1-rho and E<-log(r)/h. Choose r<s<exp(-h E); eventually energies <=E have Q spectrum >=s. For each fixed m, if the actual lower-form margin (51.1) is established along the matched family with error epsilon_(a,m) and lim_(m->infty) limsup_(a->0) epsilon_(a,m)=0, then the normalized spectral mass in that energy interval tends to zero in the continuum (use E' between E and the threshold and continuous cutoffs, or the corresponding weak-measure inequality). Alternatively obtain lim_(m->infty) limsup_(a->0) Gp/G0=0 directly for the required directions. The uniform lower-form margin can be proved for each m separately; no requirement to estimate a relative tiny G_N at a single diverging depth N(a). This is a change of order of limits, not a finite-time proof from one m. Increasing m still costs larger physical windows. All quantifiers/coverage and continuum existence remain. The margin is genuinely unproved on Wilson; it is an alternative to the previous late-ratio sufficient contract, not a new lower of physical dynamics.

For a uniform full-Gram result one needs uniform errors on all frozen coefficient vectors (or appropriate dense coverage with the same rho). At fixed m, if Gp has some small directions, use the additive matrix margin on the original table rather than inverse-whiten Gp. A positive finite exact measurement at only one m does not give absence of arbitrarily small low-spectrum mass. Finite-moment ambiguity is exhibited in check.mjs: m+1 distinct points below 1/2, plus 9/10 with a sufficiently small positive mass, adjusting the original positive weights by Lagrange interpolation. All moments through m agree. These positive spectral measures are realizable as spectral measures of positive reversible products of two-state kernels by linear combinations of their normalized first eigenfunctions. They are not Wilson data.

### Physical contacts, data errors and alternative lower forms

Write p_m(x)=sum_j a_j x^j. Because p_m(0)=0, its constant coefficient vanishes. For Gp and Dp use same W and moment matrices M_j=W*Q^j W:
    Gp=sum_(i,j) a_i a_j M_(i+j),
    Dp=sum_(i,j) a_i a_j [M_(i+j)-M_(i+j+1)].
No need for actual pointwise F values. Maximum lag is (2m+1)b plus the support of any prior time filter in W. All coefficients and base normalization stay fixed. p_m is a polynomial in the original transfer, not a positive Markov kernel: I-Q has signed off-diagonal kernel and binomial algebra does NOT authorize a probabilistic success/failure simulation on the physical path. Coefficient l1 norm <=3^m by binomial expansion; squared-filter norm <=9^m. Even though the spectral multiplier is bounded, statistical errors in signed moments may be amplified severely. Use actual coefficient sums, full covariance or joint Loewner errors and stable basis/interval arithmetic. No guaranteed computational gain. Test low degree first; Bertsimas--Popescu-style polynomial majorants with positivity on the full interval can optimize finite moment use, but their numerical optimization is not a certified upper without polynomial positivity and moment error verification.

Existing COL-48/49 variational cap and COL-50 complete-score lower are admissible Bp when applied to this same F. For COL-50, the real original opposite-arm bare insertions are W_p^±=sum_j a_j W(X_(±jb)); each arm retains its own internal time correlations. Since j>=1 on all nonzero coefficients, the current response identity is unchanged by linearity, without a central j=0 contact. If W is itself a time-filtered physical source, expand its actual polynomial, using only terms satisfying the prior complete-score identity, or separately pay any j=0 contact with the central score. Do not reinterpret a time-filtered source as a bare equal-time observable.

A direct positive norm route can also use the prior COL-17 thermal insertion: for a fixed physical bounded insertion O with W=O Omega and adequate trace convergence, Tr(P^t O* p_m(Q)^2 O)>=Gp in Loewner order (interpret as the source table of such insertions). Normalize the actual physical trace correctly. This upper does not require an excited spectral cap, only adequate positive trace normalization and accurate estimate. It may be too loose due to thermal excited contamination; do not infer a signed lower from it. Other thermal-to-vacuum errors still require the old contracts. No new thermally sampled data.

### Retrospective use of actual archived Wilson source intervals, not a new working event

Reopened zero-mode-strip, commit 7b6558105da05c056bff754ca4f0b37ba556dd24, files README.md, MEASURE.md, PROOF.md, design.json, analyze.py and report.json in research/zero-mode-strip-2026-12-04/math_tools/handoffs/2026-12-04/zero-mode-strip/. In particular analyze.py lines 12–52 define COEFF and the three source moments. Its A in report.json is the true original table (v=PM, fstar=(P-44P²+256P³)M/256), not the shifted working response coordinates. Thus fstar=g(P)v, g(x)=x²-11x/64+1/256. The source Gram entries A11,A12,A22 are available on the inherited simultaneous source/cost intervals. We use conservative rounded outward endpoints in units 1e-9:
    box 4: A11 in [252565,266567], A12<=6802, A22<=4172;
    box 6: A11 in [233408,247858], A12<=4967, A22<=5652.
These are widened from the reported means plus/minus widths (not from a new confidence analysis). The original events are nominal working events with equilibrium/whole-chain and thermal-model assumptions; per box .035 risk (both .070), do not create another independent event. We do not replay chains or claim improved original risk.

For any s>=1/2 and u>=0, g is increasing and positive on [s,1], so
    ||1_[s,1](P)v||²/||v||²
       <= [A22^+ +2u A12^+ +u² A11^+] / [(g(s)+u)^2 A11^-].
This is a direct application of the norm-only detector to the existing cancellation polynomial, shifted by u. In the cases tested the denominator a*g(s)-b is positive and c-b*g(s)>0 (a=A11^+,b=A12^+,c=A22^+), so differentiating the upper rational function gives its minimizing nonnegative u=(c-b*g(s))/(a*g(s)-b). The common simultaneous interval event covers every u so no independent data selection claim is needed. The exact rational values in CHECKS.json give the following conservatively rounded percentage upper bounds (round up):
    s       4³ PM       6³ PM
    .50      44.86%      53.72%
    .60      22.51%      29.61%
    .65      16.06%      21.79%
The unshifted .60 bounds are 24.2895% and 35.6069% (approximately). These are bounds on single-step P spectral mass of PM in each fixed box at beta=2.299188, not the gap, not a bound for the entire two-column table, and not a uniform physical-threshold result. They are distinct from the previous weak-reader rank-one-compatible event. The previous true finite-box spectral caps used in the archive's thermal budgets remain as inherited hypotheses, not new results; if stronger for a particular interval they take precedence. The three archived Gram combinations cannot reconstruct arbitrary higher-degree localizers; actual raw lag records and additional lengths are required. This arithmetic re-use demonstrates a different valid use of an existing hard-source norm.

## COL-52 — Signed margin variance split; spend multiple worlds only when needed

For real frozen directional coefficient w and a legitimate central-only field, use COL-50 on the actual stationary two-sided path. Write W_i for one arm's filtered endpoint readout and B_i for that arm's synthetic score times the frozen field coefficient (S^- or S^+ times R in the previous notation). Conditional on the full X, two genuine opposite arms are iid in (W,B), with means (mu,nu)=(F(X),Y_V(X)R). In this section B_i is a scalar score, not the physical certificate. More iid arms may be generated from the correct conditional law when justified. Independence within each arm is NOT required; the entire arm including its filter times and nearest link is the sample. On finite periodic circles, conditioning on the central slice alone does not give these worlds; must use matching vacuum or pay the finite-circle error, not pretend branches are iid.

The signed scalar directional margin Bp-rho Gp has conditional kernel
    k_rho((W_i,B_i),(W_j,B_j))
      =(1-rho) W_i W_j-(W_i-B_i)(W_j-B_j)
                           -(B_i-B_j)^2/(4b).
Reason: synthetic score difference equals twice the actual odd current for two opposite arms; COL-50's exact loss has current-square penalty 1/b. Therefore the integrated expectation of this symmetric kernel is the physical lower witness minus rho times Gp on that direction. Its conditional mean is
    theta(X)=(1-rho)mu²-(mu-nu)²-Var(B|X)/(2b).
This identity also holds for an independent conditional pair of one-arm worlds, not as a new reduced physical score cost: keep the original complete-score proof unchanged. The full matrix estimator uses Hermitian bilinear products and fixed coefficient matrix R, or use polarization; no coordinatewise clipping or pointwise PSD assertion.

Let z=(W,B), m0=E[z|X], Sigma=Cov(z|X), A=[[-rho,1],[1,-1+1/(2b)]]. Then
    k(z,z')=z^T A z'-(B²+B'²)/(4b),
    h1(z)=(z-m0)^T A m0-(B²-E[B²|X])/(4b),
    h2(z,z')=(z-m0)^T A(z'-m0).
They give exact Hoeffding decomposition k=theta+h1+h1'+h2; h1 is centered and h2 conditionally degenerate in each argument. With n>=2 actual independent conditional arms, average all unordered distinct pairs (do not include diagonal pairs). Its conditional variance is
    Var(U_n|X)=4 Var(h1|X)/n
            +2 tr(A Sigma A Sigma)/[n(n-1)].
Proof: expansion, conditional orthogonality, counting the identical unordered pairs in the degenerate term. The trace is nonnegative (squared Hilbert--Schmidt norm of Sigma^(1/2) A Sigma^(1/2)). Conditional finite fourth moment of B and second moment of W suffice; for integrated variance need the corresponding integrability. The n=2 case is exactly the single-path margin kernel. The old PINNED-KRYLOV scalar U-stat formula for a squared conditional mean is a special case of the same Hoeffding mechanism, not claimed as new. This is the specialization to the signed complete physical certificate, preserving covariance of arm source and score and the b-regularized noise term.

Total variance is Var_X(theta)+E Var(U_n|X). Only the inner degenerate component gets the n^-2 rate. The first-order component may dominate and the outer component does not decrease when adding arms at the same parent. A parent-dependent n(X) chosen by a frozen rule before its independent validation arms is valid; stopping on the same noisy arm observations is not justified. With independent pilot choose whether to increase parent paths or inner worlds by estimating the three components and actual costs; no independence of overlapping raw windows or uniform sampling cost asserted. n=2 is preferred initially. This is not a proof of exponential noise reduction in Wilson; even plateau polynomial signed contact coefficients can have very large conditional variance. The exact cost diagnostic discriminates the failure modes.

## COL-53 — Full-spectrum counterpart without source coverage or an unknown Perron energy scalar

Let T be the true unnormalized positive compact physical Wilson transfer, with simple top eigenvalue t0>0, positive trace-class power T^b (choose b adequately large). Denote ordinary physical partition trace Z_b=Tr T^b. Define density operator A=T^b/Z_b on the actual physical Hilbert space, eigenvalues p0>=p1>=...>=0 with sum 1. Its purity q=Tr A²=Z_(2b)/Z_b² satisfies q<=p0 (sum p_i²<=p0 sum p_i), also p0<=sqrt(q). Neither bound needs a prior gap. Let B=exterior-square(A), the restriction of A tensor A to the antisymmetric Hilbert subspace. This is an ordinary operator construction on two copies of the SAME physical space; no replacement by gauge-field exterior variables. Its eigenvalues are x_(ij)=p_i p_j, i<j. Hence
    Tr B=(1-q)/2<=1/2,
    T_k=Tr B^k=1/2[(Z_(bk)/Z_b^k)^2-Z_(2bk)/Z_b^(2k)], k>=1.
This is the exact antisymmetrizer trace identity, no unknown t0. The largest B eigenvalue p0 p1 (if there is a nonvacuum positive eigenvalue) detects the least nonvacuum excitation irrespective of a chosen source. For Q=P^b=(T/t0)^b, lambda_1(Q)=p1/p0. Thus
    p0 p1=p0² lambda_1(Q)>=q² lambda_1(Q),
    lambda_1(Q)^k <= T_k/q^(2k).
One may replace q by any independently lower-bounded p0, e.g. Tr A^(j+1)/Tr A^j. The k=1 bound is the earlier COL-20 purity-defect upper on excited weight applied to the endpoint; no novelty claim for it. First test this simple bound and p1/p0<=(1-q)/q before expensive polynomial filtering. These exact comparisons are finite-box, all physical sectors (only if T is the full physical transfer, not a neutral-sector trace).

Suppose q>=q_*>0 independently certified at the same b. To rule out physical energy <=E, put s=q_*² exp(-ab E) (or a smaller known positive threshold). Such an eigenvalue would force an eigenvalue x>=s in B. All B eigenvalues are <=1/4, so if s>1/4 the contradiction is immediate. Otherwise apply COL-51 scalar localizer with spectral measure
    mu(dx)=Tr[B E_B(dx)], total mass T_1<=1/2.
This measure weights each eigenvalue by x, guaranteeing a weight >=s for any eigenvalue at least s. If p_m is as in COL-51 with 0<r<s, c=(s-r)p_m(s)^2, l=r p_m(r)^2, and a rigorously verified signed trace upper
    Tr[B(B-r)p_m(B)^2]<=epsilon,
then mu([s,1]) <=(epsilon+l T_1)/(c+l). Thus a strict certificate
    (epsilon+l/2)/(c+l)<s
excludes the entire finite-box excited interval <=E. Or use the positive norm upper Tr[B p_m(B)^2]<s p_m(s)^2, or simple T_k<s^k. All are observable finite linear combinations of the normalized partition-trace powers above. This gives a shared low-spectrum detector for the finite-source and full-trace sides, without the full microscopic trace entropy factor of COL-20 at the price of the actual purity lower. No claim this is cheaper in every regime: difference of two thermal trace quantities can be small, signed polynomial coefficients costly, and q_* can tend to zero in large physical volume, making s tiny. A lower bound at fixed physical thickness, normalized trace ratios and their error budgets are genuine new inputs, not implied by normalization. Do not use unprojected raw temporal trace or assume the same q in omitted sectors. A naive polynomial vanishing at vacuum eigenvalue 1 also vanishes near 1 and cannot uniformly detect arbitrarily soft excitations; the antisymmetric construction removes the vacuum-vacuum sector without killing the vacuum-excited pair, but still needs actual purity. No new full-trace measurements.

## Executed validation and scope

Final check.mjs: 4312 rational/integer assertions passed. Includes exact polynomial coefficient/binomial comparisons, full signed spectral matrix localizers, exact exterior-square traces and finite counting thresholds, conditional signed margin Hoeffding variance by explicit enumeration, finite moment ambiguity, and exact rational arithmetic on outward-rounded archived zero-mode-strip Gram endpoints. Numerical displays of bounds come from rational values (percent upper rounded upward). No actual new Wilson chains, independent external proof review, Lean, private model distillation or claim of a proven uniform physical gap. The analytic derivations are separate from finite tests. See ROUND-REVIEW.md and CODEX-HANDOFF.md.

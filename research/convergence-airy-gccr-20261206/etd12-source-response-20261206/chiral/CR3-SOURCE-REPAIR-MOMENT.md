# CR3 — A physical-block repair moment with arbitrary positive exterior sources

Evidence: PROVED-DRAFT for the finite inequality; CONDITIONAL for a proposed marked residual being dominated by this support. No class-affinity or mass-gap closure is claimed.

## 1. Trigger and primary-method return

CR3-TRIGGER.json was written before the new search. The search located Faria da Veiga–O'Carroll, arXiv:1903.09829v2, and Chatterjee arXiv:1602.01222v6. We read section III, the lower-bound construction and proof of Lemma 1: a positive Wilson integral is bounded from below by restricting retained links to small Haar neighborhoods, with a quadratic plaquette estimate. Its free-boundary normalized-free-energy theorem is not applied to arbitrary sources. We redo the elementary SU(2) argument directly with arbitrary fixed exterior, canonical twists, and the actual source denominator. We additionally read Chatterjee sections 7–8, including the small-ball proof and the exact normalized action-moment argument. The resulting repair exponential moment is new relative to ETD11's unweighted local-stochastic R9 and AS3's rough-density event.

## 2. Actual block and source scope

Let V be a rectangular four-dimensional block/cylinder of fixed physical dimensions. Integrate E private SU(2) links with normalized product Haar measure. Keep an arbitrary exterior record b and a finite center label h. Retain every original Wilson plaquette involving the block, including boundary faces; do not replace the action or the exterior weights. Write

    W_p(U,b,h)=(-1)^{t(h)_p} (1/2) Re Tr U_p,
    A_h(U,b)=sum_{p in P} (1-W_p),
    Z_h(b)=integral exp(-beta A_h(U,b)) dU.

Here P also denotes the number of these faces; P_b bounds the faces not composed entirely of private links. A canonical representative for each retained center label has at most T_* twisted fully-private faces. beta >= 1. All outside plaquette weights and center priors are left in their original positive exterior measure. An arbitrary nonnegative integrable source H(b,h), including original Perron endpoint factors, is allowed. H must not reveal or constrain the private links being integrated.

Define corrected negative faces e_p=1_{W_p<0}. Let D be the chosen fixed relative syndrome map on the block face vector space. Take r(e) to be a measurable, deterministically tie-broken minimum-cardinality cochain satisfying D r=D e, minimizing over all cohomology classes. The competitor e is admissible. Set U_rep=supp(e) union supp(r). Then, pointwise,

    |r| <= |e|,
    |U_rep| <= 2|e| <= 2 A_h.

The same statement holds for any specified repair map with |r|<=|e|. It does NOT follow for the restriction of a globally minimizing repair to V; see the exact counterexample below. The source and repair map are fixed during interpolation, as required by CR2.

## 3. Explicit actual denominator

For each private link restrict its SU(2) angle to 0<=theta<=beta^(-1/2). Normalized Haar measure gives

    cap_mass = (2/pi) integral_0^(beta^(-1/2)) sin^2(theta) dtheta
             >= (6 pi)^(-1) beta^(-3/2),

using sin(theta)>=theta/2 on [0,1]. For a fully-private untwisted face, the bi-invariant group distance and 1-cos x<=x^2/2 give 1-W_p<=8/beta. Boundary and twisted faces each cost at most 2. Therefore, uniformly in b and h,

    A_h <= 2(P_b+T_*)+8P/beta   on the cap product,
    Z_h(b) >= exp(-C_beta),
    C_beta = 2 beta(P_b+T_*) + 8P
             + E[log(6 pi)+(3/2)log beta].

This is a lower bound for the actual conditional partition function. The cap set is only a proof device; the physical measure remains unrestricted. No source lower bound, upper bound, or source independence between different exterior components is assumed.

## 4. Source-uniform exponential repair budget

Let X=t |U_rep| with 0<=2t<=beta and gamma=2t/beta. Under the ACTUAL conditional Wilson law,

    E_{b,h} exp(beta A_h) = 1/Z_h(b) <= exp(C_beta).

This identity uses normalized product Haar measure and retains the actual denominator. Since X<=gamma beta A_h, Jensen's inequality for the concave function y -> y^gamma yields

    E_{b,h} exp(X)
      <= E_{b,h} [exp(beta A_h)]^gamma
      <= [E_{b,h} exp(beta A_h)]^gamma
      <= exp(2t C_beta/beta).

Thus, with kappa=2t C_beta/beta,

    log E_{b,h} exp(X) <= kappa.                       (CR3.1)

For gamma=0 or 1 the same conclusion holds directly. No interpolation of the repair map or source, and no all-set stochastic assertion, is used in this step. This argument also follows the normalized action-moment identity read in Chatterjee arXiv:1602.01222v6, Theorem 8.1, after independently proving the source-compatible boundary/twist denominator above.

The bound is uniform in b,h, so it survives integrating them with their ORIGINAL weights and any allowed H(b,h). It also survives any positive reweighting of the input center labels. This is a source-uniform bound for this physically integrated block, proved without assuming the R1 specified-set envelope under a tilted source.

If a signed, genuinely matched marked residual R on the original full configuration satisfies |R|<=X, then for every allowed source and every fixed input class s,

    |log E_{H,s} exp(R)| <= kappa,
    D(mu_{H,s} || exp(R)mu_{H,s}/E_{H,s}exp(R)) <= 2 kappa,
    TV <= sqrt(kappa).                               (CR3.2)

The lower logarithmic bound follows from Jensen and E X<=kappa; the upper one from (CR3.1). Let Z_s^R and Z_s^0 be the actual class partition functions with the SAME source, outside weights, canonical center representative, and private integration. Then

    |log[(Z_+^R/Z_-^R)/(Z_+^0/Z_-^0)]| <= 2 kappa.   (CR3.3)

All normalizers are kept. This is a comparison between two actual matched weights, not a declaration that either pair of class weights is balanced. It holds for fixed input center sectors or unions of them. Conditioning on a decoded PRIVATE class can destroy the cap lower bound and requires a separately paid denominator; CR2 alone does not supply that payment.

## 5. Physical scaling and the explicit remaining exponent gap

For a fixed physical thick block under refinement,

    E,P=O(a^-4), P_b=O(a^-3), T_*=O(a^-2),
    beta proportional log(1/a).

If t=O(a^4 beta^k), the bound is

    kappa = O(a beta^k + a^2 beta^k + beta^(k-1) log beta).

Hence kappa -> 0 for k<1, including t=O(a^4). This closes a nonempty source-uniform payment window without an all-set source envelope. It does not close the root TC1 candidate t=O(a^4 beta^4): the displayed bound there grows as O(beta^3 log beta). That remaining gap is a quantitative target, not a suppressed logarithm.

The improvement is specifically the conversion of corrected Wilson action into minimum-repair SUPPORT and then an exponential marked moment. AS3's absolute plaquette roughness 1-|w| alone would not detect corrected negative faces near -1. The canonical-twist action cost above pays this distinction explicitly. Many microscopic defects remain possible; only their weighted residual is small.

## 6. Verifier guards

1. Localizing a global repair is invalid without another argument. With syndrome matrix D=(1,1), error e=(0,1), and tie-break choosing r=(1,0), the repair occupies the first one-face block although that block contains no error. Thus |r intersect V|<=|e intersect V| is false even for a true global minimum. Use a genuinely relative block repair or supply a boundary repair cost.
2. If H depends on private links, the uniform cap denominator need not hold. In particular, a source can concentrate on an interior defect set. The theorem's arbitrary-source quantifier is for the actual exterior/endpoint sigma-field, not for the full microscopic q record.
3. R must be an actual log-density residual, including all matching scalar and normalization terms. A fourth single-star coefficient is not by itself an identity for the whole R. Coupled stars and moving repair/classes remain paid separately.
4. A boundary slab of one lattice spacing has P_b/P=O(1); the physical-thickness scaling is essential.
5. The same proof works for U(1) with its one-dimensional Haar cap and changed constants. Thus this is a UV comparison payment, not a group-specific infrared balance theorem. P1 physical class balance, P2 and P3 stay OPEN.

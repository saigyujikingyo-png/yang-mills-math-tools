# R10 — actual seam deletion, conditional information and private-overlap compensation

2026-12-07; baseline f9e888ab0687965b25f1b01fd4976a2c72aab90d. Gate P1-COARSE-FORCED-LABEL-OVERLAP. PROVED-DRAFT finite-measure identities and exact countercontrols; not a claim that the actual four-dimensional observed Fisher information is small. This is one new ETD return; the preliminary intake and later review are not additional cycles.

## Obstacle and public-source return

Neon's report infers observed Fisher divergence from a deleted-seam microscopic variance and partition-function trough. The missing step is a lower bound on the projection of the score onto the retained observation. SciSpace discovery led to Delattre–Kuhn, arXiv:1909.06094v2 (6 February 2023), §3.1 Proposition 3.1 and its Fisher-identity explanation (PDF pp.3–4), and Louis (1982), original §3.1 equations (3.1)–(3.3) in indexed primary PDF text. The former's PDF was opened directly; the latter's whole PDF did not open, so only the indexed original passage is credited as read. Mechanism: differentiate the true marginal, not a surrogate, and keep conditional score variance. We prove the finite statements below directly. No EM estimator theorem or asymptotic numerical guarantee is imported.

Primary links: https://arxiv.org/pdf/1909.06094 ; https://markirwin.net/stat221/Refs/louis1982.pdf#page=3 ; https://doi.org/10.1111/j.2517-6161.1982.tb01203.x . The existing public three-lab cards are reused for actual-channel versus allocation-profile distinction (OpenAI Family119), statement/proof separation (Anthropic formal-math) and explicit generator/verifier/reviser provenance (DeepMind Aletheia), not as gauge dynamics.

## 1. Freeze the actual law and normalization

Let nu be a probability law on a finite or compact original configuration space, with a bounded real seam observable S. For Wilson, nu is the actual law with the selected plaquette terms deleted, INCLUDING all other interactions, common endpoint/source factors, k weights and Haar integration. Let Y be a fixed observation or fixed Markov channel independent of the interpolation parameter. It must retain the same meaning in both sectors. Define

    M(s)=E_nu exp(s S),    mu_s=exp(s S) nu/M(s),   -beta<=s<=beta.

Every positive finite Wilson integral satisfies differentiation under the integral at fixed cutoff. Uniform limits need separate bounds. The canonical bare path is s(t)=beta(1-2t), not a newly chosen geodesic.

The normalized score is s'(t)(S-E_mu_s S). Differentiating the marginal gives

    score_Y(t)=s'(t)[E_mu_s(S|Y)-E_mu_s S],
    I_Y(t)=s'(t)^2 Var_mu_s(E_mu_s(S|Y)),
    I_full(t)-I_Y(t)=s'(t)^2 E_mu_s Var_mu_s(S|Y) >= 0.       (R10.1)

This proves I_Y<=I_full, NOT a lower bound. Even a divergent microscopic variance does not give divergence of the projected variance. A lower conclusion would require, for example, a proved positive retained fraction Var(E(S|Y))/Var(S) on the actual path, and pointwise divergence at one t alone would still not imply divergent integrated length.

Use the square-root-density convention

    L_Y=(1/2) int_0^1 sqrt(I_Y(t)) dt.

The endpoint Hellinger angular distance theta_Y=acos H_Y is in [0,pi/2] and theta_Y<=L_Y. Thus L_Y<L_*<pi/2 is a sufficient certificate H_Y>=cos L_*, not a necessary condition for good endpoint overlap. A path can make a long excursion and return to the same marginal.

## 2. Exact private compensation for a deleted-seam barrier

Disintegrate with respect to nu's ACTUAL observation marginal and define

    m_s(y)=E_nu[exp(s S)|Y=y],
    C_beta(y)=sqrt(m_beta(y)m_-beta(y)) >= 1.

The lower bound is conditional Cauchy–Schwarz. The normalized full and observed endpoint affinities are exactly

    H_full = 1/sqrt(M(beta)M(-beta)),
    H_Y = H_full E_nu,Y C_beta(Y).                           (R10.2)

Proof: endpoint marginal densities relative to nu_Y are m_±beta/M(±beta). Their square root product integrates to the formula. Cauchy–Schwarz on the y integral also gives E C_beta<=sqrt(M(beta)M(-beta)); hence H_full<=H_Y<=1.

For unnormalized original sector masses Z_±=Z_cut M(±beta), the COMMON-MIXTURE affinity is

    A_Y = [2 Z_cut/(Z_++Z_-)] E_nu,Y C_beta(Y)
        = sech((log Z_+-log Z_-)/2) H_Y.                    (R10.3)

Formula (R10.3) assumes the endpoint weights are exactly w_cut exp(±beta S). With additional positive external class weights pi_±, retain them explicitly:

    A_Y^(pi) = [2 sqrt(pi_+ pi_-) Z_cut/(pi_+ Z_+ + pi_- Z_-)] E_nu,Y C_beta(Y)
             = sech((log(pi_+ Z_+)-log(pi_- Z_-))/2) H_Y.  (R10.3p)

In particular, replacing only the denominator masses in the first line of (R10.3) would omit sqrt(pi_+ pi_-). A small Z_cut/sqrt(Z_+Z_-) controls full-information overlap. It does not control H_Y from above: genuine private integration may provide a large compensating conditional moment. Whether it does is exactly a remaining actual-law problem. Conversely even H_Y=1 cannot rescue a vanishing class-prior factor. This explicit prior correction was requested by the separate R10 scoped reviewer and applied before publication.

This is a constructive measurement interface: a proposed coarse observation must pay BOTH the sector prior and the conditional compensation in (R10.2). A raw partition trough or an unconditioned microscopic variance is not an estimator for either. The identity does not assume independent plaquettes and is valid on the original law, not only in a toy model.

## 3. An exact positive countercontrol with a nontrivial coarse observation

Take 2n independent signs under uniform nu, S=sum_i sigma_i, and observe pair products Y_j=sigma_(2j-1)sigma_(2j), j=1,...,n. These are a finite latent-information test, NOT a substitute for the Wilson law. The actual exponential family has

    M(s)=cosh(s)^(2n),  H_full=sech(beta)^(2n).

Each observed sign has mean v(s)=tanh(s)^2. Hence mu_beta^Y=mu_-beta^Y EXACTLY, H_Y=A_Y=1, and the two priors coincide. At the midpoint,

    I_Y(1/2)=0,   I_full(1/2)=8 beta^2 n.

Yet the entire observed path need not be short. Its Fisher information with parameter s and square-root length are

    I_Y,s = n [v'(s)]^2/[1-v(s)^2],
    L_Y = sqrt(n) arcsin(tanh(beta)^2).                     (R10.4)

Derivation: the product Bernoulli Fisher information adds; along either half-path v is monotone. Integrating (1/2)sqrt(n)|dv|/sqrt(1-v^2) on both halves gives (R10.4). For n>1, L_Y tends to sqrt(n)pi/2 despite identical endpoints. Taking Y constant gives L_Y=0 with the same vanishing H_full. Thus neither midpoint score divergence nor midpoint score vanishing determines a short observed path, and endpoint overlap alone does not certify the originally chosen interpolation.

## 4. Removing one plaquette term does not free its plaquette variable

On a single Z2 gauge cube with Haar link signs, the six face signs satisfy product p_i=1. Every allowed assignment has the same number of link preimages. Delete the sixth face action and retain beta sum_(i=1)^5 p_i. The first five face signs are independent biased signs after gauge integration, but the deleted face remains p_6=product_(i=1)^5 p_i. Exactly,

    E p_6=tanh(beta)^5,   Var(p_6)=1-tanh(beta)^10 ->0.

This is an exact constrained-plaquette counterexample to the inference 'its action coefficient vanishes, therefore its variance has a nonvanishing order-one lower scale'. It does not determine the SU2 torus's actual midpoint variance. In an SU2 lattice a link of a deleted face still appears in the retained adjacent plaquettes and has a nonuniform conditional Haar density whenever their staple sum is nonzero. Removing the selected terms is an exact action statement; literal independent-face decoupling is not.

## 5. A useful numerical-probe specification

For the same actual interpolation and fixed observation, estimate three quantities separately:

1. the full centered score variance;
2. Var(E(score|Y)), using a valid conditional sampler/regression with independently checked bias;
3. the missing conditional variance and the residual of (R10.1).

Also record log Z_+-log Z_- and the conditional moment compensation in (R10.2), if accessible. Report the integrated path length with quadrature and sampling error rather than classifying from a single midpoint. Gauge-smearing/APE can define an observation, but running a fresh Wilson action at an assigned beta_eff is not its exact pushed-forward law. Rare source classes and all required center backgrounds must remain in the experiment. No such production MC was executed in this cycle.

## 6. Disposition

Accept Neon's warning about an uncontrolled bare seam and the need for a physical-scale action/response ledger. Reject the claimed implication to I_Y divergence unless the actual conditional-score projection is controlled. Do not declare a universal obstruction or a solved local screening theorem. P1 remains OPEN; (R10.2) gives a precise source-preserving quantity to attack instead of the unprojected midpoint peak.

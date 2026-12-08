# Independent scoped audit of JR4 and JR5

Reviewer: `/root/physical_transfer34`. Author: `/root`. Date: 2026-12-08. Same-model cross-agent mathematical review and actual replay, not external-model, human or Lean validation. No new ETD event.

**Verdict: no mathematical blocker found in the stated conditional-law claims.** The source and physical-spectrum restrictions are essential and are retained. Neither result refutes a physical mass gap.

## JR4: exact radial law and coefficients

For independent probability-Haar u,v in S3, rotational invariance gives r=u dot v density (2/pi)sqrt(1-r^2). At fixed r, u+v and u-v are perpendicular with lengths sqrt(2+2r), sqrt(2-2r). Their normalized directions are a uniform w in S3 and a uniform z in S2 inside w-perp. Thus the five-plus-five coherent staple field couples only to w, with h=5 beta sqrt(2+2r); the z direction remains uniform. Integrating w produces exactly the F0 factor in JR4 (1). The source amplitude (1+r)^L contributes (1+r)^(2L), not (1+r)^L. All eleven faces remain in the displayed density.

At t=1-r near zero, the density is t^(1/2) times a positive analytic fixed-beta prefactor times (1-t/2)^(2L). The substitution s=-2 log(1-t/2) has t=s+O(s^2), giving the Gamma(3/2) endpoint scale. Hence E t=3/(2L)+O_beta(L^-2). The remainder is fixed-beta, and I confirmed that the text does not silently claim a uniform joint beta,L expansion.

The transverse spherical moment under field h is a(h)=I2(h)/(h I1(h)), with a(0)=1/4. Conditional z moments are E(z_1^2|w)=(1-w_1^2)/3 and E(z_1|w)=0. Consequently the variance and covariance are respectively

    E[(1+r)a(h)/2 + (1-r)(1-a(h))/6],
    E[(1+r)a(h)/2 - (1-r)(1-a(h))/6].

Their difference is E[(1-r)(1-a(h))/3]. Since the variance tends to a_beta=a(10 beta)>0, the normalized correlation defect is precisely

    (1-a_beta)/(2 a_beta L)+O_beta(L^-2).

The two gradient contributions each equal L^2(1+r)^(2L-2)(1-r^2). Dividing by the actual source norm and summing both variables gives 2L^2 E[(1-r)/(1+r)], with leading term 3L/2. The factor of two and the normalization are correct. Test correlation tends to one and maximal correlation is bounded above by one, proving the stated q limit.

## JR5: common component and quantitative positive bridge

Both bump products have strictly positive limiting norms under the actual rescaled coherent Gaussian, whose precision is [[6I,-I],[-I,6I]]. The coherent specialization of JR3's exact global action-loss identity supplies domination. The radii beta(1-n dot u) converge in the chart to |x|^2/2. Positive Gaussian density on the two nonempty product annuli gives constants c,c_+,c_->0 and the normalizer bounds claimed in (3).

The zero-bridge source has two disjoint product components with a common label measurable from either link. Both carry positive mass; their normalized indicator is an explicit unit-variance common function. This proves q=1 directly.

The relative density is at most 1/c, so entropy <=log(1/c). With R=max(I_+ union I_-) and M=max(||eta_+'||_infinity,||eta_-'||_infinity), disjointness of the bump supports gives the pointwise bound

    |grad_u F|^2+|grad_v F|^2 <=4 beta R M^2.

Thus C_eta=4 R M^2/c is one valid thermal energy constant. No unscaled energy bound uniform in beta is implied.

For F_epsilon=F+epsilon, 0<epsilon<=1, Z_epsilon>=c and Z_epsilon<=4. On each positive bump component the probability is at least c_+/4 or c_-/4. For the ternary test g in the proof, this implies

    Var(g)>=4 (c_+/4)(c_-/4)=c_+c_-/4.

Where F is positive the test difference is zero. Where it can differ, F=0 and the exact unnormalized density is epsilon^2 times the original law. Consequently

    E(g(u)-g(v))^2 <=4 epsilon^2/c,
    1-q <=1-Corr(g(u),g(v))
         <=8 epsilon^2/(c c_+c_-).

This verifies the quadratic bridge coefficient and the required uniform variance lower bound. The perturbed entropy is <=log(4/c), and its normalized energy has the same bound as above. At each fixed beta,epsilon>0 the actual half-density kernel is continuous and strictly positive on a compact product; its leading singular value is simple and the remaining norm is strictly below one. This strictness is consistent with the family having no uniform reserve.

## Replay and numerical boundaries

The unchanged author script was actually replayed at 23:22:50–23:22:52 UTC. Exit 0, PASS JSON, empty stderr. Script SHA256 before and after:

`8b312343cbacc28e763b67cd586cc2a45c42fe10e0ee4c64c61f884db28a5761`

The detailed output was byte-identical to the author's prior result, SHA256:

`d039bdd1f012594386b59d7fc7d684553cf414cd39a0872c6bf783b0d52807df`

See `JR-REPLAY.json`, `JR-REPLAY.stdout`, `JR-REPLAY.stderr`, and the preserved `JR-CHECKS.json` snapshot. Counts: 6,000 coercivity configurations, 12 axial spectra, four message cases, 16 Christoffel cases, 12 degree-growth cases, 12 smooth-source cases.

The numerical integral formulas were checked: JR5's angular integration gives sinh(k)/k, its radial exponent is -6(x+y)+xy/beta, and its thermal gradient metric is 2x-x^2/beta. The JR4 program caps its endpoint variable at min(2L,100); JR5 caps each thermal radius at min(2beta,10). These are floating truncated diagnostics, with no certified quadrature or omitted-tail intervals. The analytic proofs do not rely on those cutoffs. This scope note was sent to the author.


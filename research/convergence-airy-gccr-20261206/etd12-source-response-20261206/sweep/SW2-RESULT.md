# SW2 — spectral mass, not algebraic rank; the actual magnetic price

## Trigger and source return

SW1 left open whether the many neutral interface states carry negligible weight. The new source return is Halko–Martinsson–Tropp, arXiv:0909.4061v2, full text, §§1.3.1, 3 and 10.2: low-rank error is determined by discarded singular values, not the abstract count of basis directions. NIST DLMF 10.25.2 gives the positive Bessel series; 10.40.1 gives its fixed-order large-argument expansion. The estimates below are proved directly, not borrowed from a numerical claim in either source.

## SW2.1 — exact weighted Wilson electric interface budget

Use the M disjoint neutral loops and Haar-orthonormal Phi_epsilon from SW1. Put c=I_2(beta)/I_1(beta), r=c^4. For the actual Wilson electric convolution (no magnetic factor silently included), its compression B to this subspace is diagonal with eigenvalues

    r^{|epsilon|}, epsilon in {0,1}^M.

For b electric steps replace r by r^b. Thus exactly

    tr B = (1+r)^M,
    ||B||_HS^2 = (1+r^2)^M,
    (tr B)^2 / tr(B^2) = [(1+r)^2/(1+r^2)]^M.

If a rank-R approximation X has relative Hilbert–Schmidt error at most epsilon, then

    R >= (1-epsilon^2)(1+r^2)^M.                        (SW2.1)

Proof: an R-dimensional range captures at most the sum of the R largest squared singular values. Each is at most 1. The residual squared norm is at least (1+r^2)^M-R. This elementary projection argument also applies to a nondiagonal X, so retaining a clever basis cannot evade it. In fact the exact singular-value tail is the binomially weighted tail of r^{2k} with multiplicities binomial(M,k).

As beta grows, c=1-3/(2 beta)+O(beta^-2), so r=1-6/beta+O(beta^-2). Consequently log[(1+r^2)^M]=M log 2 -6M/beta+O(M/beta^2). This quantifies why low **local** spin does not imply low weighted rank for one microscopic electric step. It is not a physical-thickness no-go: for b growing with beta or 1/a the free electric bound changes; the actual Wilson T^b contains noncommuting magnetic interleaving.

## SW2.2 — paid transfer to the actual magnetic operator

Let T=M K M on the gauge-invariant neutral Hilbert space, with 0<m<=M(U)<=M_*<infinity. Write omega=log(M_*/m). The source/magnetic factors are retained. For compact singular values,

    s_j(T) >= m^2 s_j(K),       ||T|| <= M_*^2 ||K|| = M_*^2.

One proof is to use K=M^-1 T M^-1 and the variational characterization of approximation numbers. Compression cannot increase singular values of positive K, so s_j(K)>=s_j(B) for j<=2^M. Therefore every rank-R X obeys

    ||T/||T|| - X||_HS^2
      >= exp(-4 omega) [(1+r^2)^M-R]_+.               (SW2.2)

For ordinary Wilson magnetic multiplication M(U)=exp[(beta/2) sum_p w_p(U)], w_p=tr(U_p)/2, one only has the unconditioned price omega<=beta P_s. Source multipliers contribute their own essential log oscillation; if the source is unbounded or vanishes no finite global omega is automatic. The coarse lower bound exp(-4 beta P_s) can make SW2.2 useless. This is the exact point where the electric calculation cannot be promoted to a source-weighted physical Wilson claim.

## Adversarial result and revision

Finite-dimensional topology supplies neither the singular-value tail nor a useful magnetic/source oscillation. Conversely SW2.2 does not refute physical coarse compression: its comparison price may collapse, and T^b is not K^b. The next constructive route is a pointwise-positive finite polynomial approximation to each actual Wilson plaquette factor with a **relative** all-spin remainder. Such an approximation would survive arbitrary nonnegative source weighting and both center sectors, so it can certify the true coarse overlap without deleting the common scalar. Fixed sharp Peter–Weyl truncation does not supply that positivity automatically.

Status: `PROVED-DRAFT`, finite operator estimates, physical gate OPEN.

## Sources

- https://arxiv.org/html/0909.4061v2
- https://dlmf.nist.gov/10.25.E2
- https://dlmf.nist.gov/10.40.E1

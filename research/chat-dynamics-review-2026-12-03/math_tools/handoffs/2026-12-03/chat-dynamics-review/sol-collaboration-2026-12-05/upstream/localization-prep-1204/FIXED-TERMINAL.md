# PRE-01 — Fix the terminal augmentation; pay local variance with the original physical loss

2026-12-04. Preparatory analytic tool for COL-23. Original [Gaussian seam](../gaussian-seam-1750/GAUSSIAN-SEAM.md) and [collective susceptibility](../gaussian-seam-1750/COLLECTIVE-SUSCEPTIBILITY.md), ordinary finite-space physical Wilson Perron vacuum. No uniform K_w bound, no claim of a mass-gap proof. The earlier sufficient target remains on the ledger; this is a weaker additional sufficient contract. All statements below use the same actual ordinary physical gauge restriction.

## Fixed terminal coupling (do not regenerate inconsistent posterior worlds)

Let S=X+Y, Z_t=tS+B_t, 0<=t<=beta, with B Brownian independent of the actual stationary adjacent pair and the rest of the original path. Define H to contain Z_beta, all original other-time slices, and the two sets of magnetic Q,R fields drawn conditionally on the central pair using COL-22. At beta the original residual electric coupling vanishes, so conditional on H the X,Y links are independent tilted SU(2) variables. These auxiliary fields are sampled by their original conditional laws; no new physical action.

For t<beta, Z_t=(t/beta)Z_beta plus an independent Brownian bridge term of covariance t(1-t/beta) I, independent of the full hidden path and the auxiliary draws. Thus conditional laws given (H,Z_t) equal those given H. This also gives exactly the augmentation in COL-23 at t: its additional seam can be (Z_beta-Z_t)/sqrt(beta-t). Its conditional Gaussian mean is sqrt(beta-t) S, and the total precision is beta. At the endpoints use the evident limiting convention. In particular we have a SINGLE random pair of functions
    u=E[w(X)|H], m=E[S|H].
The source-weighted decomposition is consistent at all observation strengths. It is not permissible to combine an arbitrary approximate posterior at one t with a different source law at another.

For centered unit w, put d=<w,(I-P)w>=V(beta), ell=E Var(w(X)|H). Then 0<=ell<=d by conditioning on the terminal seam. At every t,
    V(t)=ell+E Var(u|Z_t).
This is stronger than independently bounding the local conditional variance by V(t). Indeed ell is CONSTANT. The exact local covariance vector c_loc(t,z)=E[Cov(w(X),S|H)|Z_t=z] satisfies
    E||c_loc||²<=ell/4<=d/4.
Use conditional X/Y independence, block diagonal Cov(X|H)<=I/4 and Jensen. This holds for all L² physical sources, real or complex. There is no factor equal to number of links.

Let C_col(t,z)=Cov(u,m|Z_t=z), V_col(t,z)=Var(u|Z_t=z), b(t)=V(t)-ell. In the isotropic clock, H_z is the gauge-horizontal projection used in COL-23 (not the information H). Define K(t)=E[||H_z Cov(m|Z_t)H_z||op V_col]/b, or zero if b=0. This is exactly the old COL-23 quantity for this consistent augmentation. Define the sharper source-aligned rate
    k(t)=E||H_z C_col(t,Z_t)||² / b(t) <= K(t).
Both depend on the same actual source. The total covariance is horizontal; its two summands need not individually be horizontal, so project both before applying triangle. Then
    R(t) <= [sqrt(ell)/2+sqrt(k(t) b(t))]²
          <= k(t)V(t)+sqrt(d k(t)V(t))+d/4.             (P)
The same holds with K. The original beta/4 estimate is still valid, but (P) charges local cost against d, not the earlier, larger V.

## Backward solution and an improved sufficient scale budget

For nonconstant w at fixed finite cutoff d>0 (strictly positive kernel, simple vacuum). Let J=int_0^beta k(t)dt, and reverse time v(s)=V(beta-s)/d, v(0)=1. From -V'=R and (P),
    v'(s)<=k(beta-s)v(s)+sqrt(k(beta-s)v(s))+1/4.
Set j(s)=int_0^s k(beta-r)dr and Y(s)=e^-j(s) v(s). Then
    Y'<=sqrt(k(beta-s)) e^-j(s)/2 sqrt(Y)+e^-j(s)/4.
Here e^-j(s)/2 means exp(-j(s)/2). Let M=max_[0,beta] sqrt(Y). Cauchy and the derivative of e^-j give
    int_0^beta sqrt(k(beta-s)) exp(-j(s)/2)ds<=sqrt(beta(1-e^-J))<=sqrt(beta).
Integration implies M²<=1+sqrt(beta) M+beta/4. Thus
    M <= sqrt(beta)/2+sqrt(1+beta/2),
    d >= e^-J / [sqrt(beta)/2+sqrt(1+beta/2)]²
      >= e^-J/(2+3 beta/2).                            (Q)
The bound holds with int K in place of J. If ell=0 the better exact local-free d>=e^-J applies directly. Retain the exact ell/d ratio for still sharper finite computations. For beta=0 no nontrivial electric kernel; centered P=0.

Thus even the previous K_w sufficient input can be relaxed to
    int_0^beta K_w(t)dt <= log(1/a)-log(2+3 beta/2)+C.
It yields d>=e^-C a. This is an improvement of the *required upper budget*, not a proof of it. At beta~log(1/a) the extra cost is O(log beta), not beta/4. On actual H_phys<=E0, d<=1-e^-aE0; if E0<e^-C this excludes normalized nonvacuum states. Still need the actual uniform bound, correct a units/trajectory, physical limit and full spectrum.

## A nontrivial warning

k is a source-aligned cross covariance, not merely a worst posterior eigenvalue. A uniform bound on K is sufficient and may be unnecessarily strong. PRE-04 gives a massive product countermodel where K is too large because of unrelated spectator blocks. It does not disprove the original Wilson-specific conjecture. Keep both the original target and the weaker sharp-direction contract; do not infer masslessness from failure of the stronger one. No independent analytical review or new Wilson data in this preparation.

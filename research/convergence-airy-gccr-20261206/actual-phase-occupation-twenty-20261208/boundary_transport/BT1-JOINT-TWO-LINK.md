# BT1 — Exact joint transport of an interacting Wilson domino

Status: **PROVED-DRAFT**, actual finite conditional law; collective target-class transport remains OPEN.

## Obstacle and retrieved mechanism

ASR20 RT6 proves that separately correct old-neighbour conditional maps need not transport the joint law. The missing object is the first marginal, which contains the neighbour integral. Carlier–Galichon–Santambrogio, accepted version dated 4 November 2009, pp. 1–2, define the successive conditional-quantile construction: the target conditional is evaluated at the already transported earlier coordinates. The earlier arXiv version is not used; its author archive explicitly flags an error corrected in the accepted version. Rosenblatt's 1952 publisher PDF was blocked by a verification page and was not read.

## Actual eleven-face block

Take two parallel direction-2 links whose bases differ by one direction-3 step. Exactly one Wilson plaquette contains both. The other five plaquettes incident to each link contain only that link of the pair. Freeze all other links and central labels. A frozen left/right multiplication, and when necessary reversal, of the second link brings the shared term to c u·v, with c=beta>0 and u,v in S^3. All eleven original plaquettes then give exactly

    p(u,v) = exp[c u·v+a·u+b·v] / Z(a,b,c),
    |a|,|b| <= 5 beta.

Each component of a and b is the sum of the five actual corrected staples. Nothing has been discarded. A source depending on u or v must be included in this joint density; the explicit Bessel formula below is asserted only when the source is exterior to the block. Such a source and every exterior cap remain in the frozen outer density. A cap depending on a selected link likewise changes its joint conditional; the explicit eleven-face Bessel theorem does not apply to that capped conditional without further work. The transformation of v is Haar preserving and all quaternion vectors transform under the same SO(4) action induced by the endpoint gauge transformations.

Write F0(h)=2 I1(h)/h, F0(0)=1. Exact integration gives

    Z = integral exp(a·u) F0(|b+c u|) du,
    p^u(u) = exp(a·u) F0(|b+c u|) / Z,
    p(v|u) = exp[(b+c u)·v] / F0(|b+c u|).

This F0 message is indispensable.

## Explicit positive marginal coordinates

Suppose b is nonzero. Let n=b/|b|, a_parallel=a·n, and k=|a-a_parallel n|. For k>0 set e=(a-a_parallel n)/k. Write

    u=x n+sqrt(1-x^2) omega,   omega in S^2(n-perp),
    omega=y e+sqrt(1-y^2) zeta, zeta in S^1(n,e)-perp.

Normalized Haar has x density (2/pi)sqrt(1-x^2), y density 1/2, and uniform zeta. Therefore the true x density is proportional to

    sqrt(1-x^2) exp(a_parallel x)
      * F0(sqrt(|b|^2+c^2+2 c |b| x))
      * sinh(k sqrt(1-x^2))/(k sqrt(1-x^2)).

Conditional on x, y has density t exp(t y)/(2 sinh t), t=k sqrt(1-x^2), with the continuous uniform limit at t=0. Its CDF is (exp(t y)-exp(-t))/(exp(t)-exp(-t)); zeta is uniform. Thus marginal uniformization uses one nontrivial one-dimensional CDF and one explicit conditional CDF. If b=0, the F0 message is constant and the marginal is the ordinary heatbath law with field a. If a=b=0, it is Haar.

## Covariance, degeneracies, and full Jacobian

There is no globally equivariant choice of a full frame from a zero field alone. To avoid hiding this defect, adjoin a single independent frame E in SO(4) with normalized Haar law. This is an exact positive probability extension, not gauge fixing. Complete the displayed nonzero axes by ordered Gram–Schmidt of the columns of E, skipping zero projections; correct the final sign to give positive orientation. In degenerate cases choose the missing axes from E. The exceptional zero-projection sets have Haar measure zero. This algorithm is equivariant under simultaneous Q in SO(4): E maps to QE, and all vectors to their Q images.

For parameters theta=(a,b,c), let C_theta,E be the resulting successive marginal/conditional CDF uniformization of (u,v) onto the open six-dimensional unit cube. For v use the heatbath law with the *current* field b+c u, with its frame likewise completed from E. Define

    T_theta,theta';E = C_theta',E^{-1} C_theta,E.

This is invertible almost everywhere, transports the exact joint law, and has inverse T_theta',theta;E. It first maps u using the true marginal and then maps v using the target field b'+c' u'. The frame remains unchanged in the move. On the augmented state this map is exactly SO(4)-equivariant. Integrating out the independent frame gives a covariant transport kernel on the original variables. A deterministic frame-free equivariant map is not being claimed.

With S_theta(u,v)=c u·v+a·u+b·v, its Haar Jacobian obeys

    log J_T = S_theta(u,v)-S_theta'(u',v')-log Z(theta)+log Z(theta').

Proof: the triangular CDF derivative is the exact source density in its Haar coordinates; the inverse target derivative is its reciprocal. The product telescopes to p_theta/p_theta'. No unnormalized mass disappears.

## Lifting an actual exterior involution

For disjoint domino blocks with no Wilson plaquette meeting two different blocks, and sources outside them, the actual density disintegrates as

    dmu(z,u,v) proportional exp[S0(z)] product_i exp[S_theta_i(z)(u_i,v_i)] dz du dv.

Let F be an involution of the retained variables, with known full outer Haar Jacobian J_F. Apply F and, for every block, the map from theta_i(z) to theta_i(Fz), using its retained auxiliary frame. This gives an involution on the augmented state. Its only remaining density work is

    S0(z)-S0(Fz) + sum_i [log Z(theta_i(z))-log Z(theta_i(Fz))] - log J_F(z).

All original boundary, source, cap, and class mass terms remain in S0 and the block Z factors. This identity is constructive and exact; it neither supplies an F moving the global detecting boundary nor bounds the sum of its message costs.

## Scope change

The genuine joint defect of ASR20 RT6 has been repaired for the full eleven-face conditional. The improvement is an actual block map with the correct message, updated conditional, covariance on an explicitly augmented space, and complete Jacobian. The unresolved collective gate is now an outer boundary map with controlled S0+sum log Z work.

Primary source: https://cvgmt.sns.it/media/doc/paper/1523/Knothe-Brenier-final.pdf (pp. 1–2); author version notice: https://cvgmt.sns.it/paper/1523/.

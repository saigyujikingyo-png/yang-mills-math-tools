# H2 audit: valid regular-stratum geometry, missing physical comparison

2026-12-06. Independent review of the Gemini Neon report supplied by the user.
The pasted input loses many formulas and gives no source code or raw data for
its Monte Carlo tables. Those numerical claims have not been reproduced.
This review does not certify a four-dimensional Yang--Mills mass gap.

## Verdict and evidence levels

| Claim | Finding |
|---|---|
| Lott weighted quotient curvature identity | Correct on the regular irreducible stratum, with the conventions below; includes the nonnegative fiber second-fundamental-form term as well as the horizontal O'Neill term |
| Irreducible stratum is full measure on every connected graph | Needs a cycle-rank hypothesis; false for a tree or a single independent loop |
| Orbit volume is proportional to sqrt(det Delta_ad) | Correct on the stated discrete-stabilizer stratum with a fixed gauge-algebra metric; determinant/quotient convention changes on other stabilizer strata |
| Positive quotient correction gives physical transfer contraction | Not established; Wilson/source Hessians, physical transfer comparison, and uniform scale/volume estimates are missing |
| Full horizontal 1-form spectrum equals the scalar nonzero spectrum | Incorrect as stated; the precise spectral pairing is with the exact 1-form subspace and compatible self-adjoint domains |
| Wasserstein contraction directly controls COL97 relative log-density amplitude | Incorrect without additional smoothing/derivative and boundary-influence estimates; an explicit smooth counterexample is below |
| Adjoint rigidity controls center sectors | Not by itself; adjoint transport is blind to multiplication of a holonomy by the SU(2) center |
| Numerical mean curvature/adjoint-gap platforms provide uniform coercivity | No; a mean is not a lower bound on the least horizontal eigenvalue or on source-tilted rare regions |

## 1. Correct local geometric statement

Let G=SU(2), M=G^E, and give each Lie-algebra factor the metric in which
`t_a=-i sigma_a/2` is orthonormal. Then `Ric_M=(1/2)g_M`.
For a connected graph, the gauge group G^V acts by
`U_e -> g_x U_e g_y^-1`. At an irreducible connection its stabilizer is the
diagonal center, so G^V/Z2 acts freely there. The principal quotient projection
is a Riemannian submersion on this open stratum.

For a gauge-invariant smooth action S, write

    v([U])=Vol(orbit_U),
    d mu_Q = const * exp(-S) v dvol_Q,
    V_Q = S-log v.

For a quotient tangent vector X with basic horizontal lift X_tilde, the exact
identity is

    [Ric_Q + Hess_Q V_Q](X,X)
      = (1/2)|X|^2 + Hess_M S(X_tilde,X_tilde)
        +2 ||A_Xtilde||^2 + ||T X_tilde||^2.                 (H2.1)

Here the tensor norms use the horizontal/vertical contractions in Lott's
formula; `T` denotes the fiber second fundamental form, not the physical
Wilson transfer operator.

Primary source: John Lott, *Some geometric properties of the Bakry--Emery--Ricci
tensor*, Comment. Math. Helv. 78 (2003), 865--883, equations (3.9)--(3.11),
https://math.berkeley.edu/~lott/UTUVG9H38FGF7Y09.pdf . His convention is
`Ric_BE=Ric-Hess(log phi)` for measure `phi dvol`.

Why the fiber variance vanishes in this application: the horizontal
distribution is gauge equivariant. The unique lift of X is equivariant, and
the fiber mean-curvature vector is equivariant under isometries. Thus
`X_tilde(log phi_M)-<X_tilde,N>` is gauge invariant, hence constant on a fiber.
All the remaining scalar contractions are also constant along an orbit.
The averaged identity therefore becomes the pointwise identity (H2.1).
This argument concerns paths and lifts remaining in the regular stratum.

The nonnegative geometric terms do not remove `Hess_M S`, whose negative
directions can be of order beta. They do not give a lower bound for their own
smallest eigenvalue, either. The report's interpretation of a compensation
between orbit entropy and quotient Ricci is sound as a local identity;
uniform effective convexification remains a separate hypothesis.

### Stabilizers and determinant conventions

After fixing a spanning tree, the stabilizer is the simultaneous centralizer
of the independent loop holonomies. For cycle rank at least two, generic
SU(2) holonomies have centralizer Z2 and the irreducible stratum has full Haar
measure. A tree has stabilizer SU(2); a single generic loop has stabilizer U(1).
Consequently, the report's free G^V/Z2 construction cannot be stated for an
arbitrary connected graph without qualification.

On the discrete-stabilizer stratum, the vertical Gram operator is

    D_U phi |_e = phi_x - Ad(U_e) phi_y,
    Delta_ad = D_U^* D_U,

and the orbit volume is `c sqrt(det Delta_ad)`. The fixed finite stabilizer
factor is absorbed into c. On other strata there are Lie stabilizer zero modes;
one must use the appropriate quotient/reduced determinant and fiber dimension.
This is the vertical orbit Gram operator, not an arbitrary gauge-fixing
Faddeev--Popov operator; their determinants must not be identified without a
separate gauge-fixing argument.
For U(1), the full vertex Laplacian always has a constant gauge zero mode, but
after removing the global stabilizer its finite-graph positive spectrum is
not identically zero. Comparing its full zero mode with an already reduced
SU(2) operator would mix conventions.

## 2. Singular strata and 1-form domains

The regular quotient is generally incomplete near reducible connections.
Its singular complement being measure zero does not by itself justify
integration by parts for unbounded coefficients, arbitrary horizontal
1-forms, or functions approaching the singularity.

There is a clean finite-graph scalar construction: start with the smooth
weighted Dirichlet form on compact M without boundary, restrict to invariant
functions, and descend its closed form to the full stratified quotient. This
provides a canonical scalar operator/domain. It does not automatically give
the operator domain required by a proposed quotient Witten 1-form estimate.

For compatible weighted adjoints, the exact algebra is

    Delta_mu^(0)=d_mu^* d,
    Delta_mu^(1)=d d_mu^* + d_mu^* d,
    Delta_mu^(1) d = d Delta_mu^(0).

A scalar eigenfunction with eigenvalue lambda>0 therefore gives the exact
1-form df with the same eigenvalue. Conversely the correspondence holds on
the exact subspace after excluding constants. Coexact and harmonic 1-form
sectors are additional. A lower bound on all 1-forms can be sufficient, but
equality of the entire 1-form spectrum with the scalar nonzero spectrum is
not the correct statement.

## 3. Two missing dynamical bridges

### Auxiliary diffusion time versus Euclidean transfer time

Lott/Bakry--Emery estimates directly concern a diffusion generated from the
chosen configuration measure. They do not identify its time with the time
of the actual Wilson transfer. A fixed positively curved probability space
with diffusion generator L provides an elementary check: every
`P_epsilon=exp(epsilon L)` has the same stationary measure and geometry, while
its centered norm tends to one as epsilon tends to zero. Stationary geometry
alone does not specify a one-step physical contraction rate.

For the Wilson problem one needs an actual comparison or a spatial
conditional-influence estimate for the original slab kernels, with the
physical buffer and source normalization retained. A one-slice Perron law
and a bare finite-volume Wilson density also cannot be silently identified.

The same issue applies to source tilting: a positive smooth invariant weight
F changes S to `S-log F`, adding `-Hess(log F)`. General L2 endpoint sources
can have zeros, sharp concentration, or insufficient smoothness. Uniform
control of the bare Wilson Hessian does not automatically cover that full
tilted source family.

### Wasserstein distance versus relative log density

Eberle's reflection coupling constructs quantitative contraction for concave
Kantorovich distances under specified drift/nonconvexity assumptions. The
primary reference is https://arxiv.org/abs/1305.1233 (PTRF 166, 2016).
Additional coupling/regularization estimates can yield other metrics in
particular settings; no such estimate for the Wilson slab is supplied here.

An exact smooth counterexample to a direct conversion is available on the
circle. For fixed `0<epsilon<1`, let

    d mu=dx/(2 pi),
    d nu_n=(1+epsilon sin(nx)) d mu.

The interval cumulative-distribution coupling gives

    W1_circle(mu,nu_n) <= epsilon/n -> 0,
    TV(mu,nu_n)=epsilon/pi,
    osc log(d nu_n/d mu)=log[(1+epsilon)/(1-epsilon)].

Thus even smooth strictly positive densities can be arbitrarily close in
W1 while their TV and relative-density amplitude remain fixed. A gradient,
log-Harnack, smoothing, or other comparably strong estimate is needed before
invoking the COL97 good-region density criterion. Its constants must have the
required physical-scale and source-uniform scope.

## 4. Useful finite-graph replacements

`H2-LEMMAS.md` provides two deterministic results which do not assume a gap:

1. An explicit spanning-tree holonomy-anchor bound on the smallest eigenvalue
   of Delta_ad, including graph constants and an SU(2) commutator bound.
2. An exact identity for averaged adjoint path transport. It determines
   precisely when the dephasing norm is strictly below one; two paths alone
   can never give strict operator-norm contraction in the adjoint of SU(2).

These lemmas distinguish non-Abelian color rigidity from center-sector
control. They also expose the quantitative price: localized noncommuting
holonomies may keep an anchor eigenvalue positive while the full graph's
Delta_ad eigenvalue decreases like inverse volume. The weak-coupling and
large-volume budgets cannot be replaced by fixed-block averages.

## 5. The cited Nair preprint is a 2+1D proposal with an additional gap issue

The supplied https://arxiv.org/html/2608.10133v2 exists and identifies V.P. Nair,
22 August 2026. Its spatial manifold is two-dimensional; the argument uses
complex coordinates and a WZW orbit-volume expression. The displayed passage
after equation (40) still assumes a positive renormalization of the potential.
It is not a four-dimensional theorem.

There is also a logical distinction in the displayed comparison `H=T+V>=T`:
an unshifted excited-energy lower bound is not a lower bound on the gap above
the interacting vacuum. For example, with `m>0`, `0<epsilon<m`,

    T=diag(0,m),  V=diag(m,epsilon)>=0,
    H=diag(m,m+epsilon),

the kinetic gap is m but the full gap is epsilon. This does not refute every
possible refinement of the continuum proposal; it shows that the quoted
operator comparison alone does not perform the required vacuum-energy
subtraction. It must not be imported as a completed interacting-gap theorem.

## Recommended status

Retain H2 as a conditional geometric support route. Accept the local
regular-stratum identity and the deterministic replacement lemmas. Keep
effective-scale curvature bounds, singular-domain control, original physical
slab comparison, source tilting, center sectors and continuum/volume
uniformity explicitly open. The provided Monte Carlo numbers remain
unverified diagnostics until the scripts, definitions and raw samples arrive.

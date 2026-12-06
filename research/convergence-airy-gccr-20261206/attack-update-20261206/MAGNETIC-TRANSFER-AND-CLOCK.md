# Magnetic one-square transfer and a source-weighted clock obstruction

2026-12-06. Independent derivation against the pinned convergence input
`4b24ff1b1b0a60cd77f7351bb813c4e09370d898` of
`saigyujikingyo-png/yang-mills-math-tools`.

These are finite-cutoff statements. No four-dimensional Wilson mass gap is claimed.
The exact reductions below retain a magnetic interaction and the Perron factor.
The counterexample concerns the larger class of arbitrary nonnegative slice weights,
and is explicitly **not** an ordinary Wilson counterexample.

## 1. Exact one-square magnetic transfer

Take a spatial graph consisting of one square, with four oriented SU(2) links.
The gauge-invariant configuration is its holonomy up to conjugacy. Write
`h(U) = Re Tr(U)/2 = cos(theta)` and use normalized Haar measure. The real
characters `chi_n`, for spin `n/2`, form an orthonormal basis of class functions:

    chi_n(theta) = sin((n+1) theta)/sin(theta),  n = 0,1,... .

Let beta be the temporal Wilson coupling and lambda the spatial plaquette
coupling. The ordinary isotropic choice for this finite graph is lambda=beta.
Define the magnetic half-weight

    M(U) = exp(lambda h(U)/2).

Each normalized temporal link kernel has representation multiplier

    a_n(beta) = I_(n+1)(beta)/I_1(beta).

Gauge projection, or directly four applications of character convolution,
gives the electric multiplier `a_n(beta)^4` for the square holonomy. Therefore
the exact physical transfer on the gauge-invariant Hilbert space is

    T = M D M,       D chi_n = a_n(beta)^4 chi_n.

The exponent four counts the four spatial links. No dimension factor remains
because the characters are orthonormal and the convolution multipliers are
normalized. Orienting some links backwards gives the same result since the
temporal density is central and invariant under inversion.

### 1.1 Exact magnetic matrix elements

For alpha=lambda/2, the product-to-sum identity for sines gives

    <chi_m, M chi_n>
      = I_|m-n|(alpha) - I_(m+n+2)(alpha).

Indeed normalized class Haar measure is `(2/pi) sin(theta)^2 dtheta`, so the
integral reduces to the difference of two cosine integrals. This establishes
the formula directly and fixes the factor of two in the magnetic coupling.

### 1.2 A finite-rank approximation with an operator error bound

Truncate **D only**, keeping multiplication by M exact:

    T_N = M D_N M,   D_N = sum_(n=0)^N a_n(beta)^4 |chi_n><chi_n|.

The nonzero eigenvalues of T_N are exactly those of the `(N+1)`-square matrix

    B_N[m,n] = a_m(beta)^2 a_n(beta)^2
               [I_|m-n|(lambda) - I_(m+n+2)(lambda)].

This follows from the equality of the nonzero spectra of `A A*` and `A* A`,
with `A = M D_N^(1/2)`. It is not a truncation of both magnetic matrices.

For numerical stability multiply the entire operator by `exp(-lambda)`.
Then the matrix uses scaled Bessel values, and

    0 <= exp(-lambda)(T-T_N),
    ||exp(-lambda)(T-T_N)|| <= a_(N+1)(beta)^4 = epsilon_N.

Here `||exp(-lambda/2) M||=1`. The multipliers decrease with n. An elementary
proof is to set `q=I_(k+1)(x)/I_k(x)`, for integer k>=1: its Riccati equation is
`q'=1-(2k+1)q/x-q^2`; q starts below one and cannot first cross one because
its derivative there is negative. Thus `I_(k+1)<I_k` and the largest omitted
multiplier is the first omitted one.

Let `l_j^N` denote decreasing eigenvalues of the scaled finite matrix. The
min-max principle gives

    l_j^N <= l_j <= l_j^N + epsilon_N.

Consequently, provided `l_0^N>0`, the exact Perron-normalized second eigenvalue
ratio rho obeys

    l_1^N/(l_0^N+epsilon_N) <= rho
      <= (l_1^N+epsilon_N)/l_0^N.

A computed right endpoint below one, together with certified numerical
matrix/eigenvalue errors, would certify a finite-model gap. Ordinary
floating-point eigensolvers plus the analytic truncation bound do **not** by
themselves provide an interval-arithmetic certificate. On this graph there
are four links at every cutoff; taking beta large does not hold a
three-dimensional physical spatial volume fixed.

### 1.3 Perron normalization and the actual slice weight

If `T psi_0 = l_0 psi_0`, with positive normalized psi_0, then the stationary
raw pair law is proportional to

    F(X) F(Y) product_e exp(beta X_e.Y_e),
    F(X) = M(H_X) psi_0(H_X).

The stationary spatial law is proportional to `psi_0^2`. The magnetic
factor alone is not F. A finite character approximant for psi_0 need not
stay pointwise positive: character truncation is not a positive-kernel
operation. An L2 Perron approximation therefore does not automatically
certify rare-source posterior ratios. The spectral enclosure above avoids
that extra assertion.

## 2. Exact terminal-mark reduction for a general class weight

This reduction retains the true Perron factor if it is included in F.
For each of the four oriented marks write `z_e=r_e v_e`, with `v_e` a unit
quaternion. Let H_z be the oriented square holonomy of these four axes.
Take any square-integrable class function F, expanded as

    F(U)=sum_(n>=0) f_n chi_n(U).

The endpoint one-arm partition function is

    Z_F(z) = integral F(H_X) exp(sum_e z_e.X_e) dX
           = product_e Z_4(r_e)
             sum_(n>=0) f_n [product_e a_n(r_e)] chi_n(H_z),

where `Z_4(r)=2 I_1(r)/r`, continuously extended by Z_4(0)=1. The formula
follows by convolving four central von Mises densities after gauge-changing
the axes along a spanning tree. The series is interpreted in L2 before
smoothing; for strictly positive radii the Bessel multipliers make the
smoothed series absolutely convergent. At zero radii continuity applies.

At terminal precision beta, the mark density is proportional to

    exp(-sum_e r_e^2/(2 beta)) Z_F(z)^2 dz.

Gauge-invariant mark integrals therefore reduce exactly from 16 real
coordinates to four radii and the class angle of H_z. The base measure is,
up to a normalizing constant,

    product_e (r_e^3 dr_e) * (2/pi) sin(theta)^2 dtheta.

The product of independent Haar axes has Haar holonomy. The reduction is
useful for deterministic quadrature, but dimension reduction itself does
not prove a uniform clock bound.

For a class source w, introduce an **independent source tilt**

    F_xi(U)=F(U) exp(xi w(U)),
    g(z)=partial_xi log Z_(F_xi)(z)|_(xi=0),
    h(z)=partial_xi^2 log Z_(F_xi)(z)|_(xi=0).

Then g and h are respectively the conditional mean and variance of w.
The original E2 dilation identity becomes

    beta G_U(beta) = - E[sum_e r_e partial_(r_e) h]/E h.

The axis holonomy is held fixed by simultaneous radial dilation. For the
bare magnetic weight `F=exp(alpha h(U))`, differentiation in alpha computes
the plaquette source moments. For the physical weight
`F=exp(lambda h(U)/2) psi_0(U)`, differentiating lambda also differentiates
psi_0 and is **not** a source-variance identity. Use xi while holding the
actual Perron function fixed.

## 3. Explicit center-preserving SU(2) obstruction for arbitrary F

E2 permits arbitrary nonnegative one-slice weights. That larger class does
not admit a universal endpoint ceiling `beta G_U(beta)<=1`, even for a
bounded, centered unit source and a center-even conjugation-invariant F.
The following counterexample is a genuine Haar-density model, not a
delta-function substitution.

Set beta=4 and epsilon=10^(-9). In S^3 let

    C_+ = {x: ||x-e0|| <= epsilon},
    C_- = {x: ||x+e0|| <= epsilon}.

Let F be the normalized indicator of `C_+ union C_-`, and take
`w(x)=sign(x_0)` on its support. F is invariant under x -> -x and under
SU(2) conjugation. The pair law is exactly

    p_F(dx,dy) proportional to F(x) F(y) exp(4 x.y) dx dy.

The pair marginal is center symmetric; w has mean zero and squared norm
one. Use the terminal mark `Z=4(X+Y)+2 G_4`, with G_4 standard Gaussian.
Write

    h_F(z)=Var(w(X)|Z=z),
    c_F(z)=Cov(w(X),X|Z=z),
    H_F=E h_F,     R_F=E ||c_F||^2.

At the terminal mark X,Y are conditionally iid, so exactly

    V_U(4)=H_F/2,    G_U(4)=2 R_F/H_F.

We prove `4 G_U(4)>2`.

### 3.1 Exact Ising reference

Replace X,Y by `s e0,t e0`, s,t in {-1,1}, with weights exp(beta s t).
The relevant scalar terminal mark density is proportional to
`exp(-z^2/(2 beta)) cosh(z)^2`. Its posterior source mean is tanh z,
variance `h_I=sech(z)^2`, and covariance vector `c_I=e0 h_I`. Thus

    H_I=1-tanh(beta)=2/(1+exp(2 beta)),
    R_I/H_I=E_(Z~N(0,beta)) sech(Z)^2,
    T_I(beta):=beta G_U(beta)
      =2 beta E_(Z~N(0,beta)) sech(Z)^2.

At beta=4, restricting the Gaussian integral to |z|<=1 gives

    T_I(4) >= (21/8) sqrt(2/pi) > 33/16,
    H_I > 1/3281.

For the first inequality use `exp(-1/8)>7/8`, `tanh(1)>3/4`, and `pi<22/7`.
The second uses exp(1)<3. Therefore

    8 R_I - 2 H_I > 1/52496.

### 3.2 Explicit perturbation bounds from caps to signs

Put `sigma=sign(X_0)`, `tau=sign(Y_0)`. Then
`||X-sigma e0||,||Y-tau e0||<=epsilon` and

    |X.Y - sigma tau| <= 2 epsilon + epsilon^2 <= 3 epsilon.

After normalizing the pair law, the label law differs from the Ising law
by total variation at most

    exp(2 beta (2 epsilon+epsilon^2))-1 <= 48 epsilon.

For each mark z, the cap integral at sign sigma lies between
`exp(sigma z_0-|z|epsilon)` and `exp(sigma z_0+|z|epsilon)`. The posterior
sign mean consequently equals `tanh(z_0+delta_z)` with
`|delta_z|<=|z|epsilon`. It follows that

    |h_F(z)-h_I(z)| <= 2 |z| epsilon,
    | ||c_F(z)||^2-h_I(z)^2 |
      <=4 |z| epsilon+4 epsilon+4 epsilon^2.

For the second estimate write `c_F=e0 h_F+Cov(sigma,X-sigma e0)` and bound
the last vector by 2 epsilon. Couple the Gaussian noise of the cap model
with the auxiliary mark `Z_0=beta(sigma+tau)e0+sqrt(beta)G_4`. Then
`|Z-Z_0|<=2 beta epsilon`; the scalar functions h_I and h_I^2 have
Lipschitz constants at most 2 and 4. Finally
`E|Z|<=2 beta+2 sqrt(beta)=12`. Including the label-law TV error yields

    |H_F-H_I| <= 88 epsilon,
    |R_F-R_I| <= 136 epsilon.

All bounds are deliberately loose and are valid for the chosen epsilon.
Combining them,

    8 R_F-2 H_F
      > 1/52496 - 1264*10^(-9) > 0.

Also `H_F >= 1/3281-88*10^(-9)>0`. This proves the strict claimed
endpoint violation with an explicit compact-group density and source.

Smooth strictly positive center-even class densities can approximate this
F in L1; bounded sources and the Gaussian tail dominate the endpoint
integrals, whose denominator is positive. Hence strict violations persist
for smooth positive approximations. This last statement is an existence
result for sufficiently close approximations; no particular smoothing
parameter is asserted.

### 3.3 What this rules out, and what it does not

The obstruction rules out deriving a universal source-weighted clock
ceiling merely from compactness of SU(2), center symmetry, the Gaussian
mark identity, or conditional independence at terminal precision. Some
quantitative restriction on the actual slice weight is indispensable.

The cap F is not the magnetic-times-Perron factor of ordinary Wilson theory.
It is not a counterexample to a conjecture with that additional hypothesis.
The scalar source is center odd. If a proposed theorem explicitly excludes
that sector, this particular witness does not address the restricted claim.
Local gauge transformations and a global center action must not be
identified with one another.

Generic Perron consistency alone does not exclude this obstruction. For
strictly positive F and normalized positive electric convolution K, define

    M_F=sqrt(F/(K F)),    psi_F=sqrt(F K F).

Then `M_F psi_F=F` and `(M_F K M_F) psi_F=psi_F`. Positivity makes psi_F the
Perron vector. Center symmetry and conjugation invariance are retained when
F has them. Apply this to the smooth positive approximations above. The
resulting potential is not the ordinary Wilson magnetic potential, so the
needed additional input is its specific magnetic structure, rather than
the mere existence of a consistent Perron normalization.

Nevertheless generic Perron consistency is not enough to exclude it. Let K
be the normalized positive electric convolution and set

    M_F = sqrt(F/(K F)),     psi_F = sqrt(F K F).

Then `M_F psi_F=F` and `(M_F K M_F) psi_F=psi_F`. Positivity on the cap
support identifies this positive eigenfunction as Perron; smooth positive
approximations give full-support positivity. M_F is center-even and a
class function, but is not the ordinary Wilson magnetic half-weight.
Thus the missing restriction must concern the specific Wilson potential,
not just a positive reversible transfer and its Perron normalization.

The Ising terminal asymptotic is also diagnostic:

    T_I(beta) ~ 2 sqrt(2 beta/pi),

because `integral sech(z)^2 dz=2`. Thus the terminal rate grows like
sqrt(beta), while the exact full-clock cost is `J=2 beta`. A bulk jump rate
of order one does not imply a terminal index of order beta. This sharpens
the asymptotic prose in the Fable audit's section 3.6; its displayed finite
values are consistent with the exact formula.

More generally there is no beta-independent upper constant uniform over
all F in this class: first choose beta so that the displayed Ising index
exceeds the proposed constant with positive margin, then choose sufficiently
small positive cap radius. The same explicit comparison bounds (with beta
retained) tend to zero as the radius tends to zero. This quantifier permits
F to vary with beta; it is not a claim about a fixed arbitrary smooth F as
beta tends to infinity.

## 4. Sources and status

- Convergence E1/E2 and attack contract:
  https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4b24ff1b1b0a60cd77f7351bb813c4e09370d898/research/convergence-airy-gccr-20261206/README.md
- Fable COL87–98, sections 3.5–3.6:
  https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/48393aafdebbae4129d10977f346071c5cd41b6d/research/fable-window-audit-2026-12-05/AUDIT-COL87-98.md
- PR #1 same-source countermodels and remaining good-region density comparison:
  https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0bed1c553d39fa5b66d764e31580aa66e088c587/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/nonperturbative-methods-2026-12-06/README.md

The derivations above are elementary mathematical arguments prepared in
this session, not claims of literature novelty or Lean verification.
`check_magnetic.py` independently checks the rational perturbation margin,
compares the exact character matrix formula against direct quadrature,
and evaluates the exact one-dimensional Ising endpoint integral.

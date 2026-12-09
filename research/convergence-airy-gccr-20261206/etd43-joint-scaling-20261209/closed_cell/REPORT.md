# CC — exact closed-cube orientation dynamics

Status: **PROVED-DRAFT**. This packet concerns the magnetic Gibbs law of the
original twelve-link, six-face cube, with probability SU(2) Haar measure and
all six Wilson face factors. It is neither a kinetic transfer-spectrum theorem
nor a marginal identity for a cube embedded in the interacting four-dimensional
torus. No outside factors are deleted in a claimed comparison. Its contribution
to `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` is an explicit non-Abelian
boundary response and a concrete obstruction to promoting its mean control to
an unrestricted source estimate.

We use unit quaternions with multiplication
`(a,u)(b,v)=(ab-u.v, av+bu+u cross v)`. Set

\[
F_0(\beta)=\frac{2I_1(\beta)}\beta,\quad
p_\beta(g)=\frac{e^{\beta\operatorname{Re}g}}{F_0(\beta)},\quad
c_n(\beta)=\frac{I_{n+1}(\beta)}{I_1(\beta)},\quad d_n=n+1.
\]

All convolutions below use probability Haar. The Wilson coefficients remain
exact; no heat action replaces them.

## 1. CC1: original-edge reduction with the Bianchi word intact

Let the vertices be `(x,y,z)` with coordinates in `{0,1}`. Fix a tree consisting
of all four positive x edges, the two positive y edges at x=0, and the positive
z edge at x=y=0. Gauge integration sets these seven links to the identity and
leaves five independent Haar links:

| Variable | Original oriented edge |
|---|---|
| a | y edge at x=1,z=0 |
| b | y edge at x=1,z=1 |
| c | z edge at x=0,y=1 |
| d | z edge at x=1,y=0 |
| e | z edge at x=1,y=1 |

The six original face traces, evaluated directly from their four original
links, are the real parts of

\[
a,\quad b,\quad d,\quad ec^{-1},\quad c,\quad aeb^{-1}d^{-1}.
\tag{CC1.1}
\]

Set `A=a, B=ec^{-1}, C=c, D=b^{-1}, E=d^{-1}`. This change is triangular,
invertible and product-Haar preserving: `e=BC, a=A, c=C, b=D^{-1}, d=E^{-1}`.
Consequently the exact magnetic law after tree gauge is

\[
\frac{p_\beta(A)p_\beta(B)p_\beta(C)p_\beta(D)p_\beta(E)
             p_\beta(ABCDE)}{Z_6(\beta)}\,dA\,dB\,dC\,dD\,dE,
\qquad
Z_6=p_\beta^{*6}(1)=\sum_{n\ge0}d_n^2c_n^6.
\tag{CC1.2}
\]

This is an explicit cube Bianchi relation. It is not an unordered product of
face matrices based at unrelated vertices. Tree paths have transported every
face to the same root. The last face has been oriented inversely when the
product is written as an identity. Its real trace is unchanged. Root gauge
conjugates all five variables simultaneously, so every scalar below is a
genuine gauge invariant.

Integrating D and E, not replacing them by independent samples, gives the
actual positive three-face boundary law

\[
d\mu_\beta(A,B,C)=
\frac{p_\beta(A)p_\beta(B)p_\beta(C)h_\beta(ABC)}{Z_6(\beta)}
\,dA\,dB\,dC,\qquad
h_\beta=p_\beta^{*3}.
\tag{CC1.3}
\]

The character identity behind this calculation is the usual central sewing
formula, but the preceding original-edge calculation pays its hypotheses on
this cube. In a larger three-dimensional complex the same tree cannot remove
all independent connector words; (CC1.3) is not asserted there.

## 2. The retained Gram variables do not determine the actual kernel

Write `A=(a,u), B=(b,v), C=(c,w)` and define

\[
t=abc-c\,u\cdot v-b\,u\cdot w-a\,v\cdot w,
\qquad \chi=\det(u,v,w).
\]

Direct quaternion multiplication gives

\[
\operatorname{Re}(ABC)=t-\chi,\qquad
\operatorname{Re}(CBA)=t+\chi.
\tag{CC1.4}
\]

The observation `G=(a,b,c,(u_i.u_j)_{i,j=1}^3)` determines `t` and `|chi|`.
On the nondegenerate full-Haar set `chi != 0`, it determines exactly two
simultaneous SO(3) orbits. They are exchanged by
`tau(A,B,C)=(A^{-1},B^{-1},C^{-1})`. This is an orientation reversal, not a
gauge transformation. Equal-Gram orbit reconstruction under O(3) and the
need to distinguish SO(3) are inherited facts; they are not new credit.

Let `mu_ev=(mu_beta+tau_*mu_beta)/2`. Its density is (CC1.3) with h replaced
by `[h(t-chi)+h(t+chi)]/2`. The actual density relative to it is `1+xi_beta`,
where the signed, tau-odd response is

\[
\boxed{
\xi_\beta(A,B,C)=
\frac{h_\beta(t-\chi)-h_\beta(t+\chi)}
     {h_\beta(t-\chi)+h_\beta(t+\chi)}.}
\tag{CC1.5}
\]

There is no singular rare-category denominator: the denominator is a strictly
positive sum of actual continuous integrals. If the representative has
`chi>0`, its conditional orientation probability is `(1+xi_beta)/2`; the
other orientation has probability `(1-xi_beta)/2`. In particular, the
unweighted average of these two orientations is not the actual conditional
expectation unless xi vanishes. The exact cactus parity projection from the
earlier packet cannot simply be transplanted to this closed cell.

### An exact finite-beta signed Ward observable

The orientation has an explicitly nonzero mean under the same actual law:

\[
\boxed{
\mathbb E_{\mu_\beta}\chi
=-\frac{2}{\beta^3}
\frac{\sum_{n\ge0}d_n^2n(n+2)c_n(\beta)^6}
     {\sum_{n\ge0}d_n^2c_n(\beta)^6}<0\quad(\beta>0).}
\tag{CC1.6}
\]

For completeness, let T_i be the skew-Hermitian generators of the doubled-spin
n representation with `[T_i,T_j]=2 epsilon_ijk T_k` and
`sum_i T_i^2=-n(n+2)I`. Haar integration by parts, using
`L_i Re A=-u_i`, gives

`integral u_i p_beta(A) D_n(A) dA = c_n T_i/beta`.

Insert the absolutely convergent character series
`h_beta(ABC)=sum_n d_n c_n^3 Tr(D_n(A)D_n(B)D_n(C))` into the numerator.
The three integrals give `c_n^3 epsilon_ijk Tr(T_iT_jT_k)/beta^3` and
`epsilon_ijk T_iT_jT_k=-2n(n+2)I`. This proves (CC1.6).
Absolute convergence also holds after polynomial factors in n, since the
finite-beta Bessel coefficients have factorial tails. The Haar Ward mechanism
is inherited; its complete closed-cube signed observable is part of CC1.

## 3. Cold scale: a real non-Abelian response, with a small local coefficient

For bounded x,y,z in R^3 put
`A=exp(x/sqrt(beta)), B=exp(y/sqrt(beta)), C=exp(z/sqrt(beta))` and
`D(x,y,z)=det(x,y,z)`. Then

\[
\sqrt\beta\,\xi_\beta(A,B,C)\longrightarrow-\frac{D(x,y,z)}3.
\tag{CC1.7}
\]

The entire rescaled actual and even laws converge, with every fixed polynomial
moment, to the Gaussian on three vectors with covariance

\[
\Sigma\otimes I_3,\qquad
\Sigma=I_3-\frac16\mathbf1\mathbf1^{\mathsf T}.
\tag{CC1.8}
\]

The formulas describe the finite cube as beta tends to infinity. They are not
uniform statements about growing cubes, physical propagation time, or a
three-dimensional boundary area.

### Proof of the limiting law and the domination needed below

For each fixed positive integer k, ordinary compact-group convolution and
Laplace localization give, uniformly for v in compact subsets of R^3,

\[
p_\beta^{*k}(\exp(v/\sqrt\beta))
=\sqrt{\frac\pi2}\left(\frac\beta k\right)^{3/2}
 e^{-|v|^2/(2k)}(1+O_{k,v}(\beta^{-1})).
\tag{CC1.9}
\]

Here the local Haar density is `(2 pi^2)^{-1}(sin r/r)^2 d^3v`; Taylor
expansion and `1-cos r>=2r^2/pi^2` localize every fixed convolution near its
unique zero-cost point when the endpoint is near identity. On a fixed small
endpoint neighborhood the constrained minimizer for k=3 is the equal split
`g^{1/3},g^{1/3},g^{1/3}`. To see uniqueness, use the spherical distance
triangle inequality. If an increment angle exceeds the small endpoint angle
theta, its action alone is larger than `3(1-cos(theta/3))`; it cannot minimize.
All other candidates have angles in the small convexity interval. Their angle
sum is at least theta, so strict convexity of `1-cos r` bounds their action
below by the equal-split action. Equality in the distance triangle inequality
requires the common minimizing geodesic. The
Hessian on the two independent increments is positive at g=1; by continuity
it stays positive on a smaller closed neighborhood. Taylor expansion there
and an exponentially small compact complement prove the parameter-uniform
Laplace formula and its first derivatives. In particular,

\[
\partial_u\log h_\beta(u)=\frac\beta3+O_R(1)
\quad\text{for }1-u\le R/\beta,
\qquad
|\partial_u\log h_\beta(u)|\le C\beta
\quad\text{for }u\ge u_0<1
\tag{CC1.10}
\]

with a fixed u0 sufficiently near 1 and beta large. The radial derivative
at u=1 follows by even analytic continuation in the endpoint angle; it is
not a division by a nonzero angle assumption. More explicitly, the leading
radial exponent is `beta[3 cos(arccos(u)/3)-3]`, whose derivative divided by
beta is `sin(theta/3)/sin(theta)`, extending to 1/3 at theta=0. The smooth
positive Laplace prefactor and differentiated remainder are uniformly bounded
on the same small closed neighborhood. These claims require only the
fixed-dimensional positive integrals. They do not use a uniform growing-volume
saddle approximation.

For k=1,3,6, substituting (CC1.9) into (CC1.3) gives density proportional to
`exp[-(|x|^2+|y|^2+|z|^2)/2-|x+y+z|^2/6]`, which has (CC1.8).
The positive character coefficients give `h_beta(g)<=h_beta(1)`, and
`h_beta(1)/Z6(beta)` remains bounded. Hence the actual and even densities are
bounded by a constant times the threefold product p_beta law. The preceding
cosine inequality gives uniform Gaussian moment bounds in rescaled
exponential coordinates and exponentially small mass outside any fixed small
unscaled neighborhood of identity.

Inside that neighborhood, (CC1.10), (CC1.4) and `|tanh q|<=|q|` give
`sqrt(beta)|xi_beta|<=C |x||y||z|`. On its complement the trivial bound
`|xi_beta|<=1` and exponentially small mass apply. This proves uniform
integrability for the displayed scaled second moment and for the entropy
expansions; no rare-set limit exchange is omitted.

Finally `chi=beta^{-3/2}D+O_R(beta^{-5/2})`; the two h arguments differ by
`-2chi`. Formula (CC1.10) yields
`log[h(t-chi)/h(t+chi)]=-2D/(3 sqrt(beta))+O_R(beta^{-3/2})`.
Taking its half hyperbolic tangent proves (CC1.7).

### Integrated quantities

Since `det Sigma=1/2`, a 3-by-3 Gaussian determinant has
`E D^2=3! det Sigma=3` and `E |D|=2/sqrt(pi)`. Therefore

\[
\boxed{\beta\,\mathbb E_{\mu_{\rm ev}}\xi_\beta^2\to\frac13,\qquad
\beta^2\,\mathbb E_{\mu_\beta}\chi\to-1.}
\tag{CC1.11}
\]

The second limit also follows from (CC1.6), but does not require using a
fixed-order Bessel expansion at growing representation n. The exact integral
proof above pays its thermal representation range implicitly.

Writing `Aff(mu,nu)=integral sqrt(dmu dnu)`, the same argument gives

\[
\sqrt\beta\,\|\mu_\beta-\mu_{\rm ev}\|_{\rm TV}\to\frac1{3\sqrt\pi},
\quad
\beta D_{\rm KL}(\mu_\beta\Vert\mu_{\rm ev})\to\frac16,
\quad
\beta[1-\operatorname{Aff}(\mu_\beta,\mu_{\rm ev})]\to\frac1{24}.
\tag{CC1.12}
\]

These are consequences of the one returned orientation theorem, not separate
ETD events. In the Abelian U(1) version the two products ABC and CBA coincide,
so this orientation response is identically zero. The leading Gaussian law
also has zero response. Thus the response detects actual noncommutativity,
but its existence supplies no scale-uniform physical mass. It is a cubic
correction with coefficient beta^(-1/2), and a local mean-square cost of
order beta^(-1).

## 4. CC2: rare regular Gram fibers defeat an unrestricted source inference

Consider the regular Gram fiber represented by `A=i, B=j, C=k`, the three
orthogonal imaginary unit quaternions. Here `ABC=-1, CBA=1`, so the two
conditional orientation weights have ratio

\[
r_\beta=\frac{h_\beta(-1)}{h_\beta(1)}.
\]

The original Wilson convolution has an exact positive one-dimensional
integral. First,

`(p_beta*p_beta)(g)=F0(beta sqrt(2+2 Re g))/F0(beta)^2`.

Consequently,

\[
h_\beta(\pm1)=\frac{2}{\pi F_0(\beta)^3}
\int_{-1}^1\sqrt{1-a^2}\,e^{\beta a}
 F_0(\beta\sqrt{2\mathbin\pm2a})\,da.
\tag{CC2.1}
\]

The exact integral retains the antipodal endpoint and never subtracts large
nearly equal character sums. The fixed-order Bessel asymptotic
`F0(t)~sqrt(2/pi)e^t t^{-3/2}` applies uniformly near the dominant saddles.
For the plus sign the exponent `a+sqrt(2+2a)` has its maximum 3 at a=1.
For the minus sign `a+sqrt(2-2a)` has a unique interior maximum 3/2 at a=1/2,
with second derivative -1. Endpoint/interior Laplace integration, with a
strict exponential gap on the compact complements, gives

\[
h_\beta(1)\sim\sqrt{\frac\pi2}\left(\frac\beta3\right)^{3/2},\qquad
h_\beta(-1)\sim\sqrt{\frac{3\pi}2}\,\beta^{5/2}e^{-3\beta/2}.
\]

In particular,

\[
\boxed{r_\beta\sim9\beta e^{-3\beta/2},\qquad
\operatorname{Var}(\sigma\mid G_*)
=\frac{4r_\beta}{(1+r_\beta)^2}
\sim36\beta e^{-3\beta/2}.}
\tag{CC2.2}
\]

Here sigma is the orientation sign, not a topological electric sector.

### Actual source consequence

Let `b_beta(G)=E_mu(sigma|G)` and let `f=sigma g(G)`. Conditional expectation
is in the actual Hilbert space `L2(mu_beta)`, with the actual Gram marginal:

\[
\|f-\mathbb E(f\mid G)\|_2^2
=\int (1-b_\beta(G)^2)|g(G)|^2\,d\mu_{G}(G),\qquad
\|f\|_2^2=\int|g(G)|^2\,d\mu_G(G).
\tag{CC2.3}
\]

The fiber G* is nonsingular (its three vectors span R^3), and the density is
positive. The conditional response is continuous on a neighborhood of G*.
Choose two disjoint positive-measure neighborhoods inside a sufficiently
small such neighborhood and take opposite smooth bump weights g whose
weighted integral against b_beta is zero. This makes `E f=0` while leaving
the ratio in (CC2.3) as close as desired to the value in (CC2.2). The bumps
are simultaneous-conjugation invariant and admit smooth approximations;
they are physical configuration sources on this cube.

Thus for every beta there are centered, normalized physical sources for which
the residual ratio is no larger, up to any prescribed positive error, than
`4r_beta/(1+r_beta)^2`. In particular the infimum over such sources is at most
that number and tends to zero exponentially, although the unweighted mean
conditional variance tends to one by CC1.

This is **not** evidence that these sources lie in the actual low-energy
window. Their rare-fiber localization has not been paid by the kinetic
operator. Nor is it a contradiction to a source-compatible variance theorem.
It rules out exactly the unpaid passage from average Gram-orientation
occupation to an all-source lower bound on this actual closed-cell law.

## 5. What this does and does not advance

The cube calculation retains a genuine closed-face non-Abelian constraint
and exhibits its signed boundary effect after continuous integration. It
provides a calibration formula for a future dressed boundary representation:
scalar traces and pair Grams alone need either the actual orientation weight
or a paid error. Its typical weak-coupling cost and its rare-source extreme
are quantitatively different.

The missing target input is still actual propagation of the joint
orientation, charge and multiplicity variables on a growing spatial lattice,
with all connector words, magnetic crossing terms, true Perron/source weights
and fixed positive physical time. This packet has no theorem permitting
independent cube multiplication. It has no lower physical mass bound, no
statement about target torus electric sectors, and no claim that non-Abelian
cubic response alone distinguishes a gapped infrared theory from a gapless
one.

## 6. Verification

`check_closed_cube.py` checks 1,200 original cube word identities, orientation
and gauge-invariance identities; an exact integer quaternion-generator
contraction; four fixed-rule continuous integration diagnostics against the
exact Ward series; and four 65-digit positive endpoint quadratures.
`RESULTS.json`, `checks.log` and `checks.stderr` record the actual run. The
Sobol integrations are floating diagnostics, with the measured Ward relative
discrepancy reported rather than interpreted as a rigorous error bound. The
positive endpoint quadrature likewise is not interval arithmetic. No actual
four-dimensional Gibbs simulation, complete kinetic spectrum, external
independent-model audit or Lean replay has been performed.

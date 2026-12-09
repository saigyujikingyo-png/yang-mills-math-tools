# ETD43-NI — Toron geometry, normal zero-point cost, and actual magnetic-vacuum separation

**Status:** PROVED-DRAFT finite geometric statements; an explicitly defined
harmonic comparison; one actual interacting finite-graph consequence conditional
on the inherited ETD38-SK7 first-moment estimate. No continuum mass claim.

Baseline: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Main gate remains `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`, OPEN.
Date: 2026-12-09. See `SOURCES.md`, `TRIGGERS.md`, `EVENTS.json`, and reproducible
`checks.py`. The findings are not independent outside-model verification.

## 0. What this packet changes

The fixed-graph cold Gaussian argument cannot simply be transferred from a
filled planar disk to an untwisted periodic three-dimensional spatial slice.
The original torus has a continuous flat moduli space and additional quadratic
zero directions at its eight center points. We identify these directions in
the **original link Hessian**, including the linearized Bianchi constraint.

The charged normal frequencies do generate a strictly non-Abelian positive
toron cost. Its exact discrete-time harmonic version admits a positive winding
sum, and its size is **only order `1/L`**, uniformly in the holonomy. Its minima
are exactly where eliminating all charged modes harmonically becomes singular.
The actual constant-link Wilson geometry quantifies the missing quartic layer.

A separate actual finite-graph result rules out a tempting replacement for the
missing toron wavefunction. On the connected compact three-commutator graph of
SK3–SK7, the bare magnetic Gibbs law and the true transfer-vacuum law become
asymptotically disjoint. The normalized state obtained by applying the magnetic
multiplier to the constant state has vanishing vacuum overlap. This contrast
does not occur on the corresponding Abelian commutator graph.

These are obstructions and preparation inputs. They do not estimate the full
non-vacuum norm at fixed physical time in the growing four-dimensional model.

## 1. NI1: exact Hessian on an original periodic spatial torus

Let `L >= 2`, let sites be `(Z/LZ)^3`, and keep every original positively
oriented link and every spatial Wilson plaquette. The target regime `L >= 4`
is included. Let

\[
 V(U)=\sum_{x,i<j}\left(1-\frac12\operatorname{Tr}U_{ij}(x)\right).
\]

There is no magnetic twist. We use quaternion units with commutator twice the
vector cross product; changing the Pauli sign convention just relabels the two
charged colors.

### 1.1 Flat moduli are present before approximation

For any `theta in R^3`,

\[
 B_i=\exp(\theta_i e_3/L),\qquad H_i=B_i^L=\exp(\theta_i e_3)
\tag{1.1}
\]

is an exactly flat original-link field. A flat field determines a representation
of `pi_1(T^3)=Z^3`: elementary plaquette moves leave parallel transport unchanged,
so the three generating holonomies commute. Conversely, a spanning-tree gauge
and these moves reduce a flat field to its commuting generating holonomies.
Commuting SU(2) elements can be simultaneously diagonalized. Consequently the
flat moduli space modulo periodic gauge transformations is

\[
 (\mathbb R/2\pi\mathbb Z)^3/(\theta\sim-\theta).
\tag{1.2}
\]

The Weyl sign is **simultaneous**. It is not legitimate to identify the three
signs independently. Center transformations act by `theta_i -> theta_i+pi`.
The eight points `theta in (pi Z)^3 mod 2pi` are singular strata with enhanced
stabilizer. These are the finite-lattice counterpart of the vacuum valley in
van Baal–Koller §2 [S1]; the preceding path argument is the discrete proof.

### 1.2 Original plaquette expansion, gauge directions, Bianchi identity

Write `U_i(x;t)=exp(t X_i(x)) B_i`. Define the commuting covariant differences

\[
 D_iX(x)=\operatorname{Ad}_{B_i}X(x+\widehat i)-X(x).
\]

Direct multiplication of the four original links gives

\[
 V(U(t))=\frac{t^2}{2}\sum_{x,i<j}|D_iX_j-D_jX_i|^2+O(t^3).
\tag{1.3}
\]

Thus its Hessian is the genuine covariant curl square. Gauge tangents
`X_i=D_i phi` lie in its kernel, and its face variables satisfy

\[
 D_1F_{23}-D_2F_{13}+D_3F_{12}=0.
\tag{1.4}
\]

In particular the three families of plaquette variables cannot be sampled as
independent face oscillators. This identity follows from `D_iD_j=D_jD_i`, not
from an independence assumption.

For Fourier index `k in {0,...,L-1}^3` and color `sigma=0,+1,-1`, set

\[
 d_i^\sigma(k)=e^{i(2\pi k_i+2\sigma\theta_i)/L}-1,
 \qquad
 \mu_\sigma(k)=4\sum_i\sin^2\frac{2\pi k_i+2\sigma\theta_i}{2L}.
\tag{1.5}
\]

The quadratic form of one Fourier block is
`sum_{i<j}|d_i X_j-d_j X_i|^2`. Its eigenvalues are

\[
 0,\ \mu_\sigma(k),\ \mu_\sigma(k).
\tag{1.6}
\]

For `d != 0`, the zero direction is a gauge direction. For `d=0`, the whole
three-vector block is quadratic zero. Complex charged coordinates in (1.5)
come in conjugate pairs; counting both signs gives the correct real dimension.

Let `N=L^3`. At a generic noncentral flat holonomy, the real Hessian rank is
`6N-2`, its kernel dimension is `3N+2`, and the gauge-orbit tangent dimension
is `3N-1`. The remaining three directions are the Cartan torons. At a center
holonomy, the rank is `6N-6`, the kernel has dimension `3N+6`, and the gauge
orbit has dimension `3N-3`; nine unreduced zero directions remain. The latter
are the three constant color vectors, subject to residual global conjugation
and a nonzero quartic interaction. They are **not** nine independent flat
physical oscillators.

This directly violates both the unique-flat-zero and positive-Hessian
assumptions of ETD38-SK1 on the target torus. Its planar SK2 result remains
valid in its stated geometry. For U(1), the adjoint action is trivial and no
holonomy shift appears in (1.5).

## 2. NI2: the complete harmonic toron cost has positive winding coefficients

This section defines and analyzes a harmonic reference. No unproved
Born–Oppenheimer identification with the full nonlinear Wilson operator is
being made.

The normalized cold one-step Gaussian transfer with scalar Hessian `s` has
frequency and ground eigenvalue

\[
 \epsilon(s)=2\operatorname{arsinh}(\sqrt{s}/2),\qquad
 \lambda_{\mathrm{osc},0}=e^{-\epsilon(s)/2}.
\tag{2.1}
\]

This follows by inserting a Gaussian into the kernel
`(2pi)^(-1/2) exp[-(x-y)^2/2-s(x^2+y^2)/4]`; it also matches SK1's frequency.
After linearized gauge removal, each nonzero charged momentum has two
transverse polarizations. The two real charged colors therefore give

\[
 \mathcal V_L(\theta)=2\sum_{k\in\{0,\dots,L-1\}^3}
 \left[
 \epsilon\!\left(4\sum_i\sin^2\frac{2\pi k_i+2\theta_i}{2L}\right)
 -\epsilon\!\left(4\sum_i\sin^2\frac{\pi k_i}{L}\right)
 \right].
\tag{2.2}
\]

The factor is `2`, not `1`: four real normal coordinates, each contributing
half its frequency. Neutral frequencies cancel. The value of a zero frequency
is continued as zero in (2.2), although its harmonic ground wavefunction does
not exist; this distinction is decisive in §3.

At a generic flat background the remaining stabilizer is U(1), and physical
normal states must still be projected to its invariant subspace. The Gaussian
normal ground state is already invariant, so its zero-point factor above is
unchanged. No assertion that arbitrary charged one-oscillator excitations are
physical is being made. At a center the stabilizer becomes SU(2); the nine
constant coordinates must be treated together with that residual constraint.

### 2.1 Exact subordination, not a continuum replacement

For `s >= 0`,

\[
 \epsilon(s)=\int_0^\infty
 (1-e^{-st})\frac{e^{-2t}I_0(2t)}{t}\,dt.
\tag{2.3}
\]

Indeed, differentiation gives
`epsilon'(s)=1/sqrt[s(s+4)]`. Using the angular integral for `I_0`, the
Laplace transform of `e^{-2t}I_0(2t)` is this same function: the remaining
angular integral is evaluated by `tan(phi/2)`. Both sides vanish at zero.
The integral is finite because the integrand is bounded at zero and is
`O(t^(-3/2))` at infinity.

The finite twisted heat trace obeys the exact identity

\[
 \sum_k e^{-4t\sum_i\sin^2((2\pi k_i+2\theta_i)/(2L))}
 =L^3e^{-6t}\sum_{w\in\mathbb Z^3}
 \prod_i I_{Lw_i}(2t)e^{2iw\cdot\theta}.
\tag{2.4}
\]

This is the Fourier–Bessel expansion followed by the finite character sum.
The relevant complete heat-kernel proof mechanism was read in [S3, §2];
positivity and subordination are retained exactly here.

Define, for `w != 0`,

\[
 c_L(w)=L^3\int_0^\infty
 \frac{e^{-8t}I_0(2t)}{t}\prod_i I_{Lw_i}(2t)\,dt>0.
\tag{2.5}
\]

Equations (2.2)–(2.4) imply the positive expansion

\[
 \boxed{\mathcal V_L(\theta)=
 2\sum_{w\ne0}c_L(w)[1-\cos(2w\cdot\theta)] .}
\tag{2.6}
\]

Every term is nonnegative. Tonelli's theorem justifies the interchange after
the subtraction is reorganized as in (2.6); one should not interchange the
two divergent large-time pieces separately. Finiteness also follows from
the Fourier proof below. Since every `c_L(w)>0`,

\[
 \mathcal V_L(\theta)=0\quad\Longleftrightarrow\quad
 \theta\in(\pi\mathbb Z)^3.
\tag{2.7}
\]

The cost is Weyl-even and center-periodic. The winding mechanism is classical
in finite-volume gauge theory [S1, Appendix A; S2, §3]. The new calculation
keeps the original finite lattice and the **discrete-time** frequency (2.1).

### 2.2 Uniform scale and continuum winding coefficient

Let `q in T^3=(-pi,pi]^3` and

\[
 f(q)=\epsilon\!\left(4\sum_i\sin^2(q_i/2)\right),\qquad
 \widehat f(m)=(2\pi)^{-3}\int_{T^3}f(q)e^{-im\cdot q}\,dq.
\]

The only singularity of `f` is at zero. There,
`f(q)=|q|+O(|q|^3)`, and the remainder has derivatives through order four
bounded by `C_alpha |q|^(3-|alpha|)`. To see the derivative bounds, factor
`|q|^2` from the analytic lattice symbol in a punctured ball and expand the
smooth square root on each angular chart. The coefficients and their angular
derivatives are bounded uniformly on the sphere.

Take a smooth cutoff equal to one near zero. In distributions on the torus,

\[
 \Delta^2 f=-8\pi\delta_0+h,\qquad h\in L^1(T^3).
\tag{2.8}
\]

For the leading term, `Delta |q|=2/|q|` and
`Delta(1/|q|)=-4pi delta_0`, as follows by integrating the normal derivative
over a small sphere. The cutoff derivatives are smooth away from zero. The
fourth derivatives of the remainder are `O(|q|^-1)`, integrable in three
dimensions; their boundary terms vanish as the sphere shrinks. This proves
(2.8) without invoking a lattice heat-kernel asymptotic.

It follows that, for `m != 0`,

\[
 |\widehat f(m)|\le C|m|^{-4},\qquad
 |m|^4\widehat f(m)\longrightarrow-\pi^{-2}.
\tag{2.9}
\]

The latter follows from the Riemann–Lebesgue lemma for `h`. The Fourier series
is absolutely convergent. Finite sampling and (2.3) give
`c_L(w)=-L^3 fhat(Lw)`. Hence

\[
 \boxed{0\le\mathcal V_L(\theta)\le C/L,}
\tag{2.10}
\]

and, **uniformly in `theta`**,

\[
 \boxed{L\mathcal V_L(\theta)\longrightarrow
 \frac{2}{\pi^2}\sum_{w\ne0}
 \frac{1-\cos(2w\cdot\theta)}{|w|^4}.}
\tag{2.11}
\]

For uniform convergence, dominate each term by `C|w|^-4`, sum the uniformly
small tail, and then use (2.9) on the finitely many retained terms.

This is a genuine non-Abelian harmonic distinction from Maxwell: charged
normal modes see the background toron. It still supplies only a finite-size
energy scale. At physical length `ell=aL`, a lattice energy `1/L` corresponds
to `1/ell`; it cannot by itself establish a positive scale as `ell` increases.
Its comparison with the actual Wilson transfer, including nonlinear sources,
has not been paid.

## 3. NI3: the quartic layer is exactly where the harmonic cost is minimized

The next statements are exact geometry of an original-link submanifold and
elementary oscillator calculations. Restricting a function to a measure-zero
submanifold is not a spectral reduction of the full Wilson Hilbert space.

### 3.1 Actual constant-link metric and magnetic pullback

Set `U_i(x)=exp(a_i/L)` for three vectors `a_i in R^3`. Let `r_i=|a_i|`.
The exact SU(2) commutator identity gives

\[
 V_L(a)=\frac{2}{L}\sum_{i<j}|a_i\times a_j|^2
 \operatorname{sinc}^2(r_i/L)\operatorname{sinc}^2(r_j/L).
\tag{3.1}
\]

Here `sinc(t)=sin(t)/t`. For bounded `a`, the relative correction to each
quartic summand is `O((r_i^2+r_j^2)/L^2)`, uniformly even if a summand vanishes.
The product bi-invariant link metric pulls back to

\[
 ds^2=L\sum_i\{dr_i^2+r_i^2\operatorname{sinc}^2(r_i/L)d\Omega_i^2\}.
\tag{3.2}
\]

This follows by adding the `L^3` equal link metrics and using `a_i/L` as the
group exponential coordinate. Along Cartan torons it is exactly
`L sum_i dtheta_i^2`. Near the identity center the formal restricted kinetic
principal part is therefore `-(2 beta L)^(-1) Delta_a`. The charts at the
other seven centers are obtained by exact electric center transformations
(and a periodic gauge change if desired). One must not merely substitute
`a -> a-pi` in this same constant-link chart: the additional charged zero
directions at a nontrivial center have shifted Fourier indices in (1.5).

The corresponding leading quartic comparator is

\[
 H_{\mathrm{const}}=\frac1L\left[-\frac1{2\beta}\Delta_a
       +2\beta\sum_{i<j}|a_i\times a_j|^2\right].
\tag{3.3}
\]

The change `a=beta^(-1/3)x` gives

\[
 H_{\mathrm{const}}=\frac{\beta^{-1/3}}L
 \left[-\tfrac12\Delta_x+2\sum_{i<j}|x_i\times x_j|^2\right].
\tag{3.4}
\]

Compactness/coercivity of the bracketed operator is already SK4; it is not a
new theorem here. Equations (3.1)–(3.4) identify the actual original-torus
metric factor and the layer that a global harmonic preparation would discard.

### 3.2 Exact frozen-normal correction parameter

Freeze `a_3=theta e_3`, `theta != 0`, and let `a_1,a_2` each lie in the
two-dimensional perpendicular plane. Their four-coordinate comparator is

\[
 H_\perp=-\frac{\Delta_4}{2\beta L}
   +\frac{2\beta}{L}\{\theta^2(|a_1|^2+|a_2|^2)
                  +\det(a_1,a_2)^2\}.
\tag{3.5}
\]

The quadratic ground state has independent coordinate variances
`s^2=1/(4 beta |theta|)` and harmonic energy `4|theta|/L`. Since
`E det(a_1,a_2)^2=2s^4`, its quartic expected energy is
`1/(4 beta L theta^2)`. Consequently

\[
 \boxed{\frac{\langle V_{\mathrm{quartic}}\rangle_{\mathrm{normal}}}
                   {E_{\mathrm{normal}}}
       =\frac1{16\beta|\theta|^3}.}
\tag{3.6}
\]

The small parameter is `beta |theta|^3`, not `beta` alone. At
`|theta| ~ beta^(-1/3)` the discarded interaction has the same energy order
as the normal reference. This is precisely the center layer singled out by
(2.7). The harmonic potential near any center has leading cusp
`4|theta|/L` at each fixed `L`; the remaining terms are analytic there.
No uniform nonlinear fiber comparison follows from this fixed-`L` expansion.

The change of rank, the need to retain quartic coordinates, and nonadiabatic
matching are explicit in [S1, §2 through the beginning of §3; S2, §3]. Their
continuum small-volume effective Hamiltonian uses a renormalized coupling at
the physical volume. It is not a theorem allowing a bare-beta substitution
on arbitrary growing lattices.

### 3.3 What growing `L` does and does not amplify

For fixed smooth periodic profiles `a_i(y)` and `beta >= 1`, set original links
`U_i(x)=exp[beta^(-1/2) a_i(x/L)/L]`. Taylor expansion of the four original
links, followed by a Riemann sum, yields

\[
 \beta V(U)=\frac1{2L}\int_{T^3}
 \sum_{i<j}|\partial_i a_j-\partial_j a_i
             +2\beta^{-1/2}a_i\times a_j|^2\,dy
             +O_a(L^{-2}).
\tag{3.7}
\]

The error is uniform for `beta >= 1` when a fixed bounded set of sufficiently
many profile derivatives is specified. Each plaquette logarithm has leading
order `beta^(-1/2)L^-2`; the next spatial Taylor/BCH error is bounded by
`C_a beta^(-1/2)L^-3`. Squaring and summing `3L^3` plaquettes proves the stated
error; the Riemann error has the same bound.

Thus the cubic and quartic coefficients for a fixed soft profile are
`beta^-1/2` and `beta^-1`, relative to the displayed common `1/L` scale. They
are relative error orders against the quadratic energy only when the
quadratic `da` norm is nonzero and held fixed. On a constant or other
curl-free profile the quadratic term vanishes, so that comparison is invalid.
A claimed automatic power of `L` from one fixed profile would be incorrect.
This deterministic calculation says nothing about the occupation of all
modes or the zero-mode quantum distribution.

An exact many-mode denominator budget illustrates another issue. With
`lambda(k)=4 sum_i sin^2(pi k_i/L)`,

\[
 S_L=\frac1{L^3}\sum_{k\ne0}\lambda(k)^{-3/2}
     =\frac1{2\pi^2}\log L+O(1).
\tag{3.8}
\]

Choose principal Fourier representatives. The difference between the lattice
summand and `(2pi |k|/L)^-3` is bounded after averaging, since its small-momentum
singularity is at most `C/|q|`, integrable in three dimensions. Comparing unit
cubes to the radial integral shows
`sum_{0<|k|<=cL}|k|^-3=4pi log L+O(1)`; its comparison error sums the gradient
`O(|k|^-4)` and is finite. The remainder of the Brillouin zone is bounded.
This proves (3.8).

If a proposed perturbative error estimate requires `S_L/beta -> 0`, it does
not close on `beta asymp log L`. **We have not shown that an actual Wilson
self-energy equals this sum.** Gauge cancellations, running couplings, and
source projections must be calculated, not inferred from denominator power
counting. Maxwell has the same free denominator, so (3.8) alone is not a
non-Abelian mechanism.

## 4. NI4: bare magnetic preparation and the actual Perron vacuum separate

This is an actual interacting compact Wilson statement, on the explicit
one-site spatial torus of ETD38-SK3–SK7. Its small period is part of its scope;
it is not substituted for the target growing periodic lattice.

Take three SU(2) link variables `U_i=(u_{i0},u_i)` and all three commutator
plaquettes. Their exact magnetic deficit is

\[
 V(U)=2\sum_{i<j}|u_i\times u_j|^2.
\tag{4.1}
\]

Use normalized product Haar measure `dU`, the actual normalized Wilson
kinetic convolution `K_beta`, `M_beta=e^{-beta V/2}`, and
`A_beta=M_beta K_beta M_beta` on the full Gauss-invariant space. Let its
positive normalized Perron vector be `Omega_beta`. Distinguish the two laws

\[
 d\mu_\beta=Z_\beta^{-1}e^{-\beta V}\,dU,
 \quad Z_\beta=\int e^{-\beta V}\,dU,
 \qquad d\pi_\beta=\Omega_\beta^2\,dU.
\tag{4.2}
\]

The first is the normalized square of the trial state `M_beta 1`. The second
is the actual transfer vacuum law; they have not been identified.

### 4.1 Inherited actual input

ETD38-SK7, using the actual SK3 variational upper bound and its transfer-form
coercivity, proves the draft estimate

\[
 \mathbb E_{\pi_\beta}\sum_i|u_i|\le C_\pi\beta^{-1/3}
 \qquad(\beta\ge1).
\tag{4.3}
\]

For example its displayed constants give
`C_pi=(9sqrt(2)+6) C_*+3sqrt(2)` when
`1-lambda_0(A_beta)<=C_* beta^-1/3` holds. This packet uses only (4.3), not
SK7's stronger exponential cap estimate. The full noncommutative transfer
proof has not been independently redone here. Every conclusion below carries
this explicit inherited PROVED-DRAFT dependency.

### 4.2 Exact compact flat-valley volume lower bound

Write `U_i=(cos t_i, sin t_i n_i)` with `n_i in S^2`. Haar is the product of
uniform axis and angle density `(2/pi) sin^2(t) dt`.
Choose each `t_i in [pi/4,pi/3]`, let `n_1` be arbitrary, and choose `n_2,n_3`
within angle `alpha=1/(4sqrt(beta))` of `n_1`.

Each angle interval has probability at least `1/12`. Each axial cap has
probability `(1-cos alpha)/2 >= alpha^2/pi^2`. On this tube, the three pairwise
axis angles are at most `alpha,alpha,2alpha`; hence

\[
 V\le12\alpha^2=\frac3{4\beta}.
\]

Integrating only this subset of the original positive Haar integral gives

\[
 \boxed{Z_\beta\ge c_Z\beta^{-2},\qquad
 c_Z=\frac{e^{-3/4}}{12^3\,256\pi^4}>0.}
\tag{4.4}
\]

No Gibbs independence is assumed. The product structure used here is the
original Haar integration prior, with explicitly related axes inside the
chosen tube. This is the compact counterpart of estimating near-commuting
volume before making a saddle approximation; [S4, §§2–3 and Appendix A]
provided the primary proof mechanism for this reattack.

### 4.3 Eight-center caps and quantitative measure separation

Let `E_delta={max_i |u_i|<=delta}`, `0<delta<=1/2`. It contains the neighborhoods
of all eight center triples, not just the identity. For one link,

\[
 \Pr_{\mathrm{Haar}}(|u|\le\delta)
 =\frac4\pi\int_0^{\arcsin\delta}\sin^2t\,dt\le4\delta^3.
\]

Since `e^{-beta V}<=1`, (4.4) gives

\[
 \mu_\beta(E_\delta)\le64c_Z^{-1}\beta^2\delta^9.
\tag{4.5}
\]

Markov's inequality applied to (4.3) gives, without any link independence,

\[
 \pi_\beta(E_\delta^c)\le C_\pi\beta^{-1/3}/\delta.
\tag{4.6}
\]

Take `delta=beta^(-7/30)`, for beta large enough that `delta<=1/2`. Both bounds
have power `beta^-1/10`. With the convention
`TV(mu,pi)=sup_E |mu(E)-pi(E)|`,

\[
 \boxed{\operatorname{TV}(\mu_\beta,\pi_\beta)
 \ge1-(64c_Z^{-1}+C_\pi)\beta^{-1/10}\longrightarrow1.}
\tag{4.7}
\]

Let `phi_beta=M_beta 1/sqrt(Z_beta)`. Both states are physical and positive.
Cauchy–Schwarz separately on `E_delta` and its complement gives

\[
 |\langle\phi_\beta,\Omega_\beta\rangle|
 \le\sqrt{\mu_\beta(E_\delta)}+\sqrt{\pi_\beta(E_\delta^c)}.
\]

Consequently the actual squared vacuum overlap satisfies

\[
 \boxed{|\langle\phi_\beta,\Omega_\beta\rangle|^2
 \le(8c_Z^{-1/2}+\sqrt{C_\pi})^2\beta^{-1/10}\longrightarrow0.}
\tag{4.8}
\]

The constants are deliberately coarse; these are asymptotic mathematical
bounds, not practically sharp numerical preparation estimates.

### 4.4 A paid actual lower bound on the magnetic-seed Rayleigh quotient

The next strengthening was developed jointly with the temporal-preparation
agent after it suggested paying the seed Rayleigh quotient. It is a downstream
return of NI4, counted as **zero additional ETD cycles**.

First the lower bound (4.4) has a matching power upper bound:

\[
 \boxed{Z_\beta\le13\beta^{-2}.}
\tag{4.10}
\]

By symmetry partition into the three regions in which `r_1=|u_1|` is maximal.
Fix its axis and radius. Positivity of the third commutator gives

\[
 V\ge2r_1^2(|u_{2,\perp}|^2+|u_{3,\perp}|^2).
\]

For `r_1<=1/2`, each remaining link lies in the vector ball of radius `r_1`.
Normalized SU(2) Haar projected to its vector part has density
`1/[pi^2 sqrt(1-|u|^2)]`; it is at most `2/(sqrt(3)pi^2)` in this ball.
The perpendicular Gaussian integral and parallel interval of length `2r_1`
therefore give, for each link,

\[
 J_\beta(r_1)\le\frac{2}{\sqrt3\pi\beta r_1}.
\]

The first-link radial density is at most `8r_1^2/(sqrt(3)pi)`. Integrating
`3 J_beta(r_1)^2` against that density over `[0,1/2]` yields at most
`16/(sqrt(3)pi^3) beta^-2`.

For `r_1>=1/2`, discard the other maximal-radius constraints. The projection
of uniform `S^3` onto any two real coordinates is exactly the uniform unit
disk. Thus each perpendicular integral is

\[
 \frac{1-e^{-2\beta r_1^2}}{2\beta r_1^2}
 \le\frac{2}{\beta}.
\]

The contribution, including the three choices of maximal link, is at most
`12 beta^-2`. Since `12+16/(sqrt(3)pi^3)<13`, (4.10) follows.

Now let `k_beta(h)=e^{beta Re(h)}/F_0(beta)` be one normalized original
Wilson kinetic increment. The ball of group angle
`t<=d/sqrt(beta)`, with `d=1/4`, has probability at least `p_d>0` independent
of `beta>=1`. A completely explicit choice is

\[
 C_F=\frac{\pi^{5/2}}{2^{5/2}},\qquad
 p_d=\frac{8d^3e^{-d^2/2}}{3\pi^3C_F}.
\tag{4.11}
\]

Indeed, `cos t<=1-2t^2/pi^2` and `sin t<=t` on `[0,pi]` imply
`F_0(beta)<=C_F e^beta beta^-3/2`; on the indicated smaller ball use
`cos t>=1-t^2/2` and `sin t>=2t/pi`. Integrating the normalized Haar angle
density proves (4.11). The three original increments are independent in the
product kinetic convolution before Gauss restriction. Because the functions
used here are Gauss invariant, inserting the Gauss projector leaves this
matrix element unchanged.

Take the compact tube used in (4.4). If all three increments lie in these
balls, each vector part changes by at most `d/sqrt(beta)`. A pairwise cross
product changes by at most `2d/sqrt(beta)`. Initially each cross product has
norm at most `1/(2sqrt(beta))`, so after the increments all three cross
products have norm at most `1/sqrt(beta)` and the new magnetic deficit is at
most `6/beta`. Initially it was at most `3/(4beta)`.

Let `c_vol=1/(12^3 256 pi^4)`. Using this explicit subset of the exact positive
kernel integral, and then (4.10), gives

\[
 \langle\phi_\beta,A_\beta\phi_\beta\rangle
 =Z_\beta^{-1}\langle e^{-\beta V},K_\beta e^{-\beta V}\rangle
 \ge c_0,
 \quad
 c_0=\frac{c_{\rm vol}e^{-27/4}p_d^3}{13}>0.
\tag{4.12}
\]

This uses the original actual kinetic increments and magnetic factors. No
unknown spectral gap or actual vacuum overlap lower bound was assumed.

### 4.5 Sublogarithmic temporal dressing cannot repair this seed

Normalize the true propagated seed
`phi_{beta,N}=A_beta^N phi_beta/||A_beta^N phi_beta||`, for integer `N>=0`.
The actual operator obeys `0<=A_beta<=I`. Its spectral probability measure
in `phi_beta`, Jensen's inequality, and (4.12) give, for `N>=1`,

\[
 \langle\phi_\beta,A_\beta^{2N}\phi_\beta\rangle
 \ge\langle\phi_\beta,A_\beta\phi_\beta\rangle^{2N}
 \ge c_0^{2N}.
\]

Since `lambda_0(A_beta)<=1`, the exact Perron component and (4.8) imply

\[
 \boxed{|\langle\Omega_\beta,\phi_{\beta,N}\rangle|^2
 \le C\beta^{-1/10}c_0^{-2N}.}
\tag{4.13}
\]

In particular, for any integer depth `N(beta)=o(log beta)`,

\[
 |\langle\Omega_\beta,\phi_{\beta,N(\beta)}\rangle|^2\longrightarrow0.
\tag{4.14}
\]

This is an actual-law necessary-depth obstruction for this concrete seed on
this graph. It is not a sufficient preparation depth, is not a growing-torus
estimate, and is much weaker than a sharp spectral preparation theorem.
The explicit `c_0` is small, so the finite-beta bound is deliberately coarse.

### 4.6 Abelian contrast and precise meaning

On the corresponding one-site U(1) commutator graph, all commutators are
identically one. Thus `V=0`, `M=1`, and the normalized positive kinetic
convolution has constant Perron vector. Exactly

\[
 \mu_\beta=\pi_\beta=\mathrm{Haar},\qquad
 |\langle\phi_\beta,\Omega_\beta\rangle|^2=1.
\tag{4.15}
\]

The SU(2) distinction is the kinetic cost of transverse commutator confinement,
not noncommutativity as a label alone. Both flat-valley entropy and actual
kinetic uncertainty matter. The result rules out `M1` as an asymptotically
accurate vacuum vector in this explicit interacting graph. It does not rule
out temporal dressing, a multi-dimensional trial space, or an appropriately
prepared joint boundary state. It provides no lower bound on a continuum mass.

## 5. What must be paid next

An actual growing-torus preparation must retain commuting holonomies, the
rank-changing charged zero layer, residual global Gauss singlets, all relevant
electric center sectors, and their coupling to nonzero Fourier modes. A
normal determinant can supply (2.6) as a reference, but does not provide the
needed operator comparison. The bare magnetic distribution cannot simply
stand in for the quantum toron distribution, as §4 demonstrates on a genuine
interacting finite graph.

The remaining task is an actual joint `beta,L` estimate of a prepared physical
subspace and its complete non-vacuum transfer norm. It must control nonlinear
mode coupling and its volume-dependent renormalization, including the quartic
layer, without assuming the desired global vacuum structure. No statement in
this packet supplies that missing estimate.

## 6. Verification and event accounting

`checks.py` independently constructs original plaquettes and covariant
differences, diagonalizes the latter, evaluates continuous subordination and
Haar integrals, and checks exact rational exponents. These are diagnostics of
the displayed formulas. They are not computer-assisted inequalities over all
parameters, a full Gibbs simulation, or the target physical spectrum.

The packet records four distinct reattacks NI1–NI4, with NI3's quartic
coercivity itself credited entirely to the inherited SK4 result. The root may
deduplicate NI3 together with NI2 if its aggregation policy demands a single
normal/quartic mechanism. No count is claimed for (3.7)–(3.8), the Abelian
contrast, source refreshes, check cases, or downstream corollaries. This packet
alone does not meet the user's requested twenty independent strict cycles.

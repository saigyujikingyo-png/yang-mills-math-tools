# Sector time amplification from a neutral purity and a small seam dictionary

2026-12-06. A finite positive-transfer theorem and a Wilson-specific
Fourier-positive adapter. These results amplify *thermal time at fixed
spatial volume*. They are not a spatial gluing theorem and do not establish
the required uniform Wilson inputs or a four-dimensional mass gap.

## 1. Exact setting

Let A be a positive self-adjoint compact transfer commuting with the three
center involutions. Write A_e for its restriction to electric character
e in (Z2)^3, and choose a circumference t>0 for which all traces below are
finite. Define

    Z_e(t)=Tr A_e^t,  Z(t)=sum_e Z_e(t),
    p_e(t)=Z_e(t)/Z(t),
    r_e(t)=Z_e(t)/Z_0(t) (e nonzero),
    R(t)=sum_(e nonzero) r_e(t),
    u_0(t)=Z_0(2t)/Z_0(t)^2.

The subscript 0 denotes the neutral electric sector, not the whole
magnetically periodic theory. A magnetic background can be held fixed
throughout. The neutral trace is assumed nonzero.

Here **positive means positive semidefinite as an operator**, not merely
self-adjoint or entrywise positive in a selected representation basis.
The finite Wilson construction A=M K M has this property because the
electric convolution K is positive and the magnetic multiplier M is real
positive, even in a static signed-plaquette background. It does not need
an even lattice length to rescue operator positivity. If starting only
from a self-adjoint transfer that might have negative eigenvalues, first
pass to an even power B=A^(2s) and apply these statements to B; the
one-step norm conclusion must then be interpreted through that even
power. All sector ratios and the neutral purity must refer to the same
actual transfer, magnetic background, and heat time. Changing the
quantization direction requires a separate explicit matching argument.

## 2. A complete density-of-states bound from one-time sector traces

For every real n>=2,

    r_e(nt) <= r_e(t)^n / u_0(t)^(n-1),                 (A.1)
    R(nt) <= sum_e r_e(t)^n / u_0(t)^(n-1).             (A.2)

Proof. For any nonnegative eigenvalue list, sum_j x_j^n <= (sum_j x_j)^n.
This bounds the charged numerator. In the neutral denominator put
q_j=lambda_(0,j)^t/Z_0(t). Jensen's inequality for the probability q_j
and the convex function x^(n-1) gives

    sum_j q_j^n >= (sum_j q_j^2)^(n-1)=u_0(t)^(n-1).

Multiplying by Z_0(t)^n proves (A.1). This uses the full heat trace and
therefore pays all charged degeneracies; no separate finite-dimensional
state count or actual Perron eigenvalue is assumed.

In particular, if u_0(t)>=u_*>0, R(t)<=R_*, and every r_e(t)<=r_*<u_*,

    R(nt) <= R_* (r_*/u_*)^(n-1).                      (A.3)

Individual certified upper bounds r_e<=b_e instead give the sharper
alternative sum_e b_e^n/u_*^(n-1). Taking the minimum of valid bounds
is allowed. The condition on the largest individual sector ratio can
hold even when R(t)>1.

This also implies a genuine finite-volume *charged-sector* spectral bound:

    ||A_e||/||A_0|| <= (r_e(t)/u_0(t))^(1/t).           (A.4)

Indeed the neutral Gibbs maximum weight is at least its purity, whereas
the charged largest eigenvalue contribution is at most its trace.
Equation (A.4) concerns a ratio to the actual neutral Perron root; it does
not replace that root by the absolute-value shadow of a signed matrix.

### 2.1 A direct full-space coarse-step contraction

If u_*>1/2 and every charged ratio is at most r_*<u_*, these inputs
already imply a simple neutral full Perron eigenvalue and a contraction
at the original time t:

    ||(A/ell_0)^t on the vacuum-orthogonal space||
       <= max(1-u_*, r_*)/u_* <1.                    (A.4a)

Indeed the charged maximum contribution is at most r_* Z_0(t), strictly
below u_* Z_0(t), which is a lower bound on the neutral maximum
contribution. The full Perron root is therefore neutral. Its neutral
Gibbs weight exceeds 1/2, which also rules out a degenerate top eigenvalue.
For the neutral sector, its largest Gibbs weight is at least u_*, so the
sum of all other neutral weights is at most 1-u_*. Their largest transfer
eigenvalue relative to the neutral Perron is at most (1-u_*)/u_*.
The charged bound is r_*/u_* by (A.4). Taking the direct-sum maximum
proves (A.4a), including all rare modes and all seven charged sectors.

Thermal time amplification is needed only if a later interface demands
the stronger small-full-purity threshold. It is not necessary for this
coarse-step norm bound. A physical continuum conclusion still requires
the input bounds at a fixed physical t with uniform constants and the
appropriate volume/continuum-family assumptions.

For the actual finite Wilson positivity-improving kernel, take the normalized
positive Perron function psi_0 and d pi=psi_0^2 dHaar. Multiplication
U f=psi_0 f is a unitary map from L2(pi) to the physical Hilbert space,
and the Doob transfer is P f=psi_0^(-1) A(psi_0 f)/ell_0. Since U1=psi_0,
U maps the full centered source space to psi_0-orthogonal states. Therefore
(A.4a) is exactly the centered L2(pi) norm bound for P^t. The neutral
electric-sector label 0 must not be confused with the project's centered
physical space H_0: the latter includes all charged sectors, which are
explicitly included in the direct-sum maximum above.

### 2.2 A volume limitation: a massive neutral control

This purity criterion is sufficient, not necessary, for a gap. It should
first be paid on a fixed physical finite box with uniformity in lattice
refinement. Requiring the whole-box neutral purity to stay above 1/2 at
a fixed physical heat time in arbitrarily large volumes is generally too
strong, even for a theory with a known positive mass.

For an exact control, take N independent neutral harmonic oscillators with
H_N=m sum_(i=1)^N a_i^* a_i and m>0. The gap equals m and the normalized
transfer's centered norm at time t is exp(-mt), independent of N. Yet,
with q=exp(-mt),

    Z_N(t)=(1-q)^(-N),
    u_0,N(t)=[(1-q)/(1+q)]^N ->0 as N->infinity.

For example q=1/4 has centered norm 1/4 at every N, while the purity
equals (3/5)^N and already falls below 1/2 at N=2. All states here are
neutral, so a finite center projection cannot fix the issue.

Thus a finite-box purity certificate still requires a separate
excitation-sensitive spatial/boundary extension, or another direct
volume-uniform norm argument. Increasing heat time to suppress an
extensive density of states does not by itself prove such an extension.
No uniform positive lower bound on global finite-temperature purity is
proposed as a necessary physical mass-gap condition.

## 3. Purity increases with heat time

For any fixed sector with positive trace, u_e(s)=Z_e(2s)/Z_e(s)^2 is
nondecreasing in s. For a finite spectrum, f(s)=log Z_e(s) is convex and

    d/ds log u_e(s)=2[f'(2s)-f'(s)] >=0.

For an infinite compact spectrum, first truncate the positive eigenvalue
list. The same inequality holds for every truncation, and convergence of
Z at the endpoints passes it to the limit. Rescaling A does not affect u.
This avoids assuming a differentiable trace at a trace-class endpoint.

The exact full-versus-neutral identity consequently yields

    psi_full(nt)
       =psi_0(nt)+2log(1+R(nt))-log(1+R(2nt))
       <= -log u_* +2log[1+R_* (r_*/u_*)^(n-1)].       (A.5)

This is a finite thermal-time amplification certificate. The spatial
volume and magnetic background do not change. A fixed n independent of
cutoff and spatial volume is available only if the premises have uniform
strict margins. It does not supply the missing Wilson bounds on those
premises and does not validate a chimney finite-size criterion.

## 4. Three independent center seams suffice for useful explicit inputs

For ordinary theta=0 Wilson weights at an actual integer lattice
circumference t, all temporal-twist integrals are positive. The same
argument at any other time requires a separately proved positive-integral
representation; a general fractional power of a PSD transfer does not
automatically have one. At these Wilson times the normalized Fourier
coefficients

    f(k)=Z(k,m;t)/Z(0,m;t)=sum_e (-1)^(e.k) p_e

satisfy 0<f(k)<=1, f(0)=1. The upper bound follows from the commuting
unitary trace estimate. Let c_i=f(e_i), q_i=(1-c_i)/2. These q_i are
the probabilities of e_i=1 in the electric character distribution.

Set s=sum_i q_i, b=max_i q_i. The union bound and single-event inclusion
give, whenever a=1-s>0,

    p_0>=a, R<=s/a, r_max<=b/a.                       (A.6)

Thus three moderate seam bounds plus u_* can be fed directly into (A.3).
When s<=1/2, the lower bound p_0>=1-s is sharp even under Fourier
nonnegativity: take p_0=1-s and p_(unit i)=q_i, with all other p_e zero.
Boundary zero spectra can be approached by strictly positive examples.

Fourier positivity supplies additional bounds when the union estimate is
weak. Exact Fourier inversion gives

    p_0-p_e=(1/4) sum_(k:e.k=1) f(k)
            >=(1/4)sum_(i:e_i=1)c_i.                 (A.7)

Define

    a_- = max(1-s, (1+sum_i c_i)/8),
    a_+ = min_i(1-q_i),
    b_e = min( min_(i:e_i=1) q_i/a_-,
               1-sum_(i:e_i=1)c_i/(4a_+) ).          (A.8)

Then p_0>=a_->0, p_0<=a_+, r_e<=b_e, and
R<=min((1-a_-)/a_-,sum_e b_e). All quantities are dimensionless and
computable from three center insertion ratios. For c=min_i c_i, a simple
consequence is

    r_max <= (2+c)/(2+2c) <1.                         (A.9)

The stronger bound from (A.8) should normally be used. To amplify using
(A.3), its r_max upper bound must still be strictly below u_*.
Strict positivity of c at each finite lattice is not a cutoff-uniform
lower bound on c; the UV near-degenerate examples can have c tending to
zero, precisely where this criterion loses its uniform margin.

The neutral purity input may be obtained, conditionally, from the earlier
coordinate-even magnetic comparison and a projected heat-trace bound.
The three seams here are in the *original time quantization*. They must
not be identified with the spatial-cut odd ratios in the magnetic
free-energy decomposition without a separate change-of-direction argument.

### 4.1 Certified interval inputs

Suppose certified intervals give

    0 <= c_i^- <= f(e_i) <= c_i^+ <= 1.

Bounds can first be intersected with the known Wilson range [0,1]. Put

    q_i^+=(1-c_i^-)/2,
    a_- = max(1-sum_i q_i^+, (1+sum_i c_i^-)/8),
    a_+ = min_i (1+c_i^+)/2,
    b_e = min( min_(i:e_i=1) q_i^+/a_-,
               1-sum_(i:e_i=1)c_i^-/(4a_+) ).         (A.10)

Then exactly the same certified statements hold:

    p_0 >= a_-, p_0 <= a_+, r_e <= b_e,
    R <= min((1-a_-)/a_-, sum_e b_e).

The first lower bound is a union bound and the second follows from Fourier
positivity. For the second term of b_e use the lower bound on p_0-p_e
and the **upper** bound a_+ on p_0. In particular a lower bound c_i^-
must not be substituted for c_i^+ in a_+. Doing so could make a claimed
upper bound on p_0 invalid.

If only q_i<=q_i^+<=1/2 is given, the safe simple adapter is

    c_* = min_i(1-2q_i^+),
    a_- = max(1-sum_i q_i^+, (1+sum_i(1-2q_i^+))/8),
    R_* = (1-a_-)/a_-,
    r_* = min( max_i q_i^+/a_-, (2+c_*)/(2+2c_*) ).  (A.11)

The last term is justified by monotonicity of (A.9) as a function of the
actual minimum seam coefficient; it does not pretend that c_* supplies
an upper interval endpoint. Equations (A.10) or (A.11) can feed (A.3)
and (A.4a) directly. The budget examples below use (A.11), so their
listed q_i values are valid one-sided upper bounds, not required exact
measurements.

## 5. One C123 seam can miss three other charged sectors

On the eight-dimensional group algebra of G=(Z2)^3, use translations as
the three center operators. Assign Fourier eigenvalues

    lambda_0=1;
    lambda_e=a for nonzero e with e.(111)=0;
    lambda_e=b for e.(111)=1;
    0<b<a<1.

The convolution transfer has strictly positive kernel entries:
(1+3a+4b)/8 at identity, (1+3a-4b)/8 at 111, and (1-a)/8 at
the other six group elements. It is positive definite and has a unique
neutral Perron eigenvalue. Every temporal insertion trace is positive:
it is 1+3a^t-4b^t at 111 and 1-a^t at the other six nonzero cuts.

Nevertheless r_(C123 odd)(t)=4b^t/(1+3a^t) can be arbitrarily small
while the full trace has three additional near-vacuum C123-even charged
states and psi_full approaches log4 when a tends to 1 and b tends to 0.
The three coordinate seams detect them. This is an exact positive-kernel
countermodel to incomplete center dictionaries, not a Wilson counterexample.

## 6. Coordinate magnetic ordering does not control the thermal curvature

There is a separate eight-state positive-kernel family

    A(q)=q I+(1-q)J/8, 0<q<1,

whose neutral eigenvalue is 1 and seven charged eigenvalues are q.
Choose A_periodic=A(q0), A_twisted=c A(qm), with c<=1 and c qm<=q0.
For every time t and every coordinate-even projector Pi_S,

    Z_(S,twisted)(t)<=Z_(S,periodic)(t).

All temporal twist traces are positive. Each log trace is convex.
Both neutral purities equal 1, and the neutral free energy is exactly
linear in t. Yet the full periodic purity can be arbitrarily near 1/8
by taking q0 near 1, while the twisted purity can be near 1 by taking qm
small. Thus even the complete coordinate-order family does not pay
neutral-to-full recovery by itself.

Moreover c can be chosen small with qm>q0. Coordinate ordering still
holds, but 2F(t)-F(2t)=psi_periodic(t)-psi_twisted(t) is then negative;
with qm<q0 it is positive. Hence ordering and log-convexity alone provide
no sign for the full thermal curvature. The linear vacuum cost cancels
exactly but no new coercivity follows from that cancellation.

These are countermodels to abstract inference, not physically consistent
four-dimensional Wilson families in all rotated directions. A Wilson
geometric or dynamical estimate can impose more structure and must be
proved explicitly.

## 7. Exact controls

`sector_time_controls.py` uses Fraction arithmetic to test (A.1)-(A.8),
purity monotonicity at integer times, strictly positive group-convolution
countermodels, and rational sufficient time budgets. Its examples of
moderate seam inputs are illustrative premises, not Monte Carlo estimates
for the actual Wilson theory. A rational test uses

    -log u_*+2log(1+R_bound)
      <=(1-u_*)/u_*+2R_bound.

Comparing the latter with 1/4097 uses exact rational arithmetic. The
threshold is a calibration inherited from the project, not an established
chimney spatial-ascent threshold.

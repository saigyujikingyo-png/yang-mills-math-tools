# Complete theta-graph basis and practical magnetic transfer

2026-12-06. Follow-up to the exact shared-edge identities at repository
baseline `a50bf5f`. This packet supplies the complete angular basis, a
matrix-free numerical implementation, and independent checks of the
separate rational full-trace certificate. The numerical eigenvalues in
this file are diagnostics, not interval certificates.

## 1. Configuration and the complete electric basis

The graph has two squares, seven edges, six vertices and two independent
cycles. Let A and B be the two outer three-edge paths and C the shared
edge, all oriented between the same vertices. Use

    U=A C^(-1),   V=B C^(-1),
    x=ReTr(U)/2, y=ReTr(V)/2,
    z=axis(U).axis(V).

The second oriented plaquette is V^(-1), with the same half trace y.
The outer loop has

    c=ReTr(U V^(-1))/2=xy+sqrt(1-x^2)sqrt(1-y^2)z.

The variables U,V are independent Haar before magnetic weighting and are
identified under simultaneous conjugation. Thus the invariant measure is

    (2/pi)^2 sqrt(1-x^2)sqrt(1-y^2) dx dy dz/2.

Keeping z is essential. A function of x,y alone does not form an invariant
subspace of the shared-edge electric transfer.

For spins a,b,c_s, let P_(c_s) be the diagonal-spin projector in
`V_a tensor V_b`, with `|a-b|<=c_s<=a+b` and integer a+b+c_s. The functions

    Phi_(a,b,c_s)(U,V)
      =sqrt((2a+1)(2b+1)/(2c_s+1))
         Tr[P_(c_s)(D_a(U) tensor D_b(V))]

are a complete orthonormal gauge-invariant basis. Orthogonality follows
from matrix-element orthogonality and `Tr P_(c_s)=2c_s+1`.
Multiplicity-free SU(2) fusion supplies one vector for each admissible
triple; this includes relative-holonomy modes.

With `r_n(beta)=I_(n+1)(beta)/I_1(beta)` and `n=2a,m=2b,q=2c_s`,

    K Phi_(a,b,c_s) = r_n(beta)^3 r_m(beta)^3 r_q(beta) Phi_(a,b,c_s).

The edge counts 3,3,1 are retained. A rectangular cutoff n,m<=N contains
**every** shared label q=|n-m|,|n-m|+2,...,n+m. Its dimension is

    sum_(k=1)^(N+1) k^2 = (N+1)(N+2)(2N+3)/6.

## 2. Gegenbauer/angular basis: no large Wigner-D matrices

Define normalized radial functions, for 0<=ell<=n,

    R_(n,ell)(x)=N_(n,ell) (1-x^2)^(ell/2) C_(n-ell)^(ell+1)(x),
    N_(n,ell)=2^ell ell! sqrt((n-ell)!(n+1)/(n+ell+1)!).

Then `integral R_(n,ell)^2 (2/pi)sqrt(1-x^2) dx=1`. The complete angular
basis is

    Q_(n,m,ell)=R_(n,ell)(x) R_(m,ell)(y) sqrt(2ell+1) P_ell(z),
    ell=0,...,min(n,m).

Each fixed n,m block has exactly the same dimension as the admissible
shared-spin block. The orthogonal transform is the Racah matrix

    S_(ell,c_s)=(-1)^(a+b+c_s+ell)
      sqrt((2ell+1)(2c_s+1)) { a b c_s ; b a ell }.

The l=0 entries are positive `sqrt((2c_s+1)/((2a+1)(2b+1)))`.
Changing to V^(-1) coordinates flips the angular basis by (-1)^ell;
electric off-diagonal signs must change with it. Magnetic blocks do not.

### 2.1 A direct differential derivation of the shared Casimir

Simultaneous right rotations of U,V preserve the outer-loop variable c.
With the fundamental generators normalized to Casimir 3/4, their sum has
quadratic Casimir

    C_shared = [-(1-x^2) partial_x^2 -(1-y^2) partial_y^2
                -2(c-xy) partial_x partial_y
                +3x partial_x+3y partial_y]/4,          (C)

where derivatives hold c fixed. For example, a right generator satisfies
`D_i x=-u_i/2`, `D_i y=-v_i/2`, and `sum_i D_i^2 x=-3x/4`.

Although Q is written using square roots, its solid-angular factor

    [(1-x^2)(1-y^2)]^(ell/2)
      P_ell((c-xy)/sqrt((1-x^2)(1-y^2)))

is a polynomial in x,y,c. Substitution into (C), using the Gegenbauer
derivative/three-term relations and the Legendre recurrence, gives the
following tridiagonal matrix on fixed n,m:

    D_ell = [n(n+2)+m(m+2)]/4 - ell(ell+1)/2,

    C_(ell,ell+1)
      = -(ell+1) sqrt([ (n+1)^2-(ell+1)^2 ]
                      [ (m+1)^2-(ell+1)^2 ])
          /[2 sqrt((2ell+1)(2ell+3))].                 (J)

Its eigenvalues are exactly c_s(c_s+1), the admissible shared spins.
Numerically diagonalizing these tiny tridiagonal blocks is much cheaper
than evaluating a large collection of Wigner-D matrices. Column phases
do not affect K. The code verifies the labels before using the exact
Bessel electric multipliers.

## 3. Magnetic multiplication separates within each angular block

Retain the ordinary two-plaquette multiplier

    M=exp(lambda(x+y)/2),   T=M K M,

with lambda=beta in the isotropic finite model. In the Q basis M^2 is
block diagonal in ell. Its ell block is the tensor product of two radial
matrices,

    A_ell[n,n']=integral R_(n,ell)(x) R_(n',ell)(x)
                    exp(lambda x) (2/pi)sqrt(1-x^2) dx.

After extracting the radial factors, these are Gauss-Jacobi integrals
with weight `(1-x^2)^(ell+1/2)`. The code works with
`Abar_ell=exp(-lambda) A_ell`. Hence the full spectral operator is scaled
by exp(-2lambda), a scalar that cancels from all eigenvalue ratios.

For a coefficient matrix X in a fixed ell block, magnetic application is
simply `Abar_ell @ X @ Abar_ell.T`. Electric application mixes ell only
within each fixed n,m block. This supplies a fast matrix-free
`K_N^(1/2) Mbar^2 K_N^(1/2)` without dropping the relative axis.

The finite-rank approximation is `Tbar_N=Mbar K_N Mbar`, with Mbar kept
as an exact multiplication operator. Its nonzero spectrum equals the
finite operator just described. Since `||Mbar||=1`,

    0 <= Tbar-Tbar_N,
    ||Tbar-Tbar_N|| <= r_(N+1)(beta)^3.                (Tail)

Outside the rectangle at least one outer label is larger than N, and all
other electric multipliers are at most one. Tail is an analytic operator
bound, not a floating-point integration/eigensolver error certificate.

## 4. Actual Perron factor is retained

If phi_N is the normalized leading vector of the finite spectral operator,
put `q_N=K_N^(1/2)phi_N`. The corresponding finite-rank eigenfunction and
one-arm pair factor are

    psi_N = Mbar q_N/sqrt(ell_0^N),
    F_N   = Mbar psi_N=Mbar^2 q_N/sqrt(ell_0^N).

With the explicit `--save-perron --output PATH` option, NPZ files store q_N and the full (n,m,ell) indices; the implementation
does not replace F_N by M. `evaluate_perron_data` evaluates this function
at any x,y,z, preserving the relative axis and the exact exponential
magnetic factor. It does not clip negative values or assert pointwise
positivity of a finite-rank approximant. The true positive Perron vector
belongs to the full operator, and relative errors on rare configurations
require additional control before using these approximants in clocks.

As an example of retained relative-axis dependence, at beta=lambda=8,
N=20, x=y=0.5, the scaled F_N values for z=-1,0,1 are approximately
0.00288889729226, 0.00376913904412 and 0.00480555022286. These are
evaluation diagnostics, not probability estimates or uniform bounds.

## 5. Numerical results and independent trace comparison

Using N=20, 120 Jacobi nodes and the full 3311-dimensional basis:

| beta=lambda | rho=ell_1/ell_0 | -log rho | trace/trial(M)-1 |
|---:|---:|---:|---:|
| 1 | 0.002966576176190714 | 5.820346793785 | 0.006099246816836601 |
| 2 | 0.02314278535440752 | 3.766072194780 | 0.05121870216155022 |
| 4 | 0.04589670730758004 | 3.081361900707 | 0.14107231543578092 |
| 8 | 0.04391387883474826 | 3.125524862287 | 0.17738108826153232 |
| 16 | 0.04360424204294155 | 3.132600838797 | 0.19476295676617172 |

The trace/trial values agree with the independently implemented root
probe and the rational full-trace certificate's target quantities.
The first excited vector is exchange symmetric, and the next is exchange
antisymmetric in every listed case. A generic deterministic random
starting vector was used: a symmetric Lanczos start could miss an
antisymmetric first excitation in another regime.

For beta=1,2,4,8 the ratios change by less than 6e-16 between N=12/Q=80
and N=20/Q=120. The N=20 analytic operator tail is at most 4.70e-31 at
beta=8 and 1.21e-18 at beta=16. Eigensolver residuals are at most 5.2e-17.
These small diagnostics do not replace a proof of all numerical errors;
the separate exact rational trace certificate supplies the accepted
coarser upper bounds.

## 6. Independent validation completed

- 55 exact symbolic identities compare differential operator (C) on the
  full polynomial Q basis with tridiagonal formula (J), n,m<=4.
- The tridiagonal matrix was independently reconstructed from exact
  SymPy 6j symbols for n,m<=5; the final floating comparison differs by
  at most 1.78e-15.
- 532 recoupling-square entries from the rational certificate's Jacobi
  recurrence equal exact `(2c_s+1)(2ell+1){a b c_s;b a ell}^2`, n,m<=6.
- 280 radial moments from that certificate match an independent exact
  beta-integral evaluation that does not expand `(1-x^2)^ell` into
  Catalan moments.
- The previous normalized e0/e1 magnetic block and electric eigenvalues
  are reproduced, including their orientation signs.
- With lambda=0, the first three exact eigenvalues are `(1,p^4,p^4)`.
  Independent numerical runs at beta=1,2,4,8 agree within 8.9e-16.

The rational certificate code was also read line by line for its magnetic
normalization, positive-series remainder, trial-M lower bound and
infinite trace tail. No error was found. Its finite numerator and trial
denominator are both normalized by `E[M^2]=Z_4(lambda)^2`; that common
normalization is essential. This audit did not duplicate the root's
subsequent all-retained-label standard-library Racah check.

## 7. Reproduction

    python -I -B scalar/two_plaquette_spectrum.py
    python -I -B scalar/two_plaquette_basis_checks.py

Run from the repository root. Both commands print JSON by default. The
spectrum command defaults to all five beta values, N=20 and 120 quadrature
nodes. Perron coefficient files are reproducible optional diagnostics,
not an input to any accepted rational certificate.

Dependencies for this exploratory numerical packet: NumPy, SciPy and
SymPy. The separate rational acceptance certificate uses the Python
standard library. No four-dimensional production run, continuum limit,
uniform-volume conclusion, or Lean verification is asserted here.


The root replayed the five-coupling N20/Q120 computation and the independent
basis-check suite after repository integration. `SPECTRUM-NUMERICS.json` and
`BASIS-CHECKS.json` are those root outputs. The WORKER-labelled spectrum
files retain the independent worker's earlier convergence data, with
transient file locations removed. No floating spectrum is promoted to an
interval enclosure.

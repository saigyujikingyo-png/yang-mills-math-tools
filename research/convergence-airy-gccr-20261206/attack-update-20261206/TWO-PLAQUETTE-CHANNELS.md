# E4 independent audit and the first shared-edge recoupling

Subsequent status (2026-12-06): the full isolated two-square spectral gate is now certified at the specified couplings. See [the complete five-case packet](../two-plaquette-spectrum-20261206/README.md) and [the parallel THETA/Poisson proof](../THETA-CERTIFICATE.md). The early interface derivation below remains valid; its open finite-certificate task is historical. External-representation boundary and physical-scale uniformity remain open.

2026-12-06. Read-only audit of
`1c30b19f3ad780dea0f8858028061ccce63177d8`,
`research/convergence-airy-gccr-20261206/FULL-CLOCK-MAGNETIC.md`.
The E4 formulas were independently rederived. The new shared-edge identities were also checked by a second reviewer and the root before integration.

## 1. Verdict on the analytic E4 reduction

No algebraic error was found in the displayed E4 reduction. The following
points were independently rederived; this is an audit of the formulas, not
a reproduction or certification of the reported numerical integration.

1. **Hidden Gaussian and radial density.** For b=beta-t>=0 and |x|=|y|=1,
   `exp(b x.y)=exp(-b) E exp(sqrt(b) G.(x+y))` exactly. Given the hidden
   h=z+sqrt(b)G, the two arms are iid tilted Haar. Integrating their weights
   produces `Z_4(|h|)^2`. In four real dimensions, angular integration of
   `exp(h.z/b)` gives `Z_4(r rho/b)`, and radial Lebesgue measure gives rho^3.
   Hence the stated hidden radial density is correct. Constants depending
   only on b and r cancel in the normalized hidden expectation; none is an
   omitted rho-dependent Jacobian.
2. **Channel coefficient.** In `D_j tensor D_l`, the diagonal SU(2) action
   decomposes without multiplicity as L=|j-l|,...,j+l. Conditional averaging
   at h gives the factors `k_(2j+1)(rho) k_(2l+1)(rho)`. The hidden direction
   has vMF source `(r rho/b)q`; averaging its diagonal spin-L representation
   gives `k_(2L+1)(r rho/b) D_L(q)`. Thus the displayed nonnegative
   `a_(j,l,L)` is correct.
3. **Multiplication around the square.** After factoring `D_j(q) tensor
   D_l(q)`, each remaining matrix is a sum of the same projectors P_L.
   These projectors commute with every diagonal rotation. The four matrices
   therefore multiply by multiplying their scalar channels and their axes
   in the ordered holonomy Q. There is no missing factor 2L+1: that factor
   is already `chi_(2L+1)(identity)` when Q is identity.
4. **Orientation.** Reversing an edge means simultaneously replacing
   x,y,z by their quaternion conjugates. This is an orthogonal real
   change of variables, preserves x.y and z.(x+y), and changes the mark
   axis to its inverse. It justifies the all-forward square notation. On
   overlapping plaquettes one shared variable occurs in two words with
   opposite orientation, so one cannot independently repeat this change in
   the two words; the dual representation and recoupling must then stay.
5. **Source moments.** Exchange symmetry gives
   `g=Z_(Fw,F)/Z_(F,F)`. Expanding `(w(X)+w(Y))^2/4` gives exactly the
   displayed second moment. Reweighting the actual reference mark law by
   `Z_(F,F)` is necessary and correctly stated. The mark axes are independent
   Haar only under the reference law, not under this reweighted law.
6. **Spectral endpoints.** Put `D=sum K_d F_d^2`. Then
   `Ew=(sum K_d(Fw)_d F_d)/D`,
   `Ew^2=(sum K_d(Fw^2)_d F_d)/D`, and
   `Ew(X)w(Y)=(sum K_d(Fw)_d^2)/D`. These yield the stated V(0).
   Terminal iid arms give `V(beta)=(Ew^2-Ew(X)w(Y))/2`, exactly the
   displayed difference; no additional mean-subtraction term is missing.
7. **Perron reconstruction.** If phi is the leading vector of
   `K^(1/2) M^2 K^(1/2)`, then psi is proportional to `M K^(1/2)phi`
   and F=M psi is proportional to `M^2 K^(1/2)phi`, as stated.

Two exact limits cross-check the normalization. At b=0 all L channels
equal `k_(2j+1)(r) k_(2l+1)(r)` and the fusion rule restores two independent
arm partitions. At r=0,b>0 only L=0 remains, forcing j=l, and its scalar
is `k_(2j+1)(b)`. This agrees with direct electric convolution.

### Scope of this verdict

- The argument is for a single isolated square with the full positive
  Perron factor. It is consistent with the separate terminal-mark
  reduction and exact finite-rank spectral enclosure in
  `MAGNETIC-TRANSFER-AND-CLOCK.md`.
- Nonnegative channel scalars do not mean positive character values or
  positive recoupling amplitudes in an overlapping graph.
- Uniform approximation of continuous class F and Fw justifies the exact
  expression. A finite numerical approximation still needs denominator,
  quadrature, and Perron/truncation errors; the admitted negative
  denominator at beta=16 is a numerical stopping condition, not a physical
  negative probability.
- E4 measures a particular source and a finite graph. It supplies no
  source-uniform all-clock estimate, no fixed physical-volume limit, and
  no four-dimensional boundary-stability theorem.

## 2. Minimal next graph: two squares sharing one edge

There are seven edges, six vertices, and cycle rank two. Contract the
degree-two paths only as notation: A and B are the ordered products along
the two outer paths of length three, and C is the shared edge. Orient all
three paths from one shared endpoint to the other and define

    H1=A C^(-1),  H2=C B^(-1),  Hout=A B^(-1)=H1 H2,
    h1=ReTr(H1)/2, h2=ReTr(H2)/2, hout=ReTr(Hout)/2.

Gauge fixing a spanning tree leaves the two holonomies modulo simultaneous
conjugation. Their **relative axis** is a gauge-invariant variable. Joint
class functions of h1 and h2 alone do not cover all physical observables.

Let K be the normalized seven-link electric convolution and put

    p=I_2(beta)/I_1(beta),    q=I_3(beta)/I_1(beta).

For every beta>0 the following identities are exact:

    K h1=p^4 h1,   K h2=p^4 h2,   K hout=p^6 hout,
    K(h1 h2)=p^6 [q h1 h2+(1-q) hout/4].                 (S1)

### Proof of S1

The distinct outer paths carry fundamental representations, so together
their six edges contribute p^6. On C the product of two fundamental
representations decomposes into spins zero and one. Haar projection onto
the spin-zero shared channel is

    integral_C h(A C^(-1)) h(C B^(-1)) dC = hout/4.      (S2)

This is the elementary SU(2) matrix-element orthogonality identity. The
remaining function `h1 h2-hout/4` is pure shared spin one. Its multiplier
is q. The single-plaquette and outer-loop identities count four and six
fundamental edges respectively. This proves S1.

S1 gives an immediate obstruction to a two-independent-plaquette model.
Keep h1=h2=0 and choose the two purely imaginary holonomies with either
parallel or orthogonal axes. Their hout values differ, while h1 and h2 do
not. Since p>0 and q<1, `K(h1 h2)` differs. Hence the algebra of functions
depending only on the two separate trace variables is **not invariant**
under the exact electric transfer. This is already true before magnetic
weighting or a gap estimate.

## 3. A normalized shared-channel block and its magnetic mixing

Under product Haar measure the two holonomies H1,H2 are independent Haar.
Define

    e0=2 hout,
    e1=(8/sqrt(3)) (h1 h2-hout/4)
      =(2/sqrt(3)) (4h1 h2-hout).

These functions are orthonormal and

    K e0=p^6 e0,      K e1=p^6 q e1.                    (S3)

For a quick direct check write H1=(a,u), H2=(b,v), d=u.v. Then
`hout=ab-d`, and at fixed a,b the independent axes give
`E d=0`, `E d^2=(1-a^2)(1-b^2)/3`.
Using `E a^2=1/4` and `E a^4=1/8` yields

    E hout^2=1/4,
    E (4ab-hout)^2=3/4,
    E hout(4ab-hout)=0.

Now retain the actual two-plaquette magnetic multiplier

    M=exp(lambda(h1+h2)/2),

with lambda=beta for the isotropic finite graph. Set
`Z=Z_4(lambda)`, `m=Z_4''(lambda)/Z_4(lambda)`; at lambda=0 set m=1/4.
The exact 2 by 2 compression of M^2 in the shared-channel basis is

    <e0,M^2 e0> = (4/3) Z^2 (4m^2-2m+1),
    <e1,M^2 e1> = (4/9) Z^2 (28m^2-2m+1),
    <e0,M^2 e1> = (4/(3sqrt(3))) Z^2 (4m-1)(2m+1).     (S4)

These follow by integrating the displayed fixed-a,b moments against
`exp(lambda(a+b))`. They retain both plaquettes and the relative axis.

For lambda>0, m>1/4. To see this, integrate the sign of a first: the
law of |a| is tilted by cosh(lambda |a|), a strictly increasing function
of |a|. Thus its second moment strictly exceeds the untilted Haar moment.
Consequently the off-diagonal entry in S4 is strictly positive for every
lambda>0. Near lambda=0,

    <e0,M^2 e1> = lambda^2/(4sqrt(3)) + O(lambda^4).     (S5)

The entries in S4 are a Gram compression of M^2, not directly of T=MKM.
The nonzero spectra of T and B=K^(1/2)M^2K^(1/2) agree. In B the displayed
compression is

    p^6 [[G00,sqrt(q) G01],[sqrt(q) G01,q G11]],

where G is the S4 matrix. Thus the off-diagonal entry is p^6 sqrt(q) times S4.
As another exact check, det G=(256/9) Z^4 m^2(1-m)^2>0.
The sources e0,e1 are centered in Haar measure only. Physical centering and
norms must be taken after the actual Perron transformation; they are not
already normalized in the stationary measure psi_0^2 dHaar. The two shared channels genuinely couple.
S5 is a small-magnetic-coupling expansion, not a weak-bare-coupling
asymptotic on the isotropic trajectory lambda=beta tending to infinity;
the exact expression S4 remains the appropriate formula there.
This explicit block is not itself a gap certificate: the other spin
networks, their coupling to this block, and the true Perron vector remain.

## 4. Next concrete attack surface

The theta graph has an orthonormal spin-network basis indexed by admissible
triples `(j_A,j_B,j_C)`: triangle inequalities and integer total spin.
The intertwiners at its two trivalent vertices are unique up to phase.
Its electric eigenvalue is

    k_(2j_A+1)(beta)^3
    k_(2j_B+1)(beta)^3
    k_(2j_C+1)(beta).

This supplies an exact electric basis and an explicit starting block S3.
Magnetic multiplication changes these labels through the SU(2) fusion
rules and recoupling coefficients. One must keep their phases consistently;
positivity of the one-link E4 scalars does not replace the assembled
operator or justify taking absolute values term by term.

A minimal reproducible target is to build `K^(1/2)M^2K^(1/2)` in this basis,
retain the actual Perron factor, and track the sources h1,h2,hout and e1.
S1 and S4 are exact regression identities. The target is the signed
coupling and omitted-space Schur contribution for the **same source**.
Deleting hout or representing the state by h1,h2 alone is already ruled
out by S1. Positive finite blocks do not control the full Schur complement.

The graph is still finite and does not have the extensive infrared modes
of a spatial three-torus. Its role is to expose the first unavoidable
shared-edge interaction, not to infer a four-dimensional mass gap.

## 5. A rigorous finite-matrix bridge with the entire electric tail paid

This additional lemma was derived by the root and independently checked by
the clock reviewer. It gives an explicit certification interface, not a
claim that the finite magnetic matrix has already been certified.

Assume beta>0, lambda>=0, and let n_A=2j_A,n_B=2j_B,n_C=2j_C be the nonnegative
integer representation labels. Write `r_n=I_(n+1)(beta)/I_1(beta)`.
Let Pi_N be the orthogonal projection onto **all** admissible spin-network
triples whose three labels are <=N; it is not merely the two-dimensional
block above. The exact electric eigenvalue is

    kappa_(n_A,n_B,n_C)=r_(n_A)^3 r_(n_B)^3 r_(n_C).

For every n>=0, the positive Bessel series gives

    r_n=(beta/2)^n
      * [sum_k (beta/2)^(2k)/(k! (k+n+1)!)]
      / [sum_k (beta/2)^(2k)/(k! (k+1)!)]
      <= a_n=(beta/2)^n/(n+1)!.

Indeed the numerator is a positive weighted version of the denominator
with factor `(k+1)!/(k+n+1)! <= 1/(n+1)!`. Also 0<r_n<=1 because it is a
normalized Markov convolution multiplier. Since

    a_(n+1)/a_n=beta/[2(n+2)],

if `beta/[2(N+3)]<1`, every omitted triple has electric eigenvalue at most

    tau_N=min(1,(beta/2)^(N+1)/(N+2)!).                 (S6)

Any omitted label is >=N+1; the other multipliers are <=1. Dropping triangle
constraints only enlarges this bound. The bound is deliberately conservative.

Scale the actual magnetic multiplier by a harmless common constant:

    Mbar=exp[lambda(h1+h2-2)/2],  0<Mbar<=1,
    Tbar=Mbar K Mbar,
    T_N=Mbar Pi_N K Pi_N Mbar.

The scaling leaves all eigenvalue ratios unchanged. Since Pi_N commutes
with K,

    0 <= Tbar-T_N,
    ||Tbar-T_N|| <= tau_N.                             (S7)

This truncates the electric representation space only; Mbar remains exact.
The nonzero spectrum of T_N equals the spectrum of the finite matrix

    B_N=Pi_N K^(1/2) Mbar^2 K^(1/2) Pi_N,               (S8)

by the A A* / A* A identity with A=Mbar Pi_N K^(1/2).
Suppose rigorous finite-matrix bounds have actually supplied

    0<L0<=ell_0(B_N),   ell_1(B_N)<=U1,

with missing finite eigenvalues padded by zero. Positivity and min-max give

    ell_0(Tbar)>=L0,
    ell_1(Tbar)<=U1+tau_N,
    rho<=min(1,(U1+tau_N)/L0).                          (S9)

The explicit finite-graph acceptance gate is therefore

    L0 > U1+tau_N.                                     (S10)

All magnetic Gram integrals, basis normalization and spectral enclosure
errors must enter L0 and U1. Those bounds have not been constructed for the
complete two-square matrix in this update. The absolute tail bound alone
does not yield a uniform relative Perron-normalized error: L0 also depends
on the parameters. The graph remains finite, so even passing S10 would not
pay the four-dimensional fixed-physical-volume or boundary-uniform problem.

This is a concrete way to carry the successful one-square tail discipline
into the first overlapping model. It keeps the relative holonomy and the
complete retained spin space rather than discarding their couplings.

## 6. Validation scope

`scalar/two_plaquette_channels.py` verifies S2 symbolically for arbitrary quaternion components using a degree-two exact spherical cubature, also checks 36 rational quaternion pairs, verifies the Haar norms and the first
magnetic coefficient by exact rational moments, and compares S4 to direct
three-variable Haar quadrature. The checks do not simulate Wilson dynamics
or certify an interacting posterior-clock bound.

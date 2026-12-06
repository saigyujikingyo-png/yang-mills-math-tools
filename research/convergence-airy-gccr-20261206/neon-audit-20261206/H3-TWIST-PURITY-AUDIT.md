# H3 audit: the finite-lattice bridge survives, but the free twisted heat trace omits a doublet

2026-12-06. Independent audit of the Gemini Neon report supplied in the conversation.
Several pasted formulas are absent; the definitions below are therefore stated
explicitly rather than silently reconstructing missing notation. No external
message was sent. This report does not claim an interacting Yang--Mills gap.

## Verdict

1. With the conventional definitions, the purity/vortex identity is exact.
   For the specified purely spatial SU(2) twists, the claimed partition-function
   ordering can indeed be proved by two changes of transfer direction. This
   finite-lattice part can be retained with its hypotheses made explicit.
2. The triple twist eliminates continuous adjoint zero modes around each flat
   background. It does **not** eliminate the two gauge-inequivalent flat vacua.
   The full SU(2) Hilbert space retains their electric-flux partners.
3. The reported free value 7.81e-5 at T/L=3 is reproduced exactly as a
   **single-well oscillator calculation** (up to ordinary floating evaluation).
   The two-well perturbative theory instead has
   `psi_tw=log(2)+psi_osc`, about 0.6932253, not below 1/4097.
4. This is an obstruction to deriving the proposed all-sector ultraviolet purity
   input from zero-mode removal and perturbative stability alone. It is not an
   assertion that the finite-coupling Wilson transfer has an exactly degenerate
   ground state, nor a refutation of every possible intermediate-scale H3.
5. A spatial magnetic twist compares different magnetic backgrounds. It is not
   itself an odd/even electric-flux projection. That projection uses a Fourier
   transform over temporal twists at fixed magnetic background.

## 1. Definitions and the exact bridge

Work at theta=0, beta>=0, on a finite rectangular periodic hypercubic lattice.
Use SU(2) link variables, normalized Haar measure, and ordinary Wilson weights.
Let `n_ij in Z2` specify central plaquette twists. Representatives can be chosen
with a minus sign on ij-plaquettes satisfying simultaneously
`x_i=L_i-1` and `x_j=L_j-1`, for every value of the other coordinates.
Write the resulting partition function as `Z_n`.

For a fixed spatial magnetic twist m, let H_m be the physical gauge-invariant
Hilbert space and T_m its positive transfer in the original Euclidean time
direction. Define, with T now an integer circumference,

    Z_m(T)=Tr(T_m^T),
    psi_m(T)=2 log Z_m(T)-log Z_m(2T),
    F_m(T)=log Z_0(T)-log Z_m(T).

The transfer normalization must be the same at T and 2T; any common per-step
normalization cancels from psi. Direct subtraction gives

    psi_0(T)=psi_m(T)+2 F_m(T)-F_m(2T).             (1)

Consequently `F_m(2T)>=0` implies

    psi_0(T)<=psi_m(T)+2 F_m(T).                   (2)

### 1.1 Explicit two-direction proof of F_m>=0

Take the triple spatial twist `n_12=n_13=n_23=1`, with no original temporal
twists. Reinterpret direction 1 as the transfer direction. The residual spatial
twist is now only `n_23=1`. The two twists involving direction 1 appear as the
closing center operators C_2 C_3:

    Z_(12,13,23)=Tr[(C_2 C_3) T_(23)^(L_1)].      (3)

Here C_j multiplies the j-links crossing a noncontractible cut of a slice by
-1. It is a unitary self-adjoint involution. The two cuts commute. They preserve
all magnetic plaquettes, including the residual twisted ones, commute with the
gauge projection, and preserve the electric convolution kernel.

The residual transfer remains positive: its magnetic factor is multiplication
by the square root of a positive real Wilson weight, even where a spatial
plaquette coupling is twisted; the electric kernel has nonnegative character
coefficients. Thus it has the same `M K M` positivity mechanism used elsewhere
in the repository. The twist does not turn a spatial magnetic factor into a
negative operator.

For any positive trace-class A and unitary U,

    |Tr(U A)|<=Tr A.

Since the original twisted path integral is strictly positive,

    0<Z_(12,13,23)<=Tr[T_(23)^(L_1)]=Z_(23).     (4)

Now reinterpret direction 2 as transfer direction. The remaining 23 twist is
temporal in that representation, with no residual spatial twist:

    Z_(23)=Tr[C_3 T_0^(L_2)]<=Tr[T_0^(L_2)]=Z_0. (5)

Combining (4)-(5) proves `0<Z_m<=Z_0` for the triple spatial twist. The same
reasoning handles its subsets. The even-length assumptions made in the report
are sufficient; no continuum or volume limit is taken in this argument.
Equations (3)-(5) are transfer-matrix identities and trace bounds, not a claim
that the twisted action is reflection positive across every possible plane.

This proof requires the ordinary theta=0 positive Wilson measure and the
standard unprojected SU(2) physical trace. It should be rechecked if a different
global gauge group, electric-sector projection, theta angle, boundary condition,
or field content is introduced.

## 2. Zero action and absence of continuous zero modes: correct local facts

Choose `Gamma_i=i sigma_i`. They anticommute in distinct directions and their
group commutators equal -I. On an L^4 lattice, set

    U_i(x)=Gamma_i if x_i=L-1, and I otherwise,
    U_0(x)=I.

Every untwisted plaquette is I, and each plaquette on an ij twist seam is -I.
Multiplication by its prescribed central twist gives I everywhere. Hence

    beta sum_p [1-z_p ReTr(U_p)/2]=0.

The same statement holds after independently replacing each Gamma_i by
`epsilon_i Gamma_i`, epsilon_i=+-1. The supplied script checks all eight sign
assignments exactly on 2^4 and 4^4 lattices, using integral quaternion arithmetic.

In the adjoint representation, the boundary signs in direction i are + on
colour i and - on the other two colours. Thus a colour-a fluctuation has

    k_a=(2 pi/L) n_a,
    k_j=(2 pi/L)(n_j+1/2), j!=a.

No nonzero constant adjoint colour vector is invariant under all three
holonomies. For the scalar covariant Laplacian the smallest dimensionless
lattice eigenvalue is `8 sin^2(pi/(2L))`; the continuum transverse oscillator
energy is at least `pi sqrt(2)/L`.

These are statements about the linearized tangent spectrum near a chosen
background. They do not control transitions between disconnected classical
minima or electric-flux sectors.

## 3. Exact two-orbit obstruction

Consider the eight triples

    (epsilon_1 Gamma_1, epsilon_2 Gamma_2, epsilon_3 Gamma_3).

The product of the three based winding holonomies is central:

    P_1 P_2 P_3=(epsilon_1 epsilon_2 epsilon_3) I.  (6)

A periodic SU(2) gauge transformation conjugates all based holonomies by the
same matrix. It therefore cannot change the sign in (6). Conjugation by Gamma_i
flips the other two signs, so every pair of sign triples with the same product
is related by a gauge transformation. There are exactly two such orbits.

This classification also follows directly for arbitrary anticommuting SU(2)
holonomies. Anticommutation forces each trace to vanish, so each holonomy is
`i sigma.v_i` with a unit vector v_i. Pairwise anticommutation makes the three
vectors orthogonal. SU(2) conjugation acts by SO(3), preserving the orientation
of that orthonormal frame; the two orientations give the two orbits.

There is thus no continuous flat modulus, but there is a discrete two-vacuum
degree of freedom. A center transformation on a single noncontractible cut
flips the sign in (6) and exchanges the vacua. Such a transformation is a global
one-form center symmetry for the SU(2) Wilson theory, not an ordinary periodic
gauge redundancy. Declaring it gauge would change the global theory or impose
a sector projection, contrary to the all-eight-electric-sectors claim.

On the two-vacuum subspace the center transformations act through the parity
of the number of cut flips. Their two characters are e=(0,0,0) and e=(1,1,1),
i.e. the pair e and e+m with m=(1,1,1). Perturbation theory around the two
symmetry-related wells gives identical local spectra. Nonperturbative
tunnelling can split the pair at theta=0.

This distinction is longstanding, not a new speculation. The original RTN
paper explicitly studies m=(1,1,1) and the splitting of these two electric-flux
energies: https://arxiv.org/abs/hep-lat/9302007 (Phys. Lett. B 305, 366-374,
1993). A directly readable modern derivation for a unit spatial twist appears
in Poppitz and Wandler, https://arxiv.org/pdf/2211.10347, Section 3.2.1,
Eqs. (3.29)-(3.30), and Section 5.1.1, Eqs. (5.1)-(5.6). The former distinguishes
the two center-related classical vacua from gauge-equivalent configurations;
the latter distinguishes perturbative degeneracy from tunnelling splitting.
At theta=0 the interacting finite-volume degeneracy is not symmetry-protected.

## 4. What the number 7.81e-5 actually computes

For free transverse oscillators around one chosen flat background, vacuum
energies cancel from purity. With rho=T/L, the single-well oscillator value is

    psi_osc(rho)=sum_(a,n,polarizations)
       log[(1+exp(-2 pi rho |n+s_a|))
           /(1-exp(-2 pi rho |n+s_a|))],

where s_a has zero in direction a and 1/2 in the other directions, and there
are two transverse polarizations. A direct independent numerical sum gives

| rho | single-well psi_osc | log(2)+psi_osc |
|---:|---:|---:|
| 0.5 | 8.919998959722253 | 9.613146140282199 |
| 3.0 | 0.00007811472943333674 | 0.6932252952893786 |

The first column of results reproduces the numbers in Neon. The sums are
floating diagnostics, not interval certificates. The conclusion below does
not rely on their precision.

For the exactly defined two-well perturbative model

    H_pert=H_osc direct_sum H_osc,

one has, at every T,

    Z_pert(T)=2 Z_osc(T),
    psi_pert(T)=log(2)+psi_osc(T)>=log(2).         (7)

Equation (7) is an exact algebraic countermodel to the inference that absence
of continuous zero modes forces tiny **full-trace** purity. This model has a
strict oscillator gap in each well and still fails the proposed threshold by
orders of magnitude. Increasing rho does not remove log(2).

It would be incorrect to claim from (7) that the interacting finite-beta
Wilson transfer has an exact two-fold ground-state degeneracy. That transfer
has a strictly positive kernel at finite lattice and theta=0; the relevant
issue is an unpaid nonperturbative splitting, not an exact finite-beta zero gap.
Likewise, taking bare beta(a) to infinity at fixed physical L is not identical
to taking the renormalized coupling at scale L to zero. The obstruction targets
the proposed perturbative/no-zero-mode justification; an intermediate-scale
nonperturbative estimate could in principle change the conclusion.

### 4.1 Quantitative necessary cost of lifting a slow doublet

For any positive trace-class thermal spectrum, normalize the leading thermal
weight to 1 and let the next weight be r in [0,1]. Write u for the sum of all
remaining weights and v for the sum of their squares. Since v<=r u,

    exp(psi)=(1+r+u)^2/(1+r^2+v)
      >=(1+r)^2/(1+r^2).

The last comparison follows after cross multiplication from
`u[(1+r)(2-r+r^2)+(1+r^2)u]>=0`. Therefore

    psi>=g(r),  g(r)=2 log(1+r)-log(1+r^2).       (8)

The function g is increasing on [0,1]. If there is an electric-flux excitation
at energy Delta above the true ground, the largest excited thermal weight is
at least exp(-T Delta), and (8) gives `psi>=g(exp(-T Delta))`.

For `psi<=1/4097`, the necessary numerical condition is

    T Delta >= 9.0110354002...,

or `L Delta>=3.0036784667...` when T=3L. No such lower bound on the electric-flux
doublet splitting follows from the oscillator energy `pi sqrt(2)/L`. This is
the first missing quantitative lemma to request from a repaired H3.

## 5. Spatial magnetic twist is not an electric-sector projection

Use `Z(k,m;T)` for temporal twist k and spatial magnetic twist m. At fixed m,
the center operators C(k) commute with the transfer. The exact relations are

    Z(k,m;T)=Tr[C(k) T_m^T]
             =sum_e (-1)^(e.k) Z_e(m;T),
    Z_e(m;T)=1/8 sum_k (-1)^(e.k) Z(k,m;T).

In particular `Z(0,m;T)=sum_e Z_e(m;T)` is the trace over all electric sectors.
A temporal-twist ratio can compare even and odd values of e.k within this same
Hilbert space. The magnetic ratio in H3,

    Z(0,m;T)/Z(0,0;T),

instead compares sums over all electric sectors in two different magnetic
backgrounds. Identifying it with one odd/even electric-flux ratio requires an
additional duality or transformation with its geometry and sector weights
proved. The Fourier transform alone does not do this.

See von Smekal and de Forcrand, *Electric and Magnetic Fluxes in SU(2)
Yang-Mills Theory*, https://arxiv.org/pdf/hep-lat/0209149, Section 2, p. 1.
Their twist/electric-flux construction distinguishes precisely these variables.
The associated finite-temperature results are numerical evidence and are not
used here as an unconditional infrared theorem. No claim of a
magnetic-to-electric identification is used in the finite-lattice proof (1)-(5).

## 6. A precise repair: sector concentration plus within-sector purity

At fixed m the thermal density matrix decomposes as

    rho_m=direct_sum_e p_e rho_e,
    purity(rho_m)=sum_e p_e^2 purity(rho_e).        (9)

Hence

    purity(rho_m)<=sum_e p_e^2<=max_e p_e.

Tiny full-trace psi therefore requires concentration on one electric sector,
in addition to high purity within that sector. The doublet obstruction has
two sector weights near 1/2. A sufficient replacement input is

    p_(e0)>=1-delta,
    purity(rho_(e0))>=1-epsilon,

which implies

    purity(rho_m)>=(1-delta)^2(1-epsilon),
    psi_m<=-2 log(1-delta)-log(1-epsilon).         (10)

A sector-resolved ultraviolet analysis might address the second line. It does
not supply the first line automatically. A single-well oscillator trace is
not itself a justified sector projection; the center action on the fluctuation
states and all sector combinatorics must also be specified.

Alternatively, one may deliberately restrict the target theory to a chosen
electric sector. In that case the purity, vortex comparison and desired
physical-source statement must all be redefined and proved for the same
projection. The original all-sector bridge cannot simply be reused unchanged.

## 7. Why making the chimney arbitrarily taller is not a free repair

Write `Z_m(T)=exp(-T E_(0,m)) Theta_m(T)`. Then

    F_m(T)=T(E_(0,m)-E_(0,0))
             +log Theta_0(T)-log Theta_m(T).      (11)

In the exact combination `2F_m(T)-F_m(2T)` the ground-energy difference cancels.
Dropping the nonnegative term F_m(2T) to obtain (2) reintroduces that linear
cost into the bound `2F_m(T)`. Thus a taller chimney can suppress oscillator
excitations while increasing the price of the convenient vortex upper bound.
No conclusion about that tradeoff follows solely from zero classical action;
quantum ground-energy differences and tunnelling must be controlled.

## 8. Reproducible deliverables and scope

`twist_purity_diagnostic.py` uses only the Python standard library. It was run as

    python -I -B twist_purity_diagnostic.py > TWIST-PURITY-DIAGNOSTIC.json

Its exact checks cover the Pauli/quaternion algebra, all eight sign choices,
the two conjugacy orbits, every plaquette on 2^4 and 4^4 lattices, and the
adjoint boundary signs. Its free-mode sums and threshold decimals are labelled
floating diagnostics. The exact doublet identity and the spectral inequality
are proved above and do not depend on those decimals.

The new active H3 question is: can an estimate on actual electric-sector
concentration and tunnelling splitting, together with an intra-sector UV
bound and the valid finite-lattice bridge, meet a common finite-volume
criterion? The original claim that only one scalar F_m input remains is not
established. Volume propagation and continuum reconstruction are separate
obligations reviewed by the root thread.

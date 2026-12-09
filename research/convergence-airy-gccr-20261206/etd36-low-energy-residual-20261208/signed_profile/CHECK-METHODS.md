# Verification methods and scope

The executed command was:

```bash
python research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/signed_profile/check_signed_profile.py > research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/signed_profile/check_signed_profile.log 2>&1
```

It exited0. CHECKS.json contains every reported finite input family and
continuous parameter pair. The log is the actual stdout. No test is a
new ETD event. The three analytic proofs are independent of these checks.

## Exact rational checks

Eight finite probability laws were tested: one frustrated triangle, six
strictly positive rational center lifts, and one nonuniform cap control.
The positive lift has block transition matrix

    P_lift = 1/2 [[Q+T,Q-T],[Q-T,Q+T]],

with the specified reversible marginal. All its entries are nonnegative;
the six random lifts and cap control are strictly positive. Q and T are
PSD in the weighted Hilbert space. Thus these are true positive common
laws, not independently normalized signed numerators. They are not
measurements or discretizations of a four-dimensional Wilson field.

Every nonempty support and every +/- phase choice was enumerated:
514 assignments for h and514 for capacity. With
A=diag(pi)(I-T), capacity was evaluated exactly using

    Cap(S)=min_{tau in {+/-1}^S} tau^T [(A^(-1))_(SS)]^(-1) tau.

For justification, the odd scalar clamp sign(t)min(|t|,1) is
sigma-equivariant and1-Lipschitz, so it cannot increase the signed form.
Any feasible capacity function can be clamped until its values on S
equal +/-1. At fixed boundary phase, the remaining variables have a
strictly convex quadratic minimization, whose exact harmonic extension
gives the displayed Schur expression. This finite computational adapter
is not counted as a separate discovery.

All500 principal-minor certificates used exact SymPy rationals. They
include PSD of T, positive definiteness of I-T, the full-source lower
bound I-T>=h^2 I/2, and12 K A>=diag(pi V). Enumerated source checks add
2,056 real and274 complex weighted-profile inequalities. Their counts
are checks executed, not independent physical configurations or proofs.

### A frustrated cycle without one-step absolute row loss

For a triangle with off-diagonal rate1/8, diagonal3/4, and one negative
undirected signed edge, |T|1=1 identically. Its signed eigenvalues are
7/8 (multiplicity2) and1/2. Exact phase/support enumeration gives h=1/12.
Thus SP1 detects a positive all-source gap even though the one-step
absolute row loss is zero. Deeper signed-power methods can also detect
this example; their existence and operator-root bound are inherited.

### A local cap certificate when the worst-row price fails

On two quotient states take base probabilities99/100 and1/100,
Q(i,j)=pi_base(j), T=diag(9801/10000,0), and neutral cap u=(1,24/25).
The physical positive center lift is strictly positive and PSD, with
vacuum eigenvalue1. Its actual cap quantities are

    pi_cap=(825/833,8/833),
    r=(2499/2500,833/800),
    ||C_chi||=3267/3332,
    (sup r/inf r)||C_chi||=27225/26656 > 1.

Choose x=4999/5000<1. The excess potential is
V_x=(0,829/20825). Since the signed cap is diagonal, its exact capacity
price is K=829/20825, so12K=9948/20825<1. SP2 certifies L_chi<=xI
where the inherited worst-row bound alone is inconclusive. The actual
odd norm is9801/10000; the criterion is deliberately conservative.
This is an exact finite-law witness that the new gate can be stronger,
not an estimate for the unknown Wilson row distribution.

## Continuous Haar diagnostics

The code integrates the actual two-variable isotropic Wilson rotor
kernel exp(beta U dot V)/F0(beta) on SU(2)=S3; it does not replace Haar
variables by a discrete spin subgroup. For U(1)=S1 the normalizer is
I0(beta). The tested beta values are0,1/2,2,8,32 for both groups.

For SU(2), t=U0 and z=U dot V have normalized Haar weight proportional
to sqrt(1-t^2) and sqrt(1-z^2). Only z is tilted by exp(beta z).
Conditional on t,z,

    V0=z t+sqrt(1-z^2)sqrt(1-t^2) w,

where w is uniform[-1,1]. For U(1), the t,z weights are arcsine and
w is equally likely +/-1. This is an exact continuous Haar
disintegration. Gauss-Jacobi and Gauss-Legendre rules evaluate the
remaining integrals at orders48 and96, giving20 quadrature runs.

For the center-odd source F(U)=U0, the energy is analytically

    SU(2): 1/4 [1-I2(beta)/I1(beta)],
    U(1):  1/2 [1-I1(beta)/I0(beta)].

At beta0 use the continuous limits. The largest observed absolute
energy error was5.551115123125783e-16. This is an observed floating-point
error against this exact source identity, not an interval bound on the
full operator or all coarea integrals.

The integrated threshold cost and the dyadic signed energy were also
computed under the same coupled law. Every coarea Cauchy--Schwarz and
dyadic sum inequality passed. Because absolute values make these
integrands nonsmooth, their largest order48-to96 coarea change was
1.975210377092168e-4. This number is explicitly retained; the much
smaller polynomial-energy error is not used as their error estimate.

Both groups pass. These structural inequalities therefore are not, by
themselves, non-Abelian confinement mechanisms. The actual four-dimensional
Wilson profile, its phase occupation, physical source matching and
refinement-uniform estimates remain open.

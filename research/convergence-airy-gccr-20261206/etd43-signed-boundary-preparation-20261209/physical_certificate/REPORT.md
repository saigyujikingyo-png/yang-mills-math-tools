# PC1 — a magnetic Wilson cell with an interacting electric winding branch

Date: 2026-12-09. Baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Status: **PROVED-DRAFT**, pending independent audit. Numerical diagnostics
below do not constitute a four-dimensional spectral certificate.

## 1. The actual cell and the question the filled theta cannot answer

Take three original oriented paths A, B, C between the same vertices, with
lengths 3, 3, 1. Fill the four-edge cycle AC^-1 with its original square face.
The cycle BC^-1 is a hole of this chosen cell complex. There are seven original
spatial links, one spatial magnetic face and one noncontractible cycle. Every
original temporal Wilson factor, the original magnetic face and every Gauss
projection are retained. This complex is not the four-dimensional target and
is not used as a face-deletion comparison with that target.

The shared edge makes the kinetic transfer nonfactorizing. This is different
from attaching an independent free rotor. Tree gauge and bivalent Gauss
integration give U=AC^-1, V=BC^-1 and the complete physical space

    Hphys = L2(SU(2)^2, dU dV)^(simultaneous conjugation).

Probability Haar is used throughout. Put x(g)=Re g=(Tr g)/2 and

    p_beta(g)=exp(beta x(g))/F0(beta),  F0(beta)=2 I1(beta)/beta,
    c_n(beta)=I_(n+1)(beta)/I1(beta),
    (D f)(U,V)=integral p_beta(g) f(Ug,Vg) dg,
    K=K_U^3 K_V^3 D,
    M(U)=exp[-beta(1-x(U))/2],       A=M K M.                 (PC1.1)

K_U and K_V are the normalized original one-link convolutions. This uses the
same exact theta reduction as ETD42 BD2, but the chosen complex has one filled
face and a hole. No continuum heat kernel has replaced p_beta.

The electric center involution is (Zf)(U,V)=f(U,-V). Let H_m be the subspace
with doubled V-spin m. Peter-Weyl gives an orthogonal complete decomposition
Hphys=direct_sum_(m>=0) H_m; Z acts as (-1)^m. M and K preserve every H_m.
All angular and multiplicity channels in each H_m are included.

Define the filled-square operator S=M K_U^4 M on L2(SU(2)). It is positive,
compact and positivity improving. Its normalized Perron vector phi is strictly
positive and conjugation invariant, by uniqueness. Write lambda0=||S|| and

    q_square=||S restricted to class functions perpendicular to phi||/lambda0.

## 2. Exact true Perron vector and all-representation domination

**Theorem PC1-A.** For every beta>0, the true Perron root of the complete
physical A is exactly lambda0 and its unit Perron vector is

    Omega(U,V)=phi(U).

For every m>=0,

    ||A restricted to H_m|| <= c_m^3 lambda0.                (PC1.2)

For m=0 the restriction is exactly S on class functions. No representation
cutoff occurs in (PC1.2).

Proof. Expand the V-dependence in normalized matrix coefficients of its
dimension d_m=m+1 representation. A vector in the m block is represented by a
d_m by d_m coefficient matrix F(U), with its L2 Frobenius norm. Right
translation of V multiplies that matrix by a unitary representation matrix
(or its transpose, depending on the coefficient convention), preserving its
pointwise Frobenius norm. The independent V path contributes c_m^3.

Let r(U)=||F(U)||_F. Positivity of the actual scalar kernels and the triangle
inequality give pointwise

    ||(A_m F)(U)||_F
      <= c_m^3 M(U) integral p_beta(g) p_beta^{*3}(h)
                 M(U h g) r(U h g) dh dg
       = c_m^3 (S r)(U).                                  (PC1.3)

The product order does not affect the final scalar convolution because
p_beta is central. Taking L2 norms proves (PC1.2) first on the full matrix
coefficient space, hence also on its exact Gauss-invariant subspace. The
scalar S used in this comparison acts on all L2(SU(2)), so the norm estimate
does not incorrectly discard nonclass angular functions before comparison.

For m=0, V is constant and the shared edge supplies one further U convolution,
giving S. Thus Omega is a positive physical eigenvector with eigenvalue
lambda0. For m>=1, 0<c_m<1, so (PC1.2) places every other block strictly below
lambda0. The full orthogonal sum and the simple scalar Perron root prove the
claim. Positivity and compactness follow directly from the continuous strictly
positive Wilson kernel on a compact space and its positive Peter-Weyl
eigenvalues. This proves the complete statement, not merely a trial bound.

The mechanism is the unitary-fiber norm domination in Güneysu Theorem 2.13;
here (PC1.3) is derived directly for the discrete Wilson kernel. None of that
paper's continuous Schrödinger semigroup hypotheses is assumed for A.

## 3. The center-odd branch cannot inherit the filled-face contraction

**Theorem PC1-B.** Let q_odd=||A restricted to the center-odd space||/lambda0.
For every beta>0,

    c_1^4 < q_odd <= c_1^3.                                (PC1.4)

Consequently the complete nonvacuum and neutral nonvacuum ratios satisfy

    c_1^4 < q_full <= max(q_square,c_1^3),
    q_neutral <= max(q_square,c_2^3).                       (PC1.5)

The strict lower bound in (PC1.4) may be weakened to <= whenever convenient.

Proof. The normalized physical vector f(U,V)=phi(U) chi_1(V) is center odd
and orthogonal to Omega. Put h=M phi and expand the class function
h=sum_(n>=0) h_n chi_n, a_n=|h_n|^2. Schur orthogonality gives

    integral chi_1(V) chi_1(Vg) dV=x(g),
    integral h(U) (K_U^3 h)(Ug) dU
        =sum_(n>=0) a_n c_n^3 chi_n(g)/(n+1).

The same exact square Perron equation gives

    lambda0=<h,K_U^4 h>=sum_(n>=0) a_n c_n^4.              (PC1.6)

The normalized one-link law obeys

    partial_beta p_beta(g)=[x(g)-c_1]p_beta(g),
    integral x(g) chi_n(g)/(n+1) p_beta(g) dg
        =c_n'(beta)+c_1 c_n(beta).                        (PC1.7)

This differentiation changes only the explicitly displayed one-link law;
h and phi are held fixed in the identity. No derivative of the unknown
Perron vector is asserted. Absolute summability follows from sum a_n<infinity,
|chi_n|/(n+1)<=1 and |partial_beta c_n|<=2.

Combining these equations gives the exact true-vacuum-normalized quotient

    <f,A f>/lambda0
      =c_1^3 [ c_1+
         (sum_n a_n c_n^3 c_n')/(sum_n a_n c_n^4) ].       (PC1.8)

For n>=1, c_n=product_(j=1)^n [I_(j+1)/I_j] has strictly positive derivative;
the individual ratios are positive and strictly increasing for j>=1.
Garofalo Proposition 8.8 supplies a complete Riccati proof, with Proposition
8.6 giving each ratio below one. The n=0 derivative is zero. At least one
a_n with n>=1 is nonzero: if h were constant, the Perron equation would force
phi proportional to M and also to 1/M, impossible for beta>0. Thus (PC1.8)
is strictly greater than c_1^4. Variational min-max proves the lower bound.

The same Bessel order inequality gives c_m<=c_1 for m>=1, and c_m<=c_2 for
m>=2. Taking the complete odd direct sum in (PC1.2) proves the upper bound.
The m=0 nonvacuum and the remaining even/odd direct sums give (PC1.5).

This is genuine shared-link behavior. In particular (PC1.8) is strictly
larger than the free four-edge rotor value c_1^4. The exact shared kinetic
Casimir block at n=m=1 has eigenvalues 0 and 8, so its shared convolution
eigenvalues are 1 and c_2, rather than a scalar product factor. It has not
been replaced by an independent winding kernel.

## 4. Native positive residual and physical-time scope

The expansion c_1=1-3/(2 beta)+O(beta^-2) yields

    9/2 <= liminf beta(1-q_odd)
        <= limsup beta(1-q_odd) <= 6.                    (PC1.9)

We do not claim a matching leading constant. For the actual normalized
transfer L_N=(A/lambda0)^N, spectral calculus gives

    c_1^(4N) < ||L_N restricted to odd|| <= c_1^(3N).     (PC1.10)

If a positive native approximation F has range entirely in m=0, then its
range is orthogonal to the odd sector. For E=L_N-F>=0 one necessarily has

    ||E|| >= c_1^(4N).                                  (PC1.11)

Thus the PK3 charged-block acceptance cannot be paid by a small residual
from magnetically local, V-independent columns at N=o(beta). This is an
actual original-Wilson obstruction with the correct Perron denominator.
It does not obstruct native columns that resolve the winding representations.
Equations (PC1.10)-(PC1.11) are direct corollaries, counted as zero new events.

For fixed N the odd contraction tends to one; for N/beta->t>0 it stays
between exp(-6t) and exp(-9t/2). If this fixed seven-link cell is assigned a
shrinking physical edge spacing a with beta~log(1/a), then N=t_phys/a is
much larger than beta and its charged ratio tends to zero. Therefore this
example is neither a failure nor a proof of the target's fixed-positive-
physical-time estimate on a growing spatial lattice. The geometry, volume,
refinement order and seven additional torus sectors are not silently supplied.

The true charged block top is a genuine eigenvalue, so its energy under
H_a=-a^-1 log(A/lambda0) is at most -4 log(c_1)/a. This conclusion comes from
the actual eigenvalue bound; no invalid conversion of a Rayleigh quotient
into an upper mean-log-energy bound is used.

The same argument for U(1), with c_n=I_n/I_0 and Fourier characters, gives
an analogous winding obstruction. Its presence alone is not a specifically
non-Abelian confinement mechanism.

## 5. Sources, verification and remaining gate

The original proof-reading record, hashes and explicit inherited scopes are
in ACTUAL-PROOFREAD.md. The executable check file records separate exact
representation identities, outward Bessel bounds and floating continuous
magnetic spectra. The analytic no-cutoff norm estimate is (PC1.3), not the
floating truncation used in that diagnostic.

The main positive-residual gate still needs a construction on the actual
growing three-dimensional spatial slice which pays every neutral and electric
sector at fixed positive physical time. The hole cell demonstrates why a
filled local magnetic acceptance cannot by itself furnish that construction.
No four-dimensional Gibbs sample, Lean proof, external model audit or mass
gap proof is claimed.

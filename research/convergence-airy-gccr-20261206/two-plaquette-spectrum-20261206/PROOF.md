# A full-source spectral certificate for two squares sharing an edge

2026-12-06. Additive research result against repository baseline `a50bf5f`. This is a rigorous finite-spatial-graph spectral estimate using exact rational certificates and analytic infinite-spin tails. It is not a proof of a four-dimensional, volume-uniform, or continuum Yang--Mills gap. The proof is not Lean formalized.

## Result and reproducible acceptance gates

For the actual seven-edge graph consisting of two squares sharing one edge, let K be the ordinary electric transfer at beta>0, restricted to the complete gauge-invariant Hilbert space. Let

    h_i=Re Tr(H_i)/2,
    Mbar=exp(lambda*(h_1+h_2-2)/2),
    Tbar=Mbar K Mbar.

The common scalar in Mbar does not affect spectral ratios. Let ell_0>0 be the Perron eigenvalue and rho=ell_1/ell_0 be the norm of the Perron-normalized transfer on all centered physical sources. The scripts certify:

| beta=lambda | upper bound on rho, rounded upward | exact accepted threshold | sufficient buffer on EACH side | resulting window TV bound |
|---:|---:|---:|---:|---:|
| 1 | 0.006099246816837 | 1/16 | 1 step | 9/128 |
| 2 | 0.051218702161551 | 1/16 | 1 step | 9/128 |
| 4 | 0.141072315435813 | 1/4 | 2 steps | 9/128 |
| 8 | 0.177381088261543 | 1/4 | 2 steps | 9/128 |
| 16 | 0.194763361244028 | 1/4 | 2 steps | 9/128 |

The rigorous decision is a comparison of exact Fractions with the rational threshold. The displayed decimal is rounded outward using integer division. No floating eigenvalue, numerical spectral extrapolation, or finite-block positivity is used as an acceptance premise.

Run with only the Python standard library:

    python -I -B scalar/two_plaquette_certificate.py

From the repository root, redirect standard output to obtain the recorded `CERTIFICATES.json`. An additional simpler certificate, valid for **every finite lambda>=0**, is reproduced by

    python -I -B scalar/two_plaquette_strong_coupling_certificate.py

and recorded in `STRONG-COUPLING-CONTROLS.json`. In particular it certifies beta=1 with rho<1/16 and beta=2 with rho<1/3, uniformly in the magnetic strength. The actual lambda-dependent trace substantially improves these estimates.

## 1. Complete Hilbert space and the actual shared-edge spectrum

Contract only the degree-two vertices as notation. Let A,B be the two oriented length-three path products, and C the single shared edge. The remaining graph is theta-shaped. Haar gauge fixing identifies its Hilbert space with functions of two SU(2) holonomies modulo simultaneous conjugation, not merely functions of their two separate traces.

An orthonormal spin-network basis Phi_(n,m,q) is indexed by all nonnegative integer labels with

    q=|n-m|, |n-m|+2, ..., n+m.

Each trivalent intertwiner is unique up to phase. Put d_n=n+1 and

    r_n(beta)=I_(n+1)(beta)/I_1(beta).

The electric eigenvalue is exactly

    kappa_(n,m,q)=r_n(beta)^3 r_m(beta)^3 r_q(beta).

This retains the shared-edge representation q, including the outer-holonomy channel. The two squares have not been replaced by independent one-square models.

Choose a unit invariant tensor iota in V_n tensor V_m tensor V_q. Up to harmless dual/orientation conventions,

    Phi(A,B,C)=sqrt(d_n d_m d_q)
       <iota,(D_n(A) tensor D_m(B) tensor D_q(C)) iota>.

Peter--Weyl orthogonality gives norm one, and unitarity gives

    |Phi_(n,m,q)|^2 <= d_n d_m d_q.                 (1)

Equality is possible at the identity configuration. In particular this is an exact global bound, not a statement on a finite polynomial approximation.

## 2. The trace-minus-Rayleigh principle pays every physical source

Let mu=integral Mbar^2 dHaar>0. Since K is diagonal with nonnegative eigenvalues and its constant eigenvalue equals one,

    K >= |1><1|.

For the normalized trial vector Mbar/sqrt(mu),

    ell_0(Tbar) >= <Mbar^2,K Mbar^2>/mu >= mu.       (2)

The entire transfer is positive and trace class. Hence

    ell_1 <= Tr(Tbar)-ell_0,
    rho <= Tr(Tbar)/L_0-1                          (3)

for any rigorously established 0<L_0<=ell_0. This concerns the largest excited eigenvalue of the full Hilbert space. It automatically controls every centered L2 source under the actual Perron measure; a basis truncation is used only to bound the full trace, with its omitted part paid explicitly below.

A simple strength-independent bound follows from (1):

    Tr(Tbar)/mu <= D_beta,
    D_beta=sum_admissible d_n d_m d_q r_n^3 r_m^3 r_q.

Together with (2), rho<=D_beta-1. The stronger certificate below keeps the exact magnetic weight inside the trace and evaluates the same trial Rayleigh quotient more accurately.

## 3. Magnetic-weighted trace without constructing a full magnetic matrix

Write x=h_1, y=h_2 and u for the dot product of the two holonomy axes. Under Haar measure, x and y have density (2/pi)sqrt(1-x^2), while u is uniform on [-1,1]. An orthonormal angular basis in the fixed (n,m) block is

    Psi_(n,m,l)=R_(n,l)(x) R_(m,l)(y) sqrt(2l+1) P_l(u),
    l=0,...,min(n,m),

where

    R_(n,l)(x)=(1-x^2)^(l/2) C_(n-l)^(l+1)(x)/sqrt(H_(n,l)),
    H_(n,l)=2^(-2l)*(n+l+1)!/[(n-l)!(n+1)(l!)^2].

The shared-Casimir change of basis is orthogonal. Its squared coefficients are

    U_(q,l)^2=(q+1)(2l+1)
       { n/2  m/2  q/2 ; m/2  n/2  l }^2.          (4)

Only these nonnegative squares are needed for a trace. The exact implementation evaluates them through the independently derived tridiagonal Casimir recurrence, avoiding all square roots:

    D_l=[n(n+2)+m(m+2)]/4-l(l+1)/2,
    B_l=(l+1)^2[((n+1)^2-(l+1)^2)((m+1)^2-(l+1)^2)]
        /[4(2l+1)(2l+3)],
    E=q(q+2)/4,
    P_0=1, P_1=E-D_0,
    P_(l+1)=(E-D_l)P_l-B_(l-1)P_(l-1),
    U_(q,l)^2=[(q+1)/(d_n d_m)] P_l(E)^2/product_(i<l) B_i.

Changing offdiagonal signs changes eigenvector signs but not these squares. Exact row and column normalization and termination at the final Jacobi row are checked for every computed block. In addition, **every retained coefficient** is compared with an independent implementation of the factorial Racah formula from DLMF 34.4.2: 27,600 exact comparisons in the standard five-case run. Thus the finite trace inputs do not depend on normalization checks alone or on an unverified floating recoupling matrix.

Primary formula: https://dlmf.nist.gov/34.4.E2 . The normalized complete basis is also checked against Jarvis and Rudolph, Proposition 2.2 and Eq. (2.16): https://arxiv.org/html/2407.01066v1 .

Let

    Z_lambda=integral exp(lambda x)dHaar(x)=2 I_1(lambda)/lambda,
    A_(n,l)=integral exp(lambda x) R_(n,l)(x)^2 dHaar(x),
    alpha_(n,l)=A_(n,l)/Z_lambda.

The magnetic multiplier depends only on x,y. Consequently integration over u kills offdiagonal angular entries. With mu=exp(-2lambda)Z_lambda^2, the exact normalized full trace is

    Tr(Tbar)/mu
       =sum_(n,m>=0) r_n^3 r_m^3
          sum_(l=0)^min(n,m)
            [sum_(q admissible) U_(q,l)^2 r_q]
            alpha_(n,l) alpha_(m,l).               (5)

This is a positive sum. It includes the shared-edge channel through the bracketed quantity. It requires only one-dimensional magnetic radial moments, not a large matrix eigensolve.

## 4. A positive character expansion gives the trial Rayleigh lower bound

The SU(2) character expansion is

    exp(lambda x)=Z_lambda sum_n d_n r_n(lambda) chi_n(x).

The angular l=0 product of characters has squared projection d_q/(d_n d_m) onto the q channel. Equivalently the magnitude of the Phi_(n,m,q) coefficient of Mbar^2 is

    mu sqrt(d_n d_m d_q) r_n(lambda)r_m(lambda).

Thus the exact trial multiplier is the positive series

    D_mix=sum_admissible d_n d_m d_q
      r_n(beta)^3 r_m(beta)^3 r_q(beta)
      r_n(lambda)^2 r_m(lambda)^2,

and (2) improves to

    ell_0 >= mu D_mix.                              (6)

A finite positive partial sum is a valid lower bound D_mix_lower; no omitted trial term needs to be subtracted. Combining (3), (5), and (6), the acceptance certificate is

    rho <= S_upper/D_mix_lower-1 < threshold,        (7)

where S_upper rigorously encloses the entire normalized trace.

## 5. Exact magnetic integral enclosure

The squared radial function is a polynomial with rational coefficients:

    R_(n,l)^2=(1-x^2)^l [C_(n-l)^(l+1)(x)]^2/H_(n,l).

It is even. Its normalized moments

    m_k=integral x^(2k) R_(n,l)^2 dHaar

are exact rationals, using the S^3 coordinate moments

    integral x^(2j)dHaar=Catalan(j)/4^j.

Moreover m_0=1 and 0<=m_k<=1 for every k, from |x|<=1. Therefore

    A_(n,l)=sum_(k>=0) lambda^(2k)/(2k)! m_k.

The implementation sums 64 terms exactly. The remaining positive series is bounded by the corresponding cosh tail, using the decreasing successive ratio

    lambda^2/[(2k+1)(2k+2)].

All polynomial cancellation occurs in exact integer/rational arithmetic, before the positive series is summed. No floating quadrature is used. Dividing this upper bound by a positive Bessel-series lower bound for Z_lambda gives alpha_upper. Positive Bessel series also give every r_n upper/lower enclosure used elsewhere.

## 6. Complete infinite-spin trace tail

The finite trace keeps n,m<=N and **every** allowed q through n+m<=2N. A restriction q<=N would omit inside-block channels not covered by the following tail and is not used.

For all n,

    r_n(beta) <= a_n=(beta/2)^n/(n+1)!.

This follows term by term from the positive I_(n+1)/I_1 series. The dimension identity is

    sum_(q admissible)(q+1)=(n+1)(m+1).

Using (1) and r_q<=1, the omitted normalized trace is at most

    sum_(max(n,m)>N) (n+1)^2 (m+1)^2 r_n^3 r_m^3.

Put A_N=sum_(n=0)^N (n+1)^2 r_n^3. A uniform bound for the outer tail follows because

    [(n+2)^2 a_(n+1)^3]/[(n+1)^2 a_n^3]
       =beta^3/[8(n+1)^2(n+2)],

which decreases in n. With

    first=(N+2)^2 a_(N+1)^3,
    q_tail=beta^3/[8(N+2)^2(N+3)]<1,
    A_tail_upper=first/(1-q_tail),

one obtains the explicit trace remainder

    S_tail <= 2 A_N_upper A_tail_upper+A_tail_upper^2.  (8)

This remainder is added to the finite magnetic-weighted sum in (5). Its scale is relative to the same exact mu as the Rayleigh bound. At beta=lambda=16, N=22, the normalized electric tail bound is at most 0.000016891776952530526; it is not discarded. Its effect is visible in the reported outward rho bound.

## 7. From full spectrum to the fixed-graph boundary criterion

After Perron normalization, the transfer P is positive, reversible, preserves constants, and has norm at most rho on the centered subspace in L2(pi), with pi the actual Perron measure.

For the boundary-tilted path class used in COL97, let f>=0, ||f||_2=1, E_pi f<=1/sqrt(2), and c=<f,P^(2m)f>>=1/2. On a window with left/right buffers at least b, the same-source window density satisfies

    TV <= rho^b+2 rho^(2b).

Consequently rho<1/16 gives TV<9/128<1/8 at b=1; rho<1/4 gives the same bound at b=2. This statement covers the complete class of sources on this fixed graph; it is not confined to the low-spin trial function used to prove the spectral bound.

## Scope and next interface

The shared-edge problem has now passed a genuine all-source fixed-graph spectral gate at the five stated isotropic couplings. The certificate retains the shared representation channels, uses the actual magnetic transfer, and pays all omitted spins. No claim is made for all beta, large spatial volume, a specified continuum scaling, or a physical buffer uniform under refinement.

The trace-minus-Rayleigh strategy itself deteriorates with volume because the total excited trace accumulates even when an individual gap remains positive. The next useful task is to identify which local/shared-channel margin can enter a source-relative block or Schur estimate without requiring small global excited trace. A successful finite two-square certificate is a checked input and diagnostic for that task, not a substitute for it.


## Execution and rejection controls

The root executed the standalone standard-library checker after adding the
full retained-label factorial verification. All five cases passed with the
same outward bounds. It deliberately rejects a requested beta=lambda=4
threshold 1/8 that this trace estimate cannot prove, and rejects beta=16,
N=2 because its infinite trace-tail enclosure is unpaid. Failure of the first
gate means the certificate is too coarse; it is not a counterexample to a
sharper spectral inequality. See `CERTIFICATES.json` and `AUDIT.md`.

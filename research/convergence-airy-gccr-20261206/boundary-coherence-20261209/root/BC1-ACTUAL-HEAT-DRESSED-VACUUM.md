# BC1 — an explicit charge-coherent trial repairs the actual vacuum denominator

2026-12-09. **PROVED-DRAFT**, with separately labeled exact-rational
continuous-group certificates at beta16 and64. One retained research return.
The square graph reduction and its full cold spectrum are inherited from
ETD38/PST20 T4 and receive zero new credit.

## Actual graph and normalization

Take the complete four-link square with one spatial Wilson plaquette, all
four temporal link kernels at coupling beta>0, probability SU(2) Haar, and
the exact Gauss physical space. A spanning-tree integration gives
L2(SU2)^conj with orthonormal characters chi_n, n>=0, d_n=n+1 and
C_n=n(n+2). There is no electric winding sector on this disk graph.

Let K be the normalized one-link Wilson convolution, c_n=I_(n+1)(beta)/I1(beta),
and m(g)=exp[-beta(1-Re g)/2]. The entire physical transfer and its kinetic
Gram are

    A_beta=m K^4 m,
    G_beta=K² m² K².

They have the same nonzero spectrum and actual Perron root lambda0,beta.
Only a common scalar exp(beta) has been removed. No spatial magnetic factor
or representation tail is discarded.

The original character-fusion formula telescopes by DLMF10.29.1:

    G_nm=c_n² c_m² e^(-beta)
          [I_|n-m|(beta)-I_(n+m+2)(beta)].                 (BC1.1)

Indeed chi_n chi_m=sum_(ell=|n-m|,step2)^(n+m) chi_ell and the exact magnetic
character coefficient is 2(ell+1)e^(-beta)I_(ell+1)/beta. The recurrence
2(ell+1)I_(ell+1)/beta=I_ell-I_(ell+2) cancels all internal terms.
This is a continuous Haar identity, not finite-group quadrature.

## The actual trial and its return

For s>0 define the normalized heat-character trial

    v_(beta,s)(g)=Z_(beta,s)^(-1/2)
                  sum_(n>=0) d_n exp[-s C_n/beta] chi_n(g),
    Z_(beta,s)=sum_(n>=0) d_n² exp[-2s C_n/beta].          (BC1.2)

This is a globally smooth central SU2 heat kernel, not an assumed vacuum.
The coefficients specify all phases and multiplicities. In the two-path
spatial split they superpose thermal charges n~sqrt(beta).

**Theorem BC1.** For every fixed s>0,

    <v_(beta,s),G_beta v_(beta,s)>
        -> [s/((s+1)(s+2))]^(3/2).                       (BC1.3)

The right side has its unique maximum at s=sqrt(2). At this explicit choice,

    mu_beta/lambda0,beta ->1,
    ||(I-P_v)G_beta(I-P_v)||/mu_beta ->(3-2sqrt(2))²,
    ||v_(beta,sqrt2)-Omega_beta^G|| ->0,                 (BC1.4)

where the true positive Gram vacuum is normalized and its phase fixed.
Thus the trial gives the correct vacuum direction and a complete deflated
reserve on this actual graph, without solving for that direction first.

### Proof including the entire compact group

Use x=sqrt(beta)log g and the Haar isometry
U_beta f(x)=j_beta(x)^(1/2)f(exp(x/sqrt(beta))), with zero extension,

    j_beta(x)=beta^(-3/2)/(2pi²)
              [sin(|x|/sqrt(beta))/(|x|/sqrt(beta))]².

The inherited fixed-convolution Wilson local limit and Gaussian global
bound for K² are used with their actual normalization. In the exact
integral kernel K² m² K², Gaussian decay of each two-step convolution and
1-cos r>=2r²/pi² give, after the intermediate integral, a common square
integrable majorant C exp[-c(|x|²+|y|²)]. Completing squares proves this
bound uniformly in beta>=1; one uses
|x-z|²+|z|²+|z-y|²>=c'(|x|²+|y|²) in geodesic distances, then the Haar
cap scaling. Local product convergence supplies the Euclidean limit.
Dominated convergence therefore proves full Hilbert--Schmidt convergence
on the physical radial subspace to

    G_infty(x,y)=(4 sqrt(pi))^(-3)
       exp[-3(|x|²+|y|²)/16+x.y/8].                     (BC1.5)

The same conclusion also follows from the paid norm convergence of the
actual feature K²m and its adjoint; no unknown vacuum weight is imported.

For completeness, heat-kernel localization follows directly from Poisson
summation rather than a fixed-spin approximation. For 0<theta<pi,

    H_t(theta)=e^t sqrt(pi)/(4t^(3/2) sin theta)
      sum_(k in Z)(theta-2pi k)exp[-(theta-2pi k)²/(4t)]. (BC1.6)

This follows by differentiating the Jacobi Gaussian sum in theta. At
theta=0,pi take continuous limits. On [0,pi/2] the identity image and
sin theta>=2theta/pi give the Gaussian bound. On [pi/2,pi], pair the two
nearest images, use their zero at pi and the mean-value theorem, and
absorb the polynomial prefactor into a weaker exp[-c/t]. This gives
H_t(theta)<=C t^(-3/2)exp[-c theta²/t] for bounded positive t. Together
with ||H_t||²=H_(2t)(I), it proves

    U_beta v_(beta,s) ->g_s(x)=(2pi s)^(-3/4)e^(-|x|²/(4s))

in full L2(R3), including the antipodal region. Gaussian integration of
(BC1.5) against g_s yields (BC1.3). Differentiating its logarithm gives
sign(2-s²), hence the optimal s. Its value is
lambda_*=(sqrt2-1)^3. The radial complete Mehler spectrum of (BC1.5) is
lambda_* (3-2sqrt2)^(2k), k>=0, inherited and credited to T4/SC5.
Norm convergence, simplicity of lambda_*, and convergence of the trial
give the eigenvector and compressed-norm statements (BC1.4).

## Finite-beta exact-rational continuous spectral acceptance

The program checks.py does not use a numerical eigenvalue in acceptance.
For beta16 and64 it chooses a finite **integer** coefficient vector q
approximating (BC1.2), then encloses every entry of (BC1.1) by Fraction
arithmetic and an outward dyadic grid of192 bits.

DLMF10.25.2 supplies the positive Bessel series. After the next-term ratio
r falls below1, the remaining tail is bounded by next_term/(1-r), since
later ratios decrease. exp(beta) is enclosed by its analogous positive
Taylor series; reciprocating encloses exp(-beta). Thus this is an actual
continuous-kernel enclosure, not a numerical special-function assumption.

Let P retain characters0,...,R, v=q/||q||, mu=<v,Gv>, D=diag(c_n²).
Since 0<=m²<=1, 0<=G<=D²<=I. Hence

    Tr G²-Tr[(PGP)²]
       <=2 Tr[(I-P)G²]
       <=2 Tr[(I-P)G]
       <=2 sum_(n>R)c_n^4.                             (BC1.7)

Positive Bessel recurrence gives
c_(n+1)/c_n<=beta/[2(n+2)]. If r=beta/[2(R+3)]<1, the last sum is at most
c_(R+1)^4/(1-r^4). Thus every omitted character is included analytically.

The full rank-one residual has the exact identity

    ||G-mu |v><v|||_HS²=Tr G²-mu².

Both the complete second eigenvalue and the norm of P_vperp G P_vperp
are bounded by this Hilbert--Schmidt residual. Since lambda0>=mu,

    Tr G² < (1+q_*²) mu²
       => lambda1/lambda0 <q_* and ||P_vperp G P_vperp||/mu<q_*.

The program accepts q_*=1/20 using a strictly positive **rational** margin
(1+1/400)mu_lower²-HS_squared_upper. Exact numerators/denominators and
the integer trial vector are in checks.json. The analytic criterion is
standard residual/min-max mathematics and is not a separate counted event.

| beta | character cutoff R | rigorous acceptance | floating display of residual upper |
|---:|---:|---|---:|
|16|40|complete ratio <1/20|0.03878194|
|64|80|complete ratio <1/20|0.03037481|

Ordinary floating diagnostics at beta4,16,64,256 are separately labeled.
At beta256 the trial Rayleigh fraction is about0.9999990348, whereas the
zero-charge trial fraction is about0.002717116. Neither number is used
in the Fraction certificates.

## Scope and primary sources

Hall, arXiv:1707.02355v1, sections1.2--1.3, defines heat-kernel coherent
states; its heat convention has generator Delta/2, so our H_t corresponds
to Hall's time2t. No resolution-of-identity theorem is needed. The explicit
width, actual Wilson Rayleigh and full deflation are derived here.
DLMF10.29.1,10.25.2,10.32.3 were read for recurrence, positive series and
Fourier integral. The complete square spectrum is inherited from PST20 T4
and parallel ETD38. Fixed graph only; neither growing4D geometry, fixed
physical time nor torus electric sectors are certified. U1 has the analogous
heat trial and a positive fixed-graph reserve; this is not a confinement test.

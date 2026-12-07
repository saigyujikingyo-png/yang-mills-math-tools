# SC2 — a uniform compactification reference, with the two long directions paid per area

Status: PROVED-DRAFT. This is a quadratic adjoint-Laplacian theorem for a flat irreducible SU(2) twist. It is not an interacting mass-gap or vortex-gas theorem.

## Trigger, retrieval and retained mechanism

SC1 exposed the danger of importing a ground-state argument into a different thermal limit. The next obstacle is distinct: existing finite-four-volume traces cannot be carried to two infinite directions without their volume factor. After the SC2 trigger, SciSpace identified Tanizaki–Ünsal, *Center vortex and confinement in Yang–Mills theory and QCD with anomaly-preserving compactifications*, arXiv:2201.06166v2. The original PDF §2.2, especially equations (2.14)–(2.19), gives the clock/shift adjoint color momenta. It explicitly distinguishes the perturbative gap of local gluon fluctuations from the nonperturbative vortex mechanism needed for an area law. We retain the compact color-momentum gap and derive a uniform discrete heat-density payment.

## SC2.1 Exact compact spectrum and a refinement-uniform lower bound

Take lattice spacing a>0 and compact lengths L_j=a N_j, j=2,3, with positive integer N_j. The two other directions are infinite lattice lines. Put a flat single magnetic twist with SU(2) transition holonomies i sigma_2 and i sigma_3 in directions 2 and 3. In the adjoint representation their actions commute. The three real color components have compact phase pairs

    (0,1/2), (1/2,0), (1/2,1/2).

For each component, the nonnegative scalar covariant lattice Laplacian has eigenvalues

    lambda_a(p_0,p_1,n_2,n_3)
      = 4/a^2 [ sin^2(ap_0/2) + sin^2(ap_1/2)
                + sin^2(pi(n_2+alpha_2)/N_2)
                + sin^2(pi(n_3+alpha_3)/N_3) ].

Therefore the infimum over the two infinite momenta and all colors is exactly

    m_a^2 = min_{j=2,3} 4/a^2 sin^2(pi/(2 N_j)).

The elementary bound sin(x)>=2x/pi on [0,pi/2] gives

    m_a^2 >= 4/L_max^2,      L_max=max(L_2,L_3),

and m_a^2 -> pi^2/L_max^2 as a->0 at fixed compact physical lengths. In particular the inverse quadratic covariance has L^2 operator norm at most L_max^2/4. No lower bound is lost when the lengths of directions 0 and 1 tend to infinity. For U(1), the adjoint holonomies are trivial and a zero compact momentum remains, so this precise quadratic statement has no U(1) analogue.

This is a statement about the scalar adjoint Gaussian reference; a vector/ghost calculation must explicitly retain its component multiplicities and constraints. It does not identify the full gauge-invariant interacting spectrum with this free one.

## SC2.2 Heat trace per noncompact physical area

Define the compact one-dimensional heat sums

    theta_alpha^a(s,L) = sum_{n=0}^{N-1}
        exp[-4s/a^2 sin^2(pi(n+alpha)/N)].

Fold each momentum into |n+alpha|<=N/2. The same sine inequality and the Gaussian integral bound imply

    theta_0^a(s,L) <= A_L(s) := 1 + sqrt(pi) L/(4 sqrt(s)),
    theta_{1/2}^a(s,L) <= 2 exp[-4s/L^2] A_L(s).

For the half-shifted sum, pair positive and negative half-integers and use (n+1/2)^2 >= n^2+1/4. Extending a finite set of folded modes to the infinite integer or half-integer lattice only enlarges the sum. Thus the estimates include odd and even N; no continuum approximation has been made.

The compact color trace is

    Theta_tw^a = theta_0(L_2) theta_{1/2}(L_3)
               + theta_{1/2}(L_2) theta_0(L_3)
               + theta_{1/2}(L_2) theta_{1/2}(L_3)
      <= 8 A_{L_2}(s) A_{L_3}(s) exp[-4s/L_max^2].

The heat density per physical length on an infinite lattice line is

    k_a(s) = (1/(2pi a)) integral_{-pi}^{pi}
       exp[-4s/a^2 sin^2(p/2)] dp
      <= sqrt(pi)/(4 sqrt(s)).

The last inequality uses sin(|p|/2)>=|p|/pi and then enlarges the integral to R. Consequently the adjoint heat trace per noncompact physical area satisfies

    K_a(s) = k_a(s)^2 Theta_tw^a(s)
      <= pi/(2s) A_{L_2}(s) A_{L_3}(s) exp[-4s/L_max^2].

For s>=L_max^2, A_L(s)<=1+sqrt(pi)/4 and

    (pi/2)(1+sqrt(pi)/4)^2 < 4.

Hence the simple bound

    K_a(s) <= 4 s^{-1} exp[-4s/L_max^2]

holds for all lattice spacings and all compact integer sizes. The limit from finite long rectangular tori is the same heat density, by ordinary Fourier Riemann sums. The unnormalized heat trace itself grows with long-direction area, as it should.

## SC2.3 Explicit long-time logarithmic-determinant budget

Let ell>=L_max and m_0^2=4/L_max^2. The infrared heat representation obeys

    integral_{ell^2}^infty K_a(s) ds/s
       <= 4 exp[-m_0^2 ell^2]/(m_0^2 ell^4).

Proof: insert the preceding bound, use s^{-2}<=ell^{-4}, and integrate exp(-m_0^2 s). This is uniform per physical area under a->0. It pays the long-time part of a quadratic relative determinant or a massive Green-function estimate. Short-time relative subtraction still requires matching local heat coefficients or winding cancellation; no unrenormalized UV determinant is asserted finite.

## Revision and next obstacle

Route C has a legitimate Gaussian compactification starting point: the compact directions remove gluon zero modes and the remaining quadratic reference admits area-normalized uniform bounds. This repairs the immediate volume error without asserting an infinite-area interacting theorem. It leaves two independent tasks: topological-sector bookkeeping after fixing the magnetic twist, and a genuinely uniform expansion of fractional vortices including all multiplicities and interactions. SC3 addresses the exact bookkeeping and the missing connected-activity interface.

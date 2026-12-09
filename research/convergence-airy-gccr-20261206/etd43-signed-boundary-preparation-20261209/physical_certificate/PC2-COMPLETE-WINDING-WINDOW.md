# PC2 — actual winding population and the rank cost of a positive residual

**PROVED-DRAFT.** Same actual seven-link magnetic cell, probability Haar,
complete physical space and true Perron normalization as REPORT.md. This
whole result is one candidate ETD return. Its neutral, trace and rank
consequences are not separately counted.

## 1. The blocked route and its repair

PC1's fundamental character is the Wilson coupling score. Higher characters
are sign-changing and are not such scores. We initially considered extending
PC1 with positive covariance of arbitrary normalized characters under the
tilted Haar law. Exploratory checks found no counterexample, but neither a
valid general positivity cone nor a complete applicable original proof was
established. That correlation claim is **not used or declared proved**.

The replacement pays the representation cost before integrating. The path
telescoping and Cauchy–Schwarz mechanism in Diaconis–Saloff-Coste's original
comparison proof gives the elementary unitary estimate

    |e^(ik theta)-1| <= |k| |e^(i theta)-1|,
    1-cos(k theta) <= k^2 (1-cos theta).                   (PC2.1)

The first follows by writing the k-step difference as the sum of k translated
one-step differences; negative k follows by conjugation. This is a pointwise
circle identity and does not apply a finite-group theorem to continuous SU(2).

If g has quaternion angle theta, its doubled-spin m character is the sum of
the weights k=-m,-m+2,...,m. Their mean squared weight is m(m+2)/3. Hence,
for every g in SU(2),

    0 <= 1-chi_m(g)/(m+1)
       <= a_m [1-Re g],        a_m=m(m+2)/3.              (PC2.2)

The lower inequality uses |chi_m|<=m+1. Equation (PC2.2) remains valid far
from the identity, where the character can be negative; no local chart or
small-angle remainder occurs.

## 2. The actual Perron bridge supplies the correct single increment law

Keep h=M phi from PC1 and define

    C_h(g)=integral h(U)(K_U^3 h)(Ug) dU,
    dnu_beta(g)=p_beta(g) C_h(g) dg/lambda0.              (PC2.3)

h is strictly positive. Thus C_h is positive and (PC1.6) proves that nu_beta
is a probability law. This is the actual shared-edge increment marginal
with both actual vacuum endpoints; it is not an independent Haar replacement.

The already proved fundamental derivative formula gives

    E_nu Re g
      =c_1+(sum_n |h_n|^2 c_n^3 c_n')/
               (sum_n |h_n|^2 c_n^4) >= c_1.            (PC2.4)

Write epsilon_beta=1-c_1 in (0,1). Applying (PC2.2) first to nu_beta and
then to the original p_beta law gives

    E_nu[chi_m/(m+1)] >= 1-a_m epsilon_beta,
    c_m >= 1-a_m epsilon_beta.                          (PC2.5)

For every m, the normalized vector phi(U) chi_m(V) is an exact physical
vector in H_m. Schur orthogonality now gives its exact Rayleigh quotient

    r_m=c_m^3 E_nu[chi_m/(m+1)].                        (PC2.6)

Let lambda_m=||A restricted to H_m||. Compactness and positivity ensure
lambda_m is an actual eigenvalue in that complete block. When the bracket
in (PC2.5) is nonnegative, combining (PC2.5)-(PC2.6) gives the following;
otherwise positivity supplies its zero lower bound:

    [1-a_m epsilon_beta]_+^4 <= lambda_m/lambda0
                              <= c_m^3.               (PC2.7)

Both sides cover all m without truncation. The upper side is PC1's exact
unitary-fiber domination. The lower side does not assert lambda_m is the
Rayleigh value; min-max places an actual block eigenvalue above that value.

## 3. Full physical window: a growing family of genuine modes

For N>=1 let L_N=(A/lambda0)^N. Fix a spectral threshold rho in (0,1), and set

    R(beta,N,rho)=floor(sqrt(1+3(1-rho)/(4N epsilon_beta))-1).  (PC2.8)

For every integer 0<=m<=R one has 4N a_m epsilon_beta<=1-rho. Bernoulli's
inequality, applied to the nonnegative bracket, and (PC2.7) imply

    (lambda_m/lambda0)^N
      >= (1-a_m epsilon_beta)^(4N)
      >= 1-4N a_m epsilon_beta >= rho.                 (PC2.9)

Choose one unit eigenvector in each H_m attaining lambda_m. Different m
blocks are orthogonal and physical. Thus the actual complete spectral
projector `1_[rho,1](L_N)` has rank at least R+1, including the true vacuum.
Its odd rank is at least ceil(R/2), and its neutral nonvacuum rank is at
least floor(R/2). No assumption about the remaining angular multiplicities
is made; they can only increase the total rank.

Because epsilon_beta~3/(2 beta), along any N=N(beta)=o(beta),

    R(beta,N,rho) ~ sqrt((1-rho) beta/(2N)).             (PC2.10)

This is an actual simultaneous beta,N estimate on this fixed cell. Unlike
a fixed-graph Gaussian spectral limit it does not require N to remain fixed
while beta grows. The pointwise character and exact Bessel inequalities
paid that order of limits.

The actual heat trace consequently satisfies

    Tr L_N >= rho [R(beta,N,rho)+1].                    (PC2.11)

This lower bound is a physical trace, not an unprojected representation
dimension. In particular it does not multiply each m by an unjustified
(m+1)^2 after Gauss projection.

## 4. Consequence for every finite-rank positive residual construction

Suppose 0<=F<=L_N and E=L_N-F. If rank(F)<R+1, the (R+1)-dimensional actual
eigenspace just constructed contains a unit vector v in ker F. Therefore

    <v,E v>=<v,L_N v>>=rho,
    ||E||>=rho.                                        (PC2.12)

Consequently any strict residual acceptance ||E||<rho requires at least R+1
retained directions when the vacuum is included. In a centered construction
which handles the vacuum separately, at least R nonvacuum directions are
required. Sectorwise, the odd and neutral nonvacuum requirements are at
least ceil(R/2) and floor(R/2), respectively. This applies to native positive
Schur/Nystrom residuals, including redundant columns and upper midpoint
Gram repairs; it is a spectral-rank necessity, not a conditioning estimate.

It does not say that a rank-R frame exists with the desired residual, or
that merely putting one vector in each H_m controls its internal angular
tail. PC1's all-block upper bound and any complete radial certificate must
still pay that sufficiency side.

The m=2 instance also shows that the center-neutral nonvacuum sector is
soft: lambda_2/lambda0>=[1-(8/3)epsilon_beta]_+^4 tends to one. Thus changing
the task to neutral sources alone does not remove this hole's spectral
population. This is a genuine physical singlet, not a gauge coordinate mode.

## 5. Scope and primary reading

The chosen complex has all of its original magnetic action and one hole;
its growing low spectrum cannot be imported into the target 3D spatial
torus without a paid comparison. At fixed physical time N~1/a with
beta~log(1/a), N is much larger than beta and the rank lower bound (PC2.8)
becomes vacuous. The target's simultaneous growing geometry remains OPEN.
The analogous character telescoping mechanism is also available for U(1),
so this result is not a confinement discriminator.

Read Persi Diaconis and Laurent Saloff-Coste, *Comparison Techniques for
Random Walk on Finite Groups*, Annals of Probability 21(4) (1993),
2131–2156, Section 3 Theorem 1 and its entire proof, printed pp.2137–2138.
Author copy: https://pi.math.cornell.edu/~lsc/papers/comp-fg.pdf .
PDF SHA256: `445c5081f64a079096cac6805ff07e447c5c875fc5f2ce70d07b50d23fcb8489`.
The read was completed at **16:37:16 UTC**, after PC2's 16:35:17 trigger.
The source supplies the paid path comparison mechanism; (PC2.1)-(PC2.12)
are the explicit continuous-representation and actual-Wilson adaptation.

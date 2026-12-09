# Scoped cold review of root R1, R4, R5

Reviewer: same-team source_dynamics37, 2026-12-09. No extra ETD credit.
Read in full: root/PHYSICAL-EXCHANGE.md, root/GAUSS-PARTIAL-SWAP.md,
root/MAGNETIC-SWAP-COMMUTATOR.md. R2 and R3 are outside this review.
This is a mathematical manuscript review, not an external-model review or
Lean verification. Root scripts were not independently executed here.

## R1 — actual complete physical exchange law

**Pass within the displayed finite-lattice contract.**

The quotient normalization is correct. With bar-pi the pushforward of pi²,
integration of a symmetric target function under pi² equals integration
under bar-pi. Resolving the two orderings therefore gives Q=(a+b)/2 and
S=(a-b)/2. The 1/2 is necessary. Individually a and b, when defined through
an arbitrary representative section, need not have unit row integral;
their even combination does. The stated Gamma has total mass one and both
endpoint marginals exactly bar-pi.

The antisymmetric section lift is an isometry because the diagonal is
pi²-null and the two orderings have equal conditional mass. Direct
integration gives US=(P tensor P)U. The wedge spectrum is rho_i rho_j for
i<j. Positivity of the original Wilson transfer is essential here:
rho_i are nonnegative, so the largest wedge eigenvalue is rho_1,
attained on 1 wedge phi_1. This covers the neutral centered mode as well
as every electric character. Zero non-Gauss modes do not increase the norm.
The difference lift has norm squared Var_pi(f); its stated isometry is
correct for centered f.

The cap density in R1.7 was recomputed:
p_u(x,z) pi_u(dz) = L(x,z)u(z)/(u(x)r(x)) nu(dz).
It is normalized, symmetric as a density relative to pi_u, and its Haar
unitary form is r^{-1/2} L r^{-1/2}. Thus it is positive semidefinite.
The actual cap marginal is retained. The cross ratio cancels u,r,Z_u,
just as the vacuum cross ratio cancels Omega and lambda0. For N=1 the
endpoint magnetic factors cancel only inside that ratio; they remain
in the law. For N>1 the interior magnetic factors are correctly retained.
The inherited kappa comparison is invoked with its own hypotheses rather
than newly asserted.

The even-reference obstruction R1.8 is also exact: the symmetric lift of
phi_1 has eigenvalue rho_1. Its zero-extra-credit treatment is appropriate.

## R4 — Gauss compression of a local swap

**Pass, with one wording correction requested below.**

The representation uses the complete product boundary group. Each sector
has one normalized invariant tensor in V_q tensor V_q*, with dimension
D_q. Swapping only the left factors of two invariant states with charges
q and r produces unmatched left/right representations unless q=r.
Projection therefore annihilates q!=r. In a matched block the color
contraction equals Tr[(I_D/D)^2]=1/D, while the left multiplicity factors
are swapped. This proves R4.4 including its sign and normalization.
Pseudo-real SU(2) conventions do not change the positive purity factor
when the right representation is consistently written as the dual.

Squaring gives D_q^{-2} on matched sectors and zero elsewhere. Hence the
compressed operator is generally not an involution, even though the raw
swap is. The Haar-positive Markov property is compatible with this and
does not make it vacuum-reversible. The purity decomposition R4.6 is
correct because tracing over the right representation kills different
q sectors and leaves I_D/D on the left colors.

**Minor correction:** the sentence after R4.6 says an inverse on q_v<=J_v
"costs at least the explicit possible amplification" product(J_v+1).
That product is a uniform **upper bound** on D_q over the truncated set,
not a guaranteed lower bound on the necessary inverse norm. On the matched
support the exact cost is max over present sectors D_q; it can reach the
product if the maximizing charge sector is actually present. Unmatched
sectors remain noninvertible. Suggested wording: "the matched-sector
inverse has cost max_admitted D_q <= product_v(J_v+1), which can be as large
as this product when that sector occurs; no inverse restores the unmatched
sectors."

## R5 — actual magnetic commutator

**Pass for the isolated continuous one-square Wilson graph, not a claim
about every four-dimensional cut.**

The complete central basis is chi_n; four original link convolutions yield
c_n(beta)^4. The adjacent two-arc cut has two mixed vertices and dimension
D=(n+1)^2; its arc multiplicities are one. R5.2 follows from R4.4.

The character expansion coefficient is
m_n=2(n+1)I_(n+1)(t)/t=(n+1)F0(t)c_n(t), t=beta/2.
The SU(2) character fusion rule makes this specific multiplier's character
matrix nonnegative. The two displayed full sums for f_0 and f_1 follow
directly by orthogonality and chi_1 chi_n=chi_(n-1)+chi_(n+1), with the
n=0 convention handled by m_-1=0. Their n=0 lower terms are legitimate;
nothing is discarded with a wrong sign.

Since C kills |0,1> but fixes |0,0>, the commutator matrix element is
-f_0 f_1<0. Dividing by lambda0² and using lambda0<=exp(beta) yields
the stated normalized lower bound. Finally m0>=1 and m1>=beta/4 follow
from the nonnegative Bessel power series, so the coarse lower bound is
also correct. The U(1) counterpart has the same unmatched-charge issue
without the non-Abelian D factor.

## Strict novelty of R4 versus R5

They are two defensible, linked returns after repository deduplication:

1. R4 proves an exact kinematic admission failure and the corrected operator.
   It fails to be an involution even when the transfer is purely kinetic.
2. R5 attacks the proposed repair of retaining that corrected operator.
   In the same example C **does commute** with K tensor K, so the magnetic
   commutator failure is not implied merely by C²!=I. The explicit complete
   continuous Wilson calculation establishes a different dynamical
   obstruction, using representation-changing magnetic multiplication.

The standard boundary decomposition, swap purity identity and generic
observation that some noninvolution might fail to commute do not deserve
separate credits. R4's actual D_q/matching formula and R5's evaluated
original magnetic transfer are the substantive returns. One-square
commutator size is not a uniform continuum lower bound.

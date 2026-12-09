# SP3 — Signed coarea on source-accessible sets

Status: PROVED-DRAFT. This is a source-complete low-energy interface,
not an established Wilson profile estimate. It continues SP1 after the
distinct SP3 obstacle was recorded in TRIGGERS.md.

## 1. The reference measure may be the physical thermal diagonal

Retain the actual signed kernel, pi, C(S,tau) and E from SP1. Let theta
be any probability measure on the same measurable retained space. No
replacement of pi by theta in the operator or energy is made. Define

    h_theta(p)=inf { C(S,tau)/pi(S): theta(S)>=p, pi(S)>0 },
    omega_f^theta(p)=sup_{theta(A)<=p} integral_A |f|^2 d pi.

For a real normalized source f and 0<p<1,

    E(f) >= 1/2 h_theta(p)^2 [1-omega_f^theta(p)]^2.       (SP3.1)

If the supremum defining h is over an empty family its value is infinity;
for probability theta and the full set, the family here is nonempty.

Proof. In SP1 use S_t={f^2>t}. These sets are nested. The union G of
the sets with theta(S_t)<p has theta(G)<=p; this follows by taking a
countable cofinal collection of thresholds and measure continuity.
Tonelli implies

    integral_{theta(S_t)<p} pi(S_t)dt
      <= integral_G f^2 d pi <= omega_f^theta(p).

The remaining coarea mass is at least 1-omega_f^theta(p). Therefore

    h_theta(p)[1-omega_f^theta(p)]
      <= integral_0^infinity C(S_t,sgn f)dt
      <= sqrt(2 E(f)).

This proves (SP3.1), without deleting the energy of boundary edges
crossing a discarded set. The theta constraint is used only to identify
which level sets the source can appreciably occupy.

For an individual complex source, the same argument applied to both
real components gives the safe version with omega_f^theta(2p), for
2p<1: the union of the two discarded sets has theta mass at most2p.
For a conjugation-invariant source subspace with a uniform concentration
bound for every normalized real vector, (SP3.1) holds with that same
uniform bound for every complex vector, by the orthogonal real/imaginary
energy decomposition. This is the version used for real Wilson transfer
spectral subspaces; no factor2 is concealed by normalizing a component.

## 2. A uniform envelope gives a concrete profile scale

Suppose every normalized real source in a chosen subspace obeys

    |f|^2 d pi <= K d theta,  K>=1.

Then omega<=min(1,Kp). Taking p=1/(2K) yields

    E(f) >= h_theta(1/(2K))^2 / 8.                       (SP3.2)

The new input is the signed profile only on sets carrying at least
1/(2K) of the reference mass. It is still a support/phase infimum, not
an average local good-block probability. A lower bound for h_theta is
an actual dynamical statement that must be proved, not inferred from
the finiteness of K.

As a zero-count consequence, if theta=pi and the source entropy
H_f=integral |f|^2 log|f|^2 d pi is bounded, binary data processing gives

    omega_f^pi(p) <= min(1,(H_f+log2)/log(1/p)).

Indeed for q=integral_A f^2 d pi and a=pi(A)<=p, Jensen on A and A^c
gives H_f>=q log(q/a)+(1-q)log((1-q)/(1-a))
>=q log(1/p)-log2. This is a bound on source concentration under the
same pi, not an entropy-small change of the signed transition law.
Old source entropy/tail estimates are not counted again.

## 3. Actual physical admission, including the cap price

First take the actual Perron law pi_0=psi_0^2 dU and the normalized
physical block T_t=exp(-tH), with H>=0 and vacuum energy0. J_0 f=psi_0 f
is the exact isometry from the Perron source space to physical Haar
space. Fix E_star>0. Let k_s(U,U) be the diagonal of exp(-sH) and
Z_s=Tr exp(-sH)<infinity at the stated finite lattice. On the real
physical subspace with energies <=E_star, the elementary spectral
Cauchy--Schwarz inequality gives

    |J_0 f(U)|^2 <= exp(s E_star) k_s(U,U).

Therefore use the actual thermal probability

    d theta_s = k_s(U,U) dU/Z_s,
    K = exp(s E_star) Z_s.                              (SP3.3)

For a center character, both |f|^2 pi_0 and theta_s descend to the true
center quotient. The numerator of C and pi_0 remain the actual Perron
ones. The thermal envelope is inherited from the root's simultaneous
TC2 work; the new return is the exact admissible profile scale and
signed rounding (SP3.1)--(SP3.2), not another thermal-trace theorem.

If h_theta_s(1/(2K))>=h_star in a nontrivial character, every physical
eigenvector in that character with energy <=E_star has

    1-exp(-tE) >= h_star^2/8.

Consequently that whole character has spectral lower bound

    min { E_star, -log(1-h_star^2/8)/t }.                (SP3.4)

This is complete in the character: higher energies are covered by the
cutoff, and all low-energy sources by the uniform envelope. Positivity,
spectral projection, real structure and the physical time t are the
actual ones. Uniform positive h_star and usable K along refinement are
not supplied here. The neutral vacuum complement still needs its own
certificate, because an unrestricted neutral C has h=0 on the full set.

For an arbitrary cap u, one must also pay the multiplier in SP2.1.
If physical g has ||g||=1 and energy <=E_star, the cap test vector for
the congruence is f=J^(-1) sqrt(r)g, not simply J^(-1)g. Its normalized
source law obeys

    |f|^2 d pi/||f||_pi^2
      = r |g|^2 dU / integral r |g|^2 dU
      <= exp(s E_star) r k_s(U,U)dU / inf r.

Thus a valid envelope is theta_(s,r) proportional to r k_s(U,U)dU,
with K_r=exp(s E_star) integral r k_s(U,U)dU / inf r. A lower bound
specific to integral r|g|^2 may improve inf r, but must be proved.
Dropping this multiplier would apply a low-energy budget to the wrong
source. This weighted envelope alone is not a cap-to-physical gap
certificate: the excess potential in SP2.1 must still be absorbed, and
the neutral completion remains separate. It is a required normalization
guard, not a new counted event.

## 4. Primary proof scope and deduplication

Goel, Montenegro, Tetali, *Mixing time bounds via the spectral profile*,
arXiv:math/0505690v1, Definitions1.4--1.5, full Lemma2.1 proof, full
Theorem2.1 proof and ensuing Theorem1.1 proof, PDF pp.4--7 were read.
https://arxiv.org/pdf/math/0505690

Their key argument shifts a nonnegative function by a constant and uses
E(f-c)=E(f), then integrates a positive semigroup differential inequality.
That shift is not valid for the signed form here. No positive Markov
mixing theorem is asserted for the signed kernel. SP3 instead uses the
phase-preserving coarea proof of SP1 and a paid deletion of level-set
mass. Its profile constraint theta(S)>=p also differs from the paper's
small-support spectral infimum.

ETD30 DS2 slow-projector capacity and ETD33 source-tail admission are
inherited; neither supplied this signed large-reference-mass rounding.
The mean Wilson action, local good geometry, finite source cardinality
or center detector occupation alone do not establish h_theta(p)>0.

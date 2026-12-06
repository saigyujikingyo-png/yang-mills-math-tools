# Read-only integration audit of concurrent NEON III

2026-12-06. Reviewed the concurrently added
`NEON-III-CENTER-BALANCE.md` and `scalar/neon_iii_center_checks.py` at
`d1b574040a362e00d2283540bffbc59d3ca68319`. No upstream source was changed.
This review concentrates on sections 1, 4 and 3f; the core localization
proof in sections 3a--3e is independently reviewed in
[UPSTREAM-ODD-LOCALIZATION-REVIEW.md](UPSTREAM-ODD-LOCALIZATION-REVIEW.md).

## 1. Compatibility with the sector-weight packet

Section 1 agrees with the present packet: ordinary Wilson A=MKM is PSD,
the four-background odd numerator is a Fourier difference, and small
aggregate odd weight need not force a rare conditional background small.
The revised single-twist free projection is explicitly a quadratic
diagnostic. It is not a proof of a finite-size ascent threshold or the
interacting neutral purity required by the direct contraction certificate.

The new common-law representation is a useful additional physical target;
it does not change the validity of the positive electric-tail certificate,
the neutral-purity/charged-ratio contraction lemma, or their missing
refinement-uniform finite-box inputs and separate spatial extension.

## 2. Active constraints and center imbalance: analytic audit passed

The edge decomposition U_e=(-1)^sigma_e q_e with a measurable SO(3) lift
has normalized Haar measure equal to the product SO(3) measure and uniform
binary signs. The one-plaquette expansion has nonnegative active weight
v_p=exp(2 beta |h_p|)-1. Averaging the binary edge signs and the three
temporal twist bits therefore gives

    Z_(n,m)=int dq sum_B W_B(q) 2^(-rank D_B)
                1_{z_B+m t_B in image D_B}.

For the common reference with m also averaged uniformly, the rank becomes
rank[D_B,t_B], with compatibility z_B in image[D_B,t_B]. Conditional on
(q,B), the magnetic label m is either uniform or forced. It is forced
exactly when t_B is not in image D_B. On the forced event D, chi=(-1)^m.
Consequently

    b=(Z_(n,0)-Z_(n,1))/(Z_(n,0)+Z_(n,1))
      =E_ref[chi 1_D],
    p_2^n=b/(1+b).

Both normalization factors and the last conversion are correct. The
Wilson ordering supplies b>=0; the auxiliary expansion by itself need
not give that sign for arbitrary artificial binary constraints.

Finite-field duality gives t_B notin image D_B iff there is y with
D_B^T y=0 and y.t_B=1. The first E columns enforce a closed mod-2
plaquette surface, the extra three columns enforce zero temporal twist
pairings, and y.t_B=1 detects the specified spatial twist. Compatibility
with the augmented image ensures chi=(-1)^(y.z_B) is independent of
which witness y is chosen. These assertions retain homology and do not
replace the interacting signs by an independent sign model.

The warning about dense detection at fixed finite geometry is also sound.
The common physical ensemble has zero-action minima. Compactness and
the finite-dimensional Laplace principle force total corrected plaquette
deficit toward zero as beta tends to infinity at fixed lattice sizes.
Conditional active probabilities then tend to one on every plaquette,
so B is full with probability tending to one. A full spatial 23 plane
is a detecting closed surface. This does not exchange that limit with
refinement N proportional to 1/a. Small imbalance must therefore come
from balance of the forced signs, not an unsupported rare-cycle claim.

## 3. A conditional exchange lemma paying the imbalance

Let nu be the actual common reference probability above, D its forced
event, and chi:D->{-1,+1}. Suppose G is a measurable subset of D and
J:G->G is a measurable involution such that chi(Jx)=-chi(x). Set
mu=nu restricted to G. Assume mutual absolute continuity and

    exp(-epsilon) <= d(J_*mu)/dmu <= exp(epsilon)

almost everywhere. Then

    |b| <= nu(D minus G)+nu(G) tanh(epsilon/2).         (E.1)

Proof. Let r=d(J_*mu)/dmu and b_G=int chi dmu. Sign exchange gives
int chi d(J_*mu)=-b_G. Thus

    |b_G| <= (1/2) int |1-r| dmu
           <= (tanh(epsilon/2)/2) int(1+r) dmu
           =nu(G)tanh(epsilon/2).

The remaining forced set contributes at most its mass. If
nu(D minus G)<=delta, then (E.1) implies

    |b| <= B=delta+(1-delta)tanh(epsilon/2),
    p_2^n <= B/(1+B),                                 (E.2)

where the last step additionally uses the Wilson sign b>=0. The sharper
form (E.1) can retain a small total forced mass when available.

All density ratios here are relative to the actual common law including
q, the active set B, the rank weight, compatibility, and the shared
partition normalization. A map between isolated flat twist eaters does
not establish these hypotheses. Constructing such an exchange with
uniform cost remains an open non-Abelian input; this is a conditional
budget lemma, not the missing map itself.

## 4. Additional check of the classical-background barrier claims in 3f

The 10 and 11 algebraic barriers check out independently of the core 00
localization proof.

For 10, write s=|u1 cross u0|^2 and r=|u3|^2. The minimum eigenvalue of
the sum of the two cross-product quadratic forms is
2s/(|u1|^2+|u0|^2+sqrt((|u1|^2-|u0|^2)^2+4(u1.u0)^2)) >=s/2.
Therefore H>=1-s+s r/2>=r/2. The equatorial collar |a3|<=1/2
has H>=3/8, exactly as stated.

For 11, with A1=|u1|^2, A3=|u3|^2 and h=u1.u3,
H>=2-A1-A3+A1 A3-h^2
 =1+(1-A1)(1-A3)-h^2>=1-h^2.
The |h|<=1/2 collar consequently has H>=3/4. The sign(h) trial is
gauge invariant, C3 odd and C0 even; a sign change outside this collar
requires a chord jump at least 1/2 in link 1 or link 3.

The beta^(-1/2) product-cap argument gives a positive constant lower
bound for the background Perron root: the product kernel lower bound
scales as beta^(9/2), cap volume as beta^(-9/2), and the normalized
magnetic multiplier is bounded below there. Combined with the ground
equation and the explicit kernel tail, these collar barriers support
exponential-in-beta *upper* bounds on the corresponding odd gap in
those fixed reduced models. The constants are qualitative, not useful
certificates at beta=1--16. No analogous C3 claim is made for 01, whose
flat doublet is in C1. Actual four-background trace weights remain unpaid.

## 5. Actual read-only execution

Loaded the existing script through Python importlib and ran only
`free_check(); center_check()`. The record is
[UPSTREAM-NEON3-CHECKS.json](UPSTREAM-NEON3-CHECKS.json).

- 8,192 exact active-subset cases passed; 4,753 compatible free and
  1,994 compatible forced cases.
- The actual 2^4 incidence ranks passed: (48,49), and (45,45) with the
  23 plaquettes omitted.
- Floating free neutral values at rho=2 and 2.5 reproduced
  0.00014138505512101585 and 0.00000604722492636394.
- CG and spectral functions were not run in this review. The record
  must not be described as a full upstream-script replay.

Source SHA-256:
`4a815273aae5171c2e3222b64ce8ae4688cd4d27411a7998b492a3b999c5b9d2`.

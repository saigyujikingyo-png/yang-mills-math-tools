# ETD35 CF — actual positive center augmentation and topological locking

2026-12-08. PROVED-DRAFT, with the restricted ETD30B R2 input explicitly
retained below. This is ONE combined new event. The signed Edwards–Sokal
factorization and rank counting in ETD23/24 are inherited, not new discoveries.
The new quantitative return is the paid target-specific inactive-surface
bound using the restricted new moment theorem. We place it inside the
complete target-label posterior on the original four-dimensional law and
retain its signed-source/algorithmic implications; the posterior algebra
itself is not counted as a separate discovery.

## 1. Complete positive law, including the target bit

Use normalized SU(2) Haar links on a periodic four-torus, side lengths >=4.
The target bit m has equal prior at each fixed other label k. The k prior
remains the given nonnegative prior. Let t=t23 be a fixed closed Z2
two-cocycle representing the target coordinate twist.

Disintegrate each link into its actual SO(3) value q_e, a fixed measurable
SU(2) lift V_e(q_e), and a uniform center bit sigma_e:
U_e=(-1)^sigma_e V_e. Product Haar becomes product SO(3) Haar times
uniform counting on the sigma bits. For the fixed other-label correction
eta(k), write

    eta(k,p) Re V_p = (-1)^z_p u_p,  u_p=|Re V_p| in [0,1],
    r_p=beta u_p, p_p=1-exp(-2r_p).

At u_p=0 choose z_p arbitrarily; p_p=0 makes that choice irrelevant.
The original Wilson factor is exactly

    exp[r_p (-1)^((d sigma)_p+m t_p+z_p)]
      =exp(r_p)[(1-p_p)+p_p 1_{(d sigma)_p+m t_p=z_p}].     (CF.1)

Introduce active faces A through this identity. No original interaction
or SO(3) coordinate has been deleted. With M_A having rows
((boundary p),t_p) and right side z_A, its exact positive (q,k,A) marginal is

    dnu = Z_av^-1 pi(k) dq exp(sum r_p)
      product_(p in A) p_p product_(p notin A)(1-p_p)
      2^(-rank M_A) 1_{M_A x=z_A is consistent}.             (CF.2)

Here x=(sigma,m), and the factor 2^-rank includes the normalized counting
over ALL original link bits and m. With normalized target prior 1/2,
Z_av=(Z_0+Z_1)/2, where Z_m includes the original k prior. If the earlier
convention Z_sum=Z_0+Z_1 is used instead, replace the prefactor in (CF.2)
by 2/Z_sum. This is the same actual common probability law and retains
both original class masses. An arbitrary
nonnegative source measurable in (q,k) can be included as a multiplier;
a general source of sigma cannot be silently put into (CF.2).

The primary plaquette random-cluster/PLGT coupling of Duncan–Schweinhart,
Theorem 4 and Proposition 20–21, motivates this construction. Their
ferromagnetic FKG, phase-transition and Wilson-loop probability conclusions
are NOT imported to this frustrated, inhomogeneous, SO(3)-weighted law.

## 2. Exact signed target posterior

Given a consistent (q,k,A), the original (sigma,m) is uniform on the affine
solution space. Let H(A) denote the event that there is a two-chain c,
supported in A, with

    boundary c=0,  <t,c>=1.                                 (CF.3)

Equivalently the row space of M_A contains the target coordinate vector.
If H(A) fails there is a homogeneous solution with m=1, so m is fair.
If H(A) holds, any c as above forces

    m=<z,c> modulo 2.

Two choices of c differ by a zero row combination; consistency ensures the
same sign. Define Phi(q,k,A)=(-1)^<z,c> on H and 0 off H. Then exactly

    E[s | q,k,A]=Phi(q,k,A),
    b=E_nu Phi,   |Phi|=1_H.                                (CF.4)

Changing the arbitrary link lifts changes z by a coboundary, and does not
change <z,c> for a closed c. A local gauge change likewise induces lift
coboundaries. Thus H and Phi are independent of gauge coordinates. This is
a topological signed surface observable, not raw-link replica distance.

Its unsigned version still loses the relevant information: P(H) close to one
places no lower bound on |E Phi|. Forced positive and negative classes may
cancel. No implication from posterior recovery to global class bias is used.

## 3. Actual joint inactive probability, with paid hypotheses

For this section ONLY assume the precise ETD30B R2 law:

- isotropic beta>=1 and no inserted source;
- every period is a power of two at least four;
- uniform prior on a coordinate subgroup of twists, containing t23;
  all forbidden coordinate bits fixed to zero.

Write V=product N_j and delta_p=1-W_p for the original corrected faces.
The proved R2.12 input, at proof commit 225e6dd21bf81c0ffccbd47c58b6a7dac0b55e47,
is

    E exp[(t4 beta/K4) sum_(p in S) delta_p]
      <= M_(beta,V)^(|S|/K4),
    t4=1/32, K4=1536.                                      (CF.5)

It has its own closed-cochain site-reflection proof. The broader ETD11
tail is not assumed or re-audited. M_(beta,V) is exactly the R2 constant,
uniformly bounded on its stated log(beta)=O(V) paths.

Conditionally on all original links and labels, activations are independent.
The probability that a face is inactive is

    exp[-2 beta max(W_p,0)].

For c=t4/K4<=2 this is at most exp(-c beta W_p). Therefore, for ANY fixed
set S of distinct original faces,

    P(S subset A^c) <= q_beta^|S|,
    q_beta=exp(-beta/49152) M_(beta,V)^(1/1536).              (CF.6)

This is an actual joint bound obtained after integrating the correlated
Wilson exterior. It does not assert independent inactive faces.
A one-point mean-energy estimate alone could not have supplied (CF.6).

## 4. The complete target is almost always forced in this augmentation

The complement of H has a useful exact topological characterization:

    H(A)^c iff there exists a link cochain a with (d a)|_A=t|_A.

Then gamma=t+d a is closed, represents exactly the class t, and is supported
on inactive faces. Join primal faces that belong to a common cube; the
degree is at most 20. Each connected component of gamma is itself a closed
cochain: all occupied faces of a cube are adjacent, so closure cannot be split
between different components. At least one component has nonzero 23 flux.

A closed cochain with nonzero 23 flux has at least N0 N1 faces. For each
fixed (x0,x1), its pairing with the coordinate 23 torus is one; these N0 N1
disjoint coordinate planes each contain at least one 23 face. This argument
retains the target-specific area, not just the minimum of all six areas.

Rooted connected n-face sets are at most 80^(n-1): use an ordered rooted
spanning tree, at most 4^(n-1) tree shapes and 20 choices per tree edge.
Combining this with (CF.6), if 80 q_beta<1, gives

    P(H^c) <= epsilon_top
       := min(1, 6 V q_beta (80 q_beta)^(N0 N1-1)/(1-80q_beta)).
                                                                  (CF.7)

The constants are deliberately conservative and may require very large beta.
They are asymptotic certificates, not estimates for current simulations.
On allowed dyadic fixed-physical-geometry refinement paths with
beta proportional to log(1/a), bounded M and positive physical side lengths,
epsilon_top tends to zero. This proves gauge-coordinate-independent
topological activation under the stated actual Wilson law. It still does
not evaluate the signed mean in (CF.4).

## 5. Source matrices survive; the free part has a paid remainder

For arbitrary square-integrable target-independent source amplitudes phi_i,
let

    B_ij=E[conjugate(phi_i) phi_j],
    A_ij=E[s conjugate(phi_i) phi_j],
    H_ij=E[Phi conjugate(phi_i) phi_j].

Use the augmented ORIGINAL law before integrating sigma. On the forced set,
s=Phi for every compatible state, whether or not the source is invariant.
Consequently, for B_free=E[1_(H^c) phi* phi],

    -B_free <= A-H <= B_free.                               (CF.8)

All inequalities are Hermitian quadratic-form inequalities.
If the entire admitted source space has an actual density price

    |sum c_i phi_i|^2 <= R E|sum c_i phi_i|^2

pointwise, then (CF.7) implies

    -R epsilon_top B <= A-H <= R epsilon_top B.              (CF.9)

APO20 SP5 supplies such R for its finite unpinned gauge-invariant source
spaces, priced by chord degrees. That inherited result is credited rather
than re-counted. It is not automatically a price for nonlinear half-block
messages or arbitrary physical L2 sources.

Thus the relevant next quantity is the signed forced-surface matrix H,
not a probability of no active topological surface. This is not a bound
on H: the nonperturbative sign cancellation remains OPEN.

## 6. A zero-count algorithmic consequence

Consider the exact augmented conditional Gibbs move: at fixed (q,k), sample
A given (sigma,m), then sample a uniform compatible (sigma',m') given A.
This reversible data-augmentation kernel is a legitimate center update.
On H the target cannot change; off H the old and new target bits are
independent fair bits conditional on A. At stationarity,

    P(m'!=m)=P(H^c)/2,
    <s,(I-K_center)s>=P(H^c).                               (CF.10)

It follows directly from the Rayleigh variational definition that, whenever
Var(s)=1-b^2>0,

    gap(K_center) <= P(H^c)/(1-b^2).                        (CF.11)

K_center alone also leaves q fixed and is not globally ergodic. More usefully,
let K_other be any reversible original-law kernel which preserves m, and
K=theta K_center+(1-theta)K_other. The same tested label gives

    gap(K) <= theta epsilon_top/(1-b^2).                    (CF.12)

This conclusion still applies if K_other efficiently resamples the continuous
variables at fixed m. It describes this particular sampler, not the physical
transfer operator. If the desired physical class balance |b|<=q<1 were true,
this center-cluster sampler would nevertheless have exponentially small
algorithmic gap in the regime of (CF.7).

No simulation was run or claimed. The Rayleigh calculation is elementary;
the inaccessible LPW PDF is recorded as a retrieval failure, and no unread
external theorem is invoked.

## 7. Boundaries of the conclusion

The algebraic coupling extends to any group with a central Z2 and a linear
Wilson trace factor, including a U(1) sign split. The new inactive-tail
application uses the explicitly SU(2) R2 input. Neither the general algebra
nor the prevalence of forcing is a non-Abelian confinement diagnostic.
Removing coordinate-dependent raw locking has exposed a genuine
topological sign problem; it has not solved the physical signed expectation.

The new CF event comprises the paid full-target topological bound and its
same-law interpretation. The elementary expansion/rank algebra, source-price
adapter, sampler corollary and primary-source refresh add no extra events.

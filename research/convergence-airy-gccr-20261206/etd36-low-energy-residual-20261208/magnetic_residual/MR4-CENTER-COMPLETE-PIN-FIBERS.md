# MR4 — Exact center stabilizer and a normalized orbit of pin fibers

Status: **PROVED-DRAFT** for the actual finite SU(2) Wilson kernel.
The result repairs the center action on a restricted domain. It does
not identify the spectrum after cycle pinning with the original physical
spectrum; that comparison remains a separate, unpaid hypothesis.

## 1. Which centers survive an identity pin domain?

On the periodic spatial three-torus let H=(Z2)^3 be the electric-center
group. Choose its flat edge cocycles omega_h, linear in h. Its original
action is U_e -> (-1)^(omega_h(e)) U_e. All original Wilson plaquettes,
including a fixed static magnetic background, are invariant. The Gauss
projector and kinetic transfer also commute with this action.

For a pinned edge graph W, a center transform of the domain U_W=I can
be restored by vertex gauge transformations if and only if

    omega_h|W = d b_h on W.                         (MR4.1)

Sufficiency follows by multiplying the vertex gauges by the central
signs (-1)^b_h. For necessity, a gauge transformation sending the
transformed W edges back to I must satisfy
g_t=(-1)^omega_h(e) g_s along each edge, up to the fixed orientation
convention. Multiplying around a cycle forces its total sign to be1.
An arbitrary noncentral root gauge cannot change this central holonomy.
Conversely, zero sign on every W cycle lets one define b_h by path sums
from a root in each component; cycle independence makes it well defined.

Thus the exact stabilizer modulo gauge is

    H_W={h: <omega_h,c>=0 for every c in Z_1(W;F2)}
       =ann(im[H_1(W;F2)->H_1(T3;F2)]).             (MR4.2)

If the displayed homology image has rank k, then |H_W|=2^(3-k).
Contractible cycles do not break a center action, though they still
constrain physical holonomies. A forest has k=0 and permits all eight
centers after compensation, even when some of its edges cross the
chosen representative seam. Conversely, a pinned winding cycle with
odd pairing cannot be repaired by changing gauge coordinates.

## 2. The smallest central fiber orbit

Use MR3's forest T of W and let C=W\T, b=|C|. For every h, choose b_h
by its path sums along T, with zero value at each root. Then

    eta_h=omega_h+d b_h

vanishes on T and is linear in h on every edge. Its restriction to C
defines a linear map H -> F2^C with image Omega of size d=2^k and kernel
H_W. Define one pin fiber for each zeta in Omega:

    X_zeta={U_T=I, U_c=(-1)^zeta(c)I for c in C}.

The remaining edges carry their original probability Haar coordinates.
The compensated center action U_e -> (-1)^eta_h(e) U_e sends X_zeta
to X_(zeta+eta_h|C). The construction is linear, so the compensated maps
form an exact action of H, not merely a projective action. They preserve
Haar and act on residual Gauss-invariant functions. Including all Omega
is necessary for a union of these central fibers to be H invariant and
to contain X_0.

Let X_Omega be their disjoint union with the explicit measure

    dmu_Omega=(1/d) sum_(zeta in Omega) dmu_zeta.     (MR4.3)

This is a restricted-domain probability measure, not the original Haar
measure conditioned on a positive-probability event. Its normalization
must remain explicit.

## 3. Actual kernel, all center characters, and smoothing price

Let A(U,V)=M G K M be the continuous actual physical Wilson kernel.
Define A_Omega on X_Omega using the same kernel values for every pair
of fibers and the measure (MR4.3). In particular, keep the off-diagonal
cross-fiber kernel entries. Replacing this by a direct sum of diagonal
fiber operators would delete actual transitions.

Positive-definite kernel restriction makes A_Omega positive semidefinite.
Its actual strictly positive kernel gives its own Perron root. The full
compensated H action is unitary, and A_Omega commutes with it. Therefore

    Pi_chi=(1/8) sum_(h in H) chi(h) C_h            (MR4.4)

are genuine orthogonal character projectors, summing to the identity on
the restricted residual-Gauss Hilbert space. Every sector appearing in
this operator is retained. This does not imply that every sector is
nonzero on an arbitrary degenerate graph, or that the restricted sectors
have the original unpinned spectra.

For theta>0, define the physical smoothed restriction map into this
normalized union by its components R_zeta K^(theta/2)G. MR3's proof
works at any central C pin: the one-link evaluation norm is independent
of the evaluation point. Hence for every physical f,

    ||S_Omega,theta f||^2
       =(1/d) sum_zeta ||R_zeta K^(theta/2)G f||^2
       <=H_theta^b ||f||^2.                        (MR4.5)

There is no additional factor 2^k. This conclusion uses the probability
factor1/d in (MR4.3). With unnormalized counting measure the squared norm
budget is multiplied by d, and the whole integral operator is likewise
rescaled. Neither convention can be silently mixed with a Perron root
computed in the other convention.

For 0<theta<=1, the same theta-factorization as MR3 gives, for the
original kinetic cut,

    ||A_Omega-A_Omega,J||
      <=B_max,Omega*t_J^(1-theta)*H_theta^b.         (MR4.6)

Each fiber is a center-plus-gauge image of X_0, so actual magnetic
invariance gives B_max,Omega=B_max,pin. All eight finite character
blocks and the actual orbit-pinned Perron normalization can therefore
be used in a correct restricted-domain certificate. MR2's continuous
positive residual Gram restrictions can also be assembled across this
same normalized union; cross-fiber entries and error normalizers must
be kept.

## 4. The precise remaining obstruction

If b=0, Omega has one fiber and MR3's unitary proves equality with the
original physical spectrum. If b>0, restoring the center action does
not restore the removed continuous cycle holonomies. An original-to-pin
physical-time comparison is still needed. A successful orbit-pinned
eight-sector certificate alone proves no gap for the original Wilson
operator. This is why identifying the stabilizer precedes spectral use.

On a single winding circle, pinning every edge to I leaves one point;
its center-odd sector cannot be represented on that point. Adding the
two central holonomy fibers I and -I gives the exact two-point center
action with even and odd eigenvectors, but still samples only two points
of the continuous holonomy. This elementary SU(2) domain control displays
both the repair and the missing comparison.

## 5. Primary mechanisms read

Pierre van Baal, *Gauge Theory in a Finite Volume*, Acta Physica Polonica
B20 (1989), pp.295--312, section3, printed pp.298--299, equations(12)--(15)
and the full intervening construction were visually read from the
publisher facsimile. They explicitly distinguish periodic gauge
transformations from transformations periodic up to center and derive
their electric-flux character action. No perturbative effective
Hamiltonian conclusion from the article is imported.

https://www.actaphys.uj.edu.pl/fulltext?page=295&series=Reg&vol=20

Philippe de Forcrand and Lorenz von Smekal, *'t Hooft Loops, Electric Flux
Sectors and Confinement in SU(2) Yang--Mills Theory*, arXiv:hep-lat/0107018v2,
22 June2002, section “Twisted Boundary Conditions and Electric Fluxes,”
equations(2)--(10), including the group action and Fourier construction,
were read from the original arXiv PDF. The source's numerical confinement
evidence is not a proof input here.

https://arxiv.org/pdf/hep-lat/0107018

The original 't Hooft1979 article was located in the author's publication
list and publisher metadata but its complete proof was not retrieved;
it is not labeled fully read. MR3's read tree-coordinate proof is reused.
The cycle-annihilator criterion, minimal fiber orbit, normalized
cross-fiber kernel and no-extra-fiber-factor bound are derived above.

Late concurrent credit: SMA20 BS5 already gives an arbitrary
protected-set cochain criterion and pinned-kernel invariance. The
cycle-annihilator part here is a rederivation/direct adapter and receives
no separate novelty credit. MR4's retained return is the minimal
center-complete cross-fiber physical operator with its probability
normalization and no-extra-fiber heat price. See
[LATE-CONCURRENT-REVIEW.md](LATE-CONCURRENT-REVIEW.md).

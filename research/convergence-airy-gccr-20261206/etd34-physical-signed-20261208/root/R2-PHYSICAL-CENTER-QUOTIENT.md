# R2 — an exact signed common law for the physical electric sectors

Status: **PROVED-DRAFT**, finite original pure SU(2) Wilson, same fixed
magnetic background and physical transfer A as R1. This supplies an exact
physical admission map. It does not supply phase occupation or a gap.

## 1. Obstacle and source return

An endpoint lift parity in a frozen rotor/corridor is not automatically
the original target class or a physical electric charge. ETD28 already
constructs signed section kernels for a conditional strip; that generic
construction and its section covariance are inherited. The new return
identifies a quotient kernel of the **actual Gauss-projected, vacuum Doob
physical transfer**, including all electric sectors and the neutral block.

Primary mechanisms read: de Forcrand--von Smekal, hep-lat/0107018v2,
eqs. (2)--(10), for the temporal-twist/center-character distinction;
Lange--Liu--Peyerimhoff--Post, arXiv:1502.06299v3, definitions 2.3 and 3.1,
eqs. (2.10)--(2.11), for switching invariance. No numerical confinement
claim or graph Cheeger hypothesis is imported.

## 2. The physical Doob kernel

Normalize Omega in L2(X,dU), and put pi(dU)=Omega(U)^2 dU. For N>=1,

\[
 p_N(U,V)=\frac{A^N(U,V)}{\lambda_0^N\Omega(U)\Omega(V)}.
                                                               \tag{1}
\]

This is a symmetric positive Markov density with respect to pi. It is
invariant under simultaneous C_h at both endpoints and under independent
ordinary gauge transformations at either endpoint. The latter follows
from the two P_G projections in A, not from an assertion that raw links
in different replicas are aligned. The corresponding L2(pi) operator is
unitarily equivalent to A^N/lambda_0^N. Its non-Gauss complement is zero.

Let H=(Z2)^3, or a specified subgroup of independent global center seams.
Its action on the **raw** spatial link configuration space X is free:
a nonidentity seam multiplies at least one link by -I, and U=-U has no
solution in SU(2). A finite group acting freely on this compact standard
Borel space admits a measurable section r:Y=X/H -> X: for example choose
the first orbit point in a fixed Borel total order. Continuity of r is
neither claimed nor needed. Let pi_bar be the pushforward of pi. Invariance
and freeness give the exact disintegration

\[
 \int_X f,d\pi=\int_Y\frac1{|H|}\sum_{h\in H}
                        f(C_h r(y)),d\bar\pi(y).              \tag{2}
\]

The quotient here is by H, not by the local gauge group. Gauge redundancy
is removed by the operator P_G already present. This avoids assuming that
the center action is free on the gauge-orbit space, where stabilizers can
indeed occur.

## 3. Positive lifted pair law and exact sector unitary

Define on (y,z,h) the probability measure

\[
 d\nu_N(y,z,h)=\frac1{|H|}p_N(r(y),C_h r(z))
                         d\bar\pi(y)d\bar\pi(z).              \tag{3}
\]

Summing h gives a symmetric Markov density Q_N, with both actual
marginals pi_bar. For each real character chi:H->{+1,-1}, define

\[
 S_{\chi,N}(y,z)=\frac1{|H|}\sum_h\chi(h)
                            p_N(r(y),C_h r(z)).               \tag{4}
\]

The posterior marker is xi_chi=S_chi/Q, so |xi_chi|<=1, without dividing
by a rare character/sector mass. Define the isometry

\[
 (U_\chi f)(C_g r(y))=\chi(g) f(y).                          \tag{5}
\]

Its range is exactly the chi-equivariant subspace of L2(pi). Substitution
of (2) into the Markov action proves

\[
 U_\chi S_{\chi,N}=P_N U_\chi.                              \tag{6}
\]

Thus S_chi is self-adjoint positive semidefinite, and

\[
 \boxed{\|S_{\chi,N}\|=
 \|(A/\lambda_0)^N|_{\mathcal H_{\rm phys,\chi}}\|.}         \tag{7}
\]

Zero non-Gauss modes in the larger equivariant domain do not change this
norm. For the trivial character S_1=Q, its constant is the true vacuum
in Doob coordinates and

\[
 \boxed{\|Q_N-\Pi_{1}\|=
 \|(A/\lambda_0)^N|_{\mathcal H_{\rm phys,0}\ominus\Omega}\|.}
                                                               \tag{8}
\]

All seven nontrivial characters, and (8), are needed for the complete
physical centered space. One binary seam cannot silently cover the
electric sectors even under that seam or the neutral excitations.

## 4. The class label and normalization are not being renamed

In (3), h is the relative endpoint center gluing of this actual open
vacuum-capped block. It is not an arbitrary sparse-corridor sign. Nor is
(3) the original periodic sum of twisted partition functions: their
relation is a **trace**, not equality of these different probability laws.
Specifically,

\[
 \operatorname{Tr}S_{\chi,N}
 =\lambda_0^{-N}\operatorname{Tr}(E_\chi A^N)
 =\frac1{|H|\lambda_0^N}\sum_h\chi(h)
                         \operatorname{Tr}(C_h A^N).         \tag{9}
\]

Every original twisted trace and its scalar is retained in (9). The
trace is the spectral trace or the invariant kernel diagonal integral,
not an arbitrary diagonal representative of an a.e. kernel. No assertion
that the original b_iso equals E_nu chi is made. Indeed the unpaired
section test 1 in (5) changes as the section changes. For a given physical
source, its section coordinates must change with it.

## 5. A genuine gauge-invariant cycle variable

Change the section to r'(y)=C_{k(y)}r(y), and let
tau(y)=chi(k(y)). The even Q and pi_bar are unchanged, while

\[
 S'_{\chi,N}=M_\tau S_{\chi,N}M_\tau.                        \tag{10}
\]

The same identity holds for every operator power. Therefore absolute row
masses, signed spectral norms, and products of signs around any closed
cycle are unchanged: the factors tau appear twice at every vertex.
Independent ordinary gauge changes of either endpoint leave the kernel
itself unchanged before this section switching. This is a direct response
to ETD27's raw-gauge-lock failure. It does not assert that arbitrary raw
replica-exchange graphs have this property.

The ASR20/APO20 cycle measures and the current CP1 power-before-modulus
construction may now be applied to S_chi with **this** Q and pi_bar. They
then concern the real physical electric block. Their estimates still
require the actual integrated kernel, its actual row/source law, and a
uniform quantitative loss. A result in CP4's frozen sparse corridor is
not transferred by analogy. This is the exact admission boundary.

Sources:
[de Forcrand--von Smekal](https://arxiv.org/pdf/hep-lat/0107018),
[Lange et al.](https://arxiv.org/pdf/1502.06299).

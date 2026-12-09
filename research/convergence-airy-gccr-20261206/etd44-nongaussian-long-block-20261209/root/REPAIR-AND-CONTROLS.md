# Positive quartic repair and infrared controls

Status: PROVED-DRAFT corollaries and explicit controls; **zero additional ETD credit**.
The original configuration-space A representation and the exact global Haar unitary
of CG1 are used throughout. No unproved transfer of coordinate moments to G occurs.

## 1. A concrete non-Gaussian repair on the actual connected control

The growing-cold proof gives the normalized actual cell vacuum in weighted L2:

\[
\Psi_\beta=g_0(1+h/\beta)+O(\beta^{-2}),
\qquad E_{g_0^2}h=0,
\]

where, with r the global radial coordinate,

\[
h(r)=\frac{23\sqrt2}{1536}r^4+
\left(\frac{\sqrt2}{32}-\frac5{768}\right)r^2
-\frac3{32}-\frac{105\sqrt2}{1024}.
\]

Both nonconstant coefficients are positive and h(0)>-1/4. Thus

\[
g_{1,\beta}=\frac{(1+h/\beta)g_0}
{\sqrt{1+\beta^{-2}\|hg_0\|_2^2}}
\]

is positive for beta>=1 and exactly normalized. The global Haar completion changes
the local weighted expansion only by an exponentially small term, already paid
by GC1 (2.3). The vector error is O(beta^-2), hence its cell infidelity is
O(beta^-4). This last improvement uses normalization: for unit vectors with
positive overlap, 1-|<u,v>|^2 <= ||u-v||^2.

The actual cactus vacuum factorization gives, with constants independent of M,

\[
F_{1,\beta,M}=|\langle\Omega_{\beta,M},g_{1,\beta}^{\otimes M}\rangle|^2
\ge 1-CM/\beta^4.
\tag{1}
\]

The product is a legitimate complete physical state on this special connected
graph: each factor is a class function and the original bridge/Gauss channel fixes
the product. It is not an approximation to a filled three-dimensional box.

For an actual positive contraction with vacuum Omega and nonvacuum norm <=q,
let a unit trial v have F=|<Omega,v>|^2>=1-epsilon. Then

\[
\langle v,T^Nv\rangle\ge F,
\quad
\|P_{v^\perp}T^NP_{v^\perp}\|
\le q^N+(1-q^N)(1-F).
\]

Consequently

\[
q_{\rm def}(v,N)\le
\frac{q^N+(1-q^N)\epsilon}{1-\epsilon}.
\tag{2}
\]

On M=floor(beta^3), CG1 makes the overlap of **every** centered globally correlated
Gaussian tend to zero, while (1) makes this positive quartic trial's overlap tend
to one. Formula (2) restores its actual vacuum-deflation certificate at every
fixed N. This is a simultaneous coupling/volume result, not a limit interchange.

The logarithmic path beta~log M is not paid by (1). No claim is made that all
finite-order non-Gaussian constructions must fail on that path; the displayed
bound simply does not establish success there. An A-to-G trial can be transported
by the actual polar map, but evaluating that map or its spatially local
approximation is a further cost.

## 2. Actual compact U(1) control

The growing-cold stream derives and computes the original four-link U(1) Wilson
cell, with kinetic Fourier multiplier I_n(beta)/I_0(beta), not a finite subgroup.
Its actual vacuum also has the positive leading coordinate fourth cumulant
23 sqrt(2)/(128 beta), and its optimized Gaussian infidelity coefficient is
529/196608 at order beta^-2. These facts are documented in its REPORT and exact
checks. They show that the present local non-Gaussian correction is not by itself
a non-Abelian confinement mechanism. This finite compact U(1) cell is not a
calculation of the infinite-volume Coulomb phase.

## 3. Massive Gaussian and transverse massless controls

Define independent normal-mode Hamiltonians on a finite set of modes by

\[
H=\frac12\sum_k(p_k^2+\omega_k^2q_k^2)-E_0.
\]

The normalized vacuum is exactly Gaussian; all centered fourth cumulants vanish.
If every omega_k>=m>0, the exact nonvacuum contraction at time t is at most
exp(-tm), for any number of modes. The actual full covariance gives fidelity one.
CG1's essential positive-cumulant hypothesis fails, as it should.

For the free transverse field control, use two polarizations for each nonzero
periodic momentum k, with omega_k=|k|. Fix the zero-mode/flux sector separately.
Then the smallest nonzero frequency is 2 pi/L. At fixed t>0 the nonvacuum norm
is exp(-2 pi t/L), which tends to one as the physical spatial period L grows.
Its vacuum is still exactly Gaussian and all fourth cumulants vanish. Thus neither
an accurate Gaussian vacuum nor a short-return compression of a positive transfer
can create an infrared contraction absent from the actual frequencies.

These controls are direct algebraic consequences of the displayed oscillator
Hamiltonians. No Gibbs sampling of Maxwell, no numerical continuum extrapolation,
and no new ETD event is asserted. The LC1 theorem is group blind; the incoming
ETD43 conditional Lie-bracket response has a specifically non-Abelian component,
but its coupling to every physical collective slow mode is still unpaid.

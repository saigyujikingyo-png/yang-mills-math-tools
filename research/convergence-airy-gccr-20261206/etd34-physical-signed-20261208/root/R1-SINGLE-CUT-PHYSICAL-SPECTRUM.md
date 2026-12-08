# R1 — one interior cut, the exact physical spectrum, and its full tail

Status: **PROVED-DRAFT**. Finite periodic pure SU(2) Wilson, fixed static
magnetic twist, arbitrary beta > 0 and finite spatial graph. Probability
Haar throughout. No physical gap estimate is assumed or concluded.

## 1. What is inherited, and the new obstacle

ETD12 SW3 already proves a positive Taylor envelope, character positivity
of its ordinary untwisted factor, and a Perron-relative norm comparison.
ETD33-SOURCE HM4 already integrates both sides of a general separator into
finite messages. These results are reused, not counted again.

The remaining obstruction is physical admission: a generic signed message
operator is not the physical self-adjoint transfer. Truncating every time
step would also pay its error N times. We instead put a finite kinetic
factor at just **one reflection-centered crossing** of an odd physical
time block. Exact Gauss projection, the full spatial magnetic exponential,
all electric sectors, and both half-block integrals stay inside the
operator. Positive character remainders give an additional form order,
which must not be inferred from pointwise order alone.

Source mechanism: Luescher's original transfer proof, Proposition 1 and
eqs. (17), (20)--(23), including the tensor-product character argument;
Helffer's compact positive-kernel Perron proof, section 7.1.3. Both were
read in the primary texts. The adaptation below is proved directly.

## 2. Exact physical transfer and finite kinetic replacement

Let X=SU(2)^E be the spatial link space, G the product of vertex gauge
groups, P_G its Haar projection, and C_h the commuting global electric
center transformations, h in H <= (Z2)^3. Write

\[
 M(U)=\exp\{\tfrac\beta2\sum_{p\ {m spatial}}\eta_p\,
                  \operatorname{Re}U_p\},\qquad
 K(U,V)=\prod_{e=1}^E e^{\beta\operatorname{Re}(U_eV_e^{-1})},
 \qquad A=P_GMKM P_G .                                      \tag{1}
\]

M is bounded, strictly positive and gauge/center invariant at every fixed
lattice. K is positive definite, commutes with G and H, and has strictly
positive Peter--Weyl eigenvalues. Thus A is compact, positive definite and
injective on the physical space H_phys=P_G L2(X). Its raw-space kernel is
strictly positive. Its simple Perron eigenfunction Omega is gauge and
center invariant. Let lambda_0 be its Perron eigenvalue. A vanishes on the
non-Gauss complement; that complement is not a physical excitation.

Use the inherited polynomial

\[
 p_{\beta,J}(t)=e^{-\beta}\sum_{l=0}^J
                  \frac{\beta^l(1+t)^l}{l!},\quad
 r=\Pr\{\operatorname{Pois}(2\beta)>J\},\quad
 \kappa=(1-r)^E,\quad\epsilon=1-\kappa .                    \tag{2}
\]

Replace only the E temporal factors at one crossing by p, giving K_J and
A_J=P_G M K_J M P_G. With Re U=(1/2)Tr_fund U, one has
1+Re U=chi_0+(1/2)chi_1/2 for ordinary characters. Since SU(2) tensor
multiplicities are nonnegative, each Taylor summand is a positive-definite
central function. The *omitted* sum is positive definite as well. Hence
each one-link convolution satisfies 0 <= K_{J,e} <= K_e in quadratic-form
order. Tensoring positive operators, or telescoping their tensor products,
gives the same order for K_J and K. Congruence and the commuting physical
projection therefore give

\[
 0\preceq A_J\preceq A,
 \qquad \kappa A(U,V)\le A_J(U,V)\le A(U,V).                \tag{3}
\]

The second assertion is a separate pointwise inequality, preserved by
positive Haar integration. Central twists are in M. The kinetic factors
being expanded in (2) are the ordinary positive crossing factors; a
twisted trace is implemented later by C_h, not by asserting positivity of
the Fourier coefficients of a negative-twist factor.

## 3. One-cut block and a time-independent error

For an odd integer N=2q+1 define

\[
 F_{N,J}=A^q A_J A^q.                                      \tag{4}
\]

This is a positive finite-rank operator, with strictly positive continuous
kernel, commuting with H. It is an exact original Wilson block with only
the one crossing replaced. Positivity of the two ordinary path integrals
and (3) show

\[
 \kappa A^N(U,V)\le F_{N,J}(U,V)\le A^N(U,V),\qquad
 0\preceq F_{N,J}\preceq A^N.                              \tag{5}
\]

In particular, for every L2 function f,
|(A^N-F)f| <= epsilon A^N|f|. Therefore

\[
 \boxed{\|A^N-F_{N,J}\|\le\epsilon\lambda_0^N.}            \tag{6}
\]

There is no factor N in (6), no supremum of the magnetic multiplier in the
relative error, and no assertion of a small full-law total variation
distance after replacing independently sampled links. The exact magnetic
and joint half-block dynamics have not been approximated.

## 4. Complete spectrum without matching the two vacua

Let a_0 >= a_1 >= ... >= 0 be the nonzero eigenvalues of F, padded by zeros.
Let lambda_j be the ordered physical eigenvalues of A. Perron order and
min--max give

\[
 \kappa\lambda_0^N\le a_0\le\lambda_0^N,\qquad
 a_j\le\lambda_j^N\le a_j+\epsilon\lambda_0^N .            \tag{7}
\]

Consequently the following two-sided enclosure is valid for every j:

\[
 \boxed{\kappa\frac{a_j}{a_0}\le
       \left(\frac{\lambda_j}{\lambda_0}\right)^N
       \le\min\left(1,\frac{a_j}{a_0}+\epsilon\right).}       \tag{8}
\]

All modes beyond the rank of F have normalized physical N-step eigenvalue
at most epsilon. For j=1 this bounds the *original* centered physical
operator, whose orthogonality is to Omega, not to the Perron vector of F.
No equality of those two vectors is used. The full electric decomposition
may be kept: a_0 is neutral, and a_1 is the maximum of the second neutral
eigenvalue and the largest eigenvalues of all nontrivial electric sectors.
Alternatively order the entire physical spectrum directly.

Thus a certified a_1/a_0 + epsilon < 1 is an actual all-source physical
finite-lattice certificate. Uniformity at N a -> tau > 0, increasing
spatial volume and the continuum field limit remain separate OPEN inputs.
For fixed tau one may choose the nearest odd N; no even-time positivity
claim for a nonsymmetric single-cut product is needed.

## 5. The finite physical matrix contains the real dynamics

Let phi_alpha be a complete orthonormal spin-network basis of the finite
Gauss-invariant kinetic space, including all intertwiners. Its edge labels
are 0 <= n_e=2j_e <= J (highest weights, not representation dimensions),
and let k_alpha>0 be the eigenvalue of K_J. Put

\[
 v_\alpha=\sqrt{k_\alpha}\,A^qM\phi_\alpha,\qquad
 H_{\alpha\gamma}=\langle v_\alpha,v_\gamma\rangle
 =\sqrt{k_\alpha k_\gamma}\,
 \langle M\phi_\alpha,A^{N-1}M\phi_\gamma\rangle.             \tag{9}
\]

Then F=sum_alpha |v_alpha><v_alpha|, and its nonzero spectrum is exactly
the spectrum of the finite positive Gram matrix H. The fields in (9) have
been propagated by the original physical transfer. A bare local source
Gram, an independent rotor matrix, or exp of a compressed magnetic
action does not compute H.

For a fixed assignment n_e, its physical multiplicity is

\[
 \prod_x\dim\operatorname{Inv}
          \left(\bigotimes_{e\ni x}V_{n_e}^{\epsilon(e,x)}\right).
                                                                  \tag{10}
\]

Summing (10) over n_e<=J gives the exact physical rank. Center characters
are the parities of labels crossing each spatial center seam. This
removes gauge-coordinate multiplicities; it does not bound the remaining
physical dynamics. In particular an arbitrarily large finite matrix has
not been evaluated merely by writing (9).

The inherited Poisson certificate allows
J+1 >= [2 beta + log(E/delta)]/log 2, giving epsilon<=delta. On a fixed
physical spatial box with beta=O(log(1/a)), J=O(log(1/a)). This is an
error/cutoff scale, not a tractable matrix-size estimate and not a proof
that the finite matrix contracts uniformly.

## 6. Regression guards and novelty boundary

* Pointwise order alone is not form order. The omitted character sum in
  (3) is the extra proof that permits the one-sided min--max enclosure.
* Replacing A^q by an independently constructed surrogate needs its own
  comparison. The two actual half-blocks in (9) contain all interactions.
* Fixed magnetic sectors retain their common original normalizations.
  Pooling differently Perron-normalized backgrounds is not allowed.
* The construction also works in U(1). It is a faithful certificate
  architecture, not a non-Abelian confinement mechanism.
* SW3's positive polynomial, Perron dominance and old general norm bound
  are explicitly inherited. The counted return is the physical symmetric
  one-cut realization with exact Gauss/electric matrix and its complete
  one-sided spectral enclosure, not a rediscovery of the envelope.

Sources: [Luescher primary PDF](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf),
[Helffer course, section 7.1.3](https://www.imo.universite-paris-saclay.fr/~bernard.helffer/m2bucarest2010.pdf).

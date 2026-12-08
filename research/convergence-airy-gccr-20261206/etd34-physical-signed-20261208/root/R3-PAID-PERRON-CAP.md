# R3 — remove the unknown vacuum by a paid positive cap

Status **PROVED-DRAFT**. Same original finite physical Wilson transfer and
fixed magnetic background as R1/R2. This is a quantitative physical-source
admission theorem, not an estimate of the remaining signed norm.

## 1. Why an arbitrary cap is not the vacuum

R2 is exact but its Doob density contains Omega, which is not explicitly
known. Replacing Omega by 1, or by a numerically plausible state, changes
both marginals and the physical eigenproblem. Normalizing each row without
paying that change can invent a gap. Iterating a trial vector until it
converges at a uniform rate would assume the missing dynamical estimate.

The source return is the positive row-ratio test of Collatz--Wielandt,
read in Li--Li, arXiv:2111.12642v1, eqs. (1.5)--(1.7) and Lemma 2.1,
together with the full variational min--max argument in Helffer section
13.4. Only these elementary mechanisms are used; no convergence rate from
their different operator problem is imported.

## 2. A cap supplied by the finite cut, with no spectral-gap premise

Write L=A^N, Lambda=lambda_0^N. More generally suppose F is a strictly
positive continuous symmetric finite-rank kernel, positive semidefinite,
gauge and center invariant, with the **pointwise** envelope

\[
 0<\kappa L(U,V)\le F(U,V)\le L(U,V).                      \tag{1}
\]

R1 supplies precisely such an F. Let a_0>0 and u>0 be its Perron pair,
Fu=a_0u. Strict positivity and compactness give a continuous strictly
positive u, and symmetry uniqueness makes u gauge and center invariant.
Multiplying (1) by u(V) and integrating proves

\[
 \boxed{a_0\le r(U):=\frac{Lu(U)}{u(U)}\le a_0/\kappa.}      \tag{2}
\]

The scalar a_0 need not be known for the ratio bound r_max/r_min<=1/kappa.
No closeness of u to Omega in any norm has been asserted. The row test
also gives r_min<=Lambda<=r_max: integrate r_min u<=Lu<=r_max u against
the positive original Perron function Omega. This proof avoids a circular
uniform power-iteration assumption.

## 3. The exact original capped pair and its Hilbert space

Define Z_u=<u,Lu> and the actual probability measure

\[
 d\gamma_u(U,V)=Z_u^{-1}u(U)L(U,V)u(V)\,dU\,dV,
 \qquad d\pi_u(U)=Z_u^{-1}u(U)^2 r(U)\,dU.                  \tag{3}
\]

All interior Wilson factors remain original. The same positive endpoint
cap is used on both sides, independent of the electric character. The
conditional operator is

\[
 (P_u f)(U)=\frac1{Lu(U)}\int L(U,V)u(V)f(V)\,dV.           \tag{4}
\]

It is reversible and Markov on L2(pi_u). Multiplication by sqrt(pi_u)
is an exact unitary to the reference Haar L2 space; it transforms (4) into

\[
 \boxed{B_u=M_{r^{-1/2}} L M_{r^{-1/2}}.}                  \tag{5}
\]

The cap u cancels but its *row ratio* does not. Since r is gauge and center
invariant, (5) respects every physical electric sector and vanishes on the
non-Gauss complement. It is positive semidefinite and has Perron eigenvalue
1, with normalized Perron vector proportional to u sqrt(r).

Apply R2's full-center quotient to (3)--(4). This defines actual Q_u and
S_{chi,u} without the original vacuum. They retain the same source,
normalization, and Gauss/center contract. They are not separately
renormalized twisted-sector laws.

## 4. Complete physical spectral comparison by congruence

For any sector, let s_j be the ordered eigenvalues of B_u in that sector,
and l_j those of L. Since 0<r_min<=r<=r_max, the min--max principle gives

\[
 r_{\min}s_j\le l_j\le r_{\max}s_j.                       \tag{6}
\]

A direct proof uses the generalized Rayleigh quotient
<f,Lf>/<f,r f>: multiplication by sqrt(r) is a bounded invertible map of
each sector and preserves subspace dimensions. Comparing its denominator
to r_min||f||^2 and r_max||f||^2 before taking the variational extrema
gives (6). It is not obtained by assuming L commutes with r.

Combining with (2) and the Perron row bounds gives

\[
 \boxed{\kappa s_j\le l_j/\Lambda\le\min(1,\kappa^{-1}s_j).}
                                                               \tag{7}
\]

In particular put

\[
 q_u=\max\left\{\|Q_u-\Pi_1\|,
                    \max_{\chi\ne1}\|S_{\chi,u}\|\right\}.
\]

Then the original centered physical N-step norm obeys

\[
 \boxed{\|(A/\lambda_0)^N|_{\Omega^\perp\cap H_{phys}}\|
                  \le \min(1,q_u/\kappa).}                  \tag{8}
\]

The centered subspaces in (8) and in Q_u are different. Equation (6),
applied to the second neutral eigenvalue, is the reason their eigenvalue
comparison is valid. Simply identifying their constants would be wrong.

## 5. A physical acceptance budget for signed powers

For each nontrivial electric character define, with the actual pi_bar,u,

\[
 h_{\chi,k}(y)=1-\int |S_{\chi,u}^{\,2k}(y,z)|\,
                                      d\bar\pi_u(z).
                                                               \tag{9}
\]

The power is taken **before** the pointwise absolute value, so all
intermediate cancellations remain. Symmetry and Schur's test give, if
h_{chi,k}>=eta_chi almost everywhere,

\[
 \|S_{\chi,u}\|\le(1-\eta_\chi)^{1/(2k)}.                 \tag{10}
\]

Together with a separately paid neutral second-eigenvalue bound q_0,

\[
 q_{phys}\le\kappa^{-1}
       \max\{q_0,\max_{\chi\ne1}(1-\eta_\chi)^{1/(2k)}\}.
                                                               \tag{11}
\]

Thus the explicit electric acceptance budget is eta_chi>1-kappa^(2k),
not merely eta_chi>0. For small epsilon=1-kappa the needed loss is about
2k epsilon. More generally CP1/ASR/APO source-weighted row estimates may
be used if their full-source completion is paid under this actual cap
law; mean loss alone cannot replace the almost-everywhere hypothesis in
(10). The neutral block is not tested by a nontrivial center character.

## 6. What was paid, and what remains

The actual cap exists in the finite matrix range and its normalization
price is explicitly at most kappa^-1. No original vacuum wavefunction or
Perron eigenvalue is required as an extra input to the signed capped law.
The cost of evaluating u and the actual Q_u/S_chi is not claimed small;
R1's matrix contains the full interacting half-block dynamics.

The new actual physical signed norm q_u, its neutral companion, their
uniform refinement estimates, and spatial/continuum matching are OPEN.
The same structural argument holds in Abelian or Gaussian positive
transfer controls, which is why it cannot by itself prove confinement.

Sources: [Li--Li](https://arxiv.org/pdf/2111.12642),
[Helffer, section 13.4](https://www.imo.universite-paris-saclay.fr/~bernard.helffer/m2bucarest2010.pdf).

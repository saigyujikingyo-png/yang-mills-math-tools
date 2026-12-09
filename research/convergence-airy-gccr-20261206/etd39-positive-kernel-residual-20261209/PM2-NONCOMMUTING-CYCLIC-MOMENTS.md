# PM2 — exact noncommuting residual moments from actual cyclic kernels

**PROVED-DRAFT.** This is a deterministic evaluation and error-propagation theorem for PM1/PM3's positive Wilson residual. It is not an assertion that the required continuous many-link integrals have already been computed on a refining four-dimensional torus.

## 1. Operator contract

Let L=A^N be the same original, unpinned, positive Gauss-projected transfer power, with all electric center blocks retained. Let F=VV* be a certified positive finite-rank operator satisfying 0<=F<=L, and put E=L-F. Here V maps an r-dimensional coefficient space to the full physical Hilbert space. A native or ridge construction in PK supplies such an F. The exact powers of E need not commute with either L or F.

For j>=1 define finite matrices

    B_j=V* L^(j-1) V,
    R_0=I_r,
    R_n= -sum_(j=1)^n B_j R_(n-j).                         (PM2.1)

Then, for every integer p>=1,

    Tr E^p = Tr L^p - sum_(j=1)^p j Tr(B_j R_(p-j)).        (PM2.2)

All traces on the right after the first are finite-dimensional. Formula (PM2.2) is noncommutative: the displayed order in (PM2.1) must be retained.

For an unregularized native approximation with columns L(.,x_i), center orbit expansion understood, let G_j=[L^j(x_i,x_k)] and T=G_1 on its exact support. Take V=L_X T^(-1/2). Then

    B_j=T^(-1/2) G_(j+1) T^(-1/2).                        (PM2.3)

For evaluating traces of products, one may instead use D_j=T^(-1)G_(j+1), since the entire family is simultaneously similar to B_j. These D_j need not be Hermitian in the Euclidean coefficient norm. A conditioning bound must use an appropriate similarity or separately certified matrix norms. A ridge replaces the coefficient inverse in the construction; (PM2.1)–(PM2.2) remain valid with its actual V. Exact center decomposition reduces the finite work but never discards the neutral second eigenvalue or a charged block.

Thus the inputs for a p-th moment are one closed time-circle trace Tr A^(pN), and actual endpoint kernels A^(jN), 1<=j<=p+1, at the selected complete configurations and their center transforms. No magnetic factor is removed in making these compositions.

## 2. Proof without commuting the residual

For sufficiently small complex z define

    D(z)=I_r+z V*(I-zL)^(-1)V
        =I_r+sum_(j>=1) z^j B_j.

The finite rank determinant identity gives

    det(I-zE)/det(I-zL)=det D(z).                          (PM2.4)

For completeness, in finite dimension this is obtained by factoring I-zL from I-zL+zVV* and using det(I+XY)=det(I+YX). The latter follows by eliminating either off-diagonal block of the block matrix [[I,X],[-Y,I]]. In the trace-class Hilbert space, first compress L and V to an increasing sequence of finite-dimensional subspaces. The compressions of L converge in trace norm, and those of V converge in Hilbert–Schmidt norm because V has finite rank. Products VV* therefore converge in trace norm as well. Locally uniform continuity of the Fredholm determinant in trace norm, or the absolutely convergent trace-log series at small z, passes the identity to the limit. This is precisely the finite-section mechanism read in Bornemann, Section5, Theorem5.1 and (5.4).

The trace-log expansion, valid here for |z|<1/||L||, gives

    log det(I-zE)-log det(I-zL)
      =sum_(p>=1) z^p [Tr L^p-Tr E^p]/p.                 (PM2.5)

The matrices R_n in (PM2.1) are the coefficients of D(z)^(-1): multiply the two series and compare coefficients. Jacobi differentiation of a finite determinant yields

    (log det D)'=Tr(D' D^(-1)).

Taking its coefficient of z^(p-1) proves (PM2.2). The formula involves only formal coefficients up to p, so no truncation of an infinite z-series is being made in the implementation. The analytic argument justifies the exact algebra on the infinite physical Hilbert space.

For example,

    Tr E^2=Tr L^2-2 Tr B_2+Tr B_1^2,
    Tr E^3=Tr L^3-3 Tr B_3+3 Tr(B_1 B_2)-Tr B_1^3,
    Tr E^4=Tr L^4-4 Tr B_4+4 Tr(B_1 B_3)+2 Tr B_2^2
           -4 Tr(B_1^2 B_2)+Tr B_1^4.

Only cyclic invariance of trace is used in these simplifications. An ordinary binomial expansion is not valid.

## 3. Explicit finite arithmetic and precision prices

Using dense matrix multiplication, the recursion for one requested order p uses O(p^2 r^3) arithmetic operations and O(p r^2) storage. This counts *finite matrix arithmetic once the actual integral inputs are supplied*. It does not count the cost of obtaining the endpoint kernels, closed traces, or exact Gram support. Direct enumeration of 2^p noncommuting words is unnecessary.

Here is a completely deterministic error budget. Suppose exact rational matrices tilde B_j approximate B_j, with certified

    ||B_j||<=b_j,        ||tilde B_j-B_j||<=eps_j,
    |tilde t_p-Tr L^p|<=eps_t.

Use exact rational arithmetic to form tilde R_n by (PM2.1). Define scalar majorants

    u_0=tilde u_0=1,   d_0=0,
    u_n=sum_(j=1)^n b_j u_(n-j),
    tilde u_n=sum_(j=1)^n (b_j+eps_j) tilde u_(n-j),
    d_n=sum_(j=1)^n [b_j d_(n-j)+eps_j tilde u_(n-j)].    (PM2.6)

Induction in the recursion proves ||R_n||<=u_n, ||tilde R_n||<=tilde u_n and ||tilde R_n-R_n||<=d_n. Therefore, if tilde m_p is (PM2.2) evaluated on the tilde inputs,

    |tilde m_p-Tr E^p|
      <= eps_t+r sum_(j=1)^p j[eps_j tilde u_(p-j)
                                      +b_j d_(p-j)]
      =: Delta_p.                                        (PM2.7)

This follows from |Tr H|<=r||H|| and a two-term product perturbation. Exact interval matrix arithmetic with outward rounding is another valid implementation; its arithmetic errors must be included. The input bounds already include any inverse, ridge, Haar quadrature and representation-tail errors. Parallel PK supplies ways to avoid an unstable inverse; this card does not assume conditioning for free.

A valid moment enclosure is [tilde m_p-Delta_p,tilde m_p+Delta_p] intersected with [0,infinity), *provided its upper endpoint is nonnegative*. A negative upper endpoint contradicts E>=0 and is an error, not a passing certificate. When accepting with a threshold tau, require tilde m_p+Delta_p<=tau^p.

Rescaling L and F by a known positive scalar alpha rescales the moment by alpha^p and leaves the final spectral ratio unchanged. A certified finite Rayleigh lower bound is often a useful scale; it removes the needless tiny magnitude from the unknown raw Perron factor. It does not remove cancellation in Tr E^p or the required absolute input accuracy. In particular, logarithmic moment depth does not mean machine precision will always suffice.

## 4. Read source and correction guard

The PM2 trigger predates the lookup. Read F. Bornemann, *On the Numerical Evaluation of Fredholm Determinants*, arXiv:0804.2543v2, Sections2–3 (trace ideals and formulas3.1–3.5), Section4's perturbation argument, and Section5's complete finite-section proof through (5.4), PDF pages6–15. Downloaded PDF SHA256: `0652a97dcc57ec8727dbef4f60d14cb22c7b428b8551e3ecf67464803bde798a`; source https://arxiv.org/pdf/0804.2543 . The displayed PDF metadata contains a later manuscript date; the hash fixes the exact bytes read.

Also actually read the author's complete one-page correction, dated8 February2010: https://www-m3.ma.tum.de/bornemann/errata/FredDetErratum.pdf . Lemma4.1's printed finite perturbation bound omits a quadratic remainder. **That incorrect finite bound is not used here.** Equations(PM2.6)–(PM2.7) give explicit nonasymptotic errors proved directly above. The original finite-section proof and determinant identities, together with the correction, supply the relevant mechanism; no author's general quadrature convergence rate is imported to a high-dimensional Wilson integral.

The finite matrix identity in isolation is not counted as a breakthrough. This single ETD return is the complete noncommuting actual-kernel moment interface, including infinite physical tails, finite arithmetic cost and an explicit certification error ledger, for PM1/PM3's new physical normalization target.

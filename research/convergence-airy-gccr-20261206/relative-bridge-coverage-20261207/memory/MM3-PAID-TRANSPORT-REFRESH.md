# MM3 — positive transporter refresh, exact memory price and all-spin mixing

Gate: P1-PHYSICAL-HANDLE-CHANNEL, subordinate to P1-HEAT-COLLISION-RELATIVE.
Status: PROVED-DRAFT for the specified positive auxiliary process; physical Wilson realization CONDITIONAL / OPEN.

## Trigger, primary reading, returned operation

MM3-TRIGGER.md records the failure of replacing MM2's static relative frame by independent redraws. A naive visible fundamental rate3 coexists with the true rate0. After this trigger, the primary text read was Dusson–Sigal–Stamm, *The Feshbach–Schur map and perturbation theory*, arXiv:2105.02058, Theorem1.2 and Eq.(1.10), with its complement-invertibility hypothesis. The extracted operation is exact spectral-parameter-dependent elimination, retaining the negative Schur term. It is combined below with the previously read exact projection memory identity, not with an unproved small-memory approximation.

## 1. A positive joint process that keeps and refreshes the frame

On SU(2)^3 with coordinates (R,Y1,Y2) and product Haar measure, use two independent Brownian drivers:

* shared visible noise: (Y1,Y2) -> (h Y1,R h R^-1 Y2), holding R fixed;
* transporter noise: R -> R k^-1, holding Y1,Y2 fixed, at relative heat rate gamma>0.

Both are Haar-preserving group flows. Their sum-of-squares generator is a genuine positive, reversible diffusion on the full retained variables. No frame is conditionally redrawn. The rate gamma is part of the specified auxiliary model, not a measured or proved Wilson rate.

There is an exact Haar-preserving coordinate change

    a=Y1,  b=R^-1,  c=R^-1 Y2.

The shared noise becomes (a,c)->(h a,h c), and the transporter noise becomes (b,c)->(k b,k c). Thus the positive operator -L is exactly

    G_gamma = (C_ac + gamma C_bc)/2,

the paid same-left overlap operator. This equality explains where the missing noncommuting direction comes from: actual evolution of the shared relative frame. MM1's obstruction is respected; these coupled operations are not a coordinate change of two independent physical single-link heat kernels.

## 2. Exact gap over every representation

For gamma=1, couple spins j_a,j_b first, then j_c. The smallest Casimir value in a Peter–Weyl block is

    4[(j_a-j_c)^2+(j_b-j_c)^2+j_a+j_b
      +2 max(j_c-j_a-j_b,0)].

One obtains it by taking the maximal allowed intermediate spin j_a+j_b and the smallest resulting total spin. To check the minimum without a cutoff put a=2j_a,b=2j_b,c=2j_c, nonnegative integers. The expression becomes

    (a-c)^2+(b-c)^2+2(a+b)+4 max(c-a-b,0).

It vanishes only when a=b=c=0. If a+b>=2 it is >=4; if a+b=1 the squared terms contribute at least1, giving >=3; if a+b=0,c>=1 it is >=6. Hence G_1 has gap3/2, attained by a fundamental function of a alone. This agrees with ETD18 R4 but the new result here is its precise retained-transporter realization and memory calculation.

Since G_gamma >= min(1,gamma)G_1 as quadratic forms, and functions of a alone and b alone have respective eigenvalues3/2 and3gamma/2, the exact full auxiliary L2 gap is

    gap(G_gamma) = (3/2) min(1,gamma).

This includes all representation tails. It is an auxiliary group diffusion gap, not a Euclidean transfer-matrix gap or a Wilson RG theorem.

For U(1), conjugation of shared noise does nothing: Y1/Y2 is conserved despite arbitrarily fast R diffusion. In (a,b,c) coordinates the character with charges(1,1,-1) is invariant under both drivers. Thus the corresponding full auxiliary gap is zero. The positive construction has a precise Abelian failure point.

## 3. Exact two-dimensional memory block

In the visible fundamental tensor, let P_R be the rotated singlet projector and let v be a constant unit vector. Haar averaging gives E P_R=I/4. Set

    e1(R)=v,
    e2(R)=(4/sqrt(3))(P_R-I/4)v.

These are orthonormal in L2(dR;C^4). P_R-I/4 consists of spin1 matrix coefficients in R, so the transporter heat generator has rate4gamma there. Direct application of the visible and transporter generators gives the INVARIANT block

    G = [[3,-sqrt(3)],[-sqrt(3),1+4gamma]].

No higher representation is discarded in this calculation: this two-dimensional subspace is exactly invariant. Its eigenvalues are

    lambda_±=2(1+gamma) ± 2 sqrt(1-gamma+gamma^2).

At gamma=0, they are0 and4 and the visible coefficient is1/4+(3/4)exp(-4t), recovering MM2. At gamma=1, the visible coefficient is

    (3/4)exp(-2t)+(1/4)exp(-6t).

It is not exp(-3t), despite the diagonal visible generator entry3.

For initial visible data, exact elimination of the hidden coordinate yields

    a'(t)=-3a(t)+3 integral_0^t exp[-(1+4gamma)(t-s)]a(s) ds.

The reinjection is positive. A complement decay rate1 at gamma=0 does not make its integrated weight small: it exactly cancels the apparent visible rate. Equivalently the visible resolvent is

    [(z+G)^-1]11 = 1/[z+3-3/(z+1+4gamma)].

For a desired rate 0<kappa<3, the exact block criterion is

    gamma >= kappa(4-kappa)/[4(3-kappa)].

This follows by imposing G-kappa I>=0, not by replacing the resolvent denominator with its value at zero. For example gamma=1 is exactly sufficient for block rate2. At small gamma the slow block rate is3gamma+O(gamma^2).

## 4. Actual-law interface and what is still unpaid

The same Schur accounting applies to a positive selfadjoint operator on a specified actual common law, with P the conditional expectation onto retained observables and Q=I-P. In a center-odd invariant sector, if the domain/form hypotheses hold and

    PGP >= aP, QGQ >= dQ, ||PGQ|| <= c,

then for kappa<d the sufficient condition is

    a-kappa >= c^2/(d-kappa).

Our block has a=3,d=1+4gamma,c^2=3. A claim about d alone omits the reinjection price. This is a concrete memory interpretation of the repository's existing Schur interface, not a new independent physical criterion.

Applying the positive reference process to the Wilson network requires deriving: the actual jointly conditioned transporter law; a valid source- and global-mark-preserving refresh operation; its rate and full heat-time/covariance budget; all side potentials or their paid positive activation representation; and the unnormalized class scalar. An arbitrary positive Wilson/source tilt need not preserve Haar reversibility or the displayed invariant block. No such replacement is made here. The actual reference-to-Wilson transfer remains OPEN.

`check_mm3.py` verifies the exact block characteristic polynomial, memory resolvent and rate threshold symbolically, plus729 finite spin-normalization checks. The infinite-spin gap follows from the displayed integer inequality, not from those729 checks. One initial checker failure was only SymPy's structural equality on factored polynomials; the checker now compares the simplified difference with zero.

## Return

A precise constructive option is now available: obtain genuine, source-compatible evolution of the *relative* transporter and pay its memory Schur term. Static isotropy and normalized one-step mixing are insufficient. The new physical input is a retained-transporter rate with side/source control at fixed physical scale, not another unweighted Haar collision norm.

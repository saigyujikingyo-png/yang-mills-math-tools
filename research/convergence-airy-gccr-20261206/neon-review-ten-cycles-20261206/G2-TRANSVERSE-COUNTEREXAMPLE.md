# G2: full transverse couplings reverse the isolated-cycle occupation conclusion

Status PROVED-DRAFT. This is a deterministic frozen-boundary original-SF1
slab counterexample, not an ensemble typicality or mass-gap claim.
Fresh source: Kenyon, arXiv:1001.4028v3, §§3.2–3.3 (pp. 5–6),
connection differential and the unitary adjoint/positive Laplacian.
The example and concentration proof below are our direct derivations.

## G2.1 Actual isotropic 2 x 2 x 2 conditional slab
Use coordinates (x0,x1,x3) in {0,1}^3 and retain every positive direction
edge, including distinct parallel edges at period two. There are n=8
vertices and 3n=24 edges. Spins u_x lie on S3. Every bond has coefficient
beta. Split R4=E direct sum F with E=span(1,i), F=span(j,k).

All nonwrap transports are identity. Wrap transports are

  W0=W1=diag(I2,-I2),
  W3=diag(J,I2),   J=[[0,-1],[1,0]].

In center sector s=1 multiply only direction-3 wrap transports by -1.
These are genuine frozen SF1 Wilson data R(v)=B v A^{-1}:
- W0,W1: B=A=i, hence quaternion conjugation by i.
- W3: B=(1+i)/sqrt(2), A=(1-i)/sqrt(2).
- Other links: A=B=1.

The two retained boundary slices can be assigned independently (N2>=2).
All frozen boundary quaternions lie in the same complex subgroup, and
each boundary connection may be chosen flat. No anisotropic bond
coefficient or external one-spin field was added.

The constant rank-two matrix X=diag(1,-1,0,0) commutes with W0,W1
and anticommutes with W3. It is an exact signed parallel matrix field.
The full ordinary direction-3 holonomy has trace 2, so there is no
full-rank one-cycle exchange.

## G2.2 Exact full-graph spectral ordering
Let L_s be the connection Laplacian defined by

  <u,L_s u> = sum_(e=xy) ||u_x - tau_s(e) R_e u_y||^2.

The physical deficit is
  3n - sum_e tau_s(e) u_x.R_e u_y = <u,L_s u>/2.

All transports preserve E and F. The coordinate summands commute.
For a period-two one-dimensional cycle:
- holonomy I: eigenvalues 0 and 4 on each real component;
- holonomy -I: Laplacian exactly 2 I;
- holonomy ±J: (L-2I)^2=2I, with bottom 2-sqrt(2).

Consequently, in BOTH sectors the E bottom is

  lambda_E=2-sqrt(2).

The F bottoms are

  lambda_F,0=4,        lambda_F,1=6.

The E bottom is attained by a unit-length helix constant in x0,x1:
angle 0 at x3=0 and +pi/4 (sector 0), or -pi/4 (sector 1),
at x3=1. Thus the constrained unit-spin ground deficit is exactly
n lambda_E/2 in both sectors. For every spin configuration,

  deficit_s - min deficit_s
    >= (lambda_F,s-lambda_E)/2 * sum_x ||P_F u_x||^2.

In particular the coefficient is at least 3/2 in both sectors.
The actual complete transverse graph therefore energetically SUPPRESSES
the complement, rather than forcing occupation into it.

## G2.3 Finite-temperature consequence, with an explicit elementary price
Let A_delta={sum_x ||P_F u_x||^2 >= delta n}. For beta>=1 take
the product of geodesic caps of radius beta^-1 around a ground helix.
Each S3 cap has normalized Haar mass at least
  (8/(3*pi^3)) beta^-3.
This follows from sin t >= 2t/pi for 0<=t<=1 and
mu(cap r)=(2/pi) integral_0^r sin^2 t dt.

Moving every spin by distance at most beta^-1 changes the 3n bond
deficit by at most 6n/beta. Therefore

  mu_(beta,s)(A_delta)
  <= exp(6n) (3*pi^3/8)^n beta^(3n)
        exp[-beta*(lambda_F,s-lambda_E)*delta*n/2].

It follows rigorously that the mean complement occupation tends to zero
at fixed geometry and this fixed frozen boundary, in both sectors.

This REFUTES the extension of Neon's isolated-cycle condensation claim
to every isotropic full SF1 slab. It does not refute the correctly
scoped isolated-cycle statement, or show these backgrounds have
refinement-uniform common/thermal probability.

Crucially, rho_F^2 -> 0 does NOT imply beta*rho_F,x*rho_F,y -> 0.
Gaussian-scale fluctuations can leave an O(1) exchange cost. No vanishing
PF1 cost, small layer entropy or physical gap is concluded here. The
condition to attack is the actual weighted complement moment/entropy,
not an unconditional rank-only no-go.

## G2.4 What survives from the report
The microscopic absolute global-frame obstruction already proved in
ETD08 remains intact; this example does not evade its typical-law claim.
The single-cycle equatorial criterion from G1 remains useful locally,
but must be combined with all transverse energies and actual skeleton
weights. The next possible input is a correct weighted quotient
estimate under that same law, not separate signs of pieces of curvature.

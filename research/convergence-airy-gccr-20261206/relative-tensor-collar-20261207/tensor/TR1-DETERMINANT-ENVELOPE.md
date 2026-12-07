# TR1 — minimum-energy plus determinant envelope for the actual SO(3) tensor integral

Status: PROVED-DRAFT; exact finite-dimensional theorem, actual physical tensor distribution OPEN. Base cd345b45. Probability Haar throughout. No source or endpoint is removed.

## Trigger and source operation

The inherited absolute `G_beta-1` bound charges the full stiff common tensor, while the signed-triplet Lipschitz bound charges `beta sum |delta s|`. Neither distinguishes a common classical minimum from a fluctuation determinant. The attempted local Gaussian estimate fails without a bound on the spherical chart edge and at degenerate minima.

Actually read Kent–Ganeiber–Mardia, arXiv:1310.8110v1, §§2–3, equations (2.4),(3.1)–(3.6), and §5.3 equations (5.1)–(5.2). Its angular-central-Gaussian envelope supplies a determinant integral valid for every concentration and degeneracy. The lower estimate and following relative application are derived here. The paper's empirical efficiency remarks are not used as a theorem. Kume–Wood 2005 was located only as metadata/abstract; newer Power 2608.20475 and Wu–Zhang–Zhang 2609.07121 were discovered but full-text retrieval failed, so no statement from them is imported.

## Exact statement

For an actual retained tensor M in the ETD16 ROT-FISHER reduction, let lambda_0<=lambda_1<=lambda_2<=lambda_3 be the eigenvalues of its real quaternion quadratic form: `<Ad_q,M>=q^T K(M)q`. K is traceless. Define

`alpha_i=beta(lambda_i-lambda_0)`, `i=1,2,3`, and `D=product_i(1+alpha_i)`.

Then for every real M and beta>=0,

`G_beta(M)=exp(-beta lambda_0) Psi(alpha)`,

`(4/(3 pi e)) D^(-1/2) <= Psi(alpha) <= (4/e) D^(-1/2)`.

These estimates permit any number of zero gaps. For two tensors M_0,M_1 put

`F_det(M)=-beta lambda_0(M)-(1/2)sum_i log(1+alpha_i(M))`.

The exact relative scalar satisfies

`|log(G_beta(M_1)/G_beta(M_0))-[F_det(M_1)-F_det(M_0)]| <= log(3 pi)`.

This removes a spurious O(beta ||M||) comparison cost when the classical minimum and relative gap shape match; it does not assert the two classical minimum energies are close.

## Proof of the upper bound

For x>=0, `exp(-x)(1+x)^2<=4/e`, since the maximum is at x=1. For `A=diag(0,alpha_1,alpha_2,alpha_3)`, integrate

`exp(-q^T A q) <= (4/e)[q^T(I+A)q]^(-2)`.

The angular Gaussian identity in dimension four is

`E_(S3)[q^T Omega q]^(-2)=det(Omega)^(-1/2)`

for positive definite Omega. It follows directly by integrating `exp(-x^T Omega x)` first radially and then by a Cartesian linear change. Taking Omega=I+A proves the upper bound.

## Proof of the lower bound

Use the two hemispheres about the zero-gap axis. If x in R^3, |x|<1, the total probability-Haar chart density is `pi^(-2)(1-|x|^2)^(-1/2) dx`. Therefore

`Psi>=pi^(-2) integral_(|x|<1) exp[-sum_i(1+alpha_i)x_i^2] dx`.

Let Z have density `pi^(-3/2)exp(-|z|^2)` and set `Y_i=Z_i/sqrt(1+alpha_i)`. Since |Y|<=|Z| pointwise,

`Psi >= pi^(-1/2) D^(-1/2) P(|Z|<1)`.

On the unit ball the Gaussian density is at least `pi^(-3/2)e^(-1)`, hence `P(|Z|<1)>=4/(3 e sqrt(pi))`. This proves the lower bound. It is a deliberately simple, rigorous constant. Dividing the two endpoint envelopes gives log(3pi).

## Admissible Wilson-tensor realization and nontrivial common-energy example

For any diagonal `M=diag(m_1,m_2,m_3)` with |m_i|<=1, choose three exact conditional quaternion terms `B_i=i_i`, `C_i=sqrt(1-m_i^2)+m_i i_i`. Their energy is

`sum_i Re(g^-1 B_i g C_i)=-<Ad_g,M>`.

These are allowed conditional slab data: take three transverse edges with `v_x=v_y=1`, `B_e=i_e`, and `A_e=C_e^-1`. Then the inherited `C_e=v_y A_e^-1 v_x^-1` is exactly the chosen unit quaternion. The common section-root variable is `g`; no independent-Haar replacement of these fixed edge data is made. Other transverse edges, if present, can have scalar `B_e`, hence zero tensor contribution. This establishes admissibility of the fixed tensor values in the Wilson reduction, not their typicality, an outer probability estimate, or identification of the two examples with global magnetic twist sectors.

Take `M_0=diag(-1,-1/2,0)` and `M_1=diag(-1,-1,1/2)`. Both have lambda_min=-3/2, but their gap triples are `(1,2,3)` and `(1,1,4)`. The old signed-triplet/nuclear bound is O(beta); the new formula pays only the log determinant ratio plus the fixed log(3pi) envelope. A refined certificate below will remove most of the latter cost.

## Exact scope and next trigger

Rotation left/right orbit directions cost exactly zero already at the Haar integral; the new expression compares spectral normal data after that quotient. The gap triples retain determinant-sign information through K(M), and are not the unsigned singular values of M. General sources depending on the common orientation replace Haar and require their actual transformed weight; a fixed endpoint does not supply a free common rotation. All outer reference class scalars remain unchanged.

The constant log(3pi) is too large for near-equality of two class scalars. This is the next obstruction: obtain a finite-error, gap-sensitive refinement without assuming away eigenvalue collisions. TR2 attacks that point.

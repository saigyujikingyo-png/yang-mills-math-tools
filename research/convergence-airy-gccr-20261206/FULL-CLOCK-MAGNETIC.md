# Concentrated attack 2026-12-06: full J4 clock and first magnetic reduction

Research proof draft. No independent Fable/Gemini review or Lean check of the new proof yet. No 4D mass gap. Fixed parent 4b24ff1b1b0a60cd77f7351bb813c4e09370d898. Fable J4 source at 48393aafdebbae4129d10977f346071c5cd41b6d, AUDIT-COL87-98.md §3.5.

## E3. Full-interval J4 theorem (no magnetic term)

Let X,Y be unit quaternions with joint law proportional to exp(beta X·Y) against two Haar laws, beta>0. S=X+Y, Z_t=tS+sqrt(t)G with independent standard R^4 Gaussian. C=Cov(S|Z_t). For every 0<t<=beta,
  t E tr(C^2) < E tr C.
Equivalently, with mu(t)=E|E[X|Z_t]|^2 and k=E X·Y, t mu'(t)+mu(t)<(1+k)/2 (Gaussian innovation identity). This closes the mathematical one-link input of Fable J4; its independent-link Wilson-circle product reduction then gives t G(t)<=1 for the indicated holonomy source and lags. Not the source-uniform statement for interacting Wilson.

Proof:
1. Use b=beta-t>=0 and s=|z|^2. Let f_b(s)=E_0 exp(b|S|^2/2+sqrt(s) S_1), E_0 independent Haar. Rotational symmetry makes this entire in s; compact support |S|<=2 gives |f_b(s)|<=exp(2b+2sqrt(|s|)). At b=0, by [DLMF 10.21.15](https://dlmf.nist.gov/10.21.E15),
   f_0(s)=[2 I_1(sqrt(s))/sqrt(s)]^2=prod_j(1+s/j_(1,j)^2)^2.
The unnormalized posterior is this tilted Haar pair; factors independent of s are immaterial.

2. Radial heat equation partial_b f_b=L f_b, L=2s D_s^2+4D_s. For a polynomial P_b=exp(bL)P_0 with simple strictly negative zeros -y_i, initial coefficients positive, the root ODE is
   y_i'=4+4 y_i sum_(j!=i) 1/(y_i-y_j).
Before the first collision or boundary crossing, write q_i=sum_(j!=i)1/(y_i-y_j). Then
   d/db log prod_(i<j)|y_i-y_j|=sum_i q_i y_i'=4 sum_i y_i q_i^2>=0.
All roots stay bounded on finite b intervals by the fixed leading coefficient and bounded polynomial coefficients; positive coefficients and positive constant prevent a zero at 0. Hence no first collision or crossing. Initial multiple roots follow by perturbing them to distinct negative roots and using continuity in coefficients (constant remains positive).

3. Partial products P_0^(n) of f_0 have nonnegative coefficients increasing to those of f_0. L sends nonnegative coefficients to nonnegative coefficients and lowers degree by one. Thus exp(bL)P_0^(n) converge locally uniformly to f_b: coefficientwise monotone convergence and absolute domination on any |s|<=R by f_b(R), since the Taylor-in-b expansion exp(b|S|^2/2) converges for the bounded signal and differentiation gives L^j f_0(s). Hurwitz excludes zeros off the negative real axis; f_b(0)>0. Hadamard factorization for order <=1/2 gives a genus-zero product f_b(s)=f_b(0)prod_j(1+s/lambda_j), lambda_j>0, sum 1/lambda_j<infinity; the product is nonempty since f_b is nonconstant. All termwise derivatives below converge locally uniformly for s>=0.

4. u(s)=D_s log f_b=sum_j 1/(s+lambda_j). The covariance is Hess_z log f_b(|z|^2). Its radial and tangential eigenvalues are c_parallel=2u+4s u' and c_perp=2u (multiplicity 3). Positive covariance and u'<=0 imply 0<=c_parallel<=c_perp. Write r=|z|, h=tr C=8u+4s u'. The special d=4 identity is
   h=4 sum_j (s+2lambda_j)/(s+lambda_j)^2,
   2h+r h'=16 sum_j lambda_j^2/(s+lambda_j)^3>0.
Prime on h denotes radial r derivative.

5. Actual mark radial density is proportional to r^3 exp(-r^2/(2t)) f_b(r^2). Integrating d/dr[r^2 h exp(-r^2/(2t)) f_b(r^2)] gives
   E h - t E(c_perp h) = t E[(2h+r h')/r^2].
The boundary terms vanish at 0 and infinity: h bounded by 4, smooth radial log partition, Gaussian tail times exp(2r). Terms are integrable at zero since radial density O(r^3). Finally c_perp h - tr C^2 = c_parallel(c_perp-c_parallel)>=0, so
   E h - t E tr C^2
     = t E[(2h+r h')/r^2 + c_parallel(c_perp-c_parallel)]>0.
Strictness follows from the nonempty product and the actual absolutely continuous mark law. No numerical premise.

Checks run: SymPy confirms root ODE/Vandermonde for degree 3 and per-root trace identity; numerical independent posterior radial quadrature over nine beta (.25,1,2.299188,2.510363,4,8,16,32,64), 51 precision fractions per beta, confirms the integrated identity with maximum absolute residual ~1.6e-14 and checks positivity of radial terms. These are sanity checks, not proof by grid. Prior E1 endpoint now redundant. Related general Lee–Yang results must not be assumed for the interacting O(4) or SU(2) gauge network; e.g. Lieb–Sokal multicomponent theorem requires sufficient anisotropy for N>=3.

## E4. Exact all-clock character reduction of the minimal magnetic physical model

Spatial graph = one isolated square, four oriented edges around the plaquette. All gauge invariant functions are class functions of H=x_1 x_2 x_3 x_4, conjugacy angle theta; w(H)=ReTr(H)/2=cos theta. The ordinary electric transfer, normalized per edge, has character eigenvalue K_d=k_d(beta)^4 on chi_d(H), chi_d=sin(d theta)/sin(theta), d=2j+1, k_d(r)=I_d(r)/I_1(r). Character orthogonality is with Haar. Inverses on backward edges can be absorbed into orthogonal changes of both link and mark variables. Magnetic multiplier M=exp(beta w/2), T=M K M. Let psi be its positive Perron vector and F=M psi (common constants irrelevant). The true stationary temporal-gauge pair has weight F(H_X)F(H_Y) exp(beta sum x_e·y_e); on invariant sources this is the physical pair, not a bare magnetic substitute.

At precision t, b=beta-t. Conditional on marks z_e=r_e q_e (unit quaternion q_e), first take the four independent no-magnetic posterior pair laws with weight exp(b x·y+z·(x+y)). Then reweight by F(H_X)F(H_Y). Let Q=q_1 q_2 q_3 q_4. For a single link, use the exact Gaussian mixture
  exp(b x·y)=exp(-b) E_g exp(sqrt(b) g·(x+y)).
Given hidden field h=z+sqrt(b)g, x,y are iid tilted Haar; the hidden posterior density relative to dh is proportional to exp(-|h-z|^2/(2b)) Z_4(|h|)^2, Z_4(r)=2 I_1(r)/r. Set rho=|h|. Its radial density is proportional to
  rho^3 exp(-(rho^2+r^2)/(2b)) Z_4(rho)^2 Z_4(r rho/b).
The hidden direction at fixed rho is vMF with source (r rho/b) q_e.

On D_j⊗D_l, the conditional representation matrix of the pair, after removal of q_e, acts by a scalar on each diagonal spin L=|j-l|,...,j+l (multiplicity one):
  a_(j,l,L)(r,b)=E_rho[k_(2j+1)(rho) k_(2l+1)(rho) k_(2L+1)(r rho/b)] >=0.
This follows by conditional tilted-Haar representation average E D_j(x)=k_(2j+1)(rho) D_j(h/|h|), and then diagonal SU(2) Clebsch–Gordan decomposition/central angular integration. At b=0 set a=k_(2j+1)(r)k_(2l+1)(r) for every L. The blocks commute with diagonal rotations, so products of the four independent pair links multiply these scalars and multiply the q_e rotations. For class functions A,B with character coefficients A_j,B_l, the exact conditional expectation is
  Z_(A,B)(r_1,...,r_4,Q)
    = sum_(j,l) A_j B_l sum_(L=|j-l|)^(j+l) chi_(2L+1)(Q) prod_e a_(j,l,L)(r_e,b).
Finite character polynomials give the identity directly. For continuous F and wF use uniform character-polynomial approximation (Stone-Weierstrass) to define the limit, rather than presume absolute convergence of arbitrary L2 coefficients. The numerical implementation uses truncated smooth functions.

For U=(w(H_X)+w(H_Y))/2, conditional mean g=Z_(Fw,F)/Z_(F,F), second moment (Z_(Fw^2,F)+Z_(Fw,Fw))/(2Z_(F,F)). Hence h=Var(U|Z) follows by subtraction of g^2. The actual mark density relative to independent no-magnetic mark law is Z_(F,F) divided by its mean. Under this reference each q_e is Haar independently, so only the angle of Q remains. All t in (0,beta] reduce to four radial integrals and one Haar conjugacy angle, with additional one-dimensional hidden radial coefficients. At t=0 the spectrum gives
  V(0)= [sum_d K_d((Fw^2)_d F_d+(Fw)_d^2)]/[2 sum_d K_d F_d^2] - [sum_d K_d(Fw)_d F_d / sum_d K_d F_d^2]^2,
  V(beta)= [sum_d K_d((Fw^2)_d F_d-(Fw)_d^2)]/[2 sum_d K_d F_d^2].
At b=0, chi_j chi_l= sum_L chi_L, reducing the result to product of single-arm conditional partitions and checking terminal iid arms. At r=0,b>0 only L=0 survives; requires j=l; a_(j,j,0)(0,b)=k_(2j+1)(b) by the original electric convolution. These are exact endpoint cross-checks.

Numerical calculation actually run: leading Perron eigenvector of K^(1/2) M^2 K^(1/2) on truncated character basis, reconstructed F=M^2 K^(1/2)phi up to scalar. Integrate five mark variables using symmetric radial index combinations and Haar angle quadrature; no Monte Carlo. V(t)=E Var(U|Z_t).
beta | V(0) | V(beta/4) | V(beta/2) | V(beta) spectral endpoint | log[V(0)/V(beta)] approx
1 | .1110248211 | .1110153097 | .1109317430 | .1103721384 | .0058961
2.299188 | .06875353183 | .06858969661 | .06778149701 | .06497322996 | .0565528
4 | .02676654056 | .02662529960 | .02613339880 | .02476378656 | .0777703
8 | .006323840553 | .006287399353 | .006187405737 | .005915544164 | .0667432
Sampled fractions 0,1/16,1/8,1/4,1/2,3/4,1. Terminal independent five-dimensional quadrature agreed with spectral endpoint to <2.4e-7 absolute at these resolutions. Refinement at beta=2.299188: absolute changes 2.54e-9 (1/16),6.18e-9 (1/4),1.11e-7 (1/2),2.36e-7 (1). Endpoint tG for beta=.25,1,2.299188,2.510363,4,8: .000106035246,.0148397511,.0947230829,.103380732,.113806264,.0972942717 (derivative by exact terminal dilation identity); coarse-vs-fine maximum change at beta=8 ~3.2e-6 over returned quantities. Attempt at beta=16 stopped at a negative denominator ~-1.4e-14 from spectral cancellation; beta=32 not run. Do not extrapolate weak-coupling or all-source behavior. No rigorous quadrature/truncation certificate. This is an isolated square with one magnetic plaquette; not a spatial periodic 3D Wilson box.

## Core gap after E3/E4

E3 proves the specific no-magnetic calibration; E4 retains the actual one-square Perron weight and obtains a positive **single-link representation channel**, not an all-positive interacting spin-foam sum. Character values may be negative; on a genuine cubic lattice overlapping plaquettes and intertwiners introduce additional recouplings, and physical low-energy sources may be concentrated on rare/center/holonomy modes. No step presently bounds their uniform source-weighted posterior cost or retained Schur complement.

Do not pursue an unqualified all-source tG<=1 bound: for true low modes with fixed physical energy and one-step d~a, the clock cost J=log[(2-d)/d]~log(1/a). A uniform bounded early cost and O(log beta) late cost would be too strong along beta~log(1/a), inconsistent with even finite physical massive excitations. Instead test whether non-Abelian recoupling yields a sharp relative estimate at a fixed physical coarse step, with both ordinary/endpoint-tilted exceptional regions paid and full dense physical source coverage.

Proposed next work: (i) independently audit E3 and E4; (ii) extend E4 to two plaquettes sharing a link (retain actual physical Perron factors, 6j/intertwiner signs); (iii) find a genuinely gauge-invariant source-relative cancellation/Schur bound that distinguishes compact U(1) shadow and rare slow center modes; (iv) link to COL97 TV or actual retained Schur margin at matched physical scales and original phase. No new mass-gap claim. No model dispatch assumed.
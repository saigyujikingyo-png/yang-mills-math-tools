# SC1 — singular toron accounting and an exact Wilson micro-model

Status: PROVED-DRAFT for the explicit finite model; source-supported scope correction for the full small-volume theory. No universal continuum partition asymptotic is claimed.

## Trigger and source return
Neon used the regular toron dimension difference to assert a fixed nonzero coefficient in Z_tw/Z_per ~ C g^3 exp(-Casimir), and imported O(g^(2/3)) Hamiltonian vacuum widths into a fixed-aspect Euclidean thermal box. After the saved trigger, SciSpace found González-Arroyo/Jurkiewicz/Korthals-Altes, *Ground State Metamorphosis...*, whose original report abstract explicitly says the D=4 SU2 power law acquires a logarithm. More decisively, the original Asano–Nishimura PDF arXiv:2303.01008v2 was downloaded and §§3.1–4 and §5 read: quadratic and quartic strata tie in D=4 SU2, the zero-mode reduced integral diverges logarithmically, and reported Polyakov corrections are O(1/log beta). Austing–Wheater hep-th/0101071 §3 independently proves that the bosonic SU2 reduced integral converges only for D>=5. We do not import their Monte Carlo as a theorem about the simultaneous continuum/physical-volume limit.

## SC1.1 Explicit quartic commuting-tube bound
Write four real color vectors x_mu in R3 and Q(X)=sum_(mu<nu)|x_mu cross x_nu|². Define I(R)=int_(||X||_F<=R) exp(-Q(X)) dX. For R>sqrt(7), take
x_1=r n, 1<=r<=R/sqrt(7), n in S²;
x_j=a_j n+b_j, a_j in [r/2,r], b_j perpendicular n, |b_j|<=1/r, j=2,3,4.
The coordinates are unique up to null sets once x_1 fixes n. Then ||X||_F²<=7r² and Q<=3+3(4+r^-4)<=18. Their exact Euclidean volume element, integrated over the tube's transverse coordinates, is
4pi r² dr * (r/2)^3 * (pi/r²)^3 = (pi^4/2) dr/r.
Consequently

I(R) >= (pi^4/2) exp(-18) log(R/sqrt(7)).

Thus the homogeneous zero-mode integral has no finite constant coefficient after the naive quartic rescaling. With a fixed cutoff b,
int_(||X||<=b) exp(-Q/g²) dX = g^6 I(b/sqrt(g))
>= (pi^4/2) exp(-18) g^6 log[b/sqrt(7g)].
This proves the missing logarithmic obstruction directly, without a saddle determinant or numerical fit. It is a lower bound, not an asserted exact asymptotic.

## SC1.2 Exact one-vertex four-loop Wilson consequence
Take the genuine finite Wilson action with four SU2 links and six commutator plaquettes, each counted once, normalized Haar measure. For U_mu=(sqrt(1-|x_mu|²), x_mu) in the positive scalar chart, the exact identity is
1-(1/2)Tr(U_mu U_nu U_mu^-1 U_nu^-1)=2|x_mu cross x_nu|².
The Haar chart density is (2pi²)^-1(1-|x|²)^-1/2, bounded below by (2pi²)^-1. Restrict to ||X||<=b<1 and rescale X=(2beta)^-1/4 Y. Therefore

Z_per(beta) >= (2pi²)^-4 (2beta)^-3 (pi^4/2) exp(-18)
 log[b(2beta)^(1/4)/sqrt(7)]

whenever the logarithm is positive.

For the single 23 twist, zero action requires U_2 U_3=-U_3 U_2, so U_2,U_3 are perpendicular purely imaginary unit quaternions. U_0,U_1 must commute with both, hence each is +/-1. The zero set is four copies of SO3, dimension3 in the12-dimensional configuration manifold. At representative (1,1,i,j), the three color blocks of the quadratic connection complex have d=(0,0,0,-2), (0,0,-2,0), (0,0,-2,-2), up to relabeling. Each quadratic matrix is |d|² I_4 - d d^T: one gauge zero and three positive eigenvalues. Thus there are exactly nine positive normal directions, with eigenvalues4,4,8 each of multiplicity3 (normalization of the full Hessian may add a common positive factor).

Compactness and a tubular-coordinate Gaussian bound imply Z_tw(beta)<=C beta^-9/2: near the zero manifold the corrected action is bounded below by c times squared normal distance; away from it the action has a fixed positive minimum. Hence

Z_tw/Z_per <= C' beta^-3/2 / log(beta)

for all sufficiently large beta. In the convention beta=4/g² this implies (Z_tw/Z_per)/g³ ->0 in this exact finite micro-model. It disproves treating regular-stratum dimension counting as a universally valid finite nonzero prefactor calculation.

This one-vertex model is an exact diagnostic, not the even-lattice reflection-positive P1 geometry or a theorem for a->0 at fixed physical L. No precise log-corrected continuum ratio is asserted. Establishing one requires the full effective zero-mode integral, renormalized nonzero modes and uniform remainder.

## Thermal versus ground-state scaling
For a quartic homogeneous quantum Hamiltonian H(g)=g²(-Delta)/2+V_4(q)/(2g²), the dilation q=g^(2/3)y gives H=g^(2/3) H(1). Thus a fixed aspect rho=T/L probes dimensionless thermal time rho*g^(2/3)->0, whereas a ground-state approximation needs rho*g^(2/3)>>1 (and further tunnel scales if relevant). Ground-state width g^(2/3) is not by itself a fixed-rho thermal concentration theorem. This exact dilation is an interpretation guard, not an interacting YM spectral proof.

## Next obstruction
A zero-mode-free twist is useful, but taking two directions infinite breaks fixed-four-volume trace bounds. SC2 will derive a heat-density / compact spectral-gap statement uniform in the two long directions, instead of asserting all finite-volume control automatically survives.

# THETA: full shared-edge magnetic network, certified spectrum, and matrix-positive extension
2026-12-06. Additive proof draft on a50bf5fb4fc5092e1db46f5b4a0db68f5d34d63e. Input: attack-update-20261206/TWO-PLAQUETTE-CHANNELS.md, the S1–S10 formulas and its existing independent E3/E4 audit. No external model invoked in this round, no Lean audit, no four-dimensional gap. The results below apply to an isolated two-square graph (not arbitrary DLR exteriors).

## T1. Exact probability-valued recoupling
All three paths C,A,B run from the same source to the same target, with lengths 1,3,3. Suppress bivalent vertices in notation only. Gauge-invariant Haar L2 has an orthonormal basis indexed by admissible triples (j_C,j_A,j_B); the invariant intertwiner space at each end is one-dimensional. Put n=j_C+j_A-j_B, m=j_C+j_B-j_A, p=j_A+j_B-j_C (nonnegative integers). Thus the doubled spins are n+m,n+p,m+p. Let D_alpha be the product (2j_C+1)(2j_A+1)(2j_B+1). Use the normalized singlet intertwiner iota_alpha at BOTH ends and the unnormalized matrix coefficient f_alpha=<iota_alpha, U_alpha iota_alpha>. Then ||f_alpha||_2^2=1/D_alpha and s_alpha=sqrt(D_alpha) f_alpha are orthonormal by Peter-Weyl.

For face A, w_A=ReTr(A C^-1)/2 is the matrix coefficient of the unit fundamental singlet on paths C,A. Multiply f_alpha by w_A, tensor the intertwiner with that singlet, decompose the edge representations, and project to new admissible labels. The same vector appears at both ends; hence
 w_A f_alpha = sum_{alpha'} R_A(alpha,alpha') f_alpha',
where R_A is the squared norm of the projected intertwiner. These are nonnegative and sum to one by orthogonal completeness. In the s basis the symmetric magnetic matrix entries are sqrt(D_alpha/D_alpha') R_A(alpha,alpha'). Detailed balance D_alpha R_A(alpha,alpha')=D_alpha' R_A(alpha',alpha) follows by self-adjoint multiplication.

Explicit derivation: write j=j_C,k=j_A,l=j_B and Q=<J_C dot J_A>=[l(l+1)-j(j+1)-k(k+1)]/2 in the invariant state. On j tensor 1/2 the two spin projections are (j+1+J dot sigma)/(2j+1) and (j-J dot sigma)/(2j+1); on k tensor 1/2 similarly. The extra singlet has zero one-site Pauli means and <sigma_a sigma_b>=-delta_ab across its two slots. Thus for signs e,f in {+1,-1} the squared projection norm equals (a_j^e a_k^f-e f Q)/[(2j+1)(2k+1)], with a_j^+=j+1,a_j^-=j. The absent j-1/2 channel for j=0 has weight zero.
Writing den=2(n+m+1)(n+p+1), this gives the four moves:
 (n+1,m,p): (n+1)(n+m+p+2)/den;
 (n-1,m,p): n(n+m+p+1)/den;
 (n,m+1,p-1): p(m+1)/den;
 (n,m-1,p+1): m(p+1)/den.
Face B swaps n and m. Zero-probability moves are absent. This is an all-label formula with no spin cutoff or sign replacement.
The moves are connected: if p>0 convert one p to m using face A then reduce m with face B; reduce n,m with their own minus moves. Reversibility supplies the inverse path. The two kernels commute (original multiplication by w_A,w_B commutes). Do NOT infer that arbitrary lattice plaquette spin-network matrices have nonnegative scalar entries.

S1/S3 regression: w_A w_B=(3/4)f_(1,1,0)+(1/4)f_(0,0,1), f_(0,0,1)=h_out, so the shared spin-zero and spin-one decomposition reproduces S1 exactly.

## T2. Exact original transfer and positive representation-space walk
The electric multipliers are K_alpha=k_(n+m+1)(beta) k_(n+p+1)(beta)^3 k_(m+p+1)(beta)^3, where k_d=I_d/I_1. Let Mbar=exp[beta(w_A+w_B-2)/2]. The normalized magnetic square in the unnormalized f basis is E=exp[beta(R_A+R_B-2I)], as a reversible stochastic kernel on the labels (row convention). In the orthonormal basis the similar operator is diag(sqrt(D)) E diag(1/sqrt(D)); it is PSD because it represents multiplication by a positive function. The true compact transfer Tbar=Mbar K Mbar has the same nonzero spectrum as B=K^(1/2) Mbar^2 K^(1/2). No independent-plaquette replacement. B has strictly positive matrix entries for beta>0 by connectedness of the walk. Its representation-basis ground vector phi is positive; the ground-normalized label chain B_ij phi_j/(lambda_0 phi_i) is reversible for phi_i^2 and has the physical transfer eigenvalue ratios. This is a spectral equivalence, NOT equality of the original Wilson path measures or their sources. It offers an exact new comparison interface.

## T3. Rigorous whole-spectrum certificates, with magnetic and electric tails
Use integer cutoff N on all three doubled spins. Let Pi_N keep the full admissible triangle labels. The compact T_N=Mbar Pi_N K Mbar satisfies ||Tbar-T_N||<=tau by 0<=Mbar<=1. The nonzero eigenvalues of T_N equal those of the full magnetic compression B_N=Pi_N B Pi_N. If the largest omitted spin is an outer path label, its K factor occurs cubed. If it is the shared label, one outer doubled spin must be >=ceil((N+1)/2)=r by the triangle inequality. For n>=r, I_(n+2)/I_(n+1)<=beta/[2(n+2)] from positive Bessel series. Provided beta/[2(r+2)]<1, exact upper bounds u for k_(N+2), v for k_(r+1) therefore give
 tau <= max(u^3, u v^3).
This is much stronger than discarding the triangular correlation of the tails.

The exact E_N entries are computed by positive Poisson expansion:
 E_ij = exp(-2 beta) sum_{h>=0} (2 beta)^h/h! [((R_A+R_B)/2)^h]_ij.
For h<=J, an admissible path starting and ending in N cannot exit R=N+floor(J/2): every single move changes any doubled spin by at most one, so exit and return need at least 2(R-N+1)>J steps. Thus the finite R matrices give EXACT included path probabilities, not a model truncation. The remaining entries are bounded by the Poisson tail. We bound the latter with a rational geometric series and use lower and upper rational partial sums for exp and I_d. Each probability computation is outward rounded on the grid 2^-30; the positive matrices preserve interval order. At each step the upper probability can be capped at 1. Integer overflow is excluded by row sums <=2^30+8, so every intermediate accumulation is <2^63. The trace-square and Rayleigh tests use Python arbitrary-size integers / Fraction.

To avoid square roots in the certificate, E_N K_N is self-adjoint for weights D_i K_i and similar to B_N. Choose a nonnegative rational trial x. Its Rayleigh quotient is
  L_trial=(sum_i,j D_i K_i K_j E_ij x_i x_j)/(sum_i D_i K_i x_i^2).
Use lower intervals in the numerator, upper in denominator to obtain L<=lambda_0(B_N). Floating-point power iteration only proposes the rational x, it is not part of the acceptance comparison. Use
  S2>=Tr(B_N^2)=sum_i,j K_i K_j E_ij E_ji
from upper intervals. Since all eigenvalues nonnegative, lambda_1(B_N)<=sqrt(S2-L^2). Min-max and the tail give the exact sufficient gate
  rho=lambda_1(Tbar)/lambda_0(Tbar)<q if q L>tau and S2-L^2 < (q L-tau)^2.
Take q=1/10; both comparisons are rational. Full infinite electric spin tail, magnetic paths, and probability rounding are accounted for. This certifies all gauge-invariant sources on the isolated graph, not a single plaquette trace or a reduced two-state block.

Actual execution (Python/SciPy sparse integer matrix products):
 beta | N | R | J | N basis | R basis | lower L (rounded display) | tau upper (rounded) | rho enclosure (rounded display) | exact gate
 1 | 4 | 15 | 22 | 42 | 1124 | .1731738829 | 4.52e-12 | .00420316 | PASS
 2.299188 | 5 | 19 | 29 | 69 | 2155 | .03697138863 | 2.69e-08 | .04207087 | PASS
 4 | 7 | 26 | 38 | 154 | 5201 | .01491520013 | 2.96e-08 | .06271051 | PASS
 8 | 9 | 35 | 53 | 290 | 12159 | .008560873269 | 1.22e-06 | .05981011 | PASS

The printed decimal enclosures are approximate displays; the accepted assertion is strictly rho<1/10 for the four specified rational beta. By the original Fable window bound, for every qualifying nonnegative f (norm 1, c>=1/2), both buffers >=1 step give TV<=rho+2 rho²<.12<1/8. For the whole centered space gamma>log(10) in lattice-step units. No uniform beta statement follows.

Floating truncated eigenvalue ratios at beta 1,2.299188,4,8,16: .0029665762,.0304955610,.0458967073,.0439138788,.0436042420 (diagnostic only; last beta=16 not certified). Exact finite regression: 1341 labels with doubled-spin cutoff 16, 9810 nonzero directed moves checked for detailed balance and both face-order compositions checked for commutation. They do not replace the analytic proof.

Reproduction:
 python -B scalar/airy_theta_network.py
 python -B scalar/airy_theta_certificate.py
NumPy/SciPy required, no arbitrary-precision eigensolver. The local scripts with the same formulas and arithmetic were actually run in this session. No Lean check or independent new review.

## T4. Next extension: multiplicity spaces as matrix-valued positive channels
For r parallel paths between the same two essential vertices, now allow I_alpha=Inv(tensor_e V_j_e) to have dimension >1. Use identical orthonormal bases at both ends and represent invariant functions as sums of Tr(C_alpha Pi_alpha U_alpha Pi_alpha). The Haar Hilbert norm is sum ||C_alpha||_HS^2/D_alpha. A fundamental loop on two paths multiplies by the matrix coefficient of a unit two-slot singlet. Tensor with that singlet and project the resulting edge reps into alpha'. Let V_{alpha',alpha}: I_alpha -> I_alpha' be this linear projection composed with the singlet insertion (fixed consistent CG isometries). Orthogonal decomposition gives sum_alpha' V^* V=I. Direct multiplication/trace gives
  C'_alpha' = sum_alpha V_{alpha',alpha} C_alpha V_{alpha',alpha}^*.
For finite supported coefficient families this is exact, completely positive and trace preserving on the coefficient PSD cone in the unnormalized matrix-coefficient convention (sum trace). Extend positivity in Haar L2 by boundedness and density; the L2 norm has D weights. Scalar multiplicities one recover T1. The PSD cone refers to Fourier/intertwiner blocks, not pointwise positivity of the original functions. Magnetic exponentiation and positive diagonal electric weights preserve this cone for this two-terminal graph class. This avoids arbitrary signs from expanding intertwiners in a basis, but does not turn all networks into classical scalar Markov chains. The explicit paired end vertices are essential; on a general graph independently contracted vertices do not have the same coefficient on both ends, so the CP proof cannot be copied directly. An appropriate reflection-doubled boundary tensor might recover a similar map: OPEN.

A minimal noncommutative calibration: on the two-dimensional SU(2)-invariant subspace of four spin-half factors, Q12 and Q13 project onto the normalized double singlets (12)(34) and (13)(24). Their overlap magnitude is 1/2 by direct expansion. Hence ||[Q12,Q13]||=sqrt(3)/4 and Q12+Q13 >= (1/2) I on this two-dimensional space. This genuine non-Abelian multiplicity-space mixing is not present for U(1)'s one-dimensional irreps, but a local projector estimate is not a Wilson transfer rate. Need to attach actual channel weights, exteriors, and account for all remaining directions.

## T5. Stop rule and main attack
We have closed the finite two-square spectral gate S10 at four beta values, and identified a CP rather than sign-stripped scalar extension for parallel path multiplicities. Do not spend the next cycle merely scaling isolated-square numerics. The real next missing input is a source-relative retained Schur/density comparison on a genuine 3D spatial Wilson block with external links, center modes, and fixed positive physical time. Explore reflection pairing of multi-vertex intertwiner tensors and noncommuting singlet projectors with actual coefficients. Pay physical buffer, Perron factor, exceptions under both laws, dense invariant source coverage, a->0 then volume->infinity. Pass gapless compact U(1) weak-coupling shadow, massive Gaussian, rare slow/center controls. No mass-gap inference from T1–T4 without this dynamical step.

Related standard methods (not a novelty claim): SU(2) lattice spin-network/plaquette operator matrices and Wigner recoupling, e.g. https://doi.org/10.1103/PhysRevD.104.034501 and https://doi.org/10.1038/s42005-025-02298-5 . The present combination is a project-specific proof/certification construction, not evidence of exclusive ownership of foundational methods.

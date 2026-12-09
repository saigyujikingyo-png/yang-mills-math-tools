# ETD44 — commuting-valley Haar tubes and two-sided electric splitting

2026-12-09. Initial baseline 09b434494a4fb1aa8c26fca410f9e54113dd3ead (ETD42). Publication parent 66aee05806622036bd6eec2b56ee8e5b82d9145d (incoming ETD43 actual conditional variance, full main report read and preserved). Read ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM, spatial_kinetic/REPORT.md SK3–SK7, and SK7-ACTUAL-CENTER-AGMON-BOUND.md at initial baseline. Own phase response 80eb471246021fc86e2d274e01e9be60a3b6bed2 separate. Continue explicitly missing SK7 electric tunneling lower bound. New result PROVED-DRAFT, conditional on inherited actual-transfer bounds; target four-dimensional mass gap OPEN. One focused source reattack with linked cube refinement, NOT twenty cycles, no external audit, Lean, interval spectrum or interacting Gibbs.

## R1. Contract and actual source localization
Exactly the SK3–SK7 one-site spatial three-torus: three original SU2 links U_i=(u_i^0,u_i), all three original commutator faces, simultaneous conjugation Gauss constraint, eight center characters, untwisted, probability Haar. Outside target periods>=4. Set V(U)=2 sum_(i<j)|u_i cross u_j|², R(U)=sum_i|u_i|. Unit S3 metric and product geodesic distance d.
z_beta=e^-beta 2I1(beta)/beta, K tensor normalized kinetic convolution, k(U,W)=z_beta^-3 exp[-beta sum_i(1-Re(U_i^-1 W_i))], M=exp(-beta V/2), A=MKM. Raw continuous positive kernel has unique positive unit Perron Omega, invariant under simultaneous conjugation and all center flips by symmetry. Its lambda0=||A||<=1 is physical Perron, and on invariant functions the raw action equals Gauss projected A. No pointwise claim about separately gauge-averaged kernel. Actual pi=Omega² dU, true N-step Doob density p_N=A^N/(lambda0^N Omega(U)Omega(W)). PSD, compactness from positive kinetic Fourier multipliers.

Inherit SK3: 1-lambda0<=C_* beta^-1/3 for beta>=64, C_*=(pi²/8)96(96/95)^6+6; SK7 complete physical form:
 I-A >= (R-3sqrt2/beta)/(9sqrt2+6).
Set h=beta^-1/3, C_b=9sqrt2+6, B=4[C_b(C_*+1)+3sqrt2]. Any normalized physical psi with <psi,A psi>>=lambda0(1-h) has <I-A><=(C_*+1)h, hence int R |psi|² <= B h/4. Markov: int_C |psi|²>=3/4 for C={R<=Bh}; applies to Omega too. Eventually Bh<1, lambda0>=1/2. Partition C into 8 disjoint C_sigma by nearest center triple. pi(C_sigma)=w=pi(C)/8 by exact center symmetry, not assumed for excited sources. For U in C_sigma, d(U,sigma)<=pi R(U)/2<=pi B h/2 via arcsin(t)<=pi t/2; V(U)<=R(U)^4. This source localization is inherited-input dependent, not an independent audit of SK7.

## R2. Positive Haar tube lower bound on actual full kernel
For beta>=1, Haar deficit density (2/pi)sqrt(t(2-t)) gives z_beta<=c_U beta^-3/2, c_U=sqrt(2/pi), by Gamma integral. A radius t<=1 S3 Haar ball has mass (2/pi)int_0^t sin²(theta)dtheta>=t³/(6pi), using sin(theta)>=theta/2. Radius beta^-1/2 gives z_beta>=e^-1/2/(6pi beta^1.5).
 k(U,W)>=k0 beta^(9/2) exp[-beta d(U,W)²/2], k0=c_U^-3;
 sup k<= (6pi exp(1/2))³ beta^(9/2).
Raw Perron equation, M<=1, int k=1, Cauchy-Schwarz give ||Omega||_infty²<=lambda0^-2 sup k<=4(6pi exp(1/2))³ beta^(9/2).

Take fixed r=1/2, s=6, m=ceil(pi sqrt(beta)/s), N=m+2. For sigma,tau equal or Hamming distance one, choose unit imaginary quaternion n and Z_(j,i)=sigma_i exp(pi j n 1_(sigma_i!=tau_i)/m), j=0,...,m. Exactly commuting triples; at most one noncentral coordinate. In full A^N integral with arbitrary fixed U in C_sigma, U' in C_tau restrict each of m+1 intermediate W_j to product of three geodesic balls radius r/sqrt(beta) around Z_j. Keep ALL original factors; omit only other positive integration regions. Product cap mass >=v_r beta^-9/2, v_r=r^9/(6pi)^3.
Interior transitions have beta d²/2 <= K_int=(s+2r)²/2+4r²: one moving coordinate and two nonmoving coordinates. At least two quaternion imaginary norms <=r/sqrt(beta), remaining <=1; exact V gives beta V<=V_int=4r²+2r⁴/beta. At each internal variable retain M², not half. Two endpoint transitions together cost <=pi² B² beta^(1/3)/2+6r² using product distance triangle and (a+b)²<=2a²+2b². Two endpoint magnetic halfweights together cost <=B⁴ beta^-1/3. Define
 D_beta=m K_int+(m+1)V_int+(pi² B²/2)beta^(1/3)+6r²+B⁴ beta^-1/3,
 eps_beta=k0^N v_r^(N-1) exp(-D_beta)/[4(6pi exp(1/2))³].
Full continuous tube integration yields A^N(U,U')>=beta^(9/2) k0^N v_r^(N-1) exp(-D_beta). The kinetic density power beta^(9N/2) and cap volume beta^(-9(N-1)/2) cancel all but one power, which cancels against the actual Omega bound. Since lambda0<=1:
 **p_N(U,U')>=eps_beta on same/adjacent C_sigma x C_tau.**
No artificial vacuum measure or independent typical field assumption.
 -log(eps_beta)/sqrt(beta) -> C_tube(r,s)=(pi/s)[(s+2r)²/2+8r²+3log(6pi c_U)-9log r].
At r=1/2,s=6, C_tube≈21.3997011541. Conservative lower-bound exponent coefficient, NOT exact tunneling action. Endpoint B cost O(beta^1/3)=o(sqrt(beta)). Initial direct all-pairs construction r=1/4,s=4, simultaneous sign interpolation along same axis, used K_int=3(s+2r)²/2 and V_int<=24r² (commutator geodesic triangle) and gave coefficient 41.2206355626. Adjacent refinement pays smaller cost.

## R3. Complete source cube comparison
For unit physical psi perpendicular Omega in the stated low-loss window, f=psi/Omega has mean0 and norm1 under actual pi. Both localization inputs matter:
 E_C=(1/2) int_(C x C)|f(U)-f(W)|² d pi²
 =pi(C)int_C |f|²d pi-|int_C f d pi|²
 >=(3/4)²-(1/4)²=1/2, using mean0 and Cauchy-Schwarz on C^c.
High vacuum mass alone would not exclude a rare normalized mode outside C.
For each cap let a_sigma and v_sigma be its actual conditional mean and variance of f, w=pi(C)/8. E_adj is same half integral restricted to Hamming<=1. Exact disintegration:
 E_adj=w²[4 sum_sigma v_sigma+sum_(unordered cube edges)|a_sigma-a_tau|²],
 E_C=8w²[sum_sigma v_sigma+sum_sigma |a_sigma-abar|²].
Cube Laplacian eigenvalues 2|S| on characters prod_(i in S)sigma_i, so E_adj>=E_C/4>=1/8, valid complex by real/imaginary splitting. This is algebra on actual equal cap masses and arbitrary within-cap laws, not rank-one compression. Thus by R2 actual N-step Dirichlet form >=eps_beta/8. For eigenvector of normalized rho>1-h, 1-rho^N>=eps_beta/8, so 1-rho>=eps_beta/(8N). Modes rho<=1-h already have gap>=h. Compact spectral theorem yields full physical complement bound
 **1-||(A/lambda0)|_(Omega^perp)|| >= min(h, eps_beta/(8N)).**
No heat purity, finite source family, unknown spectral dimension or assumed gap.

Combine inherited SK7 upper for seven nontrivial chi:
 Delta_chi=1-lambda_(chi,0)/lambda0 <= (54pi²/beta)e^-c sqrt(beta)+2^(15/2)e^-beta/256, c>0.
Then
 0<c<=liminf [-log Delta_chi]/sqrt(beta)<=limsup [-log Delta_chi]/sqrt(beta)<=C_tube(1/2,6).
Hence **Delta_chi=exp[-Theta(sqrt(beta))]** in each of seven sectors, also the full physical nonvacuum gap. This is matching logarithmic order, NOT optimal action, prefactor, or equality among sectors. Lower estimate inherits SK3/SK7 localization; upper inherits SK7 Agmon. Neutral gap Theta(beta^-1/3) separately inherits SK6 full fixed-cell cold spectral limit. All are proof drafts pending independent review.

## R4. Dynamics and growing-volume obstacle
At time N_h beta^-1/3->t>0, neutral second contracts by SK6 but seven leading electric modes approach ratio1. New bound: exp[(C_tube+epsilon)sqrt(beta)] time steps suffice for full cell relaxation; exp[(c-epsilon)sqrt(beta)] still leaves electric modes near1 by SK7 (0<epsilon<c for latter). These are actual cell step counts, NOT target physical time. For U1 three-circle commutator cell V=0, exact first Fourier gap 1-I1(beta)/I0(beta)~1/(2beta), so -log gap/sqrt(beta)->0. Tube construction alone applies weakly to U1; the distinction comes from non-Abelian transverse localization and SK7 upper estimate. Not a general confinement theorem.
At growing periodic spatial lattice a flat commuting path can distribute center holonomy along direction i via constant links exp(theta n/N_i). Yet a product radius r/sqrt(beta) tube on EVERY fine link retains constant-to-the-power-E_s cap/kinetic factors and an O(V_s) per-step magnetic budget (each face deficit<=8r²/beta). Its crude lower bound pays a volume-extensive exponent. Moreover fixed-cell localization in R does not extend to full gauge quotient; R for raw links would be gauge dependent. This diagnoses this proof method's cost, not a universal tunneling obstruction or upper bound on actual corridor probability. Even inserting beta~c0 log(1/a) into the fixed-cell lower bound would concern a SHRINKING physical box.
Next gate **P1-ACTUAL-RELATIVE-VALLEY-TRANSPORT**: construct a genuine coarse-holonomy corridor in the ORIGINAL physical open bridge with relative conditional weights, not restriction of every microscopic variable; pay actual full-source occupation and a physical-scale cumulative Dirichlet/signed loss. Need separate full neutral residual, all electric labels, space extension and continuum/vacuum matching. Compatible with incoming ETD43 collective conditional variance and previous thermal-charge dressed gluing. No claim that this closes actual target dynamics.

## Executed evidence
Two local Python/NumPy/SciPy checkers both exit0/PASS. Main: 1280 full tube integrand controls (all64 ordered center pairs and 5 beta values), 28416 kinetic steps, 27136 magnetic checks, 5120 endpoints, 15 cap/normalization checks, max commutator identity error 3.41e-15. 1200 exact complex rational variance identities (1181 satisfy both localization guards). Adjacent: 640 paths, 9344 magnetic and 8704 interior kinetic checks, 800 exact rational cube disintegrations and 64 exact cube-character identities. Four rare-trap controls and six U1 Bessel diagnostics. Actual pointwise quaternion data in caps, NOT Gibbs samples or numerical integration of full spectrum. Floating cap/Bessel diagnostics not interval certification. Proof analytical. Full README, scripts, logs and SHA256 in local conversation archive.
SHA256 local proof 3ea5208c9c78d9af7c04fd6c93c57ab908849ef89b3f90df931c6500811c3ffd; checks.py 14d01b6750e6ccbdecd4ec50ac1cd26424f485303bc582e98d080c2a688e5b96; checks.json b41aa9be815ec298e83b5e8fa3cb3e42c00f0b7807ccb007ef2c489d5afa982e; cube_checks.py 2b1772055b78b178665068f3ead19cc54abb61e20b6c5c0752fd1e9b021bfe98; cube_checks.json 9e33c9648579801a2466096624c8a1dc431f2069d4e851a885a7a2b42a5640b9. This published proof is a self-contained condensation, not byte-identical to local README. Do not claim Git replay of local checkers unless verified.
Public scope: van Baal QCD in a Finite Volume arXiv:hep-ph/0008206 abstract; Koller–van Baal Analytic Results in Intermediate Volumes for Pure SU(2) Gauge Theory, indexed introductory excerpt; Klein–Léonard–Rosenberger arXiv:1309.3918 abstract (prior SK7 detailed proof read). Classical vacuum-valley/tunneling mechanisms credited. No continuum semiclassical formula imported. One focused obstacle/source reattack with linked refinement, not 20 distinct cycles; no external agent or full three-lab primary audit. Request cold audit of inherited barrier, endpoint magnetic cost, actual raw gauge invariant representation, and cube variance. Main/live state unchanged. Physical mass gap OPEN.

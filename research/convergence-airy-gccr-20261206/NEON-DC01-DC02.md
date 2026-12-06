# DC-01/02: neutral twisted-chimney bridge, parity budget, and intermediate-coupling audit

2026-12-06. Additive research draft based on 5859f7263eeb60b63a3e9a436ab2bbbc879a26d1 and the second user-supplied Neon handoff (DC-01, DC-02, bridges A/B/C). No new Fable, Codex or Gemini session invoked; no Lean or four-dimensional production run. Neon reported numerical tables without raw code/data in the message, so they are not independently certified here.

## Decision

First close B's exact classical/center-projection bookkeeping; then focus on A's *relative* center-sector suppression, with C as a conditional UV-to-IR matching architecture. Do not try to prove a universal chimney-to-infinite-volume theorem from a small projected free trace and reflection positivity alone. Preserve the original GCCR/COL97 path and main methods/flux.md as an independent local-vacuum route.

## DC1. Classical flat doublet is not a quantum gap

For pairwise anticommuting SU(2) matrices P_i=a_i+u_i, quaternion anticommutation gives a_i a_j-u_i.u_j=0 and a_i u_j+a_j u_i=0. If a_i is nonzero then u_j=-(a_j/a_i)u_i, so a_j=0 and u_j=0, impossible. Thus the P_i are pure imaginary unit quaternions with mutually orthogonal axes. SU(2) conjugation induces SO(3) rotations. There are exactly two conjugacy classes of these based projective holonomy triples, distinguished by chi=Tr(P1 P2 P3)/2=+/-1. The statement is at fixed magnetic background and with the usual SU(2) gauge quotient, not a quotient by the global center symmetry. Center flips k in Z2^3 act by chi -> (-1)^(k1+k2+k3)chi. Consequently the two-dimensional classical permutation representation decomposes into trivial electric character and character e=(1,1,1). The full quantum invariant Hilbert space is not this two-dimensional space.

On a finite ordinary Wilson lattice the magnetic twist enters a strictly positive magnetic multiplier; positive electric transfer followed by gauge projection is positivity improving on physical configuration functions. Its simple Perron state is invariant under all commuting center flips. Two classical minima do not imply exact quantum degeneracy, the existence of an isolated low doublet, its prefactor, or a lower bound on tunnel splitting. In continuum conventions Q=1/2 gives classical action >=4 pi^2/g^2; this is not a lower bound on the quantum transition amplitude. The dilute fractional-instanton formula needs control of prefactors, collective coordinates, determinants, interactions, the continuum limit and finite-volume spectral approximation. Existing literature supports semiclassical motivation, not the asserted rigorous gap: van Baal https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPPSB9_227.pdf ; https://arxiv.org/abs/hep-th/9905138 ; https://doi.org/10.1007/JHEP09(2023)095 . The related https://doi.org/10.1007/JHEP10(2025)087 uses T2 x R2, not the present T3 x R cylinder.

## DC2. Exact projected version of V1 / 3A, with FULL neutral electric projection

Work on finite nondegenerate even rectangular Wilson torus, beta>=0, all twists represented by coclosed center plaquette-sign stacks, common action normalization. Label six twists n_{ij} mod2. In original time direction 0 let k_i=n_{0i}, m=(n_{12},n_{13},n_{23}). Define Z(k,m)>0 for the positive Boltzmann integral. In the original-time transfer A_m, let C_i be the commuting center involutions (cut-link flips); they commute with A_m and gauge projection. For k in Z2^3, Z(k,m)=Tr(C^k A_m^T). Thus electric-character projection Pi_e=(1/8)sum_k (-1)^(e.k) C^k and Z_{e,m}=Tr(Pi_e A_m^T) are the actual sector traces. See de Forcrand–von Smekal https://arxiv.org/abs/hep-lat/0107018 and main methods/flux.md. Do not identify a spatial magnetic twist with temporal center insertion in the original time quantization.

Let S be ANY subset of the three spatial coordinate axes and use simultaneous even projection Pi_S=prod_{i in S}(I+C_i)/2 (Pi_empty=I; Pi_{1,2,3}=Pi_n full neutral). Its trace is Z_{S,m}=2^(-|S|)sum_{k:supp k subset S} Z(k,m).
Claim:
  Z_{S,m}(T) <= Z_{S,0}(T).
Proof. Remove all magnetic components involving one spatial direction i. Quantize in direction i. Static background consists of every twist not involving i, including k_j for j!=i. Transfer A is positive compact, with electric K positive-type Wilson kernel, magnetic multiplier positive even with signed plaquettes. Each seam n_{i,j} inserts commuting involution of transverse center cut links. Let D be product of the insertions corresponding to the magnetic components being removed. If i in S, group the terms k_i=0 and k_i=1 at fixed k_{hat i}. Their average is Tr(A^N_i P_{0,+} D), where P_{0,+}=(I+C̃_0)/2 is the center-even projection in the original-time coordinate (now spatial). All operators commute; A^N_i P_{0,+}>=0 and D<=I. Hence Tr(A^N_i P_{0,+} D)<=Tr(A^N_i P_{0,+}), exactly the same paired sum with those magnetic components removed. If i not in S, k_i is always zero, and the same argument uses P=I. The grouped sum over other k has positive coefficients; keep all other twists, geometry and beta fixed. Iterate over axes (for m=(1,1,1), axes 1 then 2 suffice). This proves the comparison. Trace and positivity statements are the ordinary Wilson transfer construction in each reoriented time direction, with no arbitrary twisted complex weights. One could also use any powers for which the transfers are positive trace class; keep even lengths here to match project geometry.

It is important that the plus projection averages over a coordinate subgroup. This proof does NOT directly establish Z_{+,m}<=Z_{+,0} for the single involution C_1 C_2 C_3: its average over k=000,111 cannot be paired with k_i alone. Nor does it prove magnetic monotonicity for arbitrary nontrivial electric characters (Fourier coefficients have signs). Do not infer projected order from unprojected order: e.g. two diagonal positive transfers with the same C=diag(+,+,-,-),
 A0=diag(1,1/10,3/5,3/10), Am=diag(1,1/2,1/5,1/10)
 have Tr Am^n<=Tr A0^n, and positive temporal inserted traces, for every integer n>=1, yet Tr(P+ Am^n)>Tr(P+ A0^n). The proof above uses the actual reoriented seam geometry, not this invalid inference.

Define F_{S,m}(T)=-log(Z_{S,m}/Z_{S,0})>=0 and psi_{S,m}(T)=2log Z_{S,m}(T)-log Z_{S,m}(2T). Exactly
 psi_{S,0}=psi_{S,m}+2F_{S,m}(T)-F_{S,m}(2T)
         <=psi_{S,m}+2F_{S,m}(T).
This proves a coordinate-even / full neutral version of 3A. It cancels any linear-in-time Casimir/vacuum cost. For single C123-even one can still compare Z_{+,m}<=Z_m<=Z_0 full and define F_{+->full}=-log(Z_{+,m}/Z_0)=F_m+log(1+r_m) (r_m=Z_-/Z_+). The same exact difference identity holds relative to full Z_0, but it explicitly includes projection loss. This is not the same as comparing two C123-even sectors.

### DC3. A's precise neutral-parity target

At each spatial removal step of DC2, define W_{khat}=A^N_i P_{0,+} if i in S, or A^N_i otherwise, and take P_{D,-}=(I-D)/2. For each grouped term denominator Tr W is positive or nonnegative; the sum is strictly positive. Define
 p_i^S(T)= [sum_{khat} Tr(W_{khat} P_{D,-})]/[sum_{khat} Tr W_{khat}].
Then the projected partition function ratio across that removal step is 1-2p_i^S(T)>0 exactly. The two steps for the triple magnetic twist give
 F_{S,m}(T)=-sum_{i=1,2} log(1-2p_i^S(T)).
Thus the thermal curvature is the sum of -2log(1-2p_i(T))+log(1-2p_i(2T)). The p_i in the two steps include different backgrounds and geometries. They are not the temporal doublet's odd ratio and not a single universal monotone order parameter.
In a contributing background where ||A_-||<=q ell_+, actual even-sector Perron ell_+ in the relevant P constraint, and short-period trace X_-^h=Tr[(A_-/ell_+)^h], then Z_-/Z_+<=q^(N_i-h) X_-^h. Pay both factors and aggregate over backgrounds in the actual weights; H1 absolute-shadow suppression is insufficient. A signed-square simple-ground counterexample is already in NEON-FUSION S1. Do not assume a winding half-integer line forces a uniformly weighted negative cycle in every coarse block; prove it with actual source weights and intertwiners.

For illustrative epsilon=1/4097 and hypothetical interacting neutral psi_{S,m}<=7.81147294333e-5, the equal-p sufficient threshold is p_i <= [1-exp(-(epsilon-psi_seed)/4)]/2 ~2.07454e-5. This is an algebraic target, not an interacting bound or an audited chimney ascent threshold.

## DC4. Exact cost of restoring omitted temporal flux sectors

For any one center involution in original time (including C123), put Z_+,Z_->=0, r(T)=Z_-/Z_+ and u_+,u_- their separate purities. The positive temporal-twist Boltzmann integral implies Z_+-Z_->0, so r<1. Full purity and entropy:
  u_full=(u_+ + r(T)^2 u_-)/(1+r(T))^2,
  psi_full=psi_+ + 2log(1+r(T))-log(1+r(2T)).
Necessarily u_full<=(1+r^2)/(1+r)^2. Thus psi_full<=epsilon<log 2 requires
  r <= (1-sqrt(2 exp(-epsilon)-1))/(1+sqrt(2 exp(-epsilon)-1)).
If a doublet with splitting Delta exhausts the trace, r=e^(-T Delta) and psi_full=log((1+r)^2/(1+r^2)). At epsilon=1/4097 this requires r<=0.00012205541437, T Delta>=9.0110354. If psi_+<=7.81147294333e-5, the sufficient bound psi_full<=psi_++2log(1+r) requires r<=8.29865959322e-5, equivalent in the isolated-doublet model to T Delta>=9.39683146. As r->1 the full entropy is at least log 2-o(1). The precise weak-coupling asymptotic requires actual spectral weights, not merely counting classical minima. The full C123-even projection removes the odd member of a doublet, not all charged oscillator states. Full neutral projection may remove further modes.

For all eight sectors, p_e=Z_e/Z, u= sum p_e^2 u_e<=sum p_e². Positivity of each temporal twisted integral implies p_0>=p_e by Fourier. If eight sector weights approach equal, psi>=log8-o(1). Alternatively if there exist eight eigenstates whose energies above the vacuum obey T(E_i-E0)<=delta, then u<=p_vac<=1/(1+7e^-delta) and psi>=log(1+7e^-delta). No claim of this spectral premise for the interacting theory is made.
With p_n=Z_n/Z,
  psi_full=psi_n-2log p_n(T)+log p_n(2T).
For normalized excitation pressure X=log Tr exp[-T(H-E0)], the same neutral vacuum gives X_full=X_n-log p_n(T). This is a simpler interface for a pressure-based one-box criterion. A projected proof cannot silently drop this cost. Contractible local invariant field words preserve electric flux; the vacuum is neutral at finite cutoff. A mass-gap proof for the local vacuum-generated Hilbert space may use neutral estimates if its OS/Wightman field family, phase, limits and thermal matching are established, as in main methods/flux.md. If full periodic finite-temperature laws are used, one needs control of their difference from the neutral laws or a separate field comparison; for bounded flux-preserving O the trace-expectation difference is <=2||O||(1-p_n), not automatically small.

Do not assume R_odd monotone in T, L or beta: even positive finite transfer with Z_+(n)=1+10(1/10)^n, Z_-(n)=(9/10)^n has r(1)=.45, r(2)=.73636, r(3)=.72178 and r(n)->0. All seam traces positive. This does not refute a Wilson-specific scale monotonicity theorem; it rejects inference from parity decomposition alone.

## DC5. Casimir and one-loop scale diagnostics

For the free quadratic comparison at periodic trivial holonomy and spatial twist shifts s_c=(0,1/2,1/2) and permutations, two transverse polarizations per adjoint color, the regularized Poisson sum yields
 L Delta E_Cas = (1/pi^2)sum_{w in Z3\0} [sum_c(1-cos(2pi w.s_c))]/|w|^4
              = (4/pi^2)sum_{w:not all coordinates of same parity} 1/|w|^4.
Use Fourier transform of |p| with the zero winding (common bulk divergence) subtracted. This convergent quadratic-background comparison does not include the ordinary toron quantum dynamics, determinants beyond one loop or degeneracy entropy. For max norm cutoff N, the analytic omitted tail is at most (4/pi²)(24/N+2/(3N³)), since shell n has 24n²+2 points and |w|>=n. Floating partial sums at N=64,128,256: 5.6316141531,5.6561292361,5.6684587832; N=256 tail <=.0379954600. So the free coefficient is of order 5.7, consistent with Neon's 5.6 order estimate but not its exact interacting F. The finite sums are floating-point, not interval certificates. Any such linear T Delta E cancels from thermal curvature exactly. At fixed aspect and g->0 a finite Casimir plateau is not the same as R_odd->1 strictly; entropy and prefactors matter. U(1) classical twist action comparison does not establish free energy at all couplings by itself.

With standard pure SU(2) beta function mu dg/dmu=-b0 g^3, b0=11/(24pi²), the one-loop ratio
 log(L_IR/L_UV)~ (12pi²/11)(1/g_UV²-1/g_IR²).
At L_IR~Lambda^-1 (formal 1/g_IR²~0) and g_UV²=.5,1 the estimates are 2.25e9,4.74e4, NOT 4–8. They are one-loop diagnostics only, not reliable quantitative strong-coupling predictions. C must use a hierarchical RG/relative block certificate rather than naive full enumeration. A change in coupling convention changes constants, not the need to match them.

## DC6. No universal epsilon(rho) or mod2 gluing shortcut

NEON-FUSION V4 already shows the free twisted massless oscillator has psi_free(3)~7.81e-5 on every fixed-aspect box, while its minimum physical energy is proportional to 1/L. Even projecting to a fixed finite symmetry sector cannot itself create a volume-uniform physical scale for the free homogeneous model. The normalized excitation trace at fixed aspect is scale invariant, not squared under simultaneous doubling. Thus a universal positive chimney threshold with ascent from reflection positivity alone, admitting that control, is impossible. Need the actual Wilson-specific spatial gluing proof with relative vacuum normalization, boundary charges and summable (physical-time exponential) errors, as V5. The single-box preprint https://doi.org/10.20944/preprints202611.1282.v3 explicitly has an open uniform physical pressure input; no full physical proof audit here. Do not equate a psi threshold to its different pressure threshold without the exact geometry and hypotheses.

Doubling periods pulls back Z2 magnetic twist to zero in the cohomology class (two in each affected direction), but eight-block gluing is not a product of independent traces. This topological statement does not yield an excitation-only comparison; all shared boundary links/intertwiners, gauge normalization and seam cost must be retained.

## Actual checks

Local Python executed: 2048 exact Fraction paired-trace controls on finite diagonal commuting transfers; exact full/projection counterexample and nonmonotone parity ratio; doublet threshold arithmetic; Casimir floating partial sums through maxnorm 256 with analytic tail; one-loop ratio arithmetic. No 4D Wilson simulation, no reproduction of DC02 tetrahedral matrices, no interval Casimir calculation. Proof DC2 is an analytic finite Wilson transfer argument; numerical tests are controls, not its independent verification.

## Next handoff

Fable: cold audit DC2, including coexistence of static k_{hat i} and the center projectors in reoriented quantization, then the neutral/full phase-matching condition; independently audit any one-box ascent before using it. GPT: derive a Wilson-specific *relative* estimate for p_i^S(T) and thermal curvature, or neutral retained Schur estimate. Codex: keep DC02 complete true-vs-abs spectra and all spin tails (not fixed exterior only); for DC01 use actual matched Z(k,m) and Z(k,m;2T) at fixed physical geometry, pair arithmetic and errors. Measuring fixed 4^3x12 or 6^3x18 across beta without independently matching a(beta) and running coupling cannot determine physical scale widths. Gemini: focus on actual source-weighted odd trace/neutral curvature mechanism and finite-step gluing, not dilute-instanton gap as a proved input. No external model has been dispatched or accepted the task in this session.

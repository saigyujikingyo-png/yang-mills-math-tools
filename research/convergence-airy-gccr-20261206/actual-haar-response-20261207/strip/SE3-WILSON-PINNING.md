# SE3 — a legitimate Wilson slab pins private S3 spins and defeats a universal quarter-coupling rebate

Status: **PROVED-DRAFT + EXACT-FINITE-CERTIFICATE** for the displayed frozen-boundary, anisotropic Wilson slab. It refutes a proposed **uniform comparison**, not an isotropic SU(2) mass-gap mechanism.

## Trigger and primary source distillation
SE2 shows that the Ising envelope becomes useless on isotropic weak-coupling refinement. A natural attempted repair is to exploit `E_Haar u_a²=1/4` and replace every scalar Ising envelope coupling J by J/4 after actual S3 integration. This would be a strong non-Abelian gain, if it held uniformly over frozen Wilson boundary transports.

Read Madrid–Simon–Wells, arXiv:2201.10128v1, §§2–3 (Corollary2.6, Theorem3.1 and its proof), and §5 Theorem5.1. The precise distinction matters: for a scalar component of a D-vector, variance1/D yields the canonical **lower** Wells comparison; the uniform **upper** Wells radius is the support supremum1. Ferromagnetic comparison assumes a positive interaction cone. The source does not justify a beta/D upper comparison for arbitrary SO(4) transported, conditioned Wilson spins. Aizenman–Simon plane-rotor paper was located at DOI10.1016/0375-9601(80)90493-4; abstract scope checked, full original not accessible in this pass and not invoked as a proof.

Return: the following explicit actual Wilson boundary construction shows why private Haar integration alone cannot supply the proposed rebate.

## 1. Exact allowed boundary geometry
Use the original direction2 slab representation, private spin `u_x∈S3≅SU2`, on transverse `(x0,x1,x3)∈T2×T2×Tn`, n even. Frozen boundary links A=B realize transport `R_e=L_{B_e}Right_{A_e^{-1}}`.

On each period2 pair in direction0 choose one transport I and one

`C_i=diag(1,1,−1,−1)`,

realized by A_e=B_e=i (unit imaginary quaternion). On each period2 pair in direction1 choose I and

`C_j=diag(1,−1,1,−1)`,

realized by A_e=B_e=j. All direction3 transports are I. These are actual SU2 boundary links; no non-Wilson onsite potential has been inserted. Give the0/1 slab plaquettes coupling λ and the3 slab plaquettes coupling J>0. A common exterior/source factor depending only on the frozen boundary cancels in K_-/K_+.

Write a direction3 section's four spins u00,u01,u10,u11 as u0,u1,u2,u3. With row pairs `(0,2),(1,3)` and column pairs `(0,1),(2,3)`, the transverse log weight divided by λ is

`H_k(u)=Σ_rows [u_x·u_y+(−1)^k u_x·C_i u_y] +Σ_cols [u_x·u_y+u_x·C_j u_y]`.

The temporal twist k is on **one** member of each period2 direction0 pair. Thus for k=0 the row sum is2 times projection onto span(e0,e1), while the column sum is2 times projection onto span(e0,e2). Every pair term is≤2, so H0≤8. Equality forces each adjacent pair equal and lying in its prescribed plane; connectedness then forces **all four spins equal to +e0 or all to −e0**. No continuous flat family remains.

For k=1, the row plane becomes span(e2,e3), its intersection with the column plane is span(e2), and the two maxima are all +e2/all −e2. The orthogonal map

`Q(v_0,v_1,v_2,v_3)=(v_2,v_3,v_0,v_1)`, applied separately to each quaternion spin,

maps H0 to H1, preserves the column plane, all longitudinal dot products and Haar measure. Consequently `Z(0,m)=Z(1,m)` for **both** m. The temporal neutral projection has not been removed; its two terms are exactly equal here.

Here k is the local `k2` mark in the reoriented Wilson kernel, with static `k1,k3` and the exterior fixed as in CI2. The counterexample attacks the proposed pointwise kernel comparison before the positive weighted static-background sum. It is not a lower bound on the fully summed periodic Wilson b.

## 2. Pinning limit and the failed comparison
Under the normalized single-section Haar law proportional to exp(λH0), compactness and the two isolated maxima imply convergence to the equal mixture of the all+e0 and all−e0 sections. Sections are independent before restoring the bounded longitudinal couplings. The resulting exact limiting section sign chain has coupling **4J** per direction3 bond. A twist m changes the sign of its wrap bond. Therefore

`lim_{λ→∞} K_-/K_+ = (tanh(4J))^n`.

An Ising reference with **all** original couplings divided by4 has longitudinal amplitude4(J/4)=J. Independently of its transverse couplings and temporal twist, its center-projected transfer satisfies the pointwise sinh/cosh bound and hence

`r_I(λ/4,J/4)≤(tanh J)^n`.

Since J>0, these two values are strictly separated. Thus a uniform quarter-coupling envelope for the full allowed Wilson frozen-boundary family is false. The obstruction exists before any coarse or surrogate action is introduced.

## 3. Explicit finite certificate
This is not only a limiting argument. Set

`λ=10^7`, `J=log2`, `n=4`, `ε=1/10000`.

From2ab≤a²+b²,

`8−H0(u)≥Σ_x (1−u_{x,0}²)`.

On `G={8−H0≤ε}`, every |u_x0|≥sqrt(1−ε). If two adjacent signs differed, that pair alone would have deficit≥4−4ε>ε, impossible. Hence all signs agree, and every spin is within Euclidean distance sqrt(2ε) of the corresponding ±e0. The same holds in the k=1 plane after Q.

A geodesic S3 cap of radius δ≤1 has probability≥δ³/(6π), by `(2/π)∫_0^δ sin²θ dθ` and sinθ≥θ/2. If all four spins lie in a cap at a common maximum, H≥8−16δ². Taking δ=λ^−1/2 yields

`ν_λ(G^c)≤((6π)^4/2) λ^6 exp(16−λε)<2^−800`.

The last inequality is rationally checked using π<22/7 and exp(−984)<2^−984. The two sign neighborhoods have equal mass by simultaneous spin inversion.

On n good sections, the original longitudinal log weight differs from its sign-chain value by at most

`8Jn sqrt(2ε)<7/20`.

Here J<.7, sqrt(2ε)<1/64. A rational Taylor bound verifies exp(7/20)<3/2. Let B=2^−800. The ideal normalized sign-chain partition sums at J=log2 are

`P_id=(257/32)^4+(255/32)^4`,
`W_id=(257/32)^4−(255/32)^4`.

For the actual unnormalized longitudinal sums (after dividing by the same section partition constants),

`P_actual≥(1−4B)(2/3)P_id`,
`W_actual≤(3/2)W_id+4B·2^16`.

The bad event costs at most4B and the longitudinal exponential is≤exp(4Jn)=2^16. All terms preserve the same prior and both k sectors. Substituting these exact rational bounds gives

`K_-/K_+ > 0.9320804774980408 >9/10`.

But the quarter-coupling Ising envelope is at most

`(tanh J)^4=(3/5)^4=81/625=0.1296`.

`pinning_counterexample.py` checks256 rational quaternion realizations, the exact energy inequality and k-map, all4096 coordinate-axis section choices (exactly two maximizers per k), and the displayed cap/partition inequalities with rational arithmetic. The isolated normal quadratic form has eigenvalues1,2,3 each with multiplicity4 (the Hessian is twice this form); this is consistent with a nondegenerate Laplace limit but not needed for the finite cap proof.

## 4. Scope and next paid input
The counterexample uses anisotropic λ≫J and frozen boundary links which may be extraordinarily unlikely under a physical thermal law. It does **not** show that a sharper comparison fails for isotropic β or after averaging actual boundary configurations with their source weights. It proves that such a gain must use additional actual-law information and cannot follow from the Haar variance1/4 or the spin dimension alone.

The next usable gate is quantitative and distributional: bound the actual weighted occurrence of this type of noncommuting pinning or establish a conditional response/CMH2 reserve despite it. Any source-uniform theorem must specify which sources can concentrate on the hostile boundary neighborhood. A source restricted to retained boundary variables does not automatically rule it out.

U(1) is not being assigned a false gap: the construction uses SU2 conjugation planes and only refutes an upper comparison; it gives no thermodynamic spectral conclusion for either group. P1 physical coarse law, P2 neutral spectrum and P3 continuum remain OPEN.

# F381-01 — Actual Wilson posterior: three-plaquette local holonomy frame and weighted inverse moments

2026-12-05. Independent branch parent 881827de8cf287444a96a939a7b5a2d8010aa954; latest read PR #1 869f594c00bec34a475744507a4e9d99c687fa96. Public OpenAI family 381 at 231fff3d84657fd4e36282e32c099d048bbe6b68. New original-law derivation inspired by D-purity and E-curvature, not an application of their monopole/topological theorems. COL-60–62 / M86–89 has now been committed by the parallel thread; this packet adds M90–95 without changing it.

## 1. Actual probability law and target

Use the ordinary SU(2) Perron temporal-gauge pair X,Y on a finite cubic spatial torus with all sides >=4, beta>=0. Its invariant physical restriction is the original ordinary Wilson transfer. Write S=X+Y, Z_t=tS+B_t, independent Brownian noise, 0<=t<=beta. At a link e:v->u let (D_s xi)_e=xi_v s_e-s_e xi_u with imaginary gauge quaternions, and F_s=D_s^*D_s. The actual hidden signal S and the observed y=Z_t/t (t>0) are DIFFERENT frames. The latest PR orbit/PROOF.md warns that radii alone do not exclude near stabilizers; signed/PROOF.md gives a true conditional radial tail. We rederive the radial input and establish a volume-local bound on the hidden inverse. No uniform physical gap claimed.

## 2. Deterministic weighted loop inequality

At each vertex v choose three oriented spatial elementary plaquettes by steps (+1,+2,-1,-2), (-2,+3,+2,-3), (-3,-1,+3,+1). All 12 edges are distinct. Their private edges are respectively the third, second, second steps, i.e. positive-direction 1 at v+e2, positive-direction 3 at v-e2, positive-direction 1 at v-e1-e3. They share no spatial plaquette, so their central pairs are independent conditioned on all other central pair links and nearest exterior time slices, with Z_t retained. This is a statement at EACH vertex, not independence of all vertex tests.

Write r_e=|s_e| and U_e=s_e/r_e. Zero radii are null under the actual finite posterior. For each loop i let H_i be its unit holonomy (use U_e^-1 on reversed edges), g_i=(sum_(e in i) r_e^-2)^-1, and
    L_v(s)=sum_(i=1)^3 g_i (I-Ad H_i)^*(I-Ad H_i),
    lambda_v=lambda_min(L_v).
At zero radius set that loop term to zero. Since r_e<=2, g_i<=1, L_v<=12 I. The transported sum of the edge covariant residuals telescopes to (I-Ad H_i)xi_v. Weighted Cauchy gives
    g_i |(I-Ad H_i)xi_v|² <= sum_(e in i)|(D_s xi)_e|².
Translations of the three chosen patterns enumerate every spatial plaquette exactly once, and every edge occurs in four such plaquettes. Thus
    F_s >= (1/4) diag_v L_v(s) >= (1/4) diag_v lambda_v(s) I_3.     (F381.1)
This does not use the whole-box minimum. All radii may be maximal while commuting H_i have a common invariant axis, so (F381.1) alone is not a positive constant bound. Checker re-run verifies multiplicity FOUR (not merely <=16).

## 3. Actual conditional radial and angular envelopes

Given z=Z_t and the complete two-slice exterior of link e, its pair x,y in S³ has density proportional to
    exp[(z_e+h_x)·x+(z_e+h_y)·y+(beta-t)x·y],
    |h_x|,|h_y|<=5 beta.
There are four spatial staples and one exterior temporal staple per sheet. The Gaussian likelihood subtracts t from the central temporal coefficient. The formula is the actual Wilson posterior, also equation (8) in PR signed/PROOF.md.

### Radius

Under product Haar put x+y=r u, x-y=sqrt(4-r²) v. The orthonormal frame (u,v) is Haar independent of r; radial reference density is proportional to r² sqrt(4-r²). Fix v and integrate u. With B=5 beta, hbar=z_e+(h_x+h_y)/2, hhat=(h_x-h_y)/2, the additional radial weight is, up to r-independent factors,
    exp[(beta-t)r²/2] Z_3(r |Proj_(v perpendicular) hbar|)
       exp[(hhat·v) sqrt(4-r²)].
Relative to exp[B sqrt(4-r²)] the weight is nondecreasing in r: beta-t>=0, Z_3 nondecreasing, hhat·v<=B. Hence the actual conditional radius stochastically dominates the same comparison reference, and integrating v preserves this. On 0<r<(1+B)^-1/2 the reference density with exp(2B) removed is >=sqrt(3)exp(-1/2)r², and its numerator on (0,rho) is <=2 rho³/3. Consequently
    Pr(r_e<=rho | z,ext_e)<=min(1,C0(1+5 beta)^(3/2) rho³),
    C0=2 exp(1/2)/sqrt(3).
Integrating the inverse-square tail at C0^(2/3)(1+5 beta) gives
    E[r_e^-2 | z,ext_e] <= C_R=3 C0^(2/3)(1+5 beta).            (F381.2)
For distinct edges, iterated full-complement conditioning yields E[prod_e r_e^-2 | z]<=C_R^k, by monotone truncation. No independent radii assumed. This is uniform in the actual exterior and observation.

### Angle

At fixed 0<r<2 set c=r/2 and write x=u(c+sqrt(1-c²)n), y=u(c-sqrt(1-c²)n) with u Haar SU(2), n uniform imaginary S² under the disintegrated reference. The seam x·y is fixed. Along any unit angular geodesic u(q)=exp(q xi)u at fixed n, x''=-x and y''=-y. Thus the complete log weight second derivative is >=-B_e, B_e=2|z_e|+10 beta. Integration over n preserves the lower Hessian bound on LOG density (conditional mean of the second derivative plus nonnegative conditional score variance). At a maximum of the angular density, the first derivative vanishes. On a cap of angular radius (1+B_e)^-1/2 the density is at least exp(-1/2) times its maximum. Normalized S³ Haar cap mass is at least (1+B_e)^-3/2/24, by integrating (2/pi)sin² theta and using sin theta>=theta/2 for theta<=1. Therefore
    d Law(U_e | z,ext_e,r_e)/dHaar <= M_e(z)
       =24 exp(1/2)(1+2|z_e|+10 beta)^(3/2).                   (F381.3)
This is polynomial in the local observation; not a z-uniform cap. The large-identity-observation example in PR is consistent with this dependence.

## 4. Three-loop smallest-eigenvalue tail

For fixed unit imaginary xi and Haar H, Ad(H)xi is uniform S², so
    Pr(|(I-Ad H)xi|²<=u)=min(1,u/4).
Condition on z, the actual full exterior of the three private pairs, and their radii. Their angles are independent. Each H_i is the corresponding private quaternion or inverse multiplied on both sides by fixed unit factors; (F381.3) bounds its conditional Haar density. The conductances g_i are fixed in this conditioning. The event xi^T L_v xi<=u requires all three nonnegative terms <=u, hence has conditional probability <=(u³/64) prod_i(M_(e_i)/g_i).
The product prod_i g_i^-1 is a sum of 4³ products of three distinct inverse-square radii. By (F381.2) and full-complement conditioning,
    Pr(xi^T L_v xi<=u | z)<=u³ C_R³ prod_i M_(e_i)(z).
For 0<u<=12 use an epsilon-net of S² in chord distance, epsilon=sqrt(u/12), with <=16/epsilon²=192/u points. A maximal separated set gives this by disjoint epsilon/2 caps of normalized area epsilon²/16. If lambda_v<=u, a net direction xi has ||L_v^(1/2)xi||<=sqrt(u)+sqrt(12)epsilon=2sqrt(u). Union bound at 4u gives
    Pr(lambda_v<=u | z)<=min(1,A_v(z) u²),
    A_v(z)=12288 C_R³ prod_(i=1)^3 M_(e_i)(z).                  (F381.4)
For larger u the bound is trivial. Integrate the tail at u=A_v^-1/2:
    E[lambda_v^-p | z]<=[2/(2-p)] A_v(z)^(p/2), 0<p<2.          (F381.5)
The exponent is three directional restrictions minus one power for the S² net. No assertion at p=2. Since there are finitely many vertices, F_S is positive definite almost surely; this does not bound the global minimum uniformly as volume grows.

## 5. Weighted inverse, genuine source coefficient cost, and regularization

Inverse order in (F381.1), followed by (F381.5) at p=1, gives
    E[F_S^-1 | Z_t=z] <= 8 diag_v sqrt(A_v(z)) I_3.             (F381.6)
For every z-measurable gauge vector a, E[a*F_S^-1 a|z]<=8 sum_v sqrt(A_v)|a_v|². Pointwise inverse order also permits a hidden-dependent a with a valid observation-measurable coordinate envelope.
Let c(z) be the actual source gradient in ambient quaternion link coordinates and use the same definition of D_c. Since Tr(D_c^*D_c)_(vv)=3 sum_(e incident v)|c_e|², taking the trace against the bound gives
    E[||D_c F_S^-1/2||_HS²|z]
       <=24 sum_v sqrt(A_v(z)) sum_(e incident v)|c_e(z)|².     (F381.7)
There is no extra volume factor from a worst-vertex constant. For delta>0, 0<=I-F_S(F_S+delta I)^-1<=delta F_S^-1. The conditional regularization cost on a(z) is <=8 delta sum_v sqrt(A_v)|a_v|², or <=||a||², whichever is the smaller WHOLE quadratic bound. Do not take a coordinatewise minimum of noncommuting bounds. Higher inverse powers of F_S cannot be inferred by operator monotonicity.

## 6. Exact open bridge to the signed physical-rate proof

The actual Ward relation in PR orbit/PROOF.md is T D_z=D_c, with observed F_y for y=z/t. It is NOT T D_S=D_c. F381.1–7 control the hidden actual signal conditional on observation, not the deterministic observed frame. The needed next bridge is a legal shape-adapted score comparison, or a controlled cross term T(D_S-D_y) with the same source weights and actual signed Gram. The polynomial weights cannot be declared O(1) or physical-loss-paid. To use the PR's logarithmic remainder lemma, one must first prove that the cost has the physical factor d/V_+; arbitrary c² costs do not have this factor for free. The result addresses the radius-only logical gap for the hidden frame, but does not close the leading signed cancellation, λ_col, continuum gap or phase/spectral matching.

## Verification

Final checker: 10,295 exact rational/integer assertions, actual sides 4,5,6 incidence, private edges, transported residuals, multiplicity four, local/global form, commuting-axis countercontrols, scalar net constants, complementary-purity and nilpotence controls. Re-ran the strengthened global bound; same total, not twice the number. Finite tests do not verify the continuous posterior proof, density arguments, or mass gap. No actual Wilson production, Lean run, or independent analytical cold audit.

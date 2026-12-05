# COL-81–83 — Original conditional convex blocks, time Riccati messages, and a non-Abelian holonomy lift

2026-12-05 UTC. Parent e69aa296db77b676c0da78cd5b939ffa5d3a4089, parallel PR #1 128b02f6eb548897ac61da12434bedba21ef8d37. The independent Fable reply is now actually present in PR #1, comment 7441149478, at 8f93d71c81ee8b4308a17ad64f68d5d1f96e5194. Read its AUDIT-GCCR.md, PROPOSALS-F6-F9.md, README.md and selected FWA-4/FWA-7 statements in MATH.md. Its report of hand re-derivation, 40 independent finite checks and byte-identical replay of six earlier checkers is attributed to that report, not a new replay by this Chat. Its audit excludes certain earlier lemmas, and does not assert mass gap. This round acts on F8/F9, with F6 shadow tests. No independently audited new theorem, production simulation, Lean, uniform retained physical lower or continuum construction.

## 0. Exact conditional law and domain

Use the actual original ordinary SU(2) Wilson stationary raw temporal representative and its centered invariant Perron transfer P, with the same beta and action conventions as COL-78–80. Given the full complement of an active link set in a finite open time slab, including both nearest time boundary slices, the conditional law is the true original DLR integral. We consider active geometries where spatial plaquettes reading active links contain at most two active links:
- the direction-one ribbons at even n3 of COL-78, with the other directions frozen;
- all direction-three links at ONE fixed n3 joining two adjacent layers, with their complement frozen. Every plaquette reading these active links has two such links, and the spatial active graph is the two-dimensional square torus in directions 1,2. Its transport is the left and right multiplication by the frozen horizontal links. This includes the actual released O(4) layer in Fable's negative control when the horizontal connections are flat and time compatible.

The resulting ACTUAL conditional path law on the active spins is
    exp[beta sum_(sp edges) q_u dot R_uv q_v
       +beta sum_(time edges) q_u dot R_uv q_v+sum_v H_v dot q_v] prod dq_v,
q_v in S^3, R_uv in SO(4), with open temporal boundaries. H_v here excludes the two time-boundary bonds (those will supply boundary messages); it can contain original fixed spatial staples. In raw temporal gauge interior temporal R is identity prior to choice of local frames. The 2d spatial degree is at most four (ribbon degree two). Do not apply the pairwise form to an arbitrary active set containing three or four active links in a plaquette.

For each active vertex choose a fixed orthogonal frame G_v in SO(4), determined by the frozen data or a specified chart label, and write
    q_v=G_v Q(x_v), Q(x)=(sqrt(1-|x|²),x), |x|<=r<1.
Use product chart balls, optionally intersected in each time slice with affine constraints fixing the arithmetic averages of x on a spatial block. For a fixed chart and fixed means the slice domain D_t is convex in its affine span; its tangent subspace S_t is fixed independently of the other time variables. Use the true relative Lebesgue measure, by linear disintegration at fixed means. Require nonempty relative interiors of the conditional supports; trivial zero-dimensional coordinates can be omitted. All inequalities are on these actual restricted conditional laws, not on the unrestricted original path. Frames/constraints must be fixed when doing the integrals; if a chart is chosen by a rule depending on active variables, its actual fiber must be checked to be such a domain. A good-event bit and frames determined by the frozen complement BEFORE reading the averages are one legal way to do this. Boundary active spins are fixed, with the same local compatibility required as for time bonds. Charts need not form a globally smooth gauge section.

## COL-81 — exact chart differential and F9 time-message propagation

### 81a. Local differential comparison (no small-field replacement of the density)

Let z(x)=sqrt(1-|x|²). In the above chart
    J(x)=DQ(x)=[-x^T/z(x); I_3],
    L(x)=-D²z(x)=I/z(x)+xx^T/z(x)^3>=I.
For the transformed true transport R'=G_u^-1 R_uv G_v, the edge energy -beta Q(x) dot R' Q(y) has Hessian blocks
    A=beta (R' Q(y))_0 L(x),
    D=beta ((R')^T Q(x))_0 L(y),
    B=-beta J(x)^T R' J(y).
The normalized Haar density in these coordinates is a constant times 1/z(x). The corresponding potential is log z(x), whose Hessian is
    -I/(1-|x|²)-2xx^T/(1-|x|²)^2 >= -H_r I,
    H_r=(1+r²)/(1-r²)^2.
The external field term has Hessian (G_v^-1 H_v)_0 L(x); it is nonnegative if the projection is nonnegative. Negative projected fields are not included free.

Let delta bound the axis mismatch |R' e0-e0|, and let a_r=(delta+2r)^2/2, kappa=1/(1-r²), c=1-a_r>0. Since |Q(y)-e0|<=2r, the two diagonal edge blocks are >=beta c I, and ||B||<=beta kappa. Fixed time boundary bonds with the same axis/chart bounds contribute >=beta c I on the adjacent active slice. If a reference aligned transport Rhat=diag(1,O) satisfies ||R'-Rhat||<=delta, then the sharper SPATIAL pair lower is
    Hess(edge)[xi,eta]^2 >= beta |xi-O eta|²
                   - beta (a_r+b_r)(|xi|²+|eta|²),
    b_r=(r²+delta)/(1-r²).                              (81.1)
Indeed J(x)^T Rhat J(y)=O+x y^T/(z(x)z(y)), and the remaining error has norm <=delta/(1-r²). Use 2|xi||eta|<=|xi|²+|eta|². A suitable Rhat always exists using a minimal plane rotation taking e0 to R'e0; the reference tangent O must be retained in the spatial gradient comparison. In the flat block case below one may require R' itself near I and choose Rhat=I. In the non-Abelian case R' already fixes e0 but O is NOT I. All Hessians and norms restrict to the affine tangent subspaces of the fixed labels, which cannot enlarge the mixed norm.

### 81b. General exact time Schur/Riccati comparison

Write the true conditional potential as sum of slice potentials V_t(x_t) (spatial terms, fields and Haar log Jacobian), plus temporal nearest-slice edge potentials E_t(x_t,x_(t+1)), plus the true fixed endpoint potentials. Suppose Hess V_t>=beta m I on every S_t and the preceding diagonal and mixed temporal estimates hold with c,kappa. The spatial support can be large and the individual D_t and frames may vary with t. For the left effective message W_t(x_t) obtained by integrating past coordinates within their FIXED convex supports, assume Hess W_t>=beta ell I. It holds initially with ell=c from the fixed first boundary. Differentiating the exact integral over D_t gives
    Hess W_(t+1)=E[ Hess_y E_t ] - Cov(grad_y E_t).
Conditional Brascamp–Lieb in x_t with potential V_t+W_t+E_t (Hess>=beta(m+ell+c)I on S_t) bounds the covariance by beta kappa²/(m+ell+c) I on S_(t+1). Therefore
    Hess W_(t+1)>=beta [c-kappa²/(m+c+ell)] I.           (81.2)
The BL inequality is valid on convex domains, also on affine subspaces (restrict Euclidean metric); one may approximate sharp domain indicators by convex barriers, or use the convex-domain version with no boundary cross-dependence. Differentiation uses finite bounded chart supports and smooth potentials. No boundary derivative of a varying integration support is allowed; the fixed labels ensure this. Right messages obey the same bound in reverse time.

If there exists ell_*>0 with ell_*<c and
    (c-ell_*)(m+c+ell_*)>=kappa²,                      (81.3)
both messages at every slice have Hessian >=beta ell_* I by induction. The adjacent-slice true marginal is proportional to exp[-V_t-V_(t+1)-W_left-W_right-E_t] on the product D_t x D_(t+1). Its diagonal Hessians A,D are >=beta(m+c+ell_*) I and its mixed Hessian B is the actual temporal one. Fable's Lemma LC (PROPOSALS-F6-F9.md at 8f93d71c81ee8b4308a17ad64f68d5d1f96e5194) applies:
    B^T A^-1 B <= rho² D,
    rho=kappa/(m+c+ell_*)<1,
    maximal correlation(adjacent full active slices)<=rho. (81.4)
For clarity, LC follows from conditional BL applied to grad_y V, the marginal Hessian W_yy=E V_yy-Cov(grad_y V), the covariance formula for grad_y E[f|y], and BL for the marginal; solve Var(E[f|Y])<=rho²/(1-rho²) E Var(f|Y). It requires convex supports and the pointwise matrix inequality on the whole support, not just minima. The constrained path remains Markov in its full active slices since the domains factor by time and the actual interaction is nearest-time. Compose the centered conditional operators (possibly changing marginals) to obtain maximal correlation at lag s <=rho^s. Applies to arbitrary L² functions of entire active slices, not just tangent-linear functions. No claim of a physical gap of P from this conditional calculation.

### 81c. Strong field with locally varying axes (actual sign-free alternative)

Choose r<=1/16, delta<=1/8, beta>=4, and require every spatial field projection (G_v^-1 H_v)_0>=beta. No common global transported section, no condition that tangent O=I, no bound on accumulated directional mismatch. On an actual ribbon or layer with spatial degree<=4 the elementary diagonal/off-diagonal bound alone gives
    Hess V_t/beta >= [1-H_r/beta-4(kappa-c)] I >= (1/2) I,
using c=31/32, kappa=256/255, H_r<=17/16. These are conservative and checked exactly. With m=1/2 and ell_*=1/4, (81.3) holds and rho<=3/5. Thus two-step conditional maximal correlation <=9/25, independent of width and beta. Fixed open endpoints must meet the preceding chart/time-bond condition.

The slowly rotating negative-path configuration of COL-80 (U_1(j)=exp(2pi i j/L), U_2=U_3=I, static) has h_sp=2beta and spatially local axis mismatch <=2pi/L. Choose frames centered on that actual field direction, endpoints compatible, and restrict spins to the indicated local caps. For sufficiently large L it lies in this conditional class. No globally compatible field direction is required. The conclusion is only for the actual **cap-restricted** law, not for the unrestricted conditional integral in COL-75. In particular no claim of eliminating negative terms in the original full matching expansion. This is the precise sign-free substitute on a controlled domain.

## COL-82 — nonlinear block means for the actual released layer

### 82a. Spatial block gap with affine mean labels

Use the actual active direction-three layer above, or the ribbon, and assume the spatial torus is tiled by disjoint boxes of side B>=2 in its one or two spatial dimensions. In the chosen local frames suppose ||R'_uv-I||<=delta_B for ALL spatial edges, and projected spatial fields are nonnegative (zero is allowed). For temporal bonds and fixed temporal endpoints require the same axis and cap compatibility with delta_B. Set
    beta>=2 B², r<=1/(32 B), delta_B=1/(64 B²).
In each time slice retain the exact tangent-coordinate block average (one vector per block), not all individual fluctuations, within the specified chart. A tangent direction satisfies sum_(v in block) xi_v=0. On a B-site path, the first nonzero free-end discrete Laplacian eigenvalue is 4 sin²(pi/(2B))>=4/B², by sine concavity on [0,pi/2]. Tensorization by orthogonal eigenvectors gives the same lower for a BxB square. Thus within-block edges alone give
    sum_(sp edges) |xi_u-xi_v|² >= (4/B²) sum_v |xi_v|².
Interblock flat edges only add nonnegative terms. This removes the mean modes, not the physics of their true distribution. It is exactly an affine mean constraint in a chosen chart, not a nonlinear gauge-covariant block-spin construction on the full lattice.

Use Rhat=I in (81.1), the true Haar Hessian and degree<=4. With the displayed parameters, a_r<=1/(64B²), a_r+b_r<=1/(32B²), H_r<=2. Therefore
    Hess V_t >= beta [4/B²-4(a_r+b_r)-H_r/beta] I
             >= (2 beta/B²) I.                       (82.1)
All bounds hold on the entire actual allowed chart/mean domain, for arbitrary permitted fields, not a perturbation of just a Gaussian stationary point. This includes a zero-field flat-frozen horizontal O(4) layer with compatible endpoints, provided its active spins are restricted to the small chart and block averages fixed. We do not claim the ordered unrestricted O(4) layer has uniformly fast raw modes.

### 82b. Relativistic time scale from the exact message recurrence

Use
    m=2/B², c=1-1/(64B²),
    kappa=1+1/(512B²), ell_*=1/(2B).
The c and kappa values are safe for the temporal edges. For B>=2,
    (c-ell_*)(m+c+ell_*)=c²-ell_*²+m(c-ell_*)
      >=1+(4/3-1/32-1/4)/B² >=kappa².
Here c-ell_*>=2/3 and kappa²<=1+1/(128B²). Also kappa(1+ell_*)<=m+c+ell_*. Thus (81.4) gives
    rho_B<= (1+1/(2B))^-1,
    maximal correlation at lag 2B <=1/2.                (82.2)
The last inequality is Bernoulli (1+1/(2B))^(2B)>=2. This proves a true s of order B conditional fluctuation separation on a NONLINEAR SU(2) subproblem, not merely the Gaussian control proposed in F8. All fixed endpoints, spatial transport and mean-label hypotheses are essential. The direct proof only covers B<=sqrt(beta/2) and an extremely small cap and transport tolerance. It does not reach B~a^-1, provide a cheap full gauge-covariant observation, or imply those hypotheses at the next RG scale. Chart centers and exact exterior may still carry a great deal of information. The group-blind mechanism (Poincare plus convexity) also applies to U(1)-type chart fluctuations, so this is a ultraviolet transfer improvement, not evidence of non-Abelian mass by itself.

## COL-83 — a discriminating conditional non-Abelian lower, exact original-source interface, and limitations

### 83a. Holonomy curvature can replace block mean pins on a concrete actual exterior

Consider the actual released direction-three layer with identical STATIC horizontal link connections on its two bounding layers: in direction one U=c_theta+s_theta i, in direction two V=c_theta+s_theta j (unit quaternions, c_theta²+s_theta²=1). All other links are frozen. Choose active chart center q=1 and time boundaries q=1. The spatial plaquettes reading the released vertical links have the exact action
    Re(U q_(x+e1) U^-1 q_x^-1)=q_x dot Ad(U) q_(x+e1),
and correspondingly for V. There is no additional spatial field. The transformed spatial transports are diag(1,O_1), diag(1,O_2) with O_i the three-dimensional adjoint rotations; temporal transport is identity. The relevant spatial tangent form is the covariant Laplacian, not the ordinary block Poincare form.

At each vertex choose the two square loops with steps (+1,+2,-1,-2) and (-1,-2,+1,+2). Their holonomies are H_+=UVU^-1V^-1 and H_-=U^-1 V^-1 U V. For each loop, transporting the four link covariant residuals to its basepoint telescopes:
    |(I-Ad H)xi_v|² <=4 sum_(e in loop)|xi_u-O_e xi_w|².
Under all translations the two loops enumerate each elementary square twice; each spatial edge appears exactly four times. Hence
    sum_sp |xi_u-O_e xi_w|²
       >= (1/16) sum_v xi_v^T L_hol xi_v,
    L_hol=sum_±(I-Ad H_±)^T(I-Ad H_±).                 (83.1)
No spatial mean restriction used. Direct quaternion multiplication gives equal real parts 1-2 s_theta^4 and imaginary parts
    h_+=(2 c_theta s_theta³,-2 c_theta s_theta³,2 c_theta² s_theta²),
    h_-=(-2 c_theta s_theta³,2 c_theta s_theta³,2 c_theta² s_theta²).
For a unit quaternion H with imaginary part h, (I-Ad H)^T(I-Ad H)=4(|h|² I-h h^T). Thus the exact smallest eigenvalue of L_hol/16 is
    lambda_hol=min(4 c_theta² s_theta^6, 2 c_theta^4 s_theta^4). (83.2)
One sees this also from the two-vector Gram: equal squared lengths N_h, largest eigenvalue of h_+h_+^T+h_-h_-^T is N_h+|h_+ dot h_-|. Whenever c_theta,s_theta are both nonzero, there is no common invariant tangent axis. This is an actual SU(2)-specific non-Abelian geometry input. For U(1) the aligned adjoint tangent transports are identity, every constant tangent field has zero energy and (83.2)'s strict positive lower without mean pins is impossible. It is not a proof that such an exterior is typical or that these frozen background rotations are slow physical states.

For example take U=(3+4i)/5, V=(3+4j)/5. The two holonomies have real numerator 113 and imaginary numerators (384,-384,288) and (-384,384,288), denominator 625. Formula (83.2) yields lambda_hol=41472/390625=0.10616832>1/10. On the actual restricted chart with r<=1/64, beta>=64, use delta=0 in (81.1) and H_r<=2. Then Hess V_t/beta >= 1/10-4[2r²+r²/(1-r²)]-2/beta >=1/16. No block average pin required for this particular conditional layer. With c=1-1/2048, kappa=4096/4095, ell_*=1/8, (81.3–4) give rho<=6/7 and lag five maximal correlation <=(6/7)^5<1/2. This is uniform in the spatial layer size and time thickness under exactly these frozen/chart hypotheses. It is a non-Abelian conditional fine-fluctuation bound, NOT a vacuum-subtracted all-sector lower for the original P.

The scale limitation is explicit: for small s_theta, lambda_hol~4 s_theta^6 whereas the frozen plaquette defect is 2 s_theta^4. If one picks defects of order beta^-1 in this *specific constant-connection example*, beta lambda_hol=O(beta^-1/2), so the above curvature proof cannot pay even the Haar Hessian cost. Do not assume this particular relation represents the full actual Wilson curvature distribution. To turn the mechanism into a physical lower one needs genuinely fluctuating, independent holonomy axes, a controlled covariant block metric (possibly coarse anchors), and an actual source-relative good-domain/retained-form bound. A common commuting field has zero lambda_hol. This is an explicit non-Abelian input distinct from Fable's generic LC, but still applies to suitable layers in five dimensions; the required four-dimensional marginality/physical scale is not supplied. The U(1) shadow of the transfer lemma itself remains valid.

### 83b. Genuine conditional source energy and the missing good-domain cost

A useful exact bridge: take on the true stationary Wilson path a reflection-symmetric finite slab observation sigma field F recording the frozen complement and endpoints, any chart choices needed, and block means in the active part. Define G in F to be the good event on which the conditional active law has exactly the preceding product-convex-domain structure with (82.2) or (81.4)/(83a) at the selected lag s. For example choose frames from the exterior first, and record the bit that all active variables lie in the chosen caps; on that bit the means have the stated affine disintegration. Include zero-probability labels only via a regular conditional law on its actual support. Chart schedule, G, and the full observation must be mapped to themselves by time reversal, exchanging the two selected source slices. No assumptions of source/exterior independence.

For real or complex invariant w let Jw=w(X_t) at one selected slice and Q_g w=1_G E[Jw|F] as a contraction into actual path L², with the original label weights. On G the full conditional covariance bound at lag s is <=1/2. Full-slice observables with retained variables fixed are functions of the active slice; the conditional mean difference contributes a nonnegative term. Consequently
    E[1_G |w(X_t)-w(X_(t+s))|²]
       >=(1/2) E[1_G (Var(w(X_t)|F)+Var(w(X_(t+s))|F))].
Reversal makes the two terms equal in expectation; the full stationary squared difference is 2<w,(I-P^s)w>. Therefore the exact original-law comparison is
    I-Q_g*Q_g <= 2(I-P^s)+J*1_(G^c)J.                (83.3)
This is a real conditional-energy bridge for the new original-law estimates. Crucially NO bound on the last source-square bad-domain term is proved here. COL-79's extreme weak-field connected event is different: its payment does not give a simultaneous small chart, bounded relative transport, all endpoint conditions, or covariant gap. Fable's ordered release-layer obstruction says one cannot simply remove zero-mode labels and use a raw-variable contraction. This observation retains their means in COL-82; the conditional non-Abelian alternative removes them only under its own actual frozen curvature hypothesis.

If in a future step a real estimate J*1_(G^c)J<=A(I-P)+epsilon I is proved, the same spectral absorption as COL-80 gives for 1<=2ell<=s
    I-(Q_g P^ell)*(Q_g P^ell)
       <= [2+4ell/s+A/(2ell)](I-P^s)+epsilon I.       (83.4)
Proof: multiply (83.3) by P^ell and use x^(2ell)(1-x)<=(1-x^s)/(2ell). With y=x^s and u=x^(2ell), the difference 1-u+2u(1-y)-2(1-y)=(1-u)(2y-1) is nonpositive for y<=1/2; above that use 1-y^(2ell/s)<=(4ell/s)(1-y). Thus constant approaches 2 if s->infty and A bounded, ell~sqrt(s), epsilon->0. This is a CONDITIONAL target for bad-label control, not a new bound on the omitted norm today.

F is generally not finite. At fixed cutoff it is generated by Borel exterior coordinates, actual means, and finitely or countably specified chart/event data, so one may choose increasing finite partitions F_n generating F, including G. Then Q_n=1_G E[J·|F_n] converges strongly to Q_g. Because actual finite-cutoff P is compact (continuous positive physical kernel with positive Perron weights), for ell>=1, ||(Q_n-Q_g)P^ell||->0 uniformly on the unit ball. Moreover the difference of the propagated Gram forms is the positive Gram of (Q_g-Q_n)P^ell by orthogonal projection nesting. A finite observation can therefore recover (83.4) up to any specified additive positive error AT EACH FIXED CUTOFF, if the antecedent is supplied. This avoids pretending exact continuous block means are finite labels; no uniform rank, finite partition scale, approximation rate or statistical budget is provided. No replacement of actual full gauge-invariant physical P by the conditional chart transfer. For a center-sector decomposition one must choose equivariant frames/labels/event or an explicit symmetry-respecting refinement; no automatic center claim for arbitrary chart choices.

## 4. Critical-path changes after Fable

Fable's FWA-4 is a genuine warning for COL-60–62: the particular whole-column lambda_col>=60/m fixed-physical-window scale balance fails even in its massive Gaussian control; Fable also reports an obstruction for the directly weighted variant. This does not disprove the original Wilson conditional sufficient comparison, but demotes that parameter route and demands a repaired gauge-invariant block criterion rather than constant optimization. Its sharp factor rho (rather than 2rho) in (69.1) is acknowledged and may be used with actual conditional angles; it does not remove the collective lower. Do not replace Birkhoff tanh(beta) by free-link I2/I1 uniformly over arbitrary unary weights: Fable's antipodal two-point control attains tanh(beta). The new convex-domain alternative deliberately restricts labels and explicitly exposes their unpaid cost. F7 hierarchical flow is a proposed positive control only (not Wilson RG), retained for future targeted calibration; we do not claim that the exact physical Schur energy equals a one-plaquette hierarchical coupling or import its numerical decrement.

F6 shadow record: COL-81–82 are fine fluctuation/log-concavity reductions also available in abelian models; (83.2) uses incompatible non-Abelian holonomies and has no positive constant-mode counterpart for U(1) adjoint transport. But it is conditional, not a group-wide lower and does not address the five-dimensional shadow. A generic proof tool is useful even if it also holds for U(1); a terminal mass-generating inequality must actually discriminate the physical regimes and geometry.

## 5. Verification

Final JS exact finite checker actually completed 1,284 rational/integer assertions: chart Hessian matrix bounds, Haar curvature, strong-field constants, block Poincare, message invariance and scalar Gaussian adjacent marginal covariance compared against full precision inverse, exact quaternion commutators, loop incidence and transported telescope, actual Wilson layer plaquette equality, covariant Gram and a finite good-label energy check. First draft reached a missing matrix-power helper in its last finite test and stopped; fixed before the completed run. Only final run counted. No new Wilson equilibrium simulation, no formal proof checker or Lean, no independent audit of COL-81–83. Actual original bad-domain weighting, physically growing block RG and uniform retained Schur lower are OPEN. No mass gap claimed.

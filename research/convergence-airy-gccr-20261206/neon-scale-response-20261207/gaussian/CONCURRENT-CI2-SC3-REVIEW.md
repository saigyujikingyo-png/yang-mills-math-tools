# Concurrent scoped review: ETD13 CI2 and SC3.3–3.4

Reviewer: /root/scale_local_gaussian. Date: 2026-12-07. Repository baseline inspected: c04b5db83c1d8f2bdf0c2735df1235d62ce7164c. This is a separate child-agent analytical review and an explicitly independent reconstruction; it is **not a new ETD cycle**, not external Fable review, and not replay of the original archived scripts.

Artifacts read:

- research/convergence-airy-gccr-20261206/ETD13-ROUTE-B-COARSE-MARKS.md, R2/CI2;
- ETD07-FIVE-TRIGGERS.md, R3/GR1 and R4/MT1;
- ETD07-CHECK-RECORD.md;
- scale-compact-work/SC3-RETURN.md, §§SC3.3–3.4;
- original Ueltschi text in scale-compact-work/ueltschi.txt, equations (1)–(4), Theorem 1.

## Decision A: SC3.3–3.4 passes the rooted-cluster factor audit

Ueltschi defines phi_n to INCLUDE the 1/n! factor. Equation (4) is

    1 + sum_(n>=2) n int |mu|^(n-1) |phi_n(root,...)| <= exp(a(root)).

With two species each of activity zeta dx, the total absolute root measure is 2 zeta A. For constant a=log2, integration over the root gives

    sum_(n>=2) n int |mu|^n |phi_n| <= 2 zeta A.

There is no missing 1/n or 2! factor. In the odd remainder n>=3, so

    E_odd <= (1/3) sum_(n>=2) n int |mu|^n |phi_n|
          <= (2/3) zeta A.

The hypothesis zeta B<=log2/2 is exactly zeta B exp(a)<=a. It applies to either sign of the common activity because Ueltschi's criterion uses total variation. The absolute convergent exponential expansion has real exponent at -zeta, so Z(-zeta)>0 in this verified domain. The cancellation in SC3.3 yields

    -log[Z(-zeta)/Z(zeta)] >= 4 zeta A - 2(2/3)zeta A
                           = (8/3) zeta A.

The resulting odd/even ratio is (1-b)/(1+b), giving tanh[(4/3)zeta A]. All displayed factors are correct. The bounds are uniform in area when B is uniform in area. Required restrictions remain real symmetric repulsive pair factors -1<=f<=0, finite-volume measure, and the stated integrability bound. Yang–Mills vortex interactions, determinant weights, charge constraints and normalized observable comparison have not been shown to satisfy them. No interacting Yang–Mills claim follows from this audit.

## Decision B: CI2 transfer construction and all four rational strip values independently reproduced

**PASS for the stated 16-by-16 reference transfer and finite anisotropic gate, conditional on the inherited GR1/MT1 Wilson-to-reference hypotheses.** The proof chain was checked below; no hidden isotropic or continuum conclusion is accepted.

### Period-two parallel bonds

For N0=N1=2 the transverse 2-by-2 slice has four vertices and eight distinct positive-direction bonds. Each pair of neighboring vertices has two parallel bonds; these are NOT merged into one J bond. The k twist changes one member of each direction-0 pair. Consequently at k=1 each such pair contributes exactly one satisfied bond, while the two direction-1 parallel pairs contribute 0,2 or4; the complete satisfied transverse count c_1(u) ranges over {2,4,6}. At k=0, c_0 ranges from0 to8. The reconstructed code retains all eight bonds.

Let m(u,v) count matching longitudinal spins among the four sites. The actual one-step Ising weight is

    exp[J(2 c_k(u)-8 + 2 m(u,v)-4)]
      = exp(-12J) x^(c_k(u)+m(u,v)), x=exp(2J).

For rational x=A/B, the integer matrix specified in CI2 is B^12 times x^(c+m); thus every trace gets the SAME positive normalization factor, independent of both twists. Keeping the transverse weight on the departure slice is valid: each slice occurs once in the cyclic product. A half-weight symmetric transfer is unnecessary.

Let C be global spin flip. Since c_k(-u)=c_k(u), T_k commutes with C. Tr(T_k^n C) connects the last slice to minus the initial one, exactly inserting the longitudinal antiperiodic twist. This keeps k and m separate. The two projected sums give the stated r_I.

### Inherited rank and transfer gates

GR1's conditional projective-spin construction produces signed binary couplings |a_e|<=J on this multigraph. In the positive active expansion, the unfrustrated rank law has weight proportional to Bernoulli activity times 2^(-rank C_B), where C includes both mark columns. Rank submodularity yields its FKG property. Signed compatibility is a decreasing indicator. Therefore every increasing detection event is dominated by the unfrustrated law, and increasing edge activities permits replacement by J. In the zero-sign reference, a forced m label is zero; the resulting detection probability is the projected Ising imbalance. This argument applies to parallel bonds as separate rows. It does not require generic signed partition ratios to be monotone.

MT1 requires the genuine center projectors to commute with the original kinetic transfer and the magnetic multiplication, and the projected + kernel to be pointwise positive. Under those stated Wilson hypotheses, the exact common even-path identity gives

    Tr T_-^N2 / Tr T_+^N2 = E_even product_i (K_-/K_+)(A_i,A_(i+1)).

The uniform absolute local envelope therefore gives b<=r_I^N2 without any independence assumption. The norm comparison follows from |T_-f|<=r_I T_+|f|. This is the charged sector of the reoriented finite transfer. It does not assert an all-source or neutral-sector mass gap. Arbitrary effective actions with multislab terms are outside these hypotheses until their projector/kernel structure is separately proved.

### Independent exact reconstruction

New script: ci2_reconstruct.py. It was written directly from the prose formulas; it is NOT any of the original ETD13 scripts with listed hashes. The independent script builds the 16-by-16 integer matrices and raises them by exact integer arithmetic. For x=3/2 and n=2 it separately enumerates all 2^8 spin configurations for each of the four (k,m) choices: 1024 direct terms. Exact partition sums agree with the transfer traces:

| k | m | integer partition sum |
|---:|---:|---:|
|0|0|1729011708866|
|0|1|1103962084416|
|1|0|1103962084416|
|1|1|767544201216|

The script also proves x>=exp(2J) using a rational positive Taylor sum plus a geometric tail bound. It calculates the rational r_I and compares r_I^n<1/40000 exactly. Decimal displays agree with the incoming manuscript:

| J | x | n=N2=N3 | r_I upper | b upper |
|---:|---:|---:|---:|---:|
|0.3|183/100|6|0.13544942976411042|0.000006175371456393334|
|0.5|68/25|16|0.4940082378393121|0.000012581923985996995|
|0.75|9/2|46|0.7939420170157169|0.00002456315617504595|
|1|15/2|130|0.9208288765269075|0.000022042502537318342|

The previous even n fails this sufficient estimate in all four cases, also checked exactly. This does not establish failure of actual Wilson at that previous n.

During independent code construction, an initial sanity assertion mistakenly listed c_1 values as {2,6}, omitting4. It failed immediately, was corrected to {2,4,6}, and all independent enumerations then passed. This was a reconstruction test correction, not evidence of an error in the incoming CI2 matrix or certificate.

## Original source code availability and claim boundary

The inspected tracked ETD13 contribution contains the proof text and original script/log hashes, but the original checks.py / marked_residual.py / refund.py bytes and ETD13_routeB_checks.zip are not present in the repository paths inspected. Thus those listed hash identities and the original run provenance were not verified. The independent reconstruction is newly available and reproduces the CI2 numbers; it does not retroactively replay or authenticate the missing archive. R1, R3, R4 and R5 script claims were not reviewed here.

The geometry remains N0=N1=2, N2=N3=n. This fixes the short cross section while increasing the other directions. The result is compatible with pure Ising/Z2 strip suppression and does not cross an isotropic thermodynamic transition. It provides no proof that a physical Wilson RG trajectory reaches such a coarse kernel, no transfer back to arbitrary mixed effective actions, no original-time full neutral spectral gap, and no continuum mass-gap closure.

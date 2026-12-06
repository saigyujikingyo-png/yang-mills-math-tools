# Concurrent ETD11 review: R4--R6 and the paid physical-block restriction

Reviewer: sibling agent affinity_source_attack, 2026-12-06.
Reviewed checkout HEAD: `403467411b6585fae37b682c702cdd14626f7e10`.
Target: `ETD11-LOCAL-REPAIR-TOPOLOGY.md`, published after baseline `77edb4232bcd94bec19a7022147ae99233cd4fc2`.
Companion: `etd11-actual-law-20261206/ACTUAL-LAW-INTEGRATION.md`.

This is an independent mathematical review/integration, **not a new ETD cycle**. R1--R3 and the inherited closed-surface count are explicit dependencies, reviewed on the separate DL line. This reviewer does not claim to have independently proved R1's reflection-positivity statement, rerun the other head's ZIP or code, performed Wilson Monte Carlo, invoked external Fable/Neon, or replayed Lean. The frozen AS1--AS3 packet is unchanged.

## Scope verdict

| Item | Verdict | Necessary scope |
|---|---|---|
| R4 conditional frustrated posterior/deletion | PASS, DEPENDENT ON R1--R3 | Original coordinate-H common law; q-good event and full allowed affine class retained |
| R5 full-q observation affinity obstruction | PASS, DEPENDENT ON R2 | Conditional fairness on the specified observed sigma-field; actual observation law |
| R6 reflected sewing and decoded observable | PASS WITH EXPLICIT COUPLING GUARD | Keep original endpoint/seam-allocation record in an extended coupling; distinguish its endpoint marginal from the canonical relocated torus slices |
| AS3 density restriction versus R4--R6 | COMPATIBLE | AS3 is source-uniform; R1--R6 are not automatically source-uniform |
| Conditioned R9 weighted moment budget | PASS, SAME-UN-TILTED-LAW ONLY | No conditional independence after G is needed |
| Full-q obstruction after AS3 restriction | PASS | Same observation Y; physical information must actually be integrated out |

No item here closes center-class balance, an arbitrary-source spectral margin, volume extension, or the continuum mass gap.

## 1. R4: the signed energy and simultaneous deletion are valid

Fix q, its lift-sign cochain z, and J_p=beta |w_p(q)|. In the original decomposition U=(-1)^sigma q the corrected-negative cochain is

  e=z+delta_1 sigma+t(h).

For each admissible e, the class of z+e determines h. The remaining edge-bit preimages form one coset of ker(delta_1); their number does not depend on e or h. Therefore the fixed-q posterior really has weights

  w_q(e)=exp(-2 sum_p J_p e_p),
  delta_2 e=delta_2 z, [z+e] in H.

The omitted exp(sum J) factor cancels only in this fixed-q posterior. It remains part of the actual q marginal. R4 keeps precisely this distinction.

The local-stochastic union estimate also follows without independence. For B=supp(r) union B_weak and S fixed, sum over assignments T subset S to the repair support and S\T to the weak faces. Cauchy--Schwarz gives

  Pr(S subset B)
   <=sum_T u^(|T|/2) p_weak^((|S|-|T|)/2)
   =(sqrt(u)+sqrt(p_weak))^|S|.

This uses the R3 support bound and R1 weak-face bound on the SAME original common law. The subsequent union bound for G^c uses the given connected closed-surface count and R2 label recovery. It is not a bound under every q or every endpoint tilt.

On the stated q-good event, every nontrivial connected closed component C of size A has at most A/6 faces in B. Off B, r_p=0 and J_p>beta/2. On B the worst signed contribution is -beta. Hence

  sum_(p in C) J_p(1-2r_p)
    >=(beta/2)(A-|B intersect C|)-beta|B intersect C|
    >=beta A/4.                                                (AR4.1)

For c=e+r, delete all connected components whose cohomology class is nonzero. This is not the same as deleting only components whose classes lie in H. Every retained component is individually trivial, so the resulting e' satisfies [z+e']=hhat. It is admissible because q-good includes hhat in H. On a deleted component c=1, hence e=1-r and e'=r. The exact ratio is

  w_q(e)/w_q(e')
   =exp[-2 sum_(deleted C) sum_(p in C)J_p(1-2r_p)]
   <=prod_C exp(-beta |C|/2).                                 (AR4.2)

The map e -> (e', unordered deleted collection) is injective: add the recorded deleted cochain back modulo two. Summing all collections overcounts the legal disjoint-component collections, so

  sum_(h!=hhat,h in H) Z_q(h)/Z_q(hhat)
   <=prod_C[1+exp(-beta |C|/2)]-1
   <=exp(S_beta)-1.

The resulting posterior bound 1-exp(-S_beta) is correct. Deleting only one nontrivial component can leave H, so the simultaneous operation is essential, not optional. Connected components, their trivial/nontrivial classes, and the original affine syndrome constraint must all remain in the statement.

This theorem concentrates the label conditional on a very informative microscopic q. It does not balance different decoded-q classes under the q marginal.

## 2. R5: observation informativeness creates a reverse-KL obstruction

Let s=(-1)^h23 and v(Y)=E_mu[s|Y]. If full q is measurable from Y, the decoded sign shat(q) is Y-measurable and

  E[(1-|v|)/2]<=Pr(shat!=s)<=eps_dec.

Consequently

  A_Y=E sqrt(1-v^2)
     =2E sqrt(e(Y)(1-e(Y)))<=2sqrt(eps_dec).                    (AR5.1)

The optimal fair-reference formula used in R5 can be verified directly. Write the actual observed joint law as mu_Y(dy)(1+s v(y))/2. A reference fair conditional on Y has observed law r(y)mu_Y(dy)/2. Its entropy is

  D(r mu_Y||mu_Y)+E_(r mu_Y)[-1/2 log(1-v^2)].

The infimum over r is -log A_Y, achieved, when finite, by density proportional to sqrt(1-v^2). Extra private variables cannot reduce this lower bound; the infimum is attained by retaining their actual conditional law given Y,s. If A_Y=0 the cost is infinite. This establishes the claimed divergence for the specified overconditioned family.

If a conditionally independent-layer representation truly exists on Y, then |v|<=exp(-2L) for L=sum_j exp(-|F_j|), because log|tanh(F/2)|<=-2exp(-|F|). Thus the stated bound on Pr(L>=L0) and divergence of every positive inverse moment follow. Neither independence nor this property is asserted for the original coarser LF1 skeleton. This restriction is essential.

## 3. R6: explicit extended sewing coupling resolves the endpoint ambiguity

The global reflected identity is valid, and its conditional form is valid on a precisely identified coupling. Use the following formulation in the integrated theorem.

Let Psi be the extended original reflected probability law containing

  (A_orig,B_orig,xi),
  two half-cylinder private fields,
  the two halves' center-allocation labels,
  the center-relocated full torus (U,h).

At fixed xi, its original endpoint marginal is proportional to

  K_(+,xi)(A_orig,B_orig)^2 dA_orig dB_orig.

If xi is mixed, use the actual original unnormalized reflected traces and the prescribed static prior; do not normalize each static transfer by its own Perron eigenvalue and then reuse the old mixture weights. The two half-cylinder allocations and interiors are independent given the original endpoints because their positive kernel product is the defining law.

Let s_i be each half's direction-3 allocation sign, s=s_1 s_2, and b_n=K_-/K_+. Symmetry of the two kernel halves and the actual sign allocation give

  E_Psi[s|A_orig,B_orig,xi]=b_n(A_orig,B_orig;xi)^2.              (AR6.1)

Move one center seam to the other by a center cochain. This leaves every SO(3) link unchanged and sends the two allocation labels to their sums. Equal allocation multiplicities give the original coordinate-H Wilson law mu as the (U,h) marginal of Psi. The inherited R1--R3 dyadic/RP geometry restriction still applies. Define shat=(-1)^hhat23(q(U)). Then

  E_Psi|s-shat|<=2eps_dec.

With F_orig=sigma(A_orig,B_orig,xi), conditional contraction yields the exact repaired version of R6:

  E_Psi |b_n^2-E_Psi[shat|F_orig]|<=2eps_dec,
  |E_Psi b_n^2-E_mu shat|<=2eps_dec.                            (AR6.2)

Every conditional sigma-field in this display is the original retained sewing record. It is not automatically the pair of raw time slices read from the relocated canonical torus. Thus writing E_mu[shat|A,B,xi] is safe only if mu has explicitly been augmented by the original record and those symbols retain their original meaning.

### Why the guard is substantive

Already on a two-state center-symmetric positive transfer matrix

  T=[[3,1],[1,3]], C swaps the states,
  K_+=T(I+C)/2=[[2,2],[2,2]],
  K_-=T(I-C)/2=[[1,-1],[-1,1]],

the original reflected allocation posterior has E(s|A_orig,B_orig)=1/4 at every pair. In the relocated torus, the raw slice posterior is +1/2 when B'=A and -1/2 when B'!=A. Its endpoint marginal is also different: 3/8 per equal pair and 1/8 per unequal pair, versus 1/4 per pair in the original reflected law. The integrated sign mean is still 1/4. This exact finite algebra example is not a Wilson counterexample; it demonstrates why the two conditional endpoint notations cannot be identified by sewing algebra alone.

### Full-q affinities on the reflected law

Retaining q_1,q_2, each from its own half, preserves the product law conditional on original endpoints. If p_i=E(s_i|F_orig,q_i), then the full posterior is p_1p_2. The relocated full q is recoverable from this record, so R5 applies to its actual law. Since sqrt(1-p_i^2)<=sqrt(1-(p_1p_2)^2), its averaged single-half affinity has the stated upper bound. Jensen then yields the reflected-endpoint-averaged optimal reverse-KL lower bound, with the original reflected endpoint distribution fixed.

This step is valid BEFORE any additional event that couples the halves. It does not assert that p_1p_2 remains the posterior after conditioning on AS3's whole-block density event.

For fixed xi, only the paid transfer eps_dec/Pr_mu(xi) follows from the pooled error unless an independent uniform estimate is provided. No thermal-row or arbitrary-source estimate follows by changing the name of the endpoint law.

## 4. Compatibility with AS3 and the actual-law integration

AS3 supplies a source-uniform high-probability density restriction inside a genuinely integrated fixed physical block, keeping both sector scalars. The concurrent R1--R4 results supply stronger geometric information on a narrower common law: the un-tilted coordinate-H torus mixture. These statements are compatible and neither contains the other.

Both allow a diverging number of microscopic errors while their fraction tends to zero. R3's microscopic connected-support claim is explicitly dependent on R1's all-set envelope; AS3 alone does not prove it. Conversely R1's reflection proof cannot simply be applied after inserting an arbitrary positive endpoint source H or conditioning on G.

The integrated inequality

  A >= mu(G) A_G >=(1-delta)A_G                                 (AR-I1)

is valid for the actual mixture affinity after any common nonnegative coarse integration. It uses z_s^G<=z_s and retains the full denominator. It requires neither independence nor a product representation. The warning in ACTUAL-LAW-INTEGRATION.md is correct: G may couple the old private layers; recompute z_s^G instead of reusing the old product of biases.

### 4a. A weighted-moment budget survives the paid restriction

Only on the SAME un-tilted common law mu, suppose R9 provides X>=0 and E_mu exp(X)<=exp(epsilon). Let m=mu(G)>=1-delta>0. Then

  E_(mu|G) exp(X)
   =1+E_mu[1_G(exp(X)-1)]/m
   <=1+(exp(epsilon)-1)/m
   <=exp(epsilon/m),                                           (AR-I2)
  E_(mu|G) X<=epsilon/m.

The last exponential inequality is convexity: exp(epsilon)<=1-m+m exp(epsilon/m). The mean bound uses E_mu X<=log E_mu exp(X)<=epsilon and X>=0.

For any genuine residual |R|<=X, upper and lower Jensen bounds give

  |log E_(mu|G) exp(R)|<=epsilon/(1-delta).

For nu_G=exp(R)(mu|G)/E_(mu|G)exp(R), this yields

  D(mu|G || nu_G)<=2epsilon/(1-delta),
  TV(mu|G,nu_G)<=sqrt(epsilon/(1-delta)).                        (AR-I3)

This pays conditioning without asserting any surviving private-layer independence. It must not be transferred to arbitrary source-tilted mu_H: the R1/R3/R9 local-stochastic input has not been established for mu_H. AS3's own source uniformity does not supply that missing geometric domination.

### 4b. High-probability density restriction cannot cure full-q overconditioning

If Y contains full q and R5 gives A_Y<=2sqrt(eps_dec), apply AR-I1 to the SAME observation Y and the actual restriction. Then

  A_(Y,G) <= A_Y/m <= 2sqrt(eps_dec)/(1-delta).                  (AR-I4)

Thus if eps_dec->0 and delta->0, the full-q affinity on the density-good law also tends to zero. A high-probability deletion cannot turn this overinformative skeleton into a uniformly fair one. A successful route must genuinely change the observation/integration scale or use a different fairness constraint, while retaining the actual common law and scalar factors.

This is a cross-packet consequence, not a new ETD cycle or a physical mass-gap result.

## 5. Review outcome and outstanding input

R4--R5 pass subject to their explicit R1--R3 and surface-count dependencies. R6 passes with the explicit extended-coupling guard (AR6.1)--(AR6.2). Its global identity and full-q obstruction remain useful; the repair prevents an accidental identification of distinct endpoint conditionals.

The new sharply stated task is to compare the repaired class weights AFTER actual physical-scale private integration. Neither microscopic recoverability, restriction to a density-good set, nor a scalar large-field cost alone proves that the resulting coarse observation loses enough class information. Sources outside the original reflected/common law and all remaining physical spectral/continuum gates still require separate estimates.

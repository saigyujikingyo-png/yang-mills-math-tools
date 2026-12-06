# CB-3A: mixed center actions, weighted witnesses, and an explicit dilution gate

2026-12-06. Conditional finite coarse-lattice theorem. The original Wilson
activity domination, 20-neighbor plaquette graph and 80-animal estimate are
inherited from PAIRED-WEYL-SEAMS.md, PW5, through the concurrent research
branch. This note independently checks that argument and extends it to
arbitrary common center-blind backgrounds and mixed center characters.
The weighted rooted-tree bound below also improves the conservative
plaquette count from 80 to a rational 60 gate.

No RG trajectory, Wilson Monte Carlo sample, physical percolation threshold,
or continuum mass gap is established. The theorem also applies to an
Abelian theory satisfying its assumptions. The missing non-Abelian input is
whether a certified exact coarse Wilson action enters its sufficient gate.

## 1. Exact coarse-action hypotheses, including every twist bit

Let q carry any positive finite reference measure nu_0(dq). Let x consist
of binary coarse-link signs and the three temporal twist bits. Let m be
the magnetic twist bit, averaged uniformly in the common reference.
Suppose the exact finite coarse law is

    weight(q,x,m)
      = nu_0(dq) exp[sum_alpha J_alpha(q)
                         (-1)^(d_alpha.x + m t_alpha)].

Here rows d_alpha and t_alpha are fixed binary data; J_alpha(q) is real
and may change sign. The measure nu_0 must be independent of ALL bits
(link signs, temporal twists and magnetic twist), not just independent
of link signs. All partition functions use one common normalization.

This covers a general finite binary Fourier expansion of the logarithm
of any strictly positive effective density. An integer-spin SU(2) Wilson
loop is center-blind; every half-integer-spin loop is center-sensitive.
Products or spin-network interactions must be classified by the parity
of their actual edge representations, rather than by the word
"fundamental". Several contributions with the same binary row can be
combined into one J_alpha(q), potentially improving its absolute bound.

A term with zero link row but t_alpha=1 is a pure twist interaction.
It cannot be absorbed into nu_0. For example, Z_0=2 and Z_1=1/2 gives
imbalance b=3/5 even if all link-sensitive terms are absent. Dropping
that twist-only term would falsely predict b=0.

## 2. Active domination survives arbitrary background and compatibility

Write j_alpha=|J_alpha| and choose z_alpha(q) in F2 so that
J_alpha=(-1)^z_alpha j_alpha. The exact one-factor expansion is

    exp[j_alpha (-1)^(z_alpha+d_alpha.x+m t_alpha)]
       = exp(-j_alpha)
           [1+(exp(2j_alpha)-1)
               1_{d_alpha.x+m t_alpha=z_alpha}].

Introduce one active bit B_alpha for each factor. Conditional on the
actual q,x,m drawn from the full common law, these bits are independent:

    Pr(B_alpha=1 | q,x,m)
       = (1-exp(-2j_alpha(q)))
           1_{d_alpha.x+m t_alpha=z_alpha(q)}.

If |J_alpha(q)|<=Jbar_alpha almost everywhere, put

    p_alpha=1-exp(-2Jbar_alpha).

Sample independent uniforms after sampling q,x,m. The same uniforms
couple the actual active set below an independent Bernoulli set with
parameters p_alpha. Consequently, for every increasing event E,

    Pr_ref(B in E) <= Pr_independent(p)(B in E),        (C3.1)

and in particular, for every finite interaction set S,

    Pr_ref(S subset B) <= product_(alpha in S) p_alpha. (C3.2)

No independence between plaquette holonomies, no convexity of nu_0,
and no weak adjoint coupling is needed. Integrating out the binary bits
produces the rank and compatibility weights, but cannot invalidate this
joint-law coupling. This is why a strongly coupled or even singular
center-blind background does not obstruct this CONDITIONAL theorem.

The magnetic label is forced by B exactly when
t_B is not in image D_B. Therefore the exact common-law representation
gives

    |b| <= Pr_ref(E_det),   b=E_ref[chi 1_{E_det}].     (C3.3)

The actual Wilson comparison additionally gives b>=0. That sign is
not automatic for every artificial mixed binary action.

## 3. Short loops require explicit filling and twist data

For each retained local interaction alpha, require a specified binary
plaquette 2-chain c_alpha on the coarse torus, such that

    edge part of d_alpha = boundary(c_alpha),
    temporal entries of d_alpha = <c_alpha,t_0i>,
    t_alpha = <c_alpha,t_23>.

A loop boundary alone does not determine these twist entries: adding a
nontrivial closed 2-cycle leaves the boundary unchanged and can change a
twist pairing. The exact blocked action must supply the appropriate data.
A noncontractible loop or a pure topological term is not silently treated
as a bounded-area local plaquette.

Let a_alpha=|support(c_alpha)|. Build the interaction adjacency graph by
joining distinct interactions whose NONZERO edge-boundary supports share
an edge. Do not add global edges merely because their temporal bit
columns overlap; those columns are handled by the witness constraint.
The cubical specialization below uses N_i>=2 in all four directions,
with the usual independent positive-direction link convention.

A detecting witness selects active rows whose total edge boundary
vanishes, temporal pairings vanish, and magnetic pairing is odd. Split
the selected interactions into connected components in this adjacency
graph. Each component has zero edge boundary: a boundary edge cannot
participate in two components. At least one component has odd magnetic
pairing. Its temporal pairing need not vanish; discarding that condition
only enlarges the event used in the upper bound.

For such a component S, the 2-chain sum_(alpha in S)c_alpha is closed
and pairs oddly with t_23. Cellular projection to the 23 torus sends
it to the full fundamental 2-cycle, so its support contains at least

    A=N_2 N_3

faces. Cancellations can only decrease support, hence

    sum_(alpha in S) a_alpha >= A.                    (C3.4)

For plaquette-only actions, a_alpha=1, and the ordinary face adjacency
degree is at most 4(2d-3)=20 in d=4. Length-two periodic positive links
are distinct parallel bonds; no inverse-link identification is made.
At length two the actual degree may be smaller, which only improves
the conservative bound.

## 4. A weighted connected-set lemma with a rational sufficient test

Let G be any finite simple adjacency graph with nonnegative vertex
weights v_alpha. Define

    W_alpha=sum_(S connected, alpha in S) product_(beta in S)v_beta.

If nonnegative h_alpha satisfy

    sum_(beta adjacent alpha) v_beta exp(h_beta) <= h_alpha,

then

    W_alpha <= v_alpha exp(h_alpha).                  (C3.5)

Proof. Assign a canonical rooted spanning tree to each connected set.
Each child occupies a distinct neighbor port of its parent. The recursive
tree majorant is

    F_alpha^(0)=v_alpha,
    F_alpha^(n+1)=v_alpha product_(beta adjacent alpha)(1+F_beta^(n)).

It allows labels to recur on other branches or deeper generations, so
it overcounts the canonical trees of distinct connected sets. Different
connected sets still have different vertex-label supports. Every finite
connected set appears by a sufficiently large depth. The majorants are
nondecreasing. With T_alpha=v_alpha exp(h_alpha),

    v_alpha product_(beta adjacent alpha)(1+T_beta)
      <=v_alpha exp(sum T_beta)<=T_alpha.

Induction and monotone limits prove (C3.5). No unordered-tree factorial
or independence claim is being assumed.
For a graph with M vertices it is already enough to use depth M-1,
because each canonical spanning tree has at most that height. Thus no
separate convergence assumption on an infinite tree construction is needed.

An especially convenient entirely rational hypothesis is

    sum_(beta adjacent alpha) v_beta <= 1/3.

Take h_alpha=log 2. Since log 2>2/3, the hypothesis implies
sum 2v_beta<=2/3<log 2. Thus

    W_alpha <= 2v_alpha.                              (C3.6)

The inequality log 2>2/3 follows, for example, by integrating
2/(1-s^2)>2 from 0 to 1/3. The finite graph controls in the accompanying
script check the sums directly with Fraction arithmetic.
Alternatively, a fully rational exponential-series bound gives
exp(2/3)<=1+2/3+(2/9)/(1-2/9)=41/21<2; this directly verifies the
supersolution T=2v under the same neighbor-sum criterion.

## 5. Explicit mixed-action CB-3A

Choose Q>1 and set

    v_alpha=p_alpha Q^(a_alpha).

If, for every interaction alpha,

    sum_(beta adjacent alpha) p_beta Q^(a_beta) <=1/3, (C3.7)

then (C3.2), (C3.4), union bound and (C3.6) give

    |b| <= Pr_ref(E_det)
         <= 2 Q^(-A) sum_alpha p_alpha Q^(a_alpha).   (C3.8)

Indeed every detected configuration contains a connected odd component
with total filling area at least A. Its inclusion probability is bounded
by product p_alpha <= Q^(-A) product v_alpha. Summing all connected
sets and then rooting them overcounts, and (C3.6) bounds that rooted sum.
The right side may always be intersected with the trivial bound 1.

For uniformly bounded filling area a_alpha<=s, graph degree<=Delta and
activity p_alpha<=p, the sufficient condition is

    3 Delta p Q^s <=1,

and the area exponent in lattice units is kappa=log Q>0. At physical
coarse spacing ell this becomes kappa/ell^2 multiplying the physical
23 area, with the explicitly retained volume prefactor. The geometry
must control that prefactor; one cannot send transverse dimensions to
infinity independently of the measured area.

The optional sharper real-valued criterion takes h_alpha=1 and requires
sup_alpha sum_neighbor p_beta exp(kappa a_beta)<=1/e. It is not needed
for the rational certificates reported here.

### Plaquette-only specialization and improvement over PW5

With Np plaquettes, Delta=20, a_alpha=1 and p=1-exp(-2 beta_eff),
the sufficient range is

    p<1/60,
    beta_eff < -(1/2) log(59/60).

This is a conservative SUFFICIENT dilution threshold, not a computed
critical coupling or evidence that the exact RG action has reached it.
Choose Q=1/(60p)>1. Equation (C3.8) becomes

    b <= 2 Np p (60p)^(A-1).                          (C3.9)

At p=0 the active set is empty and b=0 directly; the choice of Q is
only needed for p>0.

For rational beta, the valid p<=2 beta replacement gives the fully
rational gate 120 beta<1 and Q=1/(120 beta). The previously published
80-animal result remains valid; (C3.9) is a counting improvement, not
a new confinement mechanism.

On the actual Wilson geometry (N0,N1,N2,N3)=(8,4,4,4), Np=3072, A=16:

| beta | new rigorous b upper | p_odd upper | b<=1/40000 |
|---:|---:|---:|:---:|
| 1/1000 | 1.893214811086e-13 | 1.893214811085e-13 | yes |
| 1/500 | 1.240737258593e-8 | 1.240737243199e-8 | yes |
| 1/400 | 4.4079842304e-7 | 4.407982287369e-7 | yes |
| 1/320 | 1.566030587128e-5 | 1.566006062994e-5 | yes |
| 1/300 | 4.398046511104e-5 | 4.397853091480e-5 | no |

Here p_odd<=B/(1+B), and the rational target 1/40000 is slightly stricter
than the illustrative Neon bias budget. Exact fractions, rounded upper
displays and all acceptance decisions are in the JSON. At beta=1/400
PW5's prior 80-count bound was 2.74877906944e-5; the new count pays that
same finite point. No interacting neutral-purity or physical-gap conclusion
is included in this single projected magnetic ratio estimate.

## 6. Long interactions: an honest residual budget

Partition the exact interaction family into a geometrically controlled
short set I_s and a tail I_l. A detection with no tail interaction active
is covered by (C3.8) on I_s. Therefore

    Pr(E_det) <= 2 Q^(-A) sum_(alpha in I_s)p_alpha Q^(a_alpha)
                   + sum_(alpha in I_l)p_alpha.        (C3.10)

The last term uses only union bound and (C3.2); it may be expensive.
A summable tail or finite truncation with a certified bound is needed.
Absolute exponential decay with loop length does not automatically pay
this volume sum or a filling-area weight: filling area can scale
quadratically in length, and wrapping/topological terms can carry the
entire magnetic pairing in one interaction.

An alternative is to include sufficiently many interactions in the
weighted criterion (C3.7). In either case all twist-sensitive terms
remain visible. The companion `RG-INTERFACE-AND-LIMITS.md` transfers the resulting
partition RATIO with an explicit relative error; an extensive absolute
action bound is not automatically such an error certificate.

## 7. What arbitrary adjoint terms do and do not change

The theorem is uniform in an arbitrary positive common background nu_0.
Thus an adjoint-driven phase transition does not invalidate the theorem
once all center activities satisfy its uniform smallness hypothesis.
It can invalidate a proposed argument that the exact coarse action
actually satisfies that hypothesis, and can alter every practical
activity estimate. A statement that beta_eff is merely "O(1)" is far
short of (C3.7).

No group-blind strong-coupling criterion can by itself be the promised
U(1) exclusion. U(1) admits the same binary active expansion and will
also obey this bound if its full center-sensitive coarse activities
are sufficiently dilute. The non-Abelian input must be a proved,
law-specific RG statement with all background and tail costs retained.

## 8. The bare-scale saturation assertion needs more than one-face density

Neon's one-loop power is consistent with the standard SU(2) Wilson
normalization beta=4/g0^2. With b0=11/(24 pi^2),

    beta(a) ~ [11/(3 pi^2)] log(1/(a Lambda)),
    exp(-2 beta(a)) ~ (a Lambda)^[22/(3 pi^2)],

up to higher-loop logarithmic factors. The primary beta-function and
asymptotic scale formulas are in Christou et al., hep-lat/9801007,
Eq. (5), (7), and Engels/Karsch/Redlich, hep-lat/9408009, section 2.

But a vanishing one-face inactive marginal does not prove that a
homological detecting surface survives with probability tending to one.
An exact correlated countercontrol is obtained by choosing a 23 base
plaquette location uniformly and deleting the entire dual stack above it.
Each 23 face is inactive with probability 1/(N2 N3), tending to zero,
yet projection to the 23 torus proves E_det is false in every sample.
This is a counterexample to the inference from marginals, not a claimed
Wilson configuration law. The accompanying script verifies every
translated stack by GF(2) ranks at L=2,3,4.

Nor may the classical smooth-field estimate 1-|w_p|=O(a^4) be applied
without qualification to unflowed quantum Wilson plaquettes. A smooth
coarse vortex profile does not remove its ultraviolet fluctuations.
Fixed finite lattice beta->infinity, fixed physical finite box under
refinement, and increasing physical volume are separate limits.

## 9. Actual checks and source scope

mixed_center_peierls_checks.py was run with exact Fraction/GF(2) arithmetic:

- 16 mixed-background binary actions, with 3 arbitrary positive background
  weights each; 512 joint-inclusion bounds and 16 exact bias/detection
  comparisons passed.
- 96 finite adjacency graphs; 3,818 connected sets enumerated and
  432 weighted rooted-sum bounds checked.
- All translated deleted stacks at L=2,3,4 destroy detection while their
  one-face inactive marginal decreases.
- Five actual finite Wilson analytic gates evaluated by exact fractions;
  four pass b<=1/40000, one fails the sufficient estimate.

These checks calibrate the algebra and stated certificate. They are not
samples of a four-dimensional Wilson ensemble or measurements of an
effective coupling. Primary source URLs:

- https://arxiv.org/pdf/hep-lat/9801007
- https://arxiv.org/pdf/hep-lat/9408009

Only their perturbative normalization and asymptotic-scaling formulas
are used. The finite active-law, witness and weighted-tree arguments
above are proved here.

## 10. Concurrent sharper plaquette result adopted at integration

The research branch subsequently supplied CB3A-WEIGHTED-TOPOLOGY.md at
a90178f4f0c8e61969ac3c2705c93301f82f6607. Its critical nonbacktracking
tree count and rooting only on the magnetic twist stack sharpen the
plaquette specialization of this note. With

    z_*=18^18/19^19, v_*=19/18^2, 0<p<z_*,

the resulting bound is

    |b|<=N0*N1*v_* (p/z_*)^(N2*N3).

CONCURRENT-CB3A-REVIEW.md independently checks this proof, including
the finite-depth argument at the critical tree point. The rational
60-count estimate remains correct but is not the tightest current
plaquette certificate. The sharper ordinary 4^3 x 8 calibration passes
at beta=49/10000 using p<=2 beta and target b<=1/40000.

That contribution also gives a useful mixed-action local edge criterion.
For filling supports F_r of size s_r, put
X_r=p_r exp[(kappa+alpha)s_r]. If every lattice edge obeys
sum_(r whose filling touches e) X_r<=alpha/4, then

    |b|<= (N0*N1*alpha/4) exp[-kappa N2*N3].

Here "touches" uses all edges of all filling faces, not just the
uncancelled algebraic boundary. This graph is generally larger than
the boundary-support graph used in sections 3--5. Both criteria are
valid with their respective definitions; their degrees and budgets
must not be mixed. All real-RG and group-independence qualifications
above remain unchanged.

Independent internal review of sections 3--5 checked the canonical
neighbor-port tree injection, the rational 60 gate, chain projection and
short-period parallel-link convention. No substantive gap was found.
This is an internal analytic review, not external peer review or a
formalized theorem.

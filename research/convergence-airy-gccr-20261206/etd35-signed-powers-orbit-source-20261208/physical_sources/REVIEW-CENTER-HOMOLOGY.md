# Scoped review of ETD35 CF

Reviewer role: physical_sources sibling agent, 2026-12-08.
Reviewed file: ../root/CENTER-HOMOLOGY.md as read during this turn.
Status: **no blocking issue found in the listed derivations**.
Count: zero research events; this is a scoped same-team review.

## Checked

1. **Affine posterior and complementary cocycle.** Let D_A be the restriction
   of the link coboundary matrix to active faces. A target-detecting closed
   active chain is c with c D_A=0 and c t_A=1. Its absence is equivalent over
   F2 to t_A lying in im D_A, by row/column orthogonality. Thus an a exists
   with da=t on A precisely on the free event. Gamma=t+da is closed,
   cohomologous to t and supported on inactive faces. The exact posterior
   is forced on the detected event and fair otherwise. Consistency makes
   the forced sign independent of the chosen detecting chain.

2. **Component closure.** Use adjacency of primal faces sharing a primal
   three-cube. All occupied faces of one cube lie in the same component.
   Consequently d gamma=0 at that cube also holds for each component
   separately; no cancellation across distinct components has been assumed.
   This adjacency choice is essential.

3. **Target-specific complementary area.** The pairing of a closed
   cochain component with a coordinate 23 torus is independent of the fixed
   transverse coordinates x0,x1 because those tori are homologous. At least
   one component has odd such pairing, since the full gamma has the target
   class. Each of the N0 N1 disjoint planes then contains an occupied 23 face.
   Thus that component has at least N0 N1 faces. This is the cochain bound,
   complementary to the N2 N3 chain bound in PS1; the two areas have not
   been interchanged.

4. **Degree and counting.** In dimension four a face lies in four cubes:
   two choices of transverse direction and two sides. Each cube supplies
   at most five other faces, giving degree at most 20. A connected rooted
   n-face set admits a rooted ordered spanning tree; fewer than 4^(n-1)
   ordered tree shapes and 20^(n-1) choices of neighbor at the edges give
   the deliberately loose 80^(n-1) bound. Summing over 6V roots and n at
   least N0 N1 gives CF.7 from the joint fixed-set inactive estimate.
   Overcounting is harmless.

5. **Joint inactive probability.** Conditional on the actual original
   links and labels, an unsatisfied plaquette is inactive with probability
   one and a satisfied one with probability exp(-2 beta |W|), so the
   combined formula exp(-2 beta max(W,0)) is correct. For c=1/49152<=2,
   this is at most exp(-c beta W), including negative W. Multiplication
   over a fixed set, followed by the stated actual moment bound, yields
   q_beta=exp(-beta/49152) M^(1/1536). This argument needs no FKG or
   independence after exterior integration.

6. **Complete source matrices.** On the forced event s=Phi pointwise for
   every compatible original state. Off it Phi=0. For every complex source
   combination F, the remainder is E[1_free s |F|²], bounded between
   plus and minus E[1_free |F|²]. This proves the complete Hermitian
   matrix inequality with all interference terms intact. The pointwise
   density price R then yields the advertised R epsilon B bound.
   Arbitrary nonlinear L2 messages have not been assigned a finite R.

7. **Sampler scope.** At stationarity and conditional on (q,k,A), old and
   resampled target bits are independent uniform bits on the free event,
   and the same forced bit on its complement. Hence flip probability is
   P(free)/2 and the tested signed-label Dirichlet form is P(free).
   The Rayleigh bound follows for the stated center update and for its
   mixtures with label-preserving reversible updates. It is an algorithmic
   gap bound, not a physical-transfer gap.

## Explicit limits of review

The ETD30B R2.12 moment theorem is taken **as the exact stated inherited
input** at the named proof commit. I have checked the transformation of that
input into CF.6, but have not independently audited the site-reflection proof
or its M constant in this review. The dyadic periods, isotropy, no source,
and coordinate-subgroup prior restrictions must remain attached to CF.6–CF.7.

The original SU2 center factorization and finite rank calculation are
consistent, and are correctly marked inherited. No ferromagnetic domination
or positivity of the forced sign is used. A high forcing probability supplies
no lower bound on absolute class bias; the signed matrix remains an open
nonperturbative task.

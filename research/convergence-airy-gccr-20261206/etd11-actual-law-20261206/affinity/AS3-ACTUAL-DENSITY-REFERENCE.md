# AS3 — A source-uniform physical-block density reference with an explicit vanishing scalar price

Base 77edb4232bcd94bec19a7022147ae99233cd4fc2; 2026-12-06.
Status PROVED-DRAFT. This is an actual original-Wilson local-exception estimate, not a physical affinity or mass-gap bound.

## Trigger and source return

AS2 forbids an affordable reference requiring zero microscopic sign monopoles. The new attempt allows a diverging number of sparse exceptions but caps their density. The concrete obstacle is that ETD10 R2 uses a periodic thermal trace and translation invariance, so it does not supply the needed arbitrary-boundary or source-uniform statement.

After recording AS3-TRIGGER.json, inspected Chatterjee, The leading term of the Yang–Mills free energy, arXiv:1602.01222v6, Sections 7–8, including Theorem 7.1's small-ball proof and Theorem 8.1's exponential-action estimate (PDF pp.17–19). Its U(N) free-box theorem is not imported as an SU(2) arbitrary-boundary theorem. The return is the following direct derivation with the boundary and twist prices retained. This is a new application of a previously used source mechanism, not a claim that the source was newly discovered.

## 1. Exact finite geometry and law

Inside the original four-dimensional Wilson path/bridge, take an embedded non-wrapping rectangular vertex block

  V=product_(mu=0)^3 {0,...,n_mu-1},  n_mu>=2.

Every edge with both endpoints in V is free. All other links, actual endpoint fields, and all retained labels are fixed. The block is separated from any identification that would repeat a link in a plaquette. Let E be the number of free edges, P the number of plaquettes whose four edges are free, and P_b the number of plaquettes having at least one free edge and at least one nonfree edge. An elementary count gives

  E=sum_mu (n_mu-1) product_(rho!=mu) n_rho,
  P=sum_(mu<nu) (n_mu-1)(n_nu-1) product_(rho!=mu,nu) n_rho,
  P_b=2 sum_(mu<nu) (n_mu+n_nu-2) product_(rho!=mu,nu) n_rho.       (AS3.1)

For n_mu=n these are 4(n-1)n^3, 6(n-1)^2 n^2, 24(n-1)n^2, and P_b/P=4/(n-1).

Keep the original central plaquette signs eta_p. Let T be the number of negative signs on the P internal plaquettes, in the actual fixed representation of the twist stacks. For the sector/label family to be compared choose an explicit uniform bound T<=T_*. No assertion is made that an arbitrary dense sign field has a small T_*. Canonical finitely many physical twist sheets give T_*=O(a^-2) in a fixed physical four-block. If a representation has more sheets, its actual count must be retained.

Drop only exterior-only action constants, which cancel from the conditional probability. The conditional deficit action and normalized-Haar partition are exactly

  S(U|partial,eta)=sum_(p touching a free edge) [1-eta_p w_p(U)],
  Z_partial(eta)=int exp(-beta S) product_(e free) dU_e,
  nu_(partial,eta)(dU)=exp(-beta S)dU/Z_partial(eta),

with w_p=Re Tr U_p/2 and beta>=1. In particular, S includes every cross-boundary plaquette having a free edge. Only plaquettes with no free edge have been removed as conditional constants. If their actual sector-dependent factor is c_+(partial) or c_-(partial), it remains multiplying the corresponding conditional partition in Z_+ or Z_-; it is not equated, discarded, or replaced by one. S>=0 and every individual deficit is at most 2.

## 2. Uniform conditional partition bound, including boundary cost

Restrict each free SU(2) link to the geodesic ball of radius r=beta^-1/2 about I only for a LOWER BOUND on Z. It does not replace the probability law. Normalized S^3 Haar gives

  Haar(B(I,r))=(2/pi) int_0^r sin^2(theta)dtheta
               >= r^3/(6pi), 0<r<=1,

using sin(theta)>=theta/2. For each untwisted internal plaquette, bi-invariance and the product triangle inequality give angle(U_p,I)<=4r, and hence beta(1-w_p)<=8. Each boundary-touching or twisted internal plaquette is bounded crudely by 2beta, with no hypothesis on the frozen links. Consequently

  Z_partial(eta)>=exp(-C),
  C=2beta(P_b+T_*)+8P+E[log(6pi)+(3/2)log beta].                  (AS3.2)

Replacing 8P by 8(P-T) gives a slightly better label-specific price, but (AS3.2) is deliberately common to all compared sectors. No boundary flatness, gauge fixing, independence, stationarity or translation symmetry is used.

Two immediate ACTUAL-law consequences are

  E[S|partial,eta] <= C/beta,
  Pr(beta S>=C+t | partial,eta) <= exp(-t),  t>0.                (AS3.3)

For the first, log Z is convex in beta, log Z(0)=0, and its derivative is -E S. Its derivative at beta is at least the secant slope log Z(beta)/beta. For the second, the exact exponential moment is E exp(beta S)=1/Z<=exp C; apply Markov. The parameter-dependent comparison radius does not enter the derivative, because the derivative is of the exact Z and (AS3.2) is only substituted afterwards.

## 3. The SAME density event in both physical center sectors

Fix epsilon in (0,1), and count rough internal plaquettes by

  N_epsilon(U)=#{p internal: 1-|w_p(U)|>=epsilon}.

This count is center-cochain invariant and does not depend on which central twist signs are assigned to the action. Since 1-|w_p|<=1-eta_p w_p for either sign,

  epsilon N_epsilon <= S.

Define one common event for all retained labels and both center sectors,

  G_t={N_epsilon/P <= delta_t},
  delta_t=(C+t)/(beta epsilon P).                               (AS3.4)

Then nu_(partial,eta)(G_t)>=1-exp(-t), uniformly in every frozen boundary and label with T<=T_*.

Let Z_+,Z_- be two actual sector weights whose free block integrations have this form, including any positive source/exterior weights and the actual scalar prefactors. Let Z_+^G,Z_-^G be the SAME integrals with 1_(G_t) inserted. The uniform conditional result survives integration over the true exterior and every retained label. It gives, separately,

  (1-exp(-t))Z_+ <= Z_+^G <= Z_+,
  (1-exp(-t))Z_- <= Z_-^G <= Z_-.

Therefore the full relative sector scalar is paid:

  |log(Z_+^G/Z_-^G)-log(Z_+/Z_-)|
       <= -log(1-exp(-t)).                                    (AS3.5)

There is no factor of two: both log retention fractions belong to the same interval [log(1-exp(-t)),0]. The proof requires the same source weighting and conditioning for the two integrals being compared. A source that explicitly depends on the selected free block interior is not covered by this uniform-exterior argument.

For any actual positive endpoint/exterior source H with finite nonzero normalization, let nu_H denote its normalized original joint law. Its density-conditioned reference is nu_H^G=nu_H(.|G_t), and exactly

  D(nu_H^G||nu_H)=-log nu_H(G_t)
                  <=-log(1-exp(-t)),
  TV(nu_H^G,nu_H)=nu_H(G_t^c)<=exp(-t).                         (AS3.6)

This retains the actual law within the event, rather than inserting a proxy density. It includes arbitrary endpoint dependence, even sources concentrating on rare endpoint regions, because (AS3.3) was proved before averaging those endpoints.

For later use, there is also a precise normalized-sector overlap transfer. Let p_+,p_- denote two probability laws on the SAME full block configuration space, both with q_+=p_+(G_t), q_-=p_-(G_t)>=1-exp(-t). Let H,H_G,H_bad be their Hellinger affinities before conditioning, conditioned on G_t, and conditioned on its complement. The disjoint-support decomposition is exact:

  H=sqrt(q_+ q_-) H_G + sqrt((1-q_+)(1-q_-)) H_bad.

With delta=exp(-t), it follows that

  H>=(1-delta)H_G,  |H-H_G|<=delta.                            (AS3.8)

Zero-mass complement terms are interpreted as zero. This H compares two separately normalized full sector laws. It is NOT automatically CA2's mixture-normalized skeleton affinity A; the mixture normalization factor and any marginalization must still be accounted for. No lower bound on H_G is proved here.

## 4. Physical refinement and the honest geometry restriction

Take fixed positive physical side lengths, n_mu~L_mu/a, and beta(a)->infinity. Then P~a^-4, E/P=O(1), P_b/P=O(a), and canonical finite twist-stack count satisfies T_*/P=O(a^2). Choose t=beta. Equations (AS3.4)–(AS3.6) give

  delta_beta = O_epsilon(a)+O_epsilon(a^2)
             +O_epsilon(log beta/beta)+1/(epsilon P) ->0,
  kappa_beta=-log(1-exp(-beta)) ->0.                           (AS3.7)

No specified running-coupling expansion is needed for these two limits; the usual logarithmic refinement is one allowed choice. The allowed count delta_beta P still diverges along logarithmic refinement, although its fraction vanishes. This is compatible with AS2's diverging raw-defect count and vanishing probability of zero defects.

A one-lattice-spacing thin layer does NOT satisfy P_b/P->0. The theorem therefore does not silently provide a cheap reference on every microscopic LF1 fiber. To use it in a physical block, those interior variables must actually be integrated, with all endpoint and scalar factors kept. This is precisely the physical coarse integration that AS1 distinguished from merely deleting gauge redundancy.

If finitely many disjoint physical blocks are retained, a union bound controls all their density events; the number of blocks and the resulting sum of exp(-t) costs must be stated. No uniform infinite-volume statement is supplied by a single-block estimate.

## 5. What this pays and what it does not

Paid: arbitrary-boundary local exception density under the actual Wilson law; arbitrary positive endpoint source weighting; a common-event retained-sector log-ratio error; its exact relative-entropy normalization cost. The scalar cost tends to zero while permitting the microscopic defects that MON forces.

Unpaid: where rough faces lie, their connected components, noncontractible sheets, decoder success, marked dressed response, and center likelihood-ratio variation inside G_t. A vanishing face fraction can contain a winding sheet of area O(a^-2). Neither (AS3.3) nor (AS3.5) supplies a lower bound on the physical center affinity or the non-Abelian class balance. The construction has a U(1) analogue, so it is not presented as the non-Abelian infrared input.

This is a useful actual-law domain reduction with a paid error, not an equivalent restatement of the main entropy criterion and not its closure.

## Primary source and independent return

https://arxiv.org/pdf/1602.01222, Chatterjee, v6, Sections 7–8; retrieved PDF refs turn754187122view0 and turn698746738view0/1. Read Theorem 7.1 proof and Theorem 8.1, PDF pp.17–19. The source's weak-coupling/free-box statements are not claimed to prove the conditional theorem above; the boundary count, retained twist price, arbitrary-source transfer, and same-event log-ratio bound are derived here.

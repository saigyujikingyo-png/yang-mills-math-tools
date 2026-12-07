# Independent internal scoped review of root CL3

2026-12-07. Reviewer: `/root/heat_source_round`, a separate sibling workstream. **Zero new ETD cycles.** This is an internal analytical review, not Fable, external expert review or Lean replay.

Artifact read: `/workspace/scratch/1b8bce5f82c8/heat-clock-round/CL3-CLOCK-AFFINITY-LEDGER.md` (snapshot hash below). Scope: all displayed posterior, Hellinger, TV, MAP and reverse-KL formulas; same-common-source sewing, label/source guards. I did not re-prove the upstream Hartman–Watson representation or ETD17 radial monotonicity here. Those are explicitly inherited inputs.

## Verdict

**PASS within the stated finite-law scope.** The three facts that can be confused—forgetting an initial distribution, preserving MAP error, and preserving a class-mass/affinity budget—are correctly separated. No physical overlap or mass gap is claimed.

1. Starting from pi_±=(1±B)/(1±m) nu_ev, direct square-root multiplication gives CL3a exactly. The lower bound follows from sqrt(1-B^2)>=1-B and (1-m)/sqrt(1-m^2)=exp[-atanh(m)]=exp(-beta w). Concavity gives the upper bound. The strong-concavity variance correction follows because f''<=-1 on [0,1); endpoint cases follow by approximation. The TV convention is half the L1 distance; CL3's formula has the correct factor.
2. For the isolated binary experiment, P(s,dt)=(1+sB)nu_ev(dt)/2. If B>=0, observing T cannot reverse the MAP sign. Its error remains (1-m)/2. This says nothing about relative entropy or balanced-source spectral contraction.
3. For the fair-conditional comparison Q(s,dt)=q(dt)/2, expansion gives D(Q||P)=D(q||nu_ev)-E_q log sqrt(1-B^2). Gibbs minimization therefore yields -log E_ev sqrt(1-B^2). Subtracting the fair-marginal cost -log sqrt(1-m^2) leaves exactly -log a. This is reverse KL, with the stated optimization constraint; it is not a mutual-information identity.
4. At fixed original U and source W(U), the augmented conditional clock law factorizes face by face. The square-root overlap factors into the original normalized overlap density times the product of a_beta over flipped faces. Normalizers remain exactly the original Wilson normalizers. Integrating U gives CL3d, with no need for an untilted chessboard input. Common nonnegative source weights may vanish; disintegration is understood on positive-density support. Label-dependent sources require their own square-root product, as stated.
5. Exposing clocks decreases Hellinger affinity. The supplied lower bound is only a finite worst-case guarantee. Its beta times sheet-area growth is not a proof that the true loss diverges. Root explicitly retains this scope guard.

## Small terminology clarification (nonblocking)

The sentence describing a decrease from sqrt(1-m^2) to E sqrt(1-B^2) is clearest if called **twice the affinity between the two class subprobability measures**, rather than “balanced conditional affinity.” The normalized conditional affinity is a_beta=E sqrt(1-B^2)/sqrt(1-m^2). These quantities differ by the nontrivial original class prior. The following paragraph's reverse-KL computation uses the correct normalization regardless.

## Independent exact control

Take nu_ev uniform on B in {0,3/5,4/5}. Then m=7/15, E sqrt(1-B^2)=4/5, a=3/sqrt(11), TV(pi_+,pi_-)=35/88, MAP error=4/15, and the additional fair-conditional reverse-KL price is log(sqrt(11)/3)>0. The chord lower bound is 2/sqrt(11). The strong-concavity upper bound is 1-13/(60 sqrt(11)); its comparison with a reduces to 193^2<=39600. Exact arithmetic was executed in the accompanying review check record. This is a finite-bias diagnostic, not a purported Hartman–Watson sample.

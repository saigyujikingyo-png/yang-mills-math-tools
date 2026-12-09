# SC2 — crossing charge filters fail on the actual Wilson transfer

**PROVED-DRAFT; exact obstruction, not an asymptotic or a gap claim.** The four-spin Racah matrix already appears in the repository's `two-plaquette-spectrum-20261206/CORE-GAP-HANDOFF.md`; its numerical entries and the abstract noncommutativity are inherited at zero credit. The new return is an embedding into the original continuous cubic Wilson transfer, proving that a tempting simultaneous-cut deletion is not even self-adjoint, despite retaining the entire magnetic action.

## A neutral original-lattice witness

Use a cubic spatial torus with periods at least six. Between v=(0,0,0) and w=(2,0,0), choose the following internally vertex-disjoint paths (coordinates are modulo the torus periods):

1. the two-link straight x path;
2. the four-link detour through y=1;
3. the four-link detour through y=-1;
4. the four-link detour through z=1.

Put highest weight one on their fourteen links and zero on every other original link. At an internal path vertex the unique bivalent singlet contracts the two half-spins. At v and w the four half-spins have a two-dimensional singlet space. These are genuine physical spin networks on the original torus, supported in a contractible box and hence electrically neutral. Fix any normalized intertwiner at w; the two choices at v give an orthonormal pair ψ0,ψ1.

At v let P project the first two incident path ends onto their spin-zero channel and Q project path ends two and three onto their spin-zero channel. They are partial Gauss-charge filters for two overlapping, nonnested spatial link sets. On span(ψ0,ψ1), choose phases so

    P=[[1,0],[0,0]],
    F=1/2 [[1,sqrt(3)],[sqrt(3),-1]],
    Q=F P F*=[[1/4,sqrt(3)/4],[sqrt(3)/4,3/4]].

Thus [P,Q] has norm sqrt(3)/4. In particular PQ≠QP. This is a physical intertwiner obstruction, not the raw-link gauge-coordinate locking rejected in ETD27.

## The magnetic interaction does not remove the obstruction

Keep the full original magnetic multiplier M at the actual beta and fixed static twist. It is bounded, strictly positive and has a bounded inverse on this fixed finite graph; it commutes with the full Gauss and electric-center projections. The exact K acts on the displayed four-dimensional spin-network label sector as c_1(beta)^14 times the identity.

The naive operator obtained by multiplying the two desired filters is

    A_seq=M G K P Q M.

Its adjoint is M G K Q P M, and therefore

    A_seq-A_seq*=M G K [P,Q] M ≠0.                   (2.1)

For a completely explicit witness, take f_i=M^(-1)ψ_i. These are well-defined physical neutral L2 sources, and

    <f_0,(A_seq-A_seq*)f_1>=c_1(beta)^14 sqrt(3)/4≠0. (2.2)

Equation (2.2) holds for every beta>0, every retained original spatial magnetic interaction and every fixed static magnetic sign background. Normalizing the f_i rescales the displayed nonzero number by their finite norms and does not affect the conclusion. No finite-group replacement, weak-field approximation or discarded magnetic plaquette is involved.

Replacing PQ with PQP restores positivity but does not enforce both cutoffs. In this two-dimensional sector PQP=P/4, whose range contains ψ0, while Qψ0≠ψ0. The genuine intersection of the two rank-one allowed spaces is zero. Thus neither multiplying the filters nor a single symmetric sandwich gives SC1's simultaneous permitted subspace. Positive products such as (PQ)*(PQ) are possible, but then SC1's commuting-union tail and rank proofs do not apply without a different argument.

For U(1), the partial generators are sums of commuting edge charges, so every partial-charge spectral projector commutes, including crossing subsets. This control identifies a genuine non-Abelian recoupling issue, not a confinement distinction. Both groups can have other dynamical obstructions.

## Retrieved mechanism and novelty boundary

S. Singh and G. Vidal, *Tensor network states and algorithms in the presence of a global SU(2) symmetry*, arXiv:1208.3919v1, Appendix B, PDF pp.25–26, equations (B68)–(B76): both coupled bases are constructed as products of Clebsch–Gordan maps; contraction of one with the other derives the F-move. That complete algebraic derivation was read, rather than treating an abstract as proof. Primary PDF: https://arxiv.org/pdf/1208.3919 .

SciSpace discovery returned Jarvis–Rudolph–Schmidt's recoupling papers and the Singh/Schmoll programming guide; those discovery abstracts are not used as proof. The source's spin-chain dynamics is not imported. The actual original-graph embedding and magnetic-congruence witness (2.1)–(2.2) are proved here. Since the Racah matrix was known, this event should count only as the new actual-law obstruction encountered after SC1, not as a new representation-theoretic identity.

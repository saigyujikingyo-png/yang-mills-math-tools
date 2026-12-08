# PT1 — actual finite physical gap with exact magnetic cancellation

**PROVED-DRAFT; finite geometry only.** This is a new full physical-transfer adaptation of inherited positive-kernel tools, not a new Birkhoff theorem or a uniform mass-gap claim.

Fix a finite periodic spatial lattice, static magnetic twist k, positive temporal coupling beta, and probability Haar on X=SU(2)^E. Retain every spatial plaquette in B_k(U)>0. Let K(U,V)=exp(beta sum_e Re(U_e V_e^{-1})), T=sqrt(B) K sqrt(B), and A=P_G T. All standard physical-transfer, gauge and center contracts of ETD33-GAUSS are retained. Its positive Perron eigenfunction Omega is gauge invariant and center even. Write lambda_0 for its eigenvalue. The physical non-vacuum contraction is q=||A|_{Omega^perp}||/lambda_0.

## Theorem

For every static k and finite beta,

    q <= tanh(beta E) < 1.

All physical electric sectors and neutral excitations are included. At N lattice time steps, the corresponding full physical centered norm is at most tanh(beta E)^N. The same statement holds for a legal positive continuous kernel restriction A_pin from ETD33-GAUSS, with its own Perron root and the same E bound. This does not assert spectral closeness of A_pin to A.

## Proof

The exact gauge-averaged kernel is

    A(U,V)=sqrt(B(U) B(V)) J(U,V),
    J(U,V)=integral_G exp(beta sum_e Re(U_e (g.V)_e^{-1})) dg.

The magnetic factors are gauge invariant and thus remain outside this integral. The exact endpoint cross ratio cancels them:

    A(U,V) A(U',V')/[A(U,V') A(U',V)]
      =J(U,V) J(U',V')/[J(U,V') J(U',V)].

Since exp(-beta E)<=J<=exp(beta E), its logarithm is at most 4 beta E. For unprojected K the maximum 4 beta E is attained by U=V=I and U'=V'=-I linkwise; this observation is not a claim that the gauge-averaged diameter is sharp. Restricting endpoints cannot enlarge the bound.

For completeness one can pass to the full L2 statement without assuming that a positive cone has an L2 interior. The exact Perron Doob kernel is p(U,dV)=A(U,V) Omega(V)/(lambda_0 Omega(U)) dV, with invariant probability Omega^2 dU. For two rows, the log likelihood-ratio oscillation is bounded by 4 beta E. The sharp bounded-likelihood-ratio total-variation estimate gives TV(p_U,p_U')<=tanh(beta E). Thus osc(Pf)<=tanh(beta E) osc(f). Every nonzero eigenfunction of the continuous compact kernel A is continuous, and Omega has a strictly positive minimum; f/Omega is bounded. Applying the oscillation estimate to each nonconstant real eigenfunction gives |lambda|/lambda_0<=tanh(beta E). A is self-adjoint PSD, so the compact spectral theorem converts this eigenvalue bound into the full centered L2 norm. The zero spectrum causes no problem. The positive Perron state lies in the neutral physical sector, so all other electric sectors are part of its orthogonal complement.

The bounded-likelihood-ratio estimate follows by optimizing two probabilities whose density ratio has range [m,M] with M/m<=exp(4 beta E); the maximal TV is (sqrt(M/m)-1)/(sqrt(M/m)+1). This is also the positive-kernel Birkhoff–Hopf mechanism, independently specialized here.

## Refinement cost

At fixed physical spatial volume, E=O(a^-3), N~tau/a and beta=O(log(1/a)). The certified one-step loss is 1-tanh(beta E)~2 exp(-2 beta E); consequently this particular N-step upper bound tends to 1. No physical contraction uniform in a follows. Magnetic cancellation removes an unnecessary spatial-action oscillation, but does not remove the temporal-link volume. The same mechanism works for compact U(1) and cannot distinguish confinement from a Coulomb phase.

## Source / literature scope

Primary proof inspected: S. P. Eveson and R. D. Nussbaum, *Applications of the Birkhoff–Hopf theorem to the spectral theory of positive linear operators*, Math. Proc. Camb. Phil. Soc.117 (1995)491–512, author PDF https://ow3.math.rutgers.edu/~nussbaum/Pubs/evesonnuss1995.pdf. Theorem2.3's setup and parts of its spectral argument were inspected, as were the complete Corollary2.2 oscillation proof and Remark2.4 Doob conjugation, within printed pp.502–511. The full Theorem2.3 proof is not claimed read. The compact-kernel eigenfunction argument needed here is given directly above. Lemmens–Nussbaum arXiv:1304.7921v1 §2.1 was reopened for notation and the cross-ratio formula; it is not an additional event. ETD25's ring result is inherited and not recounted.

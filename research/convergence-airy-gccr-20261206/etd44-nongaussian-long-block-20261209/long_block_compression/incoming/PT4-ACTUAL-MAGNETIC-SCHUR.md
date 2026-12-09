# PT4 — actual magnetic residual and a complete physical Schur certificate

**PROVED-DRAFT.** All quantities refer to the original transfer at the same beta, finite spatial geometry and fixed magnetic twist. The new useful quantity is an actual magnetic moment matrix. No assertion that it is small in the physical limit is made.

On physical Gauss L2 use the exact spectral equivalent

    H=K^(1/2) B K^(1/2).

It has the same nonzero eigenvalues, with multiplicities and electric sectors, as A=sqrt(B) K sqrt(B): put V=sqrt(B) K^(1/2), then A=V V* and H=V*V. All factors commute with Gauss and center actions. For P=P_J, Q=I-P write

    H = [[M,C*],[C,D]],
    M=P H P, C=Q H P, D=Q H Q.

The exact M is PT2's finite magnetic Gram. By PT3,

    0<=D<=tau I,   tau=B_max t_J.

There is a finer actual residual majorant

    C*C <= Gamma,
    Gamma=t_J K_P^(1/2)[P B² P-(PBP)²]K_P^(1/2).

Here K_P=P K P is strictly positive on the finite range. The bracket is exactly P B Q B P, hence positive. In matrix notation it is also

    Gamma=t_J[H2-M K_P^(-1) M],
    H2=K_P^(1/2) P B² P K_P^(1/2).

This is an actual variance-of-multiplication matrix, retaining all cross terms and original normalization. It is not computed by replacing B² moments with a product of B moments. Proof: C*C=K_P^(1/2) P B Q K Q B P K_P^(1/2), and Q K Q<=t_J Q.

## Finite inertia certificate

For x>tau define

    F(x)=M+C*(x-D)^(-1) C,
    F_plus(x)=M+Gamma/(x-tau).

Then F(x)<=F_plus(x). The number of eigenvalues of H strictly above x is the positive index of F(x)-xP. This follows directly from completing the quadratic form:

    <(p,q),(H-x)(p,q)>
      =<p,[M-x+C*(x-D)^(-1)C]p>
       -||(x-D)^(1/2)[q-(x-D)^(-1) C p]||².

The triangular change of variables is bounded invertible because x>tau. The high space has strictly negative form, so all positive directions are counted by the finite first term. This argument pays the entire infinite high-spin space and is not a finite-mode conjecture.

If F_plus(x)-xP has at most one positive eigenvalue and a certified lower bound L on the true Perron root satisfies x<L, then

    lambda_1(A)<=x,    q_phys<=x/L<1.

One may take L to be any Rayleigh lower bound for M in the neutral block, in particular Z_B. Equivalently certify no positive direction in any nontrivial electric block, and at most one in the neutral block. The exact infinite Perron state is neutral. Arbitrary normalized physical L2 sources are then covered by the spectral theorem.

Unlike an unjustified Ritz estimate, this criterion counts all possible eigenvalues above x and has a paid high-block resolvent. Unlike simply adding B_max t_J to every low eigenvalue, it can exploit small actual C*C through a quadratic residual. The upper bound tau still needs to lie below x. Actual estimates on M and Gamma remain the dynamical work.

## Physical time and remaining price

At N lattice steps the certificate gives q_phys^N<=(x/L)^N. A fixed physical contraction q_star<1 requires x/L<=q_star^(1/N), so a bare one-step margin of order1/N must be resolved. Finite strictness alone does not pay this resolution uniformly. The next obstacle is that M and Gamma contain continuous interacting magnetic integrals; a raw numerical matrix is not an exact certificate.

Primary mechanism inspected: Dusson–Sigal–Stamm, *The Feshbach–Schur map and perturbation theory*, arXiv:2105.02058v1, Theorem1.2 setup, equations1.15–1.16 and §2 Lemma2.1 proof (PDF pp.4–8): https://arxiv.org/pdf/2105.02058. The source's Schrödinger perturbation theorem is not assumed for Wilson dynamics. The exact isospectral/block-inertia argument and its finite physical residual majorant are derived above.

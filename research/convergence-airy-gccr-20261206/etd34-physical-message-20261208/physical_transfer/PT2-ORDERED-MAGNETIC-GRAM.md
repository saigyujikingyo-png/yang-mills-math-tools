# PT2 — ordered kinetic cutoff and the exact physical magnetic Gram

**INHERITED REOPEN — ZERO NEW EVENT CREDIT.** The earlier sector-weight-20261206/THERMAL-TRACE-CERTIFICATE.md §2, equations (C.1)–(C.3), already proves this exact ordered sandwich and magnetic Gram, including all physical center sectors; it credits the still earlier TWO-PLAQUETTE-CHANNELS.md §7–9. The initial event classification here was corrected after inspecting those exact baseline proofs following incoming ETD34-R6. The derivation below is retained as a checked dependency for PT3–PT6, not claimed as new. It differs from methods/spin-cutoff.md's separate compression P_J T P_J, but that difference does not establish novelty.

Fixed original spatial graph, static magnetic twist, original positive spatial Wilson weight B. No physical source is omitted without the displayed operator tail.

Remove the irrelevant scalar F0(beta)^E from the transfer. Its electric kinetic operator K is the tensor convolution with eigenvalues c_n(beta)=I_{n+1}(beta)/I_1(beta) on the full link Peter–Weyl space of highest weight n, dimension (n+1)^2. Thus c_0=1, 0<c_{n+1}<c_n, and every product mode alpha has multiplier k_alpha=product_e c_{n_e}. Let P=P_J be the orthogonal projection onto all n_e<=J. It commutes with K, the Gauss projection G, and all global electric center projectors E_e. Let S=M_sqrt(B). The full physical transfer on G H is A=S K S and its ordered approximation is

    A_J=S K P S on G H.

Then 0<=A_J<=A, A_J has finite rank, and

    0<=A-A_J <= c_{J+1}(beta) M_B,
    ||A-A_J|| <= delta_J:=B_max c_{J+1}(beta).

Proof: K(I-P) is diagonal positive, with largest coefficient c_{J+1}, attained by one link at n=J+1 and all others zero on the unprojected space. Sandwiching preserves Loewner order. Restriction to G H preserves it. P_J T P_J does not have this same sandwich form and is not being used here.

Choose an orthonormal basis phi_alpha of the finite physical space G P H, resolved into all electric sectors. The nonzero spectrum of A_J equals the spectrum of the finite matrix

    M_J(alpha,gamma)=sqrt(k_alpha k_gamma) integral B(U) conjugate(phi_alpha(U)) phi_gamma(U) dU.

Indeed V=S K^{1/2} P G obeys A_J=V V*, and V*V=M_J. Every spatial magnetic interaction is retained in this Gram integral. It is a three-dimensional single-slice Gibbs moment, not an independent replacement for the original four-dimensional law: the equality is an exact factorization of the original transfer operator. Boundary sources are arbitrary in the original physical L2 space; this construction bounds the operator itself.

Let nu_0>=nu_1>=...>=0 be all physical eigenvalues of M_J, padding zeros. The compact min–max principle gives

    nu_i <= lambda_i(A) <= nu_i+delta_J.

The Perron denominator obeys nu_0>=Z_B:=integral B. In fact the constant electric vector belongs to P G H, and its diagonal Gram entry is Z_B. Consequently

    q_phys <= min{tanh(beta E), (nu_1+delta_J)/nu_0}.

For explicit sectors one may use a lower bound L_0 on the largest neutral eigenvalue, an upper bound U_00 on the second neutral eigenvalue, and upper bounds U_e on each nontrivial electric sector's largest eigenvalue:

    q_phys <= min{tanh(beta E), [max(U_00,max_{e!=0} U_e)+delta_J]/L_0}.

The infinite physical Perron vector is neutral by positivity. The finite truncated kernel need not be pointwise positive, so its largest vector must not simply be called its positive vacuum. The sector form avoids that assumption. The global min–max formula remains valid without labeling finite eigenvectors.

## A trace tail that keeps all representation multiplicities

Write t_beta=e^beta/F0(beta) and t_beta,J=sum_{n=0}^J(n+1)^2 c_n(beta). On the unprojected space the diagonal kinetic tail is constant, so

    Tr(S K(I-P) S)=Z_B [t_beta^E-t_beta,J^E].

The physical tail and each positive electric-sector tail are no greater than this quantity, because their projections commute with the positive difference. This is a trace bound for A-A_J, not an unproved Loewner bound A^N-A_J^N for N>1. Eigenvalue order does imply corresponding ordered scalar traces for positive integer powers, when finite. The existing trace-compression card is separately inherited.

## Scope and next obstruction

The exact matrix is finite but exponentially large. The ratio B_max/Z_B is potentially large with spatial volume; no uniform physical estimate is claimed. Moreover the crude c_{J+1} tail comes from a one-link mode forbidden by Gauss invariance. The next attack pays that exact representation constraint before accepting the cutoff cost.

Primary proof inspected: M. Lüscher, *Construction of a selfadjoint, strictly positive transfer matrix for euclidean lattice gauge theories*, CMP54 (1977)283–292, original DESY PDF https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf, §II.B, equations17,20–23 and Proposition1 proof (PDF pages5–6). Its factorization/positive character mechanism is used; its fermion and finite temporal gauge boundary statements are not imported. Min–max and V V*/V*V are proved directly above and in the checker. ETD33-GAUSS supplies the exact periodic Gauss/center contract.

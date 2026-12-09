# SC1 — compress transmitted Gauss charges, retain bulk multiplicities

**PROVED-DRAFT; ZERO NEW EVENT after concurrent deduplication.** Incoming ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING at `20f6f7c` already proves the actual partial-charge fusion/budget mechanism. This independently prepared note is retained for its trigger history, smaller-incident-side allowance, and explicit operator cut-rank formula, but none is counted as an additional ETD return. ETD36's kinetic tilt is also inherited. The object being truncated is the partial Gauss representation at a spatial interface, retaining all bulk multiplicities. This is not a mass-gap estimate.

## Object and exact interface decomposition

Let the original finite spatial graph have degree at most six, with no self-loops. Use probability SU(2) Haar, its full raw link Hilbert space, the exact Gauss projector G, and the original positive magnetic half multiplier M. Remove only the common scalar F0(beta) per temporal link. Then

    A=M G K M,    K=⊗_e K_beta,    c_n=I_(n+1)(beta)/I_1(beta).

All static magnetic twist signs and the original magnetic couplings remain. On a link bipartition E=L⊔R, let ∂L be the vertices incident to both parts. At v, the gauge action on the incident L-links is a unitary representation U_(v,L); its highest-weight-q isotypic projector is E_(v,L)(q). The Casimir of this action commutes with the full gauge action at v, the other vertex actions, every edge-spin projector, K, and all electric center transformations. The actions at different vertices commute, including opposite endpoint actions on the same link. On G H, the L and R partial charges agree, since an SU(2) singlet occurs in V_q⊗V_r* exactly when q=r, and then with multiplicity one.

Decompose the representations of the entire boundary group SU(2)^∂L:

    H_L=⊕_q [ (⊗_v V_(q_v)) ⊗ M_(L,q) ],
    H_R=⊕_q [ (⊗_v V_(q_v)^*) ⊗ M_(R,q) ].

The multiplicity spaces M_(L,q), M_(R,q) can be infinite. No dimension bound or truncation of them is made. Interior gauge projectors act locally on these spaces. Boundary Gauss averaging pairs equal charges by

    |Ω_q><Ω_q|,   Ω_q=(q+1)^(-1/2)∑_(a=1)^(q+1) e_a⊗e_a*.

Expanding this projector gives (q+1)^2 simple operator tensors. K_L and K_R commute with their boundary actions; by Schur's lemma they act as identities on V_q and arbitrary bounded operators on the corresponding multiplicities. Thus cutting off only 0≤q_v≤J_v gives

    OSR_(L|R)(G K Π_L) ≤ ∏_(v∈∂L) d_(J_v),
    Π_L=∏_(v∈∂L)∑_(q=0)^(J_v) E_(v,L)(q),
    d_J=∑_(q=0)^J(q+1)^2=(J+1)(J+2)(2J+3)/6.          (1.1)

Here OSR is the minimum number of bounded simple operator tensors; the displayed expression is an explicit finite representation even when each local factor has infinite rank. The quantity is not the dimension of the retained Hilbert space. The Schur decomposition, singlet expansion and local bulk factors prove (1.1); no Schmidt truncation of an unknown Perron vector is used.

## Actual Perron-relative charge tail

At each mixed vertex choose the smaller incident side S_v and put m_v=|S_v|≤3. Let

    Φ_beta(x)=x(x+2)/(4 beta+x+2),  x≥0.

This is increasing and convex: with a=4 beta+2,

    Φ(x)=x-4 beta+4 beta a/(x+a),
    Φ'(x)=1-4 beta a/(x+a)^2>0,
    Φ''(x)=8 beta a/(x+a)^3>0.

An irrep of highest weight q in a tensor product of incident highest weights n_e satisfies q≤∑ n_e. Therefore, on the physical subspace with q_v≥J_v+1,

    ∑_(e∈S_v) Φ_beta(n_e) ≥ m_v Φ_beta((J_v+1)/m_v)=u_v.       (1.2)

This remains valid when S_v is the R side because the two charges agree on G H. All projectors used in (1.2) commute. Consequently the positive charge-tail operator is dominated in form order by the corresponding edge-label event operator. ETD36's exact subset kinetic tilt gives

    ||M G K 1_(q_v>J_v) M|| / λ0(A)
       ≤ ε_v := min(1,2^[3m_v/2-u_v]).                       (1.3)

Since the different-v charge projectors commute,

    0≤A-A_L,   A_L=M G K Π_L M,
    ||A-A_L||/λ0(A)≤δ_L:=∑_(v∈∂L) ε_v.                    (1.4)

There is no boundary independence assumption. The true neutral Perron root of the full original A is used. Electric sectors and all bulk spin-network multiplicities are retained.

For a desired ε_v≤δ/s, s=|∂L|, put t_v=3m_v/2+log2(s/δ). A fully explicit sufficient integer threshold is

    J_v+1 ≥ [t_v+sqrt(t_v^2+4 t_v m_v(4 beta+2))]/2.          (1.5)

Indeed m_v Φ((J+1)/m_v)≥(J+1)^2/[m_v(4 beta+2)+J+1]. Thus for bounded degree, J=O(sqrt(beta log(s/δ))+log(s/δ)). This is a sufficient estimate, not a claim of optimal magnetic compression.

## Original magnetic interaction and all-source price

For a finite Schmidt representation of A_L, keep the magnetic factors supported wholly on L or R exactly. Approximate only the c crossing plaquette factors in each magnetic half by the inherited positive Wilson polynomials of degree D. If their relative product error is η_m, ETD36's positive-envelope argument applies unchanged and gives an operator A_(L,D) satisfying

    ||A-A_(L,D)||/λ0(A) ≤ δ_L+2η_m,
    OSR_(L|R)(A_(L,D)) ≤ (∏_v d_(J_v)) d_D^(4c).          (1.6)

The second estimate counts every polynomial crossing face at both times; arbitrary internal magnetic interactions stay in local operator factors. The same true Perron denominator must be used when comparing normalized eigenvalues or N-step source amplitudes. The inherited normalized spectral adapter pays at most O(N(δ_L+2η_m)); no gap is inferred from (1.6).

Only unpinned original Haar operators are claimed here. Restricting final continuous positive kernels to legal pins can preserve positive-kernel order, but the partial-charge decomposition and this rank statement are not asserted for arbitrary null-set evaluation without a separate pin contract.

## Scope of the retrieved primary mechanism

William Donnelly, *Decomposition of entanglement entropy in lattice gauge theory*, arXiv:1109.0036v2, PDF pp.3–4, equations (14), (18)–(20), read in full around the boundary decomposition. The source proves its normalized singlet resolution and representation/multiplicity splitting for split boundary links. Here that representation mechanism is applied to the raw-link partial Gauss action at mixed vertices; the charge tail and the transfer-operator rank estimate above are separately proved. No entropy bound, area law or source's strong-coupling approximation is imported.

Primary PDF: https://arxiv.org/pdf/1109.0036 . Retrieved proof scope: PDF lines 188–353 in the web extraction. SciSpace was used for discovery only. The inherited ETD36 tilt and magnetic envelope, Schur's lemma itself and the old four-spin Racah matrix receive zero additional event credit.

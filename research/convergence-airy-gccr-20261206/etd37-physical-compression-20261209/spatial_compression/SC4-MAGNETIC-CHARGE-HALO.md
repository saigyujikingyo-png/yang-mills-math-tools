# SC4 — magnetic charge halo and a Perron-relative residual allowance

**PROVED-DRAFT; novelty narrowed after concurrent intake.** The block Schur identity is inherited from PT4; PT5's full-edge-spin polynomial halo also counts zero. Incoming ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING R3 at `20f6f7c` already proves the partial-charge magnetic halo and positive relative envelope: those parts below now count zero. The retained new return is specifically the Perron-relative magnetic **cross-error** allowance (4.6), of order eta sqrt(delta), and its explicit use in (4.7)–(4.8), with all bulk multiplicities retained. Full incoming ETD36-LER MR1/MR2 were also read: their positive kinetic-middle-cut residual and omitted-Taylor construction are inherited methods, not this eta² delta magnetic cross-error bound.

## Exact plaquette selection rule at the interface

Let P=Π_T be SC3's compatible charge projection, restricted to G H, and Q=I-P. At a vertex v and hierarchy subset S, consider one original fundamental Wilson plaquette W_p=Re Tr(U_p)/2, including any fixed sign tau_p. If both incident plaquette links at v belong to S, their partial gauge transformations cancel in the cyclic trace; if neither does, there is no transformation. In both cases multiplication by W_p commutes with the partial action and preserves q_(v,S).

If exactly one incident plaquette link is in S, the function g↦W_p(g·U) is a matrix coefficient of the fundamental representation (or its equivalent dual). Multiplying a charge-q function by it therefore belongs to the tensor product V_q⊗V_1, whose only highest weights are q+1 and, for q≥1, q−1. This is a direct multiplication-intertwiner proof of the selection rule. It does not require selecting a recoupling basis or bounding individual 6j entries.

Let z_(v,S) count plaquettes with exactly one of those incident ends in S. Approximating each relevant plaquette's magnetic factor by a degree-D polynomial in W_p shifts q_(v,S) by at most

    h_(v,S)=D z_(v,S).                                (4.1)

For the cubic graph z≤8. Indeed there are twelve pairs of nonopposite oriented incident directions; with m≤3 ends on the smaller side, at most m(6−m) such pairs cross, minus the opposite pairs, giving the values 4,6 or8. The exact incidence is preferable to the uniform8.

All plaquette factors preserving every selected charge are kept as their original exponentials. Approximate only the remaining factors by the inherited positive degree-D Wilson polynomials. Denote the resulting full magnetic multiplication by B_D. It is gauge invariant and center even, and satisfies a pointwise relative envelope

    κ B≤B_D≤B,  η=1−κ,  κ>0,                         (4.2)

where κ is the product of the paid Poisson lower factors over the approximated faces. Define P^+ by increasing every charge threshold J_(v,S) to J_(v,S)+h_(v,S). Then

    B_D P=P^+ B_D P.                                 (4.3)

Products of charge-preserving exact bulk factors do not enlarge this halo. The halo includes all compatible fusion channels inside those bounds, not only coordinatewise edge-degree shifts. It can have infinite rank: no bulk Hilbert-space truncation is hidden in (4.3).

## The high charge block is already paid by the actual Perron bound

Use the spectral partner on the full physical space

    H=K^(1/2) B K^(1/2),  H_D=K^(1/2) B_D K^(1/2),
    λ=λ0(H)=λ0(A),   Hbar=H/λ.

The nonzero spectra and all electric sectors agree with A. Since P,Q commute with K,

    ||Q H Q||=||M G K Q M||≤δ λ,                    (4.4)

where δ=δ_T from SC3. The equality is the equality of the norms of (VQ)*(VQ) and (VQ)(VQ)* for V=M G K^(1/2). Thus Dbar=Q Hbar Q≤δQ. No lower bound on a rare class, a vacuum overlap, or a magnetic sup/mean ratio is used.

Set Mbar_D=P H_D P/λ and Cbar_D=Q H_D P/λ. Equation (4.3) implies

    Cbar_D=(P^+−P) Cbar_D.                           (4.5)

This exact off-block operator is supported in a finite range of interface charges while retaining all bulk variables and correlations.

## A relative magnetic error has a sharper off-block price

By (4.2), E=H−H_D is positive and 0≤E≤ηH. For p∈P H and unit q∈Q H, positive-form Cauchy–Schwarz gives

    |<q,Ep>|²≤<q,Eq><p,Ep>
             ≤η² <q,Hq><p,Hp>
             ≤η² δ λ <p,Hp>.

Taking the supremum over q and dividing by λ² proves the form bound

    (Cbar−Cbar_D)*(Cbar−Cbar_D)
         ≤η²δ P Hbar P≤η²δ κ^(-1) Mbar_D,           (4.6)

where Cbar=Q Hbar P. In particular the cross error is at most η sqrt(δ) in norm, rather than merely η. This is a relative actual-law statement and preserves the paid high-block improvement. It is the key additional return beyond PT5's B_max-weighted finite-edge residual allowance.

For any theta>0,

    Cbar*Cbar≤Γbar_D,
    Γbar_D=(1+theta) Cbar_D*Cbar_D
          +(1+1/theta)η²δ κ^(-1)Mbar_D.              (4.7)

Thus for x>δ the exact Schur operator is bounded by

    Fbar(x)≤Fbar_D^+(x)
       :=κ^(-1)Mbar_D+Γbar_D/(x−δ).                 (4.8)

This follows by the inherited completing-square identity, since the high block has norm at most δ and P Hbar P≤κ^(-1)Mbar_D. If the positive index of Fbar_D^+(x)−xP is at most one on the full physical space, with x<1, then every non-Perron normalized eigenvalue is at most x. Equivalently handle no positive direction in each nontrivial electric sector and at most one in the neutral sector. Every L2 source is then covered. The true infinite Perron vector, not a finite Ritz replacement, defines the removed mode.

The normalization by λ is an exact mathematical contract. A computable acceptance test must carry a certified enclosure for λ through all terms; treating it as a known numerical constant would be unjustified. More importantly, P H is usually infinite because bulk multiplicities were deliberately retained. Accordingly (4.8) is **not yet a finite matrix algorithm**. The remaining bulk-operator inertia/contraction estimate is real dynamical work. No uniform x<1 has been established on the refining target lattice.

## Sources and read scope

G. Burgio, R. De Pietri, H. A. Morales-Técotl, L. F. Urrutia and J. D. Vergara, *Matrix elements of the plaquette operator of Lattice Gauge Theory*, arXiv:hep-lat/9911019, §2–3. The invariant Haar-integral resolution (2) and the explicit plaquette insertion integral (5) were read from the primary PDF: https://arxiv.org/pdf/hep-lat/9911019 . No finite spin truncation from that work is assumed.

T. Jacobson, *Irreducible tensor operators and the Wigner–Eckart theorem*, original course note, pp.1–3, particularly the full selection-rule proof (11)–(12), was read: https://physics.umd.edu/grt/taj/623e/tops2.pdf . That proof closes the span of tensor-operator products under the generators and identifies its tensor-product representation. The partial-gauge plaquette type and halo (4.1)–(4.3), and relative allowance (4.6), are derived above.

The original exponential action is preserved via (4.2), not replaced by a polynomial model without error. All statements here are unpinned; pin evaluation can create infinitely many charge couplings and requires its own separate proof, as PT6 warns.

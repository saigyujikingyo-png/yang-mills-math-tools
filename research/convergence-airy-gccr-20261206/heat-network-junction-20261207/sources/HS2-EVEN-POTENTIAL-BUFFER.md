# HS2 — Exact positive buffer contraction with arbitrary even potentials

2026-12-07. Same frozen baseline and P1-POSITIVE-HEAT-NETWORK. **PROVED-DRAFT** (finite original-kernel statement); physical buffer availability **OPEN**.

## Trigger, primary reading, extracted operation

HS1's complement bound does not justify a free heat convolution through an actual shared link. The new question is whether strong *center-even* transverse potentials can be integrated without charging their oscillation. HS2-TRIGGER.json was written before retrieving Lemmens–Nussbaum, *Birkhoff's version of Hilbert's metric and its applications in analysis*, arXiv:1304.7921v1, §2, Proposition 2.6 and its proof (printed pp.8–9), Theorem 2.9 and the positive-matrix cross ratio (pp.9–10), plus the cone-invariance proof in §2.2 (pp.13–15). We extract preservation of order intervals by positive operators. The specialized center-parity inequality below is proved directly, rather than inferred from a Hilbert metric theorem or from reflection positivity.

## 1. Frozen law and exact private integral

Let X=S3=SU2 with normalized Haar and involution x -> -x. More generally any involution-preserving measure works. Retain original exterior R, labels not moved, endpoints, all scalar prefactors, and fixed heat clocks if used. Suppose an **actual private chain** has exactly the factors

    K_buffer(x0,xn;R)=integral product_(i=1..n) K_i(x_(i-1),x_i;R)
                               product_(i=1..n-1) V_i(x_i;R) dx_i.

Hypotheses: K_i>0 and K_i(-x,-y)=K_i(x,y); V_i>=0, V_i(-x)=V_i(x), with finite nonzero integral. All source dependence inside this chain must be displayed among these factors. V_i may be arbitrarily concentrated and depend on R. It need not be radial, near a constant, or small. No transverse interaction has been omitted: this theorem applies only when the conditional factorization has actually been obtained. A general six-face Wilson shared link does not automatically have this form.

Define

    E_i(x,y)=[K_i(x,y)+K_i(x,-y)]/2,
    O_i(x,y)=[K_i(x,y)-K_i(x,-y)]/2,
    q_i(R)=ess sup_(x,y) |O_i|/E_i <1.

The essential supremum can be replaced by any certified pointwise upper bound; take q_i=1 when no useful bound is known. E_i is even in either endpoint, O_i odd in either. Internal sign integration kills every mixed E/O word. Thus exactly

    E_buffer = integral product_i E_i product_i V_i,
    O_buffer = integral product_i O_i product_i V_i.       (HS2.1)

In particular,

    |O_buffer(x,y;R)| <= Q(R) E_buffer(x,y;R),
    Q(R)=product_i q_i(R).                               (HS2.2)

No spectral truncation or even-potential norm appears. Equivalently, an even positive carrier e and odd signed carrier o with |o|<=r e retain the bound under multiplication by an even V; application of K changes it to |K o|<=q r K e. This is the positive-cone mechanism in the primary reading, here with an exact involution decomposition.

## 2. Positive source-patch sewing and the relative class mass

Assume the two compared sectors have, by an ORIGINAL source-compatible relocation, the form

    Z_0=integral B(x,y;R) K_buffer(x,y;R) dR dxdy,
    Z_1=integral B(x,y;R) K_buffer(x,-y;R) dR dxdy,          (HS2.3)

where B>=0 is the **same specified source/patch integral** in both sectors. All original boundary/core weights and source normalizers belong to B and dR. B may be nonfactorized and need not be even in either endpoint. No division of B by its own partition function is made. HS1 gives one sufficient corrected-source/relative-support contract, and a source whose support misses the chosen relocation is another. A raw source intersecting the move generally violates (HS2.3).

Then

    |Z_0-Z_1|/(Z_0+Z_1)
       <= E_(Q_actual)[product_i q_i(R)],                 (HS2.4)
    dQ_actual = B E_buffer dR dxdy / integral B E_buffer.

This is the actual source-weighted common measure. If q_i are deterministic bounds it is at most their product. The mass denominator is retained exactly. Conditional on any untouched label k the same inequality holds; averaging k preserves it only with the actual conditional even masses, not uniform artificial k weights.

This is not a reflection-positive construction. It is a positive integral and a pointwise relative inequality only. A Gram/reflection structure requires a separate proof.

## 3. Wilson and heat instances; sharpness

For the unnormalized Wilson rotor pair

    K_i(x,y)=c_i exp(b_i x·O_i y), O_i orthogonal, b_i>=0,

one has q_i=tanh(b_i), exactly. Both c_i and every V_i remain in Q_actual. For a heat pair H_(t_i)(x^-1 O_i y), use

    q_i=sup_g |H_(t_i)(g)-H_(t_i)(-g)|/[H_(t_i)(g)+H_(t_i)(-g)].

This uses the full positive kernel, not a finite representation approximation. The inherited heat-mixture/truncation comparisons may be applied first, with their paid common mass error. Fixed heat time is auxiliary time, not physical time.

The Wilson product bound is **optimal uniformly over even site potentials**. Set transports to identity, both endpoints to I, and V_i(x)=exp[M(Re x)^2]. As M tends to infinity, each normalized V_i Haar law converges to equal masses at ±I. Applying dominated convergence to the finite integral yields

    O_buffer(I,I)/E_buffer(I,I) -> product_i tanh(b_i).    (HS2.5)

Thus an improved estimate based only on a free-series spectral gap cannot be uniform in all even transverse weights. Their parity is harmless for (HS2.2), but their concentration can saturate the worst antipodal channel.

## 4. Conditional scaling, explicitly not a physical result

If a genuine thin private buffer of n~a^-1 bonds has b_i<=beta(a), beta(a)~c log(1/a) with c=11/(3 pi^2), then

    product_i tanh(b_i) <= exp[-2 n/(exp(2 beta)+1)] ->0,

because 2c<1. This is a conditional scaling calculation. In the actual whole-slice collective chain, b_i can instead be of order beta times the transverse width and the product becomes useless, agreeing with PB1. In a microscopic thin chain, frozen transverse faces generally produce center-odd onsite fields. Those fields violate V_i(-x)=V_i(x), so the displayed thin-wire gain cannot yet be used. This specific new obstruction triggers HS3; no “independent Haar” coarse law or automatic private buffer is introduced.

The same involution lemma holds for U1. It cannot by itself distinguish four-dimensional phases. Required physical source coverage, center-odd side interactions, shared-link factorization, all electric sectors and the fixed-physical-time spectral gate remain OPEN.

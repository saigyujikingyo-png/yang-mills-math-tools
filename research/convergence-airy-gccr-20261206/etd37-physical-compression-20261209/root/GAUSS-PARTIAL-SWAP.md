# R4 — Exact Gauss compression of a spatial replica swap

2026-12-09. **PROVED-DRAFT** on the original finite continuous SU(2) graph.
This is a kinematic obstruction and normalization formula, not a dynamical
gap. The representation decomposition is standard; the return is the exact
local-swap admission guard needed after R1–R3.

## 1. Contract and primary proof mechanism

Partition the original spatial links E=L⊔R. Keep their raw factorization
H_raw=H_L⊗H_R, with probability Haar and no links dropped. Interior Gauss
constraints act separately in H_L,H_R. At each mixed vertex v∈∂L the two
partial group actions have a shared charge q_v after full Gauss projection.
Use the full boundary group SU(2)^{∂L}, q=(q_v), and

\[
 D_q=\prod_{v\in\partial L}(q_v+1).
\]

The standard Schur/singlet resolution (also used by SC1) gives

\[
 \mathcal H_{\rm phys}
 \simeq\bigoplus_q\mathcal M_{L,q}\otimes\mathcal M_{R,q},
\]

embedded into the raw tensor product by adjoining

\[
 |\Omega_q\rangle=D_q^{-1/2}\sum_{a=1}^{D_q}|a\rangle_L|a^*\rangle_R.
 \tag{R4.1}
\]

The multiplicity spaces may be infinite; they include all interior Gauss
constraints and original bulk degrees of freedom. This is a decomposition
of the boundary GROUP representation, not deletion of interacting plaquettes.

William Donnelly, [arXiv:1109.0036v2](https://arxiv.org/pdf/1109.0036),
§II, equations (14), (16), (18)–(20) and their derivations, supplies the
normalized edge-singlet and multiplicity mechanism. The paper treats split
boundary links; the mixed-original-vertex statement follows by applying the
same representation argument to SU(2)^{∂L}. It is proved here at the operator
level. This read and SC1's read do not create two credits for the decomposition.

## 2. The exact compressed swap

Let W_L swap only the H_L factors of two RAW copies and leave both H_R
factors fixed. It is a raw Haar-unitary involution. Let P=G⊗G be the full
Gauss projector in both copies, and regard

\[
 C_L=P W_L P\big|_{\mathcal H_{\rm phys}^{\otimes2}}
 \tag{R4.2}
\]

as a physical operator. For input charges q in copy 1 and r in copy 2,
the swap pairs L-charge r with R-charge q, and L-charge q with R-charge r.
There is no singlet unless q=r. If q=r, contraction of the two normalized
singlets is

\[
 \langle\Omega_q\otimes\Omega_q|W_L|
 \Omega_q\otimes\Omega_q\rangle=1/D_q.
 \tag{R4.3}
\]

To check the factor, expand the two sums in (R4.1). Projection back onto two
singlets requires the two color indices to coincide. There are D_q surviving
terms out of D_q², hence exactly D_q^{-1}; dual orientation gives the same
positive result. Multiplicity indices on L are swapped freely. Thus

\[
 \boxed{
 C_L\big|_{(q,r)}=
 \begin{cases}
 D_q^{-1}W_{\mathcal M_{L,q}},&q=r,\\
 0,&q\ne r.
 \end{cases}}
 \tag{R4.4}
\]

Here W_{M_L,q} exchanges the L multiplicities while preserving the two R
multiplicities. This formula is exact on finite sums and extends by continuity
to the whole Hilbert space. It applies to actual Wilson sources without any
independence hypothesis or finite spin cutoff.

## 3. Why a local Z₂ orbit cannot be asserted

C_L is self-adjoint and contractive, but

\[
 C_L^2\big|_{(q,r)}=\delta_{qr}D_q^{-2}I.
 \tag{R4.5}
\]

Therefore it is generally not an involution, and (I±C_L)/2 are generally
not projections. Inserting them as exact even/odd sectors invalidates R1's
spectral identification. This failure remains in Abelian theory through the
q≠r sector, even though every D_q=1 there. The extra D_q^{-1} is specifically
the non-Abelian boundary-color price.

As an operator on raw functions, P W_L P is positivity preserving and fixes
the Haar constant. This does not make it a deterministic physical Z₂ action,
nor does Haar reversibility imply reversibility under the actual vacuum π.
After conjugation by Ω⊗Ω one must keep the actual source law. No such
unproved change of measure is made here.

## 4. Purity identifies what is being measured

For a normalized physical vector ψ, write p_q for its charge weights and
ρ_{L,q} for the normalized L multiplicity reduced density matrix in sector q.
Tracing out R gives, on the true raw L space,

\[
 \rho_L=\bigoplus_q p_q\,(I_{D_q}/D_q)\otimes\rho_{L,q}.
\]

Consequently the complete two-copy swap identity is

\[
 \boxed{\langle\psi^{\otimes2},C_L\psi^{\otimes2}\rangle
 =\operatorname{Tr}\rho_L^2
 =\sum_q\frac{p_q^2}{D_q}\operatorname{Tr}\rho_{L,q}^2.}
 \tag{R4.6}
\]

Small partial-swap expectation can arise from charge spread or boundary-color
dimension, even without small multiplicity purity. It is not automatically
loss of a physical nonvacuum transfer mode. Conversely a low-charge cutoff
does not remove the exact factors: on q_v≤J_v the exact inverse amplification
is max_present D_q, bounded above by ∏_v(J_v+1) and equal to that product
if the corresponding maximal charge sector is present, while mismatched sectors
remain absent altogether. SC1 pays a tail for a kinetic-image norm; it does
not pay an arbitrary ψ's p_q or recover sectors annihilated by C_L.

## 5. Next dynamical obstacle

One could retain C_L as a valid compressed stochastic operation, with its
factors rather than pretending it is an involution. To use it to split the
physical transfer spectrum, however, commutation with A⊗A would still be
required. K preserves charges; the full original magnetic M need not.
The next return tests this on the complete continuous one-square SU(2)
Wilson transfer, with an explicit nonzero magnetic matrix element.

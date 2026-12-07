# PS1 — A common full Wilson flow preserves the unresolved information and scalar

Status: **PROVED-DRAFT** (finite-lattice statement); executable quadrature below is a numerical diagnostic, not its proof. Base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`. Gate: `P1-MARKED-SCALAR-RENORMALIZED-COLLECTIVE` and the source-preserving part of `P2-PHYSICAL-SPECTRUM`.

## Trigger, source, return

The bare-path results do not identify physical coarse variables. A tempting repair is to replace the full field by the full field at positive Wilson-flow time, and infer that smoothing itself erases class information. Before assigning a smaller response budget, test whether this is an information-losing operation at the actual cutoff.

Read Lüscher, *Properties and uses of the Wilson flow in lattice QCD*, arXiv:1006.4518v3, Eq. (1.4), §4.1 Eqs. (4.1)–(4.3), and the closing discussion. The source supplies the finite-lattice diffeomorphism and transformed functional integral. Its SU(3) Jacobian coefficient is not copied to SU(2); the proof below uses the group-independent change-of-variables formula. No claimed nonperturbative continuum theorem is imported.

Primary: https://arxiv.org/pdf/1006.4518v3 . Public-lab cards inherited from the group source audit are used for scope and original-law bookkeeping, not as a theorem about this flow.

## PS1.1 — common-flow invariance

Let `M=SU(2)^E_free` on a finite lattice, with fixed boundary links if present, and probability Haar volume `dU`. Let `w_t(U)>0` be a differentiable family of integrable original weights, including a fixed nonnegative source (on its positive support), every retained twist label and all common scalar factors. A finite collection of labels can equivalently be included as an extra discrete coordinate. Choose one smooth gauge-equivariant Wilson vector field on `M`, **independent of t and identical for the compared labels**, and denote its flow by `Phi_s`.

Compactness and smoothness make the ODE complete in both signs of `s`; uniqueness gives `Phi_s^{-1}=Phi_{-s}`. Thus `Phi_s` is a diffeomorphism. Write

`w_t^s(V)=w_t(Phi_{-s}V) J_{-s}(V)`,

where `J_{-s}>0` is its Haar-volume Jacobian. Then exactly:

1. `Z_t^s=Z_t`, so every actual class-mass ratio and its logarithm `F` is unchanged.
2. For two normalized measures, every divergence defined by their likelihood ratio is invariant, including KL, total variation and Hellinger affinity.
3. If `S_t=partial_t log w_t` is the ORIGINAL unnormalized score, then `S_t^s=S_t o Phi_{-s}`. Consequently `Var(S_t^s)=Var(S_t)` and the full-observation Fisher path length is unchanged.
4. The common-mass affinity `2 int sqrt(w_0 w_1)/(Z_0+Z_1)` is unchanged. In particular its `sech(F/2)` prior factor has not been paid by smoothing.

Proof: substitute `V=Phi_s U` in each integral. The Jacobian cancels in the likelihood ratio and is independent of `t`. No Gibbs approximation or source replacement is used. The same argument applies on the gauge-invariant sigma-field, because the map and its inverse commute with gauge transformations. It does not require a smooth manifold quotient at reducible orbits.

If only `Y=pi(Phi_s U)` is observed, its score is `E[S_t|Y]`, and

`Var(S_t)=Var(E[S_t|Y])+E Var(S_t|Y)`.

This identifies exactly where information can be removed: the projection `pi`, not the common finite flow. Its hidden-source cost and full class masses remain separate gates.

## PS1.2 — source and physical-transfer guard

Let `X` be one physical spatial slice, `pi_X` its actual stationary probability and `P` its actual normalized physical transfer operator. A common **spatial-only**, slice-preserving diffeomorphism `Phi` gives a pushforward law `nu=Phi_* pi_X` and a unitary

`U:L^2(nu)->L^2(pi_X),  Uf=f o Phi`.

The transferred process satisfies `P^Phi=U^{-1} P U`. The centered spectrum, all sector norms, and `||P^b|H_0||` are exactly unchanged. A flow can improve coordinates or numerical conditioning; it cannot itself create a spectral gap. This is an exact finite-system statement for the actual Perron-normalized process.

The four-dimensional Wilson flow is not, in general, a map of a single physical-time slice. The preceding unitary-conjugacy conclusion must not be assigned to it without a slice realization. PS2 attacks that obstruction.

All source factors must be pulled back with the field. A source `W(U)` becomes `W(Phi_{-s}V)`; replacing it by a convenient new local function of `V` changes the question. Likewise, different label-dependent maps can change the overlap of their **unlabeled** outputs: translating `N(M,1)` by `-M` while leaving `N(0,1)` fixed changes their affinity from `exp(-M^2/8)` to one. That is not the common-map theorem and supplies no scalar estimate.

## Minimal actual one-link control

For a single free SU(2) link with a fixed staple, write `q=(q0,qv)` in `S^3`. The gradient field of `q0` has the exact flow

`q0'=(q0+tanh s)/(1+q0 tanh s)`,

`qv'=qv/(cosh s+q0 sinh s)`,

`J_s(q)=(cosh s+q0 sinh s)^(-3)`.

This is the single-link frozen-staple Wilson flow up to the declared positive rescaling of flow time. The inverse is obtained by `s -> -s`. The checker integrates positive weights `(1+q0/4) exp(theta q0)` using the actual `S^3` Haar marginal `(2/pi)sqrt(1-q0^2) dq0`; it verifies normalization, original-score variance and endpoint affinity before/after the transformation. These diagnostics test Jacobian/source accounting. The exact claims follow from the displayed formulas.

## Outcome and next obstruction

**REFUTED at finite cutoff:** full common Wilson smoothing alone lowers full class Fisher information or the unresolved mass ratio. **Repair:** specify the projection and transformed source, and for spectral work require a genuine physical-slice observable. This neither forbids useful physical smearing nor claims continuum backward heat flow is a bounded transformation. Its finite-cutoff inverse may be very ill-conditioned as the cutoff is removed.

# Same-team cold review of SN3–SN5

2026-12-09. Reviewer: sibling spatial-compression agent. **Zero additional ETD events.** This is a same-team mathematical cold review, not independent external-model review, Lean verification, or interval arithmetic. Root separately reviewed SN1–SN2. The reviewed file is `../signed_neutral/REPORT.md`, including its current late-intake and scope paragraphs. The complete ETD35 `root/THERMAL-ADJOINT-SLICES.md` and its prior TG3/TG4 review were read to check inherited geometry and inverse-moment contracts.

## Outcome

No blocking mathematical error found in SN3–SN5 under their stated finite unpinned spatial-slice, complete physical spectral-window and fixed four-private-link geometry. The principal improvement survives review: the actual Perron conditional row admits the local Gram weight, so both inverse moments and their product with source derivatives cover sources depending on the private links. The finite ridge flow pays the true vacuum law before applying the source estimate. The proof does not establish a target-sign reversal, finite macroscopic transport, spatial extension or a physical mass gap.

## 1. Actual law and the bounded-field mixture

I reconstructed the positive latent-variable identity from the Perron equation. With v=M Omega,

    k(x,y)v(y)=lambda0^(-1) k(x,y) M(y)^2 ∫k(y,z)v(z) dz.

At fixed x,z and all nonprivate y links, a noncofacial private spatial link has four spatial contributions of strength beta from M² and two temporal contributions of strength beta. The field bound is therefore 6 beta. Product independence is valid at this conditional latent level. It is not valid after the correlated mixing variables are integrated, but the proof never needs that stronger claim. Every F0 normalization belongs in the mixing weights; SN3 explicitly retains it.

For the actual vacuum law Omega(y)²dy, using two Perron integration variables again gives M² and two temporal staples. Thus the same 6 beta bound is valid. It is not obtained by replacing the true vacuum by a finite-volume reference vacuum. The bound e^h/F0(h) is increasing because its logarithmic derivative is 1−E_h u0≥0. The cap integral giving F0(h)≥[4/(3 pi e)]e^h/(1+h)^(3/2) has the claimed normalization.

## 2. TG4 geometry and the complete-source inverse weight

The inherited patch is genuinely spatial: ETD35 chooses time coordinate 2 and spatial directions 0,1,3. Its first private pair has direction-0 links based at x+hat1 and x+hat3; the second pair is translated by 4hat1. The direction-1 stem has four links and no private direction-0 edge. The spatial period in direction 1 must be at least eight, with the other periods at least four. These assumptions prevent wrap-around coincidences. Each based loop uses exactly its own private link, so fixed left/right translations or inversion give four independent Haar coordinates for integration with the exterior fixed.

The TG3 two-plane calculation gives P(kappa≤t)≤min(1,C_beta t), C_beta=32(1+6 beta), under any conditional product of the two relevant vMF laws. The two disjoint anchors are conditionally independent and the transported sum satisfies lambda_min(H_patch)≥kappa1+kappa2. Thus it dominates the sum of two uniforms after rescaling, giving J_p C_beta^p for 0<p<2, with J_1=2 log2 and J_(3/2)=4(2−sqrt2). Conditioning on the Perron latent configuration supplies precisely this hypothesis; mixing preserves the bound on P w^p. No assumed independence of the original exterior is involved.

For any nonnegative W with PW≤C_W, the operator estimate uses F=Pg only on the finite positive spectral window. Jensen and reversibility give

    ∫W|F|²d pi≤∫(PW)|g|²d pi≤C_W e^(2aE)||F||².

The inverse P^(-1) is bounded on that window and is not claimed on all L2. The same argument applies to arbitrary linear combinations and hence to source Gram matrices. Truncating W justifies an unbounded Gram inverse. The joint two-endpoint, arbitrarily normalized tensor-source caveat in SN3 is appropriate: that stronger assertion is not proved or needed.

## 3. The mixed derivative estimate

I independently checked the low/high threshold split. On w≤R, the pointwise actual score inequality retains the conditional-variance subtraction, producing R beta² delta. On w>R, discarding that nonnegative subtraction and moving P by reversibility produces beta² Theta K_p R^(1−p). This is a valid bound for the dependent product; it does not multiply separate expectation bounds.

For delta>0 the optimizing threshold is R=[(p−1)Theta K_p/delta]^(1/p), and substitution gives exactly p(p−1)^(1/p−1)(Theta K_p)^(1/p)delta^(1−1/p). When E=0, letting R increase gives zero. Summing over the four links in the vector-field support accounts for the factor four in SN5. There is no missing tangent-dimension factor because SN1 already uses the trace covariance of the unit-S3 score. The asymptotic beta³ a^(1−1/p) is valid at fixed physical E on the specified logarithmic beta path.

## 4. Ridge field, geometry, and derivative constants

For B=[I−Ad A_i], H=BB^T and R=(H+epsilon I)^(-1), the field v=B^T R b is smooth for every epsilon>0. Its four coordinate components are velocities of original private links through exact fiberwise isometries. Since no other private link enters a based holonomy or the stem, no coordinate dependence was omitted. Exterior dependence adds no divergence term: the vector field has zero exterior velocity and the private Haar Jacobian is one.

The singular-value bounds ||B^T R||≤(2sqrt(epsilon))^(-1), ||R||≤epsilon^(-1), and 0≤I−B^T R B≤I are correct. Also |v|²≤w almost everywhere and Bv−b=−epsilon Rb, so the source-weighted response defect follows from min(1,z²)≤z^p. Smoothness includes the Haar-null singular set even though that last inverse comparison is used only off it.

Differentiation gives exactly

    dv=(I−B^T R B)(dB)^T Rb −B^T R(dB)v +B^T R db.

In the unit-round-S3 convention, a unit tangent changes one adjoint block with operator norm at most two; |db|≤1. The three terms are bounded by 2/epsilon, 1/(2epsilon), and 1/(2sqrt(epsilon)). Summing the twelve diagonal frame derivatives therefore gives 30/epsilon+6/sqrt(epsilon). Left-invariant Haar frames are divergence free, so this is the correct Haar-divergence estimate.

The true Perron score bound is also correctly normalized. A link occurs in four spatial plaquettes, so |grad_e log M|≤2 beta. The derivative of log Kv is a normalized positive average of a tangent score with norm≤beta. Hence |grad_e log Omega|≤3 beta. With four link velocities and |v|≤1/(2sqrt(epsilon)), the vacuum-density contribution is at most 6 beta/sqrt(epsilon). This yields exactly the stated D_epsilon.

## 5. Finite flow and physical-time scope

The compact smooth configuration manifold gives a global flow for each fixed ridge. Integrating the exact pi-divergence bounds the pushforward law between exp(−D|t|) and exp(D|t|). Applying that law bound after integrating dF(T_s x)/ds=(VF)(T_s x) yields the displayed t² exp(D|t|) source displacement. The proof correctly avoids assuming that F composed with T_s remains in the original physical energy window.

For epsilon=beta^(-2), beta≥1, and |t|≤c beta^(-2), the bound D|t|≤42c follows directly. The squared displacement is O(beta^(-1)a^(1−1/p)), and its norm is O(beta^(-1/2)a^((1−1/p)/2)). The local response target b=Im A1 is a specific adjoint quantity. No argument here identifies its motion with the signed defect marker, and no order-one transport is purchased by repeating a small step for free. Those limitations are explicit in the report and remain essential.

## 6. Review limits

This review checks the proofs, geometry and constants, not the external papers' full applicability beyond the mechanisms explicitly transplanted. It did not rerun the sibling's continuous quadratures or finite-flow diagnostic; those are separately labelled numerical diagnostics in its report. The actual Wilson Perron law is used in the analytic proof, whereas the sibling's four-group flow fixture is a local positive law and cannot certify the global Wilson dynamics. The inherited fixed geometry and unpinned setting must remain attached when these statements are used elsewhere.

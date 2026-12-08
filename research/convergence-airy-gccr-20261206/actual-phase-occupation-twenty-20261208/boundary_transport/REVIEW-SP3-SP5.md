# Zero-count cold review: SP3 and SP5

Reviewer: boundary_transport agent, 2026-12-08. Same agent team/model family; not an external independent-model review. This review adds zero ETD cycles.

Read in full: source_price/SP1-FUNDAMENTAL-GRAM.md, SP2-ALL-FINITE-DEGREES.md, SP3-INTERACTING-SOURCE-PRICE.md, and SP5-GAUGE-CYCLE-PRICE.md. Scope: the conditional-operator iteration, source-graph tree reduction, all-source-space control, and boundary/source limitations. Source retrievals in those documents were not independently repeated by this reviewer.

## SP3 conditional iteration — passes the stated scope

The operation H_A integrates auxiliary Haar variables in A. It does not replace the actual conditional law of any remaining link. For e outside A, H_A|F|^2 is a positive Haar integral of squared degree-L_e polynomials in e. Their coefficients can depend on the original complement variables, including links in A; the uniform single-link Gram lower bound applies for every such complement. The operator C_e still conditions in the original measure, whose field depends on the original A values. Hence E_mu H_A|F|^2=E_mu C_e H_A|F|^2 is a valid tower identity, and C_e H_A|F|^2>=alpha_e H_{A+e}|F|^2 is pointwise. Noncommutation of different C_e does not enter.

At the last step the Haar norm is deterministic precisely because the complete free source support was included. The report explicitly excludes uncontrolled exterior coefficient functions. The source's identical dependence on twist classes also makes the last deterministic Haar norm common across the actual normalized mixture. I found no hidden integrated-marginal heatbath assumption.

SP1's two separated radial intervals do give the stated variance lower bound; the constant mode is retained in the 2-by-2 Gram block. SP2's shrinking-cap moment matrix controls every angular polynomial coefficient, and the Haar/tilted normalizers cancel in the stated order. Thus the positive-form input used by SP3 is supported by the supplied drafts, subject to their PROVED-DRAFT status.

## SP5 source-graph tree reduction — passes for the full unconditioned gauge-invariant law

A spanning forest of the whole source support graph extends to a full lattice tree. No additional source edge can be in this extension, because its endpoints already have a path in that forest. Setting the extended tree links to identity therefore leaves precisely the source chords as source variables. Gauge invariance ensures the reduced source depends on these chords only; its degree in each chord does not increase.

The triangular Haar change of variables includes nonroot site frames and non-tree links. The action retains all original faces; periods at least four prevent repeated occurrence of one original link in a plaquette. Each free chord therefore still has a six-face linear conditional field bounded by 6 beta, even when some other face edges equal identity. Original twist signs remain central and unchanged. Residual common conjugation need not be divided out.

The same source-graph Haar transformation proves equality of the original source Haar norm and the chord Haar norm. This justifies applying SP3 in the full gauge-fixed law. For a simple loop, one chord of degree one remains; the full five-dimensional V1 bound safely covers span{1,Re U_C}, so the perimeter-independent (5/c1)(1+6 beta)^2 bound is valid.

## Limits that must remain explicit

1. The theorem is for the complete original gauge-invariant Wilson measure. A frozen noninvariant boundary, raw-link pinning factor, or a pre-existing hard cap is not automatically preserved by the tree change. Such factors must be carried into the new variables; they can destroy the six-staple conditional form. SP5 already denies inheritance of SP3's arbitrary-frozen-exterior scope. The phrase 'no ... cap ... is lost' in its proof should be read only as no cap being introduced/discarded, not a theorem for arbitrary existing capped laws. Clarifying that sentence would prevent an overextension.
2. A finite gauge-invariant source span means the union of the complete support graphs and common degree bounds. One cannot apply the one-cycle price separately to a large linear combination of loops whose union has growing cycle rank, without paying that union. The draft's whole-span statement and warning already enforce this.
3. Source-dependent center labels, open charged endpoint states, and electric sectors need additional treatment. The current scalar theorem does not cover them.
4. The source normalization price does not prove the actual phase-occupation event. An event transfer is valid only after the base-law event probability is proved and its original source support is legal for the band disintegration.

Finding: **no blocking mathematical defect located within the stated hypotheses**. One sentence about caps deserves clarification, as above. This is a scoped proof audit, not a certification of the entire Yang–Mills program or the inherited probability-tail inputs.

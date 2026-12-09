# Scoped same-model cold review of GI7

2026-12-09. Read `GI7-UNREGULARIZED-GRAM-WARD.md` completely. This is
same-model mathematical review, not external peer review, formal proof or
an execution claim. It adds zero ETD events.

No blocking mathematical defect was found. One domain-wording clarification
was requested and sent to root: the operator maps its dense smooth physical
domain into physical L2; its singular coefficients need not map that domain
back into smooth functions. Center transformations preserve the domain and
the operator intertwines their action there.

## Constants and differentiation

The exact derivative of `v=B^T G^-1 b` is
`(I-Pi)(dB)^T Rb - V(dB)v + V db`. With twelve coefficient-frame
directions, `sum ||D_jB||²<=48` and `sum |D_jb|²<=3` give
`8*48 w²+2*3 w=384w²+6w`. The regularized projection is a contraction,
and the four difference bounds by `m=min(1,epsilon w)` are valid by
singular-value calculus. Subtracting the stable formulas costs
`4w m ||dB||+sqrt(w)m|db|`, so the square-sum is
`1536w²m²+6wm²`. Since `G<=16I`, `w>=1/16` gives precisely 1632.
Both powers used in 7.7 lie between zero and two when `2<p<3`.

The eigenvalue derivative formula gives
`|D_T lambda|²<=4lambda sum||D_jB||²<=192lambda` almost everywhere.
Together with `|v|²<=lambda^-1`, the cutoff derivative square is at most
`192/epsilon²` on the shell. Its actual source-weighted mass is at most
`4Theta(C_beta*2epsilon)^3`, yielding exactly
`6144Theta C_beta³ epsilon`. This includes a source depending on the
private variables. Null measure alone was not used as removability.

The twelve-dimensional private score of pi has norm at most 12 beta.
Cauchy–Schwarz on the twelve divergence summands, followed by the
two-term square bound, gives `24(384w²+6w)+288beta²w`, namely 7.9.
The corresponding difference constant is `24*1632=39168`, with the
second term `288beta²epsilon^(p-1)` in 7.11.

## Sobolev, law and operator scope

Each fixed-exterior private coordinate map is Haar preserving and isometric;
its pulled-back frame remains divergence free in those variables. Since the
field has no exterior component, exterior dependence of that coordinate map
does not add a moved-coordinate divergence. The proof correctly claims a
partial coefficient Sobolev derivative, not a uniform estimate for all
exterior derivatives or an unmentioned covariant derivative norm.

At finite volume and beta, Omega is smooth and strictly positive, and the
actual score bound is available. Thus L2 convergence of the fields and their
private derivatives passes the weighted integration-by-parts formula to all
smooth compact-configuration tests. The distributional derivative and the
Ward identity are legitimate on the whole space, without an extra singular
measure. The explicit cutoff computation is consistent with that conclusion.

On the dense smooth gauge-invariant domain, the half-divergence correction
makes the operator skew-symmetric in the true pi inner product. Its L2
coefficients make the action well-defined; the displayed adjoint-test
argument proves closability. Neither essential skew-adjointness nor a global
flow follows. The text correctly keeps finite Jacobian/law accumulation,
sign reversal and the target4D spectral gap unpaid.

The larger admissible p in the source derivative bound is a zero-count
substitution of the new inverse moment into the inherited SN4 proof. The
actual new statement is strong ridge removal and a legitimate weak transport
operator with no hidden singular flux.

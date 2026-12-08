# Scoped cross-review of the twist/capacity adapter

Date: 2026-12-08. Reviewed
`/workspace/scratch/2685124fbaa8/topology_detector/TWIST-CAPACITY.md`.
Same-model internal analytical review; zero additional ETD cycles. No original
author file was edited by this reviewer and no separate Monte Carlo or Lean
execution is claimed.

## Verdict

**PASS under the displayed finite conditional bilinear-action and source
contract.** The signed comparison has the correct directions. The capacity
lower bound limits the specified absolute certificate, not the true kernel
ratio. The holonomy criterion is correct, with one minor zero-edge precision
guard described below.

## Matrix identity and actual-measure Jensen comparison

For `R_v^+ = c_v I+s_v J_v` and `R_v^- = c_v I-s_v J_v`, averaging their
transported matrices gives

\[
 (c_vc_w-1)O_e-s_vs_wJ_vO_eJ_w.
\]

Expanding the stated residual expression and using `J_w^2=-I` yields exactly
this matrix. Each R is orthogonal and therefore preserves normalized S3 Haar
measure. The prescribed boundary angles send `(A,B)` to `(A,-B)` for either
sign. Fixed exterior-dependent choices are permitted; configurations of the
integrated spins cannot be used to choose the rotations without a Jacobian
and source analysis.

Both changes of variables give the same true kernel ratio. Averaging their
exponentials, using convexity pointwise, then Jensen under the **actual**
conditional `(A,B)` law gives

\[
 \log\frac{K(A,-B)}{K(A,B)}\ge B_{A,B}.
\]

Apply the same boundary-changing construction to the actual `(A,-B)` law.
Its ratio is the reciprocal, so

\[
 \log\frac{K(A,-B)}{K(A,B)}\le -B_{A,-B}.
\]

The internal rotations in the reverse comparison need not be pointwise
inverses of those in the first comparison; they are valid independent changes
of variables with the required boundary action. No identification of the two
conditional laws is made.

The norm envelope bounds the absolute value of either B by the same C, and
therefore gives `|log ratio|<=C`. An internal source requires precisely the
invariance or two-sided likelihood price stated in the document. Statements
about a conditional kernel are made on positive normalization support; a zero
frozen source multiplier does not define a conditional law.

## Capacity scale and what it excludes

For angle increments in `[-pi,pi]`,
`1-cos x>=2x^2/pi^2`. Applying this to `f=theta/pi` gives the lower bound
`2 Cap_gamma` on the cosine part of the absolute certificate.

In the stipulated band geometry, each of M columns consists of w bonds of
conductance beta between the two complete boundary layers. Cauchy--Schwarz
therefore gives energy at least `beta/w` per column. The profile `f=t/w`
attains the sum `beta M/w`; every transverse difference is zero, regardless
of the nonnegative transverse conductances. Thus the stated exact capacity is
correct. The small-increment refinement uses the correct decreasing function
`(1-cos x)/x^2`.

It follows that every certificate C in this specific absolute-envelope
family costs at least `2 beta M/w`. With `w=O(beta log M)`, that lower bound
diverges as `M/log M`. The document explicitly distinguishes this fact from a
lower bound on the actual log kernel ratio, and that distinction is essential.
Signed thermal expectations retained in the previous step may cancel. The
analysis does not exclude those cancellations, tighter estimates using more
of the actual configurations, or different transformations.

## Holonomy criterion and support qualification

The convention `J_v=P_v J_* P_v^{-1}` turns edge compatibility into commutation
of J_* with `P_v^{-1}O_eP_w`. Tree propagation proves both directions; testing
the fundamental loop generators is sufficient. The left/right quaternionic
commutant distinction is correct: two independent left quaternion units leave
right multiplication available, whereas imposing the two independent right
units as well leaves only real scalars and hence no orthogonal complex
structure.

**Minor precision guard:** TC1 permits zero conductances. Therefore the exact
support on which vanishing *weighted* residual requires compatibility is

\[
 \{e:\gamma_e\sin\theta_v\sin\theta_w\ne0\}.
\]

Excluding only the zero-sine edges is a sufficient but potentially stronger
condition when some gamma_e vanish. This has no effect on the fully isotropic
band with beta>0. The clarification was sent to the author for incorporation.

## Evidence and remaining input

This review independently redoes the finite algebra, change-of-variables
argument, inequality directions, graph capacity and holonomy equivalence.
It does not independently replay the author's check archive or claim to have
audited the full cited primary papers. No actual Wilson distributional bound
on the residual, signed expectation, or conditional reserve follows from the
review. The physical occupation and full spectral/source gates remain open.

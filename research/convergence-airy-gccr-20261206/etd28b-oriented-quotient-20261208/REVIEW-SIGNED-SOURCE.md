# Cross-review of ETD28-LS signed-source adapter

Date: 2026-12-08. Reviewer: parallel `orbit_audit` agent, same-model internal
review. Reviewed artifact:
`/workspace/scratch/2685124fbaa8/literature_signed/SIGNED-SOURCE-ADAPTER.md`.
The corresponding checker and saved `checks.json` were read. No new Wilson
sampling, external expert/model review, or Lean run is implied.

## Verdict

**PASS within the displayed source-space and orbit hypotheses.** The exact
source response, self-adjoint compression, singular-Gram treatment,
off-diagonal counterexample, and quotient transport identities are correct.
The document explicitly distinguishes unrestricted invariant sources from
physical target-label-independent local source spaces. No mathematical
correction is needed in those parts.

The factorized expression `F=s product_i xi_i` inherits the full private-weight
factorization requirement audited in `ORBIT-AUDIT.md`, Section 4. Retained
invariant sources satisfy the safe contract. Arbitrary invariant sources
coupling already-integrated private variables do not. For that larger class,
use `F=E_mu[s|I]=s K_chi/K_0` from the complete integrated kernel. Every signed
source theorem in the reviewed file remains valid with this general F.

## 1. Source response and source restrictions

For nonnegative I-measurable g with finite positive integral,

\[
 E_\mu[gs]=E_\mu[gE_\mu(s\mid I)]=E_{\rm ev}[gF],
 \qquad E_\mu g=E_{\rm ev}g.
\]

Hence the common-denominator formula and covariance correction are exact.
The square-integrable covariance bound follows directly from Cauchy--Schwarz.
The denominator is the full source mass, not a rare sector mass.

The unrestricted supremum over positive invariant g equals the essential
supremum of |F|: use nonzero-probability level sets of F or -F. Requiring
strict positivity does not change the supremum because `1_A+epsilon` is an
allowed approximation when all invariant positive sources are permitted.

This unrestricted family can depend on m through invariant combinations; the
reviewed document correctly states this. Its no-go cannot be promoted to a
physical-source no-go without proving that the selected functions are legal
Wilson endpoint observables. Gauge invariance, target-label independence,
locality, centering, and membership in the retained invariant observation
space are separate restrictions. The document retains these restrictions.

## 2. Hermitian compression and the finite source space

On the explicitly specified closed complex subspace V of `L^2(I,mu_ev)`,
orthogonal projection P_V exists. Multiplication M_F is bounded self-adjoint
because F is real and |F|<=1. For f,g in V,

\[
 \langle f,P_VM_FP_Vg\rangle
 =\langle f,M_Fg\rangle
 =\overline{\langle g,M_Ff\rangle}.
\]

Thus `T_V=P_VM_FP_V|_V` is self-adjoint. Its real quadratic-form range is
contained in [-q,q] exactly when its norm is at most q, for q>=0. The
source-weighted response for `g=|f|^2` is its Rayleigh quotient because f is
I-measurable and the two laws agree on I.

The statement is appropriately restricted to a *specified* V. A union of
local source families need not already be a closed subspace; if a closure is
used, source admissibility and density must be justified. No such physical
completion is asserted in the reviewed text.

For finite f_i, the matrices are Hermitian under the usual convention
`<f,g>=E(conj(f)g)`. Expanding `f=sum_i c_i f_i` gives exactly

\[
 \|f\|_2^2=c^*Gc,\qquad
 E(F|f|^2)=c^*Hc.
\]

Therefore `-qG <= H <= qG` is the correct condition. Testing only diagonal
entries is insufficient; the displayed 2x2 off-diagonal example demonstrates
that failure exactly.

## 3. Singular G is handled correctly

If `c in ker G`, then `0=c*Gc=||sum c_i f_i||_2^2`. The corresponding function
f_c is zero almost surely. For every coefficient vector d,

\[
 d^*Hc=E(F\overline{f_d}f_c)=0.
\]

Consequently `ker G` is contained in `ker H`. The inequalities on the full
coefficient space are equivalent to those on the quotient by `ker G`.
There is no requirement to invert G and no spurious infinite Rayleigh quotient
along its null directions. If numerical approximations to G and H are used
later, this exact null-space compatibility must be enclosed or paid; the
current document makes an exact-measure statement and does not claim such a
numerical certification.

## 4. Adversarial model and normalization

For `F=cy`, independent fair z gives centering of `f=z(1+F)` under both the
original and even laws. Direct expansion yields

\[
 E f^2=1+c^2,\qquad E(Ff^2)=2c^2,
 \qquad b_{f^2}=\frac{2c^2}{1+c^2}.
\]

In the centered basis `(z,zy)`, `G=I` and
`H=[[0,c],[c,0]]`; its eigenvalues are +/-c. The saved checker uses exact
rational arithmetic for this example and its generalized source identity.
Its model weights and normalizations are correctly enumerated. Its counts
54 models, 162 source cases and 18 matrix cases agree with the loop structure.

This example is a valid strictly positive abstract orbit regression control.
The document correctly refrains from declaring its y-dependent sources to be
legal physical Wilson sources.

## 5. Quotient involution formula

For a measurable involution J, `(mu_ev+J_*mu_ev)/2` is J-invariant. Its density
contrast delta satisfies `delta o J=-delta` almost surely. If both densities
are positive, their ratio is `(1+delta)/(1-delta)`, giving the stated tanh
formula. Even/odd decomposition of F then yields

\[
 E_{\mu_{\rm ev}}F=E_{\bar\mu}(F_+ +\delta F_-).
\]

The actual relative-density price is retained. The source identifies this as
a conditional adapter and does not claim to construct the required Wilson
involution. This qualification is correct.

## 6. Evidence boundary and conservative cycle accounting

This review checks the new elementary mathematics and the checker source.
It does not independently audit every external bibliographic statement or
re-prove the inherited Wilson geometry. No rerun is counted as mathematical
progress; the original signed-source agent's execution record is preserved.

For the separate orbit-audit stream, the conservative number of new genuine
outer ETD cycles is **zero**. The posterior/occupation identity and balanced
detector counterexample were already derived before the external binary-testing
lookup. The later sources confirmed and sharpened the audit, but were not a
clearly recorded new retrieval-triggered reattack of that obstruction.
Source-factor scope repair, constant improvement, finite replay and this
cross-review are not additional cycles. This does not change the distinct
source-weight obstruction/reattack `LS1` recorded by the signed-source stream;
root should assess that stream on its own provenance.

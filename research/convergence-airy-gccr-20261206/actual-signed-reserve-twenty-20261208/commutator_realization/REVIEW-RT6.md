# Independent team review: RT6 conditional-map gluing

2026-12-08. Reviewed `../relative_transport/REPORT.md`, RT6.1–RT6.7,
and `../relative_transport/gluing_checks.py`. This is a separate same-team
derivation and checker replay, **not an external-model review**. It counts
as **zero additional ETD cycles**. No changes to the CR main proofs were
made for this review.

## Verdict and assumptions

**No mathematical error found in the stated counterexample.** Its action,
triangular involution, full Haar Jacobian, output conditional, strict KL
positivity and the added high-beta asymptotic all check out.

The scope is a finite four-dimensional lattice with extents at least four,
the untwisted sector, all complementary links frozen to identity, and a
unit source or a positive exterior source constant in the two links. This
is the continuous canonical Wilson conditional at that exterior. It is not
an assertion that the exactly frozen exterior has positive probability or
is typical. The target differs by an exact center coboundary and therefore
does not change the global topological class. These restrictions are stated
in the report and are necessary to interpret what the counterexample proves.

## Original two-link action

The two direction-2 links separated by one step in direction 3 share exactly
one original plaquette. Its trace is
`Re(u v^(-1)) = u dot v`. Each link has five other incident faces; after
freezing their other links, these contribute `5 u_0` and `5 v_0`.
All remaining plaquettes are constants. Thus the complete conditional
exponent is exactly

\[
 S(u,v)=\beta u\cdot v+5\beta u_0+5\beta v_0.
\]

Flipping the six face signs incident to the first link gives
`S(-u,v)`. Its partition function agrees by Haar invariance, so
`q(u,v)=p(-u,v)` has no missing relative normalization. The elementary map
`G(u,v)=(-u,v)` already sends the full original conditional to this target.

## Glued map and full Jacobian

Let `H(u)=beta(5I+u)` and write `Psi_(H,K)` for RT2's exact normalized
conditional transport. The proposed map is

\[
 F(u,v)=(-u,\Psi_{H(u),H(-u)}v).
\]

Applying it twice interchanges the two fields, so the second component is
sent through the inverse CDF map and returns to `v` almost everywhere.
Both field strengths lie in `[4 beta,6 beta]`, so for `beta>0` no zero-field
exception is involved. The axes cannot be antipodal since both have a
strictly positive component in the identity direction.

In local sphere coordinates its derivative is block triangular. The
cross derivative of the second component with respect to `u` therefore
does not contribute to the determinant. The complete product-Haar
Jacobian is exactly

\[
 \log J_F(u,v)=H(u)\cdot v-H(-u)\cdot v'
              -\varphi(|H(u)|)+\varphi(|H(-u)|),
 \quad v'=\Psi_{H(u),H(-u)}v.
\]

This also follows from the exact conditional density identity in RT2.
Thus the failure does not arise from forgetting a Jacobian term.

## Image conditional and strict information cost

The first marginal of the image `nu=F_*p` is `p_u(-u)`, equal to the target
first marginal. Given output `u`, the input first coordinate was `-u`;
the conditional map sends `p_(H(-u))` to `p_(H(u))`. Consequently

\[
 \nu(du,dv)=p_u(-u)\,du\;p_{H(u)}(v)\,dv,
 \qquad
 q(du,dv)=p_u(-u)\,du\;p_{H(-u)}(v)\,dv.
\]

The exact likelihood is therefore

\[
 \log(d\nu/dq)=2\beta u\cdot v+
       \varphi(|H(-u)|)-\varphi(|H(u)|).
\]

For every unit `u` and every `beta>0`, the parameter difference is
`H(u)-H(-u)=2 beta u`, which is nonzero. A nonzero linear functional is
not constant on `S^3`; hence these two positive normalized exponential
densities are distinct. Their KL divergence is strictly positive and
finite. Integrating against the positive common first marginal proves
RT6.5. No quadrature or asymptotic approximation is needed for strictness.

Each old-neighbor conditional map is individually exact. Their simultaneous
gluing nevertheless yields the wrong conditional after the first coordinate
has changed. This refutes precisely that gluing rule; it does not invalidate
the simultaneous private-link map where conditional independence really
holds, or a correctly constructed sequential transport with updated target
conditionals and exact marginal messages.

## High-beta limit RT6.7

The added dominated-convergence proof is valid. With `x=-1+t/beta`,
`r_±=sqrt(26±10x)`, the common first marginal has the stated unnormalized
density

\[
 a_\beta(t)=e^{-5t}\frac{F_0(\beta r_-)}{F_0(6\beta)}
 \sqrt{2t-t^2/\beta}\,\mathbf1_{[0,2\beta]}(t).
\]

Since `F_0` is increasing, `a_beta <= sqrt(2t) exp(-5t)`.
Its pointwise limit is `sqrt(2t) exp(-(35/6)t)`, giving gamma shape `3/2`,
rate `35/6`, and mean `9/35` after normalization.

Decompose the conditional KL into the aligned radial KL and
`A(h_+) h_- (1-cos theta)`. RT3 bounds the first part by `3/4` because
the field-strength ratio is between `2/3` and `3/2`. Also

\[
 \cos\theta=\frac{24}{\sqrt{576+100(1-x^2)}},\qquad
 1-\cos\theta\le\frac{25}{288}(1-x^2).
\]

The angular term is at most `25t/24`, uniformly in beta. This provides an
integrable domination of the KL numerator as well as the normalization.
The pointwise limiting radial and angular terms are respectively
`(3/2)(1/2-log(3/2))` and `25t/24`. Thus the exact limit is

\[
 \frac32\left(\frac12-\log\frac32\right)+\frac{15}{56}
 =0.4096594806949\ldots.
\]

This is a finite-dimensional conditional limit, not a statement about the
physical continuum limit or actual occupation of such exteriors.

## Checker audit and replay

The checker reconstructs the original oriented plaquette words and uses
exact rational unit quaternions for the action and center-coboundary
identities. Its continuous likelihood test evaluates the entire triangular
Jacobian through the analytically established RT2 formula; it is not an
independent numerical differentiation of a six-dimensional determinant.
The analytic triangular proof above supplies that justification.

The one-dimensional quadrature formulas also check: the marginal weight is
proportional to `sin(theta)^2 exp(-5 beta x) F_0(h_-)`, and the conditional
KL is `phi(h_-)-phi(h_+) + 2 beta A(h_+) (5x+1)/r_+`. The reported two
conditional means of `v_0` use the corresponding normalized fields.

This reviewer independently replayed the **six-beta revision then present**,
with beta values `0.1, 0.5, 1, 4, 16, 64`; it exited 0 and returned
`ALL RT6 CHECKS PASS`: all 1,536 plaquette incidences, 96 exact action
assertions, 36 continuous map cases, and six continuous Haar integrations.
The final checker was subsequently extended to eight beta values. The
parent agent reports replaying that final version, SHA256
`ba08862425db96046a8be4b67023f90aa6788baea2ee3e9194f6509daafbd78e`;
this reviewer did not replay the later eight-beta revision.
Maximum inverse discrepancy was `2.33e-14`; maximum likelihood discrepancy
was `3.55e-14`. This replay adds no new assertion count or ETD cycle and is
not an interval certificate, full Wilson Gibbs sample, or probability-tail
audit.

# Independent team review of RT2 and RT4

Date: 2026-12-08. Reviewer: the `commutator_realization` agent in the same
research team. This is a separate derivation by a sibling agent, **not an
external-model review**, and counts as **zero ETD cycles**.

Reviewed `../relative_transport/REPORT.md`, especially RT2 and RT4, against
the actual conditional-route contract in
`../../ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md`, R1 and R5. The claims below
refer to mathematical proofs in those documents, not to numerical evidence
of a Wilson occupation theorem. The review did not independently reopen all
of the literature sources cited by the transport stream.

## Verdict

The conditional-star CDF construction and its likelihood formula are correct
under RT2's stated incidence, exterior-source and retained-involution
assumptions. The KL, total-variation and harmonic-overlap variational optima
in RT4 are correct. Their actual ETD30 specialization keeps the complete
second-route law, including the original projected-midpoint posterior and
cap. It does not remove the retained parity mass asymmetry.

One assumption should be explicit: the claim that inverse conditional CDFs
give an almost-everywhere **bijective** full lift uses a bijective retained
map. RT2's measurable involution is sufficient. RT4's stochastic-refresh
optimum works for any measurable retained map, but the deterministic
bijection claim should not be stated for an unrestricted noninjective map.
This clarification was sent to the transport author and parent agent.

## RT2: independent derivation

Write `q_0(x)=(2/pi)sqrt(1-x^2)` for the first-coordinate density under
probability Haar on `S^3`. Under the normalized conditional `p_H`, the
coordinate density is `q_h(x)=exp(hx) q_0(x)/F_0(h)`. Therefore the monotone
map `x'=C_(h')^(-1)(C_h(x))` obeys

\[
 \frac{dx'}{dx}=\frac{q_h(x)}{q_{h'}(x')}
 \quad\text{a.e.},\qquad
 J(u)=\frac{q_0(x')}{q_0(x)}\frac{dx'}{dx}
 =\exp\{hx-h'x'-\varphi(h)+\varphi(h')\}.
\]

The orthogonal angular map has unit spherical Jacobian. This verifies the
sign and both normalizer terms in RT2.5 directly. In particular, the
Jacobian is a **Haar** Jacobian, not the one-dimensional Lebesgue derivative
alone. Omitting the `q_0(x')/q_0(x)` factor would produce an incorrect map
weight; the report does include its effect.

The stated rotation rule is a measurable, reversible rule: away from
collinear axes it is the canonical plane rotation; at antipodal axes `-I`
has determinant `+1` in four dimensions and is its own inverse. For one
zero field, selecting the nonzero direction as the common reference axis
gives inverse maps in the two directions. With two zero fields, identity is
valid. The poles have Haar measure zero and can be assigned consistently.

The rule commutes with a *simultaneous* endpoint `SO(4)` action on the two
fields and the private link. Gauge covariance thus requires the retained
map `F` to commute with the same gauge action, as the report states. It does
not provide a gauge transformation between inequivalent global holonomies.

An especially transparent check avoids formal Jacobians altogether.
Disintegrate the actual law as

\[
 d\mu(z,u)=d\bar\mu(z)\prod_e p_{H_e(z)}(u_e)\,du_e,
 \qquad d\bar\mu=Z^{-1}e^{\bar S(z)}d\lambda(z).
\]

Every conditional is sent exactly to the conditional at `Fz`. Hence

\[
 d\widehat F_*\mu(z,u)=d(F_*\bar\mu)(z)
          \prod_e p_{H_e(z)}(u_e)\,du_e.
\]

When `F` is an involution preserving `lambda`, the likelihood ratio is
`exp(bar S(z)-bar S(Fz))`. Its conditional factors cancel identically.
Consequently KL, TV and harmonic overlap are exactly the retained marginal
quantities, including every `F_0(h_e)` factor. This proves RT2.3 and its
overlap statement without any independence assumption on the retained law.

An internal source depending on several private links would invalidate the
product disintegration. RT2 explicitly excludes using its product map in
that case. An exterior-dependent source or moved cap is part of `S_0` and
survives in the retained likelihood. The construction is therefore not an
unpaid source-removal step.

## RT4: independent variational proof

Let the full actual conditional be `p_z`, with all caps and source factors
included, and let a lift have image
`nu(dz,du)=bar nu(dz) q_z(du)`, `bar nu=F_*bar mu`. The chain rule gives

\[
 D(\mu\Vert\nu)=D(\bar\mu\Vert\bar\nu)
              +\int D(p_z\Vert q_z)\,d\bar\mu(z).
\]

This proves the lower bound, with the usual absolute-continuity convention.
The refresh kernel sending `(z,u)` to `(Fz,u')`, with `u'` drawn from
`p_(Fz)`, has output `bar nu(dz)p_z(du)`, so it attains the bound. The
refresh is an existence statement; it supplies neither an efficient sampler
nor a small retained likelihood.

For the harmonic coefficient, at fixed retained point let
`a(u)=m p_z(u)` and `b(u)=n q_z(u)`. Then

\[
 \int\frac{(a-b)^2}{a+b}\,du\ge\frac{(m-n)^2}{m+n},
 \quad
 \int\frac{2ab}{a+b}\,du\le\frac{2mn}{m+n}.
\]

The first inequality is Cauchy--Schwarz; the second follows by subtraction
from `(m+n)/2`. Equal conditionals attain equality. Similarly,
`int min(a,b) <= min(m,n)`, with equality for the common conditional, proves
the optimal total variation. Thus all three optima in RT4.2--RT4.3 are
attained by the same image law.

If `F` is an involution, choose a measurable family of conditional
isomorphisms `T_z` to a common atomless reference space. The deterministic
lift

\[
 (z,u)\longmapsto(Fz,T_{Fz}^{-1}T_z u)
\]

is an involution almost everywhere and has that same image law. Conditional
inverse CDFs give such isomorphisms for the positive finite-dimensional
densities under discussion. This construction requires the retained
involution; general stochastic refresh does not. No claim of an explicit
gauge-covariant full interacting-band map follows from this existence proof.

## Exact ETD30 specialization and its scope

With projected endpoints `c` and the first complete route fixed, ETD30 R1
gives second-route parity mean `S_1 r(c)`. The retained probabilities are
therefore `(1+t)/2,(1-t)/2`, where `t=S_1 r(c)`. A parity reversal exchanges
these two probabilities. Direct calculation gives

\[
 D_{\min}=t\log\frac{1+t}{1-t}
         =r\log\frac{1+r}{1-r},\qquad
 U_{\max}=1-r^2,\qquad O_{\max}=1-|r|.
\]

ETD30's exact identity `p_fr(c)=(1-r(c)^2)/2` gives
`U_max=2 p_fr(c)`. The first-route sign has no effect on these three values.
The second projected midpoint is an internal variable of `p_z` in this
specialization, so a saturating conditional refresh may move it according
to its **full original** midpoint posterior and cap. Fixing that midpoint
or other extra invariants would define a more constrained problem and can
increase the necessary cost. Conversely, allowing the outer projected
endpoints or first route to move escapes this fixed-retained-map theorem.

The scope is consequently sharp: exact conditional alignment can eliminate
microscopic mismatch while retaining the full parity marginal obstruction.
The result does not prove that a quotient-moving transport has large cost,
and it does not establish a physical spectral gap or actual occupation rate.

## Check accounting

This review is analytic and checks the original conditional-route
definitions. No new numerical experiments were needed, and no additional
ETD cycles are claimed. The review leaves the inherited ETD11 probability
tail and ETD29/30 short-band regime as inherited hypotheses, rather than
independently certifying them.

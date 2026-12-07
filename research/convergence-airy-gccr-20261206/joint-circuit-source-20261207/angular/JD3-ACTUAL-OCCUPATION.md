# JD3 — Pay angular occupation in the original opposite-color marginal

Date: 2026-12-07. Base: 381d76408692ff6cf1a804bfe19ef8db49d34b57.
Gate: P1-ACTUAL-RANDOM-COARSE-CIRCUIT.
Status: **PROVED-DRAFT** with **EXACT-FINITE-CERTIFICATE** scalar checks.
Dependencies: JD1–JD2; inherited ETD15 R3/R4, GR1 and MT1 for the final
projected-ratio conclusion. No Fable review, Lean replay, or physical
continuum claim.

## Trigger, primary reading and scope of the transfer

JD2 gives a nonnegative angular loss at every circuit vertex. Its outer
average cannot be replaced by independent Haar directions: integrating
one color creates the genuine factors \(\prod_x Z_4(|h_x|)\).
The obstruction is therefore conditional occupation in that correlated
marginal, not counting more nonbacktracking walks.

Read Georgii–Häggström–Maes, *The random geometry of equilibrium phases*,
arXiv:math/9905031, §4.2, Theorem 4.8 and its proof (printed pp. 21–22),
and the beginning of §5.2 on domination of dependent fields.
Primary PDF: https://arxiv.org/pdf/math/9905031 .
The transferable operation is conditional control followed by successive
conditioning, retaining dependence through the boundary. We do **not**
import Holley monotonicity for this spin system, an FKG statement for the
white marginal, or a large-parameter dependent-percolation theorem.
The lemma below is proved directly by conditional expectation.

## Frozen geometry, law and accounting

Use the original reoriented Wilson slab of JD1 and ETD15 R3. All three
transverse periods \(N_0,N_1,N_3\) are even and at least four. Transports
\(R_e\in SO(4)\) are arbitrary genuine frozen-exterior transports, all
seam labels are retained, and fundamental edge coefficients satisfy
\(0\le\beta_e\le J\). The pure homogeneous Wilson application has
\(\beta_e=\beta\le J\).

Only simple circuits \(C\) of even length \(L\ge4\) are used. In
particular the two white neighbors of each black circuit vertex are
distinct variables. Period-two parallel-edge circuits are excluded from
this strengthened estimate; their old ETD15 bound remains available.
If they are present, they must be isolated and added separately. A
length-two circuit with identical parallel transports can have zero
angular loss identically, so applying this theorem to it is false.

The positive original common law, including label mixing and all its
normalizers, is denoted \(\mu\). For each circuit edge put
\[
t_e=\tanh(\beta_e|u_x\cdot R_eu_y|).
\]
Nothing in the argument changes the background distribution, divides out
the marked scalar, or replaces \(t_e\) by its mean.

Define
\[
B=\mathbb E_{\nu_{6Je_1}}f_J(u_1)^2,\qquad Z=Z_4(6J),\qquad
k=(BZ)^{-1},
\]
\[
\bar q=m_0-m_1^2,\qquad q_*=
m_0-\frac{\tanh^2J}{2\pi},\qquad
s=1-k(2-kq_*)\frac{\bar q}{Z}.                         \tag{JD3.1}
\]
Here \(q_J(c)\), \(m_0\), \(m_1\), and \(f_J\) are from JD2.
All terms are actual one-spin Haar quantities. The later rational
certificate may replace \(B,Z,q_*\) by upper bounds and \(\bar q\) by a
lower bound, provided \(0<kq_*<1\) is checked for those chosen bounds.

## JD3.1 — A conditional mixture lemma for the actual white marginal

Condition on all white variables except a single \(u_y\), on the
exterior, and on fixed labels. Conditional further on every black spin,
the original Wilson law of \(u_y\) is \(\nu_h\), with \(|h|\le6J\).
Removing this further conditioning expresses the conditional law of
\(u_y\) as a positive mixture of such \(\nu_h\)'s. The mixture weights
depend on the conditioned variables and on the original normalizers;
they are not replaced by a reference distribution.

For a fixed unit vector \(v\), the function
\(u\mapsto q_J(|u\cdot v|)\) is nonnegative and even. JD2.1 therefore
gives, before and after taking this mixture,
\[
\mathbb E_\mu[q_J(|u_y\cdot v|)\mid
                 \text{all other white variables}]
\ \ge\ \frac{\bar q}{Z}.                              \tag{JD3.2}
\]
The same result holds for \(q_J(|A u_y\cdot B u_z|)\) whenever \(z\ne y\)
is fixed in that conditional expectation, because \(A,B\) are orthogonal.
Since this is uniform in the labels, their posterior positive mixture
can also be retained. No assertion of white-spin independence is used.

## JD3.2 — Two incident losses per selected white variable

Condition first on all white variables and the labels. The black
conditionals factor in the pure Wilson action. Each circuit black vertex
\(x\), with neighboring whites \(y,z\), gives the JD2 bound
\[
\mathbb E[t_{xy}t_{xz}\mid\text{white},\text{labels}]
\le B-\frac{q_x}{Z}=B(1-kq_x),
\qquad
q_x=q_J(|R_{xy}u_y\cdot R_{xz}u_z|).                  \tag{JD3.3}
\]
Thus
\[
\mathbb E_\mu\prod_{e\in C}t_e
\le B^{L/2}\,
\mathbb E_\mu\prod_{x\in C\cap\mathrm{black}}(1-kq_x).
                                                               \tag{JD3.4}
\]
The remaining expectation is exactly the actual white marginal.

Compress the circuit by suppressing black vertices. It becomes a cycle
on \(n=L/2\) distinct white vertices, with one \(q_x\) on each edge.
Select every other white vertex, stopping before the closing conflict.
There are \(\lfloor n/2\rfloor=\lfloor L/4\rfloor\) selected vertices.
The two incident edges at each selected vertex form an edge-disjoint
group. For odd \(n\), one leftover factor is bounded by one. When \(n=2\)
the compressed graph has two parallel edges, but the selected vertex
and its other endpoint remain distinct original white variables; both
factors form one valid group.

For a group \(q_1,q_2\in[0,q_*]\), the deterministic inequality
\[
q_1q_2\le \frac{q_*}{2}(q_1+q_2)
\]
gives
\[
(1-kq_1)(1-kq_2)
\le1-k(1-kq_*/2)(q_1+q_2).
\]
Conditional on all other white spins, (JD3.2) applies separately to both
terms. Hence the conditional mean of this group is at most \(s\).
All other group factors are measurable outside its selected white
coordinate: selected vertices are not adjacent in the compressed cycle.
Successive conditional expectation therefore yields the new theorem
\[
\boxed{\quad
\mathbb E_\mu\prod_{e\in C}t_e
\le B^{L/2}s^{\lfloor L/4\rfloor}.
\quad}                                                \tag{JD3.5}
\]

The proof does not require the selected spins to be independent after
integrating the black color, nor does it require the different groups'
unselected neighbors to be distinct. Shared unselected neighbors remain
conditioned when each selected coordinate is integrated.

## JD3.3 — Original projected ratio and comparable-box gate

Let
\[
v=\sqrt B\,s^{1/4}.
\]
Since \(L\) is even,
\(\lfloor L/4\rfloor\ge L/4-1/2\). Therefore
\[
\mathbb E_\mu\prod_{e\in C}t_e\le s^{-1/2}v^L.        \tag{JD3.6}
\]
The factor \(s^{-1/2}\) is necessary when \(L\equiv2\pmod4\).
Retaining ETD15's conservative circuit factor four and its unchanged
nonbacktracking overcount gives, if \(5v<1\),
\[
r_{\rm slab}:=\left|\frac{K_-}{K_+}\right|
\le \min\!\left\{
1,\ \frac{4N_0N_1}{5}\,s^{-1/2}
       \frac{(5v)^{N_3}}{1-5v}\right\}.               \tag{JD3.7}
\]
This is uniform over the frozen exterior and transports. Under the
inherited MT1 assumptions, the neutral original Wilson imbalance obeys
\[
b\le r_{\rm slab}^{N_2}.                              \tag{JD3.8}
\]
The static-background sum uses its actual positive even-trace weights;
the uniform conditional bound permits that sum without discarding any
relative scalar. The new result is an improvement to the **moment
weight** of actual circuits; the enumeration in (JD3.7) is unchanged.

For comparable growing boxes at fixed bare \(\beta\le J\), the
right-hand side tends to zero. No step states that a fixed physical
coarse action has entered this window.

## JD3.4 — Paid center-even background adapter

Suppose the pair action has an additional common log weight \(\Psi\).
Require \(\Psi\) to be invariant under every ordinary center sign and
every changed seam label, so the inherited projective rank comparison is
unchanged. Also require its oscillation when changing one spin with all
others fixed to be at most \(\omega\), uniformly for both colors.
This is a conditional assumption on a proposed coarse action, not a
claim that Wilson RG already produces one.

Each black conditional moment now costs at most \(e^\omega\).
Even if \(\Psi\) couples black coordinates, successive conditioning is
legal because each circuit black factor depends only on that black
coordinate once the whites are fixed; the bound in (JD3.3) is uniform in
the other black variables. On the white side the even lower bound costs
\(e^{-\omega}\), including after the actual conditional mixture.
Thus define
\[
s_\omega
=1-e^{-\omega}k(2-kq_*)\frac{\bar q}{Z},\qquad
v_\omega=e^{\omega/2}\sqrt B\,s_\omega^{1/4}.         \tag{JD3.9}
\]
The conclusions become
\[
\mathbb E_\mu\prod_{e\in C}t_e
\le(e^\omega B)^{L/2}s_\omega^{\lfloor L/4\rfloor},
\]
and (JD3.7) holds with \(s,v\) replaced by \(s_\omega,v_\omega\).
A deterministic upper bound \(E\ge e^\omega\) can be used in both places:
\[
s_E=1-\frac{k(2-kq_*)\bar q}{ZE},\qquad
(5v_E)^4=625B^2E^2s_E .
\]

Sources supported only in the frozen exterior cost nothing in this
conditional calculation. Other sources must either fit this explicit
oscillation assumption while preserving the center/mark reference, or
be handled by a separate source-dependent comparison. Center-sensitive
long loops, interactions depending on changed marks, and a marked
scalar cannot be renamed \(\Psi\) to bypass their price.

## Exact rational certificates and meaningful comparison

The script jd_checks.py contains no Monte Carlo. Its exact part uses
Fraction arithmetic, outward Taylor/Bessel-series tails and a rational
Machin enclosure for \(\pi\). Floating disk quadrature is separately
labelled diagnostic in JD-CHECKS.json and is not used for acceptance.

At \(J=44/125=0.352,\ \omega=0\), outward rational inputs are
\[
\begin{split}
B&=\frac{663899521}{15625000000},\\
Z&=\frac{1671382671837}{10^{12}},\\
\bar q_{\rm lower}&=\frac{8105550199}{10^{12}},\\
q_{*,\rm upper}&=\frac{11627013577}{10^{12}}.
\end{split}
\]
The exact comparisons in the script give
\[
625B^2s=0.9868604038\ldots<1,\qquad
5v<997/1000,\qquad s^{-1/2}<107/100.                  \tag{JD3.10}
\]
The decimal is only a display of an exact rational comparison. In
contrast a separate rational **lower** bound gives
\[
25B_{\rm true}>1.0604850885\ldots>1,
\]
so the old one-axis untyped gate genuinely fails at this certified point.
The increase is from the previous sufficient \(\beta\le0.343\) window
to \(\beta\le0.352\), without claiming this is an optimal threshold.
For \(\beta\le J\) use \(f_\beta\le f_J\) and \(|h|\le6J\) directly;
no monotonicity of the composite function \(s(J)\) is presumed.

At \(J=.353\) this particular conservative certificate fails. That does
not refute either the exact circuit moment or the Wilson theory.

For one finite calibration, set all four periods to \(8192\). The
rational simplified upper bound from (JD3.7) is
\[
\frac{4(8192)^2}{5}\frac{107}{100}
\frac{(997/1000)^{8192}}{3/1000}
<0.391624<\frac12.
\]
Consequently \(b<2^{-8192}\) under MT1. This is an analytic finite
certificate on a large abstract torus, not a simulation of that torus.

For the paid-background adapter, \(J=3/10,\ \omega=37/100\) also passes:
\[
625B^2E^2s_E=0.9766252318\ldots<1,\qquad
5v_E<0.994105.
\]
The old OSC-EVEN gate fails, since its independently certified lower
bound is \(25B_{\rm true}e^\omega>1.0525214787\ldots\).
This exhibits a real gain in allowed conditional oscillation, not an
arbitrary adjoint-background guarantee.

### Certificate primitives

For \(0\le x\le J<1\),
\[
Q(x)=x-x^3/3\le\tanh x\le
P(x)=x-x^3/3+2x^5/15,
\]
and \(Q(x)\ge0\). The upper inequality follows by Riccati comparison from
\[
P'+P^2-1=x^6(85-20x^2+4x^4)/225\ge0.
\]
The lower follows from
\((\tanh x-Q(x))'=x^2-\tanh^2x\ge0\).
Even Haar moments are \(\mathbb E w^{2n}=\mathrm{Catalan}(n)/4^n\).
All tilted polynomial integrals are positive moment series with signed
polynomial coefficients handled by separate interval endpoints.
For the angular variance lower bound use
\[
\bar q\ge \mathbb E Q(J|w|)^2-[\mathbb E P(J|w|)]^2.
\]
For the uniform angular upper bound use
\[
q_*\le \mathbb E P(J|w|)^2-Q(J)^2/(2\pi).
\]
The first expression is positive at the certified points; this positivity
is checked exactly rather than inferred from decimal quadrature.

## Adversarial boundary and next gate

1. This theorem needs two distinct neighboring white variables. Applying
   it to an aligned period-two parallel-edge circuit is false.
2. Frozen aligned white configurations can have every \(q_x=0\).
   The gain is distribution-averaged under the original common law,
   not a pointwise improvement at fixed projective configuration.
3. Arbitrary strong center-even pinning can destroy the gain; \(\omega\)
   must be paid. The rank comparison alone does not pay that occupation.
4. The comparison is not a weak-coupling bridge. As \(J\to\infty\),
   \(B\to1\), \(Z_4(6J)\) grows as a constant times
   \(e^{6J}J^{-3/2}\), and \(1-s=O(Z^{-2})\) because \(q_*\) and
   \(\bar q\) are bounded. Thus the guaranteed angular gain disappears
   and \(5v\to5\), outside the criterion.
5. Analogous angular occupation exists on \(S^1\). This improvement is
   a strong-coupling original-law SU(2) estimate, not by itself the
   non-Abelian versus U(1) infrared discriminator.
6. The four-direction local formula from JD2 is not promoted to a
   two-circuit typed global estimate here. Shared-vertex/overlapping
   white-group bookkeeping would require a further genuine cycle.

The next substantive gate is still an actual fixed-physical coarse
Wilson/source law with controlled center-sensitive residuals and
conditional angular occupation stronger than this bounded-field
comparison. P1, P2 and P3 remain OPEN.

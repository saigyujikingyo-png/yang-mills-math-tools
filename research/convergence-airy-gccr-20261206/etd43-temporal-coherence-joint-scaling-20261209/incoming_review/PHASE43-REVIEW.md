# Incoming ETD43-PHASE-RESPONSE: radial formula and overlap review

Date:2026-12-09. Reviewer: joint_cold workstream, same team and same model.
Review/import event count: **0**. Verdict: **no substantive mathematical
blocker in the displayed R(t),O(t),Q(t) formulas or stated order of limits**,
conditional on the inherited complete fixed-square cold theorem.

## Identity and read scope

Read the entire materialized file
`etd43-phase-response-20261209/README.md` from proof commit
`80eb471246021fc86e2d274e01e9be60a3b6bed2`.
Reviewed content SHA256:
`240fe0d28c21615d865388ec826c53dd8f26d120ffcd8ce8d4417c9b391b929a`.

Also read our TT1-CDF-PHASE-TEMPORAL-RESPONSE.md in full and compared
TT2-MIXED-LOCAL-PROBES-MISS-THE-VACUUM.md, read in full in the preceding
review. This review does not re-prove the inherited full Hilbert–Schmidt
cold theorem. No new numerical run, external-model audit, source retrieval
or Lean invocation was made. The incoming check.py, phase.py and their
data are absent from the materialized single-file packet, so their
execution and decimal values have **not** been replayed or independently
certified here.

## 1. The exact matrix agrees with the existing actual-square matrix

The incoming fusion formula is

\[
G_{ij}=c_i^2c_j^2\sum_{l=|i-j|,\,2}^{i+j}
\frac{2(l+1)e^{-\beta}I_{l+1}(\beta)}{\beta}.
\]

Using `2(l+1)I_(l+1)/beta=I_l-I_(l+2)`, its sum telescopes to

\[
c_i^2c_j^2e^{-\beta}
\left[I_{|i-j|}(\beta)-I_{i+j+2}(\beta)\right],
\]

which is precisely TT1(1.1). The exact character matrix, its physical
class space, complete cold kernel and radial spectrum are inherited common
inputs and must not be counted again as a new finite-square gap theorem.

With x=(n+1)/sqrt(beta), the cold kernel is proportional to
`exp[-3(x²+y²)/2] sinh(xy)` on x,y>0. If
`f_0(x)=C x exp[-sqrt(2)x²]`, integration against this kernel uses

\[
\int_0^\infty y e^{-s y^2}\sinh(xy)dy
=\frac{\sqrt\pi\,x}{4s^{3/2}}e^{x^2/(4s)},
\qquad s=\frac32+\sqrt2.
\]

The identity `3/2-1/(4s)=sqrt(2)` verifies the proposed Perron shape.
There is no missing radial x or y factor.

## 2. R(t): the determinant and angular factors check

The normalized vacuum bridge has radial weight proportional to

\[
xy e^{-s(x^2+y^2)}\sinh(xy).
\]

For a three-dimensional centered Gaussian pair X,Y with density
proportional to `exp[-s(|X|²+|Y|²)+X dot Y]`, angular integration produces
`sinh(xy)/(xy)` and the two radial volume elements supply x²y².
Their product is exactly the displayed radial bridge weight.

For each coordinate pair use the quadratic-form matrix

\[
B_s=\begin{pmatrix}s&-1/2\\-1/2&s\end{pmatrix},
\qquad D=\det B_s=s^2-\frac14=4+3\sqrt2.
\]

Multiplication by `exp[it(|Y|²-|X|²)]` changes the diagonal entries to
s+it and s-it, and hence the determinant to D+t². Taking the ratio of
the normalized two-variable Gaussian integrals and multiplying the three
coordinate contributions gives

\[
\boxed{R_\infty(t)=\left(1+\frac{t^2}{D}\right)^{-3/2}.}
\]

There is one harmless terminology issue in the incoming prose: B_s is the
matrix in the exponent `exp(-z^T B_s z)`. Under the conventional definition
`exp(-z^T Pz/2)`, the **precision** matrix is P=2B_s. Calling B_s the
quadratic-form matrix would remove this possible factor-two ambiguity.
The actual integral and determinant-ratio formula in the note are correct;
this is not a mathematical blocker and no incoming content was edited.

## 3. O(t), centering and the small-phase limit check

Integrating out Y gives the X marginal proportional to

\[
\exp[-(s-1/(4s))|X|^2]
=\exp[-2\sqrt2|X|^2].
\]

Its squared-radius characteristic function is
`[2sqrt(2)/(2sqrt(2)-it)]^(3/2)`. Taking its squared modulus proves

\[
\boxed{O_\infty(t)=\left(1+\frac{t^2}{8}\right)^{-3/2}.}
\]

For a unit vector v and the normalized operator T=G/lambda_0 with
`T Omega=Omega`, let c=<Omega,v>. Expanding the centered quadratic form
gives exactly

\[
\frac{\langle v-c\Omega,T(v-c\Omega)\rangle}
{\|v-c\Omega\|^2}
=\frac{\langle v,Tv\rangle-|c|^2}{1-|c|^2}.
\]

Thus Q=(R-O)/(1-O) is correctly a nonvacuum Rayleigh witness when O<1.
It supplies `Q<=q_1`, a lower witness on the unknown supremum q_1; it
does not upper-bound that full nonvacuum norm or certify a gap.

For t nonzero, D>8 implies R>O and 0<O<1, so the limiting quotient is
well-defined and positive. Expanding at zero gives

\[
R=1-\frac{3t^2}{2D}+O(t^4),\qquad
O=1-\frac{3t^2}{16}+O(t^4),
\]

and therefore

\[
\boxed{\lim_{t\to0}Q_\infty(t)
=1-\frac8D=17-12\sqrt2=(3-2\sqrt2)^2.}
\]

This equals the inherited complete second radial eigenvalue ratio. The
centered derivative of the phase is proportional to
`(x²-E_(f0²)x²)f_0`, exactly the first nonconstant radial Hermite/Laguerre
mode. That verifies the claimed saturation mechanism, rather than merely
matching two constants. At t=0 itself the quotient remains0/0 until this
continuous limiting value is assigned. The formulas are even in t; their
large-|t| behavior also consistently gives Q->0.

## 4. Embedding and order of limits

On the existing step intervals
`[n/sqrt(beta),(n+1)/sqrt(beta))`, the multiplier is
`exp[it(n+1)²/beta]`. For every fixed x>0 it converges to `exp(itx²)`
and has modulus one. Dominated convergence therefore proves strong
multiplier convergence in L²; the shift from n to n+1 is harmless.

If embedded Perron vectors f_beta converge in norm to f_0, then

\[
\|U_\beta f_\beta-Uf_0\|_2
\le\|f_\beta-f_0\|_2+\|(U_\beta-U)f_0\|_2\longrightarrow0.
\]

Inherited complete operator-norm convergence, together with a positive
limiting Perron eigenvalue, then passes the Rayleigh quotient and overlap
to R_infty,O_infty. For fixed nonzero t, the limiting denominator1-O is
strictly positive and Q converges as well. This argument does not require
convergence of unbounded second moments at finite beta.

The note correctly takes beta->infinity for fixed graph and fixed t,
followed by t->0. Uniform control for beta-dependent t, growing geometry,
or the simultaneous Wilson beta(a) path has not been proved. Its separate
general B statement is valid when B is selfadjoint on the physical Hilbert
space and `Omega in Dom B` with positive variance: norm differentiability
gives the centered tangent `i(B-<B>)Omega`, and boundedness of G/lambda_0
pays the quotient limit. Physical/gauge admissibility of B must remain
part of that hypothesis.

## 5. Deduplication against TT1 and TT2

| Component | Relationship to this packet | Disposition |
|---|---|---|
| Exact actual four-link G, thermal rescaling, Mehler/radial spectrum | Same inherited input used by TT1 and earlier BW3/ETD39 | Preserve attribution; zero new credit for these foundations. |
| Equal-charge probabilities can have different phases and temporal responses | Existing CBDV/BCV/TBC obstruction family | Not a new general wrong-phase or histogram insufficiency theorem. |
| Incoming quadratic phase `exp(it(n+1)²/beta)` with closed R(t),O(t),Q(t) | Distinct observable calculation from TT1's exact CDF/polygon phase | Preserve as a separately identified phase-family calculation; do not rename it TT1 or claim our script reproduced it. |
| TT1 CDF phase | Exactly orthogonal at each finite beta; limit uses the Gamma CDF and a complete Laguerre expansion for arbitrary fixed integer time N | The incoming phase has nonzero overlap and must center it; its closed determinant formula does not replace TT1's phase or its spectral-tail budget. |
| TT2 | A connected L by L planar graph, actual admitted first physical excitation, and all displayed local mixed magnetic/kinetic probes under ordered cold/large-L limits | Incoming square phase does not supply TT2's state admission, growing geometry, mixed probes or quantitative ell^-3 local insensitivity. No duplicate theorem. |

The shared Gaussian/radial mechanism is not specific to non-Abelian mass
generation. The note correctly retains Maxwell and massive Gaussian
controls, keeps the full-graph charge matrix merely PSD rather than
entrywise positive, and treats collective phase response as a witness
whose orthogonal complement still requires a bound.

## Disposition

Preserve the incoming README additively as a scoped PROVED-DRAFT companion,
with its own reported execution provenance. This review adds no ETD count
and certifies no absent numerical archive. Neither the local closed formula
nor the general small-phase identity closes the complete fixed-physical-time
nonvacuum norm, vacuum preparation, or four-dimensional mass gap.

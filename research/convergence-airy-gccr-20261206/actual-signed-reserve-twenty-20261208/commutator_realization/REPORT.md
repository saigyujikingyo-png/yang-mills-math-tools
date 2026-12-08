# CR1–CR5: actual private-link commutator channels and the surviving twist scalar

2026-12-08. Baseline `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`.
Five linked retrieval-and-reattack events; their triggers were recorded in
`EVENTS.json` before the corresponding searches. Finite analytic statements
are **PROVED-DRAFT**. The joint low-staple estimate additionally inherits
ETD11's unaudited corrected-face joint-tail theorem and is **CONDITIONAL**.
Continuous numerical checks are diagnostics, not interval certificates.
No outside-model review, Lean run, interacting Wilson Gibbs simulation,
physical spectral gap, or continuum construction is claimed.

**Concurrent-result note.** After these five returns and their checks were
completed, the live branch advanced to `0329d83` with
`ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md`. Its R1–R4 independently overlap
our all-representation long-loop Haarization, paid joint commutator-word
comparison, and surviving sector-scalar obstruction. No exclusive novelty
is claimed for those overlapping conclusions. Its conditional complement
decoder and entropy obstruction go beyond our frozen-exterior example;
they were read for scope, not independently recertified here. CR1–CR2 add
the exact actual microscopic residual-commutator formula and its
common-measure suppression; CR5 records an explicit arbitrary-positive
probe insertion theorem. Reading this concurrent result and the sibling
transport review add zero ETD cycles to the five recorded derivations.

## Contract and result

We keep the actual four-dimensional SU(2) Wilson measure, probability Haar,
corrected plaquette traces `W_p`, all twists and source factors. A set `P` of
private links must satisfy the exact incidence condition: **no original
plaquette contains two links of P**. The ETD27 checkerboard is one example;
separated straight lines used in CR5 are another. The nonnegative source
must be measurable with respect to the frozen complement when conditional
independence is invoked. An additional explicitly displayed terminal probe
weight is allowed after the joint law is computed. Other sources require a
new conditional integral, not a free independence assumption.

The main positive result is that many actual, weakly fluctuating private
links can produce a uniformly near-Haar **group-valued observable** after
`ell=O(beta log(1/delta))` factors. Four such disjoint products genuinely
realize a double-commutator observable with a paid `(1±delta)^4` density
comparison. They can even be chosen as actual based Wilson loops. The
negative result is equally necessary: this actual non-Abelian smoothing
does not remove the class-dependent exterior/radial partition scalar.
An explicit original-Wilson frozen exterior retains target bias
`tanh(beta M)` while all these conditional word laws agree in the two
classes. Thus the target topology embedding, not availability of nearly
Haar non-Abelian variables, is the unresolved step.

## CR1 — exact actual heat-bath conjugation and microscopic suppression

### Trigger and distillation

The inherited ETD28 independent-Haar double-commutator bound `1/3` has no
automatic actual Wilson realization. A flat exterior gives a strong
single-link heat bath. We retrieved the actual staple reduction in
Bazavov–Berg–Heller, hep-lat/0510108v2, §II equations (2)–(4),(9), setting
the adjoint coupling to zero, and the NIST integral/asymptotic formulas
10.32.2–3 and 10.40.1. The following conjugation and commutator calculation
is derived here; the source's numerical algorithm or adjoint approximation
is not used.

### Theorem CR1.1 (original conditional residual law)

Freeze the complement `z` of P, including all class labels. In the
orientation of each link write its six corrected staples as unit
quaternions `v_{e,j}` so that its full contribution is

\[
 u_e\cdot H_e,\qquad H_e=\beta\sum_{j=1}^6v_{e,j},\quad
 h_e=|H_e|\le6\beta.
\]

For `h_e>0`, let `V_e=H_e/h_e` and `P_e=U_e V_e^{-1}`. Under endpoint gauge
changes `V_e` transforms exactly as `U_e`, so `P_e` transforms by
conjugation at the initial vertex. Fix paths made only of frozen links to
transport these residuals to a common root. Their laws are unchanged by
these fixed conjugations. Then the residuals are **conditionally independent**
with densities

\[
 f_h(P)=\frac{e^{h\operatorname{Re}P}}{F_0(h)},\qquad
 F_0(h)=\frac{2I_1(h)}h.
\tag{CR1.1}
\]

At `h=0`, choose any frozen staple as `V_e`; the residual is exactly Haar.
This convention is gauge covariant and avoids division by zero. No original
interaction has been dropped: the no-shared-plaquette condition makes the
conditional exponent a sum of one-link exponents.

Let `rho_n` be the irreducible representation of dimension n and put
`a_n(h)=I_n(h)/I_1(h)` for h>0, `a_1(0)=1`, `a_n(0)=0` for n>1. Then

\[
 \mathbb E_h\rho_n(P)=a_n(h)I_n.
\tag{CR1.2}
\]

Indeed centrality and Schur's lemma reduce this to a character integral.
With eigenangle theta, probability Haar has radial density
`(2/pi) sin^2(theta) dtheta`, and

\[
 \int e^{h\cos\theta}\chi_n(\theta)\,dP
 = I_{n-1}(h)-I_{n+1}(h)=\frac{2nI_n(h)}h.
\]

The equality follows directly from `2 sin(theta)sin(n theta)` and the
Bessel integral; the last equality is the Bessel recurrence (or an
integration by parts). Divide by `F_0(h)` and n.

For a complex 2 by 2 matrix X, the scalar/traceless splitting gives

\[
 \mathbb E_h[PXP^{-1}]
 =\frac{\operatorname{Tr}X}{2}I
  +a_3(h)\left(X-\frac{\operatorname{Tr}X}{2}I\right),
 \qquad a_3(h)=1-\frac{4A(h)}h,
 \quad A(h)=\frac{I_2(h)}{I_1(h)}.
\tag{CR1.3}
\]

The traceless representation is the dimension-three adjoint representation.

### Corollary CR1.2 (two actual private residuals)

For two residuals P,Q with parameters h,k, transported to the same root,

\[
 \boxed{\mathbb E[1-\operatorname{Re}[P,Q]\mid z]
       =\frac34(1-a_3(h))(1-a_3(k))
       =\frac{12A(h)A(k)}{hk}.}
\tag{CR1.4}
\]

All zero arguments are continuous limits, `A(h)/h -> 1/4`.
To prove this, write `Q=q_0+q_vec`. Formula (CR1.3) gives
`E_P Re(P Q P^-1 Q^-1)=q_0^2+a_3(h)|q_vec|^2`, while
`E|q_vec|^2=(3/4)(1-a_3(k))`, since `chi_3(Q)=4q_0^2-1`.
The deficit lies between zero and 3/4. At `h=k=0` it is 3/4, as for two
independent Haar inputs. In a flat frozen exterior `h=k=6 beta`, and

\[
 \mathbb E[1-\operatorname{Re}[P,Q]\mid z_{\rm flat}]
 =\frac{1}{3\beta^2}+O(\beta^{-3}).
\tag{CR1.5}
\]

Consequently no cutoff-independent microscopic commutator deficit can hold
uniformly in the actual frozen exterior. This is a conditional statement,
not a claim that exactly flat fields have positive Wilson probability.

## CR2 — actual probability of weak staples and the microscopic occupation obstruction

### Trigger and distillation

CR1 did not determine actual exterior probabilities. We retrieved Biskup's
primary exposition of reflection positivity, Theorem 5.8 and its full
reflection Cauchy–Schwarz proof on printed pp.50–52, and reopened the
actual corrected-face law and tail proof in ETD11 R1. The public theorem
requires reflection positivity; it does not prove ETD11's twist-gluing
hypotheses for us. We therefore keep that input conditional. The following
witness transfer is new to this stream and uses the actual law, not a
product replacement.

Assume first only the actual source-free mean-energy estimate

\[
 \mathbb E(1-W_p)\le C_E/\beta.
\tag{E}
\]

One may use the inherited `C_E=C_beta=48+4log(6pi)+6log(beta)+log64`.
Any independently established improved actual energy constant may replace
it, with its own geometry and prior assumptions. We do not claim its proof
as a CR cycle.

### Theorem CR2.1 (low-staple witnesses)

For every realized link `u_e`,

\[
 h_e\ge u_e\cdot H_e
 =\beta\left(6-\sum_{p\ni e}(1-W_p)\right).
\tag{CR2.1}
\]

Thus for `0<=kappa<6`, the event `h_e<=kappa beta` forces
`sum_{p ni e}(1-W_p)>=6-kappa` and at least one of its six actual corrected
faces has deficit at least `d_kappa=1-kappa/6`. Hence

\[
 \boxed{\Pr(h_e\le\kappa\beta)
 \le \min\left(1,\frac{6C_E}{(6-\kappa)\beta}\right).}
\tag{CR2.2}
\]

For a deterministic private pair, split at `h,k >= 3 beta`. On the good
set (CR1.4) is at most `12/(9 beta^2)` because `A<=1`; on its complement
it is at most 3/4. The union bound and (CR2.2) yield

\[
 \boxed{\mathbb E(1-\operatorname{Re}[P,Q])
 \le\min\left(\frac34,
       \frac{4}{3\beta^2}+\frac{3C_E}{\beta}\right).}
\tag{CR2.3}
\]

This is now an actual common-measure result. Inherited `(E)` makes the
right side `O(log(beta)/beta)`; an actual `C_E=O(1)` input makes it
`O(1/beta)`. It applies to deterministic pair families by averaging. A
positive density of pairs with fixed non-Abelian commutator deficit is
therefore excluded in this microscopic residual observable. It does not
exclude longer products or correlated quotient dynamics.

If, additionally, ETD11's joint corrected-face bound holds for every
specified set S,

\[
 \Pr(1-W_p\ge d\text{ for all }p\in S)\le p_\beta(d)^{|S|},
 \quad p_\beta(d)=\min(1,e^{-\beta d/4+C_\beta}),
\tag{JT}
\]

then for every subset E of the private links,

\[
 \boxed{\Pr(h_e\le\kappa\beta\text{ for all }e\in E)
 \le [\min(1,6p_\beta(1-\kappa/6))]^{|E|}.}
\tag{CR2.4}
\]

Each weak staple has a witness face. There are at most `6^|E|` witness
choices, and all witnesses are distinct because no face contains two
private links. Apply (JT) to each specified choice and sum. There is no
independence claim about the exterior or the h's.

For example, on any deterministic adjacency graph of private links with
maximum degree Delta>=2, the standard rooted-tree count bounds the number
of connected n-sets containing a fixed root by `(4 Delta)^(n-1)` (depth-first
plane-tree encoding suffices). If q denotes the bracketed quantity in
(CR2.4), then

\[
 \Pr(\text{some weak connected component has at least }n\text{ vertices})
 \le |P|(4\Delta)^{n-1}q^n.
\tag{CR2.5}
\]

A connected component of size at least n contains a connected n-subset.
At fixed kappa<6 and stipulated `beta~c log(1/a)`, q is a positive power
of a times a logarithmic factor. Thus weak-staple clusters do not provide
macroscopic connected reservoirs in this specified bounded-degree graph.
This is conditional on (JT), not a theorem about every possible coarse
commutator graph. Do not apply (E) or (JT) after arbitrary exterior freezing,
fixing nonzero twists, or inserting an uncontrolled source tilt.

There is also a sharp actual microscopic asymptotic, still **conditional
on (JT)**. For any deterministic distinct private pair, suppose the actual
mean bound has `C_E=o(beta)` and the inherited constants in (JT) obey
`C_beta=O(log(beta))`. Then

\[
 \boxed{\mathbb E[1-\operatorname{Re}[P,Q]]
       =\frac{1+o(1)}{3\beta^2}.}
\tag{CR2.6}
\]

Indeed (CR2.1), `h<=6 beta`, and the actual mean-energy bound imply
`h/beta -> 6` in probability, and likewise for k. On `h,k>=3 beta`,
the scaled conditional mean `12 beta^2 A(h)A(k)/(hk)` is bounded by
`4/3` and converges in probability to `1/3`. Its expectation therefore
converges to `1/3`. By (CR2.4) for single links, the complementary event
has probability at most `12 p_beta(1/2)`, so its scaled contribution is
at most `9 beta^2 p_beta(1/2) -> 0`. This proves the formula in the actual
common law without independence of the two frozen staple fields. The
uniform inputs also permit cutoff-dependent deterministic pairs on
admissible lattices. This consequence of the same witness argument adds
no new ETD cycle; without (JT), the separate mean-only bound (CR2.3) is
the conclusion available here.

## CR3 — uniform actual convolution smoothing without weak-staple events

### Trigger and distillation

CR2 blocks a positive density of Haar-like individual private stars. We
therefore attacked products of many genuinely independent conditional
residuals. Retrieved Borda, arXiv:1906.09432v1 §2.1 and the Fourier
calculation in the proof of Proposition 7, plus Hornik–Grün's Bessel ratio
bounds and their small/large argument proofs. Only convolution of
independent **conditional** variables is transplanted. No iid hypothesis
is made for the exterior parameters. A simple Riccati bound below gives a
self-contained uniform estimate rather than relying on an asymptotic
random-walk mixing theorem.

### Theorem CR3.1 (all-representation conditional density bound)

Let `P_1,...,P_ell` be distinct private residuals, each moved to the same
root by frozen transports, with arbitrary actual `0<=h_j<=6 beta`. Their
product X has a central probability density

\[
 p_z(X)=\sum_{n\ge1}n\left(\prod_{j=1}^{\ell}a_n(h_j)\right)\chi_n(X).
\tag{CR3.1}
\]

For beta>0 set

\[
 t_\beta=\frac{4\beta}{4\beta+1},\quad z_\ell=t_\beta^\ell,
 \quad E(z)=\frac{1+z}{(1-z)^3}-1.
\]

Then, uniformly in the actual frozen exterior, labels and normalized
staple directions,

\[
 \boxed{\|p_z-1\|_\infty\le E(z_\ell).}
\tag{CR3.2}
\]

**Proof.** For integer nu>=1, the Bessel ratio `r_nu=I_(nu+1)/I_nu`
satisfies

\[
 r_\nu'=1-r_\nu^2-(2\nu+1)r_\nu/h,
 \qquad r_\nu(h)=\frac{h}{2\nu+2}+O(h^3).
\]

Put `a=nu+1/2` and `u(h)=h/(h+a)`. At a hypothetical first crossing
`r_nu=u`, the right side of the ratio equation is
`-a^2/(h+a)^2`, whereas `u'=a/(h+a)^2>0`. The initial strict inequality
`r_nu<u` can therefore never be lost. Consequently

\[
 0<r_\nu(h)<\frac{h}{h+\nu+1/2}
 \le\frac{6\beta}{6\beta+3/2}=t_\beta,
 \qquad a_n(h)=\prod_{\nu=1}^{n-1}r_\nu(h)\le t_\beta^{n-1}.
\]

Each independent product multiplies Fourier coefficients. Since
`|chi_n|<=n`, the Fourier series converges uniformly absolutely, and

\[
 |p_z-1|\le\sum_{n\ge2}n^2 z_\ell^{n-1}
 =\frac{1+z_\ell}{(1-z_\ell)^3}-1.
\]

The density is positive because it is the convolution of the original
positive conditional densities; positivity is not inferred termwise.
Haar uniqueness identifies the convergent Fourier sum with that density.
The h=0 case is immediate, as one Haar factor makes the product Haar. QED.

For `0<delta<1`, `E(z)<=8z` for `0<=z<=1/8`. Thus

\[
 \boxed{\ell\ge
 \left\lceil\frac{\log(8/\delta)}{\log(1+1/(4\beta))}\right\rceil
 \quad\Longrightarrow\quad 1-\delta\le p_z\le1+\delta.}
\tag{CR3.3}
\]

This requires `O(beta log(1/delta))` private factors. It is a bound for a
specific observable; it neither resamples the entire band independently
nor establishes a physical transfer spectral gap.

A simpler adjoint reserve is also exact. Since
`A(h)=h/[4+h I_3(h)/I_2(h)]` and `0<I_3/I_2<1`,
`a_3(h)<=h/(h+4)<=6 beta/(6 beta+4)`. For two disjoint products of lengths
ell_1,ell_2,

\[
 \mathbb E[1-\operatorname{Re}[X,Y]\mid z]
 =\frac34\left(1-\prod_{j\in X}a_3(h_j)\right)
             \left(1-\prod_{j\in Y}a_3(h_j)\right)
 \ge\frac34(1-r^{\ell_1})(1-r^{\ell_2}),
 \quad r=\frac{6\beta}{6\beta+4}.
\tag{CR3.4}
\]

Thus a definite non-Abelian commutator fluctuation can be produced on
`ell_i~beta` from the **actual conditional residual law**, even though
CR1–CR2 suppress each microscopic commutator.

### Corollary CR3.2 (paid double-commutator density)

Use four disjoint product groups satisfying (CR3.3), and form
`C=[X_1,X_2][X_3,X_4]`. Denote by `p_2` the inherited probability-Haar
double-commutator density (ETD28-C). Conditional on z its actual density g
satisfies the measure, hence a.e. density, bounds

\[
 (1-\delta)^4p_2(C)\le g_z(C)\le(1+\delta)^4p_2(C).
\tag{CR3.5}
\]

Indeed the four-input joint density lies between `(1±delta)^4` relative
to Haar^4, and pushforward preserves inequalities. This pays a genuine
joint-law comparison; correct separate Haar marginals alone would not do.

## CR4 — actual scalar obstruction to interpreting the word as target topology

### Trigger and distillation

CR3 supplies a real joint-law realization of an almost-Haar word. It still
does not identify that word with the target twist. We retrieved Lévy,
arXiv:math-ph/0501014v1, Theorem 4.1 and its proof (including the
Haar-preserving fat-graph changes of variables in Proposition 4.7), plus
the conditional bridge factor in Lemma 3.7. The lesson used here is exact:
a surface-word representation retains its topology-dependent partition
factor. The paper's two-dimensional heat-kernel reduction is **not**
assumed for four-dimensional Wilson interactions.

### Theorem CR4.1 (sector scalar and a genuine Wilson counterexample)

Now freeze the complement z but leave the target label m free with equal
bare prior. At any fixed other label k, exact private-link integration is

\[
 K_m(z)=B(z)e^{S_{{\rm out},m}(z)}
             \prod_{e\in P}F_0(h_{e,m}(z)).
\tag{CR4.1}
\]

Here B includes any allowed common exterior source; retain any m-dependent
source explicitly instead if one is admitted. All character laws in CR3
are **normalized conditional on m,z**. If a word C has normalized density
`g_{m,z}`, its full joint mass is

\[
 K_m(z)g_{m,z}(C)\,dC\,dz.
\tag{CR4.2}
\]

No estimate of `g_{m,z}` can discard `K_m(z)`.

To make this a concrete source-free original-Wilson obstruction, set
`B=1` and take the standard
`t_23` twist stack of A=M=N0 N1 plaquettes at the double wrap, and choose P
so that **none of those twisted plaquettes contains a private link**.
This is possible for checkerboard links in bands separated from the twist
junction, and for the loops below. Set every retained link to I and
condition the other labels to zero. Then all six staples of every private
link are I in both target classes, so `h_{e,0}=h_{e,1}=6 beta`. The only
class action difference is the retained stack:

\[
 \boxed{K_0(z_I)/K_1(z_I)=e^{2\beta A},\qquad
 \mathbb E[s\mid z_I]=\tanh(\beta A).}
\tag{CR4.3}
\]

Every normalized residual-word law, of any admissible product length, is
identical for m=0 and m=1. Choose the length from CR3 to make it as close
to Haar, or to the double-commutator law, as desired. The target bias still
approaches one. At fixed finite beta all these kernels are continuous in
the retained links; any strict failure margin persists in an open
neighborhood with positive actual Wilson mass. This does not establish
that the neighborhood has substantial mass as the cutoff changes.

The counterexample refutes the all-exterior implication “actual
near-Haar non-Abelian word implies small target-class bias.” It does not
refute a paid change of quotient variables that also moves the retained
twist detector. Such a transformation must carry the full factor
`K_m(z) dz`, its cap/source weights and its Jacobian. Merely adding
auxiliary nearly Haar variables cannot do this.

## CR5 — genuine loop realization, a contracted probe, and the ultraviolet test

### Trigger and distillation

One possible objection to CR4 is that the smoothed residual word is not a
physical loop. We retrieved the actual SU(2) multihit formula and its
no-common-plaquette restriction in Pennanen–Green–Michael,
hep-lat/9804004v1 §2.3 equation (7), and Lüscher's *Computational
Strategies in Lattice QCD*, §3.3.2 equations (3.29)–(3.30), including the
explanation of the outer partition factors. This leads to an exact
full-distribution loop result and then a new probe bound, while retaining
the scalar obstruction.

### Theorem CR5.1 (conditional full distribution of an actual Wilson loop)

Let C be a based lattice loop. Assume it traverses each selected private
link exactly once (either orientation), and all its remaining links are
frozen. The whole private set still has no shared plaquette. Replace each
private `U_e` by its frozen normalized staple `V_e`; call the resulting
loop holonomy `H_C^0(z)`. Then

\[
 \boxed{\mathbb E[\rho_n(H_C)\mid z]
       =\left(\prod_{e\in C\cap P}a_n(h_e)\right)
          \rho_n(H_C^0).}
\tag{CR5.1}
\]

For reversed occurrences use `E rho_n(U_e^-1)=a_n rho_n(V_e^-1)`.
Conditional independence permits successive integration of the matrix
product, and every mean scalar commutes with the remaining factors.
Equivalently, the distribution of `H_C` is the central convolution of the
selected residual laws followed by translation by `H_C^0`. Fixed gauge
transports and the loop's orientation are retained exactly. In particular,
(CR3.2)–(CR3.3) hold for its density relative to Haar without any
centrality requirement on that translated density.

An explicit four-loop geometry is available on a large rectangular
4-torus. Take four rectangles in the (0,2) plane at `x1=0,2,4,6`, `x3=0`.
Each has length ell in direction 0 and width 2 in direction 2. On the side
`x2=0`, mark its ell direction-0 links private. Require `N0>ell+1`,
`N1>=8`, `N2,N3>=4`. Collinear links on one side never lie in the same
plaquette, and distinct marked sides have transverse separation at least
two. Connect their basepoints to one common root using frozen paths.
Each based loop then uses a disjoint private set once. All transverse
plaquettes and staples remain in the action. The union satisfies the
required exact incidence condition.

### Theorem CR5.2 (actual non-Abelian commutator-probe contraction)

Let `H1,...,H4` be four such loops with at least the length in (CR3.3), and
put `C=[H1,H2][H3,H4]`. For any common nonnegative terminal function
`W_z(U)` with nonzero finite integrals, introduce a **probe sign** sigma,
with equal bare prior, by inserting `W_z(sigma C)` into the original
Wilson integral. This sign is a new observable coupling and is **not**
identified with the original target twist m. Let `Z^probe_±` denote these
two actual unnormalized integrals, including the full original outer law
and any admitted common exterior source. Then

\[
 \boxed{\left|\frac{Z^\mathrm{probe}_+-Z^\mathrm{probe}_-}
 {Z^\mathrm{probe}_++Z^\mathrm{probe}_-}\right|
 \le q_\delta:=\tanh\!\left(\operatorname{arctanh}\frac13
                            +4\operatorname{arctanh}\delta\right)<1.}
\tag{CR5.2}
\]

**Proof.** Given the full exterior and original labels, the four actual
loop variables are independent and each density lies in `[1-delta,1+delta]`.
Thus (CR3.5) applies to their commutator word even though their individual
densities are translated. The inherited Haar density obeys
`1/2<=p_2(U)/p_2(-U)<=2`. Hence the actual ratio is between the reciprocal
bounds with upper value `2[(1+delta)/(1-delta)]^4`. After substituting
`U=sigma C`, both probe integrals use the identical `W_z(U)`. The
pointwise odds estimate gives (CR5.2), and uniformity in the frozen
exterior allows integration with its **unchanged actual** scalar mass.
An arbitrary positive common W is allowed; it is not neglected when
normalizing the newly tilted law. QED.

For example, delta=1/32 gives a numerical bound about 0.44. This is a
nonperturbative bound for an explicitly defined observable insertion in
the actual Wilson theory. It is not a theorem about a topological defect,
a physical transfer eigenvalue, or a local continuum field.

### The mandatory ultraviolet and Abelian controls

For the fundamental trace of a single such loop, (CR5.1) gives the exact
conditional identity

\[
 \mathbb E[\operatorname{Re}H_C\mid z]
 =\left(\prod_{e\in C\cap P}A(h_e)\right)
       \operatorname{Re}H_C^0,
 \qquad
 |\mathbb E\operatorname{Re}H_C|\le t_\beta^\ell.
\tag{CR5.3}
\]

This estimate counts the loop's private links, not its enclosed area or
physical separation. At fixed physical loop length, `ell~a^-1` and
`beta~c log(1/a)`, it tends to zero from ultraviolet line fluctuations.
After dividing by the exact multihit scalar
`prod A(h_e)`, the remaining matrix observable is `H_C^0`, a function of
the retained field, and no contraction of that retained observable has
been proved. This is the original scalar/quotient issue in a physical-loop
form. The division is used only to identify the mechanism; no source norm
bound or permitted rare denominator is inferred from it.

For U(1), the same no-shared-plaquette conditional integration gives
`E exp(i theta_e)=I_1(h_e)/I_0(h_e)` times the frozen staple phase. The same
Riccati argument with nu>=0 bounds this ratio by
`h/(h+1/2)<=12 beta/(12 beta+1)`, so bare-loop smoothing on O(beta) factors
also occurs there. Nevertheless every U(1) commutator is exactly one, and
the probe with `W(U)=exp(t Re U)` has bias `tanh(t)`, which can approach
one. Thus the commutator-probe contraction is a genuinely non-Abelian
mechanism, whereas private-link/bare-loop smoothing alone is group-blind
and cannot diagnose a physical mass gap.

## Remaining quantitative gate

The completed result is an actual continuous-Haar realization of a useful
non-Abelian *probe* channel, with uniform all-representation density
bounds and no uncontrolled exterior independence. The remaining gate is
**P1-TARGET-COMMUTATOR-EMBEDDING-WITH-SCALAR**: construct a genuine
quotient/topology map that places the original m dependence into the same
corrected terminal word while retaining or bounding the full scalar
`exp(S_out,m) prod F0(h_e,m)`, all source/cap factors and any Jacobian.
CR4 prevents declaring that embedding from the loop distribution alone.

The result can coexist with ETD30 row-loss/cut occupation, ETD29 weak
reserve and ETD28B oriented-source requirements. It supplies neither their
actual mesoscopic occupation nor complete physical source coverage.
Physical time, neutral/electric spectra, spatial extension and the
continuum nonperturbative dynamics remain OPEN.

## Executed checks

`OPENBLAS_NUM_THREADS=1 python checks.py` exited 0. The stored log and
CHECKS.json report: 23,040 original four-dimensional plaquette incidences,
96 private six-face stars and 96 loop-private occurrences; 240 exact
Fraction quaternion/gauge identities, 240 exact word reorderings,
300 exact positive-mixture odds inequalities and 40 exact retained-scalar
counterexamples. The latter use exp(beta)=2, so no floating exponential is
needed. These are finite certificates of the stated algebra/geometry, not
certificates for the full Wilson law.

Continuous diagnostics used 14 one-link Haar integrals and 10 commutator
integrals (320-point radial Gauss quadrature, with exact degree-two sphere
axis integration). Maximum absolute errors against the analytic formulas
were 3.331e-16 and 4.441e-16. There are also 1,200 floating star-witness
checks, 2,400 Bessel-ratio checks and 12 conditional density grids with
513 angle points each. The 120-mode grid has an analytic geometric tail
majorant at most 3.58e-177 for these parameters; floating arithmetic itself
is not interval enclosed. No Monte Carlo estimate of mesoscopic occupation
or physical mass is included.

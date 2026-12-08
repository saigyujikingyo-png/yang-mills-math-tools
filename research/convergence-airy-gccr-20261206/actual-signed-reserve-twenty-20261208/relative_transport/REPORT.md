# Relative transport: bounded work and exact conditional SU(2) lifts

Baseline `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`, 2026-12-08.
Statuses below are **PROVED-DRAFT** finite identities unless explicitly marked
conditional or diagnostic. This document does not prove actual mesoscopic
occupation, physical spectral coverage, or the continuum mass gap.

## Contract

Use the original positive pooled Wilson measure, with equal bare target prior,
actual other label weights and all original cap/exterior factors. For a
conditional ETD30 doubled-route law retain the exact projected midpoint cap.
A source can be frozen in the exterior; otherwise it belongs to the density
and to every change-of-variables likelihood. Nothing below assumes that the
actual exterior or distinct bands are independent. An auxiliary transport is
not physical Hamiltonian time.

## RT1 — bounded harmonic work overlap

Let `mu` be any one of these actual probability laws and let `F` be a measurable
involution reversing the specified sign `s`. Let `nu=F_*mu` and assume mutual
absolute continuity for the displayed finite logarithms. Put

\[
 W=\log\frac{d\mu}{d\nu},\qquad
 U_F=\int\frac{2\,d\mu\,d\nu}{d\mu+d\nu}
     =\mathbb E_\mu\frac{2}{1+e^W}.
 \tag{RT1.1}
\]

The last integrand lies in `[0,2]`; its expectation lies in `[0,1]`.
Then

\[
 \boxed{|\mathbb E_\mu s|^2\le1-U_F,\qquad
 \frac{U_F}{2}\le1-\operatorname{TV}(\mu,\nu)\le U_F.}
 \tag{RT1.2}
\]

For the first inequality, write densities `p,q` against a common measure.
Since `E_nu s=-E_mu s`, Cauchy--Schwarz gives

\[
 |\mathbb E_\mu s|^2
 =\frac14\left(\int s(p-q)\right)^2
 \le\frac12\int\frac{(p-q)^2}{p+q}
 =1-U_F.
\]

The overlap comparison follows pointwise from
`min(p,q) <= 2pq/(p+q) <= 2 min(p,q)`. For an actual ETD30 conditional route,
this gives

\[
 1-|r(c)|\ge 1-\sqrt{1-U_F(c)}\ge U_F(c)/2,
 \tag{RT1.3}
\]

and the corresponding actual posterior row average is a valid row-loss lower
bound. The first route and any invariants conditioning `F` must be retained
exactly as in ETD30. This is not an occupation theorem.

If the base measure is `F`-invariant and the full density is `e^S/Z`, then
`W=S-S∘F`, including log source factors. The fluctuation identity is

\[
 \mathbb E_\mu g(-W)=\mathbb E_\mu[e^{-W}g(W)].
 \tag{RT1.4}
\]

With `mu_ev=(mu+F_*mu)/2`, `a=W/2`, one equivalently has

\[
 U_F=\mathbb E_{\mu_{ev}}\operatorname{sech}^2a,
 \qquad \operatorname{KL}(\mu\Vert F_*\mu)
 =\mathbb E_{\mu_{ev}}[2a\tanh a].
 \tag{RT1.5}
\]

These prove that mean signed entropy is only a sufficient test. On two
`F`-orbits give `mu_ev` masses `1-epsilon,epsilon`, and take `a=0` on the
first and `a=±L/2` on the second. With `epsilon=L^{-1/2}`,
`U_F=1-epsilon+epsilon sech²(L/2) -> 1`, whereas
`KL=epsilon L tanh(L/2) -> infinity`. All probabilities are positive at
finite `L`. This counterexample does not assert that this tail occurs in
Wilson; it excludes treating a large average work as proof of small overlap.

Source mechanism: Crooks (1999), Section II likelihood reversal; Hahn--Then
arXiv:0904.0625v3 Section II, equations (2)--(8), harmonic overlap. Our
stationary involution proof above does not import a dynamics or mixing claim.

## RT2 — exact continuous conditional-star lift

Freeze retained variables `z`, including the actual labels. On an ETD27
checkerboard set of private links the full density has the exact form

\[
 d\mu(z,u)=Z^{-1}e^{S_0(z)}
   \prod_{e\in P} e^{H_e(z)\cdot u_e}\,d\lambda(z)\,du_e.
 \tag{RT2.1}
\]

Here `du_e` is probability Haar on `S³`, and `H_e` is the actual weighted
six-staple vector. The private links are conditionally independent because
no original plaquette contains two of them. An internal source breaking this
factorization must be included in a joint conditional law; (RT2.1) cannot then
be used as a product formula. Define

\[
 \varphi(h)=\log F_0(h),\quad
 p_H(u)=\exp[H\cdot u-\varphi(|H|)],\quad
 \bar S(z)=S_0(z)+\sum_e\varphi(|H_e(z)|).
\]

Let `F` be a measurable involution of the retained variables preserving
`lambda`, reversing the target sign, and keeping the private-link incidence
set. It may move projected endpoints; any factors changed by doing so must
be in `S_0`. There is a measurable involutive lift

\[
 \widehat F(z,u)=(Fz,\{\Psi_{H_e(z),H_e(Fz)}(u_e)\}_e)
 \tag{RT2.2}
\]

which transports every normalized conditional exactly. Its **full likelihood**
is independent of all private links:

\[
 \boxed{\log\frac{d\mu}{d\widehat F_*\mu}(z,u)
       =\bar S(z)-\bar S(Fz).}
 \tag{RT2.3}
\]

This is an actual continuous group change of variables; it is not an exchange
of raw gauge coordinates. In particular its harmonic overlap, TV and KL are
exactly those of the integrated retained marginal and its `F` image.

### Explicit covariant map

For `H=hn`, `H'=h'n'`, choose the canonical orthogonal rotation `R(n,n')`
which rotates the oriented plane spanned by `n,n'` from `n` to `n'` and fixes
its orthogonal complement. At `n'=-n`, choose `R=-I`; at `n'=n`, choose `I`.
Then `R(n',n)=R(n,n')^{-1}` and the rule commutes with simultaneous `SO(4)`
rotations. Discontinuity at the antipodal pair is harmless for a measurable
change of variables. When one field vanishes use the nonzero field direction
as both axes; when both vanish use the identity.

Write `u=x n+sqrt(1-x²) omega`, with `omega` on the orthogonal `S²`.
Under `p_H`, the density of `x` is

\[
 f_h(x)=\frac{2}{\pi F_0(h)}e^{hx}\sqrt{1-x^2},\quad -1<x<1,
\]

and `omega` is uniform, independently of `x`. Its continuous strictly
increasing CDF `C_h` defines

\[
 x'=C_{h'}^{-1}(C_h(x)),\qquad
 \Psi_{H,H'}(u)=x'n'+\sqrt{1-x'^2}\,R(n,n')\omega.
 \tag{RT2.4}
\]

The inverse is `Psi_(H',H)` almost everywhere. Thus the lift is an involution
and is covariant under the actual endpoint `SO(4)` action on the staples.
This covariance statement assumes `F` itself transforms the retained data
covariantly; it does not license replacing two globally different holonomies
by a coordinate rotation.

The Haar Jacobian satisfies

\[
 \log J_{H,H'}(u)=H\cdot u-H'\cdot\Psi(u)
                 -\varphi(h)+\varphi(h').
 \tag{RT2.5}
\]

Indeed `p_H(u)=p_H'(Psi(u)) J(u)`. Substitution in the transformed density
cancels all `u`-dependent action and Jacobian terms, leaving (RT2.3). A
non-Haar-preserving exterior map has its own exact Jacobian in (RT2.3).

For pure orientation changes with equal `h`, `x'=x`; the map is just `R` and
its conditional likelihood cost is zero. Thus the raw relative-gauge lock is
removed at the level of each fully paid conditional star. The remaining
normalizer `varphi(h)` is essential and has **not** been bounded or deleted.

Source mechanism: Jarzynski arXiv:cond-mat/0109461v1 equations (3)--(17),
including the Jacobian and the perfect-map constant-work statement. The
sphere CDF construction and equivariance are derived here. The original
Rosenblatt primary PDF endpoint did not expose readable text in this session;
it is not counted as a proof read.

## RT3 — normalized radial closeness does not control the retained scalar

After aligning the two axes by `R`, the relative entropy of normalized
single-star conditionals with strengths `h,h'>0` is exactly

\[
 D(h\Vert h')=\varphi(h')-\varphi(h)-(h'-h)A(h),
 \quad A=I_2/I_1.
 \tag{RT3.1}
\]

For every `h>0`,

\[
 0\le A(h)<1,\qquad A(h)\ge1-\frac{3}{2h}.
 \tag{RT3.2}
\]

Positivity and the upper bound follow from the positive sphere integral;
`A'=Var_(p_h)(x)>=0`. Bessel recurrences give
`A'=1-A²-3A/h`. The function `g=1-3/(2h)` is nonpositive up to `h=3/2`.
For `h>=3/2`, at a possible first crossing `A=g`,
`A'-g'=3/(4h²)>0`, so the solution cannot cross below `g`.
Integrating `A` in (RT3.1) gives the all-strength bounds

\[
 D(h\Vert h')\le
 \begin{cases}
 \frac32(h'/h-1),&h'\ge h,\\
 \frac32\log(h/h'),&h'\le h.
 \end{cases}
 \tag{RT3.3}
\]

Consequently a bounded relative change of the field strength can have bounded
normalized conditional information cost uniformly in beta. In fact, for fixed
`c>0`,

\[
 D(h\Vert ch)\longrightarrow\frac32(c-1-\log c),
 \qquad h\to\infty.
 \tag{RT3.4}
\]

This follows from `varphi(h)=h-(3/2)log h+(1/2)log(2/pi)+O(1/h)` and
`A(h)=1-3/(2h)+O(1/h²)`.

But the actual star scalar has a different scale. The existing legal flat
holonomy hybrid has staple lists `(I,I,I,I,I,I)` and `(I,I,I,I,I,i)`:
`h=6 beta`, `h'=sqrt(26) beta`. With `c=sqrt(26)/6`,

\[
 \varphi(6\beta)-\varphi(\sqrt{26}\beta)
 =(6-\sqrt{26})\beta-\frac32\log\frac6{\sqrt{26}}+O(1/\beta).
 \tag{RT3.5}
\]

The normalized conditionals have bounded aligned relative entropy, and RT2
can transport them *perfectly*, while this local integrated weight penalty
diverges linearly. The likelihood of the perfect map contains exactly the
scalar (RT3.5). This is a counterexample to deleting a partition factor merely
because its normalized conditional law is easily transported.

The staple configuration is inherited from the ETD28 quotient/commutator
packet's genuine flat toron hybrid. This is a statement about one actual local
Wilson integral. All other factors changed by a global swap must still be
retained. We do **not** claim that (RT3.5) is the total full-band cost or that
this exterior is typical. U(1) has the same phenomenon with its own radial
Bessel factor, so this is not a specifically non-Abelian mass mechanism.

Primary mathematical input: NIST DLMF 10.29.1--2, 10.32.2, 10.40.1. The
ODE comparison and the finite-beta relative-entropy bound are derived above.

## RT4 — variational optimum of every fixed-retained-map transport (zero-count refinement)

The product assumption of RT2 is unnecessary for the following theorem.
Disintegrate the **full actual** positive law as

\[
 \mu(dz,du)=\bar\mu(dz)\,p_z(du),
\]

where `u` may include an entire interacting band, and `p_z` includes every
private source and cap factor. For the stochastic statement fix a measurable retained map `F`; set `bar nu=F_*bar mu`. The deterministic bijective-lift claim below assumes `F` is a measurable involution/bijection, as in RT2.
Every deterministic or stochastic lift that projects to `F` has an image law
`nu(dz,du)=bar nu(dz) q_z(du)`. For such a law,

\[
 \boxed{D(\mu\Vert\nu)=D(\bar\mu\Vert\bar\nu)
       +\int D(p_z\Vert q_z)\,d\bar\mu(z).}
 \tag{RT4.1}
\]

This follows by multiplying the marginal and conditional density ratios and
integrating their logarithms. It remains true with the usual infinite-value
convention. Therefore

\[
 \inf_{\text{all lifts of }F}D(\mu\Vert\nu)
 =D(\bar\mu\Vert F_*\bar\mu).
 \tag{RT4.2}
\]

The infimum is attained by the exact conditional refresh: after sending `z`
to `Fz`, draw `u'` from the original conditional `p_(Fz)`. This is a stochastic
transport, not a claim about its computational mixing time. For positive
smooth finite-dimensional band densities, inverse conditional CDFs also give
an almost-everywhere bijective lift with the same equality; RT2 gives an
explicit covariant version for independent stars. The general existence
claim does not supply a tractable or covariant full-band map.

The same common-conditional lift attains the optimal total variation and
harmonic overlap:

\[
 \inf_{\rm lifts}\operatorname{TV}(\mu,\nu)
 =\operatorname{TV}(\bar\mu,F_*\bar\mu),\qquad
 \sup_{\rm lifts}U(\mu,\nu)=U(\bar\mu,F_*\bar\mu).
 \tag{RT4.3}
\]

The TV lower bound follows by projection. For the harmonic term, at a fixed
`z` let the two joint densities be `a(u),b(u)`. Cauchy--Schwarz yields
`int (a-b)^2/(a+b) >= (int a-int b)^2/(int a+int b)`; use
`2ab/(a+b)=(a+b)/2-(a-b)^2/[2(a+b)]`. Equality holds for common conditionals.

In particular keep the actual ETD30 projected endpoints `c` and first route
fixed, and require every lift to reverse the terminal parity. The second-route
projected midpoint may be refreshed, but only from its full original capped
conditional law, not from a fresh product-Haar law. The retained
marginal is the two probabilities `(1+r)/2,(1-r)/2`, up to a harmless fixed
first-route sign. Thus the best possible conditional quantities are

\[
 \boxed{
 D_{\min}=r\log\frac{1+r}{1-r},\quad
 U_{\max}=1-r^2=2p_{\rm fr}(c),\quad
 O_{\max}=1-|r|.}
 \tag{RT4.4}
\]

This proves **optimality**, not just a lower bound: exact full conditional
refresh saturates the data-processing price. In the ETD29/30 short-band
regime, the inherited actual small-frustration estimate therefore defeats
*every* fixed-projected-endpoint conditional flow, including nonlinear flows
which perfectly remove all microscopic gauge mismatch. The no-go is scoped
to those fixed endpoints; it says nothing against a genuine transport of the
projected quotient law or signed cancellation between different quotient
points. Computing the conditional refresh itself requires the unknown actual
band conditional and is not a free algorithmic primitive.

Source mechanism: van Erven--Harremoës arXiv:1206.2459v2 Proposition 1,
Theorems 1 and 9 / Example 2, proofs of conditional data processing; the
2024-04-02 erratum was also read. We use strictly positive finite Wilson
laws, so its singular-component issue does not arise. The chain decomposition,
attainment, harmonic equality, and Wilson application are proved here.

## RT5 — moving endpoints must move robust holonomy data

Let `z=z(omega)` be retained quotient data in a metric space `(Z,d)`.
Let `D:Z->[-1,1]` be a gauge-invariant detector with Lipschitz constant `L>0`.
Suppose under the specified **actual original** law

\[
 \mu\{sD(z)\ge c\}\ge1-\epsilon,\qquad c>0.
 \tag{RT5.1}
\]

Consider any deterministic or stochastic parity-reversing transport with
joint law `Gamma(domega,domega')`, first marginal `mu`, second marginal `nu`,
and `s(omega')=-s(omega)` almost surely. Write `tau=TV(mu,nu)`. Then

\[
 \boxed{\Gamma\{d(z,z')\ge2c/L\}\ge(1-2\epsilon-\tau)_+,}
 \tag{RT5.2}
\]
\[
 \mathbb E_\Gamma d(z,z')\ge\frac{2c}{L}
       (1-2\epsilon-\tau)_+.
 \tag{RT5.3}
\]

Proof: the first endpoint is in the good detector set with probability at
least `1-epsilon`; the second is in that same set with probability at least
`1-epsilon-tau`, by the actual total variation comparison. Both are good
with probability at least `1-2epsilon-tau`. Since their true signs differ,
their detector values differ by at least `2c`; apply the Lipschitz bound.
This is a support/marginal coupling obstruction; it uses no class-mass
normalization or rare-class denominator.

### Actual retained holonomy specialization

For the retained loops used in the ETD28 quotient detector, let `a,b in SU(2)`
be the two based holonomies and set

\[
 D(a,b)=\operatorname{Re}(aba^{-1}b^{-1}).
\]

On the flat retained configurations where that detector applies,
`D=(-1)^m=s`. We do not assume this remains an accurate detector on all
physical-scale configurations. The robust hypothesis is exactly (RT5.1),
which must be proved in the original law at the intended scale.

Use the quotient chord metric

\[
 d_H([a,b],[a',b'])=\inf_{g\in SU(2),\,\eta_1,\eta_2=\pm1}
 \left(\|a-\eta_1ga'g^{-1}\|+\|b-\eta_2gb'g^{-1}\|\right).
 \tag{RT5.4}
\]

A telescope of the four unit quaternion factors gives

\[
 |D(a,b)-D(a',b')|\le2(\|a-a'\|+\|b-b'\|).
\]

Conjugation and either center sign leave `D` unchanged, so the same inequality
holds with `2d_H`. Therefore the actual transport must obey

\[
 \boxed{\Gamma\{d_H(z,z')\ge c\}\ge(1-2\epsilon-\tau)_+.}
 \tag{RT5.5}
\]

A transformation that only changes local gauge coordinates has `d_H=0` and
therefore `tau>=1-2epsilon`; its overlap is at most `2epsilon`. Thus cheap
raw gauge alignment cannot be the endpoint-moving escape from RT4 when the
retained detector is reliable. A useful map must change genuine retained
holonomies on substantial mass, while preserving or paying the actual full
source/cap density.

This is **not an action barrier**. The flat representatives `(a,b)=(I,I)` and
`(i,j)` have detector values `+1` and `-1`, respectively. In their appropriate
center-twisted sectors both can have zero corrected Wilson curvature. Their
macroscopic holonomy displacement does not imply positive action cost.
The unpaid physical task is an actual low-work transport between the
corresponding neighborhoods, or signed quotient cancellation, with their
true entropic volumes and all retained weights.

Source mechanism: after the Villani PDF failed to open, D. A. Edwards (1978),
*On the existence of probability measures with given marginals*, Theorem 3.1,
Corollary 3.2 and Proposition 3.3 with proofs (pp.55--58), were retrieved.
The relevant mechanism is incompatibility between a restricted transport
support and prescribed marginals. Equations (RT5.2)--(RT5.5) are direct finite
bounds proved here, not an application of an unverified full duality theorem.

## RT6 — exact local conditional maps cannot be glued across interacting colors

**Status: PROVED-DRAFT, a genuine original isotropic Wilson conditional
counterexample.** This return was made after reading the incoming ETD31
long-holonomy transport result at `0329d83`. It does not recount ETD31's actual
Haarization, word flip, scalar entropy or microscopic-complement decoder.

Take a periodic four-dimensional lattice with every extent at least four.
Keep two parallel direction-2 links `u,v` one step apart in direction 3, and
freeze every other original link to `I`, with untwisted center record. Exactly
one plaquette contains both variables. Each link belongs to six plaquettes,
so there are five additional `u` faces and five additional `v` faces. Up to
the frozen constant, the **full original conditional action** is

\[
 S(u,v)=\beta u\cdot v+5\beta u_0+5\beta v_0,
 \quad p(u,v)=Z^{-1}e^{S(u,v)}.
 \tag{RT6.1}
\]

No neighboring Wilson factor has been deleted. These two links lie in
opposite checkerboard colors. The usual two-variable Haar base is retained.
An exterior source is constant under these two variables.

Consider a deliberately benign target

\[
 q(u,v)=p(-u,v).
 \tag{RT6.2}
\]

It corresponds to toggling the six center signs on the faces incident to the
first link, an exact center coboundary. It does **not** change the global
topological class. Its partition function is exactly `Z`, and the correct
full Haar-preserving transport is simply `G(u,v)=(-u,v)`. Any rule intended
for a much harder topological change should pass this elementary control.

Both following maps are individually **perfect normalized full-conditional
transports evaluated at the old neighbor**:

- For `u|v`, use `u->-u`: its target conditional field is the negative of
  the original field `beta(v+5I)`.
- For `v|u`, use the RT2 map
  `v->Psi_(H(u),H(-u))(v)`, where `H(u)=beta(5I+u)`.

Glue them using their old contexts:

\[
 F(u,v)=\left(-u,\Psi_{H(u),H(-u)}(v)\right).
 \tag{RT6.3}
\]

This is a measurable triangular **involution**. Its complete Haar Jacobian
is exactly the Jacobian of the displayed `v` map, since `u->-u` is Haar
preserving and triangularity accounts for the dependence of the second map
on `u`. Thus the following failure is not caused by omitting a cross Jacobian
or by a noninvertible proposed move.

Let `nu=F_*p`. The `u` marginal of both `nu` and `q` is `p_u(-u)`. But their
normalized conditional distributions are

\[
 \nu(dv\mid u)=p_{H(u)}(v)\,dv,
 \qquad q(dv\mid u)=p_{H(-u)}(v)\,dv.
 \tag{RT6.4}
\]

Indeed an input with first variable `-u` is sent to `u`, while the second
map transports the input `p_(H(-u))` into `p_(H(u))`. The desired target at
the **new** first variable is instead `p_(H(-u))`. Consequently

\[
 \boxed{D(\nu\Vert q)
 =\int p_u(-u)D\big(p_{H(u)}\Vert p_{H(-u)}\big)\,du>0
 \quad\text{for every }\beta>0.}
 \tag{RT6.5}
\]

Strictness is immediate: `H(u)-H(-u)=2 beta u` is nonzero for every unit
quaternion `u`; the two positive exponential-family densities are distinct.
The log likelihood is explicitly

\[
 \log\frac{d\nu}{dq}(u,v)
 =2\beta u\cdot v+\varphi(|H(-u)|)-\varphi(|H(u)|).
 \tag{RT6.6}
\]

Thus individually exact conditional overlaps, even together with a valid
combined involution and its full Jacobian, do not yield a correct global
transport across interacting colors.

### A nonvanishing weak-coupling error, proved by dominated convergence

The mismatch persists as `beta->infinity`:

\[
 \boxed{\lim_{\beta\to\infty}D(\nu\Vert q)
 =\frac32\left(\frac12-\log\frac32\right)+\frac{15}{56}
 =0.4096594806949\ldots.}
 \tag{RT6.7}
\]

Here is a direct one-dimensional justification. Let `x=u_0`,
`r_\pm=\sqrt{26\pm10x}`, `h_\pm=beta r_\pm`, and set `t=beta(1+x)`.
The exact common first-coordinate marginal of `nu,q`, after dropping its
normalizing constant, becomes

\[
 a_\beta(t)=e^{-5t}\frac{F_0(h_-)}{F_0(6\beta)}
      \sqrt{2t-t^2/\beta}\,\mathbf1_{0\le t\le2\beta}.
\]

Since `h_-<=6 beta`, this is bounded by `sqrt(2t)e^(-5t)` independently
of beta. DLMF's fixed-order Bessel asymptotic gives the pointwise limit
`sqrt(2t)exp[-(35/6)t]`. Thus the normalized marginal tends to the gamma
law of shape `3/2` and rate `35/6`, with mean `9/35`.

The conditional KL in (RT6.5) is

\[
 k_\beta(x)=\varphi(h_-)-\varphi(h_+)
       +2\beta A(h_+)\frac{5x+1}{r_+}.
\]

Its radial part is at most `3/4` by RT3, since both field strengths are
between `4 beta` and `6 beta`. For the angular part,

\[
 \widehat H(u)\cdot\widehat H(-u)=\frac{24}{r_+r_-},\quad
 1-\frac{24}{r_+r_-}
 \le\frac{25}{288}(1-x^2).
\]

Indeed `r_+r_-=sqrt(676-100x²)>=24`, and rationalizing the difference gives
the bound. Since `A<=1`, `h_-<=6 beta` and `beta(1-x²)<=2t`,

\[
 0\le k_\beta(x)\le\frac34+\frac{25}{24}t.
\]

This gives an integrable dominating function for `a_beta k_beta`, as well
as for `a_beta`; its limiting normalizer is nonzero. At fixed `t`, expanding
`h_-=6 beta-5t/6+O(beta^-1)` and
`h_+=4 beta+5t/4+O(beta^-1)` in the displayed exact formula gives

\[
 k_\beta(-1+t/\beta)\longrightarrow
 \frac32\left(\frac12-\log\frac32\right)+\frac{25}{24}t.
\]

Dominated convergence and `E t=9/35` prove (RT6.7). This is a finite-dimensional
conditional high-beta limit, not the physical continuum refinement.

### Correct gluing rule and research implication

A triangular transport must match a target *marginal* first and then the
actual target conditional given the **updated** previous variables. In this
control, `u->-u` already transports the first marginal correctly and already
sends the full law to `q`; the second update must be the identity. Applying
another old-context conditional correction breaks the successful map.

The ETD27 private-star theorem is unaffected because its simultaneous links
are genuinely conditionally independent. Iterating that construction across
colors requires the current joint marginal/message at each stage; one cannot
reuse the original six-staple normalizations as if all stages remained private.
For a global quotient or holonomy move, either construct the full triangular
law with its actual messages, prove a structural commutation/conditional
independence theorem, or retain the full likelihood residual such as (RT6.6).
The counterexample rules out a tempting gluing claim, not all global
transports, and it proves no typical-exterior obstruction or physical gap.

Primary mechanism: Gonzalez, Low, Gretton and Guestrin (2011), *Parallel Gibbs
Sampling: From Colored Fields to Thin Junction Trees*, §3 Proposition 3.1
and proof: within-color conditional independence is the exact parallelization
condition; old-neighbor synchronous updates generally do not preserve the
intended joint law. Terenin, Simpson and Draper (2020), §2 equation (1), was
also read for the need to retain the full correction. We import no mixing or
Dobrushin assumption from those papers. The deterministic conditional-map
counterexample (RT6.1)--(RT6.6), with all original Wilson plaquettes and
Jacobian present, is our new reattack.

## Result of this stream and remaining task

Five genuine linked source-triggered returns (RT1, RT2, RT3, RT5, RT6)
are documented in `WORKLOG.md` and `EVENTS.json`. RT4 is a useful
zero-count refinement of the inherited fixed-cap obstruction, not a new
physical no-go. The returns include a bounded-overlap criterion, an explicit
continuous conditional transport, scalar/displacement restrictions, and a
genuine two-link Wilson obstruction to gluing conditionally exact maps. None establishes an actual Wilson occupation rate.
Their mathematical value is to locate what a successful transport must pay:
local normalized conditionals can be transported exactly, but the true
integrated scalar and robust quotient holonomies survive. Keeping projected
caps fixed has a sharp optimal loss already measured by the actual route
parity; escaping it requires real endpoint motion with all cap/source terms.

The next named gate is **P1-ACTUAL-QUOTIENT-TRANSPORT-OVERLAP**: construct a
measurable gauge-covariant parity-changing transport of retained projective
endpoints, prove a positive lower bound on its actual bounded harmonic work
coefficient on enough rows/bands, and keep its whole original source/cap
likelihood. The robust-detector condition in RT5 may instead prove that a
proposed small-displacement map cannot work. Mere existence of a conditional
CDF transport, numerical normalizing-flow fit, or high acceptance inside a
normalized category is insufficient. Full physical source coverage, spectrum,
spatial extension and continuum limits remain OPEN.

## Executed verification

`checks.py` returned **ALL CHECKS PASS**. It verified 1,800 exact rational
assertions: 960 harmonic-overlap assertions on 240 positive paired laws,
480 marginal/conditional transport assertions on 120 correlated finite fibers,
and 360 robust-displacement assertions on 180 stochastic parity-changing
transports (all 180 lower bounds nonzero). Floating KL chain discrepancy was
at most `2.23e-16`.

For the actual continuous S3 conditional map, 72 inverse/covariance/CDF cases
had maximum inverse discrepancy `3.07e-14`; 24 independent radial Jacobian
finite differences had maximum relative error `1.44e-9`. Six continuous Haar
quantile quadratures at 128 Gauss nodes reproduced analytic means with maximum
absolute error `4.14e-6`. These are diagnostics, not interval enclosures.
There were also 1,800 radial Bessel parameter pairs and 1,600 continuous SU(2)
holonomy Lipschitz/gauge-center tests. The local toron example at `beta=1024`
had aligned conditional KL `0.0188200588` while its local integrated scalar
was `922.3599621`. This is not the full interacting Wilson band free energy.

`REVIEW-RO5.md` contains a separate scoped team review of the row-occupation
stream's main phase-cycle potential, with 81 separately enumerated exact
states. That review adds zero cycles. No outside independent model, Lean
kernel, interval arithmetic proof, or full Wilson Gibbs sampling was run.


The additional `gluing_checks.py` returned **ALL RT6 CHECKS PASS**: original
`4^4` incidence checked all 1,536 plaquettes; 32 rational quaternion pairs
gave 96 exact full-action/coboundary assertions; 36 continuous checks of the
combined involution and its full Jacobian had maximum likelihood discrepancy
`3.56e-14`. Eight one-dimensional continuous Haar integrations of the actual
two-link conditional gave positive full target mismatch, including
`KL=0.1925467882` at `beta=1` and `KL=0.4048385520` at `beta=64`.
This raises this stream's exact rational assertion count to **1,896**, excluding
the separate RO5 review. No quadrature value is used as a proof of strictness:
RT6.5 proves strict positivity analytically for every `beta>0`.

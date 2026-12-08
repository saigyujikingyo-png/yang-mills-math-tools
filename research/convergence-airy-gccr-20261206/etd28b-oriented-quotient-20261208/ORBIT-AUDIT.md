# ETD27 orbit audit and exact posterior adapters

Date: 2026-12-08. Baseline: `09a6e00cb4e0a00bf80f17fb86662e703b468a88`,
`research/convergence-airy-gccr-20261206/ETD27-SIGNED-GRAM-MULTIBAND-ORBIT.md`.
The pinned file was read through the GitHub connector. The old checkout's
`AGENTS.md`, research workflow, methods and capability-chain entry were read;
the old checkout was not edited. These are independently reconstructed
same-model analytical checks, not an external expert/model review or Lean
verification. New analytic statements are **PROVED-DRAFT** under their explicit
hypotheses. Actual Wilson quotient decoding and signed balance remain **OPEN**.

## 1. Exact orbit posterior: ETD27 R4 passes within its factorization contract

Let a finite group `G=(Z/2)^r` act measurably, with generators `T_i`. Let `nu`
be invariant under G. Suppose the entire integrated weight has the form

\[
 W(z)=\prod_{i=1}^r K_i(z),\qquad K_i>0,
\]

where `K_j o T_i=K_j` for `j != i`. Let `s` be a sign with `s o T_i=-s`.
Write

\[
 K_i^+=(K_i+K_i\circ T_i)/2,\quad
 \xi_i=(K_i-K_i\circ T_i)/(K_i+K_i\circ T_i),
\]

\[
 d\mu=Z^{-1}\prod_iK_i\,d\nu,\qquad
 d\mu_{\rm ev}=Z^{-1}\prod_iK_i^+\,d\nu.
\]

The same Z normalizes both laws. Let I be the invariant sigma-field, and define

\[
 F=s\prod_i\xi_i,\qquad P=|F|=\prod_i|\xi_i|.
\]

Then

\[
 \boxed{E_\mu[s\mid I]=F,\quad
 \mu|_I=\mu_{\rm ev}|_I,\quad b=E_{\mu_{\rm ev}}F.}
\]

**Proof without a free-action assumption.** For `A_G f=2^{-r} sum_g f o T_g`,
finite averaging is conditional expectation onto I under any invariant law.
The density of mu relative to mu_ev is `D=prod_i(1+xi_i)`.
Every nonempty character in its expansion vanishes under A_G, so `A_G D=1`.
In `sD`, only the term containing every xi_i is invariant. Thus
`A_G(sD)=s prod_i xi_i=F`. This proves the assertions and remains valid when
some group elements stabilize points.

Conditional independence here is independence of algebraic orbit coordinates,
when a free-orbit parametrization is used. It does not assert independence of
physical band exteriors.

## 2. Exact Bayes risk and a quantitative detector/occupation incompatibility

Define the optimal error for predicting s from retained orbit invariants:

\[
 \epsilon_*:=\inf_{D:I\to\{-1,1\}}\Pr_\mu(D\ne s).
\]

Pointwise Bayes decision gives the exact identity

\[
 \boxed{\epsilon_*={1-E_{\mu_{\rm ev}}P\over2}.}
\]

No separately normalized sector measure or rare-sector denominator occurs.
The actual sector probabilities are allowed to be unequal. Equal *bare*
target prior in the invariant reference measure is not a statement that the
actual normalized class masses are equal.

For the two subprobability quotient laws
`mu_+(A)=Pr_mu(I in A,s=+)` and `mu_-(A)=Pr_mu(I in A,s=-)`, their densities
relative to the common quotient law are `(1+F)/2` and `(1-F)/2`. Therefore their
weighted Hellinger affinity is exactly

\[
 \mathcal A_I:=2\int\sqrt{d\mu_+d\mu_-}
   =E_{\mu_{\rm ev}}\sqrt{1-P^2},
\]

and

\[
 2\epsilon_*\le\mathcal A_I
 \le 2\sqrt{\epsilon_*(1-\epsilon_*)}.
\]

These facts adapt elementary binary testing to the actual ETD27 orbit law.
For a public source on the binary testing identity, see the CMU lecture notes
by Pradeep Ravikumar et al., Lecture 15, Section 15.1, equation (15.1), pages
1-2. The unequal-prior/subprobability version above is derived directly, not
imported with a hidden equal-posterior-prior assumption.

Now suppose a particular I-measurable detector D has actual error at most
epsilon. For fixed `q<1`, set `N_q=# {i: |xi_i|<=q}`. On `N_q>=k`,
`P<=q^k`, so

\[
 \boxed{
 \Pr_{\mu_{\rm ev}}(N_q\ge k)
 \le {2\epsilon\over1-q^k}.}
\]

This is an explicit incompatibility, not merely a qualitative warning: if an
actual quotient detector has epsilon tending to zero, a high-probability
occupation of bounded-response bands is impossible.

For the actual kernel odds `|log(K_i/K_i')|<=L`, take `q=tanh(L/2)`.
For ETD27's relative odds `|log(A_i/A_i')|<=L`, with `|rho_i|<=eta<1`, the
exact addition formula gives

\[
 |\xi_i|\le q_{L,\eta}:=
 \tanh\bigl(L/2+\operatorname{arctanh}\eta\bigr)<1.
\]

Hence the same occupancy bound holds with `q=q_{L,eta}`. All probabilities
are under the actual symmetrized strong law. This does not prove the existence
of such a detector for fully integrated Wilson bands.

### Which law carries the detector?

The detector's error must be evaluated under mu, the original law. Under
mu_ev, `E[s|I]=0`; every I-measurable sign detector has error exactly 1/2.
The two measures agree on invariant observations, but they do not agree on
the joint law of those observations and the noninvariant target sign s.

## 3. Detectability does not obstruct a small signed bias

For any I-measurable detector D of actual error epsilon,

\[
 \boxed{|b-E_{\mu_{\rm ev}}D|\le2\epsilon.}
\]

For the Bayes decoder `D_*=sign(F)`, with an arbitrary sign on `F=0`, this
becomes `|b-E_ev D_*|<=2epsilon_*`. If decoding persists, the remaining
problem is signed balance of this invariant decoder. It is not unsigned
occupation.

**Exact counterexample to the inference "decoding rules out small b".** Let
the invariant coordinate `q` be an unbiased sign. Let orbit coordinates
`t_1,...,t_r` be uniform signs under nu. Set

\[
 K_i=1+c t_i,\quad s=q\prod_i t_i,\quad 0<c<1.
\]

Then `xi_i=c t_i`, `F=q c^r`, `b=0`, but `P=c^r` and the decoder `D=q`
has error `(1-c^r)/2`. For `r=8,c=999/1000`, the unsigned product is
`0.992027944069944...`, while the signed bias is exactly zero and the error
is `0.003986027965028...`. These are positive finite orbit models, not samples
or counterexamples from the Wilson measure.

There is also a strict limitation on further orbit switching: F is constant
on every existing G-orbit. Any transformation that stays within the same
orbit, even a state-dependent choice of group element, leaves F unchanged.
It cannot produce sign reversal except where F is already zero. Signed
cancellation needs a transformation between quotient states or a genuine
estimate of their signed weights.

A useful conditional adapter is the following. If C is an involution of the
quotient state space, and `TV` denotes `sup_A |mu(A)-nu(A)|`, then

\[
 |b|\le {1\over2}E_{\bar\mu}|F+F\circ C|
       +\operatorname{TV}(\bar\mu,C_*\bar\mu),
 \qquad \bar\mu=\mu|_I.
\]

Proof: average `E F` with `E(F o C)` and bound their difference by twice TV.
This identifies the price of a genuine signed pairing; no such C with an
affordable actual Wilson price has been supplied here.

## 4. Scope repair: source invariance alone does not imply private factorization

The product formula in Section 1 is valid when the **full** private integral,
including every source or inserted weight, factorizes into the K_i. A source
measurable in the retained exterior is safe and can be included in nu when
invariant. Appropriate per-band source factorization is also possible.
An arbitrary invariant source coupling private variables in different bands
does not justify a product of their bare kernels.

**Exact positive counterexample.** Let retained signs be `t_1,t_2`, private
signs `u_1,u_2`, target `s=t_1t_2`, and the reference measure be uniform.
For `0<|a_i|,|c|<1`, take

\[
 w_i(t_i,u_i)=1+a_i t_i u_i,\qquad
 B(u_1,u_2)=1+c u_1u_2>0.
\]

The source B is invariant under both retained-coordinate flips T_i. But

\[
 E_{u_1,u_2}[w_1w_2B]=1+c a_1a_2 t_1t_2,
 \quad E_{u_i}w_i=1.
\]

Consequently the true bias is `b=c a_1a_2`, while a product of the bare
`K_i=1` incorrectly gives zero. For `a_1=2/3,a_2=3/5,c=1/2`, the discrepancy
is exactly `1/5`.

This does not invalidate ETD27's explicitly retained-source case. It requires
the source/private-factorization hypothesis to be stated separately from
invariance when applying R4 to a larger source class.

### Full-kernel character projection repairs the algebra

For a general positive fully integrated weight K, define the two character
projections

\[
 K_0(z)=2^{-r}\sum_g K(T_gz),\qquad
 K_\chi(z)=2^{-r}\sum_g(-1)^{|g|}K(T_gz).
\]

Then, with `dmu_ev=K_0 dnu/Z`,

\[
 \boxed{F=sK_\chi/K_0=E_\mu[s\mid I],\quad b=E_{\mu_{\rm ev}}F.}
\]

The denominator is the full positive orbit mass, not a rare sector mass.
Sections 2 and 3 remain valid with `P=|F|`. The product and individual-band
occupation statements require actual factorization and do not follow for a
general K. This Fourier projection is an exact repair, not a new dynamical
bound.

## 5. Sharper reference error without a blow-up at eta approaching one

Suppose the factorization contract holds and `xi_i=(d_i+rho_i)/(1+d_i rho_i)`,
`|rho_i|<=eta_i<1`. Then the following uniform estimate improves the ETD27
term `sum eta_i/(1-eta_i)`:

\[
 \boxed{
 \left|\prod_i\xi_i-\prod_i d_i\right|
 \le 2\tanh\!\left({1\over2}\sum_i
              \operatorname{arctanh}|\rho_i|\right)
 \le 2\tanh\!\left({1\over2}\sum_i
              \operatorname{arctanh}\eta_i\right).}
\]

The same bound controls `|b-E_ev[s prod_i d_i]|` after taking the actual
expectation. It retains first-order additive growth for small total error and
is at most 2 for all allowed parameters. The product-class bound for `r>1`
is not asserted to be optimal.

**Proof.** At a fixed exterior configuration, introduce an auxiliary product
probability on signs with biases d_i. This is a finite algebraic comparison,
not a replacement of physical Wilson exteriors. Tilting this probability by
`exp(sum_i h_i t_i)`, where `h_i=atanh rho_i`, changes its biases to xi_i.
The log-likelihood oscillation is `2 sum_i |h_i|`. The parity observable has
absolute value one. The Hilbert-to-L1 inequality therefore gives the displayed
bound. Degenerate d_i follow by continuity.

For completeness, an elementary proof of that inequality is short. If a
normalized density r lies in `[m,M]`, then `E r=1` and

\[
 \operatorname{TV}\le{(M-1)(1-m)\over M-m}.
\]

At a fixed ratio `M/m<=R`, maximize the right side at `m=R^{-1/2}`,
`M=R^{1/2}`. This gives `TV<=(sqrt(R)-1)/(sqrt(R)+1)` and hence
`L1<=2 tanh(log R/4)`. Here `log R=2 sum |h_i|`.

For one band this is sharp:

\[
 \sup_{|d|\le1,|\rho|\le\eta}
 \left|{d+\rho\over1+d\rho}-d\right|
 ={2\eta\over1+\sqrt{1-\eta^2}}.
\]

The maximum is achieved at `d=-eta/(1+sqrt(1-eta^2))` and `rho=eta`.

**Primary source actually read:** Samuel N. Cohen and Eliana Fausti,
*Hyperbolic contractivity and the Hilbert metric on probability measures*,
arXiv:2309.02413v2, Theorem 5.1, Corollary 5.2.1, and their proof in Section 5.
Their TV convention is the L1 norm, twice `sup_A`; this factor has been
explicitly preserved above. This standard comparison mechanism is not claimed
as new. The product-response adapter is the present derivation.

## 6. Unequal bare priors require a changed posterior, not silent reuse of F

Suppose an unequal bare target prior is represented by tilting the preceding
equal-prior law by `1+t s`, `|t|<1`. Write the equal-prior global mean as b_0.
Then

\[
 F_t={F+t\over1+tF},\qquad
 b_t={b_0+t\over1+t b_0},\qquad
 d\bar\mu_t={1+tF\over1+t b_0}\,d\bar\mu_0.
\]

These formulas follow by conditional expectation. They must be used if the
bare target prior is changed; the invariant-reference/product assumptions
cannot be silently retained. A high detector accuracy can be due entirely to
a very rare class. The exact Bayes-risk identity handles this without dividing
by that class's mass, but high accuracy alone does not establish informative
topology recovery over and above a constant classifier.

## 7. Additional ETD27 checks and limitations

- R1 direct common-law cumulant differentiation is correct for a fixed source
  and parameter-independent s. Differentiate the normalized positive family,
  not separately normalized sectors.
- R3 mixed-cumulant replacement is correct when private X and Y variables are
  genuinely conditionally independent given a sigma-field containing s, and
  every varied insertion belongs to those private blocks. The two negative
  residual signs cancel. Cross-band private source couplings invalidate this
  conditional factorization too unless separately accounted for.
- R5's three-replica identity has no missing numerical factor. Expansion gives
  `E sAB - E sA E B - E sB E A - E AB E s +2 E s E A E B`.
  Its component-color cancellations work provided all probe/source supports
  are retained in the hypergraph as stated. No small-activity estimate follows.
- Parent-agent star-hybrid obstruction: if each replica has all corrected
  staples equal to its own `q_a`, then every original D is zero, yet assigning
  a nontrivial subset of staple paths from another replica changes h below L.
  Original within-replica Gram smallness therefore does not control every
  mixed-replica Gram. A legal realization must use actual exterior link/path
  permutations and account for all other factors. The six Wilson staple
  paths of an isolated original link have distinct spoke edges for the stated
  ordinary finite lattice, so a path's exterior edges can be swapped together
  while the private link is already integrated. Parent handles the full proof.

The quantitative Wilson hypotheses still missing are either an actual
quotient detector with controlled error (to reject unsigned occupation), or
an actual finite-response occupation estimate; and, in the detector regime,
an actual signed quotient-balance/pairing estimate. None is proved by these
finite algebraic checks. All physical spectral/source/continuum gates remain
open.

## Executed verification and source record

Command: `python check_orbit.py`.

- 128 factorized orbit models, 24,480 explicitly enumerated states.
- 72 general nonfactorized integrated-kernel models, 4,536 statewise character
  projections.
- 19 exact saturators of the sharp one-band error.
- 8 positive private-source counterexamples.
- 1,152 unequal-prior posterior identities.
- 10,393 exact rational assertions; all passed.

`orbit_checks.json` records the machine output. Decimal values are display
only; all accepting assertions use `fractions.Fraction`. The hyperbolic bound
is checked by its equivalent rational inequality
`((2+delta)/(2-delta))^2 <= product_i (1+abs(rho_i))/(1-abs(rho_i))`.
These are finite algebraic regression checks, not interacting Wilson Monte
Carlo, interval-certified continuum estimates, or Lean proofs.

Public sources retrieved during this audit:

1. Cohen--Fausti, arXiv:2309.02413v2, Section 5, theorem and proof:
   https://arxiv.org/html/2309.02413v2#S5
   (full relevant section read; the arXiv version history, not an HTML-render
   date string, identifies the version).
2. Ravikumar et al., CMU advanced machine learning Lecture 15, Section 15.1,
   equation (15.1), pp. 1-2:
   https://www.cs.cmu.edu/~pradeepr/courses/716/2019-spring/notes/lec15.pdf
   (relevant proof read; lecture notes explicitly lack formal-publication
   review).
3. Arnaud Doucet, *A Note on the Sensitivity of the Posterior Distribution to
   the Likelihood Function*, Proposition 1 and proof:
   https://www.stats.ox.ac.uk/~doucet/doucet_notesensitivityposteriortolikelihood.pdf
   (two-page note read; its weaker linear bound motivates the sharper cited
   Hilbert comparison, and its L1 convention is not confused with half-L1).

This subtask does not claim completion of a twenty-cycle ETD quota. Audit,
replay and constant improvement are not counted as independent dynamical
breakthroughs. No external agent/model run is inferred from a posted handoff.

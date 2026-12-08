# Scoped review of concurrent ETD28 R2--R4

Date: 2026-12-08. Author baseline:
`81ca4851a5bf88ea1d340314e6699fdade6c9683`.
Read by `git show FETCH_HEAD:research/convergence-airy-gccr-20261206/ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md`
in the separate ETD28 working checkout; FETCH_HEAD was verified to equal that
commit. The author's file was not changed. This is same-model internal
cross-review, not an external model or expert audit.

## Verdict and scope

**PASS for the finite conditional operator identities and inequalities in
R2--R4, under the displayed source/factorization and actual-marginal
hypotheses.** No algebraic correction was found. The actual Wilson lower bound
on cumulative even-mixing times parity-frustration reserve remains OPEN.
This review contributes **zero new ETD cycles**.

## R2: operator domains and actual marginals

After conditioning on the stated exterior and projective initial endpoint,
the positive terminal even message makes every h_i even. Simultaneous sign
symmetry of each K_i then makes the Doob chain sign symmetric. Since the
endpoint weight and h_0 are even, the remaining initial sign is uniform.

For each slice, odd functions on the full sign cover identify isometrically
with `L^2(pi_i)` after a choice of measurable section. The odd conditional
operator has the correct domain and range:

\[
 T_i:L^2(\pi_{i+1})\longrightarrow L^2(\pi_i),\qquad
 (T_i f)(x)=\int q_i(x,y)\xi_i(x,y)f(y)\,d\pi_{i+1}(y).
\]

The q_i must be the joint density with respect to **the actual two marginals**
of the same conditioned chain. It satisfies both marginal identities; thus
Q_i and T_i are contractions by conditional Jensen. Initial quotient space is
a singleton in the specified conditioning; its full odd sign function has
norm one. The terminal odd marker has norm at most one. The stated conditional
inner product and norm-product bound follow.

Adjacent operators must use consistent slice sections. Changing a section
conjugates an operator by sign multiplication at its input/output; at an
internal slice those multipliers cancel in the composed operator. No common
Haar or reference marginal can be substituted for the actual pi_i without a
new comparison.

The norm product remains **inside** the expectation over the actual exterior
and projective initial endpoint:

\[
 |b|\le E_{\omega,[A]}\prod_i\|T_i\|.
\]

One cannot replace this by the product of average norms or discard connectors
except through their proved norm bound of one. It is a conditional auxiliary
transfer calculation, not the physical time transfer operator or a physical
spectral-gap proof.

All original factors and source weights must belong to the stated kernels or
retained measure. A source coupling private variables in different blocks
breaks nearest-neighbor/private factorization unless explicitly incorporated.
Changing to an admissible source weight generally changes the exterior law,
messages, marginals, q_i and the reserve. The unweighted calculation does not
automatically control an entire physical source space.

## R3: gamma, delta and the norm estimate

Q has normalized input and output marginals. Hence `D=Q*Q` is self-adjoint,
positive as an operator and Markov; its centered-space norm is at most one.
`B=T*T` is also self-adjoint and positive as an operator, although its real
kernel can be negative. The pointwise bound `|B|<=D` yields nonnegative row
deficits `d=1-|B|1` and `0<=delta=E d<=1`.

For unit f and `g=|f|`,

\[
 1-\|Tf\|^2\ge L
 =E[dg^2]+\frac12\iint |B|(g-g')^2.
\]

The author's `E_D(g,g)<=2L` is valid; the nonnegativity of g even permits a
sharper intermediate inequality, but there is no need to alter the published
constant. The actual even Poincare inequality gives
`L>=gamma Var(g)/2`. Splitting at `Var(g)=delta/4` and using the reverse
triangle inequality in `L^2(d pi)` proves precisely

\[
 \|T\|^2\le1-\gamma\delta/8.
\]

This argument covers complex f because it first passes to |f|. It does not
assume gamma is bounded away from zero. The Schur essential-infimum alternative
is also correct. The Hilbert--Schmidt four-cycle identity and its sufficient
condition retain the even loop excess `L_4-1`, as required.

## R4: two-route experiment, reserve and substitution error

`D(y,y') pi_Y(dy)pi_Y(dy')` is a probability law. The posterior intermediate
point has density `q(x,y)q(x,y')/D(y,y')` relative to pi_X. Independent relative
edge signs on a sampled route give its parity mean `B/D`; two independent
routes disagree with probability `(1-(B/D)^2)/2`. Therefore

\[
 p_{\rm fr}\le\delta\le2p_{\rm fr}.
\]

This is an exact nonnegative constructed experiment from the actual joint
kernels. It is not a claim that independently sampled physical plaquettes or
four Wilson replicas already realize that experiment without the specified
conditioning. Where D vanishes, the chosen ratio has no effect on its measure.

Taking square roots of R3 and using `sqrt(1-x)<=exp(-x/2)` yields

\[
 |b|\le E_{\omega,[A]}
 \exp\left[-\frac1{16}\sum_{\rm bands}\gamma_i\delta_i\right].
\]

The constant 1/16 and product placement are correct. An occupation statement
for that conditional reserve is an additional dynamical hypothesis.

For same-q substitution, `|xi-d_rel|<=e` gives
`|(T_xi-T_rel)f|<=e Q|f|`, hence operator norm error at most e. Both operators
remain contractions because `|d_rel|<=1`. Telescoping their correctly typed
compositions therefore costs at most `sum e_i`. The Gram kernels differ
pointwise by at most `2e D`, so `|delta_xi-delta_rel|<=2e`. Replacing q by a
weak-reference even kernel would invalidate this deduction; the author
explicitly retains the actual q.

## Independent exact finite checks

Executed `python check_concurrent_etd28.py` independently of the author's
unavailable check archive. It enumerates positive colored paths with a fixed
initial projective point, nonuniform endpoint caps and nonuniform actual
intermediate marginals. It directly compares the full colored path expectation
with the correctly typed odd-operator product.

- 36 finite path models; 2,016 explicit colored path states.
- 72 weighted operator cases.
- 1,656 exact rational assertions, all passed.

The operator checks include both q marginal identities, conditional edge-sign
means, the actual-marginal `D=Q*Q` construction, exact gamma in two output
states, the R3 positive-semidefinite bound, the R4 disagreement inequalities,
section-sign invariance, and same-q substitution bounds. No floating tolerance
is used. These are finite algebraic controls, not interacting Wilson Gibbs
samples, a replay of the author's code, or a continuum certificate.

The optional scalar ETD27 orbit product and this conditional operator chain
address different conditionings. Scalar posterior certainty can coexist with
small signed operator propagation. Neither an identity for one nor successful
finite toy controls prove the other's missing actual physical-scale estimate.

# Cold review of ETD16 R1–R5: CH1–CH-DEC / WIDTH2

Date: 2026-12-07.
Reviewer: joint_direction_cycles sibling agent, within the current team.
Reviewed live repository HEAD:
1064ef31bcd721be5f645cee3dfb1bc98b969216.
Reviewed file:
research/convergence-airy-gccr-20261206/ETD16-CORRIDOR-COLLECTIVE-ROTOR.md,
R1–R5 only.

**Accounting:** 0 new ETD cycles. The other head's ten cycles are not
counted as this group's returns. No external Fable review, Lean replay,
or interacting Wilson simulation is claimed. The reported original
ETD16 archive and its checks were not obtained or rerun.

## Verdict and minimal corrections

The chain algebra and constants in R1–R3 and R5 pass within the
explicit source and conditional-law scopes below. R4 passes as a
**conditional extension** of the inherited ETD11 corrected-face joint
tail and closed-surface count. This review does not re-prove that
historical reflection/chessboard input.

Three clarifications are mandatory for integration:

1. R4's phrase “all six classes” must mean **all six twist bits / all
   64 cohomology classes**, not six class values. Component toggling
   requires the full cocycle space.
2. A fixed convention for sign at trace zero is not center-equivariant.
   R4's lift invariance holds almost surely on the nonzero-record set.
   For an everywhere invariant output, assign a fixed class whenever
   any retained record has zero trace, as in the existing
   ETD14-ELIM-REVIEW. This event is null under the admitted finite
   continuous Wilson law.
3. CH3 applies to a retained/exterior source, or to an explicitly
   factorized source that preserves the private-line and one-site
   kernel structure. Merely being invariant under seam relocation does
   not license an arbitrary source involving several private variables.
   Any transformed source factor must remain in the actual integrand;
   if it creates extra mixed interactions, its relative price is added
   to the displayed epsilon, not silently covered by it.

No blocking constant or scalar-normalization error was found after
these scopes are fixed. Physical P1, P2, P3 remain OPEN.

## What was read

Besides ETD16 R1–R5, the review read:

- ETD11-LOCAL-REPAIR-TOPOLOGY.md, conventions and R1–R2 for the exact
  inherited common-law tail and distance/count conventions;
- etd11-actual-law-20261206/concurrent-review/DL-REVIEW.md for the historical scope restriction
  (coordinate subgroup, actual unconditioned common law, admitted
  dyadic/site-reflection geometry);
- actual-haar-response-20261207/strip/ETD14-ELIM-REVIEW.md for the
  predecessor pivot decoder, all-64-class condition and null-set repair.

For the Birkhoff constant, Lemmens–Nussbaum's original public chapter
version was checked:
https://arxiv.org/pdf/1304.7921 ,
§2.1, Theorem 2.9, printed pp. 9–10.
It states contraction by tanh(projective diameter/4), and gives the
positive-matrix cross-ratio formula. The cited EMS page was accessible
as metadata but subscription-gated; the cited eScholarship page returned
a robot check. Neither was represented as a newly read full proof.
This source verification is part of this cold review, not a new research
cycle. The ladder computation below is elementary and independently
derived; no uninspected Ising website statement is needed.

## R1 CH1 — constants and logarithmic tuning

For the one-bond kernel \(K(x,y)=\exp(Jx\cdot Ry)\),
\[
\log\frac{K(x,y)K(x',y')}{K(x,y')K(x',y)}
=J(x-x')\cdot R(y-y'),
\]
so its projective diameter is at most \(4|J|\le4\beta\).
The Birkhoff coefficient is therefore at most \(\tanh\beta\).

The first kernel columns have Hilbert distance at most \(4\beta\).
Multiplication by the same positive one-site weight leaves the relevant
ratios unchanged; restriction to a common nonzero support is harmless.
Each subsequent positive integral operator contracts by at most
\(\tanh\beta\). Thus for an open gap with \(n\) distinct bonds,
\[
\Delta(G_n)\le4\beta(\tanh\beta)^{n-1}.
\]
The exponent \(n-1\) and factor four are correct. The one-site factors
must be fixed common factors for the two columns; mark-dependent or
endpoint-pair source interactions are not covered by that statement.

The elementary bound
\[
1-\tanh\beta=\frac{2}{e^{2\beta}+1}\ge e^{-2\beta}
\]
gives the stated stretched-exponential estimate.
Under the explicitly stipulated, rather than proved RG-matched, law
\[
\beta(a)=(b_0+o(1))\log(1/a),\qquad b_0=\frac{11}{3\pi^2},
\]
and \(n\sim\ell/a\),
\[
n e^{-2\beta}
=\ell\,a^{-(1-2b_0)+o(1)},\qquad 1-2b_0>0.
\]
For example \(\pi>3\) gives \(2b_0<22/27<1\).
Therefore the displayed diameter tends to zero faster than every
power of \(a\). Polynomially many gaps do not exhaust this reserve,
provided their physical lengths have a positive common lower bound.

This is a true one-dimensional conditional corridor estimate, uniform
in the admitted one-site weights. It is not a slab mixing or
center-sector free-energy estimate.

## R2 CH2 — mixed logarithm and covariance constants

The pointwise cross-ratio inequality integrates against the four
nonnegative separable endpoint weights to give
\[
\left|
\log Z_{++}+\log Z_{--}-\log Z_{+-}-\log Z_{-+}
\right|\le\delta_n.
\]
Thus the coefficient of the product of the two binary marks in
\(\log Z\) is bounded by \(\delta_n/4\).
The four masses are the actual unnormalized masses. No scalar or
single-mark coefficient is cancelled by fiat.

For normalized endpoint conditional rows, the log likelihood-ratio
oscillation is bounded by the same \(\delta_n\), hence
\[
\mathrm{TV}\le\tanh(\delta_n/4).
\]
If \(f,g\) are bounded real endpoint functions, conditional expectation
gives a range of at most
\(\operatorname{osc}(g)\tanh(\delta_n/4)\) for
\(\mathbb E[g\mid x]\). The bounded-variable covariance inequality then
gives
\[
|\operatorname{Cov}(f,g)|
\le\frac14\operatorname{osc}(f)\operatorname{osc}(g)
        \tanh(\delta_n/4).
\]
The quarter factors are consistent. This does not bound the separate
one-sided responses or a discarded prior.

## R3 CH3 — exact partial integration, scalar and source

Evenness of \(N_0,N_1\) makes the private lines
\(x_0+x_1\) even pairwise nonadjacent in the transverse directions.
Their side couplings are one-site fields after the complementary links
are fixed. Their longitudinal variables still interact and are
integrated as chains, not replaced by independent Haar spins.

All marked bonds have disjoint endpoints. With at least one unmarked
bond between successive marks, each exact gap kernel is independent
of the auxiliary marks. The rank-one replacement satisfies
\[
\left|
\log\frac{G_j(x,y)}
{G_j(x,y_*)G_j(x_*,y)/G_j(x_*,y_*)}
\right|\le\delta_{n_j}.
\]
This is exactly a cross ratio; its denominator is part of the
normalization and must remain in \(W_0(R)\).

After all replacements, the marked bonds' endpoint integrals factor
by marker. The unselected lines contribute genuine singleton mark
weights. Therefore the stated representation
\[
W(s,R)=W_0(R)
\exp\left(\sum_jh_j(R)s_j+R_{\rm mix}(s,R)\right),
\qquad
|R_{\rm mix}|\le
\frac{N_0N_1}{2}\sum_j\delta_{n_j},
\]
is valid for the specified original pair action at fixed retained
configuration \(R\). It correctly allows \(W_0\) to vary greatly with
\(R\), and does not identify \(h_j\) with the exact singleton Walsh
coefficients of the unreplaced action.

At fixed \(R\), the perturbing log weight has oscillation at most
\(2\epsilon_a\); consequently
\[
\mathrm{TV}\le\tanh(\epsilon_a/2),\qquad
\left|\mathbb E_{\rm act}[\chi_{\rm all}\mid R]
-\prod_j\tanh h_j(R)\right|
\le2\tanh(\epsilon_a/2).
\]
Averaging this pointwise inequality with the actual retained marginal
is legal. Separately, pointwise multiplicative comparison of complete
weights gives an error at most \(2\epsilon_a\) in a ratio of total
sector partition functions. These are distinct statements and neither
requires replacing the retained marginal by the rank-one reference.

**Source restriction:** a positive source depending only on retained
variables is a common factor in \(W_0\). A product of local factors
that genuinely preserves the chain structure can be assigned once to
the corresponding kernels. A general sign-even/gauge-invariant source
linking distant private variables can bypass the chain Markov
structure even when it is seam-relocation invariant. Such a source
needs a new price; simply retaining its symbol is not a proof that
the original bound on \(R_{\rm mix}\) survives.

The representation pays the mixed residual, not the singleton reserve.

## R4 CH-DEC — conditional extension, not a new proof of ETD11

### Projection and retained records

The new private set shares longitudinal faces, but every chosen
\((0,2)\) pivot contains exactly its own private direction-2 edge:
the \(+0\) neighbor has odd transverse color. Pivots are distinct.
Therefore
\[
(\delta_1 1_f)(p_e)=\mathbf1_{e=f},
\qquad
Pc=c+\sum_e c(p_e)\delta_1 1_e
\]
is still a projection to pivot-zero cochains. It commutes with taking
the coboundary in the needed sense
\(\delta_2Pc=\delta_2c\), preserves the cohomology class of a cocycle,
and removes private edge-bit choices. Disjoint whole stars are not
needed for this pivot matrix identity.

Each nonpivot plaquette contains at most two private edges. Substituting
their retained three-link detours yields a retained closed loop. Its
corrected holonomy is an ordered product of the original corrected
plaquette and at most two conjugated pivot holonomies or inverses.
Bi-invariance and the triangle inequality give total angle less than
\(\pi/2\) if all three angles are less than \(\pi/6\).
The central parity is exactly the projected cochain \(Pc\).

Each pivot is used in at most the five other faces incident on its
private edge; each nonpivot face appears as itself once. Thus the
maximum original-face reuse is five even though a record may contain
two pivots. For a specified set of \(s\) erroneous records, there are
at most \(3^s\) bad-face witness assignments, with at least \(s/5\)
distinct witnesses.

### Exact inherited stochastic input

The required inherited input is ETD11 R1:
\[
\mathbb P_\mu(1-W_p\ge\delta\ \forall p\in S)
\le p_\beta(\delta)^{|S|},
\]
\[
p_\beta(\delta)=
\min\{1,\exp[-\beta\delta/4+C_\beta]\},
\quad
C_\beta=48+4\log(6\pi)+6\log\beta+\log64.
\]
Its law is the original coordinate-subgroup twist-averaged periodic
joint law, with the actual action-weighted class marginal. Its
geometry is dyadic/site-reflection-admissible as stipulated in ETD11.
It is not a fixed-endpoint or arbitrary-source theorem.

Using that input with \(\delta_0=1-\cos(\pi/6)\) gives exactly
\[
\mathbb P(E'\supseteq S)\le
\left[\min\{1,3p_\beta(\delta_0)^{1/5}\}\right]^{|S|}.
\]
No independence of defects or records is used.

### Decoder and its actual-law consequence

The decoder must minimize over pivot-zero cocycles in **all 64
cohomology classes**. A residual-cochain tie rule makes the selected
error invariant under shifts by pivot-zero coboundaries. Subject to
the trace-zero repair above, the class is invariant under retained
lift choices.

A dual-edge-connected component of the difference of true and decoded
cocycles is itself closed and pivot-zero. Toggling it is admissible,
so at least half of a failure component's faces are actual record
errors. A nonzero-class component has at least
\(d=\min_{i<j}N_iN_j\) faces. The inherited closed-surface bound gives
\[
\epsilon_{\rm dec}\le
\min\left\{1,\,
1.44V\,
\frac{(15.18\sqrt{p_{\rm new}})^d}
{1-15.18\sqrt{p_{\rm new}}}
\right\}.
\]
The constants \(3,5,1.44,15.18\) agree with the stated combinatorics.
At logarithmic refinement
\[
\log p_{\rm new}=-\beta\delta_0/20+O(\log\beta),
\]
so this error tends to zero on the admitted fixed-physical-period
sequence. The probability conclusion is annealed under the specified
joint common law. Putting labels or endpoints in the observed
variable does not make the bound uniform conditional on their values.

Bayes risk then gives
\[
\mathbb E_{\rm act}(1-|p_{\rm act}(R)|)\le2\epsilon_{\rm dec}.
\]
Combining with CH3 yields
\[
\mathbb E_{\rm act}\left[1-\prod_j|\tanh h_j|\right]
\le2\epsilon_{\rm dec}+2\tanh(\epsilon_a/2).
\]
For \(x_j=e^{-2|h_j|}\),
\[
|\tanh h_j|=\frac{1-x_j}{1+x_j}\le e^{-2x_j}.
\]
Hence \(L_a=\sum_jx_j\to0\) in probability, and every positive inverse
moment diverges. This is a correct no-go for this overretained
reference, conditional on the inherited tail. It does not show that
the unconditional class prior is biased.

**Historical scope not re-proved:** the site-reflection gluing,
chessboard dissemination, joint-tail proof and closed-surface
enumeration were not independently reconstructed in full here.
Their formulas and declared laws were inspected, including prior
scoped reviews. The original ETD16 incidence/quaternion-check archive
was not available and was not rerun.

## R5 WIDTH2 — ladder and scaling

With normalized even/odd combinations of aligned and anti-aligned
two-spin states, direct evaluation of the four-state transfer matrix
gives
\[
T_{\rm even}=
\begin{pmatrix}A&2\\2&B\end{pmatrix},
\quad
A=e^{3\beta}+e^{-\beta},\quad
B=e^\beta+e^{-3\beta},
\]
\[
T_{\rm odd}=
\operatorname{diag}
(e^{3\beta}-e^{-\beta},\ e^\beta-e^{-3\beta}).
\]
For \(A>B\),
\[
\lambda_+\le A+\frac4{A-B}.
\]
Writing \(q=e^{-2\beta}\), one has
\[
A-B=e^{3\beta}(1-q)(1+q^2)\ge0.8e^{3\beta}
\quad(\beta\ge1).
\]
The top odd eigenvalue is
\(\lambda_-=e^{3\beta}-e^{-\beta}\). Since
\(\lambda_+\ge e^{3\beta}\),
\[
1-\frac{\lambda_-}{\lambda_+}
\le2e^{-4\beta}+5e^{-6\beta}
\le3e^{-4\beta}.
\]
The remaining even eigenvalue is at most \(B\), and the remaining
odd eigenvalue is also at most \(B\); their ratios to
\(\lambda_+\) tend to zero.

Under the same stipulated tuning,
\(n e^{-4\beta}=a^{4b_0-1+o(1)}\to0\), since \(4b_0>1\).
For instance \(\pi<22/7\) proves this strict inequality without a
decimal approximation. Thus
\[
\frac{\operatorname{Tr}_{\rm odd}T^n}
     {\operatorname{Tr}_{\rm even}T^n}\to1,
\quad
\frac{\operatorname{Tr}(CT^n)}
     {\operatorname{Tr}(T^n)}\to0,
\]
where \(C\) is the simultaneous center flip. The trace normalization
and the direction of the conclusion are correct.

The pinning limit \(K(u\cdot n)^2\), normalized by its own one-site
pinning mass, converges to equal mass at \(+n,-n\) for every finite
geometry and beta. The residual finite action is bounded and
continuous there, so the normalized sector ratios converge to those
of the Ising ladder. Choosing a sufficiently large \(K(a)\) along the
sequence proves failure of a bound uniform over **all** allowed
center-even backgrounds.

This is a two-row strip with fixed physical longitudinal separation,
not a proof about the thermal frequency of that pinning pattern in
pure Wilson theory. It does not contradict CH1, whose width-one
barrier is \(e^{-2\beta}\), nor does it refute a distribution-averaged
collective theorem with a paid background law.

## Integration disposition

Accept CH1, CH2, CH3 and WIDTH2 with their stated actual conditional
objects and the source qualifications above. Accept CH-DEC only
conditional on the inherited ETD11 joint-tail law and geometry, with
all 64 classes and the trace-zero convention repaired.

Do not promote the archive's listed check counts to reproduced evidence.
Do not turn vanishing mixed remainder into singleton reserve.
Do not transfer the annealed decoder bound to arbitrary endpoint
sources. The new physical obligation remains the actual collective
shape/background statistics or another source-preserving coarse
construction.


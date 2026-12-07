# Scoped cold review: ETD14 CMH-Q and CMH-D-ALIGN

Date: 2026-12-07. Reviewer role: `/root/actual_star_marks`, in the same collaboration tree. This is a scoped mathematical cold review, not an external Fable review and not a new ETD cycle.

Reviewed repository HEAD: `d88f6f0726ec6e77e05567b1edd8ff0a05a0d8a2`.

Main object: `research/convergence-airy-gccr-20261206/ETD14-MARK-QUOTIENT-BARE-HOLONOMY.md`, R1 and R2 only. Supporting scope read: ETD11 R1 and its conventions, STAR1, and this reviewer's AM2/AM3 returns. R3--R6 are outside this review. The separate R10 integration adapter requested by the parent appears in Appendix A.

## Verdict

| Item | Verdict | Exact scope |
|---|---|---|
| R1 signed activation and FKG envelope | PASS, finite algebra | FKG is applied to the unfrustrated rank reference, not to the signed spin law. |
| R1 strong-row quotient and witness deletion | PASS, finite algebra | The target must survive the quotient to obtain a bound below one; strong rows are selected from conditioned data. |
| R2 inequality D1 | PASS, finite algebra | The displayed direction is correct. It bounds the CMH2 sufficient budget, not the actual parity from below. |
| R2 actual STAR return | CONDITIONAL PASS | It inherits ETD11 R1's coordinate-subgroup averaged law and admitted reflection geometry. This review does not re-prove that input. |
| R2 physical refinement conclusion | CONDITIONAL PASS, with precise no-go scope | No fixed positive CMH2 budget can hold with probability tending one for the specified microscopic coordinates and one-quarter Haar decimation. |

No blocking algebraic error was found in the reviewed statements with their printed guards. The restrictions below are essential rather than optional qualifications.

## 1. R1: signed rank law and the correct use of FKG

For a finite conditional spin system

\[
\pi(u)\propto\exp\!\left(\sum_r a_r(-1)^{v_r\cdot u}\right),
\qquad u\in\mathbb F_2^K,
\]

put \(z_r=0\) for \(a_r\ge0\), \(z_r=1\) for \(a_r<0\), and \(p_r=1-e^{-2|a_r|}\). The exact expansion is

\[
e^{a_r(-1)^{v_r\cdot u}}
=e^{|a_r|}\bigl[(1-p_r)+p_r\mathbf1_{v_r\cdot u=z_r}\bigr].
\]

Summing over \(u\) gives the active-set weight

\[
\mu(B)\propto
\prod_{r\in B}p_r\prod_{r\notin B}(1-p_r)
2^{-\operatorname{rank}V_B}
\mathbf1_{C(B)},
\quad C(B)=\{z_B\in\operatorname{im}V_B\}.
\]

For a compatible active set, the posterior is uniform on its affine solution space. Hence

\[
|\mathbb E_\pi\chi_g|
\le\mu\{g\in\operatorname{rowspan}V_B\}.
\]

The two monotonicities used in R1 are valid:

1. \(C(B)\) is decreasing: a consistent collection remains consistent on deleting equations. The detector \(E_g(B)=\{g\in\operatorname{rowspan}V_B\}\) is increasing.
2. The reference law without \(\mathbf1_C\) is log-supermodular because binary linear rank is submodular. FKG applied to \(\mathbf1_{E_g}\) and \(\mathbf1_{C^c}\) therefore gives \(\mu_0(E_g\mid C)\le\mu_0(E_g)\). Increasing the activation odds is an increasing likelihood-ratio tilt of this reference; its detector probability increases.

The empty active set is compatible, so the conditioning denominator is positive for finite amplitudes. Zero amplitudes and infinite strong-coupling limits are handled by finite limits. Nothing here claims that the signed physical spin law is FKG.

### Strong quotient

After replacing signed amplitudes by a positive upper envelope, sending a selected row set \(S\) to positive infinity constrains \(u\in L^\perp\), where \(L=\operatorname{span}\{v_s:s\in S\}\). Thus the remaining character labels live in \(\mathbb F_2^K/L\). This is a monotone comparison limit of the positive reference; it is not a replacement of the actual signed strong couplings by an equivalent ferromagnet.

If \(\bar g=0\), the target equals one on the constrained reference and the only resulting upper bound is one. A pure total-twist term is not a constant row before this quotient. Discarding it as an unimportant scalar would invalidate the application.

For \(\bar g\ne0\), the quotient expansion has positive numerator and denominator

\[
N_g=\sum_{\oplus_{r\in B}\bar v_r=\bar g}t_B,
\qquad Z_0=\sum_{\oplus_{r\in B}\bar v_r=0}t_B,
\qquad t_B=\prod_{r\in B}\tanh J_r.
\]

Choose a minimal representing subset \(M\subseteq B\) by a deterministic rule. A nonempty zero-XOR subset of \(M\) could be removed, so \(M\) is linearly independent. Deleting \(M\) leaves a zero-XOR subset; for fixed \(M\), the deletion is injective and its weight factors. Consequently

\[
N_g\le Z_0\sum_{M\text{ minimal for }\bar g}t_M.
\]

The witness bound and absence of a \(\prod(1-v_r)^{-1}\) denominator follow. For \(\bar g=0\), the empty witness returns the necessary bound one.

The set \(S\) may depend on the exterior, retained variables, and other information already conditioned upon. It must not be chosen after seeing the private marks currently being summed. Outer averaging must use their actual marginal, including any retained source and scalar normalization.

### Two constructive countercontrols for the guards

* **Target killed by the quotient.** For two spins with weight \(e^{J s_1s_2}\), both singleton means vanish while \(\mathbb E(s_1s_2)=\tanh J\to1\). Selecting the strong row \((1,1)\) kills the parity target in the quotient. Any claimed small bound without the target-survival guard is false.
* **Alignment does not imply nonzero odd parity.** Three spins with only ferromagnetic pair interactions can have arbitrarily large local conditional fields in the two aligned wells, but \(\mathbb E(s_1s_2s_3)=0\) by simultaneous sign reversal. The strong quotient retains one odd target bit and has no residual field, so R1 correctly returns zero. This also checks the restricted meaning of R2.

The nine-triple example is arithmetically correct:

\[
\left[\tanh(3\operatorname{atanh}(1/10))\right]^9
=(301/1030)^9<1/40000.
\]

It is an exact finite conditional example. No part of the review establishes that a Wilson physical block produces these clusters or these singleton bounds.

## 2. R2: D1 has the stated direction

Write the original CMH2 charge for a row with support \(S\), \(v=\tanh|c|\), as

\[
\mathcal C_v(r_S)=\log\frac{1+v\prod_{i\in S}r_i^{-1}}{1-v}.
\]

Adding that coupling to each singleton envelope changes \(r_i\) to \(r'_i=(r_i+v)/(1+vr_i)\). With \(l=-\log r\),

\[
\phi_v(l)=\log(r'/r)
=\log(1+ve^l)-\log(1+ve^{-l}).
\]

For \(0<v<1\), \(\phi_v(0)=0\), \(\phi_v'\ge0\), and

\[
\phi_v''(l)=\sigma'(\log v+l)-\sigma'(\log v-l)\ge0.
\]

Here \(\sigma'\) is even and decreases with absolute argument, while \(|\log v+l|\le|\log v-l|\). Convexity and the zero value at the origin imply

\[
\sum_{i\in S}\phi_v(l_i)
\le\phi_v\!\left(\sum_{i\in S}l_i\right)
\le\mathcal C_v(r_S).
\]

During sequential updates the \(r_i\) increase, so these increments decrease relative to the original charge. Telescoping proves

\[
D\le\sum_i-\log\tanh\!\left(\operatorname{atanh}r_i+
\sum_{r:i\in S_r}|c_r|\right).
\]

The triangle inequality bounds the actual conditional field magnitude by the argument of \(\tanh\). Since \(-\log\tanh x\) decreases, the second inequality of D1 has the printed direction. Cases \(v=0\), \(r_i=1\), and limiting infinite fields are harmless. The premise remains \(r_i>0\); using zero envelopes requires a separately specified limit rather than an undefined charge.

This is an upper bound on a sufficient certificate budget. It is not a lower bound on true parity, a proof of absence of center balance, or a theorem that a strong-row quotient cannot help.

## 3. R2: return to the actual original Wilson STAR law

The actual-law return is coherent under the inherited input. Its ingredients are distinct and should remain distinct in subsequent use.

### Geometry and exact likelihood ratios

STAR1 assigns exactly one private link to each elementary face; the six-face stars are disjoint. For a full set of \(K=N_2N_3\) parallel 23-stacks, each stack has \(M=N_0N_1\) faces and its incident stars are distinct. A star can couple different stacks, but it contains at most one face of any given stack. Thus a one-mark flip changes at most one term per incident star.

On a good star the six corrected staple axes are within \(r_0=.1\) of the actual private quaternion. The original field norm is at least \(6\cos r_0\ge5.97\); after flipping the one affected face it is at most \(4+6r_0=4.6\). The exact Haar integral is \(Z_4(\beta|\sum v_j|)\). The quoted elementary lower bound \(I_2(t)/I_1(t)\ge t/(t+4)\), together with \(\beta\ge4\), yields a log-weight contrast greater than \(\beta\). A bad star still has contrast at least \(-2\beta\) by pointwise comparison of its original Wilson face factor. Neither step assumes an independent-plaquette law.

### The inherited probability input

The local-stochastic estimate used here is ETD11 R1 under the coordinate-subgroup twist-averaged periodic law, on dyadic periods or an independently admitted extension of its site-reflection geometry. In its printed normalization,

\[
p_\beta(\delta)=\min\{1,e^{-\beta\delta/4+C_\beta}\},
\quad C_\beta=48+4\log(6\pi)+6\log\beta+\log64.
\]

It controls joint bad corrected faces in that law. This review does not establish the underlying reflection-positivity/chessboard estimate anew. In particular it supplies no estimate conditional on an arbitrary frozen exterior, for an arbitrary fixed nonzero twist, or after insertion of an arbitrary nonnegative source. R2 explicitly retains this restriction, which is necessary.

For distinct bad stars, choose one bad face in each disjoint star. The joint bound is \((6p)^j\). Union bounding over subsets of a stack and then stacks gives the printed

\[
\epsilon_{\rm star}\le
\min\{1,K2^M(6p)^{M/6}\},\qquad6p<1.
\]

Noninteger \(M/6\) causes no issue: the first forbidden integer number of bad stars is greater than \(M/6\), and replacing it by the smaller exponent is an upper bound when \(6p<1\).

The good-star event initially uses the erased links. It implies an exact conditional log-odds inequality which is measurable in the retained variables and sampled marks. Therefore its probability lower bound passes to the actual pushforward; a uniform conditional good-star estimate is not being inferred.

If a stack has at most \(M/6\) bad stars, its keeping-versus-flipping log odds are at least \(\beta(M-3M/6)=\beta M/2\). Thus \(|H_i|\ge\beta M/4\) for all marks on the asserted event and

\[
D\le4K e^{-\beta M/2}
\]

once \(\beta M\) is sufficiently large. Under fixed positive physical periods and logarithmic refinement, the inherited \(p\) eventually tends to zero, \(\epsilon_{\rm star}\to0\), and the last upper bound tends to zero. The conservative constants do not certify the usual moderate bare couplings.

### Precise no-go scope

The rigorous conclusion conditional on ETD11 R1 is: for this exact one-quarter Haar decimation and these microscopic mark coordinates, one cannot obtain a fixed \(d_*>0\) with \(D\ge d_*\) on events whose actual probability tends to one. It does not forbid a different mark basis, a strong-row quotient, cancellations in the true parity, different retained observations, or physical-scale block integration. The three-spin countercontrol in Section 1 makes the distinction explicit.

## 4. Compatibility with AM2 and AM3

AM2's private-link relocation theorem can collapse a genuinely homologous allocation law to a pure total-parity term. That term remains a nonzero character row; quotienting it kills the target and returns only one. R1's target-survival guard detects precisely this obstruction. The auxiliary six independent face marks of AM1 are mostly nonclosed and cannot be substituted for the global allocations in either R1 or R2.

AM3 uses a separated subset of stacks, with \(K=N_2N_3/4\). Each affected private star contains at most one face from the entire selected collection, so its actual conditional mark law has only singleton terms. Its finite anisotropic certificates and exact bound

\[
|b|\le\tanh(AH_\beta)^K,
\qquad H_\beta=\tfrac12\log\frac{Z_4(6\beta)}{Z_4(4\beta)},
\]

do not conflict with R2: that AM3 upper bound already tends to one in isotropic refinement. R2 explains a related actual saturation obstruction without invalidating those finite certificates. Neither result is a physical-scale certificate.

## 5. Independent finite controls performed for this review

These are small exact controls of the algebra above, not a replay of the uncommitted ETD14 zip archive. The archive's scripts and reported counts have not been authenticated by this review.

* **1,792 exact signed/quotient comparisons.** Three mark bits; rows \(1,2,4,3,5,6\); absolute tanh amplitudes \(1/3,1/2,2/5,3/5,1/4,2/3\); all 64 sign choices; all seven nonzero targets; four strong-row selections. Fraction arithmetic verified the signed expectation bound, the strong-limit reference, and the minimal-XOR bound. Thirteen distinct target/strong-set patterns were target-killed guards with reference value one.
* **256 exact charge controls.** Three singleton envelopes chosen from \(\{1/10,1/3,3/4,1\}\), and \(v\in\{0,1/5,2/3,9/10\}\). Fraction arithmetic verified the one-step multiplicative form of the D1 charge comparison. The sequential extension is the telescoping proof in Section 2.

Both controls passed. No new MC, continuum extrapolation, Lean replay, or physical-source completeness claim was performed.

## Appendix A. R10 joint scalar--Fisher integration adapter

This is a requested immediate consequence of R10, not a new cycle. It supplements `R10-SCOPED-REVIEW.md`; the earlier replay record remains separate.

Let \(w_t\) be the same actual unnormalized path on \(t\in[0,1]\), \(Z_t=\int w_t\), \(S_t=\partial_t\log w_t\), and \(Y\) a fixed observation. All scalar factors, actual source weights, and class priors must be retained in \(w_t\). Suppose controls satisfy \(\mathbb E_t[H_j\mid Y]=0\), \(m(t)\) is a configuration-independent scalar, and coefficients \(a_j\) are deterministic or \(Y\)-measurable. Set

\[
R_t=S_t-m(t)-\sum_j a_jH_j,
\qquad Q(t)=\mathbb E_t R_t^2.
\]

Conditional Jensen gives the useful joint inequality

\[
I_Y(t)+\bigl(\mathbb E_tS_t-m(t)\bigr)^2\le Q(t),
\quad I_Y(t)=\operatorname{Var}_t(\mathbb E_t[S_t\mid Y]).
\tag{A1}
\]

Define

\[
F=\log(Z_1/Z_0),\quad M=\int_0^1m(t)dt,
\quad E_b=\int_0^1\sqrt{Q(t)}dt,
\quad\mathscr L_Y=\tfrac12\int_0^1\sqrt{I_Y(t)}dt.
\]

Then the parent's proposed bounds are correct:

\[
|F-M|\le E_b,\qquad\mathscr L_Y\le E_b/2.
\]

For \(E_b<\pi\), the normalized Hellinger affinity is at least \(\cos\mathscr L_Y\), and the actual two-class common affinity satisfies

\[
\mathcal A_Y
=\operatorname{sech}(F/2)\,\operatorname{Aff}(P_0^Y,P_1^Y)
\ge
\operatorname{sech}\!\left(\frac{|M|+E_b}{2}\right)
\cos\!\left(\frac{E_b}{2}\right).
\tag{A2}
\]

The same residual budget can be kept jointly rather than spent twice. Applying the vector triangle inequality to (A1) yields

\[
(F-M)^2+4\mathscr L_Y^2\le E_b^2.
\tag{A3}
\]

For example, a stronger optional bound is the one-dimensional minimum

\[
\mathcal A_Y\ge
\min_{|x|\le E_b}
\left[
\operatorname{sech}\!\left(\frac{M+x}{2}\right)
\cos\!\left(\frac{\sqrt{E_b^2-x^2}}{2}\right)
\right],\qquad E_b<\pi.
\]

If a positive envelope satisfies \(\kappa_t w_t\le w_{J,t}\le w_t\), with \(\kappa_t>0\), then normalized density comparison gives

\[
Q(t)\le\overline Q(t):=\kappa_t^{-1}\mathbb E_{J,t}R_t^2.
\]

Every bound above remains valid with \(E_b\) replaced by \(\int\sqrt{\overline Q}\). The residual must still use the original score and the controls obtained from the original conditional generator. Replacing them by the envelope generator would not preserve the conditional-zero identity used in (A1).

No estimate of actual \(M\), \(E_b\), or its physical-scale uniformity is supplied by this adapter. It preserves the normalization and projected-response ledger; it does not close P1, P2, or P3.

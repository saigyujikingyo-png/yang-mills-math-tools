# Incoming ETD43 conditional-variance companion: scoped cold review

Date:2026-12-09. Reviewer: joint_cold workstream, same team and same model.
New ETD count: **0**. Verdict: **no substantive blocker found in R2 or R4
under the incoming note's explicit contracts**. Analytic status remains
PROVED-DRAFT; this is not an independent outside audit or a four-dimensional
mass-gap certificate.

## Read scope and identity

Read the complete incoming file
`ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md`,
introduced at commit `66aee05806622036bd6eec2b56ee8e5b82d9145d`.
Reviewed file SHA256:
`6e1e9099555a13f2a0714cf8957ce14614c40a6db7ec38554efdc74f1f11ff5a`.

The detailed checks below concern R2's one-sided likelihood/variance constants
and R4's centered quaternion pair-score budget. R1,R3,R5 and provenance were
read for context, not independently reconstructed as full inherited theorem
chains. In particular **ETD38-SD5 is not audited or endorsed by this review**;
R3's complete low-window bad-row estimate keeps that conditional dependency.

For overlap comparison, read our TT2 in full and NI4 §§4.1–4.5. No numerical
program, external model, primary-source retrieval or Lean kernel was run for
this review. The incoming execution claims and conversation-only archives
were not reproduced from repository bytes.

## 1. R2: the likelihood constants and the mixture coefficient are correct

Fix R and compare the actual conditionals nu_x and nu_x'. The common density
`v(Y)=M(Y)Omega(Y)` cancels in their ratio, leaving

\[
\log\frac{d\nu_x}{d\nu_{x'}}(y)
=\beta\sum_{e\in S}(x_e-x'_e)\cdot y_e+\text{constant}.
\]

Every unit quaternion y_e lies on the full unit S³, so the logarithmic
oscillation is at most `2 beta sum_e |x_e-x'_e|=2 beta d`. This assertion
does not require noncofacial edges or independence within nu_x.

For a likelihood ratio r in [m,M], normalized by `E_q r=1`, convexity gives
`TV(p,q)<=(M-1)(1-m)/(M-m)`. Under `M/m<=exp D`, the largest value occurs
at `m=exp(-D/2), M=exp(D/2)` and is `tanh(D/4)`. Consequently the actual
common overlap satisfies

\[
\kappa(x,x')\ge\frac{2}{1+e^{\beta d(x,x')}}.
\]

The next factors are easy to lose, but the incoming note retains them.
The common-part variance decomposition gives

\[
|m_x-m_{x'}|^2
\le\frac{2(1-\kappa)}{\kappa}(V_x+V_{x'})
\le(e^{\beta d(x,x')}-1)(V_x+V_{x'}).
\]

Here `m_x=E_(nu_x)F` and `V_x=Var_(nu_x)F`. The inequality follows from
`Var_p F>=kappa/(1-kappa)|m_p-m_rho|²`; the equal-law endpoint is handled
separately. The same calculation holds for complex F with squared absolute
values.

Total variance and its independent-copy formula, using two copies drawn
from the **same true conditional mixing law** w_R, now give

\[
\begin{aligned}
\operatorname{Var}_{\pi_R}F
&=\int V_x\,dw_R(x)
+\frac12\iint |m_x-m_{x'}|^2\,dw_R(x)dw_R(x')\\
&\le\int V_x\left[\int e^{\beta d(x,x')}dw_R(x')\right]dw_R(x).
\end{aligned}
\]

The factor1/2 and the two symmetric variance terms cancel correctly.
There is **no missing extra factor2** in C_S, and there is no replacement
of `E exp(beta d)` by `exp(beta E d)`. Since d<=2b, the coarse coefficient
is exactly the stated `exp(2 beta b)`.

Nested conditional variance gives
`E Var(F(Y)|X,R)<=E Var(F(Y)|X)=||F||²-||PF||²`. Hence the form comparison

\[
I-P^2\ge e^{-2\beta b}(I-E_S)
\]

is valid on the full raw space and then on the invariant physical space.
The invariance assertion for E_S is also valid: gauge and global center
actions preserve both pi and the sigma-field of the outside coordinates,
so conditional expectation commutes with them. It is not an assertion
about pinned boundary ensembles.

For one link, `I-P²<=2aH_a` by positive spectral calculus, so the Hamiltonian
bound has precisely coefficient `e^(-2 beta)/(2a)`. The scaling conclusion
for the stipulated `beta~[11/(3pi²)] log(1/a)` follows because this coefficient
diverges as `a^(-1+2c+o(1))/2`, with c<1/2. This is a local exclusion for
Doob observables with nonvanishing one-link conditional variance. It does
not control the variance of collective observables through a size-independent
tensorization constant.

## 2. R4: first-order score signs, normalization and complete sum

Conditional on L=(X,Z,R), noncofacial geometry makes the middle private
variables an actual product of vMF laws. This is the stated exact bridge
conditioning; it is not a product approximation to the stationary law.

With the left generator `X_jF(y)=dF(exp(t i_j)y)/dt|_0`, Haar integration
by parts gives

\[
E_L X_jF=E_L[F\langle i_jH,Y\rangle].
\]

Indeed left multiplication by i_j is skew in R4, so
`X_j(H dot Y)=-(i_j H) dot Y`. The score has mean zero. The three vectors
`i_jH` are mutually orthogonal, perpendicular to H, and have length h.
The transverse covariance is a(h)=A(h)/h, so each score variance is
`h² a(h)=h A(h)`. Distinct private links give orthogonal centered scores.
At h=0, Haar invariance gives zero mean derivative and the denominator
is correctly omitted.

Bessel's inequality therefore gives the stated normalized first-order
sum. The unweighted consequence uses `h A(h)<=h<=6 beta`, and then
`E Var(F(Y)|X,Z,R)<=L_1(F)`. The result bounds conditional mean torques,
not the expectation of the squared microscopic gradient.

## 3. R4: the vector pair-score budget needs no component independence

The stem/face hypothesis is essential and is correctly stated: all other
links entering each transported holonomy lie outside S. Once L is fixed,
each A_e is an orthogonal quaternion transform of only its own Y_e.
The imaginary covariance C_e has two transverse eigenvectors with
eigenvalue a(h_e), and its third eigenvalue is nonnegative. Thus
`C_e>=a(h_e)P_e` for a rank2 orthogonal projector P_e.

The recurrence gives
`a(h)=1/[4+h I_3(h)/I_2(h)]>=1/(4+h)`, with the h=0 limit1/4.
For independent centered r_e,r_f,

\[
E_L|r_e\times r_f|^2
=\operatorname{tr}C_e\operatorname{tr}C_f-
\operatorname{tr}(C_eC_f).
\]

The right side is monotone in each PSD covariance: in the first variable
its increment is `tr[Delta((tr C_f)I-C_f)]>=0`. Applying the two rank2
lower bounds and `tr(P_eP_f)<=2` proves

\[
E_L|\Xi_{ef}|^2\ge2a(h_e)a(h_f)\ge\frac2{(6\beta+4)^2}.
\]

To audit the sum, let H_ef be the two-coordinate conditional product
subspace consisting of functions with zero conditional mean in each of
e and f separately. Every component of Xi_ef lies in H_ef. For
`g=F-E_LF` and `g_ef=Proj_(H_ef)g`, componentwise Cauchy–Schwarz gives

\[
\frac{\|E_L[g\Xi_{ef}]\|_{\mathbb C^3}^2}
{E_L|\Xi_{ef}|^2}
\le\|g_{ef}\|_2^2.
\]

This holds even when the three components of Xi_ef are correlated.
It does not incorrectly treat the trace-normalized vector as three
orthonormal scalar functions. Distinct unordered pair subspaces are
orthogonal, including pairs sharing one site: integrating over the other
centered site gives zero. They are also orthogonal to every one-site score
subspace. Summing these projection bounds and the first-order score bounds
therefore proves exactly the combined inequality in R4, with no factor
equal to the number of links or pairs.

Its outer integration is justified by the actual conditional variance
identity, and preserves the complete physical low-window bound. Pair
frames may depend on L; conditional orthogonality only needs them to be
fixed after that conditioning and to satisfy the outside-S stem hypothesis.
For complex F, the absent conjugate in the displayed real-vector pairing
does not change the squared norms.

The positive innovation variance is not a lower bound on the coupling
of any given physical source to that innovation. The note correctly
retains this missing implication, and correctly describes Xi as a
centered bridge-dependent response rather than a standalone one-slice
physical source. No unconditional physical completeness follows.

## 4. Separation from our TT2 and NI4

| Item | Object and geometry | Proven obstruction or admission | Distinction |
|---|---|---|---|
| Incoming R2/R4 | True stationary Doob observable `F=Psi/Omega` on the ordinary finite3-torus, with periods>=4 and an actual adjacent-time bridge | Complete low-window local conditional variances and orthogonal conditional responses are small; collective coupling remains unproved | Neither statement says all local mixed-probe expectations determine Psi or that a specified trial reaches Omega. |
| TT2 | Actual connected planar disk; complete physical eigenstates; beta->infinity at each fixed L, then L->infinity | A bounded-energy sequential excitation can agree with the vacuum on every displayed mixed magnetic/kinetic local probe while remaining orthogonal | Mixed expectation agreement is not conditional-variance suppression of Psi/Omega. Geometry and limit order also differ. No duplicate and no contradiction. |
| NI4 | Actual three-link one-site spatial torus, outside the incoming periods>=4 contract; inherited SK7 vacuum occupation input | Bare magnetic seed and actual Perron vacuum separate in TV/fidelity; sublogarithmic temporal preparation remains inadequate | This compares two actual measures/states and a specific preparation, not the full physical low-window conditional response. The bare seed is not presumed low-energy-admitted. |

The common lesson is a carefully scoped failure of a local-to-global
inference, but the mathematical results are different. Their hypotheses
must not be combined by silently identifying magnetic seed law, vacuum law,
Doob observable, bridge response, and raw physical wavefunction.

## Disposition

The incoming note can be preserved and linked as a separately scoped
PROVED-DRAFT companion. This review adds no ETD event, endorses no unaudited
SD5 dependency, and validates no absent archive replay. The full four-dimensional
physical mass gap and the actual collective conditional-variance input stay OPEN.

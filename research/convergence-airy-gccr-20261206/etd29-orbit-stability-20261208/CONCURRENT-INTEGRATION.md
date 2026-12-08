# ETD29 — integration of the concurrent odd-transfer and localized spectral packets

2026-12-08. Status: **PROVED-DRAFT finite identities and inequalities; actual Wilson occupation estimates OPEN.** This file records mathematical strengthening and same-model internal cross-review performed during the current ETD29 integration. It is not an additional ETD cycle, an external-model review, a formal verification, or a physical mass-gap proof.

## Provenance and exact scope

The conditional odd-transfer construction and original parity-frustration gate belong to the concurrent ETD28 packet at [81ca4851a5bf88ea1d340314e6699fdade6c9683](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/81ca4851a5bf88ea1d340314e6699fdade6c9683/research/convergence-airy-gccr-20261206/ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md), specifically R2–R4. The localized spectral-compression gate belongs to **AUX5** of the separate ETD28-AUX packet at [bd8e2cc2f2b584fd1ebc6f386b392125d1ef365a](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/bd8e2cc2f2b584fd1ebc6f386b392125d1ef365a).

The AUX review in this file is restricted to **AUX5**. It does not certify AUX1–AUX4, their inherited ETD11 tail input, their chart estimates, or their proposed Gaussian conditional comparison. None of those four sections is a premise of the proofs below. In particular, the localized spectral estimate is not being declared paid by ultraviolet conditional noise.

The current integration contributes: a dimension-free weak-reference perturbation bound for the entire actual odd-transfer path; its two-route and four-cycle consequences; a strengthened full-even-gap constant; and an exact amplitude/phase decomposition of the actual frustration loss. The pointwise hyperbolic product lemma is the current ETD29 algebra result. The amplitude/phase decomposition is the current parallel detector-analysis contribution. AUX5 itself already uses the sharper nonnegative domination of the even Dirichlet form; its use below to improve the ETD28 R3 constant is a current integration strengthening.

The smooth coherent collar and its sharp coherent action cost also appear in concurrent ETD28 R1. Their appearance in the associated ETD29 detector material is overlapping derivation and reuse, not an additional discovery or an additional ETD cycle.

### Physical application contract

Use the exact finite-lattice Wilson seam reduction of the pinned packets. The source is nonnegative and integrable, supported outside both private seam variable sets, and independent of the target label \(m=t_{23}\). Keep the source and every original outside factor. At each fixed value of the other labels \(k\), the **prior** target weights are equal:

\[
\Pr_{\rm prior}(m=0\mid k)=\Pr_{\rm prior}(m=1\mid k)=\tfrac12.
\]

Equal unconditional target probabilities alone do not replace this requirement. No assertion is made that the interacting posterior target probabilities are equal.

Condition as in ETD28 R2 on the actual retained exterior and the initial projective boundary. The projective slice is \(SU(2)^M/\{\text{simultaneous }\pm1\}\), not \(SO(3)^M\); relative center information is retained. All conditional expectations below use the actual strong conditional law. Its even transition densities, Doob messages, slice marginals, terminal source, and exterior mixing law remain unchanged throughout a weak-reference substitution.

The strip direction in these constructions is an auxiliary conditional transfer direction. It has not been identified with physical transfer time. The existence of source-uniform physical occupation, complete neutral/electric spectral control, spatial extension, and the stated continuum limit remains open.

## 1. Abstract actual-law setup

For an ordered path of slices, let \((X_i,\pi_i)\), \(0\leq i\leq n\), be their actual projective probability spaces. Each positive joint density \(q_i\), relative to \(\pi_i\otimes\pi_{i+1}\), satisfies both marginal normalizations:

\[
\int q_i(x,y)\,d\pi_{i+1}(y)=1,
\qquad
\int q_i(x,y)\,d\pi_i(x)=1.
\]

The spaces and marginals may differ at every slice. No stationarity is required. Define

\[
(Q_i f)(x)=\int q_i(x,y)f(y)\,d\pi_{i+1}(y).
\]

Conditional Jensen and the second marginal identity give

\[
\|Q_i f\|_{L^2(\pi_i)}^2
\leq\int q_i(x,y)|f(y)|^2\,d\pi_i(x)d\pi_{i+1}(y)
=\|f\|_{L^2(\pi_{i+1})}^2.
\]

For real measurable edge multipliers \(\xi_i,d_i\in[-1,1]\), set

\[
T_i^\xi=q_i\xi_i,
\qquad T_i^d=q_i d_i,
\]

with the same integration convention. These are contractions by absolute-value domination by \(Q_i\).

For a band with positive strong and weak endpoint kernels \(K_i,K_i'\) and \(K_i^{\rm wk},(K_i^{\rm wk})'\), the usual odd responses obey

\[
\xi_i=\frac{d_i+\rho_i}{1+d_i\rho_i},
\qquad
\rho_i=\frac{K_i^{\rm wk}-(K_i^{\rm wk})'}
{K_i^{\rm wk}+(K_i^{\rm wk})'},
\]

where \(d_i\) is the odd response of the strong/weak kernel ratio. The weak-reference estimate \(|\rho_i|\leq\eta_i<1\) is a separate inherited input. This file does not prove its geometric availability for arbitrary band lengths. A connector is retained exactly by setting \(d_i=\xi_i\), \(\rho_i=0\).

Importantly, \(T_i^d\) uses the **actual** \(q_i\). It is not the odd operator obtained by recomputing the chain under the weak Wilson ensemble.

## 2. Dimension-free hyperbolic product stability

### Lemma 2.1

Suppose

\[
\xi_i=\tanh\bigl(\operatorname{arctanh}d_i+
\operatorname{arctanh}\rho_i\bigr),
\qquad |\rho_i|\leq\eta_i<1.
\]

Write \(\eta_* =\max_i\eta_i\). Then, for strict interior values,

\[
\left|\operatorname{arctanh}\prod_i\xi_i
-\operatorname{arctanh}\prod_i d_i\right|
\leq\operatorname{arctanh}\eta_*.
\]

Consequently, with boundary values included by continuity,

\[
\boxed{
\left|\prod_i\xi_i-\prod_i d_i\right|
\leq e_*:=\Delta(\eta_*)
=\frac{2\eta_*}{1+\sqrt{1-\eta_*^2}}.
}
\]

There is no factor depending on the number of edges or bands.

**Proof.** Let

\[
F(u)=\operatorname{arctanh}\prod_i\tanh u_i,
\qquad a_i=|\tanh u_i|.
\]

Its gradient satisfies

\[
\sum_i|\partial_iF|
=\frac{\sum_i(1-a_i^2)\prod_{j\ne i}a_j}
{1-\prod_i a_i^2}\leq1.
\]

For an explicit induction, suppose \(P=\prod_{i\leq j}a_i\) and the numerator sum on those indices is \(S\leq1-P^2\). Appending \(a\in[0,1]\) gives

\[
aS+P(1-a^2)
\leq(a+P)(1-aP)
\leq(1+aP)(1-aP).
\]

The last step is equivalent to \((1-a)(1-P)\geq0\). Thus \(F\) is 1-Lipschitz for the sup norm. Apply this to the arguments \(u_i=\operatorname{arctanh}d_i\) and \(u_i+\operatorname{arctanh}\rho_i\).

The greatest difference between two hyperbolic tangents whose arguments differ by at most \(c\) is \(2\tanh(c/2)\). With \(c=\operatorname{arctanh}\eta_*\), this is precisely \(\Delta(\eta_*)\). The single-factor example attains the constant; additional factors approaching \(+1\) show sharpness as a uniform product bound for any fixed number of factors. This sharpness statement is algebraic, not a claim that a particular Wilson geometry attains equality. \(\square\)

### Theorem 2.2: actual-path operator stability

On the nonstationary actual path of section 1,

\[
\boxed{
\left|
\left(T_0^\xi\cdots T_{n-1}^\xi
-T_0^d\cdots T_{n-1}^d\right)f
\right|
\leq e_* Q_0\cdots Q_{n-1}|f|.
}
\]

In particular,

\[
\boxed{
\left\|T_0^\xi\cdots T_{n-1}^\xi
-T_0^d\cdots T_{n-1}^d\right\|_{2\to2}
\leq e_*.
}
\]

**Proof.** Expand each composition as the integral over its intermediate projective slices. Both products have the identical nonnegative path weight \(\prod_iq_i\). Their difference has multiplier \(\prod_i\xi_i-\prod_i d_i\), bounded pointwise by Lemma 2.1. Integrating its absolute value proves the pointwise domination. The \(L^2\) bound follows from the Markov contraction of the even path. No independence of exterior configurations or bands is invoked. \(\square\)

This argument is performed after conditioning on the actual exterior. If \(\eta_*\) depends on that exterior, the conditional bound is integrated against the unchanged actual exterior law. A deterministic uniform \(\eta_*\) can be taken outside that integral. An uncontrolled average of edgewise reference errors is not a substitute for the stated pathwise bound.

## 3. Two-route and four-cycle stability

For one actual slice pair \((X,Y)\), abbreviate its joint density by \(q\). Let \(Q=q\), and define kernels on \(Y\times Y\):

\[
D(y,y')=\int q(x,y)q(x,y')\,d\pi_X(x),
\]

\[
B_\xi(y,y')=\int q(x,y)q(x,y')
\xi(x,y)\xi(x,y')\,d\pi_X(x),
\]

with \(B_d\) defined by replacing both multipliers by \(d\). Then \(D=Q^*Q\) is positive self-adjoint and Markov on \(L^2(\pi_Y)\); \(B_\xi=(T^\xi)^*T^\xi\) and \(B_d=(T^d)^*T^d\) are positive as operators. Their kernels can have negative entries, but \(|B_\xi|,|B_d|\leq D\) pointwise.

### Corollary 3.1: two-route loss

The two-factor instance of Lemma 2.1 gives

\[
\boxed{|B_\xi-B_d|\leq e_*D.}
\]

Consequently,

\[
\|B_\xi-B_d\|_{2\to2}\leq e_*.
\]

Define the actual mean frustration loss by

\[
\delta_{\rm fr}(\xi)
=1-\iint |B_\xi(y,y')|\,d\pi_Y(y)d\pi_Y(y').
\]

Because \(\iint D=1\),

\[
\boxed{
|\delta_{\rm fr}(\xi)-\delta_{\rm fr}(d)|\leq e_*.
}
\]

The proof compares the two-edge products before integration. It avoids the factor two which would follow from a generic perturbation estimate for \(T^*T\).

### Corollary 3.2: the four-cycle normalization cost

Assume the Hilbert–Schmidt quantities below are finite. Write

\[
L_4=\iint D(y,y')^2\,d\pi_Y(y)d\pi_Y(y').
\]

Expanding a trace yields the positive four-edge weight

\[
W_4=q(x,y)q(x,y')q(x',y')q(x',y)
\]

against \(d\pi_X(x)d\pi_X(x')d\pi_Y(y)d\pi_Y(y')\). Its total mass is \(L_4\), not one. Applying Lemma 2.1 to the four odd multipliers therefore gives

\[
\boxed{
\left|\operatorname{Tr}(B_\xi^2)
-\operatorname{Tr}(B_d^2)\right|
\leq e_*L_4.
}
\]

The corresponding four-cycle frustration quantities \(F_4=L_4-\operatorname{Tr}(B^2)\) have the same difference bound. Since \(D\) has the constant eigenfunction with eigenvalue one, \(L_4\geq1\) whenever this trace is defined. Its excess is a real cost. It must not be replaced by a free error \(e_*\).

The same method applies to two complete path kernels and to their four-cycle expansion, provided their actual even path weights are retained and the required trace is finite.

## 4. Lift covariance and normalization invariants

A change of measurable representative at slice \(i\) is a sign function \(\sigma_i(x)\in\{\pm1\}\). It transforms each of \(\xi_i,d_i,\rho_i\) by

\[
\sigma_i(x)\sigma_{i+1}(y).
\]

The Möbius identity is unchanged: the numerator receives this sign while the product \(d_i\rho_i\) in the denominator is unchanged. The actual projective density \(q_i\), its marginals, and its even messages are unchanged.

Along an open path, every intermediate sign occurs twice and cancels. Only the two endpoint signs survive, so each odd path operator transforms by unitary sign multiplication at its endpoints. A two-route \(B\) is conjugated by the output sign function. On a four-cycle every sign cancels. Thus the absolute kernel bounds, operator norms, \(\delta_{\rm fr}\), and trace comparisons above are lift invariant.

These statements concern the real \(\mathbb Z_2\) odd channel of the actual projective reduction. They do not identify different quotient spaces, permit replacing the actual conditioning by a coarser observation, or establish a corresponding hyperbolic product theorem for arbitrary complex phases.

## 5. A stronger full-even-gap inequality

This section strengthens concurrent ETD28 R3. Let

\[
C=|B|\leq D,
\qquad d(y)=1-\int C(y,y')\,d\pi_Y(y'),
\qquad \delta=\int d\,d\pi_Y\in[0,1].
\]

The kernel \(C\) is nonnegative and symmetric, with row sums at most one. It is **not** assumed positive semidefinite as an operator. Set

\[
\gamma=1-\|D|_{L^2_0(\pi_Y)}\|\in[0,1].
\]

For a singleton space use \(\gamma=1\). The following estimate also applies when a verified smaller Poincaré constant is used in place of \(\gamma\).

### Theorem 5.1

\[
\boxed{
\|T\|^2\leq1-\frac{\gamma\delta}{2+\delta}
\leq1-\frac{\gamma\delta}{3}.
}
\]

**Proof.** Fix real or complex \(f\) with \(\|f\|_2=1\), and put

\[
g=|f|,\quad m=\mathbb Eg,\quad
v=\operatorname{Var}(g)=1-m^2,\quad
L=1-\langle g,Cg\rangle.
\]

Absolute-value domination gives

\[
\|Tf\|^2=\langle f,Bf\rangle
\leq\langle g,Cg\rangle=1-L.
\]

Because \(g\geq0\) and \(C\leq D\), the even Dirichlet form satisfies the direct estimate

\[
\mathcal E_D(g,g)
=1-\langle g,Dg\rangle
\leq1-\langle g,Cg\rangle=L.
\]

Hence \(\gamma v\leq\mathcal E_D(g,g)\leq L\). This is the sharper domination also used in AUX5; the factor two in the original ETD28 R3 proof is unnecessary.

Let \(P=D-C\), a nonnegative symmetric kernel with row sums \(d\). Integrating the nonnegative square \((g(y)+g(y')-m)^2\) against \(P\) gives

\[
m^2\delta
\leq2\langle g,Pg\rangle
+2\int d(y)(g(y)-m)^2\,d\pi_Y(y).
\]

Use \(0\leq d\leq1\) and

\[
\langle g,Pg\rangle=L-\mathcal E_D(g,g)
\]

to obtain

\[
(1-v)\delta\leq2L+2(1-\gamma)v.
\]

For \(\gamma>0\), insert \(v\leq L/\gamma\). The coefficient \(2-2\gamma+\delta\) is nonnegative, so

\[
\delta\leq2L+(2-2\gamma+\delta)v
\leq\frac{2+\delta}{\gamma}L.
\]

Thus \(L\geq\gamma\delta/(2+\delta)\). If \(\gamma=0\), the claimed bound is simply the contraction bound. Taking the supremum over \(f\) proves the theorem. \(\square\)

This proof uses pointwise nonnegativity of \(C\), not a false positivity claim about its spectrum. It also retains the actual even-gap requirement; the rare-trap obstruction of ETD28 R6 is not removed.

For a sequence of actual bridges, Theorem 5.1 implies

\[
\prod_i\|T_i\|
\leq\exp\left[-\frac12\sum_i
\frac{\gamma_i\delta_i}{2+\delta_i}\right]
\leq\exp\left[-\frac16\sum_i\gamma_i\delta_i\right].
\]

No optimality of the constant \(1/3\) is asserted.

## 6. Exact amplitude and phase components of frustration

This decomposition is taken from the current parallel detector-analysis return and is verified here on the same actual slice-pair law. It separates two positive losses without changing \(q\).

Use the probability law

\[
d\mathbb P_D(y,y')=D(y,y')\,d\pi_Y(y)d\pi_Y(y').
\]

For \(D(y,y')>0\), let the actual two-route posterior be

\[
d\nu_{y,y'}(x)
=\frac{q(x,y)q(x,y')}{D(y,y')}\,d\pi_X(x).
\]

Set

\[
r(x;y,y')=\xi(x,y)\xi(x,y'),\quad
a=\mathbb E_{\nu_{y,y'}}|r|,\quad
z=\frac{\mathbb E_{\nu_{y,y'}}r}{a}
\]

when \(a>0\), and set \(z=0\) when \(a=0\). Values on \(D=0\) can be chosen arbitrarily; those pairs have zero \(\mathbb P_D\)-mass. Then

\[
B(y,y')=D(y,y')a(y,y')z(y,y').
\]

Consequently,

\[
\boxed{
\delta_{\rm fr}
=\delta_{\rm amp}+\delta_{\rm phase},
}
\]

where

\[
\delta_{\rm amp}=\mathbb E_D(1-a),
\qquad
\delta_{\rm phase}=\mathbb E_D[a(1-|z|)].
\]

Both terms are nonnegative, and their sum is at most one.

### Exact amplitude identity

Let

\[
m(x)=\int q(x,y)|\xi(x,y)|\,d\pi_Y(y).
\]

Fubini gives \(\mathbb E_Da=\mathbb E_{\pi_X}m(x)^2\). Therefore

\[
\boxed{
\begin{aligned}
\delta_{\rm amp}
&=1-\mathbb E_{\pi_X}m(x)^2\\
&=\mathbb E_{q\pi_X\pi_Y}(1-\xi^2)
+\mathbb E_{\pi_X}
\operatorname{Var}_{q(x,\cdot)\pi_Y}(|\xi|).
\end{aligned}
}
\]

The second equality follows by adding and subtracting the actual conditional second moment of \(|\xi|\). Thus amplitude loss includes both edge-parity uncertainty and variation of the edge amplitude within the actual conditional output law.

### Exact positive phase expression

Write \(r_+=\max(r,0)\) and \(r_-=\max(-r,0)\). Since

\[
\mathbb E_\nu|r|-|\mathbb E_\nu r|
=2\min(\mathbb E_\nu r_+,\mathbb E_\nu r_-),
\]

the phase contribution has the explicit positive form

\[
\boxed{
\delta_{\rm phase}
=2\mathbb E_D\min\left(
\mathbb E_{\nu_{y,y'}}r_+,
\mathbb E_{\nu_{y,y'}}r_-\right).
}
\]

It measures coexistence of opposite two-edge route parities after their actual amplitudes have been included. The posterior and the outer \(D\)-law are normalized as displayed; replacing either by an unweighted route average is not licensed.

Under a lift change, \(r\) acquires only the common endpoint sign \(\sigma_Y(y)\sigma_Y(y')\). Its positive and negative parts either stay fixed or exchange. Thus \(a\), \(|z|\), \(\delta_{\rm amp}\), and \(\delta_{\rm phase}\) are invariant. Positivity of these formulas does not supply an occupation lower bound, and their existence alone is not a characterization of non-Abelian confinement.

## 7. Restricted audit of AUX5: localized spectral compression

The following is the AUX5 estimate, with its threshold renamed \(\tau\) to distinguish it from a weak-reference error \(\eta_i\). It is reproduced with a complete proof to record precisely what was audited.

Let \(D=Q^*Q\), \(C=|B|\), and \(d=1-C1\) as above. For \(0<\tau\leq1\), put

\[
w=(1-d/\tau)_+,\qquad M_w f=\sqrt w\,f.
\]

Suppose an integer \(m\geq1\) and \(\zeta>0\) satisfy

\[
\|M_wD^mM_w\|\leq1-\zeta.
\]

Then

\[
\boxed{
\|T\|^2
\leq1-
\frac{\zeta}{m+2/\tau+2\sqrt{m/\tau}}.
}
\]

**Proof.** For norm-one \(f\), set \(g=|f|\) and \(L=1-\langle g,Cg\rangle\). The symmetric sub-Markov energy decomposition gives

\[
L=\int d g^2\,d\pi_Y+\mathcal E_C(g,g)
\geq\int d g^2\,d\pi_Y,
\]

and nonnegative domination gives \(\mathcal E_D(g,g)\leq L\). Put \(h=M_wg\). Since

\[
(1-\sqrt w)^2\leq1-w\leq d/\tau,
\]

we have

\[
\|g-h\|^2\leq L/\tau,
\qquad \|h\|^2\geq1-L/\tau.
\]

The compression assumption implies

\[
\langle h,D^m h\rangle
=\langle g,M_wD^mM_wg\rangle\leq1-\zeta,
\]

so

\[
\zeta-L/\tau\leq\langle h,(I-D^m)h\rangle.
\]

The spectrum of the positive contraction \(D\) lies in \([0,1]\). Thus

\[
0\leq I-D^m\leq m(I-D),\qquad I-D^m\leq I.
\]

The triangle inequality for the seminorm induced by \(I-D^m\) yields

\[
\begin{aligned}
\sqrt{\langle h,(I-D^m)h\rangle}
&\leq\sqrt{\langle g,(I-D^m)g\rangle}
+\|h-g\|\\
&\leq\sqrt{mL}+\sqrt{L/\tau}.
\end{aligned}
\]

Combining and rearranging gives

\[
\zeta\leq
L\left(m+2/\tau+2\sqrt{m/\tau}\right).
\]

Finally \(\|Tf\|^2\leq1-L\), proving the claim. \(\square\)

A sufficient input is

\[
\operatorname{Tr}(M_wD^mM_w)\leq1-\zeta,
\]

provided the positive compression is trace class. In particular, \(Q\) Hilbert–Schmidt implies \(D=Q^*Q\) trace class and suffices for every integer \(m\geq1\). This trace is a closed actual \(D\)-path integral with a weight at its endpoint. It is not the stationary average \(\mathbb Ew\).

The audit confirms the displayed AUX5 implication under these hypotheses. It does not establish its norm or trace premise for the isotropic Wilson refinement. It does not certify AUX1–AUX4 or import their ultraviolet constructions as a replacement for this premise.

## 8. Combined actual-law gate and remaining input

For each actual bridge, one may take the larger of any independently established squared-norm losses, for example

\[
c_i^{\rm gap}=
\frac{\gamma_i\delta_i}{2+\delta_i},
\qquad
c_i^{\rm loc}=
\frac{\zeta_i}{m_i+2/\tau_i+2\sqrt{m_i/\tau_i}}.
\]

A term is used only when its hypotheses have been proved under that same actual conditional law; an unavailable bound contributes zero. With \(c_i=\max(c_i^{\rm gap},c_i^{\rm loc})\), actual connectors retained, and the normalized initial and terminal odd observables of ETD28 R2,

\[
|b|\leq
\mathbb E_{\rm actual\ exterior}
\exp\left[-\frac12\sum_i c_i\right].
\]

If the losses are instead established for \(T_i^d=q_i d_i\), all even operators and actual marginals remain identical. First apply the norm bounds to the relative-channel product, then apply Theorem 2.2 to the whole path. This gives

\[
\boxed{
|b|\leq
\mathbb E_{\rm actual\ exterior}
\exp\left[-\frac12\sum_i c_i(d)\right]+e_*.
}
\]

One need not subtract a reference error from every individual frustration loss before composing. The single \(e_*\) controls the entire substitution. If the certified reserve sum exceeds \(A\) outside an actual exterior event of probability \(\varepsilon\), the corresponding finite-bias bound is

\[
\boxed{
|b|\leq\varepsilon+(1-\varepsilon)e^{-A/2}+e_*.
}
\]

For exterior-dependent \(e_*\), replace its last occurrence by its expectation under the unchanged actual exterior law. These estimates have no factor proportional to the band count in the weak-reference error.

The remaining research input is the actual, source-compatible occupation of a positive reserve at the required physical geometry, including rare low-loss directions. Neither the algebraic perturbation theorem, the positive amplitude/phase decomposition, nor the AUX5 implication proves that occupation. A finite-bias result must also meet the numerical threshold required by the subsequent spatial and spectral argument. All-source physical transfer contraction and the continuum Yang–Mills mass gap remain open.

## Review and evidence status

This file contains explicit derivations and a restricted same-model internal audit of the pinned ETD28 R2–R4 and AUX5 interfaces. It claims no audit of AUX1–AUX4, no new interacting Wilson Gibbs samples, no interval arithmetic certificate, no Lean replay, and no external model invocation. Finite numerical diagnostics in the associated ETD29 integration are checks of stated identities, not substitutes for the proofs or for the missing physical occupation estimate. These parallel integration strengthenings are part of the current ETD29 return and do not increase the count of completed ETD cycles.

# Independent review of concurrent ETD08 R7–R10

Date: 2026-12-06. Reviewed commit: `de79e8b2fd76d502db07bb3ac80af6baf71c0fe7`, file `research/convergence-airy-gccr-20261206/ETD08-TEN-TRIGGERS.md`.

Scope: SK1, SK2, local heat trace, EE1, EB1–EB3, and reflected Hilbert–Schmidt interface. This is a mathematical review, not a new ETD cycle, a re-audit of every external source, or a proof of Wilson applicability. No repository file was modified.

## Verdict

**The displayed inequalities and their directions pass, with one explicit scope repair recommended before integrating EB3 into a physical/even Hilbert-space statement:** an arbitrary sign-balanced reference need not make its entropy cost invariant under gauge and center symmetries. The bad set derived from that cost therefore need not preserve the physical/even space. This can be repaired at zero extra averaged entropy cost by orbit-averaging the row cost, as proved in §6 below. Alternatively, all compressions can be defined on the full ambient configuration-space Hilbert space; then the SK2 proof needs no bad-set invariance.

The distinction between stationary, thermal, and reflected pair laws is mathematically essential and correctly present in the draft. Below I make the three laws explicit and show on the draft's own rare-state family that replacing the required thermal entropy by a stationary average would make the conclusion false.

There is no contradiction with BC1–BC3. SK1 uses an even gap that BC2 avoids. SK2 uses a local even trace/escape certificate that can avoid a global gap. EB1–EB3 offer entropy-based ways of paying for killing. BC2–BC3 offer transport-to-killing and trial-Perron residual certificates. None of these physical constants has yet been supplied for the actual weak-coupling Wilson continuum regime.

## 1. Common Hilbert space and kernels

Use the draft's actual Perron measure $\pi=\psi^2dU$, and write the even block as a Markov kernel $Q(x,dy)=q(x,y)\pi(dy)$, with $q(x,y)=q(y,x)$. Let the odd block have density $s(x,y)$, and put

$$
b(x,y)=s(x,y)/q(x,y),\quad R(x,dy)=|s(x,y)|\pi(dy),
\quad k=1-R1.
$$

The even/odd projection identities give $|s|\le q$. The positive-kernel envelope $R$ need not be positive semidefinite; it is nevertheless symmetric and substochastic. The original $Q$ and $S$ are positive semidefinite. These distinctions are used correctly.

For a normalized odd physical source $f$, $h=|f|$ is nonnegative and center-even, with $\|h\|_2=1$. Then

$$
\langle f,Sf\rangle\le\langle h,Rh\rangle,
\qquad d:=1-\langle h,Rh\rangle\ge0.
$$

Two useful inequalities are

$$
d\ge\int kh^2\,d\pi,
\qquad d\ge\langle h,(I-Q)h\rangle.
\tag{1.1}
$$

The first is the soft-killing Dirichlet identity. The second uses **nonnegativity of $h$** and entrywise $R\le Q$; it would not follow from a general operator ordering $R\preceq Q$, which is not assumed. The draft uses it in the correct context.

This is the same actual-law normalization as BC1, applied to the chosen physical-time block rather than a microscopic step.

## 2. SK1: even-gap plus stationary killing

Let $a=\int h\,d\pi$, $\kappa=\int k\,d\pi$, and assume the centered even gap of $Q$ is at least $\gamma$. From (1.1),

$$
\operatorname{Var}_\pi h\le d/\gamma.
$$

Since $0\le k\le1$,

$$
a\sqrt\kappa
\le\|\sqrt{k}h\|_2+\|\sqrt{k}(h-a)\|_2
\le\sqrt d+\sqrt{d/\gamma}.
$$

Using $a^2=1-\operatorname{Var}h\ge1-d/\gamma$ and rearranging gives exactly

$$
d\ge\frac{\gamma\kappa}
{\kappa+(1+\sqrt\gamma)^2}.
$$

There is no reversed bound or missing factor. This is a conditional theorem with a genuine even-gap input. It does not contradict BC1's mean-killing counterexample, where that gap degenerates.

## 3. SK2: local compression and heat trace

Let $G$ be any measurable set on which $k\ge\eta$, and put $B=G^c$. The proof needs this inclusion, not the exact equality $G=\{k\ge\eta\}$. Thus EB3 may use a more conservative certified good set.

Suppose $\|1_BQ^m1_B\|\le1-\zeta$. Write $A=I-Q^m$. The spectral assumptions $0\preceq Q\preceq I$ imply

$$
0\preceq A\preceq m(I-Q),\qquad A\preceq I.
$$

For $h=h_B+h_G$, one has

$$
\sqrt\zeta\,\|h_B\|_2
\le\|A^{1/2}h_B\|_2
\le\sqrt{md}+\|h_G\|_2,
\quad \|h_G\|_2^2\le d/\eta.
$$

Adding the squared component bounds yields exactly

$$
d\ge
\left[\eta^{-1}+\zeta^{-1}(\sqrt m+\eta^{-1/2})^2\right]^{-1}.
$$

This argument does not assume a full even-sector gap. It requires a bound on a **localized compression** of an actual even operator. It is compatible with BC2's example in which inter-basin even mixing tends to zero but every basin has an accessible killing anchor.

### Trace and purity directions

When $Q^m$ is positive trace class and its diagonal formula is justified,

$$
\|1_BQ^m1_B\|\le\operatorname{Tr}(1_BQ^m1_B)
=H_m\,\pi_{\mathrm{therm},m}(B),
$$

where

$$
H_m=\operatorname{Tr}Q^m,\qquad
\pi_{\mathrm{therm},m}(dx)=q_m(x,x)\pi(dx)/H_m.
$$

The draft correctly states the trace-class/diagonal premise rather than substituting a sampled stationary density. Even-power Hilbert–Schmidt factorization supplies the diagonal formula where the kernel hypotheses hold.

If the eigenvalues of $Q$ are $1=\lambda_0\ge\lambda_1\ge\cdots\ge0$, then

$$
u_m=\frac{\sum_i\lambda_i^{2m}}{H_m^2}
\le\frac{\sum_i\lambda_i^m}{H_m^2}=\frac1{H_m}.
$$

Consequently $u_m\ge u_0>0$ really does imply $H_m\le1/u_0$. The direction is correct.

The optional smoothing inequality is also correct:

$$
\|1_BQ^m1_B\|_{2\to2}
\le C_p\,\pi(B)^{1/2-1/p}
$$

follows by Hölder on the output and $\|Q^m\|_{2\to p}\le C_p$. It pays a different, explicitly stated smoothing input.

## 4. EE1 and EB1–EB2: entropy orientation and normalization

### Exchange entropy

If a bijection flips the binary sign, the pushed law has opposite mean. Thus total variation is at least $|b|$. The Hellinger estimates give

$$
|b|^2\le1-e^{-D(\mu\|J_*\mu)},
\qquad1-|b|\ge\tfrac12e^{-D(\mu\|J_*\mu)}.
$$

The binary divergence between the sign law and its swapped law is $2b\operatorname{artanh}b$, so the stated data-processing lower bound is correct.

For a Haar-preserving **involution**, $\delta=\log[w(Jx)/w(x)]$ is the log density of $J_*\mu$ relative to $\mu$. The normalization $\log\mathbb E_\mu e^\delta=0$ gives

$$
-\mathbb E_\mu\delta
=\int_0^1(1-t)\operatorname{Var}_{\mu_t}\delta\,dt.
$$

For a non-involutive map, the inverse map and its Radon–Nikodym/Jacobian factor must be used; the draft explicitly requires these factors. The variance identity is not licensed by a guessed action increment.

### Balanced-reference entropy

For a sign-balanced reference, the direction $D(\widehat\nu\|\nu)$ is essential. Its binary data-processing lower bound is

$$
\tfrac12\log\frac{1/2}{(1+b)/2}
+\tfrac12\log\frac{1/2}{(1-b)/2}
=-\tfrac12\log(1-b^2).
$$

Both displayed EB1 inequalities follow with the factor **two** in the exponent. The approximate-balance bound follows from binary entropy at most $\log2$ and is also correct.

Keeping the actual skeleton marginal and replacing one conditionally independent layer bit by a fair bit produces a genuinely balanced reference. Leaving the interiors conditionally unchanged removes their contribution to the chain-rule divergence. The selected bit contributes

$$
D(\operatorname{Bern}(1/2)\|\operatorname{Bern}(p_j))
=\log\cosh(F_j/2).
$$

The minimizing measurable selector therefore gives the claimed average of the cheapest layer cost. Pushing this augmented law to canonical parity may decrease KL by data processing; equality should not be asserted after an arbitrary noninjective pushforward. The draft does not require such an equality.

### Multiscale ledger

For actual conditional kernel $K=\widehat K e^R/\widehat K(e^R)$,

$$
D(\widehat K\|K)=\log\widehat K(e^R)-\widehat K(R)
=\int_0^1(1-t)\operatorname{Var}_{\widehat K_t}(R)\,dt.
$$

The chain rule averages these conditional divergences under the **reference history law**, as the draft says. Arbitrary marginal errors from separate coarse scales cannot be summed as though they formed that history. Additive constants cancel only in a conditional kernel where they truly are constants; source-dependent normalization must remain in the residual when the source is updated.

## 5. Three different external pair laws

For the same block $Q$, the laws needed by the respective arguments are:

| Role | Exact law | Important distinction |
|---|---|---|
| Stationary Perron pair | $\pi(dx)Q(x,dy)$ | Reversible; used for mean killing |
| Thermal row law in EB3 | $\pi_{\mathrm{therm},m}(dx)Q(x,dy)$ | Generally not stationary or symmetric |
| Reflected two-block pair | $\omega(dx,dy)=q(x,y)^2\pi(dx)\pi(dy)/H_2$ | Symmetric; its marginals are $\pi_{\mathrm{therm},2}$ |

Even though the reflected pair's marginal is thermal, its conditional transition is

$$
\omega(dy\mid x)=\frac{q(x,y)^2}{q_2(x,x)}\pi(dy),
$$

which is generally **not** $Q(x,dy)$. Equal marginals do not permit swapping the pair-law entropy budget.

An exact three-state check takes uniform $\pi$ and the symmetric transition matrix

$$
Q=\begin{pmatrix}
4/5&1/10&1/10\\
1/10&3/5&3/10\\
1/10&3/10&3/5
\end{pmatrix}.
$$

Its eigenvalues are $1,7/10,3/10$, $H_2=79/50$, and
$\pi_{\mathrm{therm},2}=(33,23,23)/79$.
For the pair $(0,1)$, the stationary, thermal-row, and reflected masses are respectively

$$
\frac1{30},\qquad\frac{33}{790},\qquad\frac1{158}.
$$

The thermal-row law is not symmetric: the reverse pair has mass $23/790$. All these normalization checks were executed with exact fractions; results are in `CONCURRENT-ETD08-LAW-CHECKS.json`.

### Rare-source stress test using the draft's admissible control

Let $\pi=(1-e,e)$, $Q=(1-e)I+e\Pi$, and let the only nonzero entry of the odd block be
$S_{BB}=(1-e)Q_{BB}$, where $Q_{BB}=1-e+e^2$.
The admissible center lift is strictly positive and PSD, and $\|S\|\to1$.

The smallest balanced-reference cost for the only nonzero ratio is

$$
D_{BB}=-\tfrac12\log[e(2-e)],\qquad D_{xy}=0\text{ elsewhere}.
$$

Thus $D_B=Q_{BB}D_{BB}$, $D_A=0$, and

$$
\mathbb E_\pi D_x=eQ_{BB}D_{BB}\longrightarrow0.
$$

Stationary averaged entropy therefore cannot replace EB3's thermal input. Indeed, for every fixed $m$,

$$
\pi_{\mathrm{therm},m}(B)
=\frac{e+(1-e)^m(1-e)}{1+(1-e)^m}
\longrightarrow\tfrac12,
$$

so

$$
\mathbb E_{\pi_{\mathrm{therm},m}}D_x
\sim\tfrac14\log(1/e)\longrightarrow\infty.
$$

Likewise $\omega(B,B)=Q_{BB}^2/H_2\to1/2$, and the reflected mean of $D$ diverges. The correctly weighted gates detect the rare slow source that a stationary average misses. This is fully consistent with BC1's no-go result.

## 6. EB3: correct rate, with an explicit bad-set invariance repair

Pointwise EB1 and Jensen give

$$
k(x)=\int(1-|b(x,y)|)Q(x,dy)
\ge\tfrac12e^{-2D_x},\qquad D_x=\int D(x,y)Q(x,dy).
$$

For $B=\{D_x>d_0\}$, the thermal Markov estimate and trace bound yield

$$
\|1_BQ^m1_B\|
\le H_m\pi_{\mathrm{therm},m}(B)
\le H_*K_*/d_0.
$$

Thus $\eta=\tfrac12e^{-2d_0}$, $\zeta=1-H_*K_*/d_0>0$ give exactly the SK2 constant quoted in EB3. The norm direction, use of Markov's inequality, and physical-time conversion are correct.

**The scope point:** a reference chosen separately for each endpoint need not be gauge/center covariant. Its cost $D_x$, and hence this bad set, is not automatically invariant. SK2's proof is valid on ambient $L^2(\pi)$ even for a non-invariant set, but multiplication by its indicator is not an endomorphism of the physical/even subspace.

A minimal exact example is $Q=\Pi$ on two equiprobable states with center swapping them, and $B$ containing just one state. Ambient $1_BQ1_B$ has trace $1/2$. If one first projects multiplication back to the one-dimensional even space, it becomes $(1/2)I$, and the resulting double compression has trace $1/4$. Hence the two interpretations cannot be silently interchanged.

### Repair without increasing the averaged budget

Let $\mathcal G$ be the compact gauge/center symmetry group under which the actual $k$ and thermal measure are invariant. Define

$$
\overline D_x=\int_{\mathcal G}D_{gx}\,dg.
$$

For every group element, $k(x)=k(gx)\ge\tfrac12e^{-2D_{gx}}$. Average and use Jensen:

$$
k(x)\ge\tfrac12\int_{\mathcal G}e^{-2D_{gx}}dg
\ge\tfrac12e^{-2\overline D_x}.
$$

Thermal invariance and Tonelli give

$$
\mathbb E_{\pi_{\mathrm{therm},m}}\overline D
=\mathbb E_{\pi_{\mathrm{therm},m}}D\le K_*.
$$

Now choose $B=\{\overline D_x>d_0\}$. The set is invariant, the same heat-trace budget applies, and the displayed EB3 contraction constant is unchanged. This repair needs no unsupported claim that the originally chosen balanced reference was itself equivariant. All requisite actual symmetries must, of course, hold within the retained static background or be explicitly accounted for in its mixing law.

## 7. Reflected Hilbert–Schmidt route

For the normalized actual blocks,

$$
\|S\|^2\le\operatorname{Tr}S^2
=\int s(x,y)^2\,\pi(dx)\pi(dy)
=H_2\mathbb E_\omega b^2.
$$

EB1 followed by Jensen gives

$$
\mathbb E_\omega b^2
\le1-\mathbb E_\omega e^{-2D}
\le1-e^{-2\mathbb E_\omega D}.
$$

The strict acceptance threshold

$$
\mathbb E_\omega D<-\tfrac12\log(1-1/H_2)
$$

for $H_2>1$ is algebraically correct. If $H_2=1$, any finite budget gives a strict bound; an infinite $H_2$ does not define this certificate.

Undoing the Perron transform gives

$$
\omega(dx,dy)
=\frac{[T_+^n(x,y)]^2\,dU(x)dU(y)}
{\operatorname{Tr}T_+^{2n}},
$$

so the draft's stated reflected law has the correct normalization and no omitted Perron factors. It cannot be sampled or estimated using the stationary pair law without an additional comparison bound.

## 8. Integration with BC1–BC3 and remaining physical inputs

- **BC1 and R8 agree:** a favorable stationary average cannot exclude survival localized in rare states.
- **SK1 is conditional on an even gap; BC2 is not.** A grounded transport certificate can anchor different slow basins without forcing rapid transitions between them.
- **SK2 and BC2 are complementary local tests.** SK2 bounds a bad-region compression using actual even smoothing/heat content; BC2 routes states to killing using surviving conductances. Either can fail while the other is useful.
- **EB1 supplies a killing lower bound, not a completed norm bound.** It can feed SK2 or grounded-flow estimates. Its entropy budget must be under the law demanded by the downstream test.
- **BC3 addresses unknown Perron weights by paying a trial residual.** The ETD08 trace formulas instead keep the exact Perron normalization. One cannot mix approximate weights into them without paying the analogue of BC3's residual/comparison error.
- **RR transfer estimates can help pay EB2, but only for a genuine marked history.** Conditional local oscillation or a rooted cluster bound can control conditional entropy; source weights, exceptional likelihood, and endpoint normalization remain part of the same law.

No bound in this review gives volume-uniform $H_*$, a Wilson coarse marked reference with uniform $K_*$, neutral-sector control, continuum construction, or box-gluing. In particular, a fixed physical-volume heat trace is not automatically uniform as physical volume tends to infinity. The draft already leaves these steps open; that limitation must remain in the integrated result.

**Recommended integration status:** accept the displayed finite/conditional inequalities as reviewed proof drafts; add the explicit ambient-space convention or orbit-averaged bad-set repair to EB3; preserve the three-law distinction and the rare-state entropy control as regression checks. No new ETD round should be credited for this audit.

# Zero-cycle reconciliation: ETD19 R20 and SC5

**Verdict: compatible; conditional transfer PASS.** This is a scoped integration review, **zero new ETD cycles**. No shared repository file was edited. The new prefix's positive decomposition is an explicit hypothesis here; this review is not an independent Hartman–Watson prefix certification.

## Read scope and versions

Read the complete R20 subsection of `ETD19-RESOLUTION-CONTINUATION.md` at concurrent commit `fa428744e56e42daf8bcb8dbf273ee6b48ad1ffc`, and the complete SC5 proof plus SC2's diagonal estimate. The full concurrent document was saved as `ETD19-RESOLUTION-CONTINUATION.readonly.md` to identify the source; the other R11–R19 mathematical claims were **not** reviewed. Source SHA-256: `a7d044438e46761eb26172ead746c99e3a085beb4f854ef4ee11a99a8996c735`.

R20 uses $t_1=1/(5\beta)$, rather than SC5's $t_0=1/(16\beta)$, on the unit three-sphere with generator $\Delta/2$. All formulas below use probability Haar measure and $H_t(I)=\sum_{d\ge1}d^2e^{-(d^2-1)t/2}$.

## 1. Normalization and actual-law audit

There is a factor-of-two **notation change**, not a discrepancy:

\[
 \ell_p^{\mathrm{R20}}=\tfrac12\log\frac{H_{s_p}(V_p)}{H_{s_p}(-V_p)},
 \quad L_j^{\mathrm{SC5}}=2\sum_{p\in S_j}\ell_p^{\mathrm{R20}},
 \quad r_j=\tanh\!\left(\sum_p\ell_p^{\mathrm{R20}}\right)
          =\tanh(L_j^{\mathrm{SC5}}/2).
\]

R20's event $|\ell_j|\le\operatorname{atanh}(1/2)$ is therefore exactly $|r_j|\le1/2$. Its good-angle bound $\ell_j\ge\pi^2W_j/48$ implies $1-|r_j|\le2e^{-\pi^2W_j/24}$, as written.

R20 conditions on **all original links and both endpoint center-allocation labels**, and only then uses the independence of added face noises. It does not make independent the original Wilson plaquettes. Its source is retained in the original law and must satisfy the inherited relocation eligibility; an arbitrary source depending on the added noises is excluded. The quotient is the pushforward of this full positive law. Representative changes reverse a whole stack's log odds, so $|r_j|$ and $|\ell_j|$ descend. These scopes match SC1/SC5.

For its weighted Bernoulli step, $p_p\le e^{-c/s_p}$ gives

\[
 E\exp\left[\frac c2\sum_p B_p/s_p\right]
 \le\exp\left[\sum_p e^{-c/(2s_p)}\right].
\]

At bad weight $W_j/32$, the exponent is at most
$-cW_j/64+M_je^{-5c\beta/2}\le-cW_j/128$ for sufficiently large $\beta$, since $W_j\ge5\beta M_j$. No normalization or dependence defect was found in this step. The statement is asymptotic and does not provide a numerical lower endpoint for sufficiently large beta; the separate transfer below does.

## 2. Hypothesis for the larger prefix

Assume exactly the positive-prefix assertion made in R20:

\[
 f_\beta^G=H_{t_1}*\rho'_\beta,\qquad
 \rho'_\beta\ge0,\quad\rho'_\beta(G)\le1,
 \quad(1-\delta'_\beta)f_\beta\le f_\beta^G\le f_\beta,
\]
\[
 t_1=\frac1{5\beta},\qquad
 \delta'_\beta=4(19\beta)^3e^{-59\beta/5},\qquad \beta\ge1.
\]

Here $f_\beta(q)=e^{\beta\operatorname{Re}q}/Z_4(\beta)\ge e^{-2\beta}$. The function $\beta^3e^{-59\beta/5}$ decreases for $\beta\ge1$. A positive Taylor lower sum through degree 40 proves $e^{59/5}>16\cdot19^3$, hence $\delta'_\beta<1/4$.

The displayed assertions about $\rho'_\beta$ are **assumed from R20**, not inferred from this numerical slack check. No untruncated exact divisibility is introduced.

## 3. The SC5 mass-only bound transfers to every deterministic split

For $0<s\le t_1$, let $r=t_1-s\ge0$ and $\eta_r=H_r*\rho'_\beta$, treated as a positive measure even when $r=0$. Its mass is at most one. With the translate/inverse pushforward $\eta_{r,q}$ of SC5, the actual conditional posterior is

\[
 P_q(dV)=\frac{H_s(V)\eta_{r,q}(dV)}{f_\beta^G(q)}.
\]

Thus, with full log odds $l_s(V)=\log[H_s(V)/H_s(-V)]$:

\[
 E_qe^{-l_s/2}
 \le\frac{e^{2\beta}}{1-\delta'_\beta}
       \sup_V\sqrt{H_s(V)H_s(-V)}.
\tag{R20-SC5.1}
\]

This does not bound a potentially singular residual density; it uses its mass. The equality preceding this inequality in SC5 remains valid for measures at $r=0$, with the original denominator intact.

The SC2 diagonal bound holds for all $0<s\le1$. At $\theta=\pi/2$, set $c=\pi^2/(2s)\ge(5/2)\pi^2>22.5$. The nonleading Poisson images have relative absolute sum at most $10z/(1-z)^2$, $z=e^{-2c}<e^{-45}<1/46$. Its rational envelope is $92/405<1$. Together with radial heat monotonicity this gives, exactly as in SC5:

\[
 \sup_V\sqrt{H_s(V)H_s(-V)}
 \le\frac\pi{\sqrt2}e^{s/2}s^{-3/2}e^{-\pi^2/(16s)}.
\tag{R20-SC5.2}
\]

All image tails are included. The logarithmic derivative of the s-dependent expression is positive on $0<s\le1/5$: multiplied by $s^2$, it is at least $9/16-3/10=21/80>0$. Substitute the maximal time $s=t_1$ in (R20-SC5.1–2):

\[
 E_qe^{-l_s/2}
 \le\frac\pi{\sqrt2}\frac{5^{3/2}e^{1/(10\beta)}}{1-\delta'_\beta}
       \beta^{3/2}e^{-(5\pi^2/16-2)\beta}
 \le \boxed{m'_\beta:=40\beta^2e^{-13\beta/16}}.
\tag{R20-SC5.3}
\]

For the constant use $\pi/\sqrt2<110/49$, $\sqrt5<9/4$, $e^{1/10}<10/9$, and $(1-\delta')^{-1}<4/3$. Their product is $5500/147<40$. The exponent uses $\pi^2>9$. This bound is valid for $\beta\ge1$, but is not necessarily below one in the lower part of that interval.

A concrete useful range is

\[
 \boxed{\beta\ge16\quad\Longrightarrow\quad m'_\beta<1/40.}
\]

Indeed $\beta^2e^{-13\beta/16}$ decreases for $\beta\ge16$, and the positive Taylor sum for $e^{13}$ through degree 40 exceeds $409600$. This certifies $40\cdot16^2e^{-13}<1/40$.

## 4. Transfer to dependent stacks and survival weights

For any deterministic per-face allocations $u_p+v_p+s_p=t_1$, $s_p>0$, the same conditional-only productization gives

\[
 E[e^{-L_j/2}\mid U,\text{labels}]\le(m'_\beta)^{M_j}.
\]

One then averages over the full original source law, without declaring the stacks independent. Since $1-|\tanh(L/2)|\le2e^{-L/2}$:

\[
 Z_K=E_{\mathbb Q}\prod_j|r_j|\ge1-R'_\beta,
 \qquad R'_\beta=2\sum_j(m'_\beta)^{M_j}.
\]

For $R'_\beta<1$ and $0\le q<1$:

\[
 \mathbb Q^{(j-1)}(|r_j|\le q)
 \le\frac{2(m'_\beta)^{M_j}}{(1-q)(1-R'_\beta)}.
\]

For example, $\beta\ge16$, $K=16$, $M_j=16$ gives
$R'_\beta<32/40^{16}=1/1342177280000000000000000$.
This is a bound on the **unsigned auxiliary survival estimator**, not a lower bound on physical center imbalance.

At fixed physical stack geometry $M_j=\Theta(a^{-2})$, $K=O(a^{-2})$, the estimate tends to zero for $R'_\beta$ once $\beta\ge16$, uniformly over the allowed allocations. Under the stipulated tuning $\beta=(11/(3\pi^2)+o(1))\log(1/a)$, the larger-prefix loss still satisfies $P'\delta'_\beta\to0$ for $P'=O(a^{-4})$: using $\pi^2<10$, its exponent exceeds $649/150>4$. This is conditional bookkeeping along that tuning, not a new proof of physical renormalization.

The signed endpoint formula and signed physical scalar remain OPEN. The extension to zero endpoint times uses SC5's measure-valued bridge adapter; R20 itself states positive endpoint splits. Configuration-adaptive allocations need a new normalized-law derivation and are not licensed here.

## 5. Verdict and reproducibility

- **PASS, scoped:** R20 and SC5 make the same actual-law obstruction with consistent normalizations. R20 uses a larger prefix and a different concentration proof.
- **PASS, conditional:** assuming R20's positive-prefix inequality, SC5 gives the explicit all-deterministic-split estimate above, including a singular residual endpoint.
- **OPEN / not audited here:** independent certification of the larger prefix, any signed endpoint cancellation, physical coarse-law construction, and mass-gap closure.
- **No new ETD event:** this reconciliation is not a twenty-first cycle and does not recount R20 or SC5.

`check_r20_transfer.py` executes 13 exact rational guards and writes `R20-TRANSFER-CHECKS.json`. The prefix positivity is not among those 13 checks. The script checks the arithmetic slack, tail envelope, monotonicity bounds, and finite survival example; the mathematical proof and actual-law conditions are above.

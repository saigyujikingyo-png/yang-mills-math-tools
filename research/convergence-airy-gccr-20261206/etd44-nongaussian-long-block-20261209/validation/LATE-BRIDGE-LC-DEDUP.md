# Late ETD43 bridge intake: LC1 deduplication and the remaining moment cost

Date: 2026-12-09. Reviewer: `/root/long_block_compression`. **Read-only, proof-level intake; new-event credit 0.** The frozen `long_block_compression/` packet, programs, outputs, ledger, and manifest were not modified.

## 1. Exact scope and outcome

The parent resolved the concurrent live integration at `e008ecb38153443593d16f9566e94eccdf619335`, with the new bridge proof checkpoint `8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b`. This intake fetched and read exactly the following two new proof files in full:

1. [PK43-1 — Positive fractional Wilson kinetics and the actual A/G bridge](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/etd43-signed-boundary-preparation-20261209/root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md).
2. [PC1 — a magnetic Wilson cell with an interacting electric winding branch](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/etd43-signed-boundary-preparation-20261209/physical_certificate/REPORT.md).

Fetched UTF-8 content checksums:

| File | Bytes | SHA256 |
|---|---:|---|
| PK43-1 proof | 15,257 | `3862133f1a4e1b8ff1ca9cc5b66181a909903917fd646308119576a2b9773761` |
| PC1 report | 10,010 | `cf776599c3ca6a16c832f98be34037d80dd907c319c1965889013849f6a5c785` |

**Conclusion:** PK43-1 and LC1 pay different obstacles and do not duplicate their substantive mechanisms. The new bridge provides a genuine positive path representation for the *actual* LC1 moments, including the half-kinetic endpoints. It does **not** presently provide a quantitative reduction in their integration error, sample complexity, Gram conditioning, original Perron cost, or complete-source operator norm. PC1 strengthens the actual-sector admission check for LC1: no return depth can reconstruct a sector that the seed projection and all its propagated vectors omit.

This review checked the new proofs' stated constructions and their interface with LC1. It did not reread Hartman's original paper or erratum, run the incoming programs, verify the incoming PDFs' reported hashes, or promote either incoming proof beyond its stated **PROVED-DRAFT** status. No independent external audit or Lean verification is claimed.

## 2. Deduplication against the frozen LC1 theorem

| Component | PK43-1 / PC1 | LC1 | Deduplication result |
|---|---|---|---|
| Fractional actual kinetics | Infinite divisibility plus exponential tilt gives positive coordinate kernels for every original \(K_\beta^t\) | Uses only Hilbert-space positivity and the inherited actual charge tail | PK43-1 is an additional input; not proved or counted by LC1 |
| A/G relation | Pays a positive actual joint law and conditional-expectation realization | Uses the inherited polar spectral relation without assuming kernel positivity | The polar identity is shared background; the positive bridge is distinct |
| Long interacting time | Gives an exact positive auxiliary path, while preserving all magnetic insertions | Retains actual high-charge return directions and controls full powers using moments through \(2m+1\) | No replacement of the LC1 logarithmic-depth construction |
| Perron/source law | Joint stationary law involves the true positive vacua and true \(\lambda_0\) | No vacuum vector is needed for the analytic norm bound; numerical normalization remains paid | Neither result computes the other one's missing Perron/source input |
| Omitted electric branches | PC1 proves an actual shared-link winding branch with its true denominator | Requires complete sector support or pays omitted sectors through \(QTQ\) | Complementary actual admission test; direct combined consequence counts 0 |
| Physical contraction | Explicitly left open | Explicitly left open | No new contraction inferred from composition |

The new positive bridge does not invalidate LC1's warning that its **compressed** operators need not have positive coordinate kernels. Although the full \(G\) now has one, a Peter–Weyl projection, its complement \(Q\), the block \(QTQ\), and a Krylov projection are not automatically positivity-preserving in coordinate space. Likewise unitary charge conjugation in the Jackson filter is not a positivity-preserving Markov operation. The full path can be positive while the matrix elements and return-space calculations remain signed.

## 3. The precise positive integral now available for the actual moments

Work on the full unpinned physical space, or equivalently use the positive Gauss-averaged raw-link kernel on gauge-invariant functions. Set

\[
 H=K^{1/2},\qquad W=M^2,\qquad G=HWH.
\]

For every integer \(r\ge1\), ordinary operator multiplication gives

\[
 G^r=H\,W(KW)^{r-1}H.
 \tag{3.1}
\]

PK43-1 now makes both \(H\) and \(K\) genuine positive Markov kernels. Start \(X_0\) in Haar probability, use \(H\) for the first and last transition and \(K\) for the \(r-1\) middle transitions. For any physical endpoint functions \(f_i,f_j\),

\[
 \langle f_i,G^r f_j\rangle
 =\mathbb E_{\rm kin}\!\left[
 \overline{f_i(X_0)}f_j(X_{r+1})
 \prod_{\ell=1}^{r}W(X_\ell)\right].
 \tag{3.2}
\]

All magnetic faces and all Gauss integrations remain in (3.2). The heat-clock representation can augment each kinetic transition exactly. Its link clocks are independent only in the kinetic prior; the magnetic reweighting and endpoint source weights do not preserve that independence. The total kinetic time in (3.2) is \(r\), with half-time endpoints. It is not a formula for \(G^t\) obtained by commuting the magnetic and kinetic factors.

This is a valid new representation of LC1's short moments. It is not a reduction of their temporal order below \(2m+1\), a replacement by independent magnetic cells, or an evaluation of those moments. Source phases remain in the endpoint product, and full matrix/operator-norm control still requires every necessary endpoint direction and its weight.

## 4. Why positivity has not yet lowered the integration budget

A common scalar shift of the magnetic action allows \(0<W\le1\), with \(G\) and \(\lambda_0\) shifted together. For normalized bounded endpoint functions, a direct prior estimator of the normalized moment has random value

\[
 Y_{ij,r}=\lambda_0^{-r}
 \overline{f_i(X_0)}f_j(X_{r+1})\prod_{\ell=1}^{r}W(X_\ell).
\]

Even the immediate second-moment bound retains a factor

\[
 \mathbb E|Y_{ij,r}|^2
 \le\lambda_0^{-2r}
 \min(\|f_i\|_\infty^2,\|f_j\|_\infty^2).
 \tag{4.1}
\]

This follows only from \(W\le1\), stationary Haar endpoints, and \(\|f_i\|_2=\|f_j\|_2=1\). It is generally a very poor bound. No volume- and refinement-uniform improvement of (4.1), nor a complete-matrix concentration bound, is supplied by the two incoming files. Boundary-only infinite bulk also does not provide bounded endpoints for every source.

The true Doob law instead gives

\[
 \langle f_i,T^r f_j\rangle
 =\mathbb E_{\pi_G,P_G}\!left[
 \overline{h_i(X_0)}h_j(X_r)\right],
 \qquad h_i=f_i/\Omega_G,
\]

but then the true vacuum law and transition must be obtained, sampled, or integrated. An \(L^2(\pi_G)\) normalization of the source does not bound its fourth moment or the estimator's variance. A basic sufficient bound uses \(\|h_i\|_4^2\|h_j\|_4^2\), which is another unpaid quantity. Positivity of the law is not a mixing-time or sampling-complexity bound. PK43-1 explicitly leaves those costs open.

The operator reconstruction in frozen LC1 §5.1 therefore retains its sufficient precision budget. If the exact Gram matrix satisfies \(H_{\rm Gram}\succeq\sigma I\), the relative Gram error is \(\kappa<1\), and the whitened multiplication-matrix error is \(e_C\), then the stated long-block integration error remains bounded by

\[
 (1+\kappa)N\frac{\kappa+e_C}{1-\kappa}
 +2a_\kappa+a_\kappa^2,
 \qquad a_\kappa=1-\sqrt{1-\kappa}.
\]

The incoming bridge supplies no lower bound on \(\sigma\), no variance bound that pays \(\kappa,e_C\), and no substitute certified exact-null-space procedure. The sufficient absolute accuracy \(O(\sigma/N)\) consequently cannot be deleted. This is a statement about the available proof, not a lower bound on every possible numerical algorithm.

### Positivity plus a small high block does not bound the Krylov Gram condition

A direct two-dimensional guard makes the logical gap explicit. Fix \(0<d<1/2\), and choose \(0<\varepsilon^2<d(1-d)\). Put

\[
 T_\varepsilon=
 \begin{pmatrix}
 1-\varepsilon^2/(1-d)&\varepsilon\\
 \varepsilon&d
 \end{pmatrix},\qquad P=|e_0\rangle\langle e_0|.
\]

Every entry is strictly positive, \(0\prec T_\varepsilon\preceq I\), its Perron root is exactly one, and \(QT_\varepsilon Q=dQ\) is fixed. Its other eigenvalue is \(d-\varepsilon^2/(1-d)\), so the gap is uniformly positive. Nevertheless, for the two-column Krylov matrix \((e_0,T_\varepsilon e_0)\), the Gram determinant is exactly \(\varepsilon^2\), and its least eigenvalue tends to zero. Its Perron Doob transform is also an ordinary positive reversible Markov chain.

Thus a positive-coordinate realization does not by itself furnish the missing lower Gram bound, even under the actual abstract hypotheses used in LC1. An adaptive truncation could exploit small couplings in this example, but its discarded-direction error must be paid. This elementary intake guard is not a new event or an original Wilson counterexample.

## 5. PC1 gives an actual no-missing-sector check for LC1

Use only PC1's stated seven-link complex: one original filled square and one winding hole, with their shared kinetic edge. Its complete \(A\) and \(G\) preserve the winding representation blocks. The true center-odd normalized norm satisfies

\[
 c_1(\beta)^4<q_{\rm odd}\le c_1(\beta)^3.
 \tag{5.1}
\]

Suppose a proposed LC1 seed projection has range entirely in winding spin zero. Since the transfer preserves that subspace, every \(T^jP\) remains there. Equivalently every high-return direction \(D^jB\) remains there. Hence \(\Pi_m\) and \(PS_m^NP\) annihilate the odd sector for **every** return depth \(m\), and

\[
 \|T^N-PS_m^NP\|\ge q_{\rm odd}^N>c_1(\beta)^{4N}.
 \tag{5.2}
\]

No Loewner positivity of the full approximation remainder is required for this norm lower bound: restrict the difference to the omitted invariant odd sector.

Moreover, \(Q\) contains that odd sector, so

\[
 \|QTQ\|\ge q_{\rm odd}>c_1(\beta)^4\longrightarrow1
 \quad(\beta\to\infty).
 \tag{5.3}
\]

A fixed \(\delta<1\) hypothesis for LC1 therefore fails for such a seed. Increasing the return depth cannot repair an invariant sector omitted at the start. The legal joint-charge admission in LC1 must be checked on the full physical space; it cannot be replaced by a filled-face or winding-zero acceptance.

These are direct applications of PC1 and LC1's closed-span definition, with zero new credit. The seven-link result is not embedded into the target torus by deleting a magnetic face. PC1 itself distinguishes \(N=o(\beta)\), \(N/\beta\) fixed, and the much longer stipulated \(N\asymp a^{-1}\) time on that fixed graph. None of those scopes automatically supplies a growing-lattice physical mass estimate.

## 6. Route forward and final accounting

The useful composition is: retain PK43-1's actual positive kinetic/Gram path; keep LC1's complete-sector return compression; then seek a quantitative source-weighted estimator or deterministic integration bound for its actual short moments, together with a certified Gram or adaptive discarded-direction budget. PC1 is an admission regression for any proposed restricted endpoint family.

Neither incoming proof supplies that quantitative integration bound. No reduction in the \(N\)-dependent sufficient precision, no efficient original Perron sampler, no uniform source variance, and no non-Abelian physical contraction are claimed in this intake.

Accounting: preserve PK43-1 and PC1 as separately credited incoming work; retain LC1's existing single event; do not recount any shared polar identity, conditional-variance identity, direct sector consequence, source refresh, or this review. **This file adds 0 events.** The frozen LC1 packet is unchanged. Physical mass gap remains **OPEN**.

# SB3 — Actual winding higher moments, source budget, and parity-estimator variance

**PROVED-DRAFT; exact finite acceptance conditional on the displayed source moment.** Trigger: bounded SB2 acceptances still require an actual outer-law overlap and fluctuation budget. We read Agapiou–Papaspiliopoulos–Sanz-Alonso–Stuart, arXiv:1511.06196v3, §§2.1–2.3 and §6.3.2 (moment/denominator proof), and Chelkak–Cimasoni–Kassel, DOI 10.4171/AIHPD/42, §1.2 equation (1.2) and its parity expansion. Only moment bookkeeping and finite even-subgraph expansion are used; no planar solution, independent-sample availability, or Wilson mixing conclusion is imported.

## Frozen original-law scope

Use the genuine reoriented Wilson slab of ETD15 AC-Haar/ETD07 GR1, transverse graph `(N0,N1,N3)`, even periods, degree six, period-two bonds kept distinct. Freeze the actual endpoint fields A,B and static central labels. The common positive slab law averages BOTH seam labels and the ordinary center spins. At fixed projective spins q let `z(q)` be the exact signed posterior of the direction-3 seam label; its expectation is `K_-(A,B)/K_+(A,B)`. The inherited rank comparison gives

\[
 |z(q)|\le M_{01}(q)/M_{00}(q)
 \le \min\{1,4\sum_{C:\,w_3(C)=1}\prod_{e\in C}t_e(q)\},
 \quad t_e=\tanh(\beta|q_x^TR_eq_y|).
\]

The sum is over simple circuits, including genuine length-two parallel-edge circuits. The last factor 4 retains all denominator parities; no frustrated graph partition denominator is silently deleted.

## Higher-moment theorem

For any integer p>=1 put

\[
 \xi_{2p}(\beta)=\bigl(\mathbb E_{6\beta}
          \tanh^{2p}(\beta|u_0|)\bigr)^{1/(2p)},
 \quad S_3(v)=\sum_{C:\,w_3(C)=1}v^{|C|}.
\]

Then, uniformly in the frozen actual A,B and labels,

\[
 \boxed{\|z\|_{L^p(\text{actual common slab})}
 \le R_p:=\min\{1,4S_3(\xi_{2p})\}.}
\]

Proof: expand the p-th power of the nonnegative circuit sum. A tuple of p circuits can share vertices AND edges. Keep edge occurrence multiplicities: at each private-color vertex there are at most 2p factors. Conditional on the opposite color and labels, the original spins are independent tilted Haar variables with field norm at most 6 beta. Holder and the aligned even-moment bound give at most `xi_(2p)^k` for k factors, using monotonicity of L^k norms. Multiplying conditional integrals and averaging the actual opposite-color marginal gives `xi_(2p)^(sum lengths)`. Sum all tuples. There is no independent background assumption. Alternatively apply Minkowski after bounding the p-th moment of each individual circuit. For p=2, replacing C,D by their set union would lose the repeated-edge exponents and weaken the estimate; deletion injectivity within one even graph does not imply disjointness across copies.

If `5 xi_(2p)<1`, rooted nonbacktracking counting gives

\[
 R_p\le\min\left\{1,
 \frac{4N_0N_1}{5}\frac{(5\xi_{2p})^{N_3}}{1-5\xi_{2p}}\right\}.
\]

This conservative bound is sufficient for the theorem; finite typed enumeration can improve it but is not needed here.

## Exact MT1 propagation and actual source price

Take the original positive even path law with density proportional to `prod_i T_+(A_i,A_(i+1))`. Restore independent private projective variables `q_i` **conditional on the whole path**, each with its original common slab law. Static labels keep their actual positive even-trace weights. Write this augmented probability as nu and `X=prod_i z_i(q_i)`. MT1 gives

\[
 b=\mathbb E_\nu X,\qquad
 \mathbb E_\nu|X|^p\le R_p^{pN_2}.
\]

The second identity is a conditional product followed by the real correlated path average, not independence of physical slabs. Hence `Var_nu X<=R_2^(2N2)`. If truly independent draws from nu are available, the mean of N such draws has mean-square error at most `R_2^(2N2)/N`. For correlated equilibrium simulation, autocorrelation/mixing must be paid separately; no such simulation or independence certification is claimed.

Let W>=0 be a fixed source on this augmented retained path/projective space, independent of the center bits and seam labels that have already been integrated. It can be nonlocal and can couple all slabs. Provided `EW>0`, define its actual p'-moment cost (for p=1 use p'=infinity)

\[
 C_W=\frac{\|W\|_{p'}}{\mathbb E_\nu W},\quad
 p'=p/(p-1),\qquad
 \boxed{|b_W|:=\left|\frac{\mathbb E_\nu WX}{\mathbb E_\nu W}\right|
 \le C_W R_p^{N_2}.}
\]

This is Holder under the ORIGINAL augmented even-path measure. The expression b_W is always the displayed source-weighted augmented parity. **To identify it with the original source-weighted single-seam Wilson partition ratio, require source compatibility with the MT1 projector redistribution:** a sufficient condition is invariance under each slice's C0 and C3 center moves, together with the stated private-bit/source condition, or an explicit transformation ledger proving the same sewing identity. Gauge invariance alone is insufficient. For example `W(A_i)=1+epsilon ReTr(P3(A_i))/2`, `0<epsilon<1`, is positive and independent of private bits, but does not commute with C3; this is an algebraic failure of the commutation hypothesis, not by itself a numerical counterexample after full symmetry averaging.

An exact two-state countercontrol makes the redistribution error explicit. Let `T=[[3/4,1/4],[1/4,3/4]]`, C swap the two states x=+1,-1, and `P±=(I±C)/2`. Insert the positive, globally C-even source `W(x0,x1)=1+x0 x1/2` in a length-two trace. Keeping one projector gives the source-weighted odd/even ratio `2/5`; replacing both factors by `T P±` while keeping the literal W gives `1/4`. These values are checked by rational summation. Thus even a globally neutral source need not permit separate center moves at every layer. This countercontrol was supplied by a separate internal review and is a scope repair, not an extra ETD cycle.

A source involving erased center spins must remain inside the conditional integrals; this theorem does not cover it by relabeling it W(q). Source normalization is explicitly charged. For a growing comparable box, `log C_W` may grow more slowly than `N2 N3 |log(5 xi_(2p))|` (after the displayed logarithmic prefactor), which is a concrete sufficient source budget. It is not an all-physical-sources theorem.

## Rational acceptance and limits

For beta=1/4, `tanh x<=x` and the positive Catalan moment series certify `xi4<161/1000`. On `(N0,N1,N2,N3)=(64,64,64,64)` the uniform slab L2 bound is less than `.015716350`. Thus `E X²<1.359e-231`; if the ACTUAL source satisfies `C_W<=2^64`, then `|b_W|<6.799e-97`. These constants are exact rational acceptances after all series tails; the source hypothesis itself is not established for an unspecified physical source. They illustrate a nontrivial source reserve on an actual fixed-bare Wilson bound, not a finite-box search or RG entry.

The checker also verifies 256 finite parity-power inequalities and 2382 overlapping-circuit multiplicity cases on a multigraph. Those are algebraic checks, not simulations of the 64^4 field. The theorem inherits the true positive Wilson transfer and genuine projectors. An arbitrary coarse action must first pay these structural hypotheses and its even/mixed interaction costs. The small fixed-beta window does not distinguish weak-coupling U(1), and does not pass a→0. Physical source matching and P2/P3 remain OPEN.

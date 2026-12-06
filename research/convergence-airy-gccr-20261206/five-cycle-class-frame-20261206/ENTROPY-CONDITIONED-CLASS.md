# Cycle 2 — From an affine residual to a conditioned class-balance certificate

2026-12-06. Baseline: 52a56fa0f82c8cab32da432da231fa4862b282c2.
Gate: P1-CLASS-FRAME / ETD-06. Status: **REVIEWED** by the root integrator; see ENTROPY-TRANSFER-REVIEW.md;
finite examples in the accompanying executable are **EXACT-FINITE-CERTIFICATE**.
The actual Wilson weight/constraint identification remains **CONDITIONAL**.

## 0. Construct → attack → repair

**Construct.** Apply the previous affine-entropy residual estimate to a
balanced reference distribution, hoping to control the actual center class.

**Attack.** The old FE result alone bounds a variational maximum. Matching
marginals does not make an arbitrary physical law that maximum. Moreover,
even a small relative entropy can conceal a fixed bias after conditioning
on a sufficiently rare sector. The global oscillation price can also lose
the localization that makes the conditioned certificate useful.

**Repair.** Prove positivity and stationarity of the actual specified
affine Gibbs maximizer; identify the free-energy deficit with the
**reverse** relative entropy. Then pay the reference conditioning mass
exactly, using binary data processing. Use the full residual log-moment
bound when the coarser oscillation budget is insufficient. All three
failure modes have explicit positive finite controls below.

## 1. The missing extremizer identification

Let \(\Omega\) be a finite allowed support and \(w_i>0\) its specified
positive weights. Let

\[
\mathcal P_b=\{p\ge0:\ \mathbf1^{\mathsf T}p=1,\ Ap=b\},
\qquad
\mathcal F_w(p)=H(p)+\sum_i p_i\log w_i.
\]

Assume a strictly positive, **exactly feasible** \(q\in\mathcal P_b\).
Let \(p_*\) maximize \(\mathcal F_w\) on this compact set.

### EC1. Reverse-KL identity

The maximizer exists, is unique and has full positive support. For every
feasible \(q\),

\[
\boxed{\mathcal F_w(p_*)-\mathcal F_w(q)=D(q\Vert p_*).} \tag{EC1}
\]

**Proof.** Continuity gives existence and strict concavity gives uniqueness.
If \((p_*)_i=0\) at a coordinate with \(q_i>0\), the feasible segment
\((1-t)p_*+tq\) has a positive \(t\log(1/t)\) entropy gain at that coordinate.
All coordinates where \(p_*>0\) and the linear energy term have only \(O(t)\)
changes. This contradicts maximality, proving full support.

Write \(B=(\mathbf1^{\mathsf T};A)\). Both signs of every sufficiently small
vector in \(\ker B\) remain feasible at \(p_*\), so
\(\log w-\log p_*-\mathbf1\) is orthogonal to \(\ker B\), hence lies in
\(\operatorname{im}B^{\mathsf T}\). Row independence is not required.
Thus \(\log w_i=\log(p_*)_i+1+(B^{\mathsf T}\theta)_i\). Substitution in
\(\mathcal F_w(q)\) and \(Bq=Bp_*\) gives (EC1). ∎

For the ordinary positive Gibbs law \(p_i=w_i/\sum_jw_j\), the unconstrained
variational principle identifies it as \(p_*\). Adding affine constraints
preserves this identification only if that **same Gibbs law actually
satisfies them**. A convenient artificial marginal may not be imposed.
For a proposed constrained physical law, its variational identification
must instead be proved independently. This condition is part of EC1's
application, not supplied by the residual calculation.

## 2. Transfer of the earlier residual certificate

Set

\[
r=\log w-\log q-\mathbf1-A^{\mathsf T}\lambda-c\mathbf1,
\qquad \rho=\max_i r_i-\min_i r_i.
\]

The prior FE identity, proved directly by expanding relative entropy, is

\[
\mathcal F_w(p)-\mathcal F_w(q)=r\cdot(p-q)-D(p\Vert q).
\]

The Gibbs variational bound for this last expression gives

\[
0\le D(q\Vert p_*)
\le
\Delta:=
\min\left\{\rho,\
\log\sum_i q_i e^{r_i}-\sum_iq_i r_i,\
\frac{\rho^2}{8}\right\}. \tag{EC2}
\]

Any **certified upper bound** on one of the displayed upper bounds may be
used. The log-moment term is nonnegative by Jensen. The quadratic term
follows by twice integrating the tilted variance of \(r\), bounded by
\(\rho^2/4\). Constants or affine row-space shifts in the residual do not
change its actual variational price, though their chosen representative
can change the convenient upper bound.

This is the extra implication missing from a maximum-entropy-only claim:
once the physical extremizer is identified, the same residual controls
the actual distribution, in the reverse-KL direction needed below.

## 3. Conditioning and the binary center observable

Let \(H\subset\Omega\) be nonempty, and let \(S:H\to\{-1,+1\}\).
Write

\[
\alpha=q(H)>0,\quad a=p_*(H)>0,\quad
b_0=E_q[S\mid H],\quad b=E_{p_*}[S\mid H].
\]

Chain decomposition, followed by the log-sum inequality on the two sign
cells, gives

\[
\begin{split}
D(q\Vert p_*)&=
d_{\rm bin}(\alpha\Vert a)
+\alpha D(q_H\Vert (p_*)_H)
+(1-\alpha)D(q_{H^c}\Vert (p_*)_{H^c})\\
&\ge
\alpha\,d_{\rm bin}\!\left(\frac{1+b_0}{2}\,\middle\Vert\,
                                      \frac{1+b}{2}\right).
\end{split} \tag{EC3}
\]

Terms for empty complements are omitted. The binary divergence is
\(d_{\rm bin}(u\Vert v)=u\log(u/v)+(1-u)\log((1-u)/(1-v))\).
One direct proof of the data-processing step writes the divergence on
each sign cell as its mass times the conditional divergence plus the
corresponding binary term, then discards the nonnegative conditional
divergences.

### EC2. Balanced reference, explicit class-bias bound

If \(b_0=0\), then

\[
\boxed{
|b|\le\sqrt{1-\exp(-2\Delta/\alpha)}.
} \tag{EC4}
\]

Indeed, \(d_{\rm bin}(1/2\Vert (1+b)/2)
=-\frac12\log(1-b^2)\). In particular a desired \(|b|\le B<1\)
is certified by

\[
\boxed{
\Delta\le-\frac{\alpha}{2}\log(1-B^2).
} \tag{EC5}
\]

This formulation admits a rational logarithm enclosure and avoids having
to round an exponential and square root. If \(\rho^2/8\) is the chosen
budget, (EC4) reads
\(|b|\le\sqrt{1-e^{-\rho^2/(4\alpha)}}\le\rho/(2\sqrt\alpha)\).
The final inequality follows from \(1-e^{-x}\le x\).

For \(b_0\ne0\), retain the exact binary sublevel set in (EC3).
For \(0<u<1\), \(d_{\rm bin}(u\Vert v)\) decreases on \(v<u\)
and increases on \(v>u\), because its derivative is
\((v-u)/(v(1-v))\). Its two roots at level \(\Delta/\alpha\)
give a certified interval for \((1+b)/2\). The executable demonstrates
enclosure by exact rational trial endpoints; no undocumented numerical
root finder is used.

## 4. Why the conditioning price is necessary and sharp

On three states \(h_+,h_-,o\), take \(0<\alpha<1,\ |t|<1\),

\[
q=(\alpha/2,\alpha/2,1-\alpha),\qquad
p=(\alpha(1+t)/2,\alpha(1-t)/2,1-\alpha).
\]

These positive distributions have the same \(H=\{h_+,h_-\}\) mass and

\[
D(q\Vert p)=-\frac{\alpha}{2}\log(1-t^2),\qquad
E_p[S\mid H]=t. \tag{EC6}
\]

All inequalities in (EC3)–(EC4) are equalities here. As \(\alpha\to0\),
the global divergence tends to zero while the conditioned bias stays t.
Thus no bound with the same vanishing-divergence behavior can discard
the mass \(\alpha\). This is a finite positive rare-sector control, not
a claim about Wilson occurrence probabilities.

## 5. Wrong constraints can fabricate a zero residual

Let the true two-state Gibbs weights be \(w=(3,1)\). Its law is
\(p=(3/4,1/4)\), with center bias \(1/2\).
Impose the false extra constraint \(p_+=1/2\) and use
\(q=(1/2,1/2)\). The constrained maximizer is q. Choosing the multiplier
\(\lambda=\log3\) cancels the nonconstant part of the gradient exactly,
so \(\rho=0\).

The certificate is correct for the artificial constrained problem and
says nothing about the true law, which is not feasible. A verifier must
reject that identification before accepting the zero residual. The
executable explicitly rejects it.

## 6. A useful finite six-bit certificate, and a failed coarser budget

Use \(\Omega=\mathbb F_2^6\), with the last bit the target magnetic bit.
Let \(H=\{\tau_3=\tau_4=0\}\), so the uniform q has
\(\alpha=1/4\) and balanced target parity on H. Set

\[
w(\tau)=1+\eta\,\mathbf1_H(\tau)(-1)^{\tau_5},
\qquad \eta=1/50000,\qquad p(\tau)=w(\tau)/64.
\]

The five non-target one-bit marginals of p and q agree exactly. These
are genuine feasible constraints for this specified positive Gibbs
law. The target conditioned bias is \(\eta\). With the residual
\(r=\log w\), its exact log-moment budget is

\[
\Delta=-\frac18\log(1-\eta^2).
\]

Rational logarithm enclosures certify (EC5) with \(B=1/40000\).
By contrast the coarser \(\rho^2/8\), with
\(\rho=\log((1+\eta)/(1-\eta))\), does **not** meet that target.
The repaired certificate succeeds by retaining where the residual is
supported rather than replacing it immediately by its global range.

This example uses the same six-bit/conditioning pattern as the
full-twist adapter, but its weights are an explicitly invented positive
finite calibration family. They are not claimed to be integrated
SU(2) Wilson weights or evidence of its physical class balance.

## 7. Source operation and remaining physical input

The method reuses the already inspected, pinned
[AlphaEvolve verifier](https://github.com/google-deepmind/alphaevolve/blob/c42694909d50f92cb01c2d50916f022b1c7e74d1/omega/verification.ipynb)
and our prior FE adapter at the baseline commit: exact feasibility,
row-space cancellation, and rigorous residual arithmetic. EC1–EC6 are
proved here with finite convexity and relative-entropy algebra. No new
generality or novelty claim about these classical information identities
is made, and the upstream matrix-multiplication certificate was not rerun.

To enter CB-Z2.3, one must supply the **actual** positive full-twist or
class weights, a valid variational identification, a balanced feasible
reference, and its conditioning mass. For continuous retained variables
one may apply the finite theorem conditionally, preserving their actual
common law. The finite proof does not provide the required Wilson
coarse-scale weight estimates or a continuum mass gap.

## 8. Executable evidence

Run python -I -B entropy_transfer_checks.py. Cycle-2 results are written
to ENTROPY-CONDITIONED-CHECKS.json. The script checks exact Gibbs/affine
feasibility and multiplicative KKT certificates, verifies the reverse-KL
identity by exact formal prime-log coefficients, uses rational atanh
series with a proved tail for numerical acceptance, rejects the false
constraint example, and retains the sharp rare-sector family.
Decimal displays are convenience only. No Monte Carlo, optimizer or
Lean kernel is used.

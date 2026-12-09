# BA1 — inverse-deficit uncertainty and actual joint boundary-charge capacity

**Status:** PROVED-DRAFT, conditional on the complete-window ETD39-R1 input. Pure orbit inequalities are unconditional finite-lattice Haar statements. This is an actual original-Wilson admission/no-go bound, not a mass-gap estimate. Trigger: `TRIGGERS.md`, BA1, recorded before primary retrieval.

## 1. Contract and actual input

Keep the original unpinned untwisted SU(2) Wilson transfer, probability Haar, full physical Gauss space, beta >= 1, and the dyadic spatial geometry of ETD39's complete-window theorem. All original magnetic terms, electric sectors, multiplicities and interference are retained. Let

\[
G=K^{1/2}M^2K^{1/2},\qquad
F_\theta=\mathbf1_{[\theta\lambda_0,\lambda_0]}(G),\quad0<\theta\le1.
\]

The inherited input is, for each original spatial plaquette `p`,

\[
\|F_\theta d_p F_\theta\|\le\frac{C_*}{\theta\beta},
\qquad d_p=1-\tfrac12\operatorname{Tr}U_p.
\tag{BA1.1}
\]

Choose `b >= 1` switch vertices `x_i` and crossing plaquettes `p_i` so that the partial left gauge action at `x_i` changes `p_i` at exactly one corner and changes none of the other selected plaquettes. Vertex-disjoint selected faces suffice; periodic planar cuts admit a fixed-density separated selection. The partial gauge actions commute. Haar rotations in these `b` variables make the selected deficits independent **under the orbit Haar integration only**; the actual Wilson state is never replaced by their product law.

For a finite joint charge set `S subset N_0^b`, let `Q_S` be the simultaneous partial isotypic projection, with every internal multiplicity retained. Define its orbit evaluation dimension

\[
\mathcal D_S=\sum_{\boldsymbol m\in S}\prod_{i=1}^b(m_i+1)^2.
\tag{BA1.2}
\]

This is neither the dimension of the physical low-energy window nor a full bulk Hilbert-space dimension.

## 2. Exact inverse-deficit bound on a partial charge space

Put `D=sum_i d_(p_i)`, `alpha=3b/2`, and

\[
c_b=\frac{(2/\pi)^{b/2}}{\Gamma(1+3b/2)}.
\]

For every unit `chi in ran Q_S`,

\[
\boxed{\langle\chi,D^{-1}\chi\rangle
\le\frac{\alpha}{\alpha-1}
(c_b\mathcal D_S)^{1/\alpha}.}
\tag{BA1.3}
\]

The inverse is a positive multiplication form; its zero set is Haar-null. In particular the displayed form is finite on this entire charge space, with no truncation of ambient multiplicity.

**Proof.** Each Haar SU(2) deficit has density

\[
f(t)=\frac2\pi\sqrt{t(2-t)}\,\mathbf1_{[0,2]}(t)
\le\frac{2\sqrt2}{\pi}\,t^{1/2}.
\]

The product orbit integral and the simplex beta integral give

\[
\Pr_{\mathrm{orbit}}(D\le u)\le c_bu^\alpha.
\tag{BA1.4}
\]

For almost every exterior configuration, the orbit function of `chi` belongs to the finite product Peter–Weyl space indexed by `S`. Its evaluation norm squared is exactly `mathcal D_S`; this follows by summing squared normalized matrix entries. Cauchy–Schwarz, followed by the invariant original Haar integration, therefore gives

\[
\int_{D\le u}|\chi|^2dU
\le\min\{1,\mathcal D_S c_b u^\alpha\}.
\tag{BA1.5}
\]

Apply the layer-cake identity to the **weighted** inverse deficit:

\[
\begin{aligned}
\langle\chi,D^{-1}\chi\rangle
&=\int_0^\infty\Pr_{|\chi|^2}(D<t^{-1})\,dt\\
&\le\int_0^\infty\min\{1,c_b\mathcal D_S t^{-\alpha}\}\,dt\\
&=\frac{\alpha}{\alpha-1}(c_b\mathcal D_S)^{1/\alpha}.
\end{aligned}
\]

The last integral is finite because `alpha>1`, including a single SU(2) switch. Truncated inverse forms and monotone convergence justify every occurrence of the singular multiplier. Complex phases have not been removed from the Hilbert-space estimate. QED.

## 3. Stronger actual complete-window admission

Weighted Cauchy–Schwarz now gives, for unit `psi in F_theta` and unit `chi in Q_S`,

\[
|\langle\chi,\psi\rangle|^2
\le\langle\chi,D^{-1}\chi\rangle
\langle\psi,D\psi\rangle.
\]

Using the actual source input (BA1.1), define

\[
\mathfrak c_b=b\frac{3b}{3b-2}
\left[\frac{(2/\pi)^{b/2}}{\Gamma(1+3b/2)}\right]^{2/(3b)}.
\]

Then

\[
\boxed{\|Q_SF_\theta\|^2
\le\min\left\{1,
\frac{\mathfrak c_b C_*}{\theta\beta}
\mathcal D_S^{2/(3b)}\right\}.}
\tag{BA1.6}
\]

There is one source factor `theta^(-1)`, not one per switch. The geometric constants remain bounded: the elementary integral over `[alpha,alpha+1]` yields `Gamma(alpha+1)>=alpha^alpha exp(-alpha-1)`, hence

\[
\mathfrak c_b\le 2(2/\pi)^{1/3}e^{5/3}<10.
\tag{BA1.7}
\]

For one switch, `c_1=c_H=4 sqrt(2)/(3 pi)`, so

\[
\boxed{\|Q_{x,\le J}F_\theta\|^2
\le\min\left\{1,
\frac{3c_H^{2/3}C_*}{\theta}
\frac{(J+1)^2}{\beta}\right\}.}
\tag{BA1.8}
\]

This improves the ETD39 cap/Markov exponent `6/5` to `2`. It retains the same necessary thermal order `sqrt(beta)`; no thermal peak or boundary independence is inferred.

## 4. An actual collective capacity requirement

If a joint charge selection retains any fixed squared overlap `r>0` with the complete physical window, i.e. `||Q_S F_theta||^2>=r`, then

\[
\boxed{\mathcal D_S\ge
\left(\frac{r\theta\beta}{\mathfrak c_b C_*}\right)^{3b/2}.}
\tag{BA1.9}
\]

This statement permits arbitrary correlated, nonrectangular selections of charge labels. A scheme cannot evade the ultraviolet boundary cost by keeping only a small correlated list of joint labels while retaining every multiplicity behind those labels. The bound controls orbit harmonic capacity; it does **not** identify the dimension of a compressed physical low-energy manifold, tensor-network bond dimension, or entropy without an additional argument.

For example, if every admitted joint label also obeys `m_i+1<=J+1`, then each term in (BA1.2) is at most `(J+1)^(2b)`, so a nonzero retention `r` requires

\[
|S|\ge\frac{[r\theta\beta/(\mathfrak c_bC_*)]^{3b/2}}
{(J+1)^{2b}}.
\tag{BA1.10}
\]

At `J+1<=C sqrt(beta)`, this is an explicit exponential-in-boundary lower bound proportional to `[constant*sqrt(beta)]^b` on the number of joint thermal labels, whenever the lower bound is nonvacuous. This lower bound is not an assumption of uniformly occupied labels.

## 5. Sharper neutral/truncated Rayleigh no-go

For any `eta in (0,1]`, the exact spectral split gives

\[
\frac{\|Q_SGQ_S\|}{\lambda_0}
\le\eta+\frac{\mathfrak c_bC_*}{\eta\beta}
\mathcal D_S^{2/(3b)}.
\]

Optimizing and clipping at one gives

\[
\boxed{\frac{\|Q_SGQ_S\|}{\lambda_0}
\le\min\left\{1,
2\sqrt{\frac{\mathfrak c_bC_*}{\beta}}
\mathcal D_S^{1/(3b)}\right\}.}
\tag{BA1.11}
\]

At a single mixed vertex the entire zero-charge space consequently has relative Rayleigh norm `O(beta^(-1/2))`. No growing-area condition is needed for this rate. Its application to ETD37 deflation has exactly the same actual-Perron-retention condition as ETD39-R4.

The vacuum-only curvature input gives (BA1.6) for that one vacuum vector without RP. It does not supply (BA1.11), which uses complete windows for varying eta.

## 6. Primary proof retrieval and honest scope

After the BA1 trigger, searched for weighted Hardy/weak-Lp uncertainty. Read Almut Burchard, *A Short Course on Rearrangement Inequalities* (June 2009), §1.2, equation (1.3), Lemma 1.4 and the complete proof of Lemma 1.6, printed pp.4–6. The original author-hosted PDF was read in text and rendered pp.5–6 were inspected:

https://www.math.toronto.edu/almut/rearrange.pdf

The transplanted mechanism is distribution-function integration with the minimum of a total-mass bound and a local concentration bound. The finite-group orbit calculation, singular form bound, joint selection capacity and original-Wilson return above are derived here. Euclidean rearrangement geometry and any unproved compact-group Hardy theorem are not imported. The same round's public three-lab/community intake is owned by the root; this subtask did not claim a second independent laboratory review.

For one U(1) orbit, the deficit has cap exponent `1/2` and the inverse deficit fails to be locally integrable. One cannot reuse (BA1.3) there. For a product of at least three U(1) switches, the same summed-deficit mechanism becomes integrable and yields a corresponding orbital capacity obstruction. Thus this result is not a non-Abelian infrared mass discriminator. It constrains the admissible joint boundary space while leaving coherent amplitudes, phases, long-distance propagation, and the physical mass gap **OPEN**.

Count: **one** substantive obstacle/retrieval/return event. The single-switch refinement, collective corollary, and Rayleigh consequence are linked deductions of that event, not three extra events.

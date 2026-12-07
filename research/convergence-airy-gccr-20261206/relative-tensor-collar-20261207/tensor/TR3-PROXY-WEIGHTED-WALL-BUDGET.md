# TR3 — spectral proxy law and the price of rare degeneracy walls

Status: PROVED-DRAFT. The transfer statement is conditional on the actual free-common-orientation identity from ETD16 R10. The finite countercontrol uses allowed quaternion tensors under an explicitly artificial two-atom reference law; it is not a sampled Wilson law.

## Trigger → retrieval → operation

TR2 exposes a `sqrt(beta)` wall enhancement even after exact equality of the classical minimum. Thus probability of an exceptional tensor under an unweighted reference law need not control its contribution to a partition function. We retrieved and read Schillings–Sprungk–Wacker, arXiv:1901.03958v4, §3.1 equation (32), the discussion preceding Proposition 2, and its proof. The paper explicitly separates normalizer convergence from domination of importance weights; its proposition obtains a stronger variance conclusion only under a global lower-envelope condition. The adopted operation is to state the density ratio and domination budget explicitly. We do not import their unique-minimizer or convexity assumptions into Wilson theory.

Primary URL: <https://arxiv.org/pdf/1901.03958>; read references `turn964409595view0`, `turn240560256view0`, `turn240560256view2`. The following finite comparison is proved below, independently of the paper's asymptotic sampling theorems.

## 1. An explicit proxy with globally bounded residual

Let `R` be a measurable regular set of allowed tensors on which TR2.1 applies with

\[
\frac{L(A)}{1+\operatorname{tr}A^{-1}/4}\ge1-\epsilon,
\qquad
\frac{U(A)}{1+\operatorname{tr}A^{-1}/4}\le1+\epsilon,
\quad 0\le\epsilon<1.
\]

Its complement is `B`; exact double-minimum strata may be removed from `B` and treated with TR2.2 if their parameters admit a narrow bound.

Concrete uniform filters are available: `min alpha_i >= 64` allows `epsilon=3/1000`, and `min alpha_i >= 256` allows `epsilon=1/5000`. Indeed the relative lower error is at most `(8/5)(1+1/a)exp(-a/8)` and the upper error is at most `45/(4a^2)+8exp(-a/4)`. Both decrease with `a`; the endpoint comparisons are certified with rational exponential enclosures in `checks.py`. These conditions concern the quaternion minimum gap, not the matrix rank.

For the basic two-stratum construction put

\[
H_\beta(M)=
\begin{cases}
\displaystyle\frac{e^{-\beta\lambda_0}}{\sqrt\pi\sqrt{\det A}}
 (1+\operatorname{tr}A^{-1}/4),&M\in R,\\[6pt]
\displaystyle\frac{e^{-\beta\lambda_0}}
 {\sqrt{\prod_{i=1}^3(1+\alpha_i)}},&M\in B.
\end{cases}
\]

This positive proxy retains the exact minimum-energy factor, the anisotropic determinant, and the first regular correction. It is invariant under proper left/right rotations; it does not discard the determinant sign. Define the exact residual

\[
r_\beta(M)=G_\beta(M)/H_\beta(M).
\]

TR1–TR2 prove

\[
1-\epsilon\le r_\beta\le1+\epsilon\quad\text{on }R,
\qquad
c_-\le r_\beta\le c_+\quad\text{on }B,
\]

where `c_-=4/(3 pi e)` and `c_+=4/e`. These are pointwise bounds for every real tensor satisfying the stated branch conditions, including arbitrarily large norm and repeated minimum eigenvalues.

## 2. Exact class scalar accounting

Assume the actual conditional or full-ring identity is

\[
Z_m=Z_m^0 A_m,\qquad A_m=\int G_\beta(M_m(\omega))\,d\pi_m^0(\omega),
\quad m=0,1.
\]

`pi_m^0` is the normalized actual reference law, including allowed source and shape weights, and `Z_m^0` is its unnormalized class scalar. For finite positive masses define

\[
C_m=\mathbb E_{\pi_m^0}H_\beta(M_m),\qquad
d\nu_m=\frac{H_\beta(M_m)}{C_m}d\pi_m^0,\qquad
p_m=\nu_m(B_m).
\]

**TR3.1.** Put

\[
\ell_m=(1-\epsilon)(1-p_m)+c_-p_m,\qquad
u_m=(1+\epsilon)(1-p_m)+c_+p_m.
\]

Here `u_m` is the scalar upper envelope; it is distinct from the probability measure `nu_m` defined above.

Then

\[
\boxed{
\frac{Z_1^0 C_1}{Z_0^0 C_0}\frac{\ell_1}{u_0}
\le\frac{Z_1}{Z_0}\le
\frac{Z_1^0 C_1}{Z_0^0 C_0}\frac{u_1}{\ell_0}.
}
\]

Proof: exactly `A_m=C_m E_(nu_m) r_beta`; integrate the two pointwise branch bounds and take the ratio. No reference class scalar has been normalized away. □

This differs from a new name for the inherited exponential Lipschitz budget: the local input is an explicit minimum-energy/determinant proxy with a shrinking regular error. Its exceptional mass is measured under that proxy, and the proxy's two class normalizers remain visible. The old budget pays `beta |delta s|` even for a common stiff minimum; here common stiffness can cancel before the residual is charged.

If `b=(Z0-Z1)/(Z0+Z1)`, set `d=log(Z0^0 C0/(Z1^0 C1))` and

\[
\delta=\max\{\log(u_0/\ell_1),\log(u_1/\ell_0)\}.
\]

Then `|b| <= tanh((|d|+delta)/2)`. This becomes small only after the **physical** scalar `d` and proxy-wall probabilities `p_m` have been bounded. Neither is supplied by the pointwise tensor theorem.

## 3. The actual G-tilted law is preserved

The actual orientation-integrated law is

\[
dP_m=\frac{G_\beta(M_m)}{A_m}d\pi_m^0
 =\frac{r_\beta}{\mathbb E_{\nu_m}r_\beta}d\nu_m.
\]

Thus

\[
P_m(B_m)\le \frac{c_+p_m}{\ell_m}.
\]

If `d_m=epsilon(1-p_m)+max(1-c_-,c_+-1)p_m`, then

\[
\|P_m-\nu_m\|_{\rm TV}\le\frac{d_m}{\ell_m}.
\]

Indeed `E_nu |r-1| <= d_m`, `|E_nu r-1|<=d_m`, and
`TV = E_nu |r-E_nu r|/(2 E_nu r)`. This is a derived comparison, not permission to replace the actual law by the proxy without paying it.

With a further retained exterior `X` and weight `w(X)`, the actual common marginal is proportional to

\[
w(X)\sum_m Z_m^0(X)C_m(X)\,
\mathbb E_{\nu_m(\cdot\mid X)}r_\beta.
\]

For multiple endpoint-fixed containers, one must still use the exact product of the actual block sums. R10's free whole-ring Haar integral does not manufacture a free Haar orientation at each fixed endpoint. Sources that are not common-left invariant require an additional, explicitly paid orientation likelihood; a source coupling two interiors can destroy conditional factorization.

## 4. Exact rare-wall countercontrol

For `beta>=1`, take the allowed tensors `Mreg` and `Mwall` from TR2 and define the **reference control law**

\[
\pi_\beta^0=(1-p_\beta)\delta_{M_{\rm reg}}+p_\beta\delta_{M_{\rm wall}},
\qquad p_\beta=\beta^{-1/4}.
\]

This law is chosen to test logic. It is not asserted to be an actual Wilson background law, and its atoms can be replaced by sufficiently small open neighborhoods at each fixed beta without changing the strict finite inequalities.

Let `R_beta=G(Mwall)/G(Mreg)`. Then the **exact** G-tilted wall mass is

\[
P_\beta(M_{\rm wall})=
\frac{p_\beta R_\beta}{1-p_\beta+p_\beta R_\beta}.
\]

TR2 proves `R_beta ~ sqrt(2pi/3) sqrt(beta)`. Hence

\[
\pi_\beta^0(M_{\rm wall})\to0,
\qquad P_\beta(M_{\rm wall})\to1.
\]

No classical exponential preference is involved: both tensors have minimum `-1`. The entire amplification here is fluctuation dimension. `checks.py` gives rational certificates, for example at beta `65536`: reference wall probability `1/16`, actual tilted wall probability strictly between `0.9610870111` and `0.9610875082`.

This blocks a specific unpaid shortcut: “the regular tensor set has high probability under the reference law, so its asymptotic controls the actual sector normalizer.” The corrected condition is a weighted exceptional contribution such as `p_m`, together with the class proxy scalars. We have not proved that real Wilson backgrounds satisfy or violate it.

## 5. Final return to the physical gate

The next useful Wilson input is now explicit:

1. A common-law estimate on the proper quaternion **minimum-gap shape**, not merely matrix norm or matrix rank.
2. Balance of `Z_m^0 C_m`, with all original shape, source, and class factors retained.
3. Small proxy-weighted near-degeneracy mass, or a direct comparison of the corresponding wall strata between classes.
4. For local blocks, an endpoint/source argument compatible with the actual container factorization.

These are still unpaid. The theorem changes the scalar budget and exposes its correct exceptional set; it does not open `P1-PHYSICAL-COLLECTIVE-TENSOR`, `P2-PHYSICAL-SPECTRUM`, or `P3-CONTINUUM`.

## Guards

The proxy method is not uniquely non-Abelian. Applying the same probability identities to a U(1) control does not yield confinement, because physical class balance is an independent input. A massive Gaussian's determinant and reference scalar are retained. Every retained source/center/shape mode is still included in the expectation; there is no finite source dictionary or spin truncation. The only true-Wilson assertion in the minimal model is admissibility of the fixed quaternion tensor values, not their occupation law.

# TW5 — Critical collective modes change source powers, not the classical exponential

**Gate:** P1-RELATIVE-PHYSICAL-CLASS-SCALAR. **Status:** PROVED-DRAFT. Exact symbolic/rational checks and a separately labelled floating positive-quadrature diagnostic are supplied. The result is a genuine conditional twenty-face Wilson block.

## Trigger and primary passage

`TW5-TRIGGER.json` precedes retrieval. At the collective capacity threshold the Gaussian determinant in TW4 diverges. The exact compact Haar integral stays finite, so a nonlinear calculation is required before spending that apparent normalization gain.

Primary reading: Richard A. Zalik, *The Method of Laplace and Watson's Lemma*, author manuscript, Lemma 1 and Theorem 1 with its change-of-variable proof, pp.2–5: [author PDF](https://webhome.auburn.edu/~zalikri/fv/laplace.pdf). The extracted operation is localization at the unique minimum followed by the appropriate nonquadratic scaling. We provide the multidimensional domination and source calculation below rather than claiming its one-dimensional theorem directly covers this block.

## 1. A critical Wilson block, with the ambient twist and source explicit

Use TW2's four private U2 links, but now freeze **every retained link to \(I\)**. Each private link has four actual external staples. Compare no private marks with negative signs on all four shared plaquettes:
\[
 F_0(u)=4\sum_i u_{i,0}+\sum_{i\pmod4}u_i\cdot u_{i+1},\qquad
 F_c(u)=4\sum_i u_{i,0}-\sum_{i\pmod4}u_i\cdot u_{i+1}.
\tag{TW5.1}
\]
The all-negative restriction extends to a closed nontrivial ambient \(12\) twist: start with the standard sheet, then add the coboundaries of the two retained direction-3 links along the square's two vertical base edges. The sheet marks the two horizontal shared faces; these coboundaries mark the other two and compensate on retained-only faces. All sixteen one-private faces remain positive. Their outside contribution remains in \(C_1(R)\). The local four-mark pattern has even cycle parity and is **not by itself a global class detector**.

The exact matrices of TW3 are
\[
 Q_0=6I-A_{C_4},\quad \operatorname{spec}Q_0=(4,6,6,8),\quad\det Q_0=1152,
\]
\[
 Q_c=2I+A_{C_4},\quad\operatorname{spec}Q_c=(0,2,2,4),
 \quad\det{}'Q_c=16.
\tag{TW5.2}
\]
The scalar kernel is spanned by \(s=(1,-1,1,-1)\). Nevertheless, \(I\) is the unique global maximizer of \(F_c\). Indeed zero exact loss forces \(q_i=s_iw\) for a common four-vector \(w\). The constraints \(|e_0+w|=|e_0-w|=1\) force \(w=0\). Therefore
\(\max F_0=20\), \(\max F_c=12\): the full classical difference remains eight.

We will also keep the genuine gauge-invariant internal source
\[
 W(U)=\sum_{p\ {\rm one\text{-}private}}(1-w_p(U)).
\tag{TW5.3}
\]
In this coherent conditional exterior, \(W=4\sum_i(1-u_{i,0})\). This is a nonnegative original plaquette observable, not an external independent weight. It vanishes at the common saddle, so canceling its value there would be invalid.

## 2. Quartic localization pays the singular determinant

In a neighborhood of the unique maximizer write
\(u_i=(\sqrt{1-|x_i|^2},x_i)\), \(x_i\in\mathbb R^3\). Decompose
\[
 x_i=\tfrac12s_i z+y_i,\qquad \sum_i s_i y_i=0,
\]
so \(z\in\mathbb R^3\) is the orthonormal soft coordinate and \(y\) has nine real coordinates. The exact loss identity gives
\[
 D_c(x):=12-F_c(u)
 =\tfrac12\sum_{a=1}^3(y^{(a)})^TQ_cy^{(a)}
    +\tfrac12q_0^TQ_cq_0,
 \qquad q_{0i}=\sqrt{1-|x_i|^2}-1.
\tag{TW5.4}
\]
On the pure soft subspace, \(q_{0i}=\sqrt{1-|z|^2/4}-1\), so
\[
 D_c(\tfrac12sz)=8(1-\sqrt{1-|z|^2/4})^2
              =\frac{|z|^4}{8}+O(|z|^6).
\tag{TW5.5}
\]
The three zero modes are quartic, not flat.

Here is explicit domination for the limiting integral. The nonzero eigenvalues of \(Q_c\) are at least two; all entries of \(Q_c\) are nonnegative and all \(q_{0i}\le0\). Since \(|q_{0i}|\ge|x_i|^2/2\),
\[
 D_c(x)\ge |y|^2+\frac14\sum_i|x_i|^4
          \ge |y|^2+\frac1{16}|z|^4.
\tag{TW5.6}
\]
The Haar density is smooth and bounded on a fixed sufficiently small chart. After
\(y=\beta^{-1/2}Y\), \(z=\beta^{-1/4}Z\), Taylor expansion of (TW5.4) converges to a Gaussian form in \(Y\) plus \(|Z|^4/8\). Equation (TW5.6) gives an integrable majorant. Outside this chart compactness and the unique maximizer give an exponentially smaller contribution. Thus dominated convergence, rather than a formal determinant, proves the asymptotic.

Let \(J_c=\int e^{\beta F_c}\) and \(J_0=\int e^{\beta F_0}\). The unmarked saddle has twelve quadratic directions; the critical one has nine quadratic and three quartic directions. Using
\[
 \int_{\mathbb R^3}e^{-|Z|^4/8}dZ
       =\pi\,8^{3/4}\Gamma(3/4),
\]
all local probability-Haar constants cancel, yielding
\[
 \boxed{\frac{J_c}{J_0}
 =\frac{216\,2^{9/4}\Gamma(3/4)}{\sqrt\pi}
      \beta^{3/4}e^{-8\beta}[1+o(1)].}
\tag{TW5.7}
\]
The divergent Gaussian prefactor has become a finite polynomial factor. The conditional bias still tends to one.

## 3. The original internal source changes the relative power

For the actual source (TW5.3),
\[
 W=2\sum_i|x_i|^2+O(|x|^4),
 \quad W(\tfrac12sz)=2|z|^2+O(|z|^4).
\]
Consequently,
\[
 \mathbb E_0W\sim\frac{6\operatorname{tr}Q_0^{-1}}\beta
                  =\frac{17}{4\beta},
\qquad
 \mathbb E_cW\sim
 \frac{4\sqrt2\,\Gamma(5/4)}{\Gamma(3/4)}\beta^{-1/2}.
\tag{TW5.8}
\]
Polynomially weighted dominated convergence is valid using (TW5.6). The **same original source** therefore gives
\[
 \boxed{\frac{J_c^W}{J_0^W}
 =\frac{216\,2^{27/4}\Gamma(5/4)}{17\sqrt\pi}
       \beta^{5/4}e^{-8\beta}[1+o(1)].}
\tag{TW5.9}
\]
The extra factor \(\beta^{1/2}\) is a concrete source-relative price. A generic source cannot be dropped even when its support is entirely inside the exactly integrated block. A smooth common source strictly positive at the saddle would instead keep (TW5.7); vanishing sources require their own leading order, and arbitrary \(\beta\)-dependent sources receive no uniform claim.

## 4. Verification and the repaired physical interface

`check_tw5.py` checks eigenvalues, determinants, the exact soft stereographic loss
\(32t^4/(1+t^2)^2\), the exact source \(32t^2/(1+t^2)\), the quadratic/quartic coefficients and all twenty original plaquette/source terms. It also checks the prescribed incident twist signs and nontrivial two-torus flux.

`diagnostic_tw5.py` independently uses the exact positive two-endpoint Bessel integral. For scalar parts \(x,y\) and relative imaginary-axis cosine \(c\), the leaf norm is
\[
 R_\pm^2=18\pm8(x+y)+2xy+2\sqrt{1-x^2}\sqrt{1-y^2}c.
\]
The density contains \(e^{4\beta(x+y)}Z_4(\beta R_\pm)^2\), with S3 scalar Haar densities and uniform \(c\). The conditional expectation of (TW5.3) is kept using the exact vMF mean \(I_2/I_1\). This is floating quadrature, **not** an interval proof. Its scaled ratios at \(\beta=16,64,256\) trend toward the analytical constants 710.362620… and 699.364281…; the two \(\beta=256\) quadratures still differ slightly, which is recorded without promoting them to certified values.

This completes the fifth linked return. The remaining actual-law gate is explicit: the full class mass is still
\(\int C_m(R)J_m^W(R)dR\). The outside source-weighted distribution, cross-capacity regime probabilities, post-instability saddle structure and global class normalization remain unpaid. A determinant singularity, a classical sheet instability, and a zero local field are none of them replacements for that original-law scalar estimate.

The U(1) control has the same critical mechanism with one soft direction, changing polynomial powers but retaining the exponential barrier. Physical P1/P2/P3 and the four-dimensional continuum gap remain OPEN.

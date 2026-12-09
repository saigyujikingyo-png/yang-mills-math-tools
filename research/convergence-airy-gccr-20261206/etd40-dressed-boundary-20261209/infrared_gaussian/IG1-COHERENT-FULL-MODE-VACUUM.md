# IG1 — actual Gaussian joint vacuum, accumulated covariance error, and spatial repair

2026-12-09. **PROVED-DRAFT**, finite Gaussian comparison theorem. It is not an approximation theorem for the Wilson measure. Base intake: `e1a424c19cc205fcf4473c560eec08178b52f046`; ETD39 `8a5d8034` and ETD38 physical-compression/Gram packets are inherited, zero new credit.

## 1. Obstacle and proof mechanism

ETD39 proves a necessary thermal scale for boundary labels. It does not determine coherent amplitudes, multiplicities, or the number of errors that can accumulate across a growing boundary. A quantitative comparison must keep every mode and normalize by the actual Perron root.

After recording IG1 in `TRIGGERS.json`, read Botero–Reznik, *Modewise Entanglement of Gaussian States*, [arXiv:quant-ph/0209026v4](https://arxiv.org/pdf/quant-ph/0209026), section II, pp.2–3, equations (2)–(12), including its Williamson/Schmidt proof. The useful mechanism is a **joint** decomposition into correlated pairs after separate transformations on the two sides. Those transformations need not be spatially local. Below the real-positive wavefunction case is proved directly by Gaussian integration and singular-value decomposition; no arbitrary-state inference is imported from the source.

## 2. Complete finite model and true normalization

Let all \(d\) real physical oscillator coordinates be retained. Let positive commuting matrices \(\Gamma,E\) specify the normalized oscillator transfer

\[
 P_t=\exp[-t\sum_{j=1}^d E_j a_{\Gamma,j}^\dagger a_{\Gamma,j}],\qquad t>0.
\]

The normalized Perron vector is

\[
 \Omega_\Gamma(x)=\left(\frac{\det\Gamma}{\pi^d}\right)^{1/4}
                   e^{-x^T\Gamma x/2}.
\]

Here \(\Gamma\) is the width of the actual vacuum and \(E_j\) is the actual excitation energy. They are equal for a continuous-time Hamiltonian \(\frac12(p^2+x^T\Gamma^2x-\operatorname{tr}\Gamma)\). They are generally **different** for the nearest-time Gaussian lattice transfer; IG2 gives both exactly. The complete centered norm is \(e^{-t\min_j E_j}\), with no oscillator removed.

For any positive symmetric trial matrix \(B\), write \(\Psi_B\) for the normalized Gaussian of width \(B\). Set

\[
 C=\Gamma^{-1/2}B\Gamma^{-1/2},\quad
 Z=(I-C)(I+C)^{-1},\quad Q_t=e^{-tE},\quad
 Z_t=Q_t^{1/2}ZQ_t^{1/2}.
\]

Then \(Z\) is symmetric with \(\|Z\|<1\). No commutation between \(B\) and \(E\) or \(\Gamma\) is assumed.

### IG1.1 — two exact determinants

The full squared fidelity and the true physical-time Rayleigh quotient are

\[
 \boxed{\mathcal F(B)=|\langle\Omega_\Gamma,\Psi_B\rangle|^2
 =\frac{2^d\sqrt{\det\Gamma\det B}}{\det(\Gamma+B)}
 =\det(I-Z^2)^{1/2},}
\tag{1}
\]

\[
 \boxed{\mathcal R_t(B)=\langle\Psi_B,P_t\Psi_B\rangle
 =\left[\frac{\det(I-Z^2)}{\det(I-Z_t^2)}\right]^{1/2}.}
\tag{2}
\]

**Proof.** The overlap is an ordinary \(d\)-dimensional Gaussian integral. In the coordinates \(y=\Gamma^{1/2}x\), diagonalizing the symmetric matrix \(C\) and using the one-mode Hermite generating function gives

\[
 \Psi_B=\det(I-Z^2)^{1/4}
          \exp\!\left(\tfrac12 a^\dagger Z a^\dagger\right)\Omega_\Gamma.
\]

The norm identity follows either by diagonalizing \(Z\) and summing the convergent even-Hermite series, or by a Gaussian integral. Applying \(P_{t/2}\) replaces \(Z\) by \(Z_t\); taking its norm squared proves (2).

An independent coordinate proof integrates the actual Mehler kernel against \(\Psi_B(x)\Psi_B(y)\). After the change \((x,y)\mapsto((x+y)/\sqrt2,(x-y)/\sqrt2)\), the two determinant factors are

\[
 \det[B+\Gamma\tanh(tE/2)]\quad\hbox{and}\quad
 \det[B+\Gamma\coth(tE/2)].
\]

The remaining prefactor is
\(2^{d/2}e^{t\operatorname{tr}E/2}
\sqrt{\det B\det\Gamma/\det\sinh(tE)}\).
This gives (2) without using a Fock cutoff. In particular all vacuum scalars are included. ∎

### IG1.2 — fidelity and actual Rayleigh are comparable at a paid physical heat budget

Put \(\mathcal Z(s)=\prod_j(1-e^{-sE_j})^{-1}\). Then

\[
 \boxed{\mathcal F(B)\le\mathcal R_t(B)
              \le\mathcal Z(2t)^{1/2}\mathcal F(B).}
\tag{3}
\]

For the upper bound, Schatten Hölder gives for every integer \(r\ge1\)

\[
 \operatorname{tr}Z_t^{2r}=\|Q_t^{1/2}ZQ_t^{1/2}\|_{2r}^{2r}
 \le\|Q_t^{1/2}\|_{4r}^{4r}\|Z\|^{2r}
 \le\operatorname{tr}Q_t^{2r}.
\]

Expanding \(-\log\det(I-Z_t^2)\) as its absolutely convergent positive series proves (3). The lower bound follows from the positive vacuum spectral term.

Thus, in any refinement family with a **proved** bounded \(\mathcal Z(2t)\), a centered positive Gaussian trial has nonvanishing full-time Rayleigh exactly when its vacuum fidelity remains nonvanishing. This statement does not assume a volume-uniform gap. The fixed-box Gaussian heat budget is explicitly proved/paid in IG2; the inherited TC5 radiative proof is not counted again.

## 3. Exact aggregate price of an approximate joint covariance

Let \(\lambda_j\) be all eigenvalues of \(C\). Equation (1) reads

\[
 -\log\mathcal F(B)=\sum_j\log\cosh\left(\tfrac12\log\lambda_j\right).
\tag{4}
\]

Therefore a sequence has \(\inf\mathcal F>0\) if and only if this sum stays bounded. Equivalently,

\[
 \sup\|\log(\Gamma^{-1/2}B\Gamma^{-1/2})\|_{\rm HS}<\infty.
\tag{5}
\]

Indeed \(\log\cosh(r/2)\le r^2/8\). Conversely a bounded sum in (4) bounds each \(|r|\); on that compact interval \(\log\cosh(r/2)\ge c r^2\) for some positive \(c\). The same argument shows \(\mathcal F\to1\) iff the norm in (5) tends to zero.

When trial and actual matrices commute, put \(r_j=\frac12\log(B_j/\Gamma_j)\). Then

\[
 \mathcal R_t(B)=\prod_j
 \left[1+(1-e^{-2tE_j})\sinh^2r_j\right]^{-1/2}.
\tag{6}
\]

A fixed small relative error on \(N\) genuinely different modes costs \(\exp[-\Theta(N\varepsilon^2)]\). A necessary aggregate tolerance is therefore \(\varepsilon=O(N^{-1/2})\) in this specific uniform-error regime: \(O(a)\) for \(O(a^{-2})\) cut modes or \(O(a^{3/2})\) for \(O(a^{-3})\) spatial modes. These are counts of errors in a Gaussian comparison, not a theorem assigning independent errors to Wilson boundary charges.

This gives a concrete reason why fixing the scale of every boundary label is insufficient. The missing quantity is the *joint relative covariance*, including its orientation. The parent round's separate unchanged-marginal phase example is not counted again here.

## 4. Constructing the full spatially joint Gaussian trial

Partition the actual precision into left and right coordinates,

\[
 \Gamma=\begin{pmatrix}A&D\\D^T&C_0\end{pmatrix}>0,
 \qquad S=A^{-1/2}DC_0^{-1/2}.
\]

Whiten the two sides and take an SVD \(S=U\operatorname{diag}(\sigma_j)V^T\). Positivity gives \(0\le\sigma_j<1\). The full wavefunction becomes a product of actual correlated pairs with precision

\[
 \begin{pmatrix}1&\sigma_j\\\sigma_j&1\end{pmatrix},
\]

plus uncoupled modes. Let \(\mu_j=\sqrt{1-\sigma_j^2}\). Integrating one coordinate of one pair gives the reduced Gaussian oscillator covariance with symplectic eigenvalue \(1/(2\mu_j)\). Equivalently the direct Mehler expansion has Schmidt probabilities

\[
 p_{j,n}=(1-\zeta_j)\zeta_j^n,\qquad
 \zeta_j=\frac{1-\mu_j}{1+\mu_j}.
\]

The largest squared overlap with **any** left-right product vector is consequently

\[
 \boxed{\mathcal F_{\rm best\ product}
        =\prod_j\frac{2\mu_j}{1+\mu_j}.}
\tag{7}
\]

It is attained by a Gaussian product: replace each correlated pair matrix by \(\mu_j I_2\), then undo the side transformations. Retain any collection \(J\) of correlated pairs exactly and make this replacement only on its complement. The resulting normalized trial uses every coordinate and obeys

\[
 \boxed{\mathcal F_J=\prod_{j\notin J}\frac{2\mu_j}{1+\mu_j},\qquad
 \mathcal R_t(\Psi_J)\ge\mathcal F_J.}
\tag{8}
\]

This is a constructive covariance repair with an exact omitted-correlation price. It retains full oscillator towers on kept pairs; it is not a finite Schmidt-rank claim, and computing the exact \(A,C_0,S\) may require nonlocal information. It therefore does not assert an efficient Wilson algorithm.

### Executed spatial example

For the complete nearest-time massive chain of length \(8\), mass \(1\), physical time \(1\), split the periodic chain into two halves. All Fourier modes, including \(k=0\), and both cut interfaces are kept. The *best* product state in (7) is compared with the explicitly repaired four-pair state (8):

| Sites | Best product fidelity squared | Four-pair fidelity squared | Four-pair true-time Rayleigh |
| ---: | ---: | ---: | ---: |
| 16 | 0.91404625 | 0.9999999810 | 0.9999999813 |
| 32 | 0.85040226 | 0.9999986963 | 0.9999987172 |
| 64 | 0.78140100 | 0.9999835057 | 0.9999837236 |
| 128 | 0.71235154 | 0.9999042640 | 0.9999052525 |

These are **NUMERICAL-DIAGNOSTIC** finite examples, not a proof that four pairs suffice indefinitely. Equation (8), not the trend in this table, is the exact acceptance statement. The actual physical gap in these examples tends to \(1\).

## 5. Verification and return

`checks.py` compares (2) against the independent block Mehler determinant in 48 noncommuting finite examples and checks (3). It independently integrates three scalar heat kernels; maximum absolute integral error was \(4.865\times10^{-13}\). Spatial reconstruction agrees with (8). Ordinary floating arithmetic is not promoted to a finite interval certificate.

Return to the Wilson gate: ETD39's thermal-scale admission should be followed by a coherent full-boundary construction with a **summable aggregate relative error**. Merely showing good one-site moments or fixed local approximation error cannot pay a global Rayleigh denominator. IG2 constructs such a joint state in an exact Gaussian field by actual integration; IG3 tests the locality cost.

# G5 — exact collective-mode leading measure for a full Wilson band

Status: PROVED-DRAFT, fixed finite coherent conditional band as in G4. The geometry is fixed before `beta -> infinity`. No bound uniform in growing `M,w` is claimed.

## 1. Repairing the failed Gaussian reference

G4 found an `S^2` of antipodal minimizers. Deleting its two zero modes from a determinant without integrating their induced volume gives the wrong kernel normalization. Retrieve the appropriate primary theorem: Matthias Ludewig, [Strong Short Time Asymptotics and Convolution Approximation of the Heat Kernel, arXiv:1607.05152v3, Appendix A, Theorem A.1](https://arxiv.org/pdf/1607.05152). Its finite-dimensional Laplace theorem integrates over a smooth minimum manifold and uses the Hessian restricted to its normal bundle. Compactness and transverse nondegeneracy are the needed hypotheses; G4 verifies them explicitly here. The heat-kernel theorem elsewhere in that paper is not being used to identify Wilson dynamics.

Write `n=M(w-1)`, and let

\[
 K_\sigma(\beta)=\int_{(S^3)^n}e^{-\beta V_\sigma(u)}
                 \prod_{t,y}du_{t,y},
\]

where `du` is normalized Haar and `V_sigma` is the full G4 action with all transverse edges. Let `det'` denote the product of strictly positive eigenvalues.

## 2. Explicit finite theorem

With `theta=pi/w` and the matrices in G4,

\[
\boxed{
 \frac{K_-(\beta)}{K_+(\beta)}
 =C_{\Gamma,w}\,\beta
   \exp[-\beta M w(1-\cos\theta)]
   \bigl(1+O_{\Gamma,w}(\beta^{-1})\bigr),}
 \tag{G5.1}
\]

where the positive constant is completely specified by

\[
\boxed{
 C_{\Gamma,w}=
 \frac{Mw\,\det(A_0)^{3/2}}
      {\sqrt{\det(A_\theta)}\,\det'(B_\theta)} .}
 \tag{G5.2}
\]

The matrix spectra are given in G4.6, so this formula includes all transverse normal fluctuations. It does not treat the transverse columns as independent.

## 3. Derivation, including every volume factor

The normalized Haar density on unit `S^3` is `(2pi^2)^-1` times Riemannian volume. At the unique same-center minimum the ordinary Laplace expansion gives

\[
 K_+(\beta)=
 (2\pi^2)^{-n}(2\pi/\beta)^{3n/2}
 \det(A_0)^{-3/2}\bigl(1+O_{\Gamma,w}(\beta^{-1})\bigr).
 \tag{G5.3}
\]

For the opposite-center minimum manifold, differentiating G4.2 in a unit direction of `T_omega S^2` yields squared ambient product norm

\[
 \sum_{t=1}^{w-1}\sum_y\sin^2(t\pi/w)=Mw/2.
\]

Thus its induced metric is `(Mw/2)` times the unit `S^2` metric and its induced area is `2pi Mw`. The normal Hessian determinant is `det(A_theta) det'(B_theta)^2`, constant along the manifold by rotational symmetry. The Morse--Bott formula therefore gives

\[
 K_-(\beta)=
 e^{-\beta M w(1-\cos\theta)}
 (2\pi^2)^{-n}(2\pi/\beta)^{(3n-2)/2}
 \frac{2\pi Mw}{\sqrt{\det(A_\theta)}\det'(B_\theta)}
 \bigl(1+O_{\Gamma,w}(\beta^{-1})\bigr).
 \tag{G5.4}
\]

Dividing G5.4 by G5.3 proves G5.1. Equivalently, tubular coordinates first integrate a Gaussian on each normal fiber and then integrate the induced minimum-manifold volume. Smoothness and compactness make the next term `O(beta^-1)` for each fixed graph and width. Its constant can grow with the geometry; the displayed argument does not bound that growth.

For the auxiliary one-column graph, `det A_0=w`, `det A_theta=w cos(theta)^(w-1)`, and `det' B_theta=w/(2sin^2 theta)`. Hence

\[
 C_{1,w}=2w\sin^2(\pi/w)
             \cos(\pi/w)^{-(w-1)/2}.
 \tag{G5.5}
\]

For `w=3`, this is `9` and the minimum action is `3/2`. The one-column calculation is a diagnostic, while G5.1 itself also includes the original `M=N_0N_1>=16` transverse torus.

## 4. A paid relative remainder, and the unpaid limit

Define the positive reference values `G_+`, `G_-` by the leading terms G5.3 and G5.4, with their respective Gaussian and collective-mode volumes. Then this family has the actually proved relative remainder

\[
 \log(K_-/G_-)-\log(K_+/G_+)=O_{\Gamma,w}(\beta^{-1}).
 \tag{G5.6}
\]

Thus the two relative-center odd coefficients obey the old CI1 adapter with a paid `O_(Gamma,w)(beta^-1)` input. The true even endpoint law would still have to remain `q_K` if this reference were inserted into a larger signed-operator comparison. G5.6 is only at the specified coherent endpoint/exterior family, not a uniform comparison over all endpoints.

The important new price is a collective entropy factor `beta`. It is lost by a nondegenerate single-saddle reference. The exact family proves the need to retain collective geometry; it does not show how often such geometry occurs in the true isotropic outer law or control the reference remainder at `w=O(beta log M)` with `M` diverging. Those are the next dynamical tasks.

## 5. Independent numerical diagnostic used here

For `M=1` only, SU(2) character orthogonality gives an independent exact spectral representation of the continuous chain kernel ratio:

\[
 \frac{K_-}{K_+}=
 \frac{\sum_{d=1}^\infty(-1)^{d-1}d^2
          [I_d(\beta)/I_1(\beta)]^w}
      {\sum_{d=1}^\infty d^2[I_d(\beta)/I_1(\beta)]^w}.
\]

The script evaluates this at high precision and compares the rescaled ratio with G5.5. It is not a full transverse-band numerical integration or an interacting Wilson simulation. High-precision arithmetic and a theoretical character-tail estimate are separately labeled; there is no interval-arithmetic certificate for the evaluated Bessel values.

For completeness, the one-step normalized central density has character coefficient `d I_d(beta)/I_1(beta)`: use `chi_d(theta)=sin(d theta)/sin theta`, the Haar radial factor `(2/pi)sin^2 theta`, the cosine integral [DLMF 10.32.3](https://dlmf.nist.gov/10.32.E3), and the recurrence [DLMF 10.29.1](https://dlmf.nist.gov/10.29.E1). Convolution raises the normalized representation eigenvalue to power `w`. The positive Bessel series gives `I_d(beta)/I_1(beta)<=(beta/2)^(d-1)/d!` for integers `d>=1`; termwise comparison follows from `(k+1)!/(k+d)!<=1/d!`. This supplies the explicit character-tail estimate used in the script.

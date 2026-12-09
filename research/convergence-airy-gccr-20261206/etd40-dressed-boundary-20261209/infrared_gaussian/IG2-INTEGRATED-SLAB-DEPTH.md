# IG2 — an actual integrated joint vacuum and its necessary physical depth

2026-12-09. **PROVED-DRAFT** for the complete specified Gaussian field. No original-Wilson comparison is asserted. This return constructs and evaluates an actual joint trial instead of adding an acceptance interface.

## 1. Trigger and primary proof

IG1 exposes a global covariance-error price. Assuming the exact square-root covariance would avoid the error by assuming the answer. Can integrating a finite number of local layers actually prepare a useful joint vacuum as the spatial lattice refines?

After recording IG2, read Caffarelli–Silvestre, *An extension problem related to the fractional Laplacian*, [arXiv:math/0608640v2](https://arxiv.org/pdf/math/0608640), the square-root positivity argument in section1 and the full Fourier/energy proof in section3.2, pp.5–6. The mechanism is to realize a nonlocal boundary square root by integrating a local extension. Our finite-slab and discrete-time formulas below are direct computations; the paper's nonlinear regularity theory is not used.

## 2. Actual finite lattice transfer, including its zero momentum

Use a periodic cubic spatial lattice with \(n^3\) sites, spacing \(a=L/n\), and **mass \(m>0\)**. Every real coordinate is retained. The \(n^3\) Fourier multipliers, counted equivalently as real sine/cosine coordinates, are

\[
 \omega_a(k)=\left[m^2+\frac4{a^2}\sum_{i=1}^3\sin^2(\pi k_i/n)\right]^{1/2}.
\]

The actual nearest-time transfer on each mode is

\[
 T_a(x,y)=(2\pi a)^{-1/2}
  \exp\!\left[-\frac{(x-y)^2}{2a}
                  -\frac{a\omega_a(k)^2}{4}(x^2+y^2)\right].
\tag{1}
\]

Its exact Mehler parameters are

\[
 \epsilon_a(k)=2\operatorname{asinh}(a\omega_a(k)/2),\quad
 E_a(k)=\epsilon_a(k)/a,\quad
 \Gamma_a(k)=\omega_a(k)\sqrt{1+a^2\omega_a(k)^2/4}.
\tag{2}
\]

Indeed \(a^{-1}\sinh\epsilon_a=\Gamma_a\) and \(\cosh\epsilon_a=1+a^2\omega_a^2/2\), so its eigenvalues are exactly \(e^{-\epsilon_a(j+1/2)}\). The full Perron root is \(e^{-\frac12\sum_k\epsilon_a(k)}\). Divide by this actual scalar before taking powers. The full centered ratio after \(M\) steps is \(e^{-Ma\min E_a}\), and \(\min E_a=2a^{-1}\operatorname{asinh}(am/2)\to m\).

The oscillator energies in (2) and the fixed-box domination method are inherited from TC5. The new return is a constructed trial, its exact full Rayleigh denominator, and a sharp depth failure. TC5's previous heat trace is zero new event credit.

## 3. Two genuinely integrated preparations

Integrate exactly \(N\ge1\) original Gaussian time layers, retaining all spatial couplings in every layer. At the far end use either a fixed zero field (Dirichlet preparation) or integrate the far-end field freely (Neumann preparation). After normalization, the resulting wavefunctions are Gaussian with widths

\[
 B_N^{D}(k)=\Gamma_a(k)\coth(N\epsilon_a(k)),\qquad
 B_N^{N}(k)=\Gamma_a(k)\tanh(N\epsilon_a(k)).
\tag{3}
\]

In operator language these are normalized \(T_a^N\delta_0\) and \(T_a^N1\). The seeds are distributions/non-\(L^2\) functions; the resulting states are normalizable because \(m>0\) and \(N\ge1\). Their construction is the finite convergent Gaussian integral, not an unproved substitution of the seeds into a bounded-operator theorem.

Let \(\ell=Na\) and \(t=Ma\) be the actual integer physical times, and define the full normalized oscillator trace

\[
 \mathcal Z_a(s)=\prod_{k\in\mathbb Z_n^3}(1-e^{-sE_a(k)})^{-1}.
\]

Both preparations have exactly the same fidelity and true Rayleigh quotient:

\[
 \boxed{\mathcal F_{a,\ell}=\mathcal Z_a(4\ell)^{-1/2},}
\tag{4}
\]

\[
 \boxed{\mathcal R_{a,\ell}(t)
 =\left[\frac{\mathcal Z_a(4\ell+2t)}{\mathcal Z_a(4\ell)}\right]^{1/2}.}
\tag{5}
\]

**Proof.** For (3), integrate the exact \(N\)-step Mehler kernel over its second argument or evaluate it at zero. If \(x=N\epsilon_a(k)\), then
\(\tfrac12\log\coth x=\operatorname{atanh}(e^{-2x})\), while tanh gives its negative. The one-mode fidelity squared is consequently \(\sqrt{1-e^{-4x}}\). Applying IG1(6) gives
\(\sqrt{(1-e^{-4x})/(1-e^{-4x-2M\epsilon_a(k)})}\).
Multiply over **all** modes. ∎

These product formulas remain valid for an invariant Gaussian trial in an invariant subspace, because they are coordinate integrals. In such a use, \(\mathcal Z\) is a convenient oscillator product; it must not automatically be called the thermal trace of the invariant subspace. The separate DV2 compact-Wilson planar application pays that representation issue and is not counted here.

## 4. Which nonlocal action has the local integration produced?

In the continuum, put \(D=-\Delta+m^2\), \(W=D^{1/2}\). For a boundary field \(f\), minimize the local extension action

\[
 \frac12\int_0^\ell\big(\|\partial_z u\|^2+\langle u,Du\rangle\big)\,dz,
 \qquad u(0)=f.
\]

The far-end conditions \(u(\ell)=0\) and \(\partial_z u(\ell)=0\) give respectively

\[
 u_D(z)=\frac{\sinh((\ell-z)W)}{\sinh(\ell W)}f,
 \qquad
 u_N(z)=\frac{\cosh((\ell-z)W)}{\cosh(\ell W)}f.
\]

Integration by parts yields boundary actions \(\tfrac12\langle f,W\coth(\ell W)f\rangle\) and \(\tfrac12\langle f,W\tanh(\ell W)f\rangle\). Gaussian fluctuations contribute a field-independent determinant that is included by normalizing the state. The half-space limit is exactly \(W\). This is a direct Dirichlet-to-Neumann construction of the coherent nonlocal precision needed in IG1.

Here the boundary is the complete spatial time slice of the Euclidean preparation. Its thickness is Euclidean preparation time. This is **not** a theorem that every spatial cut requires the same collar width, nor a lower bound for arbitrary multiscale circuits.

## 5. Positive fixed-physical-depth reserve

For fixed \(L,m>0,\ell>0\), choose integers \(N(a)\) with \(N(a)a\to\ell\), and similarly \(M(a)a\to t>0\). For small \(a\), the elementary sine and asinh bounds give

\[
 E_a(k)\ge c\sqrt{m^2+|k|^2/L^2}
\]

for an absolute positive \(c\). The \(k=0\) term is finite because \(m>0\). This yields a summable majorant for \(-\log(1-e^{-sE_a(k)})\), uniformly for \(s\) bounded below. Dominated convergence gives

\[
 \mathcal Z_a(s)\longrightarrow
 \prod_{k\in\mathbb Z^3}
 [1-e^{-s\sqrt{m^2+(2\pi k/L)^2}}]^{-1}<\infty.
\tag{6}
\]

Equations (4)–(5) therefore give **strictly positive, cutoff-uniform** fidelity and actual-time Rayleigh reserve. Increasing the fixed physical depth makes both approach one. No modal or physical low-energy cutoff was taken.

## 6. A shrinking physical depth fails even in this massive model

Suppose \(\ell_a=N(a)a\to0\).

If \(N\) stays fixed, the full Brillouin-zone Riemann sum gives

\[
 -\frac1{n^3}\log\mathcal F_{a,Na}\longrightarrow c_N>0,
\quad
 c_N=-\frac12\int_{[-1/2,1/2]^3}
 \log[1-e^{-8N\operatorname{asinh}\sqrt{\sum_i\sin^2(\pi q_i)}}]\,dq.
\tag{7}
\]

The logarithmic singularity at \(q=0\) is integrable; its single massive lattice zero mode contributes only \(O(|\log a|)\), not \(O(n^3)\).

If \(N(a)\to\infty\) while \(\ell_a\to0\), then \(a/\ell_a\to0\). Rescaling momenta by \(\ell_a\), with the same exponentially summable lower bound used in (6), gives

\[
 \boxed{-\log\mathcal F_{a,\ell_a}
 \sim\frac{\pi^2 L^3}{11520\,\ell_a^3}.}
\tag{8}
\]

The coefficient follows from
\(\log\mathcal Z(s)\sim(\pi^2/90)L^3s^{-3}\) for one real scalar, derived by expanding \(-\log(1-e^{-r})\) into positive exponentials and integrating \(r^2\). The mass drops out because \(m\ell_a\to0\). At fixed physical \(t>0\), \(\log\mathcal Z_a(4\ell_a+2t)\) is bounded, so the same leading divergence holds for \(-\log\mathcal R_{a,\ell_a}(t)\). Bounded and unbounded subsequences of integer \(N(a)\) cover the general case.

Thus fixed lattice depth, or even a growing number of layers with vanishing physical depth, does not restore the full Rayleigh denominator. This is an exact massive control, so failure cannot be diagnosed as absence of a mass gap.

### Executed all-mode example

Take \(L=4,m=1,t=1\). All \(n^3\) modes are used, including the massive spatial zero mode. Logs avoid numerical underflow.

| \(n\) | One-layer \(\log\mathcal R\) | Layers for \(\ell=0.5\) | Fixed-depth \(\log\mathcal R\) |
| ---: | ---: | ---: | ---: |
| 8 | −0.346575 | 1 | −0.346575 |
| 16 | −3.982447 | 2 | −0.235136 |
| 32 | −36.473254 | 4 | −0.217375 |
| 64 | −304.431793 | 8 | −0.213453 |

At \(n=64\) the physical gap is \(0.9998373\). The fixed-depth trial has squared fidelity \(0.7986216\), true Rayleigh \(0.8077898\), and full centered ratio \(q=0.3679393\). All-mode Gaussian spectral order also gives the concrete deflation bound

\[
 \frac{\|P_{\Psi^\perp}P_tP_{\Psi^\perp}\|}{\langle\Psi,P_t\Psi\rangle}
 \le\frac{1-(1-q)\mathcal F}{\mathcal R_t}
 =0.6130588.
\]

Indeed \(P_t\le qI+(1-q)|\Omega\rangle\langle\Omega|\), and the squared norm of the projected vacuum is \(1-\mathcal F\). This uses the known complete Gaussian spectrum and does not derive a Wilson gap from a Rayleigh value. The numerical values are finite floating diagnostics, not interval certificates. Their analytical distinction is (6) versus (7)–(8).

## 7. The infrared distinction is still an independent dynamical fact

The massive model has true ratio \(e^{-tm}\) after refinement. At large volume \(V=L^3\), the cost of keeping its *global* trial fidelity fixed can be paid by growing physical depth. In the ordered continuum then large-volume regime \(m\ell\to\infty\) and \(\ell\ll mL^2\),

\[
 \log\mathcal Z(4\ell)
 \sim V\left(\frac{m}{8\pi\ell}\right)^{3/2}e^{-4m\ell}.
\tag{9}
\]

A depth of order \(m^{-1}\log(m^3V)\) is sufficient. This uses the **already present mass**; it does not derive it.

For the massless radiative spectrum, the corresponding small \(\ell/L\) price is of order \((L/\ell)^3\); constant global fidelity from this preparation requires \(\ell\) of order \(L\). The true centered ratio nevertheless tends to one as \(L\to\infty\). IG4 includes the missing compact toron and flux sectors, rather than silently removing them.

Return to Wilson: actual joint integration can repair a vacuum trial, but an estimate of its ultraviolet preparation depth is not an infrared contraction theorem. The original SU(2) problem still needs a source-complete actual-time contraction or an equivalent dynamical input with uniform spatial extension.

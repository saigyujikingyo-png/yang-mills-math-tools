# SD4 — Pay the magnetic Perron ratio in the actual untwisted Wilson law

Status: **PROVED-DRAFT**. Same-team draft; inherited inputs retain their own recorded status.

## Theorem

Work in the untwisted pure SU(2) Wilson theory on a finite spatial three-torus with periods at least four and \(V_s\) vertices. All links are unpinned. Let

\[
 D_{\rm sp}=\sum_{p\ {\rm spatial}}\left(1-\tfrac12\operatorname{Tr}U_p\right),
 \qquad A_{t,\beta}=M_tP_GK_\beta M_t,
 \qquad M_t=e^{-tD_{\rm sp}/2}.
\]

The temporal convolution always has the **same normalized kinetic coupling** \(\beta\), while \(t\) is the spatial magnetic coupling. Define

\[
 c=\frac8{3\pi^3},\qquad
 K_0=48+\frac32\log\frac{16}{\pi}-3\log c.
\]

For \(\beta\ge1\),

\[
 \boxed{\frac{\lambda_0(A_{\beta/2,\beta})}
 {\lambda_0(A_{\beta,\beta})}\le e^{K_0V_s}.}
 \tag{SD4.1}
\]

Consequently every normalized vector in the entire physical spectral window
\(\mathcal H_\theta={\bf1}_{[\theta\lambda_0,\lambda_0]}(A_{\beta,\beta})\mathcal H_{\rm phys}\) satisfies

\[
 \boxed{\mathbb E_{|\psi|^2dU}\exp\left(\frac\beta2D_{\rm sp}\right)
 \le\theta^{-1}e^{K_0V_s}.}
 \tag{SD4.2}
\]

In particular,

\[
 \mathbb E_{|\psi|^2dU}D_{\rm sp}
 \le\frac2\beta\bigl(K_0V_s+\log(1/\theta)\bigr),
 \tag{SD4.3}
\]

\[
 \mathbb P_{|\psi|^2dU}(D_{\rm sp}\ge dV_s)
 \le\min\{1,\theta^{-1}e^{-(\beta d/2-K_0)V_s}\}.
 \tag{SD4.4}
\]

All electric and neutral physical modes in the chosen window are retained, even though the Perron vector used to define the window is neutral. Taking \(\theta=e^{-aE}\) yields \(\log(1/\theta)=aE\). No dimension or polynomial-degree factor occurs.

## Proof of the actual anisotropic ratio

Let \(Z_N(t,\beta)\) be the original untwisted four-dimensional probability-Haar Wilson deficit partition function with temporal period \(N\ge4\), fixed spatial volume \(V_s\), spatial coupling \(t\), and temporal coupling \(\beta\). Let \(z_N(u)=Z_N(u,u)\).

The exact projected transfer identity is

\[
 \operatorname{Tr}_{\rm phys}(A_{t,\beta}^{N})
 =f(\beta)^{-3NV_s}Z_N(t,\beta),
 \qquad f(\beta)=e^{-\beta}\frac{2I_1(\beta)}\beta.
 \tag{SD4.5}
\]

To check it without a temporal gauge-fixing shortcut, write each \(P_G\) as an integral over one gauge matrix at every spatial vertex. In the cyclic kernel product these are precisely the original temporal links. Multiplying the adjacent magnetic half-factors gives one full spatial factor at each time slice. Each of the \(3NV_s\) temporal plaquettes carries the same kinetic normalization \(f(\beta)^{-1}\). Thus no sector prior or boundary factor is changed.

Since all deficits are nonnegative,

\[
 Z_N(\beta/2,\beta)\le z_N(\beta/2),\qquad
 Z_N(\beta,\beta)=z_N(\beta).
 \tag{SD4.6}
\]

The inherited **PROVED-DRAFT periodic closing-tree** partition estimates from ETD30 R1 give, with
\(V=NV_s\), \(n=3V+1\), \(m=3V-3\), \(P=6V\),

\[
 z_N(\beta/2)\le C^m(\beta/2)^{-3m/2},\qquad
 z_N(\beta)\ge c^n\beta^{-3n/2}e^{-8P},\qquad C=\sqrt{2/\pi}.
\]

The first is the selected-original-plaquette integral, valid for every positive coupling, including \(\beta/2<1\). It does not assert independent plaquettes under the actual law. The lower bound is used only at \(\beta\ge1\). These inherited estimates are used with their recorded PROVED-DRAFT status; this event rechecks their matching constants and scope but does not constitute a new independent certification of the closing-tree theorem. The second is only a lower bound obtained from a cap event in the untwisted original law; the resulting measure is never replaced by a cap law. Their ratio obeys

\[
 \log\frac{Z_N(\beta/2,\beta)}{Z_N(\beta,\beta)}
 \le K_0NV_s+6\log\beta-\frac32\log\frac{16}{\pi}-\log c.
 \tag{SD4.7}
\]

At each fixed \(\beta,V_s\), the positive Wilson transfer is trace class. For a positive trace-class operator \(B\),

\[
 \|B\|\le(\operatorname{Tr}B^N)^{1/N}
 \le\|B\|^{1-1/N}(\operatorname{Tr}B)^{1/N},
\]

so \((\operatorname{Tr}B^N)^{1/N}\to\|B\|\). The identical factors \(f(\beta)^{-3NV_s}\) cancel in the ratio of (SD4.5). Divide (SD4.7) by \(N\) and send \(N\to\infty\), **before any lattice refinement**. This proves (SD4.1). Applying SD3 with \(s=\beta/2\) proves (SD4.2); Jensen and exponential Markov give the rest.

The auxiliary \(N\to\infty\) passage extracts a Perron-root ratio at fixed lattice. It does not assert decay at an increasing physical observation time and is not a substitute for fixed-physical-time transfer estimates.

## Scope and comparison with inherited work

This is an **exponential full-window physical magnetic occupation estimate**, with the Perron ratio paid at O(V_s) rather than O(V_s log beta). ETD30's source-free bounds and ETD36's kinetic-image labels alone did not establish (SD4.2). The late concurrent ETD36-LOW-ENERGY-RESIDUAL intake, proof 4c4a477a, already proves in TC1 a global original-H mean-energy bound for all physical sources, including finite-mean-energy states outside a strict window. That admission and its four-staple consequence are inherited with zero new event credit here. The new return is the exponential matrix law (SD4.2), and the matching ratio removes log beta from its strict-window mean consequence (SD4.3). We do not extend this exponential law to arbitrary mean-energy states. SD3's factorization is the full-window adapter.

The explicit payment here is restricted to the untwisted magnetic and temporal Wilson background. The arbitrary fixed-background version of SD3 remains valid with its actual Perron ratio displayed, but (SD4.1) is not transferred to arbitrary fixed twists or changing class priors. There is no claim that the source-modified law is reflection positive.

The entire estimate is center-even geometric control. It does not control the transported signed posterior source, neutral mixing, a physical mass gap, or continuum reconstruction. The same free-energy mechanism has Abelian analogues and cannot by itself distinguish confinement from Maxwell behavior.

## Primary proof retrieval

After the SD4 trigger, read Faria da Veiga–O'Carroll, *On Yang–Mills Stability Bounds and Plaquette Field Generating Function*, arXiv:2205.07376v2, §VI.2, full proof of Theorem 1 including separate free and periodic upper/lower arguments (PDF p. 33). The paper's upper bound drops periodic faces; we use the stronger inherited ETD30 closing-tree count, explicitly stated above, instead of silently identifying the two counts.

https://arxiv.org/pdf/2205.07376v2

Also read Lüscher, *Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories*, DESY 76/54, §II.B Proposition 1 and factorized kernel proof, and §II.C Proposition 2 with the trace-to-vacuum passage (PDF pp. 6–9). The historical paper includes fermions and temporal gauge conventions; (SD4.5) is proved directly for the pure-gauge projected kernel here.

https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf

## New obstacle

The payment \(e^{K_0V_s}\) is global. Used on one source patch, it spends the entire spatial volume and gives no local occupation theorem. The next event asks whether actual Wilson spatial reflections can localize the **source-free tilted Perron ratio**, before SD3 transfers it to every physical state. Reflection positivity will not be assumed for arbitrary low-energy source laws.

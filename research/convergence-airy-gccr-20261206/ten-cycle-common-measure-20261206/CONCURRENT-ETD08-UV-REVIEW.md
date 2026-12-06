# Independent review: concurrent ETD08 R1–R4

Project date: 2026-12-06. Reviewed commit: **de79e8b**, file **research/convergence-airy-gccr-20261206/ETD08-TEN-TRIGGERS.md**, retrieved with git show. Reviewer: same-measure wire-screening workstream.

This is an independent mathematical review requested after WS1–WS3, **not an additional ETD cycle**. It does not modify the repository, re-audit the external source ledger, or certify R5–R10.

## Decision table

| Item | Verdict | Exact scope / retained condition |
|---|---|---|
| R1 / THM1: conditional thin-holonomy mixing | **PASS** | Original finite Wilson action, positive twist mixture, free/internal slice, line length at least two; joint lower bound requires epsilon below one |
| R2 / THM2: convex microscopic frame obstruction | **PASS** | The stated absolute pointwise orthogonal-frame defect budget; two free/internal neighboring slices, epsilon at most one quarter; no conclusion about true contraction or relative entropy |
| R3 / THM3: raw odd-observable screening | **PASS WITH EXPLICIT SCOPE** | Actual unprojected stationary Perron path, epsilon below one, operator bounds restricted to the center-odd subspace, all static backgrounds kept |
| R4: forest chart and raw-observation incompleteness | **PASS** | Exact finite gauge chart and a genuine center-odd Wilson-loop counterexample; positive-density chart argument establishes an almost-everywhere insufficiency, not merely two exceptional configurations |

No fatal mathematical error was found in these four items. The following derivations independently check their constants and conditioning logic.

## 1. THM1: conditioning, all representations, and joint line disintegration

### 1.1 Why a single straight line can be integrated independently

A plaquette containing a direction-3 link contains one other direction-3 link translated in a direction different from 3. It therefore cannot contain two selected links of the same straight direction-3 line. This remains true when the line or any transverse period is two: positive links in opposite directions are distinct physical variables.

After conditioning on all nonselected links and every mixture bit, the selected links have independent densities
$$
f_{r_i}(U_iV_i^{-1})\,dU_i,\qquad
f_r(U)=e^{r\,\operatorname{Re}U}/Z_4(r),\quad 0\le r_i\le6\beta.
$$
Twist signs only change the staple direction. This is the same restored Wilson conditional law used in WS2. It is not an assertion of independence after integrating the exterior.

### 1.2 The representation multiplier and uniform bound

For the irreducible representation of dimension $d$, the central multiplier is
$$
k_d(r)=I_d(r)/I_1(r).
$$
A translated density has Fourier matrix $k_d(r)$ times a unitary matrix. For integer $n\ge1$, the integral for $I_n(r)/r^n$, together with the derivative recurrence, gives
$$
I_{n+1}(r)/I_n(r)=E_{n,r}t\in(0,1).
$$
Thus $k_d(r)\le I_2(r)/I_1(r)$ for $d\ge2$.

The comparison with $g(r)=r/(1+r)$ is valid. If $A=I_2/I_1$ first met $g$, the differential equation would give
$$
A'(r)-g'(r)
=-\frac{r+3}{(1+r)^2}<0
$$
at that first equality, whereas $A(r)\sim r/4<g(r)$ near zero. Hence $A<g$ for positive $r$, with the zero-field case treated by continuity. The uniform $q=6\beta/(1+6\beta)$ follows.

The S3 cap argument gives
$$
\|f_r\|_2^2\le\|f_r\|_\infty
\le 6\pi\sqrt e\,(1+r)^{3/2}.
$$
For the product holonomy density, absolute Peter–Weyl inversion is bounded by
$$
\sum_{d\ge2}d^2\prod_{i=1}^Lk_d(r_i).
$$
Use $q$ for $L-2$ factors and Cauchy–Schwarz for two factors:
$$
\sum_{d\ge2}d^2 k_d(r_1)k_d(r_2)
\le
\Big(\sum_{d\ge2}d^2k_d(r_1)^2\Big)^{1/2}
\Big(\sum_{d\ge2}d^2k_d(r_2)^2\Big)^{1/2}.
$$
Parseval identifies the full sums with $\|f_{r_i}\|_2^2$. Arbitrary staple directions contribute only unitary matrices and do not change this estimate. This proves the displayed epsilon in R1, including its power $L-2$. It also justifies absolute convergence; no unsupported pointwise Fourier inversion is being used.

### 1.3 Neighboring lines need not be independent

For each line separately, the conditional holonomy density bounds are uniform when **all other fine links** are fixed. Conditioning on only other holonomies and the exterior is a mixture of these full conditionals, so it preserves the same bounds. Chain disintegration over the line holonomies then yields the product lower and upper density bounds. This is valid although neighboring lines share plaquettes.

The positive mixture over twist bits can be retained as part of the conditioned data or marginalized afterward. Both are legal because the comparison constants are uniform in those bits.

For stationary paths, the original Wilson representation must be restored through finite periodic paths and then the fixed-geometry Perron limit, as the draft states. Applying the six-staple formula directly to a two-slice density containing an unexpanded Perron factor would not be justified; the draft does not make that shortcut.

## 2. THM2: convex frame budget and probability constants

For any fixed orthogonal vertex frame, the cycle product of the transformed transports is conjugate to $H_R$, whereas the product of the target transports is $-H_R$. Telescoping products of orthogonal matrices and the trace/Frobenius bound give
$$
2|\operatorname{tr}H_R|
\le2\sum_{e\in\gamma}\|U_e-\tau_eR_e\|_F.
$$
Cauchy–Schwarz then gives
$$
\sum_{e\in\gamma}\|U_e-\tau_eR_e\|_F^2
\ge\frac{(\operatorname{tr}H_R)^2}{L}.
$$

For a convex mixture, with $O_e=\tau_eR_e$, orthogonality is used **before** averaging:
$$
\|M_e-O_e\|_{\rm op}
\ge\frac{4-\operatorname{tr}(O_e^{\mathsf T}M_e)}4
=\frac18E\|U_e-O_e\|_F^2.
$$
Consequently the mixture bound is valid even for frames selected from the full frozen skeleton. It does not replace a holonomy of a mixture by a mixture of holonomies.

Using $\operatorname{tr}H_R=4\operatorname{Re}H_A\operatorname{Re}H_B$ produces the stated $2(\operatorname{Re}H_A)^2(\operatorname{Re}H_B)^2/L$. A good pair therefore contributes at least $1/(8L)$.

The Haar probability
$$
\Pr(|\operatorname{Re}H|\ge1/2)
=\frac23-\frac{\sqrt3}{2\pi}>\frac13
$$
is correct. With epsilon at most one quarter, each event has conditional probability at least one quarter. Successive conditioning, not pair independence, gives at least $1/16$ for a good pair conditional on the other pair data. Thus
$$
E\,2^{-G}\le(31/32)^M,\qquad
\Pr(G<M/32)
\le e^{-(1-\log2)M/32}.
$$
Combining $G\ge M/32$ with $1/(8L)$ gives exactly $\beta M/(256L)$.

The qualification “absolute pointwise frame defect budget” is indispensable. This does not lower-bound the physical twist free energy, the actual kernel imbalance, or the relative entropy of a general nonlinear exchange.

Minor wording only: the draft calls the displayed operator-norm comparison an “exact identity”; its first relation is an inequality and its second relation is the exact identity. The mathematics is correct.

## 3. THM3: actual source-relative raw-subspace screening

The raw observation sigma-field contains all direction-0/1 links $X$ and all straight direction-3 holonomies $H$. It is stable under gauge transformations and the center action. The center action keeps $X$ fixed and flips all $H$, so a center-odd observable $f(X,H)$ has zero product-Haar mean in $H$, for almost every admissible $X$.

Conditioning on all links outside the selected direction-3 lines includes the earlier slice, the raw $X$, and the future/exterior variables. R1 gives
$$
l\le p(H\mid{\cal F})\le u,\qquad
l=(1-\epsilon)^M>0,\quad u=(1+\epsilon)^M.
$$
Subtracting the Haar mean gives
$$
|E(f\mid{\cal F})|^2
\le \frac{D^2}{l}E(|f|^2\mid{\cal F}).
$$
Conditional Jensen back to the earlier slice and integration under the **stationary** law then yield
$$
\|Pf\|_{L^2(\pi)}\le D\,l^{-1/2}\|f\|_{L^2(\pi)}.
$$

This proof does not require $f$ to be bounded; the lower density comparison transfers its conditional actual $L^2$ integrability to Haar. Equivariant versions can be chosen because the actual finite-dimensional density is positive.

The conditional projection $Q_Y$ is an orthogonal projection and commutes with the center action, since its sigma-field is equivariant and $\pi$ is center invariant. Self-adjointness therefore gives the adjoint norm bound **on the odd subspace**. For $Pf=\lambda f$, $\lambda>0$, the stated visibility estimate follows.

Two limitations should remain explicit in any quotation:

- Epsilon must be below one so that $l>0$.
- The bound is not an unrestricted norm bound on all of $L^2(\pi)$; constants would contradict such a reading. It is the odd-subspace norm bound stated in the draft.

The finite-periodic-to-stationary restoration in R1 is needed here. An arbitrary externally tilted or blocked measure is not covered.

## 4. R4: complete forest chart and the positive-measure counterexample

With
$$
g_{x,z}=U_{x,0;3}\cdots U_{x,z-1;3},\qquad g_{x,0}=I,
$$
the convention $U'_{xy}=g_xU_{xy}g_y^{-1}$ makes each nonwrap longitudinal link $I$ and the wrap link $H_x$. The dressed transverse variables are exactly those displayed in the draft. The change from open-chain links to the partial products is triangular Haar-preserving; conditional left/right translations of the transverse links also preserve Haar. Residual basepoint gauge freedom is correctly retained.

The two-chain counterexample is valid. Choose $A=(3/5,4/5,0,0)$ in quaternion coordinates. One chain changes from $(I,I)$ to $(A,A^{-1})$, the other remains $(I,I)$, and all raw transverse links remain $I$. Raw $X$ and every chain holonomy $H$ agree. The indicated detour loop has half-trace $1$ in the first configuration and $3/5$ in the second, and crosses the direction-3 center cut once. It is therefore a genuine gauge-invariant center-odd observable.

For clarity, the positive-measure extension can be made fully explicit. Use the exact coordinates
$$
(\text{raw }X,\ H,\ \text{open-chain increments})
$$
on the original link space. They have a product-Haar reference with the actual density strictly positive. At the common retained value $Y_0=(X=I,H=I)$, the detour observable takes two separated values at two increment choices. Continuity supplies a common neighborhood of $Y_0$ and two increment neighborhoods on which these values remain separated. Strictly positive density assigns both neighborhoods positive conditional mass. Thus the conditional variance of the detour observable given raw $Y$ is positive on a set of positive retained measure. The obstruction is not confined to isolated zero-measure configurations.

Conditioning on dressed $X'$ would fix functions of the eliminated increments, so it is not the conditioning allowed by THM1. The draft's distinction is correct.

## Integration recommendation

These R1–R4 results can be merged alongside the WS packet and CM01 without contradiction:

- R1 complements WS2 by controlling complete bare straight-line holonomy densities with all representations.
- R2 and CM01 independently obstruct different microscopic absolute frame certificate families.
- R3 gives a genuine actual-law fast observation subspace.
- R4 prevents mistaking that subspace for the full odd physical Hilbert space.
- WS3 still controls the separate source-budget and sewn-normalization dangers.

Retain the exact qualifiers above. No added physical mass-gap or weak-coupling completeness claim is warranted.

# R1 — Periodic tree coordinates remove the extensive logarithmic energy loss

**Status:** finite-volume theorem for the original, source-free, isotropic
SU(2) Wilson measure, including a fixed positive mixture of twist sectors
whose untwisted prior is positive. No reflection positivity is used.
The improvement is uniform on refinement paths with `log(beta)/V` bounded;
it is not a fixed-volume asymptotic expansion or a mass-gap theorem.

## 1. Original law and normalization

Let the rectangular periodic lattice have dimension `d>=2`, periods
`N_mu>=4`, volume `V=prod N_mu`, `dV` positive links and
`P=d(d-1)V/2` plaquettes. For a fixed central closed cocycle `eta_kappa`, put

\[
 \delta_p(U,\kappa)=1-\tfrac12\operatorname{Tr}(\eta_{\kappa,p}U_p),
 \qquad \Delta_\kappa=\sum_p\delta_p,\qquad
 z_\beta=\sum_\kappa\pi_\kappa\int e^{-\beta\Delta_\kappa}\,dU.
\]

Haar measure is normalized. The prior `pi` is fixed as beta varies,
`sum pi=1`, and `pi_0>0`. All probabilities below use the normalized
*same* pooled law. No source is inserted. In particular a tilted,
label-dependent or beta-dependent prior is not silently covered.

## 2. Exact selected-plaquette integral on a periodic lattice

After maximal-tree gauge fixing there are

\[
 n=(d-1)V+1
\]

independent Haar link coordinates. There is a set of original plaquettes
of size

\[
 m=(d-1)(V-1)=n-d
\]

whose deficit partition function is exactly `f(beta)^m`, where

\[
 f(t)=\int_{SU(2)}e^{-t(1-\frac12\operatorname{Tr}U)}dU
      =e^{-t}\frac{2I_1(t)}t.
\]

Here is the constructive induction, including the closing periodic faces.
Write a vertex as `(t,x)`, where the spatial torus has volume `V_s`.
The gauge tree contains every temporal link from `t` to `t+1` for
`0<=t<N_0-1`, together with a recursively chosen spanning tree in the
base slice `t=0`. All its links are set to the identity. The remaining
temporal links are `H_x=U_0(N_0-1,x)`.

Select:

1. every temporal plaquette `p_(0,j)(t,x)` for `0<=t<N_0-1`;
2. the closing temporal plaquette `p_(0,j)(N_0-1,x)` for each spatial
   edge `(x,j)` of the base-slice spanning tree;
3. the recursively selected plaquettes wholly in the base slice.

Their number is

\[
 (d-1)(N_0-1)V_s+(V_s-1)+(d-2)(V_s-1)
 =(d-1)(V-1).
\]

**Integration order matters.** First integrate the `H_x` variables from
leaves to root in the spatial tree. Each closing face has the form
`eta H_x U_j(0,x) H_(x+j)^(-1) U_j(N_0-1,x)^(-1)`. The remaining leaf
holonomy appears in only its one remaining tree face. Conditional on
every other coordinate, left/right multiplication and inversion preserve
Haar measure, so this integral is exactly `f(t)`. The root holonomy is
free. After the closing faces have disappeared, integrate each open
temporal chain of spatial links from `t=N_0-1` down to `1`, extracting
one factor `f(t)` per temporal face. Finally recurse in the base slice.
The induction starts in dimension one, with no selected plaquette and
one free periodic holonomy. It leaves exactly `d` free Haar variables.

Multiplication by each prescribed central sign preserves Haar measure.
Thus the statement holds in *every* twist sector, before the prior sum.
The original unselected faces have merely been dropped for an upper
bound, not integrated away or declared independent under the actual law.

## 3. Matched upper and lower partition bounds

With `x=1-Re U`, the normalized SU(2) trace density gives

\[
 f(t)=\frac2\pi\int_0^2\sqrt{x(2-x)}e^{-tx}\,dx
 \le C t^{-3/2},\qquad C=\sqrt{2/\pi},\quad t>0.
\]

Since every dropped deficit is nonnegative,

\[
 z_t\le f(t)^m\le C^m t^{-3m/2}.\tag{R1.1}
\]

For a lower bound use only the untwisted sector. Restrict all `n`
gauge-fixed links to geodesic distance `r=beta^(-1/2)<=1` from the
identity. The triangle inequality in SU(2) gives every face angle at
most `4r`, hence `delta_p<=8r^2`. A normalized Haar cap has mass

\[
 \frac2\pi\int_0^r\sin^2\theta\,d\theta
 \ge c r^3,\qquad c=\frac8{3\pi^3},
\]

using `sin theta >= 2 theta/pi` on `[0,1]`. Therefore, for `beta>=1`,

\[
 z_\beta\ge \pi_0 c^n\beta^{-3n/2}e^{-8P}.\tag{R1.2}
\]

The lower bound is deliberately coarse; matching the extensive power,
not optimizing its constants, is the useful point. Unlike discarding
all periodic faces, the selected closing tree loses only `d` powers.

## 4. The original mean energy

`F(beta)=log z_beta` is convex and `-F'(beta)=E_beta Delta`. Its tangent
inequality at beta yields

\[
 \beta\,E_\beta\Delta
 \le2[\log z_{\beta/2}-\log z_\beta]
 \le 3d\log\beta+m\log(16/\pi)-2n\log c+16P-2\log\pi_0.
 \tag{R1.3}
\]

The coefficient `3d` follows from `n-m=d`; no thermodynamic limit was
taken in this calculation. Define the right side divided by `beta V`
as `epsilon_(beta,V)`. Translation invariance within each plaquette
orientation gives

\[
 E_\beta\delta_p\le\epsilon_{\beta,V}.\tag{R1.4}
\]

Indeed translation of a fixed twist representative is cohomologous to
it, and a center-link Haar change of variables translates the corrected
plaquettes. Summing its `V` translates uses only part of the total
nonnegative energy. **Division by `P`, instead of `V`, would additionally
require equality between orientations; that is not assumed.**

In dimension four the explicit bound is

\[
 \epsilon_{\beta,V}
 =\frac{C_0}{\beta}
 +\frac{12\log\beta+C_1-2\log\pi_0}{V\beta},
\quad
 C_0=96+3\log(16/\pi)-6\log c,
\quad C_1=-3\log(16/\pi)-2\log c.
\tag{R1.5}
\]

In particular `E delta_p=O(1/beta)` when `log(beta)=O(V)` and
`-log(pi_0)=O(V)` (automatic for a fixed positive prior), including
fixed physical volume with `V` proportional to `a^(-4)` and
`beta=O(log(1/a))`. This is a source-free statement for the actual law,
not for every frozen exterior and not automatically for intermediate
anisotropic defect parameters.

## 5. Gram and actual-route consequences

For an isotropic private six-staple star, with unit quaternions `v_i`
and the original unit link `u`, let `D=sum_(i<j)(1-v_i.v_j)` and
`Q=beta D/6`. Pointwise,

\[
 D\le6\sum_{i=1}^6(1-u\cdot v_i),
\qquad
 6\sum_i(1-u\cdot v_i)-D
 =\tfrac12|\sum_i v_i-6u|^2.
\]

The right-hand summands are the six actual corrected face deficits.
Hence, under either the original law or its exact private-link marginal,

\[
 ED\le36\epsilon_{\beta,V},\qquad
 EQ\le6\beta\epsilon_{\beta,V},\qquad
 ER\le\frac{144}{5}\epsilon_{\beta,V}.
\tag{R1.6}
\]

The last estimate uses the separately proved sharp deterministic
`R<=4D/5` from the preserved concurrent ETD28 packet. For `L=6beta`,
`h<L/2` implies `Q>3L/8`, so its actual probability is at most
`(8/3)epsilon_(beta,V)`. A first moment alone gives no uniform second
moment or exponentially small tail; those require a separate argument.

The exact actual-edge-marginal construction in ETD29 may now substitute
`epsilon_(beta,V)` for its inherited `C_beta/beta` in **energy-only**
route estimates. A negative loop of `L` legs of length `w` spends at
least `2/(Lw)` energy per transverse column, while all its edge
marginals are original Wilson marginals. Markov's inequality therefore
gives the conservative bound

\[
 E_{out}P_{neg}\le\min\{1,\tfrac12(Lw)^2\epsilon_{\beta,V}\}.
\tag{R1.7}
\]

Thus fixed-`L` negative-route probability vanishes for `w=o(sqrt(beta))`
on the stated refinement paths. Similarly ETD29's elementary holonomy
estimate gives `E kappa <= 16 epsilon_(beta,V)` for two microscopic
anchors and `E kappa <=4 pi^2 A^2 epsilon_(beta,V)` for disk anchors of
area at most `A`. These are no-go scales for those estimators, not lower
bounds on the physical bias. No inherited joint chessboard tail is
invoked by this replacement.

## 6. Primary retrieval and novelty boundary

Before completing the return, SciSpace retrieved Chatterjee,
*The leading term of the Yang–Mills free energy*,
[arXiv:1602.01222v6](https://arxiv.org/pdf/1602.01222), and Faria da Veiga–
O'Carroll, *On Yang–Mills Stability Bounds and Plaquette Field Generating
Function*, [arXiv:2205.07376v2](https://arxiv.org/pdf/2205.07376).
The primary texts were opened, including the first paper's axial tree
and the second paper's Section VI.2 periodic upper/lower comparison.
The latter drops periodic faces for its upper bound; the present
recursive closing-tree integral retains enough of them to leave only
`d` unpaired group variables. The general free-energy/stability strategy
is established literature. Our return is this explicit finite periodic
twist-compatible estimate and its use at the current Gram/route gate;
no broad priority claim is made.

Scoped same-team review by `gram_audit` checked the elimination order,
counts, scalar bound and convexity constants; it required the corrected
orientation-safe denominator `V`. Numerical and combinatorial checks
are supplementary evidence, not the proof or an external-model review.

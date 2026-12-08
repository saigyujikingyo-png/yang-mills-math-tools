# AT — matched Wilson normalization, action moments, and the short-route scale

2026-12-08. Base: `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`.
Five linked research returns, AT1–AT5; see `TRIGGERS.md` and `EVENTS.json`.
Finite proofs are **PROVED-DRAFT**. Statements using corrected-field reflection
positivity remain **CONDITIONAL on ETD11-R1a and its closed-cell extension**.
Neither that input nor a physical mass gap is independently certified here.

## Contract and notation

Let the lattice be a rectangular four-torus with periods at least four,
volume (V), and (6V) unoriented plaquettes. Write

\[
 d_p=1-W_p\in[0,2],\qquad \mathcal A=\sum_p d_p,\qquad
 Z(\beta)=\sum_h p_h\int e^{-\beta\mathcal A(U,h)}\,dU.
\]

All Haar measures are probability measures. The corrected (W_p) contains
the original central label. The prior is independent of beta and has zero-label
mass (p_0>0); it is not the posterior label mass. The partition and energy
results allow arbitrary such priors. Translation statements use the usual
coordinate-stack representatives and their center-cochain relocation. The
chessboard results additionally require the inherited uniform coordinate-subgroup
prior and admissible dyadic/even-block geometry of ETD11. Arbitrary positive
sources, fixed nonzero twists, and frozen exteriors are not substituted into that
reflection-positive law.

For posterior loops use exactly the ETD29 original common experiment, including
the actual exterior, global-projective endpoints, middle caps, and all labels.
Every individual full leg has the true common corrected-plaquette marginal after
outer averaging. No joint independence of legs or plaquettes is assumed.

## AT1. Unequal thresholds and excess-action moments

The trigger was the loss of the total path action when a negative loop is replaced
by one bad plaquette per column. Biskup's Theorem 5.8 permits different closed-block
functions; the input does not restrict all deficit thresholds to be identical.

Assign a specified set (S) of distinct plaquettes to their lower-base unit
four-cells, and let (b(S)) be the number of occupied cells. Under the inherited
corrected-field chessboard theorem, the ETD11 cap argument extends to

\[
 \Pr(d_p\ge t_p\text{ for all }p\in S)
 \le \min\left(1,
 \exp\left\{C_\beta b(S)-\frac\beta4\sum_{p\in S}t_p\right\}\right),
 \quad t_p\in[0,2],                                      \tag{AT1.1}
\]

with the inherited conservative (C_\beta=48+4\log(6\pi)+6\log\beta+\log64).
To see the only change in the proof, disseminate the event in one occupied
cell. The sum of all threshold constraints is (V\sum t_p). A physical face
occurs in at most four closed cells, so the constraints imply

\[
 \mathcal A\ge (V/4)\sum t_p.
\]

The cap lower partition bound and the (V)-th chessboard root give that cell's
factor. Multiply the factors over occupied cells. Overlaps do not require
independence, and unequal thresholds do not change the incidence bound.

Put (d_0=4C_\beta/\beta), (X_p=(d_p-d_0)_+). Since (b(S)\le |S|),
for every subset and nonnegative (x_p),

\[
 \Pr(X_p>x_p\text{ for all }p\in S)
 \le e^{-\beta\sum x_p/4}.
\]

Expand (e^{\theta X}=1+\int_0^X\theta e^{\theta t}dt), then use Tonelli on
the product expansion. This proves, for (0\le\theta<\beta/4),

\[
 \mathbb E e^{\theta\sum_{p\in S}X_p}
 \le(1-4\theta/\beta)^{-|S|},\qquad
 \mathbb E e^{\theta\sum_{p\in S}d_p}
 \le e^{\theta |S|d_0}(1-4\theta/\beta)^{-|S|}.             \tag{AT1.2}
\]

These are moment bounds, not stochastic independence or a coupling to independent
plaquettes. Their (d_0=O(\log\beta/\beta)) still imposes the previous short-route
scale. That identifies the next obstruction: the trivial partition upper bound
used by the cap argument loses a common Gaussian power of beta.

## AT2. Matched finite-period partition bounds and (O(1/\beta)) mean energy

The mechanism distilled from Faria da Veiga–O'Carroll, 2205.07376v2, is successive
Haar integration after deleting nonnegative plaquette actions, matched to a gauge
fixed lower bound. We give a separate elementary SU(2), rectangular-periodic,
label-pooled proof. The paper's traced imaginary plaquette field is identically
zero in SU(2); its field theorem is not used as a nonzero SU(2) observable or as
a mass-gap input. Finite-period boundary powers are retained.

Choose a direction of largest period (N=\max_i N_i), and set

\[
 n_-=3V(1-N^{-1}),\qquad n_+=3V+1,\qquad c_U=\sqrt{2/\pi}.
\]

### Theorem AT2.1

For beta at least one,

\[
 p_0 e^{-48V}(6\pi)^{-n_+}\beta^{-3n_+/2}
 \le Z(\beta)\le z(\beta)^{n_-}
 \le c_U^{n_-}\beta^{-3n_-/2},                            \tag{AT2.1}
\]

where (z(\beta)=e^{-\beta}2I_1(\beta)/\beta).

**Upper proof.** Call the chosen direction temporal. Gauge fix its non-wrapping
links to identity; they form a forest, so probability Haar has no determinant
factor. Retain only temporal-transverse plaquettes between consecutive slices
(t,t+1), (0\le t<N-1). Drop every other nonnegative deficit from the exponent.
For every positive transverse link location there is now a chain of (N)
independent transverse link variables, with (N-1) nearest-neighbor factors.
Starting at the top, each Haar integral gives precisely (z(\beta)), even when
the corrected face contains a fixed central minus sign. There are (3V/N) chains,
hence (n_-) factors. All unretained variables integrate to one. The bound is
uniform in every original label, so averaging the original priors preserves it.

For the last inequality let (x=1-\operatorname{Re}U\). Its SU(2) Haar density is
((2/\pi)\sqrt{x(2-x)}\) on ([0,2]). Thus

\[
 z(\beta)\le(2\sqrt2/\pi)\int_0^\infty e^{-\beta x}\sqrt{x}\,dx
 =c_U\beta^{-3/2}.
\]

**Lower proof.** Retain only the zero-label term of the original prior and gauge
fix a maximal tree of (V-1) links. Exactly (4V-(V-1)=n_+) links remain. Restrict
each of them to the SU(2) geodesic cap of radius (\beta^{-1/2}\) about identity.
Its Haar mass is at least (\beta^{-3/2}/(6\pi)), using (sin t\ge t/2) for
(0\le t\le1). Every plaquette is a product of at most four such links or their
inverses; the geodesic triangle inequality gives (d_p\le8/\beta). There are
(6V) faces. This proves the lower bound. No reflection positivity is used. QED.

For (0<u<1), define the explicit finite-size constant

\[
\begin{aligned}
 F_\beta(u)={}&48+\frac{n_+}{V}\log(6\pi)+\frac{n_-}{V}\log c_U
 +\frac{3(n_+-n_-)}{2V}\log\beta\\
 &-\frac{3n_-}{2V}\log(1-u)+\frac1V\log(1/p_0).
\end{aligned}                                                   \tag{AT2.2}
\]

The upper bound for (z) holds also for positive beta below one, so AT2.1 implies

\[
 \frac1V\log\frac{Z((1-u)\beta)}{Z(\beta)}\le F_\beta(u).
                                                               \tag{AT2.3}
\]

Convexity of (\log Z), with derivative (-\mathbb E_\beta\mathcal A), yields

\[
 \frac{\beta}{2}\mathbb E_\beta\mathcal A
 \le\log Z(\beta/2)-\log Z(\beta).
\]

Consequently, setting (C_*=2F_\beta(1/2)),

\[
 \mathbb E_\beta\mathcal A\le VC_*/\beta,
 \qquad \mathbb E_\beta d_p\le C_*/\beta.                  \tag{AT2.4}
\]

For the second bound, corrected translation covariance makes the (V) faces of
each orientation equiprobable. Their total deficit is at most (\mathcal A).
No rotational symmetry of the chosen twist subgroup is required. In particular,
under the stipulated fixed-physical-volume logarithmic tuning,

\[
 \frac{\log\beta}{N}\longrightarrow0,\qquad
 \frac{\log(1/p_0)}V=O(1),\qquad C_*=O(1),
\]

so the previous logarithmic mean-energy loss is removed. The estimate is not
uniform in beta at a fixed lattice with (N) held fixed; its explicit surface
term is indispensable. Nor is it a finite-coupling continuum construction.

For the actual integrated isotropic checkerboard response, the existing sharp
(R_e\le4D_e/5) and (D_e\le6\sum_{p\ni e}d_p) give

\[
 \mathbb E R_e\le\frac{144}{5}\frac{C_*}{\beta}.            \tag{AT2.5}
\]

This is an upper-corner common-law estimate. It is not extended to all defect
couplings or to arbitrary frozen boundary conditions.

## AT3. Uniform action moments and an extended actual route obstruction

### Theorem AT3.1 — paid conditional reflection-positive extension

Assume the ETD11 corrected-field closed-cell chessboard theorem. For every
specified set (S) of distinct faces and (0<u<1),

\[
 \boxed{\mathbb E_\beta
   e^{(u\beta/4)\sum_{p\in S}d_p}
 \le e^{b(S)F_\beta(u)}.}                                 \tag{AT3.1}
\]

**Proof.** For each occupied cell take the exponential of the sum of its assigned
deficits, with coefficient (t=u\beta/4). In any one disseminated product every
physical face occurs at most four times. Its full extra exponent is at most
(4t\mathcal A=u\beta\mathcal A). The disseminated expectation is thus bounded
by the actual same-prior ratio (Z((1-u)\beta)/Z(\beta)). Its (V)-th root is at
most (e^{F_\beta(u)}). Multiply over the (b(S)) occupied cells. This keeps the
original positive measure throughout. In particular it is not the fixed-(r)
correlation estimate of the literature with (r) silently allowed to grow. QED.

For orientation-specific or unequal thresholds this also gives

\[
 \Pr(d_p\ge t_p\ \forall p\in S)
 \le\min\{1,\exp[b(S)F_\beta(u)-(u\beta/4)\sum t_p]\}.
                                                               \tag{AT3.2}
\]

The new cost per occupied cell is bounded along refinement. Independent auditing
of ETD11's corrected-label RP/gluing remains a required input; the new forest
normalization does not certify it.

### Theorem AT3.2 — whole-path posterior bound

Take (L) even alternating actual band legs, each of length (w), using the same
fixed exterior transport, with (M=N_0N_1) transverse columns. Require that every
leg has the actual source-free marginal after outer averaging, as proved for
(L=4) in ETD29. A negative sewn center loop forces

\[
 \sum_{\ell=1}^L E_\ell\ge\frac{2M}{Lw},
 \qquad E_\ell=\sum_{\text{longitudinal faces of leg }\ell}d_p.
\]

Each leg has (Mw) distinct longitudinal faces, hence (b(S)\le Mw). Generalized
Holder, which is valid for arbitrarily dependent legs, gives

\[
 \mathbb E\exp\left\{\frac{u\beta}{4L}\sum_\ell E_\ell\right\}
 \le\prod_{\ell=1}^L
 \left(\mathbb E e^{(u\beta/4) E_\ell}\right)^{1/L}
 \le e^{MwF_\beta(u)}.
\]

Exponential Markov therefore proves

\[
 \boxed{\mathbb E_{\rm out}P_{\rm neg}
 \le\min\left(1,
 \exp\left[-M\left\{\frac{u\beta}{2L^2w}-F_\beta(u)w\right\}\right]\right).}
                                                               \tag{AT3.3}
\]

There is no union over possible witness positions, no independent plaquette
assumption and no product law for the posterior legs. Set (u=1/2,L=4). If

\[
 w^2\le\frac{\beta}{128F_\beta(1/2)},
\]

then

\[
 \boxed{\mathbb E_{\rm out}p_{\rm fr}
 \le e^{-\beta M/(128w)}.}                                \tag{AT3.4}
\]

Thus a sufficiently small fixed multiple of (\sqrt\beta) is now excluded for
accumulating the original four-route loss, compared with the previous sufficient
(\sqrt{\beta/\log\beta}) window. For any deterministic collection of at most
(N_3) such bands, (\mathbb E\sum_i\delta_i\le2\sum_i\mathbb E p_{{\rm fr},i}
\to0) on the stipulated refinement. This says nothing adverse about the intended
(w\asymp\beta\log M) bands, which lie outside the bound.

The no-RP consequence of AT2.4 is separately valid:

\[
 \mathbb E_{\rm out}P_{\rm neg}\le
 \min\{1,C_*(Lw)^2/(2\beta)\}.
\]

It proves small mean loss for (w=o(\sqrt\beta)), but cannot pay the growing band
count. These two evidence levels must not be merged.

**Entropy consequence, not an additional ETD cycle.** Let (A=\beta M/(128w)).
ETD30's binary data-processing argument and AT3.4 give, for any exactly
parity-reversing transport that fixes the projected endpoints and first route,

\[
 \mathbb E\,\mathrm{KL}\ge K(1-\bar\delta),\qquad
 K(t)=t\log\frac{1+t}{1-t},\qquad \bar\delta\le2e^{-A}.
\]

For (A\to\infty), the lower bound is (A-o(1)). The actual amplitude-conditioned
mincut of ETD30 also satisfies, for (0<\theta<1/2),

\[
 \Pr(C_*^{\rm cut}\le\theta A)\le2e^{-(1-2\theta)A}.
\]

This extends the earlier fixed-endpoint entropy obstruction; moving projected
endpoints or a signed cancellation across quotient points is not covered.

## AT4. Action moments alone still fail to determine the signed channel

This return tests the logical strength of AT3, not the truth of the Wilson
distribution. Take two projected points on each side, uniform marginals, and
(q(x,y)=1). Put (a\in(0,1)). Compare the two strictly positive lifted channels
whose odd coefficients are

\[
 \xi_{\rm coh}=a\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
 \xi_{\rm fr}=a\begin{pmatrix}1&-1\\1&1\end{pmatrix}.
\]

The signed lift kernel is (1+\epsilon\epsilon'\xi(x,y)>0). It has the same
true projected pair law (q\,d\pi_Xd\pi_Y) in both cases. With kernels interpreted
relative to uniform probability marginals,

\[
 D=1,\quad B_{\rm coh}=a^2\begin{pmatrix}1&1\\1&1\end{pmatrix},
 \quad B_{\rm fr}=a^2\begin{pmatrix}1&0\\0&1\end{pmatrix},
\]

and hence

\[
\begin{array}{c|cc}
 &\mathrm{coh}&\mathrm{fr}\\\hline
 \delta&1-a^2&1-a^2/2\\
 p_{\rm fr}&(1-a^4)/2&1/2-a^4/4\\
 \|T\|^2&a^2&a^2/2
\end{array}                                                   \tag{AT4.1}
\]

Both experiments have the exact four-edge posterior normalization of ETD29.
Choose endpoint quaternion angles (x_0=0,x_1=\pi/2,y_0=\pi/4,y_1=3\pi/4)
on a common great circle. For either relative sign every leg can use the shortest
great-circle path to the specified lift; its total angle is at most (3\pi/4).
Divide that path into (w) equal increments and repeat it across every column.
All transverse deficits vanish, and all longitudinal deficits obey

\[
 d_p\le d_{\max}=1-\cos(3\pi/(4w))\le9\pi^2/(32w^2).
\]

For (w\ge\sqrt\beta), every specified face set, every (0<u<1), satisfies

\[
 (u\beta/4)\sum_{p\in S}d_p
 \le (3u\beta/2)d_{\max} b(S)
 \le (27\pi^2/64)b(S)<48b(S)\le F_\beta(u)b(S).
\]

Thus **both** experiments obey the entire AT3 exponential-moment envelope, yet
as (a\uparrow1) one loses no parity and the other has a fixed nonzero loss.
The construction lies in a common U(1) subgroup, so the phenomenon is not a
non-Abelian confinement diagnostic. It isolates signed circulation, rather than
the size of positive action moments, as information still missing from that
envelope.

This is an exact finite posterior/kinematic counterexample. The prescribed
path laws are not the full continuous Wilson Gibbs law and are not advertised as
such. It does not refute a stronger Wilson-specific dynamical theorem. Its only
claim is that the stated moments, endpoint geometry and marginal algebra do not
logically imply that theorem without an additional input.

## AT5. Explicit normalization price for physical finite-representation sources

The previous probability bounds cannot be transferred to a normalized source
by citing positivity. Here is a class where the full price can be paid.

Let (F) be a nonzero finite Peter–Weyl polynomial on a specified set of (n)
original links (S_0), independent of the target label. Each edge's representation
support is contained in a finite set \(\mathcal J_e\); set

\[
 \mathcal D=\prod_{e\in S_0}\sum_{j\in\mathcal J_e}(2j+1)^2,
 \qquad P(S_0)=\#\{p:p\text{ touches }S_0\}\le6n.
\]

The source is (g=|F|^2). For the posterior application all these links must lie
in the retained exterior of both strips, with the actual source invariances of
ETD29; then the conditional band experiment is unchanged and only its outer
weight is tilted. Gauge-invariant Wilson-loop polynomials are included when their
supports meet this condition. No arbitrary dense source extension is asserted.

### Theorem AT5.1

For any event or observable (0\le Y\le1) on the original experiment, with
exactly the same source-independent conditional augmentation,

\[
 \mathbb E_gY\le\mathcal D e^{2\beta P(S_0)}\mathbb EY.
                                                               \tag{AT5.1}
\]

**Proof.** In the full finite representation space the normalized matrix
coefficients form a Haar orthonormal basis. The diagonal of its reproducing
kernel is the constant (\mathcal D), so Cauchy–Schwarz gives the sharp elementary
Nikolskii bound

\[
 \|F\|_\infty^2\le\mathcal D\|F\|_{L^2(dU_{S_0})}^2.
\]

Condition on all other links and all labels under the **actual** common Wilson
law. The variable part of the action is a sum of (P(S_0)) deficits in ([0,2]).
Its normalized conditional density relative to product Haar is at least
(e^{-2\beta P(S_0)}). Therefore

\[
 \mathbb E|F|^2\ge e^{-2\beta P(S_0)}\|F\|_{L^2(dU_{S_0})}^2,
 \qquad \frac{|F|^2}{\mathbb E|F|^2}\le
 \mathcal D e^{2\beta P(S_0)}.
\]

Multiplying by (Y) proves the claim, including the actual source denominator.
No rare-class normalization occurs. QED.

In the AT3.4 regime this gives

\[
 \mathbb E_g p_{\rm fr}\le
 \min\{1,\exp[\log\mathcal D+2\beta P(S_0)-\beta M/(128w)]\}.
                                                               \tag{AT5.2}
\]

For a simple fundamental Wilson loop with (n) distinct exterior links, one may
take \(\mathcal D=4^n\). A finite union of fixed-physical-length lattice loops
has (n=O(a^{-1})); meanwhile (M\asymp a^{-2}) and (w=O(\sqrt\beta)), so the
source price is asymptotically dominated by (\beta M/w) on the stipulated
logarithmic coupling path. The same holds for fixed link degree and
(n=o(M/w)), after paying its dimension factor. A general growing-volume source,
arbitrary representation tail, or a private-strip source does not follow.

This source result extends an obstruction to a specified physical insertion
class. It proves neither decay of all such correlations nor a complete physical
spectral gap.

## Consequences for the main gate

1. The upper-corner isotropic mean Gram response now has an (O(1/\beta)) bound
   along refinement, with its finite-period correction shown explicitly.
2. Conditional on inherited corrected-field RP, whole-path action moments rule
   out accumulating the original four-route reserve on (w\le c\sqrt\beta)
   bands, including normalized exterior finite-representation sources with a
   paid support cost.
3. Positive action bounds alone cannot decide the sign on longer bands. The
   actual signed cycle/row profile developed in the parallel row stream is a
   necessary additional type of information; its occupation is not established
   by this ultraviolet estimate.
4. The physical target remains the large, fixed-physical-size actual signed
   contraction, complete source/spectrum matching and continuum/volume limits.
   All of those dynamical conclusions remain **OPEN**.

See `SOURCES.md` for exact primary reading scope and `checks.log` for executed
finite and continuous diagnostics. No Lean, interval enclosure, full interacting
Wilson Gibbs sampling or external model review is claimed.

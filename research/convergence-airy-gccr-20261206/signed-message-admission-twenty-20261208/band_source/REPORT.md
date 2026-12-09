# BS1–BS5 — Full-band source admission with the correct physical time

2026-12-08. Base `afbccabc773be13c5164844eda5b67dc888bc015`.
Status: **PROVED-DRAFT**, with the assumptions below. Five linked research
returns; checks/review and reused identities count zero. This document does
not prove physical-scale contraction or a continuum mass gap.

## Frozen contract

Finite four-dimensional periodic pure SU(2) Wilson, all periods at least four,
probability Haar, canonical central two-cocycles `t_ij` supported on faces
`x_i=N_i-1,x_j=N_j-1`. The original source-free common law has target
`s=(-1)^m`, `m=t23`, equal target prior at each fixed other-label choice and
its stated original other-label prior. Write
`delta_p=1-(-1)^{t(h)_p} ReTr U_p/2`. Where a probability conclusion is used,
assume the actual common-law estimate `E delta_p <= C_E/beta`, e.g. the
no-RP ETD30B energy theorem in its stated prior/geometry. No bound is
asserted under arbitrary source tilts or fixed exteriors.

**Physical time matters:** target `t23` is a temporal twist only when time is
2 or 3. We choose **time 2**, spatial axes 0,1,3, and initial slice `x2=0`.
With time 0, the same label is instead a static magnetic background. Neither
orientation is forbidden, but their transfer operators and spectral targets
are different. This distinction is explicit in the incoming ETD33 Gauss
contract and is indispensable here.

## BS1 — A spatial detector for one time choice exposes the orientation error

### Trigger and retrieved mechanism

APO20 SA3's 02-pivot loop was not admitted as an initial-slice source.
Discarding the detector solely for that reason is unjustified: replacing the
pivot direction may repair time support. Read Luescher's original transfer
construction, DESY76/54, equal-time Hilbert space and Proposition 2, and
GKSW `1412.5148v2` section4's flat-center transformations. The returned
construction tests support, Gauss invariance and electric character directly.

Take `x=(0,0,N2-1,N3-1)`, `e=(x,2)`. Let `p_t=(x;2,3)` and
`p_v=(x;1,2)`. The target face has corrected sign s; the pivot has corrected
sign one for **every** other canonical label, since `x1=0 != N1-1`.
Orient their uncorrected three-link staples to e, and put

\[
 G=v_t\cdot v_v=\tfrac12\operatorname{Tr}U_{\partial(p_t+p_v)}.
\tag{BS1.1}
\]

The six-edge boundary has no time-0 links and lies entirely at x0=0.
It is an ordinary vertex-gauge invariant Wilson loop, independent of all
labels, and invariant under every **global flat center cocycle**: its
mod2 current is the boundary of the two-face disk. Thus it is Gauss
invariant and electrically neutral for physical time0. All six links
have degree one and there is no representation tail.

For the original shared link u,

\[
 1-sG=\tfrac12|s v_t-v_v|^2
 \le |s v_t-u|^2+|u-v_v|^2
 =2(\delta_{p_t}+\delta_{p_v}).
\tag{BS1.2}
\]

Consequently `E[sG]>=1-epsilon`, `epsilon=4 C_E/beta`. For the actual
source Gram on span{1,G}, the APO20 bilinear argument gives norm at least
`max(0,1-epsilon)`, and one of the square sources `(1+G)^2,(1-G)^2`
has absolute signed bias at least that value. This is an actual-law
statement with the original common normalizer.

### Orientation conclusion

For time0 this is a legitimate finite-lattice spatial neutral source, so
Gauss/electric neutrality alone does not erase a magnetic-background
record. But m23 then compares **two magnetic-background transfers**.
For the physical temporal-twist interface with time2, the boundary has
two direction-2 links and is **not** supported on an initial spatial slice.
It cannot be imported into ETD33's same initial-source temporal trace.
The different orientation is a mathematical contract change, not a reason
to remove a counterexample by definition. This is not a physical gap no-go.

## BS2 — The actual physical source contract supplies target-even fillings

### Trigger and primary mechanism

Once the time mismatch is repaired, it would be circular to demand an
extra source parity merely to exclude BS1. The question is whether the
actual time2 Gauss/electric contract implies the needed parity. Read
Hatcher, Algebraic Topology chapter3, the duality `delta=partial*` and the
field-coefficient pairing, together with GKSW's flat center character.
The following conclusion is proved directly on the cubical slice.

A finite SU(2) spin-network basis function f on the slice `x2=0` assigns
an irrep j_e to each used spatial link. Let its mod2 current be

\[
 A_f=\sum_e (2j_e\bmod2)e\in C_1(T^3;\mathbb F_2).
\]

A vertex center gauge transformation multiplies f by the parity of its
incident half-integer representations. Gauss invariance therefore forces
`partial A_f=0`. A flat spatial center cocycle a acts by
`(-1)^{<a,A_f>}`. Thus the electric character of f is precisely the
homology class `[A_f] in H_1(T^3;F2)`, in the dual coordinate basis.

Fix **any** electric sector e, including the seven charged sectors, and a
finite spin-network family `f_a` in that sector. Choose one reference
current `A_*` with class e. Then there are spatial two-chains D_a such that

\[
 \partial D_a=A_a+A_*,\qquad
 B_{ab}=D_a+D_b,\qquad
 \partial B_{ab}=A_a+A_b,\qquad
 \boxed{\langle t_{23},B_{ab}\rangle=0}.
\tag{BS2.1}
\]

Existence follows because `A_a+A_*` is homologically zero in the spatial
3-torus. Every face of D_a uses only axes0,1,3, whereas t23 has orientation
23. Hence the pairing is exactly zero, independently of canonical stack
position, field values, coupling, or source coefficients.

This covers charged source blocks by **pair currents**, without pretending
that an individual winding charged source has a filling. Arbitrary finite
sources can first be decomposed into center-character blocks. Off-block
matrix elements vanish in the original Wilson law under the simultaneous
global spatial center change on all slices. The source identity survives
any nonnegative original twist prior because each fixed-twist action has
that symmetry. It does not assume independent links.

If `|D_a|<=r`, the APO20 exact center-current expansion now gives, for
signed matrix elements of this physical source block,

\[
 |F|\ge N_2N_3-|B_{ab}|\ge N_2N_3-2r.
\tag{BS2.2}
\]

Indeed `F+B_ab` is closed and target-odd. Pairing with all N2 N3 translated
target cocycles forces at least one face in each disjoint support. This is
an automatic **admission** result, not a high-beta cancellation bound.
The old exact signed expansion is reused with zero count; the new return
is its derived physical, orientation-aware and charged-block source domain.
No uniform small r is asserted for arbitrary winding-sector families.
For completed L2 source spaces use density for the trace/matrix statements
below, not an unproved common filling-area bound.

## BS3 — Full band integration is compatible with legal initial sources

### Trigger and source read

Star integration and full band erasure need not preserve the same source.
Moreover `E[G|R,s]` can preserve a detector only by becoming label dependent.
Read Luescher–Weisz `hep-lat/0108014v1`, sections3.2–3.3, equations3.6–3.9:
all interior links are integrated, boundary fields retained, and normalized
conditional expectations compose. Apply this to the actual ETD27 seam
geometry rather than a product surrogate.

### A source-compatible full-band layout

Here “full band” means all ETD27-defined internal seam-link variables;
it does not mean every original four-dimensional link in an enlarged geometric
slab. Use physical time2, initial slice `x2=0`. X private bands consist of **all**
internal direction-2 wrap seam links, longitudinal coordinate x3, over the
full transverse x0,x1 section. These are temporal links, so none belongs
to any initial spatial source. Y private bands consist of **all** internal
direction-3 wrap seam links, longitudinal coordinate x2. Choose their
internal slices and both endpoints within the open interval `1,...,N2-2`,
with the original separations from the double seam junction. Hence they
also miss all source links at x2=0. All other original links and faces are
retained as in ETD27; the multiple bands have actual common exterior law.

For an arbitrary initial-slice function f with finite actual squared norm,
not just a bounded-degree one:

* f is measurable in the retained exterior after all internal continuous
  band variables are integrated;
* each X center flip changes only temporal seam links and m, so f is fixed;
* each Y center flip changes direction3 seam links at x2 greater than or
  equal to its upper endpoint and flips m; it never changes x2=0, so f is
  fixed;
* every cross product `conj(f_a) f_b` has the same properties.

Therefore the full-band source kernel is exactly

\[
 K_i^{ab}(R)=\overline{f_a(R)}f_b(R)K_i(R),
\tag{BS3.1}
\]

with the complete original Haar integral K_i. All source factors remain in
the outer **actual** matrix measure. ETD27's orbit identity applies to each
matrix entry, and its weak-reference source bound applies to every
nonnegative square `|sum c_a f_a|^2` with the same scalar error, provided
that inherited weak-band theorem's hypotheses hold. Packing loses only a
fixed number of endpoint slices, so the existing asymptotic band count is
unchanged. No independence of exterior boundaries has been introduced.

Thus one need not force the interior six-edge detector into the physical
initial-source space to use full bands. Conversely, full integration alone
does not prove the remaining boundary operator contracts: it still retains
the entire initial spatial source sigma-field.

### Exact cost when an internal detector is nevertheless retained as a source

This subsection is a reuse/extension of APO20's source-matrix audit, not an
extra event. For **any** erased region I, all its original continuous links
are integrated. Let Q denote the retained configuration without s (other
labels may be retained), and set `v=(1,G)^T`, `|G|<=1`,

\[
 C(Q)=E[vv^*|Q],\quad D(Q)=E[s vv^*|Q],\quad b(Q)=E[s|Q].
\]

These are the genuine normalized matrix messages; the unnormalized
messages are their actual exterior mass times C,D. Their off-diagonal
scalarization defect is `Cov(s,G|Q)`, and

\[
 E\operatorname{Cov}(s,G|Q)
 =E[sG]-E[b(Q)E(G|Q)]\ge 1-\epsilon-E|b(Q)|.
\tag{BS3.2}
\]

Also the optimal label-independent scalar projection `g(Q)=E[G|Q]`
satisfies, by conditional Cauchy–Schwarz,

\[
 E(G-g)^2\ge
 \frac{[1-\epsilon-E|b|]_+^2}{E(1-b^2)}
\tag{BS3.3}
\]

when the denominator is positive. If it vanishes the numerator is zero.
The reason is `|Cov(s,G|Q)|^2 <=(1-b^2)Var(G|Q)` followed by Cauchy–Schwarz
in Q. If scalar class information is erased, an accurate internal source
therefore carries a large residual matrix/variance cost. Taking a conditional
expectation separately in each class changes the same-source protocol;
replacing `E|F|^2` by `|EF|^2` discards exactly a positive variance. This
covers full erasure with actual normalization, but is not evidence that
an arbitrary erased detector survives as an ordinary boundary function.

## BS4 — Physical temporal source matrices are positive, but their worst rows
## require a genuinely physical-time estimate

### Trigger and primary read

Having admitted all initial sources, it is not enough to extrapolate the
scalar twist bias to a source-uniform signed norm. Read Luescher's original
Propositions1–2 and pure-gauge kernel factorization; reconstruct the exact
physical transfer as in ETD33. Its scalar Fourier trace is reused, while
here the **complete source matrix, dense-source extremum, and an actual
fixed-time endpoint obstruction** are proved.

For clarity take other twists zero and target temporal subgroup H=Z2;
static magnetic backgrounds can be kept fixed, and uniform larger temporal
subgroups have the analogous character projections. Let T be the genuine
Wilson transfer on the time2 spatial configuration space, P_G the Gauss
projection, C_3 the global spatial center flip and
`P_+=(1+C_3)/2`, `P_-=(1-C_3)/2`. T is positive, continuous and trace class;
its original Wilson magnetic multiplication, temporal convolution and
Gauss factors are all retained. Set

\[
 k_h(U)=K_{P_G C_3^h T^{N_2}}(U,U),\qquad
 d_\pm(U)=\tfrac12(k_0(U)\pm k_1(U)).
\tag{BS4.1}
\]

Each k_h is strictly positive by the original finite Wilson path integral.
Positivity of `P_G P_± T^{N2}` gives `d_±>=0`, and `d_+>0`. For all initial
sources, normalized common source Gram and signed Gram are exactly

\[
 B_{ab}=\frac{\int\overline f_a f_b\,d_+\,dU}{\int d_+dU},\qquad
 A_{ab}=\frac{\int\overline f_a f_b\,d_-\,dU}{\int d_+dU}.
\tag{BS4.2}
\]

In particular

\[
 \boxed{0\preceq A\preceq B.}
\tag{BS4.3}
\]

There is no negative spectral part in this source-compressed physical
**temporal** class observable. This does not assert that every auxiliary
signed bridge kernel is positive or that its path contributions have no
cancellation. Nonuniform temporal priors or fixed nonzero other temporal
twists need their own positive Fourier projection; (BS4.3) is not asserted
for those cases automatically.

Let `r(U)=d_-(U)/d_+(U)`. The complete neutral gauge-invariant spatial
polynomial source family satisfies

\[
 \boxed{\sup_{0\ne f}\frac{E[s|f|^2]}{E|f|^2}
       =\operatorname*{ess\,sup}_{U}r(U).}
\tag{BS4.4}
\]

The upper bound is multiplication. For the lower bound, r is continuous,
gauge invariant and center even; approximate a continuous bump near a
maximizing orbit by finite Peter–Weyl polynomials, then Haar-average gauge
transformations and finite-average centers. These projections are bounded
and preserve density. The actual positive weight d_+ is continuous on a
compact space, so approximation also holds in its L2 norm. This proves the
claim with finite polynomials of unrestricted degree. It does not identify
a fixed low-degree family or local-vacuum algebra with that full space.

### A strict, actual fixed-geometry obstruction

At initial U=I, impose only that spatial slice, integrate **all** other
original four-dimensional links. Put `V=N0 N1 N2 N3`, `M=N0 N1`,
`A=N2 N3`, `P=6V`, `L=(4N2-3)N0 N1 N3`. In target h=1, each coordinate
23 torus at fixed x0,x1 has initial spatial holonomy P3=I. The ordered
non-Abelian plaquette tiling of its cut-open rectangle has boundary
commutator `[P2,P3]=I`. Thus the ordered product of transported **corrected**
plaquettes is -I. If their principal angles are theta_p, the SU2 geodesic
triangle inequality gives `sum theta_p>=pi`. Since
`1-cos theta>=2 theta^2/pi^2`, Cauchy–Schwarz gives

\[
 \sum_{p\text{ in one 23 torus}}\delta_p\ge 2/A,
 \qquad \sum_p\delta_p\ge2M/A.
\tag{BS4.5}
\]

The M planes have disjoint plaquettes. This is a full-action lower bound,
with all other face deficits nonnegative. In the untwisted class, put all
L free links in the Haar cap of angle `beta^(-1/2)`, beta>=1. Each face
has deficit at most `8/beta`, and each cap has Haar mass at least
`c beta^(-3/2)`, `c=2 sin(1)^2/(3 pi)`. Therefore

\[
 \frac{k_1(I)}{k_0(I)}
 \le e^{8P}c^{-L}\beta^{3L/2}
        e^{-2\beta M/A}.
\tag{BS4.6}
\]

For **fixed finite geometry** and beta→infinity this tends to zero, so
`r(I)=(1-k1/k0)/(1+k1/k0)→1`, and (BS4.4)'s source-uniform ratio tends to
one. At every finite beta it remains strictly below one. The approximating
sources can be chosen spatial, Gauss invariant and center even.

The enormous entropy prefactor in (BS4.6) is explicit. It gives no useful
bound along `N_i~a^-1, beta~log(1/a)`. Hence this rules out a geometry-free
all-beta source certificate, **not** the prescribed fixed-positive-physical-
time spectral statement. It also distinguishes a thermal charged/neutral
trace ratio (an actual d_+-weighted average of r) from its complete-source
essential supremum. The exact initial-source norm requires a worst-row
physical-time input or a separately justified source restriction/smoothing.
The argument applies to compact U(1) too; no non-Abelian confinement claim.

## BS5 — Source-preserving twist relocation is a relative cochain problem

### Trigger and source proof

Could one move the canonical twist stack away from a detector and then use
the unmodified source? Read GKSW appendixC equationsC.3,C.6,C.7,C.14 for
background one-form covariance, and Hatcher's chain/cochain pairing and
relative groups. No change from SU2 to an SO3 theory is imported. The
following is an exact change of variables in the original finite Wilson law.

For a mod2 link cochain a, put `U'_e=(-1)^{a_e}U_e`, `t'=t+delta a`.
Then every corrected Wilson plaquette, Haar measure and hence the complete
unnormalized action is unchanged. A feature with center current A transforms
by `f(U')=(-1)^{<a,A>} f(U)`. If `A=partial B`,

\[
 (-1)^{\langle t',B\rangle}f(U')
 =(-1)^{\langle t,B\rangle}f(U).
\tag{BS5.1}
\]

The decorated source is covariant, but adding the decoration is a change
of source protocol if one originally stipulated a common label-independent
raw source. For BS1, `<t23,p_t+p_v>=1`: moving to a clean representative
changes `1+G` into `1+sG`, not into the same raw `1+G` in both classes.
Global electric neutrality only tests **closed** cochains; a relocation
cochain need not be closed. This explains why neutrality does not license
the unmodified relocation in the time0 magnetic comparison.

### Exact solvability with a source-protected set

Let E_prot be the links to be held fixed. Given source fillings B_a with
currents A_a and target pairing q_a=<t,B_a>, a source-clean representative
`t'=t+delta a` with `a|E_prot=0` exists exactly when

\[
 \boxed{\sum_a\lambda_a q_a=0
 \quad\text{whenever}\quad
 \left.\sum_a\lambda_a A_a\right|_{E\setminus E_{prot}}=0.}
\tag{BS5.2}
\]

Proof: the equations are the finite F2 system
`<a,A_a|unprotected>=q_a`; the right side must annihilate all row relations,
which is also sufficient by extending the prescribed linear functional from
the span of the restricted currents. Without protected links this says every
closed combination of fillings has target pairing zero. It is an exact
finite geometric criterion, not a probability estimate.

Here source-clean means zero pairing on the specified fillings. The linear
criterion alone does not prescribe pointwise support of the relocated cocycle.

### Constructive relocation that fixes every physical initial source

For physical time2 protect **all spatial links at x2=0**. Move the canonical
23 stack `(N2-1,N3-1)` to arbitrary `(a,b)` as follows (all x0,x1):

1. Put a_2=1 on temporal links at `x2=N2-1`, `x3 in {b+1,...,N3-1}`.
   Its coboundary moves the spatial stack coordinate from N3-1 to b.
2. Put a_3=1 on spatial links at `x3=b`, `x2 in {a+1,...,N2-1}`.
   Its coboundary moves the temporal coordinate from N2-1 to a.

All other cochain entries vanish. The two coboundaries have only 23 faces;
the intermediate stack cancels. No spatial initial-slice link is changed.
Thus **every** initial-slice source, including arbitrary finite linear
combinations and every electric sector, is exactly unchanged by this
relocation. The same map multiplied by m moves only the target class,
leaving all other k unchanged and preserving their original priors.
This directly supplies a source-preserving relocation for BS3's band
placement, with no source density price and no gauge-coordinate approximation.
In particular the completely integrated pinned-initial-slice kernels k_h(U)
are pointwise unchanged under these canonical temporal-stack relocations:
the change of variables fixes U itself. Thus the BS4 endpoint obstruction
cannot be removed merely by moving the temporal stack to another plaquette
representative while keeping the same initial source.

### What a natural dressing does and does not repair

For BS1 let H=sG, so E(1-H)<=epsilon and |H|<=1. The covariant positive
source `(1+H)^2` has

\[
 |b_{(1+H)^2}-b|\le\frac{2\epsilon}{1-\epsilon},\qquad\epsilon<1,
\tag{BS5.3}
\]

because `0<=4-(1+H)^2<=(4)(1-H)` and its expectation is at least
`4(1-epsilon)`. But `(1-H)^2` can have a small denominator. The span
`{1,H}` therefore has no proved source-uniform contraction from this
argument. Nor is dressing permitted as a silent change to a user's original
same-source gate. The correct physical time already supplies the exact
source-preserving relocation above; the remaining signed/message estimate
must be proved in that unchanged source space.

## Main integration conclusions

1. The old six-edge signal is not eliminated by merely uttering Gauss
   invariance or electric neutrality. Its actual time orientation must be
   checked. With time0 it is admitted but m is magnetic; with time2 it is
   temporally extended and absent from the initial-slice source algebra.
2. Correct-time physical source blocks, including charged sectors, satisfy
   the target-even **pair-current** filling condition automatically.
3. Full ETD27 bands can be placed to retain all physical initial sources and
   fix them under each orbit transformation. Source-free band kernels then
   genuinely suffice for those source matrix insertions, with the original
   weighted exterior measure retained.
4. The admitted temporal source matrix is positive and its all-source norm
   is a worst-row charged/neutral diagonal-kernel ratio. A fixed-geometry,
   high-beta endpoint obstruction is paid with an explicit entropy cost;
   it does not settle physical refinement.
5. Canonical temporal stack relocation can fix the entire initial-slice
   algebra exactly. Source covariance and relative cochain consistency are
   part of the proof, not optional changes of notation.

Still OPEN: actual physical-time worst-row or correctly restricted-source
message contraction, typical growing-cycle reserve, neutral excited-state
purity, all required electric ratios, spatial ascent and continuum matching.
No Wilson Gibbs production run, Lean verification or external-model review.

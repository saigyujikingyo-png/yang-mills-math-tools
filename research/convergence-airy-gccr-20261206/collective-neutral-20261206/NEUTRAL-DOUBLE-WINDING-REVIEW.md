# Independent review: neutral double winding and the twelve-face witness

Date: 2026-12-06. Reviewer: `/root/neon4_cb01`.

Reviewed draft: `/workspace/scratch/1b8bce5f82c8/neutral-next-work/NEUTRAL-DOUBLE-WINDING.md`, including the corrected integer-winding argument and §7. Read-only review of `neutral_winding_checks.py`; no large enumeration was rerun for this review.

## Verdict

**Pass at the stated finite-lattice scope, after the integer-winding repair now recorded in §3.** The low-degree cancellation, the specified twelve-face SU(2) coefficient `4^(-11)=1/4194304`, and the anisotropic neutral-partition complex-zero countercontrol are supported by direct arguments. None of these results supplies a volume-uniform neutral analytic bound, a physical coarse-scale smallness estimate, or a mass-gap proof.

## 1. Neutral cumulants and the local removal lemma

The relevant probability space is product Haar on links times the three shared uniform temporal-twist bits. Therefore the coefficients are cumulants of `Y_p=(-1)^(k·t0(p))w_p` under that joint law. Geometric link disjointness alone does not imply independence after the shared bit is averaged.

On a complete cellular support `S` with `a0|S=0` in `H¹(S;F2)`, naturality gives `(a0 cup ai)|S=0`. Consequently the temporal face sign is an exact coboundary on `S` for every fixed k. The link-center change of variables removes all the signs simultaneously, preserves product Haar, and identifies the entire joint law. This is sufficient for all subtuple moments and cumulants, including repeated face occurrences. NDW-1 is correct.

## 2. The repaired low-degree cancellation

A potentially nonzero cumulant has even total occurrence parity at every link: a single Haar-preserving link-center flip multiplies the cumulant by the product of the corresponding occurrence signs. Magnetic-odd pairing requires at least `A=N2*N3` spatial 23 face occurrences.

If the full cellular support contains a loop with any nonzero integer time winding, every time slab contains a temporal edge and therefore an incident temporal face from the occurrence tuple. In each slab, the temporal-face occurrences give an even-degree multigraph on spatial vertices. There are no spatial self-loops when each spatial period is at least two. Hence a nonempty slab contributes at least two temporal face occurrences. This costs `2N0` in face types disjoint from 23. Repeated faces are charged with their occurrence multiplicities, and period-two parallel links remain distinct.

Thus below degree `A+2N0`, every potentially contributing support is integrally time-trivial. This removes the shared temporal bits on the base and also on each lift with respect to the cover's own full-period cocycle. Disconnected link-dependency components then have zero ordinary Haar cumulant. A connected supported tuple has precisely two coherent lifts; both preserve all moments and all repeated occurrences. The factor two cancels the cover sum.

The earlier mod-two condition by itself was insufficient: a base loop of integer time winding two can lift to winding one on the double cover. The current draft records this issue and uses the stronger integer-winding exclusion. The repair preserves the asserted degree threshold. No further cover-cocycle gap was found.

## 3. Base normalization of the twelve-face witness

The spatial torus `S` and temporal tori `R0,R1` have four faces each. For probability Haar and `w=chi_(1/2)/2`, a fundamental cylinder of area a has conditional weight

\[
4^{-a}\,\chi(H_{\rm left})\chi(H_{\rm right}).
\]

Cutting S along the disjoint primitive x2 circles `C0,C1` gives two cylinders, hence `4^(-4) chi(H0)^2 chi(H1)^2`. Cutting `Rj` along `Cj` gives `4^(-4) chi(Hj)^2`. Their off-circle integrated links are disjoint. The holonomies H0,H1 are independent Haar, and `int chi²=1`, `int chi⁴=2`. The full moment is therefore `4*4^(-12)`.

Center closure allows only unions of the three full tori: the nonintersection-edge equations propagate each temporal cylinder and each spatial half-cylinder as a whole, while the intersection-edge equations force the two spatial halves to agree. Neutrality allows only the nonempty proper subsets S and `R0 union R1`. Their moment product is `4^(-12)`. Thus the joint neutral cumulant is exactly `3*4^(-12)`. There is only one nonzero proper moment partition; no combinatorial multiplier is missing.

The old two-torus witness has only one temporal-odd torus. Every possible nonzero Haar-moment partition has a temporal-odd block, which neutral averaging kills. Its previous coefficient therefore becomes zero, as stated.

## 4. Eight lifted surfaces, four neutral surfaces

There is a direct geometric proof independent of the enumeration. Each face family is a product with the full x2 circle. The four cut cylinders consist of two spatial x3 edges and two temporal paths of length two in the `(time,x3)` torus of periods `(4,2)`.

Center closure forces the two spatial cylinders onto opposite time sheets. Each temporal cylinder chooses one of the two length-two paths between time 0 and time 2. There are `2*2*2=8` assignments. In each, their cross-section is a connected six-edge simple cycle C, with the two period-two spatial edges kept distinct. The lifted surface is exactly

\[
S^1_{x_2}\times C.
\]

It is therefore an orientable torus with Euler characteristic zero, not a Klein bottle or a surface with a hidden branch. Connectivity and two incident faces at each edge imply that it has no nonempty proper center-closed face subset.

When the two temporal cylinders choose the same half of the doubled time circle, the cross-section has integer time winding zero. When they choose opposite halves, it has winding plus or minus one. There are four assignments of each kind, including the two choices of the first spatial sheet. Thus exactly four lifts have zero full-period temporal charge. Each retained torus has Haar moment and cumulant `4^(-12)`; every magnetic pairing is odd. Consequently

\[
[M]V_N^n=4(3\,4^{-12})-2(4\,4^{-12})
=4^{-11}=1/4194304.
\]

This checks the specified squarefree multivariate coefficient. It does not determine the full isotropic SU(2) coefficient at degree twelve. The Z2 value `-8` for this same monomial follows from base neutral cumulant `1-1=0` and the four retained cover moments equal to one; it cannot be substituted for the SU(2) coefficient.

## 5. The anisotropic neutral-average complex-zero countercontrol

The construction in §7 is a genuine finite four-dimensional Wilson action with only M pairwise link-disjoint 02 planes carrying coupling beta. All unused link integrals are one. The global bit k2 is common to all planes; the other bits average out. With the single-plane functions `z±=E±O`, the exact neutral function is

\[
\mathcal Z_M^n=E^M\,\frac{(1+r)^M+(1-r)^M}{2},
\qquad r=O/E.
\]

The first temporal-odd single-plane coefficient is the once-covered fundamental torus: `r(beta)=4^(-B) beta^B+O(beta^(B+1))`, `B=N0*N2`. For `M>=2`, the displayed polynomial has a zero at `r=i tan(pi/(2M))`. The local nonconstant analytic map r has preimages approaching zero, with modulus asymptotic to `4*tan(pi/(2M))^(1/B)`. E is nonzero on a fixed sufficiently small disk. The individual functions z± and all their powers are likewise nonzero on one fixed disk, but their neutral average has zeros approaching zero as M grows.

The Z2 formula `E=cosh(beta)^B`, `r=tanh(beta)^B` provides the exact Abelian specialization. Positivity on the real beta axis is not contradicted. The countercontrol disproves a general inheritance rule for an unprojected zero-free disk under common-k averaging. It is anisotropic, and its spatial magnetic ratio is trivial; common zeros can cancel in that ratio. The draft correctly refrains from claiming an obstruction to separately controlled relative-ratio analyticity or to the isotropic physical theory.

## 6. Scope of this review

The direct proofs above were checked separately from the script's reported exhaustive counts. The script was read to verify that it distinguishes period-two parallel links, uses the cover's own temporal cocycles, and tests orientability, closure, and proper-subset rank. No new floating-point integration, Monte Carlo run, or larger lattice enumeration was performed. The enumerated Z2 isotropic series remains a finite control; the independent SU(2) input reviewed here is the exact Haar character contraction.

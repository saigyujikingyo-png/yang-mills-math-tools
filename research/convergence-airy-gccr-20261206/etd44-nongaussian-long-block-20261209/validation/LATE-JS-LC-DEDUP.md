# Late ETD43-JS propagation-band intake versus LC1

Date: 2026-12-09. Reviewer: `/root/long_block_compression`. **Read-only proof intake; additional event credit 0.** No frozen LC file was changed, and no validation program was rerun.

## 1. Exact input and reading scope

Parent-provided latest integration HEAD: `f6254eb43d5822c4df12efa8440e7f49f1d15de7`. New proof checkpoint: `38b987e0e3e750641a4d71bb2af263c45e7538f8`.

The path was first confirmed through the GitHub directory listing at that proof commit, then its `REPORT.md` was fetched and read completely:

[Full physical-time charge bands: a positive obstruction and a signed repair](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38b987e0e3e750641a4d71bb2af263c45e7538f8/research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/propagator_band/REPORT.md).

- Repository path: `research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/propagator_band/REPORT.md`.
- Exact Git blob: `277c01066c148424af58020586804f965f63741d`.
- Fetched size: 14,782 UTF-8 bytes.
- Read scope: §1 actual-law contract; §2 PB0 whole-time Jackson; §3.1–3.2 PB1 Fourier and actual-vacuum lower bounds; §4.1–4.2 PB2 complete mixed commutators, signed correction, and actual nonpositivity; §5 controls and remaining gate.
- Also read the local overview's §7 PB1–PB2 summary and the adjacent count paragraph in `incoming/ETD43-JS.md`. The rest of that overview is not claimed as a complete read in this intake.
- The directory listing exposed names and metadata of other files. Their contents, sources, review reports, programs, and result files were not fetched or reviewed here.

This is a deduplication and interface assessment, not a new independent proof audit of the inherited moment/curvature inputs or the PB source literature. Incoming claims retain their stated **PROVED-DRAFT** status.

## 2. Deduplication result

**PB0 duplicates the LC0 direct corollary and remains zero-credit. PB1 and PB2 do not cover LC1's substantive high-return Krylov theorem. Retain LC1's one existing event.**

| Item | Operation and paid obstruction | Relationship to the frozen LC packet |
|---|---|---|
| PB0 | Apply the inherited charge moments to the complete \(T^t\), then Jackson-average its endpoint charge labels with no time-length factor | Same endpoint/power-order argument as LC0; the extension from integer \(N\) to real \(t\ge1\) is direct and adds no event |
| PB1 | Bound every positive phase average having finite Fourier support; use the actual vacuum charge-atom estimate to lower-bound its coherence loss | LC1 does not prove this Fourier extremal bound and is not restricted to such phase averages |
| PB2 | Correct the *joint phase channel* by the fixed-order polynomial \(\mathcal B_r=I-(I-\Phi)^r\), obtaining a higher-order signed endpoint-band approximation | LC1 has no signed Richardson/Boolean phase-channel construction; PB2 does not reconstruct actual temporal moments or high-charge returns |
| LC1 | For actual \(QTQ\preceq\delta Q\), retain \(D^jB\) with \(D=QTQ\), \(B=QTP\); match actual moments through \(2m+1\) and bound complete powers by a complex contour | Neither PB1 nor PB2 contains this return subspace, the logarithmic actual-moment length, or its high-block tail argument |

Both packets preserve all physical sources, center sectors and multiplicities and use the same actual operator. Those common requirements do not make the constructions duplicates. Conversely, using the same continuous one-face diagnostic or rechecking the same Bessel input does not add an event to LC1. Its existing checks and corollaries remain zero-credit components of its one linked construction.

The judgment here is specifically against LC1/LC0, not an audit of the incoming round's overall nine-event count against every earlier repository card.

## 3. Why PB1's positive-Fourier lower bound does not exclude LC1

PB1 concerns maps of the form

\[
 \Phi_\mu(X)=\int e^{iuC}Xe^{-iuC}\,\mu(du),
\]

with \(\mu\) a probability law having finite Fourier support. Its positive trigonometric-polynomial constraint bounds the retained Fourier coefficients. The actual-vacuum conclusion then uses the explicitly inherited vacuum-only charge-atom estimate, rather than an all-window assertion.

LC1's positive block

\[
 L_{N,m}=PS_m^NP
\]

is an orthogonal-compression-and-propagation construction. It is not generally a phase average of \(T^N\). Its diagonal blocks are not required to equal the diagonal blocks of \(T^N\), and its representation is determined by actual return directions. Therefore PB1's lower bound for positive finite-Fourier phase averages does not apply to LC1 as an algorithmic impossibility result. PB1 itself explicitly excludes such a generalization to arbitrary band matrices or boundary ansatzes.

Likewise LC1 does not bypass the genuine hypothesis \(QTQ\preceq\delta Q\). A low-charge seed that misses a relevant invariant sector still fails, as recorded in the preceding bridge/PC1 intake. PB1 cannot be used to supply a missing charge-tail budget, and the charge-tail budget does not automatically supply PB1's actual vacuum-curvature premise.

## 4. A valid combination, with all signs and errors paid

Let the frozen LC1 theorem or its certified numerical realization provide

\[
 \|T^N-L_{N,m}\|\le\varepsilon_{\rm LC}.
\]

For PB2's fixed order \(r\), the map-norm estimate \(\|\mathcal B_r\|\le2^r-1\) and its actual full-block estimate give the direct composition

\[
 \boxed{\displaystyle
 \|T^N-\mathcal B_r(L_{N,m})\|
 \le \pi^{2r}D_{2r}
       \left(\beta\sum_xw_x^{-2}\right)^r
       +(2^r-1)\varepsilon_{\rm LC}.}
 \tag{4.1}
\]

To prove (4.1), add and subtract \(\mathcal B_r(T^N)\), apply PB2 to the exact actual power, and use the bounded map norm on the LC1 error. No unproved charge-moment bound for the approximate \(L_{N,m}\) is needed.

For the useful fixed order \(r=2\), this is

\[
 \|T^N-\mathcal B_2(L_{N,m})\|
 \le\pi^4D_4\left(\beta\sum_xw_x^{-2}\right)^2
       +3\varepsilon_{\rm LC}.
 \tag{4.2}
\]

If an evaluated block \(\widehat L_{N,m}\) has an additional certified error \(\eta\), the right side receives \(3\eta\). This is a direct composition with zero new credit, not an evaluation of \(\eta\), a reduction of the actual matrix integrals, or a non-vacuum contraction bound.

The correction is generally **not positive**. PB2 supplies a negative three-charge determinant, including an actual continuous Wilson stationary-block realization. Thus after applying \(\mathcal B_2\), one cannot reuse LC1's positive-compression ordered-eigenvalue conclusion or a positive-native-residual acceptance rule without an additional argument. The resulting object is a paid Hermitian approximation. Its spectral treatment must keep the signed perturbation error and original Perron normalization.

The correction order is fixed. Its moment constants and the factor \(2^r-1\) cannot be treated as uniform when \(r\) grows. Its endpoint bandwidth is different from LC1's *return depth* \(m\); applying a polynomial to the phase channel is not equivalent to retaining additional vectors \(D^jB\).

## 5. Remaining work and final accounting

PB2 assumes that the complete actual block, or a paid approximation to it, is available. LC1 supplies an exact short-moment route to such an approximation, but leaves those moments' interacting integrations, spatial size, Gram conditioning, and original normalization costs. Composition (4.1) preserves these costs and multiplies an existing block error by an explicit factor. It provides no bound on the actual non-vacuum norm itself.

Both approaches are compatible with their stated Abelian/Maxwell and massive correlated controls. Their combination is not a newly identified non-Abelian mass mechanism. The original four-dimensional fixed-physical-time contraction, spatial extension, and continuum mass gap remain **OPEN**.

Accounting: PB0/LC0 remain zero; this read, the comparison table and the composed bound add zero; LC1 retains its existing one event; the incoming PB1/PB2 credit remains the incoming packet's responsibility and is not added to LC1. Frozen files and tests are unchanged.

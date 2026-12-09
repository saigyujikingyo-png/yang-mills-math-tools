# Late joint-scaling intake: NG1–NG3 versus the global Gaussian-vacuum obstruction

Public local work identifier: **ETD44-NONGAUSSIAN-VACUUM-LONG-BLOCK**. Do not shorten it to a bare ETD44 that could be confused with the incoming tunneling companion.

Date: 2026-12-09. Reviewer: growing_cold_bounds agent in the same model/session. **Proof-text intake only. No incoming code was executed. This read and de-duplication record receive zero event credit.**

## 1. Precisely read source

Read the complete newly arrived local_nongaussian/REPORT.md:

[NG — original Wilson Gaussian error at growing size, and a positive geometric repair](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38b987e0e3e750641a4d71bb2af263c45e7538f8/research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/local_nongaussian/REPORT.md).

- Proof commit: 38b987e0e3e750641a4d71bb2af263c45e7538f8.
- Fetched file blob: e82d23696f34f369ceeb0d3679f0dbef1f738ca7.
- The report states baseline 09b434494a4fb1aa8c26fca410f9e54113dd3ead.
- Branch/navigation checkpoint f6254eb43d5822c4df12efa8440e7f49f1d15de7 was supplied by the parent; it was not separately fetched in this task.
- Only this report was newly fetched. Its source paper list, code, output JSON, other workstreams and the linked tunneling companion were not replayed or independently audited here.

The incoming claims retain their author's PROVED-DRAFT status. Numerical results mentioned in that report are author-reported diagnostics, not newly reproduced evidence.

## 2. Strict de-duplication decision

**NG1–NG3 do not subsume CG1's arbitrary globally correlated Gaussian-vacuum theorem. Retain CG1 as a distinct root event.**

The two analyses share a general fourth-order non-Gaussian mismatch idea, and both show that an extensive global comparison can fail when the per-coordinate defect is small. That shared theme is not an equivalence of their actual input laws or comparison classes:

- NG analyzes exact conditional von Mises–Fisher distributions of selected private original links under a genuine Wilson path/Gibbs law, with all sources outside those links. Its Gaussian candidates are conditionally independent, centered isotropic truncated densities in the specified local charts.
- CG1 analyzes the squared **actual \(A\)-Perron vacuum** on an original connected cactus, in a specified global Haar unitary coordinate. Its candidates include every centered full covariance matrix on all \(3M\) coordinates, with arbitrary anisotropy, cross-cell correlations and covariance scales, and any quadratic wavefunction phase.

NG has the wider original-lattice geometry and conditional exterior/source scope. CG1 has the wider Gaussian covariance family and an actual spectral-vacuum input. Neither statement can be substituted for the other.

This intake does not restore GC1's already-withdrawn separate event credit. The earlier BP43 finite-\(\beta\) preparation/cactus overlap decision remains in force. GC1's frozen configuration-space cumulant and tail calculation remains an independently computed input to CG1.

## 3. Actual law and hypothesis boundary

| Item | Incoming NG1–NG3 | CG1 |
|---|---|---|
| Actual input | Finite original four-dimensional Wilson path/Gibbs measure, possibly with retained signs, labels and nonnegative exterior sources. | The actual configuration-space Perron vacuum of a specified connected original Wilson cactus. |
| Product structure used | Private links are independent only after conditioning on the complete actual exterior; each face contains at most one private link. | The cactus's complete rooted transfer equals a tensor transfer times the actual commuting positive bridge/Gauss channel; its class-product Perron vector is then proved exact. |
| One-variable law | \(F_0(h)^{-1}e^{u\cdot H}\,dH_{\mathrm{SU(2)}}\), with \(h\le6\beta\). | Squared actual \(A\)-Perron eigenfunction after exact Haar unitary transport; it is not assumed to be a single-star vMF law. |
| Source restriction | A source may depend on the retained exterior but may not depend on a private link. The report expressly excludes arbitrary wavefunction-weighted one-slice laws from this assumption. | No private-link source-admission theorem is used. The actual vacuum is obtained spectrally on the specified connected graph. |
| Comparison coordinates | Exterior-dependent geodesic or chord chart around \(H/|H|\), with a specified convention at \(h=0\). | A fixed, explicitly defined radial Haar unitary coordinate based at the identity, completed globally to \(\mathbb R^3\). |
| Gaussian covariance family | One nonnegative scalar precision per private link, freely chosen as a function of the exterior; conditional independence is required. | Any positive \(3M\times3M\) covariance matrix, including arbitrary diagonal blocks and arbitrary cross-cell blocks. |
| Exterior marginal | May be replaced by any candidate marginal in NG1/NG2; affinity integrates the actual and candidate retained marginals. | There is no unproved replacement exterior law; the actual cactus vacuum law is explicitly identified. |
| Main conclusion | Failure of a specified joint law comparison; NG3 gives an actual source-uniform positive block approximation. | Uniform Gaussian-vacuum fidelity obstruction and resulting failure of full vacuum deflation despite an actual uniform complete graph gap. |

The source distinction is precise. Arbitrary endpoint sources can be admitted in the incoming source-free-interior slab statement. That does not turn an arbitrary one-slice Gaussian vacuum candidate into the incoming conditionally independent private-link Gaussian family, nor establish its low-energy/vacuum fidelity.

## 4. NG1 does not already prove the unrestricted covariance statement

The incoming geodesic calculation gives

\[
1-a_g(h)=\frac5{192h^2}+O(h^{-3}),
\qquad
1-a_g(h)\ge\frac{c_g}{(1+h)^2},
\]

where \(a_g(h)\) optimizes over the explicitly specified centered isotropic truncated Gaussian family. Its actual joint return is

\[
\mathcal A(\mu,\nu_G)
\le \exp\!\left[-\frac{c_g r}{(1+6\beta)^2}\right].
\]

This conditional product argument is valid without treating the actual exterior as independent. Allowing an arbitrary candidate exterior marginal also does not add cross-private-link Gaussian covariance: the latter is excluded by the stated conditional factorization of \(\nu_G\).

CG1's witness is needed precisely to remove an independent-Gaussian-cell assumption for its comparison family. The candidate's arbitrary diagonal covariance \(V_i\) enters a radial Wick polynomial; the actual expectation is its positive fourth cumulant plus a nonnegative variance-mismatch expression. A block covariance bound and a separate top-eigenvector small-ball bound then cover every global covariance \(\Sigma\).

The incoming report explicitly says that arbitrary Gaussian correlations and arbitrary anisotropic covariance are not analyzed. Consequently its optimized scalar-variance result does not prove the CG1 supremum over all \(\Sigma>0\).

The repeated exponent \(r/\beta^2\) or \(M/\beta^2\) is not evidence that the underlying measures, coefficients or theorems are identical. In particular the incoming star parameter \(h\) is a bounded exterior staple magnitude, whereas GC1's coefficient belongs to a spectrally determined actual cell vacuum.

## 5. NG2 strengthens the coordinate restriction that CG1 must retain

In the incoming chord chart,

\[
p_h^c(y)\propto e^{-h|y|^2/2}\sqrt{1-|y|^2/4},
\qquad |y|<2.
\]

The Wilson exponential is exactly quadratic. Optimal precision adjustment leaves

\[
1-a_c(h)=\frac{15}{4096h^4}+O(h^{-5}),
\]

and the same conditional-law argument has exponent of order \(r/\beta^4\), rather than \(r/\beta^2\).

This is an explicit warning against a coordinate-universal Gaussian no-go. CG1 must continue to state:

> Every centered Gaussian covariance is covered **in the specifically defined exact global Haar coordinate**.

It must not claim that no choice of nonlinear group coordinate, Gaussianization transport, or arbitrary Gaussian-based representation can approximate the actual state. A coordinate change can move higher-order information into the Jacobian or the transformed operator. The incoming NG2 makes that limitation concrete.

CG1's global completion serves a narrower purpose: it makes a genuine Gaussian on all of \(\mathbb R^{3M}\) correspond to an exact original-Haar state, and pays the actual outer tail. It does not assert invariance of the Gaussian comparison class under other coordinate changes.

The present intake therefore calls for retaining the coordinate qualification in the public full identifier's report and summary, not for withdrawing CG1.

## 6. NG3 is a constructive non-Gaussian representation, not a contradiction

NG3 replaces the chord Jacobian \(J(y)=\sqrt{1-|y|^2/4}\) by an explicit positive rational envelope \(J_n\). Its bounds include

\[
J\le J_n\le J+2\delta_n,\qquad
1\le Z_{h,n}/Z_h\le1+u_n,
\quad u_n=\frac{32}{\pi}e^{-\sqrt n},
\]

uniformly in \(h\ge0\), including the chart boundary. It then pays the total number of private links through a degree of order \(\log^2(r/\varepsilon)\).

The resulting density is **Gaussian times a nonconstant positive rational Haar factor**. It is not a Gaussian density from CG1's candidate family. The construction also retains the actual exterior interaction rather than solving that many-body integral.

Its source-free-interior slab conclusion is an actual pointwise kernel sandwich,

\[
K\le K_n\le(1+u_n)^rK,
\]

and hence a relative operator norm estimate with the original Perron normalization when \(K=A^N\) is the identified positive transfer block. This is a useful actual block approximation with arbitrary endpoint-source superpositions.

It does not compute the centered/nonvacuum norm of \(K_n\), prove a correct vacuum trial, or furnish a non-Abelian infrared contraction. The incoming report expressly preserves those limits. Thus it can coexist with CG1's failure theorem for **pure Gaussian vacuum candidates**.

There is no reason to recount exact star integration, standard affinity tensorization or a source-norm corollary as new work in the local ETD44 packet. Those incoming results keep their own provenance and counts.

## 7. Controls and final integration instructions

Both packets explicitly identify the local Gaussian mismatch as insufficient to diagnose confinement:

- NG1/NG2 have actual compact U(1) analogues.
- GC1 supplies an actual compact U(1) vacuum correction.
- Matching the exact state or conditional law in a Gaussian theory removes the respective defect, regardless of whether a separate dispersion relation is massive or massless.

Do not infer a physical mass from these shared ultraviolet comparison phenomena.

Final integration:

1. Retain CG1's event credit: NG1–NG3 do not prove its arbitrary global covariance/vacuum statement.
2. Retain GC1's prior withdrawal to zero additional integrated credit because of BP43 overlap; preserve its frozen files and actual coefficient input.
3. Attribute NG1/NG2's conditional vMF comparison and NG3's positive rational Haar/block approximation to the incoming full ETD43-JOINT-SCALING-NONABELIAN-BOUNDARY packet.
4. State the CG1 coordinate and centered-Gaussian qualifications whenever summarizing “arbitrary Gaussian.”
5. Keep the cactus-versus-filled-lattice geometry and vacuum-versus-path-law distinctions visible.
6. Use the public full local identifier **ETD44-NONGAUSSIAN-VACUUM-LONG-BLOCK**, avoiding confusion with the separate tunneling companion.
7. Count this late read and de-duplication as zero. Do not add incoming author-reported checks to locally replayed evidence.

No frozen child proof, code, output, ledger or manifest was modified during this task. No incoming code replay, external-model audit, Lean execution or target four-dimensional spectral calculation was performed.

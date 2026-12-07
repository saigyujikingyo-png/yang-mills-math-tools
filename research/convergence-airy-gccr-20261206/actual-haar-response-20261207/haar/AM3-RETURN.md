# AM3 — Original-Wilson separated-stack certificate after exact Haar integration

Base: `5cf5d30cb3be4117c765938f6e792a708ee44cdf`. Status: **PROVED-DRAFT**, with exact rational finite-box acceptance below. Physical isotropic-volume/continuum entry remains **OPEN**.

## Trigger and source return

AM2 showed that relocating homologous marks only through erased links leaves one full-parity interaction. We need separation through the **retained** exterior, while integrating a genuine original-Wilson interior. Lüscher–Weisz, [hep-lat/0108014](https://arxiv.org/pdf/hep-lat/0108014), §3 and Appendix A, was retrieved/read for its exact sublattice integration and boundary dependence: the outer boundary law remains in the expectation. We do not import its numerical mass parameter or error-reduction result as a spectral theorem. Combine that mechanism with the previously proved STAR1 exact erasure and the AM2 center change of variables. The Bessel integral/series source is DLMF 10.32.2 / 10.25.2.

## AM3.1 — Sharp one-face Haar contrast, all frozen Wilson staples

Let f(r)=log Z4(r), Z4(r)=2 I1(r)/r. Five unmarked Wilson staples give h=beta sum_{i=1}^5 v_i, so |h|<=5 beta. The sixth has sign s=±1 and vector v in S3. Exact integration gives weights Z4(|h+s beta v|). The resulting singleton field satisfies

\[
\left|\frac12\log\frac{Z4(|h+\beta v|)}{Z4(|h-\beta v|)}\right|
\le H_\beta:=\frac12\log\frac{Z4(6\beta)}{Z4(4\beta)}.
\tag{AM3.1}
\]

This bound is sharp: all five unmarked staples aligned with v attain it.

Proof: f is the radial log moment generating function of S3 Haar. A(r)=f'(r)=E_r u_0 is nonnegative for r>=0, and A'(r)=Var_r(u_0)>=0. For r=|h| and c=h.v/r, the contrast is odd and increasing in c, since its derivative is r beta [A(r_+)/r_++A(r_-)/r_-]/2>=0, with continuous limits at zero. Thus its absolute maximum at fixed r is the aligned value [f(r+beta)-f(|r-beta|)]/2. This is increasing in r because A is increasing/nonnegative. Set r=5 beta. No small-beta expansion or lower bound on the staple sum was used.

## AM3.2 — Actual independent marked stacks conditionally on the retained exterior

Use an even periodic box N0×N1×N2×N3, all sides at least two, and the STAR1 selected links. Their criterion at site parity (a,b,c,d) is:

- direction 0: b=c=d;
- direction 1: c!=a and d=a;
- direction 2: b=a and d!=a;
- direction 3: c=a and b!=a.

Exactly one selected edge lies in every face. All other links are retained as Q. Choose K=N2 N3/4 **closed winding 23-stacks** at positions (x2,x3) both even; each stack consists of all A=N0 N1 plaquettes in directions (2,3) at that fixed position. Distinct selected stacks do not meet the same selected-link star. Indeed a selected 2- or 3-link lies in only two 23-faces, whose base positions differ by one in the corresponding transverse coordinate; both cannot have even x2,x3. The other four faces of the star have different orientations. The exact checker verifies both the complete erasure and this incidence property, preserving the distinct parallel bonds at period two.

Keep all original temporal twists k fixed while integrating; sum over them only at the end. Introduce a twist bit m_j on each selected stack. Integrating the original private links gives exactly

\[
W(Q,k,\mathbf s)=W_0(Q,k)\exp\Big(\sum_{j=1}^K h_j(Q,k)s_j\Big),
\quad |h_j(Q,k)|\le A H_\beta,
\quad s_j=(-1)^{m_j}.
\tag{AM3.2}
\]

W0 includes **all** unaffected star factors, the geometric-mean scalars from affected stars, and any eligible nonnegative source. None are replaced by independent Haar exteriors.

An eligible source H(Q,k) is retained-link measurable and invariant under the center changes used to move the 23-stacks. In particular any nonnegative function of the retained SO(3) links and k qualifies. H=1 gives the original partition function. A general physical source, a private-link observable, or a boundary insertion that changes under those moves does **not** inherit this statement without an additional source argument.

By the exact center changes from AM2, the integrated weight Z(k,m_1,...,m_K) depends only on m=sum_j m_j modulo two. The moves can use retained links and preserve k; hence this does not satisfy AM2's private-only collapse premise. The invariant-source hypothesis ensures the same identity with H inserted.

Summing the positive marked measure over all m_j makes the actual outer law proportional to W0 product_j 2 cosh h_j. Therefore its complete parity is exactly E_actual product_j tanh h_j. Its relation to the two original global sectors is

\[
b_k=\frac{Z(k,0)-Z(k,1)}{Z(k,0)+Z(k,1)}.
\]

Consequently, for the **original common Wilson law**,

\[
|b_k|\le \tanh(AH_\beta)^K.
\tag{AM3.3}
\]

Any nonnegative sum of k backgrounds with the same coefficients in the two m sectors obeys the same bound, including the neutral temporal projection. No reflection-positivity claim for an arbitrary source is needed for this absolute bound. For the ordinary unweighted Wilson partition functions, inherited positivity may further identify the sign.

## AM3.3 — Four exact finite certificates, without logarithmic evaluation

For A=4 and N2=N3=n, K=(n/2)^2. Let R_beta=Z4(6 beta)/Z4(4 beta). Then

\[
\tanh(4H_\beta)=\frac{R_\beta^4-1}{R_\beta^4+1}.
\]

Use the positive rational series Z4(x)=sum_{j>=0}(x²/4)^j/[j!(j+1)!] and its geometric tail to enclose R_beta from above by a rational number. All comparisons of the Kth power against 1/40000 are exact integer comparisons. The decimal displays below are upper enclosures rounded outward by the checker:

| beta | Actual box (N0,N1,N2,N3) | K | Certified bound for absolute neutral b |
|---|---|---:|---:|
| 3/10 | (2,2,8,8) | 16 | < 2.873e-7 |
| 1/2 | (2,2,14,14) | 49 | < 2.089e-6 |
| 3/4 | (2,2,32,32) | 256 | < 1.250e-5 |
| 1 | (2,2,82,82) | 1681 | < 1.837e-5 |

For beta=1/2,3/4,1 these require smaller n than the independently reconstructed CI2 comparison values 16,46,130. This compares two sufficient certificates on **anisotropic boxes with the same isotropic Wilson plaquette coupling**. It does not improve an isotropic thermodynamic critical threshold, and the n values are not claimed optimal.

## Exact CMH2 interface and physical limit failure

The current step genuinely pays a CMH2 input: the exact conditional marked action has no multi-mark residuals and singleton bounds r_j=tanh(A H_beta), so D=K[-log r_j] for every Q,k under the eligible source. This is stronger than a postulated coarse beta or a fitted blocked action. It is **one bare-lattice Haar decimation step**, not a physical spacing-doubling RG.

The price is visible. On isotropic n^4, A=n² and K=n²/4. For fixed beta>0,

\[
-\log[\tanh(n²H_\beta)^{n²/4}]
\sim\frac{n²}{2}e^{-2n²H_\beta}\longrightarrow0.
\tag{AM3.4}
\]

Thus this upper bound tends to one rather than zero as the isotropic box grows. At weak coupling H_beta=beta−(3/4)log(3/2)+O(beta^{-1}), making fixed-physical refinement worse. A genuine coarse thick-container estimate must replace this extensive stack field, or exploit its actual signed distribution; the displayed worst-background gain does not do so.

U(1) admits the analogous construction with Z2(r)=I0(r); H_beta^U1=[log I0(6 beta)−log I0(4 beta)]/2. Hence the finite certificate does not distinguish the four-dimensional Coulomb phase. Its legitimate use is a normalization-preserving actual-law calibration and a target for a new physical block bound. P2 neutral spectrum, physical source coverage, fixed positive time, spatial ascent and P3 continuum remain unpaid.

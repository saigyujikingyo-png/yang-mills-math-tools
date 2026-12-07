# Clock chain: exact reading scope and capability cards

2026-12-07. SciSpace was used to discover spherical heat-kernel papers. Its abstracts were not used as proofs. Public three-lab/community scope refresh is recorded in the containing packet; none supplies the Wilson estimates below.

## CARD-SPHERE-ANTIPODAL-ACTUAL-TAIL

- Source: Alonso-Oran, Chamizo, Martinez, Mas, *Pointwise monotonicity of heat kernels*, published article [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9852120/), Theorem 1 and the maximum-principle proof. Dennis, Kitaev, Landahl, Preskill, *Topological quantum memory*, [arXiv:quant-ph/0110143v1](https://arxiv.org/pdf/quant-ph/0110143), Sec. V, Eqs. (54)--(56).
- Operation: sphere heat radial ordering fixes the sign of antipodal bias; positivity propagates a ratio bound under convolution. A specified-support probability can be summed over deterministic connected sets without assuming independent clocks.
- Source scope: round spheres; code-error combinatorics. The DKLP noise model and numerical threshold are not imported.
- New adaptation: CL1 conditional posterior bound and actual joint long-clock rate, using ETD17's exact mixture and the inherited ETD11 corrected-face tail.
- Missing cost: ETD11 admitted geometry and untilted coordinate-H law; positive-source Holder cost; no physical coarse integration.
- Adverse control: dependent all-bad finite law; replacing posterior clocks by the independent prior is not allowed.
- Test: `checks.py`, 256 exact posterior cases, 44 correlated-support cases, 812 exhaustive connected-set counts.
- Status: primary source read; new theorem PROVED-DRAFT with displayed inherited dependency.

## CARD-S3-CUTLOCUS-CLOCK-WINDOW

- Source: Yu and Zhao, *Heat kernel recurrence on space forms and applications*, [arXiv:1807.05708v1](https://arxiv.org/pdf/1807.05708), Eqs. (1.6), (1.8), (1.9), Theorem 3.1 and proof. Nowak, Sjogren, Szarek, *Sharp estimates of the spherical heat kernel*, [arXiv:1802.09385v2](https://arxiv.org/pdf/1802.09385), Theorem 1 as a cut-locus asymptotic cross-check.
- Operation: differentiate the circle image sum; retain both antipodal images and their extra `t^-1` factor; translate measure and generator conventions explicitly.
- Scope/constants: unit S3, probability Haar, Delta/2; for `0<t<=1`, `1-R(t)>=2 exp[-pi^2/(2t)]` is derived here, not quoted from a source with unspecified constants.
- New adaptation: CL2 `4pi^2/beta` clock cutoff, rate `[exp(C_beta)+1]exp(-5beta/24)`, and size-64 exceptional components along the stipulated tuning.
- Missing cost: excising those components still changes partition weights; no polymer partition comparison is supplied.
- Adverse control: off-cut-locus approximations miss the antipodal prefactor; a fixed-s bound cannot be used unchanged at s of order 1/beta.
- Test: 102 spectral/image comparisons at 100 digits, endpoint lower bounds and exact exponent balance. Floating diagnostics are not interval certificates.
- Status: primary proof read, PROVED-DRAFT conditional on CL1/ETD17.

## CARD-LATENT-CLOCK-AFFINITY-DISINTEGRATION

- Source: van Erven and Harremoes, *Renyi Divergence and Kullback-Leibler Divergence*, [arXiv:1206.2459v2](https://arxiv.org/pdf/1206.2459), Eq. (5), Theorem 1 and proof, Eq. (13), Theorem 9.
- Operation: use the actual conditional posterior in Hellinger disintegration; a common latent prior alone is not a common observation channel.
- New adaptation: CL3 exact clock affinity, Jensen variance deficit, fair-reference KL price, and common-source all-face sewing. `exp(-beta w)<=a_beta(w)<=1` and `exp(-beta|S|)A_orig<=A_aug<=A_orig`.
- Scope: finite measures with nonzero partitions; sources fixed before augmentation. Actual Hartman--Watson density sampling is not needed for the identities.
- Missing cost: a useful physical bound on the true bridge-weighted product of clock affinities, or private integration of clocks.
- Adverse control: positive three-time S3 heat mixture has strictly positive affinity cost despite unchanged MAP sign error. It is not claimed to equal the Wilson mixing law.
- Test: exact posterior checks, three positive heat-mixture diagnostics and 64 common-source sewing checks.
- Status: primary proof read; Wilson-specific identities PROVED-DRAFT.

# ETD28 primary-source map

2026-12-08. Task agent `literature_topology`. This is a scoped source intake, not a claim that every theorem in these papers was independently audited. The Fricke application has its own proof/check note. Sources below were found with SciSpace and checked against original mathematical papers where the exact equations matter. SciSpace sometimes reports a 2022 repository-ingest date or malformed author names; primary manuscript metadata governs.

## Six directly useful sources

### 1. Goldman — exact non-Abelian Gram diagnostic

William M. Goldman, *An exposition of results of Fricke and Vogt*, arXiv:math/0402103v2, 25 September 2005. Primary: https://arxiv.org/pdf/math/0402103v2 . Read §1.2 Eq. (5), §1.3 Eq. (8). The latter expresses the SL(2) commutator trace in the three pair trace coordinates. Its SU(2) restriction yields the exact staple identity `1−Tr([v_i^{-1}v_j,v_i^{-1}v_k])/2=2 det G_ijk`. The identity is classical; the ETD27 paired-background counterexample and routing diagnostic are newly worked out here. See `ETD28-FRICKE-GRAM-CONTROL.md` and its rational regression.

SciSpace: https://scispace.com/papers/an-exposition-of-results-of-fricke-58i109b7yf ; id `an-exposition-of-results-of-fricke-58i109b7yf`. Web refs available to parent after reopening: `turn465462799view0`, `turn244991545view0`.

### 2. de Forcrand–Jahn — global twist versus finite-lattice plaquette signs

Philippe de Forcrand and Oliver Jahn, *Comparison of SO(3) and SU(2) lattice gauge theory*, Nucl. Phys. B 651 (2003) 125–142; arXiv:hep-lat/0211004v3. Primary: https://arxiv.org/pdf/hep-lat/0211004 . Read Eqs. (6)–(19) and Appendix A's flat-holonomy description. Eq. (8) represents a Wilson twist sector using auxiliary signs subject to cube and winding-surface constraints. Eq. (16) gives the lift-independent plane product of plaquette trace signs. Cube monopoles mean the latter is not an exact closed-cochain invariant for unrestricted rough finite-lattice fields. Flat twist-eaters do carry twist in noncommuting lifted holonomies. This supports testing retained holonomy information after erasure, but does not prove that a high-probability decoder survives the ETD27 bands.

SciSpace: https://scispace.com/papers/comparison-of-so-3-and-su-2-lattice-gauge-theory-37nknh43ii ; id `comparison-of-so-3-and-su-2-lattice-gauge-theory-37nknh43ii`. Web refs `turn657853718view1`, `turn152832128view0`, `turn152832128view1`.

### 3. Kanazawa — what vortex control does and does not cover

Takuya Kanazawa, *Generalizing the Tomboulis–Yaffe Inequality to SU(N) Lattice Gauge Theories and General Classical Spin Systems*, Ann. Phys. 324 (2009) 1634–1665; arXiv:0808.3442v3. Primary: https://arxiv.org/pdf/0808.3442 . Read Theorem 2, Eqs. (26)–(28), and the discussion Eq. (43). Site reflection positivity and twist algebra bound Wilson loops of nonzero N-ality by the center-twisted partition functions. The same bound does not yield an area law for zero N-ality, as the author explicitly notes. Thus a single ETD scalar must not be promoted into coverage of the centered neutral physical Hilbert space. The actual large-volume vortex estimate remains an input.

SciSpace: https://scispace.com/papers/generalizing-the-tomboulis-yaffe-inequality-to-su-n-lattice-3r6sndglie ; id `generalizing-the-tomboulis-yaffe-inequality-to-su-n-lattice-3r6sndglie`. Web refs `turn657853718view0`, `turn152832128view2`, `turn152832128view3`.

### 4. Ito–Seiler — common-measure matching is a substantive estimate

K. R. Ito and E. Seiler, *Further discussion of Tomboulis' approach to the confinement problem*, arXiv:0803.3019v1, 20 March 2008. Primary: https://arxiv.org/pdf/0803.3019 . Read §3.2, Problems 1–3, and Theorem 2.2. The authors identify unestablished equality of the interpolation parameters in twisted and untwisted quantities, and an unjustified continuation from a local implicit-function theorem. They use weak-coupling U(1) behavior as a diagnostic. This is directly relevant to preserving the exact common radial and outer factors in ETD27; it does not give a substitute Wilson response bound or a general no-go for all renormalization schemes.

SciSpace: https://scispace.com/papers/further-discussion-of-tomboulis-approach-to-the-confinement-5glxinqpbe ; id `further-discussion-of-tomboulis-approach-to-the-confinement-5glxinqpbe`. Web refs `turn657853718view2`, `turn152832128view4`.

### 5. Della Morte–Giusti — signed projectors before averaging

Michele Della Morte and Leonardo Giusti, *Symmetries and exponential error reduction in Yang–Mills theories on the lattice*, Comput. Phys. Commun. 180 (2009) 819–826; arXiv:0806.2601v2. Primary: https://arxiv.org/pdf/0806.2601 . Read Eqs. (3.4), (3.7)–(3.13), and §4.1. Exact symmetry-projected kernels compose, opposite symmetry channels annihilate under sewing, and sector ratios admit multilevel integration. Section 4.1 explicitly treats the boundedness of a thick-slice ratio as an expectation based on spectral behavior, not as a derived weak-coupling uniform bound. Useful adaptation: preserve signed projected kernels and actual boundary law during a numerical ETD28 attack; it does not pay band occupation or physical mass-gap hypotheses.

SciSpace: https://scispace.com/papers/symmetries-and-exponential-error-reduction-in-yang-mills-9waodniboiow ; id `symmetries-and-exponential-error-reduction-in-yang-mills-9waodniboiow`. Web refs `turn895972261view0`, `turn120208042view0`, `turn120208042view1`.

### 6. Assaraf–Chevreau — exact exchange invariance, conditional efficiency

Roland Assaraf and Hilaire Chevreau, *Generalized exchange cluster algorithm to compute efficiently covariances and susceptibilities in Monte Carlo*, arXiv:2502.06578v1, 10 February 2025. Primary: https://arxiv.org/pdf/2502.06578 . Read §II.B Eqs. (8)–(16) and §II.C Eq. (17). The construction gives exact two-replica detailed balance for positive pair factors and the covariance estimator `(U1−U2)(V1−V2)/2`. Efficiency requires enough exchange domains; the paper does not equate its cluster geometry with a gauge-invariant physical correlation length. ETD27's four-link plaquettes require a separately proved hyperedge extension, and its raw-gauge-lock counterexample prevents borrowing a domain-count estimate.

SciSpace: https://scispace.com/papers/generalized-exchange-cluster-algorithm-to-compute-e9z6bdcx1oat ; id `generalized-exchange-cluster-algorithm-to-compute-e9z6bdcx1oat`. SciSpace author field is malformed; the names above come from the primary PDF. Web ref `turn926913167view0`.

## Additional specific controls consulted

* Dennis–Kitaev–Landahl–Preskill, *Topological quantum memory*, arXiv:quant-ph/0110143, https://arxiv.org/pdf/quant-ph/0110143 : minimum-weight recovery and nontrivial cycles. This motivates ETD11's half-error witness, but its independent-noise threshold cannot replace the ETD11 actual correlated-Wilson joint tail. The present work does not independently settle ETD11's reflection-positivity/dissemination premise.
* Vettorazzo–de Forcrand, *Electromagnetic fluxes, monopoles, and the order of the 4d compact U(1) phase transition*, arXiv:hep-lat/0311006v2, https://arxiv.org/pdf/hep-lat/0311006 : flux spreading and helicity response. Source discovery/abstract scope in this task; the orbit agent was sent the original PDF for any further use. It is a useful Abelian control, not an SU(2) band-occupation theorem.

## Sharp separation of what remains open

The source literature supports exact twist algebra, conditional integration, projector composition, and non-Abelian algebraic diagnostics. None of these sources establishes the real isotropic SU(2) occupation estimate for ETD27's fully erased bands. In particular: topology reconstructibility from retained observations, decay of the signed multiband average, and uniform physical spectral contraction are three different statements. Their quantitative implications must be proved on the original common Wilson law with its actual sector/source weights.

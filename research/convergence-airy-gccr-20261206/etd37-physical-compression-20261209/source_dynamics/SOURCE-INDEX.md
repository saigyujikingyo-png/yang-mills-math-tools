# Primary source and proof-read index

Status: PROVED-DRAFT adaptations. Sources supply the indicated mechanisms, not a proof of the original Wilson gap. Each SD trigger in TRIGGERS.md was recorded before its new primary retrieval. The executed history predates the late intake; no timestamps have been backdated.

| Event | Primary material actually retrieved and read | Exact proof scope used | Import limit |
| --- | --- | --- | --- |
| SD1 | Avramska-Lukarska, Hundertmark, Kovarík, Absence of positive eigenvalues of magnetic Schrödinger operators, CRC1173 preprint 2022/39. https://www.waves.kit.edu/downloads/CRC1173_Preprint_2022-39.pdf | Appendix C, Theorem C.1 and full product-rule proof, printed pp. 48–49 / PDF pp. 50–51 | Weighted IMS mechanism only; no magnetic-Schrodinger spectral claim transplanted |
| SD2 | Dolbeault, Esteban, Kowalczyk, Loss, Sharp interpolation inequalities on the sphere: new methods and consequences, arXiv:1210.1853. https://arxiv.org/pdf/1210.1853 | Section 1 equation (1), Theorem 1, section 3.1 and all section 3.2, Proposition 7 and integrations (7)–(9), discriminant and critical endpoint limit; pp. 1–2 and 5–8 | Unit-sphere scalar Sobolev constant; conditional tensorization and actual Wilson source return are proved here |
| SD3 | Douglas, On majorization, factorization, and range inclusion of operators on Hilbert space, 1966. University-hosted original scan: https://home.agh.edu.pl/~rudol/Operat/DouglasFactorizationLemma.pdf | Theorem 1 and its complete proof, pp. 413–414 | Bounded factorization/range inclusion; the Wilson magnetic congruence is derived here |
| SD4 | Faria da Veiga and O'Carroll, On Yang–Mills Stability Bounds and Plaquette Field Generating Function, arXiv:2205.07376v2. https://arxiv.org/pdf/2205.07376v2 | Section VI.2, complete proof of Theorem 1 including original periodic/free upper and lower bounds, PDF p. 33 | Their periodic upper bound drops periodic faces. The stronger ETD30 closing-tree count is separately inherited PROVED-DRAFT, not attributed to this paper |
| SD4 | Lüscher, Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories, DESY 76/54. https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf | Section II.B Proposition 1 with factorized kernel/positive character proof, section II.C Proposition 2 and trace-to-vacuum passage; PDF pp. 6–9 | Historical fermion/temporal-gauge framework is not copied wholesale; pure gauge projected cyclic trace is proved directly |
| SD5 | Biskup, Reflection Positivity and Phase Transitions in Lattice Spin Models, arXiv:math-ph/0610025v2. https://arxiv.org/html/math-ph/0610025v2#S5.SS3 | Section 5.3, complete Theorem 5.2 proof, normalized multilinear maximization, reflected Cauchy-Schwarz and induction, including closed blocks sharing boundary | Actual original Wilson site-plane reflection positivity and strict-interior face support are verified here; arbitrary source laws are not assumed reflection positive |
| SD5 | Faria da Veiga and O'Carroll, same original paper | Section VI.5, complete multireflection proof on original Wilson variables, PDF pp. 34–35 | Reflection mechanism only; local source-window ratio is the new adaptation |

## Bibliography-only and failed endpoints

The official Annals Beckner entry https://annals.math.princeton.edu/1993/138-1/p05 was retrieved for identification; no full Beckner proof read is claimed. The sphere proof actually used is the primary Dolbeault et al. derivation above. Douglas's AMS PDF endpoint failed; the complete original university-hosted scan was then read. Early SciSpace discovery was not used as a substitute for reading primary proofs.

## Inherited repository proof inputs

- ETD36 kinetic-image exponential tilt, with normalized K and true physical Perron root: inherited in SD1.
- ETD30 original periodic closing-tree partition bounds with n=3V+1 and m=3V-3: inherited PROVED-DRAFT in SD4 and SD5.
- ETD35/ETD36 growing-source, physical-source and signed-orbit scope: reviewed during initial dedup, not recounted.
- Late ETD36-LER TC1, TC2, TC5 and TC6: full relevant proofs read; dedup details are in LATE-ETD36-LER-DEDUP.md.
- TC5 radiative Maxwell control is inherited zero credit. No compact-U1 confinement conclusion is imported from it.

## Executable and review scope

The analytic proofs carry the infinite original model assertions under their stated finite-lattice hypotheses. checks.py supplies meaningful exact algebra/incidence checks and continuous Haar numerical diagnostics. It is not a proof by finite quadrature, Lean certification, full interacting Wilson Gibbs simulation or an independent external review. REVIEW-ROOT.md and REVIEW-SN.md are cold same-team reviews with zero event credit.

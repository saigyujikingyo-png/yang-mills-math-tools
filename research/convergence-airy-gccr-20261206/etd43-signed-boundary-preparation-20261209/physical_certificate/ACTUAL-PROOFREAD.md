# Actual proof-reading record

This record concerns original proof text actually read, not abstract-only
searches. Third-party PDFs are cached outside the repository packet and are
not republished here. All dates are 2026-12-09 UTC. Source reading, source
refresh and internal review earn no separate ETD event.

## Incoming complete proofs

At live baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`, read the complete
ETD42 main report, OPEN-INPUTS and README, then the complete 19,796-character
`boundary_dressed/REPORT.md` and 23,129-character
`infrared_dynamics/REPORT.md` in bounded excerpts. In particular BD2's full
continuous physical basis/shared-edge Casimir, BD3's complete positive tail
and actual interval acceptance, IR2's unequal Rayleigh/overlap scales and
IR5's global-resolvent full-state error budget have been read in full.

Also read complete PK3's 5,414-character exact unwhitened inertia proof,
including the arbitrary upper-Gram mixing of coefficient nulls. Later read
the complete ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM main report to check the
earlier fixed one-site three-commutator electric-sector result. PC1 does not
claim priority over its eight-center quartic/Agmon theorem; the geometries
and mechanisms are distinct. No earlier source code has been re-audited by
this stream merely by reading those reports.

## PC1 original proof sources

Trigger: **16:30:30**, recorded before targeted lookup in OBSTACLES.md.

1. Nicola Garofalo, *Two classical properties of the Bessel quotient
   I_(nu+1)/I_nu and their implications in pde's*,
   [arXiv:1810.09756v1](https://arxiv.org/pdf/1810.09756v1), 24 October 2018.
   PDF SHA256 `aa9586272295dcefbfa8e2b4041e838f3ef8fcf7e7abc1b4d97ed4d2b93a6add`.
   Actually read the entire Appendix 8 through Proposition 8.8, printed
   pp.33–40 (extracted lines 2170–2616), including the Riccati equation
   Lemma 8.3 and complete proofs of asymptotic Proposition 8.4, order bound
   Proposition 8.6 and monotonicity Proposition 8.8. Read completed by
   **16:31:50**. The transplanted fact is positivity, order decrease and
   argument increase of the relevant Bessel ratios, with nu>=1 safely inside
   the paper's nu>=-1/2 range. The paper's PDE claims are not used.

2. Batu Güneysu, *On generalized Schrödinger semigroups*,
   [arXiv:1109.0151v3](https://arxiv.org/pdf/1109.0151v3), 20 March 2012,
   Journal of Functional Analysis 262 (2012), 4639–4674.
   PDF SHA256 `d2ac6afb973cdfaf79a838d0df977b4856360603d56c738ede695a995c58e643`.
   Actually read assumptions and complete Theorem 2.11 proof (printed
   pp.9–11), complete Theorem 2.13 statement and proof (pp.12–13), and
   Appendix C.1 (pp.35–36), by **16:31:50**. The extracted mechanism is
   norm contraction of unitary fiber transport followed by the scalar
   positive kernel. Appendix C.1 itself delegates part of its proof; no
   claim to have independently read that delegated proof is made. Our
   application uses only the elementary unitary-norm part, fully proved in
   (PC1.3), and does not invoke that paper's Schrödinger theorem for Wilson.

Attempted primary H. Hess, R. Schrader, D. A. Uhlenbrock (1977), DOI
10.1215/S0012-7094-77-04443-X, but the retrieved 1,161-byte response was HTML,
not a PDF; pdftotext failed. It is **not counted as read**. The accessible
original Güneysu paper supplied the actual proof text used instead.

SciSpace discovery was actually used for the Bessel source, with paper URL
https://scispace.com/papers/two-classical-properties-of-the-bessel-quotient-i-nu-1-i-nu-3n8bkluxyu .
Search descriptions were not substituted for the Appendix proof.

## PC2 original proof source and repaired route

Trigger recorded in OBSTACLES.md at 16:35:17. Searches for a general
character covariance inequality did not establish such a theorem. No
unverified Ginibre-cone hypothesis is used. A guessed Euclid locator for
Ginibre's 1970 article returned HTML; no Ginibre original proof is claimed
as read or invoked.

Read Persi Diaconis and Laurent Saloff-Coste, *Comparison Techniques for
Random Walk on Finite Groups*, Annals of Probability 21(4) (1993),
2131–2156, Section 3 Theorem 1 and its entire proof, printed pp.2137–2138,
by 16:37:16. Author copy https://pi.math.cornell.edu/~lsc/papers/comp-fg.pdf .
PDF SHA256 `445c5081f64a079096cac6805ff07e447c5c875fc5f2ce70d07b50d23fcb8489`.
The proof's telescoping difference and Cauchy–Schwarz mechanism becomes
the exact unitary character cost (PC2.1)-(PC2.2). That global comparison
replaces the unproved high-character covariance, then the actual positive
Perron bridge law yields the complete winding-window/rank bound. The
finite-group random-walk theorem is not imported as a Wilson spectral bound.

### PC2 timestamp provenance correction

Metadata-only recheck at **2026-12-09 16:54:16 UTC**: the canonical PC2
trigger time is **2026-12-09 16:35:17 UTC**. The live clock call immediately
before appending the obstacle and making the targeted search returned that
time. The initial drafted obstacle text had `16:35:13`, a four-second
transcription error, not a separately observed trigger. During packet
preparation, the obstacle, proof footer and reading record were normalized
to the observed `16:35:17`; EVENTS.json was written with that same time.

This recheck found all four current files already agree: OBSTACLES.md,
PC2-COMPLETE-WINDING-WINDOW.md, EVENTS.json and this record. The present
addition records the reason explicitly and refreshes HASHES.sha256. It
changes no proof, code, result, event count or ordering: the actual obstacle
record still preceded targeted source retrieval. No mathematical check was
rerun for this metadata correction.

### Zero-credit Markdown correction

The PC2 Section 3 spectral-projector expression `1_[rho,1](L_N)` is now
enclosed in an inline code span, preventing Markdown from parsing its
brackets and parentheses as a link to a nonexistent file. This is solely
a formatting correction: no mathematics, code, results or event count
changed, no program was rerun, and HASHES.sha256 was refreshed.

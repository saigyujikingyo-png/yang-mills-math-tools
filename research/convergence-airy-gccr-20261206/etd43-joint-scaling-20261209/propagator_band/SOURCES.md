# Primary retrieval and exact reading scope

All retrievals below were performed in this active ETD43 task on 2026-12-09.
The source equations motivate mechanisms; our actual-Wilson returns and
their assumptions are proved separately in REPORT.md.

## PB1 — the positive coefficient obstruction

1. Uffe Haagerup and Pierre de la Harpe, *The numerical radius of a nilpotent
   operator on a Hilbert space*, Proc. AMS 115(2), 371–379 (1992).
   [Primary paper scan](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-haagerup/1990s/1992_The_numerical_radius_of_a_nilpotent_bounded_operator_on_a_Hilbert_space.pdf).
   Read Proposition 1 and its sine-vector proof, printed pp.372–373, and
   Theorem 2 and its Fejer–Riesz/shift proof, pp.376–377. Also inspected
   the preceding positive-matrix reduction of Theorem 1; no use is made of
   its equality rigidity. Mechanism: the Hermitian part of a finite shift
   has the explicit path spectrum. REPORT §3 derives the kth-coefficient
   version by residue classes, then applies the actual charge law.
2. Linda J. Patton and Mihai Putinar, *On multivariable Fejer inequalities*,
   author preprint dated September 20, 2005.
   [Author PDF](https://web.math.ucsb.edu/~mputinar/fejermultivarrev.pdf).
   Read §1 pp.1–2, especially equation (3), the Egervary–Szasz bound for
   every coefficient, and the factorization/numerical-radius explanation.
   This was a cross-check of the exact floor in the denominator. The
   multivariable theorem is not transplanted or claimed independently
   verified; the proof used here is the elementary single-circle one.

PB1 inherits the original-magnetic orbit block and atom bound from
[CBDV BA3](../../etd40-dressed-boundary-20261209/boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md),
and the explicitly stated vacuum curvature input of ETD39. Those results
are not counted again.
The primary shift theorem alone supplies no Wilson occupation or mass gap.

## PB2 — the signed correction

3. Yuguang Wang and Feilong Cao, *Approximation by Boolean Sums of Jackson
   Operators on the Sphere*, arXiv:1409.3923v1 (13 September 2014).
   [Primary version](https://arxiv.org/pdf/1409.3923v1).
   Read Definition 2.1, equation (2.4), and the complete direct-estimate
   proof of Theorem 4.1, equations (4.13)–(4.15), pp.8–9 of the PDF.
   The multiplier statement in Lemma 3.4 was read for orientation; the
   source credits that lemma elsewhere, so it is not recorded as a proof
   audit. The needed circle/commutator argument is independently supplied
   in REPORT §4; neither the source's sphere theorem nor its inverse and
   saturation assertions are assumed for the Wilson operator.

SciSpace discovery was actually used. The focused query was “What are the
direct approximation estimates for Boolean sums of Jackson operators proved
by Yuguang Wang and Feilong Cao?” It returned the arXiv paper and a 2011
journal entry. The [SciSpace discovery record](https://scispace.com/papers/approximation-by-boolean-sums-of-jackson-operators-on-the-4jg3vxqe87)
was followed by the primary arXiv PDF above. The apparent date difference
is not used to identify a latest mathematical version. An earlier broad
Fejer/phase-averaging query did not itself provide the proof used here.

## Paid internal mechanisms and no duplicate counts

Read ETD36 `ETD36-KINETIC-TILT-SPATIAL-CUT.md` R1–R3; ETD42 root
BW1 §2, all of BW2–BW4; and CBDV BA3. The Bessel tilt, one-step Jackson
kernel, moment constants, specific one-face sharpness and cactus comparison
are inherited and count zero. PB0 is explicitly a zero-count extension of
the existing operator-moment mechanism to the full positive power.

The three-laboratory/public-community source discipline is reused through
the repository's existing RESEARCH-SOURCES cards: exact source scopes and
normalization, explicit failure/assumption ledgers, and a separate
construct–verify–repair pass. The root is responsible for this round's live
OpenAI/Anthropic/Google/community refresh. This folder does not claim new
model invocations, outside human review, a Lean replay, or verification of
an entire external paper because a catalogue or PDF was opened.

## Final local novelty check

Searched prior repository Markdown for Boolean-sum, Egervary/Fejer
coefficient and nilpotent-radius mechanisms. The matches before this
packet were unrelated Boolean-channel discussions and the inherited BW
coefficient checks. No previous actual-Wilson version of PB1 or PB2 was
located. This is a repository deduplication check, not a mathematical
priority claim or an additional research event.

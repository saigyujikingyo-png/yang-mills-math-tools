# Root attack tickets — ETD40 boundary charge coherence

Baseline: live research head `e1a424c19cc205fcf4473c560eec08178b52f046`, resolved 2026-12-09. Target: P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING. Every physical mass-gap claim remains OPEN.

## BW1 — thermal labels without thermal off-diagonal coherence

Attempt: retain all actual boundary-charge labels but delete distant off-diagonal charge blocks, so that a spatial solver only communicates a narrow charge band.

Obstacle recorded before primary retrieval: ETD39's lower support theorem only controls diagonal label masses. It does not justify dephasing the state/operator. A partial center phase changes crossing curvature without changing label probabilities (parallel BC chain). Need a quantitative original-Wilson obstruction to subthermal coherence width, not merely a single wrong phase or a diagonal low-label cutoff.

Candidate return: combine actual kinetic high-charge tails with ETD39's full-window uncertainty, uniformly over arbitrary charge bins of width w, then test positive Fejer-banded channels. Keep complete multiplicities and physical sectors. Full-window lower result inherits ETD39/SD5 assumptions.

## BW2 — construction with a paid coherence-band error

Attempt: use a positive phase-average with finite Fourier support to retain a coherent charge band. The Fejer first-moment estimate incurs a logarithm and a first-derivative square-root error.

Obstacle: an uncontrolled band deletion is not positivity preserving, and pointwise matrix-entry errors do not give an actual Perron-relative norm error. Need an original-operator estimate that retains all crossing magnetic terms, with no inverse unknown vacuum and no assumed physical gap.

Candidate return: actual kinetic tilt gives full operator charge second/fourth moments; a positive Jackson phase kernel has finite Fourier support and second phase moment O(w^-2). The symmetric average cancels the first commutator, giving an actual norm error O(beta/w^2), before any source restriction. This construction is not itself a mass-gap mechanism.

Later triggers will only be added if they arise from an actual failed estimate; direct corollaries, source refresh, review and replay do not add events.

## BW3 — can a fixed thermal coherence band be physically accurate?

After BW2's first executed continuous SU(2) check, w=4 sqrt(beta) gave a nonvanishing operator error (about 0.01767 as beta grows). Thus its good one-step Perron reserve was not a vanishing physical-time approximation. The candidate repair was to argue that the beta/w^2 estimate is merely crude; the actual diagnostic contradicts that hope.

New return to attempt: on the actual filled-square continuous Wilson operator, pass the known fixed-graph cold limit through the Jackson charge multiplier, identify its limiting positive kernel, and calculate the true leading Perron-root loss for large scaled width. This is a sharpness/control theorem for the new approximation, not a repeated proof of the pre-existing cold spectrum.

## BW4 — is the many-switch bandwidth cost only a triangle-inequality artifact?

BW2's actual estimate costs beta times the sum of inverse squared bandwidths. BW3 proves a one-switch loss, but does not show whether correlated Gauss couplings could remove or amplify an extensive loss. A product of independent class-function models would not answer the original-law question, because the complete rooted-loop angular sectors and the retained bridge conjugation law are missing.

New obstacle recorded before the extra primary reading: on the exact connected filled cactus inherited from NR3-D, show that the largest filtered rooted-cell eigenvalue is actually in its class sector, without silently projecting every loop independently. Then retain the genuine correlated tree/Gauss operator and determine the complete physical Perron cost of simultaneous charge-coherence filtering. The nontrivial step is a uniform angular-sector comparison of the actual continuous magnetic integral, not another proof of factorization or the known cell cold spectrum. If it succeeds, it will test the necessity of the many-switch error budget on a valid connected Wilson control; it will not compare that graph to the four-dimensional lattice.

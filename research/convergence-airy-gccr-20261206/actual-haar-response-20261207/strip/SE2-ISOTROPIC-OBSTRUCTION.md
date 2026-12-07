# SE2 — the CI2 Ising envelope loses isotropic amplification

Status: **PROVED-DRAFT** with exact finite cohomology controls. This is a theorem about the reference **upper bound**, not a no-go theorem for Wilson SU(2).

## Actual trigger and source return
SE1 doubles the cross area4→8 and at β=.5 increases a passing square longitudinal size16→98; at .75 the comparable passing sizes46→920. More finite transfer optimization cannot answer whether this estimate survives increasing all four lattice directions together. Retrieve Lebowitz–Mazel, *Improved Peierls Argument for High Dimensional Ising Models*, arXiv:cond-mat/9809158v1, §2 pages3–5: connected dual plaquette contours, compatibility, and contour removal. Their source theorem is on the infinite lattice/plus boundaries and uses its own coupling convention. We derive the torus homology and explicit constants below, rather than import a boundary theorem.

## Statement
For the ferromagnetic three-dimensional reference graph on a rectangular torus with lengths `(N0,N1,N3)` at coupling J≥0, write

`P=Z(0,0)+Z(1,0)`, `W=Z(0,1)+Z(1,1)`, `r_I=(P−W)/(P+W)`.

Let V=N0N1N3, A_min=min(N0N1,N0N3,N1N3), q=exp(−2J). If48q<1, define

`S_* = (3V/48) (48q)^{A_min}/(1−48q)`.

Then

`r_I ≥ max(0, 2exp(−S_*)−1) ≥ max(0,1−2S_*)`.

Consequently if2S_*≤1,

`r_I^{N2} ≥1−2N2 S_*`.

The first max uses the existing positive projected reference ratio; the second bound can be used without it whenever its right side is positive. This supplies a directly quantified degeneration of CI2's Wilson upper bound `b_Wilson≤r_I^{N2}`.

## Proof with every homology sector retained
An unsatisfied-bond cochain has form `v=δσ+t_τ`. It is a closed dual2-chain with homology τ. Conversely each such chain has exactly two spin lifts. Thus every boundary-sector partition function has the common factor `2exp(J|E|)` times

`Q_τ = Σ_{closed dual chains Γ:[Γ]=τ} q^{|Γ|}`.

There are three twist coordinates in this reference3D graph; P and W use the specified four, but we keep all eight classes in a domination argument.

Connect dual plaquettes when they share a dual edge. Because Γ is closed mod2, every connected component is itself closed: a dual edge cannot be shared by two disconnected components. Remove **all components whose homology is nonzero**. What remains Γ0 is homologous to zero. The map from Γ to `(Γ0, collection of removed components)` is injective, and the weights factor exactly. A chain in a nonzero homology class must have at least one removed component. Therefore

`Σ_{τ≠0}Q_τ / Q_0 ≤ Π_{C connected closed,[C]≠0}(1+q^{|C|})−1 ≤exp(S)−1`,

where `S=Σ_C q^{|C|}`. No attempt to remove just one interface while keeping the original τ-sector is made; that would give a wrong denominator. Since W≤Σ_{τ≠0}Q_τ and P≥Q0, `W/P≤exp(S)−1`, proving `r_I≥2exp(−S)−1`.

There are3V possible root dual faces. A dual plaquette has at most12 neighboring plaquettes. Fix a total order and assign each connected a-face set its canonical rooted spanning tree. An ordered tree has at most `Catalan(a−1)≤4^{a−1}` shapes, and at most12 choices for each embedded child. Thus the number of connected a-face sets is at most `3V·48^{a−1}`. Counting many nonclosed sets only enlarges the bound. A homologically nonzero dual2-chain has at least A_min faces: its nonzero flux through any direction forces odd intersection with every parallel coordinate1-cycle, giving at least the perpendicular area. Sum the geometric series to obtain S≤S_*.

Finally `(1−2S_*)^{N2}≥1−2N2S_*` for nonnegative1−2S_*.

## Exact numerical calibration and physical scope
At J≥2.1, a rational positive Taylor sum proves `exp(4.2)>64`, hence q≤1/64. On an isotropic N×N×N reference with N2=N:

| N | certified upper bound for `1−r_I^N` |
|---|---|
|8 |2.066574e−5 |
|16 |3.397296e−28 |
|32 |6.057643e−123 |

These are **upper bounds on the loss of the reference envelope**. Thus on a16^4 Wilson lattice at β≥2.1 the particular CI2 estimate is at least `1−3.4e−28`, effectively the trivial upper bound1. This does not say the actual Wilson b is close to1.

More generally, if all physical lengths are fixed and N_i≈a^−1, then N2V grows polynomially whereas A_min≈a^−2. For any eventual J>(log48)/2 (in particular bare J→∞), `N2S_*→0`. The uniform Ising-envelope amplification therefore cannot close the physical refinement gate. Retaining genuinely non-Abelian private spin information or an actual coarse-law distribution is indispensable for this route.

`surface_obstruction.py` exhausts all1024 closed edge-cochains on the2³ reference cell complex, checks component closedness, homology, minimum area4, and injectivity of removing all nontrivial components. It checks the exact rational partition-product inequality at q=1/64 and the stated rational large-N bounds. This is a finite regression of the general proof, not a lattice Monte Carlo.

The next trigger is precise: can one replace the graph-Ising comparison by an automatic O(4) amplitude rebate J→J/4 after integrating private Haar spins? SE3 tests that claim under the actual Wilson frozen-boundary class.

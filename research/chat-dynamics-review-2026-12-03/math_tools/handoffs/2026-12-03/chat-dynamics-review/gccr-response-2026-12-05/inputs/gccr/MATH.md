# COL-66–68 — Gauge-covariant coercivity renormalization (GCCR): exact orbit-cell omission, target-energy Schur flow, and powered probability flow

2026-12-05 UTC. Parent 5cd22b4e7bf78b493efe3ad97aec767375eaf052. Parallel PR #1 53b26a35da57f8c63ce85313de5b66934588c851 rechecked; convergence audit, COL-21 original Wilson physical transfer, COL-59 thin-map obstruction, COL-60–65, and the parallel actual finite-label theorem remain pinned inputs. GCCR is a proposed project name, not a claimed established new theory or worldwide priority. The first step here is a direct original-law derivation; subsequent Schur and Markov recursions are exact mathematical comparison mechanisms with explicit missing inputs. No new weak-coupling collective lower, actual Wilson production, Fable invocation, independent proof audit, Lean or continuum construction.

## COL-66 — A single physical orbit slice already supplies an all-source fast omitted space

### Actual positive kernel and invariant labels

At a finite ordinary SU(2) spatial lattice let x=(x_e) be unit quaternions, m the product Haar pushed to the compact spatial gauge-orbit space. Let beta>0 (beta=0 is immediate with constant electric kernel), M(x)=exp(beta S_sp(x)/2) in the previously fixed ordinary isotropic convention. On the invariant space the positive transfer has the kernel
    T_phys(x,y)=M(x) Kbar_beta(x,y) M(y),
    Kbar_beta(x,y)=int_G exp(beta sum_e x_e·(g y)_e) dg.
This is the original gauge projection, not a substituted independent-link transition. The positive raw electric kernel is positive type; gauge averaging is a commuting orthogonal projection. The positive Perron vector psi is invariant, T_phys psi=t0 psi. Ground-state normalization gives P self-adjoint positive Markov on L²(pi), pi=psi² m, with symmetric strictly positive density relative to pi proportional to M(x)M(y)Kbar_beta(x,y)/(psi(x)psi(y)). Work on centered invariant sources (ordinary physical sectors, not just a chosen neutral dictionary). The unknown factors of one endpoint cancel from cross ratios.

On the quotient define d1([x],[x'])=inf_g sum_e |x_e-(g x')_e|, using quaternion Euclidean chord norm. This is a metric because the compact gauge group acts by isometries; the infimum is attained. It is used on the CURRENT cutoff, not by composing bare thin paths across refinements. Choose any finite measurable partition into cells of d1 diameter <=delta, discarding zero-pi-mass cells. Let B=C(X), Qw=E[w(X)|B], Q*=J be the isometric injection Jf=f(C(X)), and E=JQ an orthogonal projection on the centered physical space. O=I-E, QJ=I. All labels are invariant; no raw gauge orientation and no gauge averaging of a label source after it is chosen.

For arbitrary y, aligning x' to x by a gauge changes no kernel value and gives
    |log Kbar_beta(x,y)-log Kbar_beta(x',y)| <= beta d1([x],[x']).
The bound follows pointwise inside the group integral from |(x_e-x'_e)·(gy)_e|<=|x_e-x'_e|. Thus for x,x' in one cell the log cross-ratio diameter of the actual P kernel is <=2 beta delta. No exterior or global gap hypothesis. The same proof holds for a compact unitary link representation with corresponding normalized bounded electric pairing and metric constants; in particular it is not an SU(2)-specific mass production mechanism.

### Relative conditional channel lemma (all functions)

For any positive two-variable law whose log cross ratios have absolute value <=Delta, both conditional channels have row TV diameter <=theta=tanh(Delta/4). Indeed for normalized densities with likelihood ratio in [l,u], u/l<=exp Delta, the secant bound for |r-1| with E r=1 gives TV<=(1-l)(u-1)/(u-l), maximized at l=exp(-Delta/2), u=exp(Delta/2), yielding theta. Normalizing rows or restricting one coordinate to a cell leaves cross ratios unchanged. The same argument applies to the reverse channel.

For bounded centered f on one variable, its conditional expectation through either direction contracts oscillation by theta. The round trip A*A is positive self-adjoint on its centered L², preserves constants before centering, and its nth iterate has oscillation <=theta^(2n) osc f. Centering bounds its sup norm by this quantity. Spectral moments <f,(A*A)^n f> and nth roots imply spectrum <=theta² on every such f; density of bounded functions extends the bound to centered L². At theta=0 the channels on centered functions vanish. This proves the squared maximal correlation bound, with no dimension factor. Apply to the original pair conditional on C(X)=b. Its reverse channel restricts X to b; its forward channel uses the true full Y. All laws are normalized actual conditional laws, not a product approximation to the spatial Gibbs density.

Consequently for every w,
    Var(w(X)|B=b) <= (1-theta²)^-1 E[Var(w(X)|B=b,Y)|B=b].
Average b and use conditioning plus the actual reversible path:
    E Var(w(X)|Y)=||w||²-||Pw||²=<w,(I-P²)w>.
Thus, with theta_delta=tanh(beta delta/2),
    O <= (1-theta_delta²)^-1 (I-P²)
      <= C_delta (I-P),   C_delta=2 cosh²(beta delta/2).         (66.1)
This is a new single-slice all-source omission proof in the project. The stronger first inequality is essential. It implies for any u in ran O
    ||P u||² <= theta_delta² ||u||², ||P O||<=theta_delta.       (66.2)
For beta delta=1, C_delta=2.543080634815... and theta_delta=.46211715726... . The old strip observation has coarser per-link cells, so the two price constants cannot be compared without comparing actual observations. This result does not replace the old finer-mechanism signed-response theorem or bound collective retained eigenvalues. More generally the same lemma holds for any actual reversible positive Markov kernel with a uniform within-cell cross-ratio cap, regardless of its Gibbs representation.

### Constructible invariant partition and cardinality audit

Use a deterministic spatial spanning tree solely to choose a representative with tree links equal to 1. There are M0=E_sp-V+1=2V+1 remaining SU(2) coordinates; a common root conjugation remains and is quotiented. Any two such representatives differ in d1 at most the sum of chord differences of their non-tree entries. A product of eta-nets on S³ covers the orbit space within M0 eta, and a nearest-net partition (ties by frozen index) has d1 diameter <=2M0 eta. Existence needs no smooth global section. For 0<eta<=1, a normalized Haar chord ball of radius eta/2 has probability at least (eta/2)^3/48 (use imaginary coordinates on the positive hemisphere). Disjoint balls in a maximal eta-separated net give at most 384 eta^-3 points per factor. Thus eta=delta/(2M0) gives a partition with at most (384 eta^-3)^M0 cells. At beta=8, 4³, delta=1/beta, M0=129, eta=.000484496124..., log10 of this upper bound is 1616.1714... . In contrast the previous convergence audit's complete raw 844-slice cell slab has at least 10^694473 raw combinations for its specified scheme. These are an upper for one new construction and a lower for the previous raw representation, not actual minimal label ranks or an assertion of feasible enumeration. Even this one-slice table remains huge. No dimension reduction to fixed physical macro cells is proved by these nets.

A practical distinction from the former randomized strip observation: for these deterministic invariant cells, K_n=QP^nJ is exactly the stationary original pair of label times separated by n. K_0=I on the centered labels. There is no need for independent extra conditional windows or a separate endpoint gauge randomization. Finite thermal circles still differ from the true stationary path; the old physical trace and relative bias conditions apply. Do not call unverified overlapping raw slab statistics exact vacuum K_n.

## COL-67 — Energy-dependent exact elimination and a finite positive return-kernel certificate

### Target gap, not an uncontrolled effective Hamiltonian

Fix desired one-step loss lower epsilon in (0,1), zeta=1-epsilon. For a target physical mass Delta one can take epsilon=1-exp(-a Delta), or test a smaller conservative loss threshold. Let theta be a certified bound from (66.2) and assume zeta>theta. Split the centered physical space as ran E (identified with labels by J) plus ran O. Write
    K_1=Q P J, A=O P O restricted to ran O, F=O P J.
Then 0<=A<=theta I, ||F||<=theta by (66.2). Define
    S(zeta)=zeta I-K_1-F*(zeta I-A)^-1 F.                     (67.1)
All adjoints use the actual pi and label nu inner products; matrices may be represented with probability weights or in orthonormal coordinates. The omitted pivot zeta I-A is strictly positive independently of an assumed gap. For w=Jr+v, v in ran O, completion of squares gives
    <w,(zeta I-P)w>=<r,S(zeta)r>
       +||(zeta I-A)^(1/2)[v-(zeta I-A)^-1 F r]||².
Thus
    P<=zeta I on the entire centered physical space iff S(zeta)>=0. (67.2)
The new renormalized object is an energy-dependent Schur complement, not necessarily a Markov kernel or a local action. This is the ordinary Feshbach/Schur principle with an actual new original-Wilson pivot price. It retains all cross terms; no assumption P commutes with E. Its derivative is
    S'(zeta)=I+F*(zeta I-A)^-2 F,
the norm Gram of the harmonic extension at this energy. In particular it is >=I, <=[1+theta²/(zeta-theta)^2]I for this first step. Do not identify S(1) alone as a normalized physical Hamiltonian or drop this energy-dependent norm term when shifting the target.

### Read the full return cost from short actual label moments

Set K_n=QP^nJ and define B_1=K_1, B_j=F* A^(j-2) F for j>=2. Each B_j is positive self-adjoint because P>=0. For n>=1 expand the intermediates I=E+O in P^n and classify by the first return to E:
    K_n=sum_(j=1)^n B_j K_(n-j),  K_0=I.
Order matters even though each individual B_j,K_n is symmetric in its natural Hilbert metric. Hence
    B_n=K_n-sum_(j<n) B_j K_(n-j),
    B_2=K_2-K_1²=F*F.
This is the exact discrete return/memory operator, not an assumption of a Markov label sequence. No random independent observation at each step is inserted. The coefficient matrices can be computed entirely from the original stationary deterministic-label pair tables, retaining signed products. The infinite omitted-space correction in (67.1) becomes
    F*(zeta I-A)^-1F=sum_(j>=2) zeta^(1-j) B_j.
For N>=1 take N terms (j=2,...,N+1). Let S_N=zeta I-K_1-sum_(j=2)^(N+1) zeta^(1-j) B_j. Then
    0<=S_N-S(zeta)<= [(theta/zeta)^N/(zeta-theta)] B_2
                          <= [theta²/(zeta-theta)] (theta/zeta)^N I. (67.3)
The sharper first price uses the actual return Gram B_2. Proof: tail is F* (A/zeta)^N (zeta I-A)^-1 F, bound by positive functional calculus. No volume factor or factor from the number of labels. Therefore S_N minus the certified positive tail upper >=0 is a finite all-source gap certificate, PROVIDED the full retained matrix and its errors are enclosed. The norm bound can also replace B_2 by its actual upper Gram. A finite set of selected source correlations does not give this all-label certificate. Recursively forming B_j from noisy K_j may amplify errors; exact algebraic tail bound does not control the statistical/discretization error. Use joint interval enclosures or a proven stable positive block-Krylov method with the same full Gram; no such algorithm claimed implemented.

For theta=tanh(.5), epsilon=a (illustrative units, not an actual running trajectory), to make scalar tail <=.1a one needs N=11,20,29 at a=10^-3,10^-6,10^-9 respectively (conservative numerical forecasts, no simulation). Max bare lag N+1. Thus when theta is bounded away from 1, a logarithmic number of original contact lags suffices for this OMITTED return-tail budget, rather than 1/a physical propagation lags. The leading retained collective spectral margin can still be O(a) and hard to enclose. This is not a proof of cheap overall computation or a positive margin.

### Exact nested coarse energy flow, with explicit pivot test

Choose nested deterministic invariant partitions of the SAME original lattice slice, each coarser partition a function of the preceding one. Let E_j be their nested decreasing orthogonal projections, O_j=I-E_j. Start with zeta I-P. If each parent partition has actual within-cell log cross-ratio cap Delta_j with theta_j=tanh(Delta_j/4)<zeta, then the direct omitted block on ran O_j has lower >=zeta-theta_j by (66.2). Schur-eliminate successively only the orthogonal complements between the nested spaces. The effective form at any level equals the direct Schur complement of zeta I-P onto that retained space, by the variational characterization as the infimum of the original quadratic form over all omitted coordinates. More explicitly, the pivot on ran(E_j-E_(j+1)) in the previous effective form is >=zeta-theta_(j+1): any candidate original lift of such a vector with all earlier omitted coordinates added belongs to ran O_(j+1), and has original norm at least the retained norm. Thus its original energy is >=(zeta-theta_(j+1)) times that norm squared before taking the infimum.

Consequently if the stated pivot tests hold, positivity of the terminal effective matrix is exactly equivalent to original physical gap at the target. No product of lower-bound losses through the successive Schur steps. Schur associativity itself is classical; the contribution is an original-law orbit-cell floor and positive finite contact representation. The bound can fail for big parent cells; it is not claimed that actual physical-scale parent cells meet theta_j<zeta, let alone a fixed pivot margin. The coarse kernel cannot be assumed Wilson-local. Need actual energy-relative estimates when changing cutoffs and an original collective terminal positivity proof. Gauge-invariant partition at one cutoff does not evade COL-59 for composed bare path maps across cutoffs.

## COL-68 — Complementary positive Markov coarse flow and physical clock budget

If one prefers actual Markov effective models rather than energy-dependent Schur complements, a different exact inductive sufficient criterion is available. It is not an approximation equality to original physical transfer powers.

Let P_0=P on the original centered physical space, with constant included for Markov statements. At level j take a deterministic invariant coarsening Q_j with isometric J_j=Q_j*. Define
    P_(j+1)=Q_j P_j^(m_j) J_j,  m_j positive integer.
Each new operator is an actual positive self-adjoint Markov contraction on its own exact pushed-forward equilibrium law. It is an engineered recursive compression; generally it is NOT Q_all P_0^(prod m_i) J_all. Do not assume equality of semigroups, or apply the original microscopic Wilson action to P_j without deriving its effective density.

Within a parent cell of the jth actual model let the cross-ratio diameter of P_j's kernel be <=Delta_j. COL-66's general conditional argument gives
    I-J_j Q_j <= C_j (I-P_j),
    C_j=2 cosh²(Delta_j/4).
For any positive kernel, powers cannot increase a row-pair projective distance: the ratio at an output is a weighted average of previous ratios with common positive output kernel. Averaging rows over children of a parent and columns over the next observation also preserves a common parent cross-ratio bound, by integrating the cross-multiplied inequality over the four variables in their actual conditional base measures. Hence any bound on the original kernel's cross ratios for all original points in a chosen parent cell persists through earlier powers and nested averaging. This yields one sufficient explicit price from the original d1 metric, but it may be too costly for genuine large spatial cells. One can instead certify a sharper diameter directly for the new kernel, a specific effective collective comparison problem. Do not assume such improvement.

Let rho_j=||P_j|| on its centered space (if zero-dimensional use norm zero). The existing abstract loss-priced compression theorem gives
    rho_(j+1) >= rho_j^m_j [1-C_j(1-rho_j)]_+,
    1-rho_(j+1) <= (m_j+C_j)(1-rho_j).
Proof of the latter uses Bernoulli and positivity, including the case the right side >=1. Therefore a terminal rho_J<=r_*<1 yields
    gap H_phys,0 >= (1-r_*)/[a prod_(j<J)(m_j+C_j)].
Set H_clock=a prod m_j, the intended physical time of this proof comparison. If H_clock<=h_*<infty and sum C_j/m_j<=B_* uniformly, then
    gap H_phys,0 >= (1-r_*) exp(-B_*)/h_* .                  (68.1)
This is an explicit error/time budget; selecting m_j large can pay projection costs, but changes the physical clock, and many constant m_j with C_j>=constant need not work. Need verify the scale schedule on the actual refining family, and no new physical time is assigned by fiat to arbitrary auxiliary updates. The terminal collective positive bound remains open. Prefer the exact fixed-zeta Schur route when valid pivots and reliable contact moments are available; use the positive Markov flow when a real effective kernel comparison and controlled total time can be proved. These are alternatives, not two mandatory steps.

## Non-Abelian calibration — what would be a genuine terminal mass-generating mechanism?

The preceding omission and transfer arguments also apply to abelian positive compact-group kernels. They therefore cannot by themselves generate SU(2) mass. A candidate terminal mechanism is transverse quantum confinement of commuting valleys, as in classical work on finite-volume Yang–Mills/Schrodinger operators (Luscher 1983, Simon 1983). The following separate model is a calibration, NOT the marginal or Hamiltonian of the original Wilson theory.

For unit quaternions U,V with imaginary parts u,v,
    1-Re(U V U^-1 V^-1)=||UV-VU||²/2=2|u cross v|².
In a spatially constant-link configuration, actual Wilson spatial plaquettes have these commutator defects. But that restriction is a Haar-null subset in the original field theory and cannot replace its full action. Consider instead the standard reduced bosonic model on R^(3d), d>=2,
    H_model=-kappa sum_i Delta_i + nu sum_(i<j) |x_i cross x_j|²,
kappa,nu>0, with common adjoint SO(3) invariant sector. There are classical flat directions of simultaneously commuting x_i. Split half the kinetic energy into the ordered pair forms
    -(kappa/[2(d-1)]) Delta_j + (nu/2)|x_i cross x_j|², i!=j.
Fix x_i: the two transverse coordinates of x_j are a harmonic oscillator, with bottom sqrt(kappa nu/(d-1)) |x_i|; the axial kinetic term is nonnegative. Summing the pair inequalities yields
    H_model >= -(kappa/2) Delta + sqrt(kappa nu (d-1)) sum_i |x_i|.
The right side has compact resolvent by standard confining Schrödinger form compactness (tail control plus Rellich on bounded regions). The model nonnegative closed form is then also compactly embedded in L². Positivity improving heat semigroup on connected Euclidean space gives a unique positive ground state, invariant by common rotations. Discreteness and simplicity give a positive ground-subtracted gap; restricting to invariant states does not lower it. Rescaling x=(kappa/nu)^(1/6)y gives gap_model(kappa,nu)=kappa^(2/3)nu^(1/3) gap_model(1,1) at fixed d. In the corresponding unconfined Abelian Lie-algebra free model the cross products vanish and the free Laplacian does not have such discrete bound states. This illustrates an actual noncommutative fluctuation mechanism, not a claim about compact U(1) on a finite torus.

The missing link to ordinary Wilson is VERY substantial: obtain a controlled actual block effective operator including nonzero modes, large fields, all topological/holonomy sectors and the true Perron normalization. An absolute lower on an unshifted model Hamiltonian is not a lower on the physical excitation gap. A sufficient future comparison at a retained terminal stage is e.g. S_terminal(zeta)>=c D_model-epsilon_err I in a correctly identified complete centered space, with c gap(D_model)>epsilon_err and the true vacuum matching; or an equally strong direct original-law positivity. No such comparison is provided. Do not extrapolate small-volume zero-mode mechanics to a large fixed physical box. This candidate makes the necessary non-Abelian input explicit and is a diagnostic for future analytic/compute attack, not evidence for a proved Wilson mass.

## Validation and actual unresolved gate

The final exact rational checker (executed in the available JavaScript tool, stored function unchanged) passed 1,648 assertions. Twelve finite strictly positive reversible Gram-generated kernels: within-cell cross-ratios and row TV, operator omission, fast omitted norm, deterministic projection, positive return matrices, noncommuting recursion, target-energy Schur equivalence and tail (17 positive and 7 negative actual finite decisions), nested Schur consistency and pivots, positive powered compressions and parent cross-ratio preservation. Also exact scalar clock/massless binary controls and rational SU(2) quaternion commutator and oscillator scaling arithmetic. These do not prove the continuous probability or Schrödinger arguments; they are finite tests. No actual Wilson label matrix, spectrum margin, RG error, production chain, external audit or Lean.

The first actual-law fast omission (66.1–2) and exact return comparison (67.1–3) are the principal new supports removed. The decisive next work is to derive physical-scale coarsening with actual controllable pivots and terminal collective positivity, using a non-Abelian mechanism that cannot also prove a gap in a massless model. Do not make the terminal comparison a new assumption described as a solution. Continuum existence, phase, volume, matching and all required groups remain separate.

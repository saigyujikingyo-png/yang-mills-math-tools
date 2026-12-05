# COL-11 — Nonlinear raw holonomy blindness INSIDE the physical low band

2026-12-04 UTC. Direct original finite ordinary Wilson comparison, strengthening [DYN-01/03](../dynamics-perimeter-bernstein-1204/README.md) from linear vacuum-to-low-band overlap to a bounded multiplication observable compressed between ANY two low-energy states. Motivation from the Gaussian scan obstruction and known difficulty of coherent non-Abelian multigrid updates (Grabenstein–Pinn, https://arxiv.org/abs/hep-lat/9406013). We prove an explicit limitation of coarse coordinates built only from naked thin holonomies. It is not a massless example or a proof of a physical gap. Standard perimeter estimates and Peter–Weyl/Bessel formulae are prior art; no worldwide priority assertion.

## 1. Exact conditional mixing of a long holonomy, independent of the environment

Let C be an edge-simple central spatial loop. Pick k≥1 of its edges that share no spatial plaquette. In the true original Wilson path law, conditioned on all other links at all times F, these k quaternions are independent tilted Haar, each with r_e≤6β (four spatial plus two temporal staples). Temporal gauge representative is the one justified in COL-01 and Codex endpoint audit; for one-slice releases one can also work in the original link path keeping the actual temporal links fixed. This conditioning contains the full next spatial slice.

Each conditional law is a left translate of the central SU(2) probability f_r(q)∝exp(r Re q). Its inverse orientation is a right/left translate of the same central law. For irrep degree l≥0 (dimension l+1), normalized convolution multiplier is
    α_l(r)=I_(l+1)(r)/I_1(r)
with limit α_0(0)=1, α_l(0)=0 for l≥1. This follows by integrating the SU(2) character sin((l+1)θ)/sin θ against e^(r cos θ) sin²θ, or [DLMF Bessel identities](https://dlmf.nist.gov/10.29). For n≥1, the integral representation of I_n (DLMF 10.32.2) and derivative of r^-n I_n give
    I_(n+1)(r)/I_n(r)= E_r t
under weight proportional to e^(rt)(1−t²)^(n−1/2) on [-1,1]. It is in [0,1), hence α_l≤α_1=u(r) for every l≥1. By DYN-01, u(r)≤sβ=sqrt[1−3/(6β+4)]. Thus each tilted link convolution contracts centered Haar L² by at most sβ, independently of staple direction. Multiplication on either side by fixed link products is a Haar isometry.

For the first selected link's density, ||f_r−1||₂≤sqrt(sup f_r)≤4 e^(1/4)(1+6β)^(3/4)=Cβ: use the cap lower for z_r=∫exp[-r(1−q0)] from COL-10 with radius min(1,1/√r). Applying the remaining k−1 independent convolutions, with all fixed group interleavings, gives the full conditional law of the loop holonomy U_C:
    2 TV(Law(U_C|F),Haar) ≤ ||density−1||₂ ≤ Cβ sβ^(k−1).
This is uniform in F and β≥0 (β=0 Haar exact; bound conservative). It concerns the entire group-valued holonomy distribution, not only its fundamental expectation.

## 2. Compression into the true physical energy band

Let E_*=1_[0,E](H) be actual physical band projection, P=e^-aH. For every normalized w in that band, the path embedding Jw=w(X0) and Q=E[.|F] satisfy
    ||(I−Q)Jw||²≤ E Var(w(X0)|X1)
                   =<w,(I−P²)w>
                   ≤δ:=1−e^-2aE.
This uses F including the whole next slice. No extra exp(-β) price: it is a true CENTRAL-only release, not the enlarged two-time pair release of COL-09. For any two normalized w,z in band and |f|≤1, subtract c=Haar expectation of f(U_C). Expand the pairing <Jw,(f−c)Jz> into the Qw,Qz term and two residual terms. First term pairs Q(f−c) with exterior functions, hence bounded by its sup norm; each residual ≤2√δ by Cauchy and ||f−c||∞≤2. Therefore
    || E_* M_(f(U_C)) E_* − c E_* ||
           ≤ Cβ sβ^(k−1) +4√δ.
Choose f a bounded conjugation-invariant function (class function), so multiplication is a physical gauge-invariant operator. The bound also applies to complex f. It is valid for the entire low band, not only the vacuum or a single source, and no supnorm bound on w,z. It is not an L² approximation of arbitrary states or arbitrary unbounded renormalized functions.

For fixed physical perimeter with k≥κ/a and β=O(log(1/a)), first error is superpolynomially small, second O(√(aE)). Consequently any bounded function of the thin macroscopic holonomy acts approximately as its Haar expectation on the low band, in operator norm, uniformly over the band. This is stronger than bare-loop linear trial overlap. In particular the first two moments of fundamental half trace become 0 and 1/4 under every normalized low-band state.

## 3. Joint nonlinear dictionary, where genuine private exposed trunks exist

Suppose d raw edge-simple loops C_i have selected sets I_i of k_i private edges (each occurs exactly once in its own loop and not in any other loop), disjoint and with their UNION conflict-free. Given F outside the union, all selected edges are independent and the holonomies of the different loops are conditionally independent. Product TV to Haar^d is at most sum of individual TVs. For any measurable |f|≤1 of all d holonomies with gauge-invariant output:
    ||E_* M_f E_* − E_Haar^d f E_*||
        ≤ Cβ Σ_i sβ^(k_i−1) +4√δ.
Even if d grows polynomially in 1/a, k_i≥κ/a, the bound tends zero. The low-energy residual error is paid once because the whole union is released together. This is a nonlinear, coefficient-free joint statistical blindness result, not a bound restricted to a well-conditioned Gram. The geometric private-edge and common independent-set hypotheses must be checked for the actual chosen dictionary. Near-identical/shared-trunk loops with no private edges do NOT satisfy this result; their joint differences may contain gauge-curvature information. Neither repeated edge products nor smeared/thick observables are ruled out.

## 4. What to do with this result

This is a caution for collective modes constructed by thin long parallel transports: even arbitrary bounded nonlinear readouts of such a joint dictionary may fail to distinguish any physical soft states. It does not prohibit nontrivial multiplicatively renormalized separated field operators; unbounded renormalization factors can overwhelm the estimate. It also does not prove a gap by density of the finite-lattice loop algebra: the required degree, norm, support and cutoff dependence of an approximation to the actual state are precisely the missing problem.

Use to screen new candidates, especially purported physical-width gauge-covariant coordinate frames made from raw independent long holonomies. To preserve a real collective response, investigate shared-path *relative* holonomies, curvature averaged over physically thick regions, buffered fields, or legitimate nonlinear coarse maps whose cost is controlled by actual gradient/conditional energy. Do not assert these alternatives are already sufficient.

No new interacting Wilson result for a propagated state, no full continuum or phase matching, no Lean. This is a finite-cutoff operator comparison and low-band necessary condition under actual transfer identification.

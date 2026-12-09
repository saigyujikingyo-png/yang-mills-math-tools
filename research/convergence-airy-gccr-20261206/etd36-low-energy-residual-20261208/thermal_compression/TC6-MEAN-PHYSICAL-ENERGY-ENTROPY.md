# TC6 — Finite mean physical energy pays a relative-entropy source price

Status: PROVED-DRAFT. Original unpinned untwisted finite-volume SU(2) Wilson physical Hilbert space. This strictly enlarges the admission class of TC2, with a weaker conclusion; it does not replace a mean-energy condition by a strict spectral cutoff.

## 1. The actual thermal state and configuration measurement

Keep H, t=Na, Z_t and nu_t from TC2, with positive even N. For any normalized physical wavefunction psi in the quadratic-form domain of H, assume only

    <psi,H psi> <= Ebar < infinity.

Set rho=|psi><psi| and sigma_t=exp(−tH)/Z_t. The latter is an injective trace-class density operator on the COMPLETE physical Gauss space. Functional calculus, interpreted in the energy form domain, gives exactly

    D_quantum(rho||sigma_t) = t <psi,H psi> + log Z_t.    (TC6.1)

For a finite Borel partition {D_i} of spatial configurations, measurement is the map

    Phi(rho)=diag(Tr_phys rho E_i),
    E_i=G M_(1_Di) G restricted to H_phys.

Each E_i is positive and sum_i E_i=I_phys. Thus Phi is a positive trace-preserving map to a finite-dimensional diagonal algebra. Gauge-invariant sets can be used throughout, but no unjustified commutation of the measurement with H is needed. Its outputs on rho and sigma_t are precisely

    p_i=integral_Di |psi(x)|² dx,
    q_i=nu_t(D_i).

Quantum relative-entropy monotonicity on separable Hilbert spaces yields sum_i p_i log(p_i/q_i)<=tEbar+logZ_t. Taking the supremum over finite measurable partitions, or equivalently over bounded simple test functions in the classical variational formula, proves

    D(|psi|² dx || nu_t) <= B(t,Ebar):=tEbar+log Z_t.      (TC6.2)

The compact finite lattice has a continuous strictly positive thermal diagonal, so every L² wavefunction defines a probability absolutely continuous with respect to nu_t. The entropy may a priori be infinite, but (TC6.2) proves finiteness under the stated physical-energy hypothesis. No finite representation cutoff or bounded logarithm is assumed.

## 2. Rare-event and exponential-moment forms

For D with p=nu_t(D) in(0,1), let u=integral_D |psi|² dx. The two-outcome measurement alone gives the sharper binary condition

    u log(u/p)+(1−u)log((1−u)/(1−p)) <= B.               (TC6.3)

Since binary entropy is at most log2, a convenient explicit bound is

    u <= min(1,(B+log2)/log(1/p)).                       (TC6.4)

For a real observable f and s>0 with finite actual thermal exponential moment,

    <psi,M_f psi>
      <= [tEbar+log Z_t+log E_nu_t exp(sf)]/s.            (TC6.5)

This follows by classical relative entropy against the exponential tilt, exactly as in TC2. It applies to any nonnegative spatial Gram defect, occupation count or cap log-cost whose original thermal exponential moment is actually bounded. It does not assert that those moments are uniformly controlled along refinement.

For an unbounded nonnegative f the statement follows by monotone truncation. For a general real f, use bounded truncations and an extended upper expectation, or assume its negative part is source-integrable before writing the ordinary expectation. The intended nonnegative defect and occupation observables do not require this extra convention.

The true thermal measure and normalization remain explicit. Optimizing over permitted physical times t is legitimate after their separate actual trace/moment bounds are proved. A source-conditioned auxiliary Gaussian law cannot be substituted for nu_t.

## 3. Why the strict-window envelope cannot be reused

A concrete strictly positive two-coordinate transfer family demonstrates the distinction. This is an abstract control, not a Wilson model. Let L>Ebar>0, theta_L=exp(−2L),

    Omega_L=(cos theta_L, sin theta_L),
    e_L=(−sin theta_L, cos theta_L),
    A_L=|Omega_L><Omega_L|+exp(−L/2)|e_L><e_L|.

All four entries of A_L are positive, its Perron root is1, and for a=1/2 its physical Hamiltonian has eigenvalues0,L. Thus t=1 uses N=2, preserving the even-step thermal convention. Let

    psi_L=sqrt(1−Ebar/L) Omega_L+sqrt(Ebar/L)e_L.

Then ||psi_L||=1 and its actual mean energy is Ebar. At t=1 the thermal probability of the second coordinate is asymptotic to exp(−L), whereas its psi_L probability is asymptotic to Ebar/L. Thus the density ratio diverges like exp(L)/L. The tempting replacement

    |psi|² <= exp(t Ebar) Z_t (d nu_t/dx)

is false for bounded mean energy, even for a strictly positive finite transfer with a known vacuum. The logarithmic rare-event price in (TC6.4) has the correct order on this control. The existence of the entropy bound alone cannot guarantee a source-independent conditional mixing reserve.

## 4. Physical return and limits

TC1 already controlled average spatial action on finite-mean-energy states. TC6 now controls their concentration on specified events using the actual periodic law, without requiring finite spectral support. In particular, a linear subspace all of whose normalized vectors have energy at most Ebar receives the same entropy admission uniformly. For each fixed such vector, applying the source-accessible profile with p=exp[−2(B+log2)] bounds its concentration on every nu_t-small set by1/2; this is a zero-count adapter to SP3. The actual signed profile and the neutral physical spectrum remain OPEN.

## Primary proof and chronological record

Trigger was saved before lookup at actual time2026-12-09 00:18:15 UTC. Its initially mistyped manual label was immediately corrected, with the correction retained in TRIGGERS.md. Read Alexander Mueller-Hermes and David Reeb, *Monotonicity of the Quantum Relative Entropy Under Positive Maps*, arXiv:1512.06117v3, Theorem1 and the complete proof in sectionIII, printed pp.4–6, including the preceding Theorem2 proof and both finite-dimensional and separable-space limiting steps. Original PDF: https://arxiv.org/pdf/1512.06117 . The finite-partition Gauss-space measurement, continuous configuration limit, physical energy expression and source concentration bounds above are the present return. Standard entropy monotonicity is not claimed as a new theorem.

# TC5 — A finite physical heat budget can coexist with a massless spatial limit

Status: PROVED-DRAFT. Exact Gaussian radiative Maxwell CONTROL, not the compact U(1) Wilson model and not an interacting SU(2) approximation theorem. The zero-mode convention is part of the model.

## 1. Fully specified lattice control

Take a periodic spatial cubic lattice with n sites in each direction and spacing a=L/n. Start from the noncompact quadratic Maxwell action, impose the linear Gauss constraint, and remove the spatial harmonic zero modes. At each nonzero spatial Fourier momentum there are exactly two transverse physical polarizations. The real Fourier degrees of freedom can equivalently be counted by a product over all nonzero representatives k in the first Brillouin zone with multiplicity two; the conjugate pair represents the corresponding real sine and cosine coordinates.

The omission of k=0 is explicit. A noncompact zero-frequency oscillator has no normalized vacuum and an infinite free-particle heat trace. No assertion about that divergent factor, compact toron sectors, or the full compact U(1) model is made here.

Each real nonzero mode has spatial frequency

    omega_a(k)=(2/a) sqrt(sum_(i=1)^3 sin²(pi k_i/n)).

The symmetric nearest-time Gaussian transfer has kernel

    T(q,q')=(2 pi a)^(−1/2)
      exp[−(q−q')²/(2a)−a omega_a(k)²(q²+q'²)/4].

Write alpha=1/a+a omega²/2 and b=1/a. In the Hermite basis with Gaussian width sqrt(alpha²−b²), the Mehler expansion has successive eigenvalue ratio exp(−epsilon), where

    cosh epsilon=alpha/b=1+a² omega²/2.

Thus its actual discrete-time physical excitation energy is

    E_a(k)=(2/a) asinh(sqrt(sum_i sin²(pi k_i/n))).       (TC5.1)

It is not omega_a(k). The Mehler prefactor agrees because the Gaussian width equals b sinh epsilon. The eigenvalues are exp[−epsilon(j+1/2)]; dividing by the TRUE Gaussian Perron eigenvalue gives exp(−epsilon j). Consequently the full normalized physical thermal trace of this radiative model is exactly

    Z_a^rad(t)=product_(k!=0) [1−exp(−t E_a(k))]^(−2).   (TC5.2)

For an actual lattice transfer time choose t_a=N(a)a with N(a) even and t_a→t>0, for example N(a)=2 ceil(t/(2a)). Formula (TC5.2) also defines its exact continuous spectral time, but no fractional Wilson positivity is inferred.

## 2. Uniform refinement bound at fixed L and t

Choose representatives |k_i|<=n/2 and put

    c=4 asinh(sqrt3)/sqrt3 >0.

The inequalities sin(pi |k_i|/n)>=2|k_i|/n and
asinh z >= [asinh(sqrt3)/sqrt3]z for 0<=z<=sqrt3 give

    c |k|/L <= E_a(k) <= 2 pi |k|/L.                    (TC5.3)

The lower inequality proves

    log Z_a^rad(t_a)
       <= 2 sum_(k in Z³\{0}) −log(1−exp(−t c |k|/L))
       =: C_rad(t/L) < infinity,                        (TC5.4)

uniformly in a when t_a>=t. An explicit, deliberately loose bound follows by grouping max-norm shells. For q=exp(−tc/L), the shell j contains 24j²+2 integer points and −log(1−q^j)<=q^j/(1−q). Hence

    C_rad(t/L) <= 48 q(1+q)/(1−q)^4 + 4q/(1−q)^2.       (TC5.5)

For each fixed k, E_a(k)→2pi|k|/L. The summable majorant in (TC5.4) proves dominated convergence of the logarithmic products:

    Z_a^rad(t_a) → product_(k in Z³\{0})
                       [1−exp(−2pi t |k|/L)]^(−2).      (TC5.6)

In particular the dimension of any fixed physical energy window is uniformly finite by TC2.5, and the TC3 feature-rank existence budget can be uniform at this fixed physical box. These facts do not require an infrared mass.

## 3. The independent spatial-extension test

The lowest positive radiative energy is

    gap_a(L)=(2/a) asinh(sin(pi/n)) → 2pi/L.             (TC5.7)

After taking the fixed-box continuum limit, it tends to zero as L→infinity. The fixed-time centered transfer ratio tends to exp(−2pi t/L), which tends to one in that spatial-extension limit. Thus the finite heat budget and manageable low-energy rank have not assumed a volume-uniform physical mass gap.

The trace price is explicitly volume dependent. The continuum Riemann sum gives

    log Z_cont^rad(t) ~ (pi²/45) L³/t³  as L/t→infinity. (TC5.8)

To verify the coefficient, integrate the positive expansion −log(1−e^(−r))=sum_(j>=1)e^(−jr)/j: its radial r² integral is 2 zeta(4). Multiplying the two polarizations and the three-dimensional momentum density yields pi²/45. The logarithmic singularity at the omitted zero momentum is integrable, so removing its small neighborhood before the Riemann limit and then shrinking it justifies the limit. No finite-size zero-mode counterterm from a different ensemble is imported.

## 4. Return to the original physical gate

The control removes an avoidable logical objection to TC2–TC4: a refinement-uniform thermal budget at fixed physical size is a meaningful intermediate target, weaker than a mass gap. It also confirms a real remaining risk: that budget may grow rapidly with physical volume. The original interacting SU(2) task still requires BOTH an actual thermal/finite-kernel error budget and a nonvacuum spectral margin, followed by controlled spatial extension and continuum physical-spectrum matching.

Neither small local Gram defects nor a full finite feature representation distinguishes the radiative control from a confining non-Abelian theory. The distinction must occur in the measured full physical spectral margin or a proved signed dynamical profile, not in an unaligned raw-link exchange graph.

## Primary proof read and scope

Trigger: 2026-12-09 00:11:38 UTC. Read Bernd A. Berg and Zach McDargh, *On the energy momentum dispersion in the lattice regularization*, arXiv:1207.0320v2, sectionII complete free-field derivation, equations(11)–(23), printed pp.3–5. Original PDF: https://arxiv.org/pdf/1207.0320 . The paper's separate compact U(1) MCMC results are not imported. Its printed PDF date and arXiv version date differ; the v2 identifier is recorded as returned.

Also read Ferdinando Gliozzi, *The Stefan–Boltzmann law in a small box and the pressure deficit in hot SU(N) lattice gauge theory*, arXiv:hep-lat/0701020v2, the determinant/zero-mode factorization and oscillator-product derivation(8)–(25), printed pp.5–8. URL: https://arxiv.org/pdf/hep-lat/0701020 . Its zero-mode normalization and zeta-regularized vacuum energy are not adopted: our finite lattice removes spatial zero modes and normalizes by its own Gaussian Perron root explicitly. The uniform lattice heat-product domination and the two ordered limits are proved above.

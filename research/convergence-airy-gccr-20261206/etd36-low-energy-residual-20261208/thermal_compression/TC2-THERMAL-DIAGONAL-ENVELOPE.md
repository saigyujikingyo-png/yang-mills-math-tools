# TC2 — Full physical energy-window admission through the actual thermal diagonal

Status: PROVED-DRAFT. One trigger-first return; TC1 is inherited. All quantities below belong to the original untwisted finite-volume SU(2) Wilson transfer, with no pin and no source-degree restriction. This does not prove a uniform four-dimensional thermal trace bound.

## 1. Actual law and normalization

Use TC1's physical Gauss Hilbert space, actual positive transfer A, true Perron root lambda0, P=A/lambda0, and H=−log(P)/a. The kinetic scalar removed in TC1 is common to all sectors. Let N=2m be a positive even integer and t=Na. Write K_t(x,y) for the continuous kernel of P^N on the original spatial product-Haar space; the Gauss projector is included in this kernel. Its nonzero spectrum is exactly the full physical spectrum, with all eight electric center sectors present. The orthogonal gauge-variant complement only contributes zero eigenvalues.

The finite-lattice kernel is continuous and strictly positive: it is a product/integral of positive Wilson factors over compact groups. Its operator is positive and trace class. Define

    Z_t = Tr_phys P^N = integral K_t(x,x) dx >= 1,
    d nu_t(x) = K_t(x,x) dx / Z_t.

This is the actual slice law in a periodic Wilson circle of circumference N, with all intermediate continuous links and temporal gauge variables integrated. It is not the vacuum law |Omega|² dx. It is not a product law. The common lambda0 factor cancels in nu_t but remains in Z_t. Only integer powers are used; positivity of a fractional transfer kernel is not assumed.

## 2. Complete energy-window bound

For Pi_E=1_[0,E](H), every psi in its range satisfies

    |psi(x)|² <= exp(tE) K_t(x,x) ||psi||²,                 (TC2.1)
    d(|psi|² dx)/d nu_t <= R(t,E):=exp(tE) Z_t              (TC2.2)

when ||psi||=1. In particular, for every nonnegative measurable f,

    Pi_E M_f Pi_E <= R(t,E) E_nu_t[f] Pi_E.                (TC2.3)

The right side may be infinite, in which case the assertion is vacuous. It controls every linear combination in the physical energy window, hence its complete source Gram matrix, without a bound on polynomial degree.

Proof. Let {e_j} be a physical eigenbasis, H e_j=E_j e_j. Since P^N is compact and its eigenvalues tend to zero, only finitely many E_j are at most E. For psi=sum_(E_j<=E) c_j e_j, weighted Cauchy–Schwarz gives

    |psi(x)|² <= [sum_(E_j<=E) |c_j|² exp(tE_j)]
                  [sum_(E_j<=E) exp(−tE_j)|e_j(x)|²]
               <= exp(tE)||psi||² K_t(x,x).

The last diagonal expansion follows also directly from P^N=P^m P^m: its diagonal is the squared L² norm of the section P^m(.,x), and Parseval gives the displayed nonnegative series. Thus no pointwise conclusion is inferred merely from an order inequality between arbitrary kernels. Multiplication and integration prove (TC2.3).

For a physical observable F, the wavefunction being tested is F Omega, normalized in the original physical Haar Hilbert space. TC2 applies if this wavefunction is actually in Ran Pi_E. Polynomial degree, conditional source smoothness, or thermal Sobolev control alone does not establish that admission.

## 3. Consequences and their visible prices (zero additional events)

For any measurable bad event D,

    sup_(psi in Ran Pi_E, ||psi||=1) integral_D |psi|² dx
       <= min(1, exp(tE) Z_t nu_t(D)).                    (TC2.4)

The bound is compatible with arbitrarily correlated exteriors. Applied to an actual Gram-defect event, it pays the source concentration price explicitly instead of promoting an unweighted Wilson probability to an all-source statement.

Also

    dim Ran Pi_E <= exp(tE) Z_t.                          (TC2.5)

Indeed each retained term exp(−tE_j) is at least exp(−tE). This is a low-physical-energy dimension bound. It does not bound the rank of the full polynomial representation cutoff.

For the probability p=|psi|²dx, D(p||nu_t)<=log R. For any real f with finite exponential moment and s>0,

    s E_p f <= tE + log Z_t + log E_nu_t exp(sf).           (TC2.6)

Proof: write q=exp(sf)nu_t/E_nu_t exp(sf); nonnegativity of D(p||q), proved by the scalar inequality log u<=u−1, gives the statement. This is a direct consequence of the same density admission, not an extra ETD event. A mere mean-energy constraint is not a pointwise envelope and is not substituted for the strict spectral window here.

## 4. What changed and what remains open

TC1 bounds total spatial defect on low-energy sources. TC2 transfers a specified rare-set or exponential-moment estimate in the actual periodic thermal law to every physical low-energy source, retaining the exact factor exp(tE)Z_t. Neither law nor Perron scalar has been replaced by an auxiliary conditional model. A uniform finite Z_t at a fixed physical t would admit a finite number of low-energy directions independently of lattice refinement, but this hypothesis is OPEN for the interacting four-dimensional model here. A bounded Z_t is substantially weaker than requiring Z_t close to one; TC5 will test this distinction on a free radiative control.

## 5. Primary proof read and deduplication

Trigger recorded 2026-12-09 00:04:19 UTC before retrieval. Read A. Grigor'yan, *Estimates of heat kernels on Riemannian manifolds*, author-hosted notes, sections 2.2–2.3, printed pages 4–7: the complete eigenfunction-expansion derivation (2.6)–(2.12), including the relation between the diagonal, spectral expansion, and semigroup composition. URL: https://www.math.uni-bielefeld.de/~grigor/noteps.pdf . The source treats the Laplacian; its geometric estimates and elliptic domain claims are not imported. The original Wilson kernel argument is proved above from its own positive compact transfer.

The earlier sector-weight THERMAL-TRACE-CERTIFICATE encloses full traces by electric and magnetic truncations; it does not give the present low-energy spatial source envelope. The spin-cutoff card transfers purity, not this source admission. The heat-diagonal multiplier in ETD35 PS4 is an endpoint bound for signed conditional kernels; the present statement concerns the full original physical energy window with its actual trace price. These are different gates. Spectral Cauchy–Schwarz itself is standard and is not presented as a new general theorem.

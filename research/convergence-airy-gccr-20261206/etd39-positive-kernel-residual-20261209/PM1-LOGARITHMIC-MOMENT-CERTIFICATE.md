# PM1 — linear heat-budget discovery admits logarithmic-depth deterministic residual certificates

**PROVED-DRAFT; conditional discovery theorem, unconditional deterministic test.** This card addresses the explicit final paragraph of ETD36-TC7. It does not prove an interacting physical heat-trace bound, produce a Wilson sampler, or establish a four-dimensional spectral margin. The new return is the bridge from the previous operator discovery event to a *positive* residual moment certificate at the same landmark rank.

## 1. Actual physical operator and candidate space

Let A be the original positive self-adjoint Gauss-projected Wilson transfer on a finite spatial torus, with all three electric center labels retained. Its strictly positive Perron vector belongs to the neutral block. Let N=2m, t=Na, L=A^N, Z0=Tr L, Z=Tr(A/lambda0)^N and C=L/Z0. Thus Tr C=1 and ||C||=1/Z. All traces are over the complete physical Hilbert space. The original magnetic multiplication, boundary conditions and any static-background hypotheses required for positivity remain present.

ETD36-TC3 supplies the exact normalized midpoint features

    phi_x=A^m(.,x)/sqrt(L(x,x)),
    nu(dx)=L(x,x) dx / Z0,
    X_x=(1/8) sum_g U_g |phi_x><phi_x| U_g*,
    E_n=(1/n) sum_i X_xi.

Here x is a whole spatial configuration. Its links are not independent. Write S for the span of all center transforms of the n features and P_S for its orthogonal projector. Define

    F=C^(1/2) P_S C^(1/2),       E=C-F.

Then 0<=F<=C, E>=0, rank F<=8n, and F commutes with all centers. This is the native Nyström operator built from the actual kernel C, as detailed independently in PK's native-kernel card. The unknown common Perron scalar cancels in its construction and in every spectral ratio below. Redundant nodes or center transforms are handled by the orthogonal projection, equivalently by a Moore–Penrose inverse on the exact Gram support.

The projector identity itself is classical, not a new theorem claimed here. The proof in Tropp–Yurtsever–Udell–Cevher, Appendix A.3, Proposition A.2 and (A.5), was read before this return. It is used with actual thermal kernel sections, not with a Gaussian random test matrix from their separate distributional theorem.

## 2. Discovery event implies a small positive operator residual

Suppose the actual sample satisfies

    ||E_n-C|| <= eta/Z,             0<eta<1.                 (PM1.1)

Since ran E_n is contained in S, Q E_n Q=0 for Q=I-P_S. Hence

    ||E||=||C^(1/2) Q C^(1/2)||
         =||Q C Q||
         =||Q(C-E_n)Q|| <= eta/Z.                         (PM1.2)

The middle equality follows by applying ||T*T||=||TT*|| to T=Q C^(1/2). No pointwise positivity of E's kernel is needed, and no commutation between C and P_S is asserted. Also Tr E<=1 because 0<=E<=C.

For every integer p>=1 the exact positive eigenvalues of E give

    ||E|| <= tau_p := (Tr E^p)^(1/p)
          <= (eta/Z)^((p-1)/p).                          (PM1.3)

Indeed sum_j e_j^p <= ||E||^(p-1) sum_j e_j. This proof controls the entire omitted infinite spectrum, not only a selected source family.

If a physical heat budget Z<=Z_* is available and gamma>1, choose

    p >= max(2, ceil(log(Z_*/eta)/log gamma)).             (PM1.4)

Then (Z/eta)^(1/p)<=gamma and therefore

    tau_p <= gamma eta/Z.                                (PM1.5)

Taking gamma=2 is convenient. The certified moment order grows logarithmically with the physical heat budget; it is not a fixed Hilbert–Schmidt order.

## 3. Deterministic complete spectral acceptance

For *any* selected nodes, whether random, adapted, optimized or prescribed, suppose actual-kernel interval calculations supply:

* a lower bound ell>0 on the largest neutral eigenvalue of F;
* an upper bound v on its second neutral eigenvalue and every nonneutral block's largest eigenvalue, including zero eigenvalues outside ran F;
* an upper bound m_p>=Tr E^p, with E>=0 established by construction.

Set tau=m_p^(1/p), using an outward enclosure of the root. The min–max principle applied blockwise to 0<=C-F<=tau I proves

    q_phys(t) <= (v+tau)/ell.                             (PM1.6)

This is a deterministic all-mode certificate. It needs neither a declared random seed nor a verified sampling law. A negative claimed upper bound m_p is inconsistent and must be rejected; roundoff cannot be repaired by silently setting a negative upper bound to zero. PK's sharper positive Schur completion can replace (PM1.6) when its additional actual Gram data are supplied.

On event (PM1.1), with exact finite spectral data,

    ell_exact >= (1-eta)/Z,
    v_exact <= q_phys(t)/Z,
    (v_exact+tau_p)/ell_exact
         <= [q_phys(t)+gamma eta]/(1-eta).               (PM1.7)

The first bound uses norm perturbation in the neutral block; the second uses F<=C. Thus an existing physical margin q_phys(t)<=q0<1 admits a passing finite test whenever (gamma+1)eta<1-q0, with room reserved for numerical enclosures. This is an existence/completeness assertion for the certificate; it is not a proof that the target lattice has such a margin.

## 4. Same linear sample budget, with explicit remaining costs

ETD36-TC7 (inherited, zero new credit) proves (PM1.1) with probability at least 1-delta when the samples are exact independent whole configurations under nu and

    n >= ceil(3 Z_* eta^(-2) log(4 Z_*/delta)).            (PM1.8)

Together (PM1.4) and (PM1.8) transfer that linear heat-budget landmark count to existence of a deterministic *high-moment* certificate. The previous TC4 quadratic Hilbert–Schmidt rank bottleneck therefore need not persist. This statement concerns landmark count and moment depth, not total arithmetic or integration work.

PM2 evaluates Tr E^p using actual closed time circles and endpoint kernels up to time (p+1)t. These longer kernels, their error enclosures, and finite Gram conditioning must be paid. Exact independent samples from nu are also an assumption of the discovery probability. No efficient full Wilson sampler or inexpensive high-dimensional integration algorithm is supplied. With fixed positive physical volume/time, a uniform Z_* would make both n and p uniform in the lattice spacing; that interacting input is still OPEN.

## 5. Controls and interpretation

A positive residual may have a flat group of many small eigenvalues. If it has d equal eigenvalues e, tau_p/e=d^(1/p), so a fixed p has no dimension-independent approximation factor. Logarithmic depth is a real price. This is a spectral cost control, not a surrogate for the Wilson model.

Even in the empirical setting the phenomenon can occur: take eta rational, r integral, Z=r(1+eta), C=diag((1/Z)I_r,(eta/Z)I_r), and E_n=diag(((1+eta)/Z)I_r,0). Then both traces are one, ||E_n-C||=eta/Z, the native retained space is the first r coordinates, and tau_p=(eta/Z)r^(1/p). This example has no simple Perron and is used only to test the cost implication; perturbations can remove the degeneracy. It does not claim an actual gauge-field counterexample.

The certificate keeps neutral excitations and all electric center sectors. A free winding spectator is still a nonvacuum mode and prevents a uniform passing margin when its true ratio tends to one. Fixed-box heat-trace control alone cannot distinguish a massless theory from a massive one; ETD36-TC5's radiative Maxwell control remains in force. No rare-category denominator or replacement of a common Wilson law is introduced.

## 6. Primary reading and deduction accounting

Trigger PM1 was recorded before lookup in ROOT-TRIGGERS.md. Primary proof actually read: J. A. Tropp, A. Yurtsever, M. Udell and V. Cevher, *Fixed-Rank Approximation of a Positive-Semidefinite Matrix from Streaming Data*, May 18, 2017 technical report including appendix, Appendix A.3, Proposition A.2 and its full proof, equations (A.3)–(A.5), and the completion of Theorem A.1; PDF pages10–11 including cover. URL: https://www.tropp.caltech.edu/reports/TYUC17-Fixed-Rank-Approximation-TR.pdf . The report was read through the web PDF parser after a direct download returned403. The source's Gaussian sampling bound is not imported.

Also read Bornemann's trace-ideal preliminaries, Section2, for the operator/Schatten embedding; the elementary positive-eigenvalue proof of (PM1.3) is supplied above. TC7 concentration and PK's parallel native construction receive no duplicate root credit. PM1 counts one substantive return: physical normalization of logarithmic-depth deterministic acceptance at the inherited linear landmark budget.

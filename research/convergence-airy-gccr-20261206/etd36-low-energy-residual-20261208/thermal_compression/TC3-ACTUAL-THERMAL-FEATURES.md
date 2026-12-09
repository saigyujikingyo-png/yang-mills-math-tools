# TC3 — Actual thermal sections compress the complete physical transfer

Status: PROVED-DRAFT. The theorem is an exact original-Wilson operator identity and a conditional probability guarantee. No interacting four-dimensional sampling or kernel integration has been executed. A realized finite matrix with only a sampling confidence bound is not a deterministic proof of a spectral inequality.

## 1. A unit feature with no unknown vacuum vector or scalar

Use TC2, with N=2m and t=Na. Set

    phi_x(y) = P^m(y,x) / sqrt(K_t(x,x))
             = A^m(y,x) / sqrt(A^N(x,x)).

These are actual physical wavefunctions, ||phi_x||=1. The equality follows because lambda0^(−m) cancels exactly. If x is drawn from the actual diagonal law

    d nu_t(x) = A^N(x,x) dx / Tr A^N,

then, as a positive trace-class operator on the complete physical Hilbert space,

    C := E_nu_t |phi_x><phi_x| = P^N/Z_t = A^N/Tr A^N.    (TC3.1)

Proof: cancellation of the diagonal factors leaves the kernel composition integral of A^m with itself. The norm statement is the same composition on the diagonal. All Gauss constraints, magnetic interactions and physical electric sectors are included. Independent samples below mean independent COMPLETE spatial configurations drawn from nu_t, not independent links inside a configuration.

## 2. Finite Gram spectrum and a complete error

For independent x_1,...,x_n under nu_t, define

    C_n = n^(−1) sum_i |phi_xi><phi_xi|,
    G_ij = A^N(x_i,x_j) /
                 [n sqrt(A^N(x_i,x_i) A^N(x_j,x_j))].

The nonzero spectra of C_n and the n by n positive Gram matrix G agree, by XX* versus X*X. No basis cutoff is made. Treating self-adjoint Hilbert–Schmidt operators as a real Hilbert space, independence and centering give exactly

    E ||C_n−C||_HS² = [1−Tr(C²)]/n <= 1/n.              (TC3.2)

Indeed || |phi><phi| ||_HS²=||phi||^4=1, cross terms of different centered draws vanish, and the variance identity gives the result. Markov's inequality and ||.||op<=||.||HS imply

    Prob{||C_n−C||op > epsilon} <= 1/(n epsilon²).         (TC3.3)

For confidence 1−delta one can take epsilon=(n delta)^(−1/2). This intentionally elementary estimate contains no ambient representation rank. It controls every omitted mode in the infinite-dimensional finite-lattice physical space. The standard concentration principle is not claimed as a new general theorem.

Let gamma_1>=gamma_2>=0 be the first two eigenvalues of G, padding by zeros when necessary. On the event in (TC3.3), min–max gives

    q_phys(t):=||P^N−|Omega><Omega||| 
        <= min(1, (gamma_2+epsilon)/(gamma_1−epsilon))      (TC3.4)

when gamma_1>epsilon. The actual strictly positive finite-volume transfer has a simple physical Perron eigenvector. Its normalized first two eigenvalues in C are 1/Z_t and q_phys(t)/Z_t. Thus the ratio removes the unknown lambda0 and thermal trace exactly. Neither a shadow vacuum nor a source-conditioned transfer is substituted.

## 3. Exact resolution of all eight electric sectors

Let H_c=Z_2^3 be the spatial electric center group, with commuting unitaries U_g and projectors Q_chi. Replace each rank-one draw by its full center average

    X_x = (1/8) sum_g U_g |phi_x><phi_x| U_g*,
    C_n^ev = n^(−1) sum_i X_xi.

Then E X_x=C, Tr X_x=1, ||X_x||HS<=1. The proof of (TC3.3) therefore still holds, with no factor eight in its variance budget. The full nonzero spectrum is the union of eight n by n Gram spectra

    G_chi,ij = <phi_xi,Q_chi phi_xj>/n
      = [1/(8n)] sum_g chi(g) A^N(x_i,g x_j) /
                      sqrt(A^N(x_i,x_i)A^N(x_j,x_j)).    (TC3.5)

This follows because center averaging removes off-diagonal character blocks; each remaining block is the covariance of Q_chi phi_xi. Every G_chi is positive semidefinite even though its entries may have signs. The sum of their traces equals one.

Let ell be a certified lower bound on the largest neutral Gram eigenvalue. Let v be a certified upper bound on the maximum of the second neutral eigenvalue and all seven nonneutral leading eigenvalues; include zero for missing finite ranks. Then (TC3.4) holds with gamma_1 replaced by ell and gamma_2 by v. This is a complete all-source, all-sector statement. Choosing only an odd sector would leave neutral excitations unpaid.

## 4. Complexity statement with its exact qualification

If Z_t is uniformly bounded by Z_* and the actual physical ratio has a fixed margin below a target q_*<1, errors of order 1/Z_* suffice to preserve that margin. The elementary sample budget is then of order Z_*²/(delta times margin²). This counts configurations and matrix dimensions only. It does not bound the cost of producing exact independent configurations, computing the integrated kernel, or certifying a refinement-uniform spectral margin. These are substantial open inputs. At every fixed finite lattice the feature construction is well-defined even when its evaluation is prohibitively expensive.

The construction differs from ETD35's polynomial low-spectrum enclosure: no full polynomial range, its exponential rank, or source degree appears. It also differs from using a local auxiliary message matrix: the covariance is the original full physical transfer itself. A bounded heat budget, if available, controls the approximation scale; it does not supply spectral separation. TC5 tests that distinction.

## 5. Primary proof read

Trigger: 2026-12-09 00:08:10 UTC. Read Francis Bach, *On the Equivalence between Kernel Quadrature Rules and Random Feature Expansions*, JMLR18(21),2017, original publisher PDF, section2.2 equation(4) and AppendixB.1's complete operator construction and covariance/variance calculation, printed pp.30–33. URL: https://www.jmlr.org/papers/volume18/15-178/15-178.pdf . The source uses regularized random features and stronger operator concentration. The present return uses actual Wilson midpoint sections, exact thermal-diagonal importance sampling, center averaging, and the explicitly proved elementary Hilbert–Schmidt variance. Its optimized leverage-score law is not assumed available here.

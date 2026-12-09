# Executable check contracts

`checks.py` is a deterministic audit of exact algebra and continuous-group finite controls. The proof files, not these observations, establish the analytic claims. No test result is counted as an ETD research event.

## Exact algebra and original incidence

The fusion/Jensen checks use Python rational arithmetic, actual SU(2) fusion ranges, five rational beta values, one to three incident labels and labels zero through six. SymPy verifies the Racah commutator, compatible partial Casimirs and exact complement identity on the full four-spin Gauss subspace. The 14-edge network is checked on the original cubic incidence, with vertex degrees two/four and admissible singlets. The laminar hierarchy is built from original links on a periodic 6³ graph. All 62 nonempty proper incident-direction subsets are checked against the twelve actual plaquette-corner pairs. The theta graph has the two length-three paths and one shared edge, with seven links and six vertices.

Singlet-projector operator realignment uses numerical matrix ranks for representation dimensions one through five; the general rank proof is the explicit matrix-unit expansion in SC1. These five rank observations are not formal or exact-arithmetic certificates.

## Continuous SU(2) magnetic controls

Haar radial probability has weight (2/pi)sqrt(1−x²) on x=Re U. The conjugation-angular ell basis is

    R_(n,ell)(x)=N_(n,ell)(1−x²)^(ell/2) C_(n−ell)^(ell+1)(x),
    N²=2^(2ell)(n−ell)!(n+1)(ell!)²/(n+ell+1)!.

Gauss–Chebyshev quadrature of the second kind integrates this continuous Haar measure; it is not a finite gauge group. All magnetic matrix entries use exp[beta(x−1)]. Positive approximants use exp(−2beta) times the degree-D Taylor sum in beta(1+x). No magnetic interaction is silently deleted.

The single-square residual controls compare exact continuous magnetic and positive-polynomial Gram matrices, the true finite-core Perron normalization, and the relative cross-error allowance. Their omitted kinetic tails are explicitly reported. They verify the local mechanism with floating arithmetic, not the exact full-target Perron bound. Underflowed positive tails are labelled positive/below floating exponent range, with logarithms retained; they are not recorded as mathematically zero.

For each figure-eight beta, every angular channel ell=0 through the chosen raw highest-weight cutoff is diagonalized in its complete retained radial basis. No small selected list of angular channels is substituted for the maximum. The analytic single-loop omitted norm is c_(nmax+1)^4. If Q is the quadrature order, products of retained radial basis functions have degree at most 2 nmax after their common weight; the positive Wilson polynomial through degree D_exact=2Q−1−2nmax is integrated exactly. Comparing the true and quadrature positive measures bounds the block form error by twice the Poisson tail of mean 2 beta above D_exact. Two-loop tensor errors are bounded by twice the sum of the single-loop allowances. These analytic formulas are evaluated in floating arithmetic; accumulated rounding is not interval-enclosed. The output is consequently NUMERICAL-DIAGNOSTIC, not EXACT-FINITE-CERTIFICATE.

## SC6 weighted projection controls

At beta=1,4,16,64,256,1024, the script computes the complete cutoff PW magnetic blocks ell=0 through J, checks their weighted trace with multiplicity 2ell+1 against d_J z_beta, and checks that the maximum eigenvalue is below that Hilbert–Schmidt bound. This audits the actual continuous multiplication operator P_J m_beta, which is the input to the theta norm bound. It does not numerically diagonalize A_theta. The U(1) controls use exact-in-form Toeplitz coefficients exp(−beta)I_(n−m)(beta) on modes −J through J, again evaluated floating. The Gaussian covariance eigenvalues 3 and 5 are checked exactly, but Gaussian limiting numbers are clearly distinguished from actual finite-beta Wilson spectra.

## Reproducibility and observed history

The final checker exits zero and writes the JSON/log in this directory. An earlier successful run was repeated only to add persistent logging and correct the label of floating-underflowed positive tail values. The final run adds the newly proved SC6 projection/covariance checks. A failed combined text patch during deduplication was corrected before finalization; it did not alter mathematical computation or research counts. No extra exploratory test suite is used to inflate verification totals.

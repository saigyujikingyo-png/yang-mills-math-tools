# Executed checks and exact scope

The self-contained check_signed_loss.py was executed successfully with
OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. See AUTHOR-RUN.json for the
actual command and captured stdout/stderr. Tests and replays add0 events.

1.18 exact Fraction spectral-support cases, covering16,380 finite
   tensor eigenvectors. These validate the operator-support and
   projector-diagonal algebra in a deliberately labeled finite
   commuting control. They are not an SU2 or Wilson discretization.
2. Exact normalized source moments1,7,5; concentration constants
   168,1008,5040; and the rational threshold195/512<1/√6.
3. Exact conservative SL2 constant acceptance:
   delta=10^-24 permits source bad mass<3·10^-11 in the analytic
   Gaussian bound. The proof uses e>8/3 to control the logarithm and
   exact rational arithmetic afterward. It gives no finite-beta
   Wilson rate.
4. Continuous Gaussian source integration with125 one-copy and15,625
   two-copy Gauss–Hermite nodes. Maximum absolute error5.95e-14.
   The analytic polynomial moments are exact; floating quadrature is
   a diagnostic.
5. Complete planar sine-mode covariance diagnostics at9 spatial sizes
   L=3,4,8,16,32,64,128,256,512. Every mode is included in those
   Gaussian calculations. No magnetic face correlation is discarded.
6.2,560 deterministic relative-matrix inequalities evaluated on320
   seeded full cold-Gaussian pairs over5 sizes. The soft source and
   matrix statistic use the same draw. These are not actual Wilson
   Gibbs samples and no frequency estimate or empirical zero is used
   as an analytic probability claim.

RESULTS.json separates exact quantities from floating diagnostics.
All physical finite-beta conclusions rely on the stated analytic
fixed-graph Haar/HS convergence and exact source admission, not these
floating calculations. There was no target physical-spectrum interval
certificate, Lean proof or external-model review.


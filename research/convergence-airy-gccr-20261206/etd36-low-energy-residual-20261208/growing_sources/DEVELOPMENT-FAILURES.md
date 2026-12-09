# Retained diagnostic failures

These are check-development corrections, not additional research events.

1. The first complete run passed the original toron geometry but failed the
   declared 2e-7 two-resolution log-odds tolerance at L=2. The raw traceback
   is `initial-quadrature-resolution-failure.log`. Orders72 and112 gave
   -1.5230862438547916 and -1.5230851980515219, a difference about1.05e-6.
   Order180 gave -1.523084907725842. Sign-quadrant separation retains a
   square-root endpoint term; its low-degree Laguerre convergence is slow.
   Only the L=2 row was raised to orders180 and320; the 2e-7 tolerance
   remains unchanged. This is ordinary convergence evidence, not an
   interval enclosure.
2. The next partial check then rejected `abs(thermal_gradient/L-5)<2`
   at L=2. Direct normalized integration gave7.058751454644306. That
   diagnostic had incorrectly treated an asymptotic limit as an all-degree
   inequality. The proof only asserts convergence as L grows. The check now
   records every value, uses the broad sanity range(4.9,8), and separately
   verifies that the L=64 row is within0.05 of5. The subsequent values at
   L=4,8,16,32,64 were respectively5.783572206036498,
   5.313476773181445,5.147614460309188,5.072690213926395,
   5.0360186470672925. No theorem was weakened or reclassified.
3. A later partial run passed GS1–GS4 diagnostics but the rational-source
   integral failed its 2e-5 resolution tolerance. The first scheme multiplied
   a global Haar quadrature by the discontinuous indicator xy<0. At
   epsilon0.1, orders180 and300 gave0.24126595344935345 and
   0.24133731604995012; order480 gave0.24136189344041686. This was slow
   axis-discontinuity convergence, not a small-epsilon pole failure.
   The final scheme splits the positive and negative quadrants analytically
   and uses endpoint-weighted Jacobi quadrature on[0,1]². The source,
   original continuous Haar law and declared2e-5 tolerance are unchanged.

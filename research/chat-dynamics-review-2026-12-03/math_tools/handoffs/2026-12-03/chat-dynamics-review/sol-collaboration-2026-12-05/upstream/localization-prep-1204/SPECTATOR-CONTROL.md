# PRE-04 — A massive spectator countermodel for worst-posterior susceptibility

2026-12-04. Tests the strength of COL-23 K_w, which uses the largest posterior collective covariance eigenvalue even when that direction does not respond to the source. This is an exact positive reversible BINARY product control, NOT an SU(2) Wilson counterexample. Gauge group trivial, and augmentation is full hidden-pair reveal (local variance zero), not COL-22's Wilson magnetic augmentation. It shows the abstract proof strategy may be overly strong even for massive systems.

## Model and true gap

For beta>2, each block has X,Y in {-1,+1}, adjacent pair law proportional to exp(beta XY). The ordinary stationary transfer is positive reversible, eigenvalues 1 and lambda=tanh beta, with uniform central marginal. Take M_beta=ceil(exp(4 beta)) independent spectator blocks and one source block; product transfer has largest nonvacuum eigenvalue lambda. Set a_beta=-log(lambda)/m0, with fixed m0>0. Then physical Hamiltonian gap is exactly m0 for every beta; a_beta~2 exp(-2beta)/m0, log(1/a_beta)=2beta+O(1). The centered unit source w=X in the first block is an actual physical eigenfunction of energy m0, not an arbitrary constructed near-invariant test.

For each block observe Z_t=t(X+Y)+B_t. Observations are independent across blocks. The terminal posterior at t=beta factors. Exact physical loss d=1-lambda~2exp(-2beta) as in COL-21.

Use H to reveal all hidden pair variables for the augmentation. Then u=w, m=S, local variance ell=0, all posterior variance is collective. The worst K_w of this model is E[k_max(Z_t) v_w(Z_t)]/V_w(t), where k_max is the largest posterior covariance eigenvalue of S. The signal covariance is diagonal across blocks. Source variance depends only on first observation.

## Each spectator has a rare large covariance, with independent replication

For 1<=t<=beta-1, single-block posterior proportional to exp((beta-t)xy+z(x+y)). At z=0 it is symmetric, and
    Var(S|z=0)=4/(1+exp(-2(beta-t)))>=7/2
because exp(2)>7. At |z|<=1/10 the posterior density ratio to z=0 is at least exp(-4/10)>=3/5. Variance is the infimum over constants of the square error, so
    Var(S|z)>=21/10.
These are conservative exact inequalities. Under the true Z_t law, conditional on any possible S, z~N(tS,t). Since |S|<=2, a lower bound for P(|z|<=.1), uniformly in t in this interval, is
    p_beta= (1/5)/sqrt(2 pi beta) exp(-2 beta-41/200).
Use (2t+.1)^2/(2t)<=2 beta+.205 for t>=1, and sqrt(t)<=sqrt(beta).
At least one of M_beta independent spectators satisfies the event with probability >=1-exp(-M_beta p_beta)=1-o(1), uniformly in t. The spectator event is independent of the first block source variance. Thus
    K_w(t)>= (21/10)(1-exp(-M_beta p_beta)),
    int_0^beta K_w(t)dt >= (21/10)(beta-2)(1-o(1)).
This exceeds log(1/a_beta)+O(1) and a fortiori the old sufficient COL-23 budget log(1/a_beta)-beta/4+C, even though the model is exactly massive. The improved log(beta) budget from PRE-01 on K alone also need not hold. Volume M_beta is polynomial in 1/a_beta. No covariance of spectator coordinates with w is required for the maximal eigenvalue obstruction.

## Interpretation and action

For this model the source-aligned k from PRE-01 is R/V (ell=0, no horizontal projection beyond identity). It sees only the first block, ignores independent spectators exactly, and its integral equals -log d=log(1/a_beta)+O(1), consistent with the actual positive mass. Thus replacing the actual source covariance by a global operator norm can fail for a reason entirely unrelated to physical gaplessness.

This does NOT show that original Wilson K_w fails (different group, interactions and augmentation), or refute the user's proposed stage target for Wilson. It identifies a concrete robustness test and motivates working in parallel on the exact aligned covariance or mixed tensor rate. Do not declare the stronger sufficient condition necessary. In the real model, seek a quantitative link between the high covariance direction and the same physical w, not just the maximum over irrelevant latent fields. No new Wilson data.

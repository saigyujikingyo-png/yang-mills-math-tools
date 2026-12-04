# COL-20: all-source trace contraction with an explicit microscopic entropy budget

Motivation: Haldane proof's trace-based approach, independent digest, and COL-17's same-source late ratio. Here the trace assigns weight one (not an unknown small source overlap) to every finite-box excited eigenvalue. No new physical ratio is established. We retain the prior positive transfer and exact vacuum/sector conventions.

## 1. A full physical trace starting budget

At a finite ordinary spatial torus let n=3V, beta>=1. Shift and normalize the electric convolution K_beta by its one-link Haar integral z_beta of exp[-beta(1-Re q)], and take T'=M_beta K_beta M_beta, M_beta=exp(-beta U_sp/2)<=1. Previous COL-10 gives z_beta>=exp(-1/2) beta^-3/2/16 and top eigenvalue lambda0>=exp(-L0 n), L0=5/2+log128. The positive continuous convolution kernel has trace z_beta^-n (Mercer/Peter-Weyl on the finite compact product). Trace T'<=trace K_beta. Gauge projection does not increase this trace and leaves the simple positive top invariant. On the ordinary physical Hilbert space put P=T'/lambda0, S_j=Tr' P^j, omitting precisely the simple vacuum eigenvalue. Then
  S_1<=exp(B), B=n[L0+1/2+log16+(3/2)log beta].
This is very coarse and uses no physical gap. It concerns the ordinary physical trace; a restricted neutral trace also obeys it if the restriction contains that vacuum, but cannot detect omitted sectors. At beta=0 the transfer is rank one.

## 2. Late trace ratio pays the entire finite-box excited endpoint

For positive S_j the moments are log convex. Suppose j0>=1, N>=j0, b>=1, and the actual same-box trace ratio is S_(N+b)<=r S_N, 0<r<1. Secant slopes of log S give
  S_(N+b)<=S_j0 r^((N+b-j0)/b).
Let q=max excited eigenvalue. Since q^(N+b)<=S_(N+b),
  Delta_a=-log q/a >= [(N+b-j0)/(N+b)] log(1/r)/(a b) - B/[a(N+b)]
when log S_j0<=B. If S_j=0 there are no positive excited eigenvalues. The formula holds for trace-class positive transfer, independent of eigenbasis, and can use an improved B from a real heat trace upper at j0.

Thus if a b→h>0, a(N+b)→infinity, j0/(N+b)→0 and B/[a(N+b)]→0 along a same-phase physical family, a uniform r<1 pays liminf Delta_a>=log(1/r)/h. This controls the full finite-box physical endpoint, unlike a finite source table. The explicit entropy requirement may demand extremely long times at growing spatial volume; it is NOT a cheap numerical recipe. A useful research objective is to shrink B via a physically scaled heat-trace/nuclearity estimate, not to conceal B or extrapolate a fixed short circle. The continuum/volume/vacuum identification is still necessary. The original model's trace ratio at the required depths is open.

## 3. Observable without ground energy normalization

At fixed spatial size let Z_j be the partition function with j time steps, in a consistent physical trace normalization. Define Q_j=Z_(2j)/Z_j²=(1+S_(2j))/(1+S_j)², u_j=1-Q_j. Positivity of eigenvalues and lambda0=1 give S_(2j)<=S_j² and Q_j<=1/(1+S_j). Therefore
  u_j/2 <= S_j <= u_j/[2(1-u_j)²].
Indeed u_j>=(2S_j)/(1+S_j)² and u_j<=2S_j. Consequently
  S_(N+b)/S_N <= u_(N+b)/[u_N (1-u_(N+b))²].
There is also the lower u_(N+b)(1-u_N)²/u_N. These inequalities need simultaneous reliable defect intervals and a strictly positive denominator lower. They eliminate the vacuum-energy scalar, not the small signal problem. Use four ordinary physical thermal lengths j,2j,j+b,2(j+b), same action and geometry. Do not replace a normalized partition ratio with a raw correlation, or a neutral-sector trace by a full trace. No new such data.

## 4. All-basis version of the collective innovation contract

For any actual 0<=L<=I-P², let A_N=Tr'(P^N L P^N). If A_N>=kappa a S_(2N), then S_(2N+2)<= (1-kappa a) S_(2N). The previous log convex argument with b=2 and the entropy budget bounds the entire finite-box endpoint; at aN much greater than B the limiting threshold is kappa/2. This is a possible way around checking every finite source dictionary separately. If L=I-K is a genuine central reversible conditional resampling with stationary pair (X,X'), then for the true physical heat kernel p_N relative to vacuum probability,
  A_N=(1/2) E integral |p_N(X,z)-p_N(X',z)|² d pi(z).
This is the Hilbert-Schmidt sum of the ordinary difference forms over an orthonormal physical basis, with vacuum difference zero. It requires the actual gauge-projected physical kernel/measure, not arbitrary raw orbit data. No heat kernel measurement was run. It exposes a full-trace missing inequality rather than paying it.

## 5. Optional polynomial outer-arc filter for COL-17

For its fixed-box insertion sequence F_j=G+integral_[0,Q] x^j dM(x) with positive matrix measure, known Q<1, any polynomial p with p(1)=1 and 0<=p(x)<=delta<1 on [0,Q] gives
  (F_p-delta F_0)/(1-delta)<=G<=F_p,
F_p=sum p_j F_j. For example p is the square of T_d(2x/Q-1)/T_d(2/Q-1), where T_d is Chebyshev, delta=T_d(2/Q-1)^-2. This is exact PSD contamination control, retaining ALL source cross terms. Signed polynomial coefficients can badly amplify data uncertainty; simultaneous Loewner budgets with correct sign and actual time lengths are mandatory. It is a possible accelerated extrapolation, not a variance reduction guarantee.

No independent analytical audit, Lean, actual trace production or mass gap. Standard trace convexity is not novel; the contribution is its integration with the explicit Wilson entropy bound, purity observable, and the full-basis conditional response contract.

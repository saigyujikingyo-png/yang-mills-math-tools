# CP2 — full-tail signed-power cutoff and a fixed-gap certificate

Status: PROVED-DRAFT. This is the exact original-action Wilson conditional
of APO20 PG1, with its engineered cancelling exterior and both caps paid.
It is not the ordinary exterior law, the global magnetic label, or a
physical-time theorem. Every coordinate product below is licensed by that
particular conditional geometry, not asserted for actual arbitrary bands.

Let a_n=I_n(beta)/I_1(beta), n the representation dimension, and
r=a_2^(2w) in (0,1). APO20's normalized global-center quotient channel has
B=T*T=T_(2w), D=Q*Q=Q_(2w). At power k set a=r^k and f=k_(2wk), the
full SU(2) convolution density. Then every row has

\[
 u_k=|B^k|1=\operatorname{TV}(f^{\otimes M},f(-\cdot)^{\otimes M}).\tag{CP2.1}
\]

## All representation degrees, no truncation

Baricz–Ponnusamy arXiv:1010.3346v1 §1 equation(2) gives
I_n²>I_(n-1)I_(n+1), beta>0,n>=1. Hence successive order ratios decrease,
a_n<=a_2^(n-1). Character orthogonality and |chi_n|<=n imply

\[
 \chi^2(f\Vert1)=\sum_{n\ge2}n^2a_n^{4wk}
 \le S(a^2),\quad S(z)=\frac{1+z}{(1-z)^3}-1.
\]

The same inequality bounds all tails of the uniform series. In particular
S(z)<=8z for 0<=z<=1/8. The product L2 norm is exactly
1+chi²(f^M||1)=[1+chi²(f||1)]^M. Two applications of TV<=sqrt(chi²)/2
and the triangle inequality around probability Haar give

\[
 u_k\le\min\{1,\sqrt{[1+S(a^2)]^M-1}\}.
\tag{CP2.2}
\]

If M a²<=1/8, then u_k<=4 sqrt(M) a: exponentiate 1+8a²,
use exp(x)-1<=2x for x<=1, and take the square root. Combining CP1,

\[
 \boxed{\|T\|^2\le r(4\sqrt M)^{1/k}.}\tag{CP2.3}
\]

Choose

\[
 k\ge \frac{2\log(4\sqrt M)}{|\log r|},\qquad k\in\mathbb N.
\]

Then M r^(2k)<=1/(256M)<=1/8 automatically, and

\[
 \boxed{\|T\|^2\le\sqrt r=a_2^w<1.}\tag{CP2.4}
\]

Thus retaining the k-th root recovers a fixed positive contraction at
k=O(log M) when w/beta is bounded above and away from zero. The exact
known norm is r, so this is a weaker yet nonvanishing *certificate* from
signed integrated rows. In contrast, APO20's fixed cycles give exponentially
small row loss and its longer-cycle telescoping gives 1/log² M. This result
is not claimed as a new discovery of the exact conditional spectral gap.

The methodology source is Chen–Kumagai arXiv:1701.06665v2, product-distance
factorization and Proposition2.2, together with Levin–Peres §12.6. The exact
SU(2) constants and center-discrimination calculation are derived here.
No random-scan product-chain theorem is imported into the Wilson conditional.

## The actual center-information transition scale

The preceding bound is conservative. Uniformly over beta,w,k with a=r^k
small, the complete character expansion separates into

    f(g)=1+4a x+e(g)+o(g),  x=Re g,

where e is even and uniformly O(a²), o is odd and uniformly O(a³).
Indeed dimensions3,5,... contribute even characters and dimensions4,6,...
contribute the odd remainder; the same geometric series pays both tails.
Consequently, with l(g)=log[f(g)/f(-g)],

    l(g)=8a x+O(a³),
    E_f l=8a²+O(a⁴), Var_f l=16a²+O(a⁴), E_f|l-E_fl|³=O(a³).

For the mean, use oddness of l and E_f x=a exactly. For the variance use
Haar E x²=1/4 and the even part1+O(a²). All constants can be chosen uniform
for a<=a0<1 small enough; they do not depend on beta or on a hidden
representation cutoff.

Along any integer-parameter sequence M->infinity with M a²->tau in(0,infinity),
the Lyapunov ratio is O(M^(-1/2)). The likelihood sum under f^M therefore
converges to N(8tau,16tau). Central inversion swaps its sign and both
hypotheses. The exact likelihood test gives

\[
 \boxed{u_k\longrightarrow2\Phi(2\sqrt\tau)-1,
 \qquad h_k\longrightarrow2\Phi(-2\sqrt\tau).}\tag{CP2.5}
\]

There is no claim that integer k permits every tau for a fixed beta,w;
the assertion is along sequences that meet the displayed condition.
For M a²->0, CP2.2 gives u_k->0. For M a²->infinity, use the bounded
statistic sum Re(g_j): its means are ±Ma and variance at most M, so
Chebyshev gives classification error at most1/(Ma²); hence u_k->1.
The cutoff is at

    k approximately log M / (2|log r|).

The normal law here describes the likelihood of an exactly integrated
SU(2) density. It is not a Gaussian replacement of Wilson fields.

## Scope control

Uniform rows and independent line increments are specific to APO20 PG1's
admitted but atypical conditioning value. CP3 tests what the untouched
ordinary endpoint staples do; CP4 then pays an actual exterior probability.
These are auxiliary route powers, not repeated physical evolution.

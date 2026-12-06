# Independent checks on Fable’s COL-87–98 audit

## Boundary memory

Let `P` be a reversible, positive semidefinite Markov operator on the gauge-invariant space. Let `x` be its centered norm and `gamma = -log x`. Given stationary path endpoints tilted by `f(X_-m) f(X_m)` and normalized by `c = <f,P^(2m)f>`, the density on `[t1,t2]` is `u(X_t1)v(X_t2)/c`, where `u=P^(m+t1)f` and `v=P^(m-t2)f`. The conditional law of the two outside legs factorizes given the segment, and reversibility identifies the left time reversal with `P`.

For one slice, the Hellinger affinity is `E sqrt(u v)/sqrt(c) <= E f/sqrt(c)`. In the median witness construction in COL-96, `E f <= 1/sqrt(2)` and `c >= 1-4m d_1(w)`. If `c<1/2`, the latter gives `m d_1(w)>1/8`. Otherwise TV at most `1/8` implies `c<=32/49` by the affinity inequality. This gives `m d_1(w)>=17/196` and, by testing approximate top modes, `x^(2m)<=81/98`. Conversely set `g=f-E f`, expand the centered product `uv-c` and use `||P^b g||<=x^b||g||`. With `c>=1/2` and `E f ||g||<=1/2`, this gives `TV^W<=(x^bL+x^bR)/2+2x^(bL+bR)`. The sufficient bound is `gamma min(bL,bR)>=-log((sqrt(2)-1)/4)`. For scale equivalence the admissible window must fit strictly between the endpoints with a physical buffer bounded below, and the converse needs `am` bounded above.

### A scalar event criterion and the limitation of balanced events

For an event `A` with `0<p=pi(A)<=1/2`, define `c_j = <1_A,P^j 1_A>/p`. Assume only that for every invariant such event with `c_(2m)>=1/2`,

    Pr(X_0 in A | X_-m in A, X_m in A) <= p+1/8.       (E)

For `h=P^m 1_A` the bridge probability is `E[1_A h²]/(p c_(2m))`. Cauchy–Schwarz on `A` bounds it below by `c_m²/c_(2m)`, which is at least `c_(2m)` because `P` is positive semidefinite. Thus (E) bounds `c_(2m)<=5/8` and the same bound applies automatically when `c_(2m)<1/2`. The conductance of `P^(2m)` is at least `3/8`. The reversible Cheeger inequality now gives `1-x^(2m)>=9/128`, and hence `gamma m>=-(1/2)log(119/128)`. The all-event statistic is weaker as a test than full TV uniform over all normalized positive densities. It retains the physical gap as a consequence at the same scale. In the other direction W(a) at the midpoint gives (E) at a sufficient physical time, since `1_A/sqrt(p)` belongs to its test class.

For the measurable gauge-invariant space, the Cheeger argument is direct. Write `T=P^(2m)` and let `Q(dx,dy)=pi(dx)T(x,dy)` be its symmetric stationary pair law. For a nonnegative `g` supported on a set of mass at most one half, integrate the boundary flow of `{g²>t}` to obtain `Phi ||g||² <= (1/2)∫|g(x)²-g(y)²| dQ`. Cauchy–Schwarz bounds the right side by `sqrt(2 d_T(g) ||g||²)` where `d_T(g)=<g,(I-T)g>`. For a centered function split at its median into two nonnegative parts. The two squared norms sum to at least the original squared norm and the two Dirichlet forms sum to at most the original form. This gives the constant `Phi²/2` for all centered sources.

Balanced events alone cannot replace (E). Use a stationary Bernoulli rare indicator `R` of mean `p`, with strictly positive reversible transition `P_R=xI+(1-x)Pi_R`, where `Pi_R` refreshes from stationarity. Add an independent auxiliary coordinate refreshed at every step. This product kernel is positive semidefinite with centered norm `x`. For every balanced event `A`, `h=P^m1_A` depends only on `R`, lies in `[0,1]`, and satisfies `E h²>=1/4`. Thus the rare mass in the midpoint bridge is at most `4p`. Given `R`, the bridge leaves the auxiliary coordinate stationary, so the full midpoint TV is at most `3p`. For `p<1/24` even the midpoint TV criterion passes for every balanced endpoint tilt and every `m>=1` while `x` can tend to one. The rare event itself has midpoint retention tending to one for fixed `m` as `x` tends to one. This control works with either a finite or a nonatomic auxiliary coordinate.

The same construction defeats every fixed lower cutoff `pi(A)>=q>0`. Jensen now gives `E h²>=q²` and the full midpoint TV is at most `p/q²`. Choosing `p<q²/8` lets every event above the cutoff pass while the true spectral gap tends to zero.

The original four-dimensional Wilson action supplies an exact single-link escape bound. Under the two-sided event tilt, an interior midpoint link conditioned on the rest still has density proportional to `exp(beta h·q)` on `S³`, with `|h|<=6` from the six staples. For an event whose complement in that link is a Haar hemisphere, such as the sign of one plaquette trace, its conditional escape probability is at least

    L_beta = [integral_(-1)^0 exp(6 beta z) sqrt(1-z²) dz]
             /[integral_(-1)^1 exp(6 beta z) sqrt(1-z²) dz]
           ~ sqrt(12 beta/pi) exp(-6 beta).

For a fixed `h`, the opposite hemisphere minimizes the tilted mass over all sets of Haar mass one half by the density sublevel comparison. Its mass decreases with `|h|` by the monotone likelihood ratio for `h·q/|h|`. Laplace expansion at zero in the numerator and at one in the denominator gives the asymptotic. Aligned staples attain this worst conditional estimate. The local inequality provides an exponentially small escape, whereas (E) requires an order-one escape for a balanced event. A general event can also have full or empty fibers. Thus this explicit Wilson-local bound alone yields no collective physical-time estimate.

### Cell constants and the near-slice quotient baseline

Suppose two Markov rows differ by an unnormalized likelihood ratio in `[exp(-delta),exp(delta)]`. With `L` the unnormalized likelihood ratio, a random variable in `[a,b]`, one has `E L² <= (a+b) E L-ab`. Dividing by `(E L)²` and maximizing over `E L in [a,b]` gives `chi² <= sinh²(delta)` for the normalized likelihood ratio. In S′_k the pairwise row variance estimate can therefore use `sinh²(delta)/2` in place of `(exp(2delta)-1)²/2`. This is through `g=P^k w`, `h=P^(k-1)w`, followed by Cauchy–Schwarz on `g(x)-g(x')=E_(P(x',.))[(L/E L-1)(h-Ph(x'))]` and the independent pair formula for conditional variance. The refined operator remainder is

    [sinh²(delta)/2] (P^(2k-2)-P^(2k)).                (S)

For W, `D` is the full log oscillation of a normalized row density as its starting point varies inside a cell. It is bounded by `2delta` when the unnormalized row comparison has the two-sided log bound `±delta` used in (S). Inside the endpoint product cells the normalized window density has full log oscillation at most `2D`. A likelihood ratio of range factor `r` has normalized TV at most `(sqrt(r)-1)/(sqrt(r)+1)`. Indeed after fixing its mean, convexity of the absolute deviation puts the extremal unnormalized likelihood at the range endpoints, and optimizing the endpoint weights gives the displayed bound. Applied on each product cell and mixed against the tilted cell law, this bounds the TV loss of the coarse endpoint observation by `tanh(D/2)`. For single-slice affinity use `h=sqrt(uv)`, whose cell range factor is at most `exp(D)`. The same second-moment computation yields `sqrt(E[h²|cell]) <= cosh(D/2) E[h|cell]`. Thus the rounded version of W(b) can replace `exp(2D)` by `cosh²(D/2)`.

On a connected Wilson graph, fix a spatial spanning tree and the gauge at its root. Gauge-transform each recorded slice to identity on that tree, and label only the `r=E-V+1` remaining links. The representatives of two configurations with the same quotient label agree on tree edges and differ by at most `eta` per other edge. For invariant `w`, `P^k w` and `P[(P^(k-1)w)^2]` are unchanged by these representative choices. The raw Wilson rows of the representatives have unnormalized ratio `exp(beta (x-x')·y)` with absolute log bounded by `delta=beta r eta`. Formula (S) holds with rank at most `M^r`. The same symmetry argument works for the two endpoint likelihoods in W. This is ordinary finite-cutoff Wilson row control. The label count remains exponential in the spatial volume. The estimate only improves the near-slice rounding baseline and does not lower the collective eigenvalues.

In the exact two-dimensional ordinary Wilson circle with `N` links, the magnetic term is absent and the transfer is a product of central one-link kernels. For the normalized character `w=tr H`, the electric kernel averages each link’s defining representation with scalar `q=I_2(beta)/I_1(beta)`, so `P w=q^N w`. Omitting any link from a one-slice observation makes `E[w|observation]=0` because the link remains an independent Haar variable in the stationary slice. At distance `k`, the loss on `w` is consequently one and `d_(2k)(w)=1-q^(2Nk)`. A uniform relative bound like S′ cannot follow from such an omission when `k gamma` tends to zero. This includes omitting the sole non-tree link on the circle. The actual four-dimensional magnetic law is outside this exact independence argument.

The same circle gives an analytic buffer obstruction. The character has a bounded Haar density, and its mean-square change at distance `b` is `2(1-exp(-gamma b))`. For `A={w>0}`, the sign-change probability is therefore at most `C delta+2(1-exp(-gamma b))/delta²` for any `delta>0`. When `gamma m` tends to zero, the signs at `-m`, `0` and `m` coincide with probability tending to one. Since `pi(A)=1/2`, `c_(2m)` tends to one and the conditional midpoint probability in (E) tends to one. Thus the midpoint TV is at least `1/2-o(1)`. This covers fixed lattice buffers at weak coupling. With fixed `N` and the two-dimensional scaling `beta` of order `a^-2`, it also covers buffers of fixed physical duration, since `gamma` is of order `N/beta` while the physical spatial extent shrinks to zero.

## The clock barrier and its diagnostics

At fixed `u`, set `B=A b V-R` and `M=F+(Ab+2D0/beta-b'/b)R`. If `A>sup_u lambda_max(R,bV)`, then `B` is positive definite and one can use `lambda(u)=-max(0,lambda_max(M,B))` in (94.7). Continuity gives local boundedness. In the other direction the differential comparison in (94.8), together with the left initial condition of the Chat packet, gives `G<=A` for each source tested. Thus strict feasibility above the supremum and necessity at it hold. Feasibility at equality is a separate boundary case and need not hold. A profile `A(u)` similarly adds `A' b V` to the RHS, with a budget `int b A du`, provided the initial comparison applies. The source must be held fixed when integrating its response. For a source span, integrating the pointwise supremum can exchange the maximizing direction along the clock and increases the budget.

The J2 proof gives the upper bound `log[1+2 kappa' integral_1^(beta/theta0) z^(2kappa-2) dz]` on the late-window cost. For `kappa>1/2` it is at most `(2kappa-1) log(beta/theta0)+O(1)`. At `kappa=1/2` the upper bound is `log[1+2 kappa' log(beta/theta0)]`. For `kappa<1/2` it is bounded in `beta/theta0`. These two cases qualify the last sentence of J2.

### An interior peak missed by both endpoint diagnostics

This is a Gaussian-mark channel with four latent states, independent symmetric signs `Y,J`, mark `Z_t=tY+sqrt(t)xi`, and test source `U_beta=Y+exp(-beta/8) J`. It is neither an original Wilson law nor the Wilson `W_+` source class. Since `E[Y|Z_t=z]=tanh z`,

    V(t) = exp(-beta/4) + D_1(t),
    R(t) = D_3(t),
    D_j(t)=exp(-t/2)/sqrt(2pi t) integral_R exp(-z²/(2t)) sech(z)^j dz.

The marginal mark density is `exp(-t/2) exp(-z²/(2t)) cosh(z)/sqrt(2 pi t)`, and the posterior covariance `Cov(U_beta,Y|Z_t)` is `sech²(z)`. Dominated convergence gives `D_1(t) ~ sqrt(pi/2) exp(-t/2)/sqrt(t)` and `D_3(t) ~ D_1(t)/2`. The integrals `pi` and `pi/2` follow by substituting `y=tanh z`. It follows that

    (beta/4)G(beta/4) ~ beta/8,
    beta G(beta) = O(sqrt(beta) exp(-beta/4)),
    V(beta/2)/V(beta) = 1+O(beta^(-1/2)).

The two endpoint diagnostics can both have the values associated with little late response even as the interior violates a uniform `tG<=C`. The large interior cost can be detected without differentiating a noisy variance estimate. For dyadic precisions `t_j=2^j t0`, use the paired same-source statistic

    Delta_j(U) = log[V_U(t_j)/V_U(t_(j+1))] = integral_(t_j)^(t_(j+1)) G_U(t) dt.

Use the last partial bin if the endpoint is between two dyadic precisions. A uniform bound on all these integrals gives an `O(log(beta/t0))` tail budget without a pointwise assumption. In the control the bin `[beta/8,beta/4]` gives `beta/16+(log 2)/2+o(1)`. Bins diagnose accumulated cost and can miss a high narrow peak of negligible integral. They work for synchronous precision and for the randomized clock when expressed in its monotone mean precision coordinate. In four-dimensional Wilson the required source-uniform estimates on these bins remain open.

## Sources and verification

- [Fable, AUDIT-COL87-98 at 48393aaf](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/48393aafdebbae4129d10977f346071c5cd41b6d/research/fable-window-audit-2026-12-05/AUDIT-COL87-98.md), §§2.2–2.5 for W, §§3.3 and 3.5–3.7 for J2, the Wilson circle and the barrier, and §4.5 for rounded observations.
- [Chat COL-96–98 at 2cf0bc2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2cf0bc228cd628e93e958390f31fe7f0933288a5/research/frontier-method-distillation-2026-12-03/nonperturbative-stability-distillation-1206/MATH.md), COL-96 and COL-97 for the median witness, genuine stationary boundary tilt, and physical slab quantifiers.
- [Chat COL-93–95 at af79bd6](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af79bd67eb39374268cf7175b789b1804537ee3f/research/frontier-method-distillation-2026-12-03/gccr-mesoscopic-clock-locality-1206/MATH.md), (94.2) and (94.5)–(94.10) for the clock initial condition, far score, and constant barrier.
- [Lawler and Sokal, *Bounds on the L² spectrum for Markov chains and Markov processes*, Trans. AMS 309(2), 557–580 (1988)](https://doi.org/10.1090/S0002-9947-1988-0930082-9), general-state-space background for the conductance step. The constant used here follows from the short argument above.
- `check_second_reading.py` verifies finite rational event and likelihood controls and evaluates the exact four-latent-state Gaussian-mark integrals by one-dimensional quadrature. `CHECKS.json` records the numerical results. These controls are separate from the analytic two-dimensional Wilson calculation and the conditional Wilson single-link bound.

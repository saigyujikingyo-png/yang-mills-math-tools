# A local joint-moment certificate for bad-patch prices

2026-12-06. Exact probabilistic implications, with a Gaussian conditional
example. This supplies an input format for the local-bad-patch theorem. It
does not assert that the actual coarse Wilson measure is Gaussian or already
satisfies the required moment estimates.

## 1. Actual-law exponential-moment interface

Let P be the actual common measure used to define the center imbalance. For
each deterministic patch label b let X_b>=0, and let its bad event C_b satisfy
C_b subset {X_b>=H_b}. Suppose there are t>0 and finite c_b such that, for
every finite set S of distinct labels,

    log E_P exp(t sum_(b in S) X_b) <= sum_(b in S) c_b.       (JM1)

Then

    P(S subset C) <= product_(b in S) r_b,
    r_b = min(1, exp(c_b-t H_b)).                            (JM2)

For the uncapped prices this is exponential Markov. To justify capping at 1,
apply the uncapped bound only to the subset of S with price below 1; the event
that every label in S is bad implies that every label in that subset is bad.
No independence is required. Single-label moment bounds alone do not imply
(JM1). In particular, perfectly correlated rare flags cannot be multiplied.

The same conclusion holds when (JM1) is proved uniformly conditional on any
retained environment and then averaged under the actual environment law.
It also holds if a reference moment bound is supplemented by a *local marked*
normalization comparison

    log E_P exp(t sum_S X_b)
      - log E_reference exp(t sum_S X_b) <= sum_S delta_b.

One then adds delta_b to c_b. A bound proportional to the whole volume in
place of sum_S delta_b is not the local certificate needed here.

## 2. Gaussian overlap lemma

Condition on a retained environment xi. Assume Y|xi is a centered real
Gaussian with covariance 0<=C_xi<=K I, K>0. Let L_b(xi) be linear maps with
||L_b||<=1 and trace(L_b* L_b)<=d_b. Suppose their total read overlap obeys

    sum_b L_b* L_b <= nu I,   nu>0,                         (JM3)

uniformly in xi. Set X_b=||L_b Y||^2. For any 0<s<1, choose
t=s/(2 nu K). Then (JM1) holds with

    c_b = -d_b log(1-s)/(2 nu).                            (JM4)

Proof. For S put G_S=sum_(b in S) L_b*L_b and
A=C_xi^(1/2) G_S C_xi^(1/2). Its eigenvalues satisfy
0<=lambda<=nu K and trace A<=K sum_S d_b. The Gaussian determinant identity
gives

    log E exp(t Y*G_S Y) = -1/2 log det(I-2t A).

Convexity and the chord through 0 and s imply

    -log(1-x) <= [-log(1-s)/s] x,   0<=x<=s.

Use x=2t lambda and the trace bound to get (JM4). This also covers singular
covariances by restricting to their range or by an epsilon approximation.
All estimates are uniform in xi, so a conditional Gaussian mixture is allowed.

In particular s=1/2 gives

    r_b <= min(1, 2^(d_b/(2 nu)) exp[-H_b/(4 nu K)]).       (JM5)

If d_b=d>0 and H_b=H>d K, optimize with s=1-d K/H to obtain

    r <= exp{ -d/(2 nu) [H/(d K)-1-log(H/(d K))] }.         (JM6)

If d=0, the maps vanish; with H>0 the bad events are empty and may be
assigned price zero instead.

The overlap nu is a real cost. Reusing one Gaussian coordinate in n flags
forces nu>=n; treating those n flags as independent is false. A covariance
bound without a Gaussian or appropriate exponential-moment hypothesis is
also insufficient.

## 3. Coupling this input to the local-bad-patch gate

Write s_b for the full face footprint size of bad patch b. Once (JM2) holds
under the actual common law, its contribution to the local incidence budget
is

    sum_(b: e touches P_b) r_b exp[(kappa+alpha)s_b].

This is added to the good-potential marker budget at each edge. Bad patches
may occur at a number proportional to volume. Their positions and footprint
prices, not the probability of an entirely good box, determine the bound.
All effects made uncontrolled by a bad patch, including a long interaction's
whole chosen filling, must fit inside the paid footprint.

## 4. An explicit sufficient example, not Wilson RG data

Assume each edge touches at most six good one-face markers with probability
envelope 1/250, and at most twelve bad footprints of size at most six. For the
bad labels assume the conditional Gaussian hypotheses with K=1, nu=2,
d_b<=3 and H_b>=160. With alpha=kappa=1, (JM5) gives

    incidence <= (6/250)e^2 + 12*2^(3/4)e^(-8) < 1/4.

The strict inequality has an elementary rational certificate: e^2<8,
2^(3/4)<2 and e^8>2500 imply incidence < 0.192+0.0096=0.2016.
For periods (N0,N1,N2,N3)=(8,4,4,4), the local-bad-patch theorem then gives

    |b| <= 8 e^(-16) < 8/2500^2 < 1/40000.

These numbers demonstrate that the *combined* good and bad budgets can meet
the existing finite magnetic target without an all-good event. They are
assumptions of an example, not measured effective couplings, a certificate
for a weak-coupling Wilson trajectory, or a neutral-purity certificate.

## 5. Remaining physical input

The relevant source lesson is to retain joint failures with their complete
read supports and reserved tail cost. For Wilson RG the task is to derive
(JM1), or a more efficient actual-law joint inclusion bound, for the real
nonlinear, constrained coarse construction and all relevant sectors. An
auxiliary Gaussian tail only pays the fluctuation layer to which its exact
conditional-law hypotheses apply. Coarse holonomy, large fields, dependent
normalizations and winding labels remain part of the proof obligation.

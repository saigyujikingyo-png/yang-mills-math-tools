# ETD35 TG1–TG4 — thermal adjoint anchors, spatial slices and inverse response

2026-12-08. PROVED-DRAFT; finite original Wilson law, pending outside review.
Base: afbccabc773be13c5164844eda5b67dc888bc015.
The operator in this file is a classical covariant connection Laplacian on
adjoint vertex fields. It is not the physical transfer Hamiltonian.

## 0. Exact law and inherited input

Take a four-dimensional rectangular periodic lattice, every side at least four,
normalized SU(2) Haar links, exponent sum_p beta_p W_p with
0 <= beta_p <= beta. Fixed center corrections and arbitrary mixtures of fixed
recorded label sectors are allowed. Any inserted nonnegative integrable source
must avoid every private link being integrated in the particular theorem.
All conditional statements first fix the label and all other original links.

ETD31B LI1 supplies the following verified-in-scope calculation, reused without
new credit. A private link belongs to six original faces. Two private links
sharing no original plaquette are conditionally independent, with S3 laws
e^(H.u)/F0(h), h<=6 beta, F0(h)=2 I1(h)/h. Fixed left/right translations and
inversion preserve this form. Put

    a(h)=I2(h)/(h I1(h)), a(0)=1/4,
    b(h)=I3(h)/I1(h)=1-4a(h).

The second moment is a I4+b nn^T, a is decreasing, and every positive quadratic
form Q satisfies E Q^2 <= 3(E Q)^2. For two such independent holonomies
A=(a0,a_vec), B=(b0,b_vec), put

    N=2|a_vec cross b_vec|^2, L=|a_vec|^2+|b_vec|^2,
    H_AB=(I-Ad A)^T(I-Ad A)+(I-Ad B)^T(I-Ad B),
    kappa=lambda_min(H_AB).

Then E N^2<=9(E N)^2 and

    H_AB=4[L I-a_vec a_vec^T-b_vec b_vec^T],
    kappa=2[L-sqrt(L^2-2N)] >= 2N/L,

with zero cases read continuously. These are conditional moments; no
unconditional moment-ratio assertion is made. DLMF 10.29.4 and 10.32.2 plus
the positive-order Bessel Turan inequality are the inherited analytic inputs.

## 1. TG1: remove the unnecessary beta power in the anchor

Write a_A=a(h_A), b_A=b(h_A), x=Im(n_A), and similarly a_B,b_B,y.
The exact second moments give

    E L=3(a_A+a_B)+b_A|x|^2+b_B|y|^2,
    E N=12a_A a_B+4a_A b_B|y|^2+4a_B b_A|x|^2
          +2b_A b_B(|x|^2|y|^2-(x.y)^2).

With a_min=min(a_A,a_B), every term is nonnegative and

    E N >= 2 a_min E L.                                      (TG1.1)

For the constant term use 2a_A a_B>=a_min(a_A+a_B).
Paley–Zygmund gives P(N>=E N/2)>=1/36, while Markov gives
P(L>72 E L)<=1/72. On their simultaneous event,
kappa>=2N/L>=a_min/36. Therefore, uniformly over every legal exterior,

    P(kappa>=a(6 beta)/36 | exterior) >= 1/72.                (TG1.2)

The strength is asymptotic to 1/(216 beta), with no auxiliary mean-energy or
reflection-positivity hypothesis. This is a different self-normalized estimate
from the inherited beta^-2 bound obtained by simply using kappa>=N.
Mendelson's small-ball mechanism motivates using a relative moment estimate;
his independent-design learning theorem is not applied to the Wilson law.

## 2. TG2: anchors entirely inside a spatial slice

Fix time coordinate tau=2; spatial coordinates are 0,1,3. At a base point x
in a fixed time slice choose

    A_x=U_01(x), B_x=U_03(x),
    private links e_A=(x+hat1,0), e_B=(x+hat3,0).

The loops share U_0(x), which is FROZEN. The two private parallel links have
offset hat1-hat3, so no original plaquette contains both. Each appears once
in its loop. Their true conditional laws therefore satisfy Section 1.
This addresses ETD31B GA1's explicit failure to control a spatial slice.

Choose seeds with spatial coordinates 0,4,...,4(floor(N_j/4)-1).
Within one slice all selected private links are pairwise non-cofacial and no
observed loop uses a different seed's private link. Thus the seed events are
independent only after conditioning on their common actual complement.
Different time slices need not be independent; a union bound suffices.

Let n_j=floor(N_j/4), j in {0,1,3}, and choose integers 1<=r_j<=n_j.
Partition seed indices into chunks of sizes r_j through 2r_j-1, absorbing
remaining physical lattice sites in the last chunk. Each corresponding vertex
box has at least P=product r_j seeds, at most

    M=product_j(8r_j-1) vertices,
    D=sum_j(8r_j-2) coordinate-path length,
    B_box=product_j floor(n_j/r_j) boxes.

No loop at a selected seed leaves its box. Choose the first occupied seed
in each box by a fixed rule depending on the links, not on the tested field.
For an adjoint field f the two length-four loop telescoping inequalities give

    kappa_0 |f(seed)|^2 <= 8 E_box(f).                        (TG2.1)

The factor is 8, rather than GA1's 4, because the two loops share one edge.
Each original positively oriented edge is counted once in E_box. Coordinate
paths to the chosen seed have congestion at most M D. Minkowski gives

    ||f||_box <= [sqrt(8M/kappa_0)+sqrt(MD)] sqrt(E_box(f)).

Internal edge sets of the boxes are disjoint. Dropping other nonnegative edges
is legal. Consequently, simultaneously for all f and all time slices,

    lambda_min(L_U,spatial) >=
       kappa_0 / [ M (sqrt(8)+sqrt(kappa_0 D))^2 ]             (TG2.2)

except on an event of probability at most

    N_tau B_box (1-p_0)^P.                                  (TG2.3)

One can take kappa_0=a(6 beta)/36, p_0=1/72 from TG1.
Section 3 proves the better pair

    kappa_0=1/[64(1+6 beta)], p_0=1/2.                       (TG2.4)

For balanced boxes take r=ceil(log_2(N_tau V_spatial/delta)^(1/3)),
provided each n_j>=r. Then (TG2.3)<=delta, M=O(log(V/delta)),
and D=O(log(V/delta)^(1/3)). If beta grows logarithmically with reciprocal
lattice spacing at fixed positive physical side lengths, (TG2.2) gives a
dimensionless lower bound of order [beta log(V/delta)]^-1, hence log^-2
when delta is a fixed power of the spacing. This statement is about the
spatial adjoint connection only. It supplies no center-odd transfer gap.

Sources avoiding all selected private links are legal directly. The
source-free probability can also be reweighted by an already proved finite
source density price, e.g. APO20 SP5 in its exact unpinned gauge-source scope;
that is an inherited adapter, not a new event or unrestricted source theorem.

## 3. TG3: the complete lower tail, and a divergent local inverse

Positive-proportion occupation does not justify averaging an inverse anchor.
We now pay that separate issue through an exact two-coordinate S3 marginal.

Let u have a vMF law of concentration h on S3, and let x be its orthogonal
projection onto any fixed real two-plane. In orthogonal coordinates write the
field H=(A,B), b=|B|. Haar disintegration gives, for |x|<1,

    f_H(x)=exp(A.x) I0(b sqrt(1-|x|^2)) / [pi F0(h)].         (TG3.1)

This is a density with respect to two-dimensional Lebesgue measure. No
independent coordinate approximation is involved. Two elementary integral
bounds, proved from the DLMF formulas, are

    F0(h) >= [4/(3 pi e)] exp(h)/(1+h)^(3/2),
    I0(t) <= sqrt(2) exp(t)/sqrt(1+t).                        (TG3.2)

For the first bound integrate u0=1-z with 0<=z<=1/(1+h);
sqrt(2z-z^2)>=sqrt(z) and exp(-hz)>=e^-1.
For the second use both I0(t)<=e^t and
1-cos(theta)>=2theta^2/pi^2 on [0,pi], extending the Gaussian integral
to infinity.

For |x|<=1/2 these bounds imply the simple universal bound

    f_H(x) <= 8(1+h).                                       (TG3.3)

Indeed, if b>=h/2, then b sqrt(1-|x|^2)>=sqrt(3)h/4 and
A.x+b sqrt(1-|x|^2)<=h by Cauchy–Schwarz. The prefactor in
(TG3.2) is less than 8(1+h). If b<h/2, the exponent is at most
sqrt(3)h/2: the maximum over |x|<=1/2 occurs at the displayed boundary.
Since 1-sqrt(3)/2>=1/8 and
sqrt(1+h) exp(-h/8)<=2, the same constant 8 suffices.
Thus, for 0<=u<=1/4,

    P(|projection_2 u|^2<=u) <= 32(1+h) u.                  (TG3.4)

Now if |a_vec|>=|b_vec|, the exact anchor formula implies
kappa>=2|projection_(a_vec perpendicular) b_vec|^2.
The converse ordering gives the same statement with A,B interchanged.
Condition on A in the first event and on B in the second, using their true
conditional independence. A zero imaginary vector has Haar probability zero.
For t<=1/2 use (TG3.4); for larger t the right side below is already >=1.
With C_beta=32(1+6 beta), we obtain, for all t>=0,

    P(kappa<=t | exterior) <= min(1,C_beta t).              (TG3.5)

This proves (TG2.4) and implies for 0<p<1

    E(kappa^-p | exterior) <= C_beta^p/(1-p).               (TG3.6)

The exponent one is sharp at zero. For any A with nonzero imaginary part,
the Rayleigh quotient along its imaginary axis gives
kappa<=4|projection_(a_vec perpendicular) b_vec|^2.
The B density relative to Haar is at least exp(-h_B)/F0(h_B)>=exp(-12 beta).
Haar's two-plane projection is uniform on the unit disk. Hence

    P(kappa<=t | exterior) >= exp(-12 beta) t/4,
        0<=t<=4.                                          (TG3.7)

The positive lower constant may be tiny, but for every finite beta it gives

    E(kappa^-p | exterior)=infinity for every p>=1.         (TG3.8)

This is an analytic divergence, not a failed numerical integration.
In particular a local mean inverse or resistance cannot be silently charged
to the positive-proportion anchor theorem. Both (TG3.5) and (TG3.7) are for the
actual continuous conditional law.

## 4. TG4: an actual redundant patch repairs the inverse moment

Assume the spatial direction 1 has period at least eight. Take two seeds
x and x+4 hat1 and the two plaquette pairs of Section 2. Their four private
links are pairwise non-cofacial. Transport the second pair to x along the four
direction-1 edges joining the roots. This stem contains no private link,
because all private links have direction 0; it is fixed in the common
conditional exterior. Let P be its holonomy and set

    H_patch=H_x + Ad(P) H_(x+4hat1) Ad(P)^T.

These are four genuinely integrated original private links, not two
independent samples of the exterior. Conditionally,

    lambda_min(H_patch) >= kappa_1+kappa_2,

and kappa_1,kappa_2 are independent. By (TG3.5) each stochastically dominates
a uniform random variable on [0,1/C_beta]. Product stochastic domination gives

    E[lambda_min(H_patch)^-1 | exterior]
       <= 2 C_beta log 2,                                  (TG4.1)
    E[trace(H_patch^-1) | exterior] <= 6 C_beta log 2.        (TG4.2)

The identity E[(U+V)^-1]=2 log2 for independent uniforms on [0,1] follows by
direct integration. More generally, for 0<p<2, p!=1,

    E[lambda_min(H_patch)^-p | exterior]
      <= C_beta^p [2^(2-p)-2]/[(1-p)(2-p)],                 (TG4.3)

with the continuous value 2 C_beta log2 at p=1. This is a sufficient
range, not a claim of sharpness for the four-holonomy matrix.
It remains valid after integrating the correlated exterior and permitted
source. This redundant continuous block pays an actual O(beta) mean inverse
where a single pair has infinite mean inverse.

The same fixed stem gives a finite original-edge Dirichlet comparison if
needed, with the complete stem/loop congestion retained. It does not turn the
adjoint matrix into a signed center loss, and no source-dependent stem may be
chosen without paying its new conditional law.

## 5. Scope controls

- Abelian U(1) embedded along a fixed axis has a common invariant adjoint
  direction; the deterministic anchor vanishes. Noncommutation is present in
  the SU(2) input, but its beta-dependent thermal scale is not confinement.
- A non-Gauss or high-representation physical gap is not inferred. These are
  three-dimensional adjoint vertex vectors and their covariant gradients.
- Unconditional exterior independence, a full interacting Wilson sampler,
  a formal kernel proof and independent outside-model review are not claimed.
- The center augmentation in CENTER-HOMOLOGY.md uses a separately restricted
  uniform-prior/dyadic law. Its extra hypotheses are not silently imported
  here, and the general conditional source contract here is not exported there.

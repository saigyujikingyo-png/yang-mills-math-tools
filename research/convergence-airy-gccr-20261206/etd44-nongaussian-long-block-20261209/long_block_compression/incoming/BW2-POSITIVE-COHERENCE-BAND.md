# BW2 — a paid positive coherence band for the actual Wilson operator

Status: **PROVED-DRAFT**, using the explicitly proved actual kinetic tilt of ETD36. This upper comparison does **not** use ETD39's reflection-positivity/full-window curvature input. It does not estimate a physical mass gap. All labels, multiplicities and original magnetic interactions are retained before the displayed, paid phase-average approximation.

## 1. Contract and operator moments

Use G,V,lambda,N at one actual original-edge cut as in BW1, on the full Gauss physical Hilbert space, beta>=1, ordinary periods>=4. The argument also permits fixed spatial Wilson signs because the kinetic comparison retains the same magnetic multiplier, but no comparison between separately normalized twist sectors is inferred. We use no pinning.

Put `a0=2 log(2)/21`, `b0=2 log(2)/7`. For k=1,2 set

`B_k=max{(k/(a0 e))^k,(2k/(b0 e))^(2k)}`, `M_(2k)=512 B_k`.

For m<=3 beta, `6 Phi_beta(m/3)>=2m^2/(21 beta)`. For m>3 beta, it is at least 2m/7. Maximizing the resulting elementary Gaussian/exponential functions proves

`m^(2k) <= B_k beta^k 2^[6 Phi_beta(m/3)]`.

The actual kinetic tilt, proved in BW1 section 2 independently of its lower theorem, therefore gives

`V* N^(2k) V <= M_(2k) beta^k lambda I`.

These are forms for every physical input, not moments of an assumed independent charge law. In particular `N^k V` has a bounded extension. Since G=VV*, polar decomposition gives

`||N G^(1/2)||^2 <= M_2 beta lambda`,

`||N^2 G^(1/2)||^2 <= M_4 beta^2 lambda`.

It follows that NGN and N^2G, GN^2 extend to bounded operators and

`||[N,[N,G]]|| <= 2 (sqrt(M_4)+M_2) beta lambda =: D beta lambda`.

The symbols are first evaluated on the finite-charge core. The displayed bounded extensions define the commutator on the whole Hilbert space. This avoids an unbounded-generator domain assumption.

## 2. Explicit positive compact-band phase kernel

For integer w>=1 define

`D_w(t)=sum_(j=0)^(w-1) exp(i j t)`,

`Z_w=integral |D_w(t)|^4 dt/(2 pi)=(2 w^3+w)/3`,

`j_w(t)=|D_w(t)|^4/Z_w` on [-pi,pi].

j_w is even, nonnegative and normalized for dt/(2pi). Its Fourier support is |k|<=2w-2, with exact rational coefficients

`jhat_w(k)=Z_w^(-1) sum_l (w-|l|)_+ (w-|k-l|)_+`.

All these coefficients are nonnegative and jhat_w(0)=1. The phase channel

`J_w(G)=integral j_w(t) exp(i t N) G exp(-i t N) dt/(2pi)`

is completely positive, unital as a map, norm contractive, physical and electric-sector preserving. It has the exact band identity

The integral is initially the weak (equivalently strong on each vector) integral of bounded conjugates. Here it also agrees with a norm integral: the first commutator has a bounded extension by the displayed second moment, and finite-charge approximation gives norm continuity of the conjugation orbit. Thus no norm-measurability assumption on a general unbounded-generator orbit is hidden.

`Q_m J_w(G) Q_n=0` whenever |m-n|>2w-2.

The infinite label set and the entire multiplicity spaces stay present. No high-label truncation or replacement of the magnetic kernel is hidden.

Here “positive” means positive semidefinite as a Hilbert-space operator. The charge-phase unitaries need not act as positive coordinate multipliers. Consequently this construction does not assert a pointwise nonnegative coordinate kernel, a new Wilson probability measure, or a Markov sampling law. Its output is a paid operator approximation to the original G.

## 3. Relative norm cost

Using `|D_w(t)|<=min(w,pi/|t|)` and splitting the positive half integral at pi/w gives

`integral t^2 |D_w(t)|^4 dt/(2pi) <= (4 pi^2/3) w`.

Since Z_w>=2w^3/3,

**`integral t^2 j_w(t) dt/(2pi) <= 2 pi^2/w^2`.**

The even phase average cancels the first commutator. The second-difference integral identity, initially on finite-charge spectral projections, gives

`||exp(i t N)G exp(-i t N)+exp(-i t N)G exp(i t N)-2G|| <= t^2 ||[N,[N,G]]||`.

The finite projections commute with N and are contractions, so the same bound passes to the bounded full operator by strong convergence. Thus

**`||G-J_w(G)||/lambda <= C_J beta/w^2`,**

`C_J=2 pi^2 (sqrt(M_4)+M_2)`.

The constants are explicit and intentionally unoptimized. Unlike a bare Fourier-entry bound, this is a full physical operator norm, with the actual common Perron normalization. Every source superposition and all center sectors are included. Choosing w>=sqrt(C_J beta/epsilon) produces a positive charge band with error at most epsilon*lambda.

Together with BW1, this establishes a necessary thermal coherence scale and an explicit sufficient fixed-tolerance scale at one switch, under their respective assumptions. It does not prove that a band of that width has a useful centered spectral gap.

## 4. Several switches and physical time — deductions, zero extra event count

For s mixed vertices, the partial central isotypic projectors commute (left and right group actions on a shared edge commute), hence the N_x commute. The phase channels commute and are norm contractions. Telescoping therefore proves

`||G-(product_x J_(w_x,x))(G)||/lambda <= C_J beta sum_x w_x^(-2)`.

Equal widths w>=sqrt(C_J beta s/epsilon) suffice. No vertex independence is assumed; all actual crossing faces are still in G. This is an upper construction with an area-dependent cost, not a proof that sqrt(s) is necessary or optimal.

Let T be this positive averaged operator and epsilon<1 its relative error. Contractivity gives `||T||<=lambda`, while `||T||>=(1-epsilon)lambda`. The full one-step normalized operator error is at most 2epsilon and hence the error after N_phys powers is at most 2N_phys epsilon by telescoping between positive contractions. A replacement at every microscopic time step therefore needs epsilon of order a for N_phys*a tending to fixed positive physical time. No polynomial local error is promoted to an infrared spectral conclusion.

Replacing only the central factor in `G^q G G^q` costs epsilon*lambda^(2q+1), without N_phys accumulation, but leaves the actual half-blocks G^q to be controlled. This inherited central-cut strategy does not calculate their dynamics. Neither version supplies a uniform centered contraction.

## 5. Controls and exact scope

The proof uses compact-group representation tails and positive operator averaging. It has corresponding Abelian forms and does not distinguish confinement from Maxwell behavior. It supplies an honest finite-band numerical target while keeping the nonperturbative gap explicitly open. No circuit of bounded spatial depth, finite total rank, efficient contraction algorithm, ground-state preparation, or continuum result is asserted.

## Primary reading and the new adaptation

The recorded obstacle was positivity and the missing original-law norm cost after band deletion. A. Shadrin, Cambridge Part III *Approximation Theory*, Lecture 9, https://www.damtp.cam.ac.uk/user/na/PartIIIat/b09.pdf : complete Lemmas 9.4/9.6, Definition 9.5 and the second-difference proof were read. They give the positive fourth-power kernel and its second moment. The actual Wilson charge moment, bounded commutator, physical-sector map and Perron-relative comparison are derived here; the source contains no Wilson theorem. Watrous chapter 4 was read for the mixed-unitary construction and complete pinching proof. No Lean replay is claimed.

# TS3 — physical slice posterior and its exact source operator

Status: PROVED-DRAFT. Law and geometry: REPORT.md §0. Uniform temporal
twist prior, fixed arbitrary static magnetic twist k. No gap estimate.

## Obstacle and source mechanism

The topological expansion leaves the actual high-beta source matrix.
Electric-flux Fourier projection (von Smekal–de Forcrand,
hep-ph/0205002v1 §2, eqs.2–3) and Lüscher's positive transfer construction
distinguish a diagonal source insertion from propagation between slices.

Let A=P_G T be the exact physical transfer with all magnetic factors.
Set
\[
E_e=|H|^{-1}\sum_h\chi_e(h)C_h,\qquad
d_e(N;x)=[E_eA^N](x,x).
\]
The continuous kernel of the positive operator E_e A^N has nonnegative
diagonal by its spectral/feature expansion. Exact temporal gluing gives
\[
d_e(N;x)=|H|^{-1}\sum_h\chi_e(h)[A^N](C_hx,x).
\]
Every twisted kernel appearing here is strictly positive.

The merged Wilson initial-slice marginal is d_0(N;x) dx/Z_0(N).
Its exact posterior for the character chi_e(h) is
\[
\boxed{r_e(N;x)=d_e(N;x)/d_0(N;x),\qquad
       0\le r_e(N;x)<1\quad(e\ne0).}                 \tag{TS3.1}
\]
Some character values are negative and the corresponding kernels are
positive, proving the strict upper inequality. Compactness provides a
margin at a fixed finite lattice, without a refinement margin.

For a slice source family,
\[
B_{ab}=Z_0^{-1}\int\overline F_aF_b\,d_0\,dx,\qquad
A_{ab}=Z_0^{-1}\int\overline F_aF_b\,d_e\,dx.          \tag{TS3.2}
\]
Thus 0≤A≤B as Hermitian forms. On the complete actual source space the
operator is multiplication by r_e, so
\[
\boxed{\sup_{F\ne0}\frac{\int|F|^2d_e\,dx}{\int|F|^2d_0\,dx}
       =\max_xr_e(N;x).}                            \tag{TS3.3}
\]
A maximizing sequence can already be gauge invariant and center even:
r_e has both invariances, and continuous functions localized near its
maximum suffice. No charged microscopic source is needed to probe this
worst-case quantity.

The physical transition norm instead is
\[
q_e(N)=\|E_e(A/\lambda_0)^N\|.                       \tag{TS3.4}
\]
There is no identity between TS3.3 and TS3.4. TS4 supplies exact controls
showing the distinction is quantitatively essential.

## Prior audit

For a general positive temporal prior pi,
\[
D_\pi=\sum_h\pi(h)C_h=\sum_q\widehat\pi(q)E_q.
\]
The signed insertion has coefficients hat_pi(q+e). Positivity of pi(h)
does not imply positivity of all Fourier coefficients. Uniform subgroup
priors give projectors; arbitrary nonuniform or translated-coset priors
need a separate sign audit. TS3.1–TS3.3 are not silently extended to
incompatible original priors. Static k mixtures may be pooled in positive
diagonal formulas, but different Perron normalizations must stay separate
for spectra.

## Relation to the inherited six-edge obstruction

APO20's posterior after only target-star integration can have both signs
and locally identify the target class. Here all variables off a physical
time slice have been integrated, and the precise full temporal Fourier
sum identifies a positive electric-sector diagonal. This is a new object
with a different retained sigma-field, not a change in the old proof.
The equality makes physical source coverage explicit; it does not prove
a small high-beta posterior.


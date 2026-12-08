# H5 — Exact Wilson-chain angular mixing, with every side weight retained

Status: **PROVED-DRAFT** for isolated normalized Wilson chains and the exact
comparison contract. **OPEN** for an effective four-dimensional embedding
with affordable original side weights and physical source coverage.

## Trigger, primary retrieval and mechanism

H4 supplies a paid finite-time heat law but does not identify that law inside
a Wilson integral. A heat-kernel analogy cannot replace the actual Wilson
step spectrum. We return to the exact factor `exp(beta Re g)`.

Retrieved: Luscher–Weisz, arXiv:hep-lat/0108014v1, Section 3.2–3.3,
equations (3.6)–(3.9), read in the original PDF. Their exact nested
conditional integration retains the sublattice normalization and all fixed
boundary dependence. Their separate confinement discussion in (3.11) is not
an imported decay theorem. NIST DLMF 10.32.2 and 10.29.1–2 were reopened for
the Bessel integral and recurrence. The ETD26 all-spin Wilson coefficient
argument is inherited and reproduced below where needed; its previous
execution counts are not counted here.

## Exact one-step orbital density

Let `p_beta(g)=exp(beta Re g)/F0(beta)`, probability Haar, with
`F0(beta)=2 I1(beta)/beta` and F0(0)=1. For a fixed imaginary unit n, send
`g -> g n g^-1`. Its density with respect to probability area on S2 is

\[
\boxed{h_\beta(u)=
\frac{I_0\!\left(\beta\sqrt{(1+u)/2}\right)}{F_0(\beta)},
\qquad u=n\cdot(gng^{-1}).}                              \tag{H5.1}
\]

Proof. Disintegrate probability Haar over the right U(1) stabilizer of n.
For an axis at dot product u, one may choose a representative g_0 whose
scalar part is `r=sqrt((1+u)/2)` and whose component along n is zero. On the
fiber `g_0 exp(n phi)`, the scalar part is `r cos phi`. Averaging the actual
Wilson exponential over uniform phi gives I0(beta r). The remaining density
has normalization `int_0^1 2r I0(beta r)dr=F0(beta)`.

For one exactly traceless anchor Q=n, the worst common-terminal bias is

\[
\boxed{c_{\beta,1}=
\frac{I_0(\beta)-1}{I_0(\beta)+1}.}                       \tag{H5.2}
\]

Indeed h_beta increases in u, so the maximum antipodal ratio is attained at
u=1, exactly as in H4. In particular this tends to one at large beta.
An unintegrated strong Wilson link does not supply the Haar symmetry of H1.

## N actual Wilson steps: exact orbit spectrum and all-spin envelope

Take N independent increments with density p_beta, let P be their ordered
product, and keep the entire chain probability law. These increments are
equivalently the exact difference variables of an open nearest-neighbor
SU(2) spin chain with its starting spin fixed and no side or cap weights yet.
The dimension-n Fourier eigenvalue of a single step is `I_n(beta)/I1(beta)`.
Consequently the exact conjugacy-axis density of P is

\[
h_{\beta,N}(u)=\sum_{\ell\ge0}(2\ell+1)
\left(\frac{I_{2\ell+1}(\beta)}{I_1(\beta)}\right)^N
P_\ell(u).                                               \tag{H5.3}
\]

This is the genuine Wilson chain, not a heat approximation. Since
`q_beta=I2(beta)/I1(beta)` obeys

\[
\frac{I_n(\beta)}{I_1(\beta)}\le q_\beta^{n-1},\qquad
q_\beta\le1-\frac1{2(1+\beta)},                           \tag{H5.4}
\]

putting `x=q_beta^(2N)` gives the full uniform bound

\[
\boxed{\|h_{\beta,N}-1\|_\infty
\le E_{\beta,N}:=
\sum_{\ell\ge1}(2\ell+1)
\left(\frac{I_{2\ell+1}}{I_1}\right)^N
\le\frac{x(3-x)}{(1-x)^2},
\quad x\le e^{-N/(1+\beta)}.}                            \tag{H5.5}
\]

Here the exact E and its geometric envelope are distinguished. The normalized
coefficient argument in H5.4 is elementary: `I_(nu+1)/I_nu` is the mean t
under density proportional to `exp(beta t)(1-t^2)^(nu-1/2)`. Given |t|=r,
this mean is `r tanh(beta r)`, increasing in r. Increasing nu tilts r by a
decreasing function, so the successive ratios decrease. Their product gives
the first bound. For A=q_beta, differentiation yields
`A'=Var(t)=1-A^2-3A/beta>=0`. If A>=1/2 then
`1-A>=3A/[beta(1+A)]>=3/(4beta)`; otherwise `1-A>=1/2`.
Both imply the conservative second bound. Beta=0 is pure Haar separately.

After degree L the omitted absolute series in H5.3 is at most

\[
x^{L+1}\left(\frac{2L+3}{1-x}+\frac{2x}{(1-x)^2}\right). \tag{H5.6}
\]

It follows by summing the positive geometric majorant, with no discarded
representation sector.

## Finite all-source theorem for four Wilson conjugator chains

Use the four fixed near-traceless anchors of H3. Construct each conjugator
P_j from an independent length-N Wilson chain as above. If E_(beta,N)<1,
their four actual orbit densities are within factors `(1-E)^4` and `(1+E)^4`
of the reference independent orbit law. For any common nonnegative W on the
complete corrected terminal product,

\[
\boxed{|b_W|\le
\tanh\bigl(\operatorname{arctanh}c_K(a)
                  +4\operatorname{arctanh}E_{\beta,N}\bigr).} \tag{H5.7}
\]

This is a positive finite theorem with the exact Wilson increments; it does
not assume Haar increments or a continuum heat limit. For example choosing
`N=ceil((1+beta) log 1024)` gives the beta-uniform envelope
`E<= (1/1024)(3-1/1024)/(1-1/1024)^2`. With a=0.1 and K=5, H5.7 is below
0.108. The exact Bessel sum often gives a stronger number. Chain length here
counts auxiliary integration variables, not physical Hamiltonian time.

## Actual boundary/source price: no factors have disappeared

For a proposed original-law embedding write, only after a genuine change of
variables and integration,

\[
Z_m=\int d\nu(z)\int d\mathbb P_{\rm chain}(X)\,
W_z((-1)^m C(X,Q(z)))\exp(V_m(z,X)).                       \tag{H5.8}
\]

Every unused Wilson plaquette, retained scalar, other twist prior and source
factor belongs in W or V. The prior for the target class is included as well.
The same reference chain measure occurs in both integrals. If

\[
\sup_{m,X}V_m(z,X)-\inf_{m,X}V_m(z,X)\le\Omega
\]

uniformly in the relevant exterior, the already-paid reference ratio gives

\[
|b|\le\tanh\bigl(\operatorname{arctanh}c_K(a)
             +4\operatorname{arctanh}E_{\beta,N}+\Omega/2\bigr).
                                                               \tag{H5.9}
\]

A common scalar depending only on z cancels before this oscillation is
measured. This is an exact sufficient comparison, not a claim that Omega is
small. The elementary bound from N_side omitted Wilson faces of coupling
beta is only `Omega<=2 beta N_side` (plus the source log oscillation), usually
useless in refinement. More precise integrated relative residual bounds can
replace this sufficient oscillation, but they have not been proved here.
Failure events must be measured in the actual pooled law, as in ETD28 C9.

## Gauge-noise no-go: no free angular clock

For any finite lattice, any random gauge transformation g, and every
gauge-invariant observable F,

\[
\mathcal A F(U):=\mathbb E_g F(g\cdot U)=F(U).             \tag{H5.10}
\]

This holds for Haar gauge averaging, heat-kernel gauge averaging at every
time, and correlated gauge transformations. At a common root, anchored loop
holonomies transform simultaneously as `P -> g P g^-1`,
`Q -> g Q g^-1`; their commutator trace and every Fricke Gram minor remain
unchanged. The gauge heat generator therefore vanishes on these observables.
Such averaging cannot create the independent physical conjugacy-axis motion
used in H3–H5. Rotating P while holding a physically anchored Q fixed is a
different transformation whose action and source changes must be paid.

In U(1) every commutator is the identity, so this particular construction
has no Abelian counterpart. The actual Wilson embedding, appropriate anchor
occupation, signed scalar bound, complete source/spectrum matching and the
continuum physical gap nevertheless remain open.

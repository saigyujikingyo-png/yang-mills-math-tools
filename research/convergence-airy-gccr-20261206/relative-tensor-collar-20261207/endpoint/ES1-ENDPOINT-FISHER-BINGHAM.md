# ES1 — The exact endpoint carrier is Fisher–Bingham

2026-12-07. Baseline `cd345b45b030d20de2c8f64762bc9dc0a29a729c`. New result: PROVED-DRAFT. Finite conditional Wilson identity; no physical probability estimate, independent Fable review or Lean replay.

## Trigger and primary-source return

ETD16 R9 fixes two collective orientations, whereas R10 integrates a free common orientation. Reusing R10's zero first moment would silently replace the endpoint law. The triggered retrieval was Kent–Ganeiber–Mardia, *A new method to simulate the Bingham and related distributions in directional data analysis with applications*, arXiv:1310.8110v1, §4.1 Eq. (4.1), §5.3 Eqs. (5.1)–(5.2), and §6; and NIST DLMF §10.29 Eqs. (10.29.1)–(10.29.2), §10.32 Eq. (10.32.2). The former supplies the correct linear-plus-quadratic quaternion carrier, not a gauge-theory estimate. The latter supplies Bessel recurrence/integral identities. SciSpace was used for discovery, not to certify a theorem. See SOURCES.md.

## 1. Exact open-block reduction

Use the actual ETD16 R6 reoriented Wilson slab. All static exterior variables, relative shapes, center labels, sources and time support are retained. For each original oriented edge the conditional exponent is

\[
 \beta\eta_e\operatorname{Re}(g_x^{-1}B_e g_y C_e),\qquad B_e,C_e\in SU(2),\quad\eta_e\in\{\pm1\}.
\]

Take a nonempty connected set I of internal collective layers, fix its external endpoint orientations, choose an internal root *, and put g_x=g h_x for x in I, h_*=1. This is a measure-preserving product-Haar change of variables. At fixed h and exterior, every edge with both endpoints in I has exponent

\[
 \beta\eta_e\big[a_e\operatorname{Re}E_e-\langle\operatorname{Ad}_g,b_e(\operatorname{Im}E_e)^T\rangle_F\big],
 \qquad E_e=h_yC_eh_x^{-1},\quad B_e=a_e+b_e.
\]

Every crossing edge, with exactly one endpoint in I, is a real linear functional of the four quaternion coordinates of g. This also holds if g occurs inverted, since quaternion conjugation is real linear. Define h_boundary by evaluating the sum of these linear functionals on the four quaternion basis vectors. It includes beta and the original center signs. Its Euclidean norm is bounded by beta times the number of crossing Wilson terms, but no such coarse bound is needed in the identity.

Consequently the integral over g is exactly

\[
 e^{c(h,R)} J_W(h_{\rm boundary},M),\qquad
 J_W(H,M)=\int_{S^3}W(g,h,R)
       e^{H\cdot g-\beta\langle\operatorname{Ad}_g,M\rangle_F}\,dg. \tag{ES1.1}
\]

Here M is the signed sum over all internal original edges, c contains their real scalar contributions, and W is the **unchanged** source factor. The remaining integration over h and R, with its unchanged positive Wilson weight, is still required. If W is independent of g it is an external multiplier. Otherwise it stays inside (ES1.1): an arbitrary endpoint/private source is not removed.

This is a Fisher–Bingham integral on S3, because Ad_g is quadratic in quaternion coordinates. Its unnormalized scalar is essential. It is not the zero-field SO3 matrix-Fisher scalar G(M) unless H=0 and W is independent of g.

The construction is not restricted to a toy action. An internal term with B=C=i_3 gives -beta(Ad_g)_{33} after fixing relative shape h=1. Such a term is an allowed transverse Wilson plaquette in R6. Boundary terms with real frozen staples provide nonzero H. Additional Wilson terms are retained in M,H,c; this observation only establishes that the offending linear response is present in the permitted conditional algebra, not that any special shape is typical.

## 2. Exact response to the endpoint carrier

Write H=H_0 q, H_0=|H|, q in S3. Under normalized probability Haar,

\[
 Z_4(H_0)=\int e^{H\cdot g}dg=\frac{2I_1(H_0)}{H_0},\qquad
 d\nu_H=Z_4(H_0)^{-1}e^{H\cdot g}dg.
\]

The continuous value at H_0=0 is 1. Then

\[
 \mathbb E_{\nu_H}\operatorname{Ad}_g
       =\frac{I_3(H_0)}{I_1(H_0)}\operatorname{Ad}_q. \tag{ES1.2}
\]

**Proof.** Left translation reduces to q=1. Write g=(w,v). Rotational symmetry of v gives E(vv^T)=E|v|² I/3 and E(v)=0. The quaternion rotation formula gives

\[
 \mathbb E\operatorname{Ad}_g
     =\frac{4\mathbb Ew^2-1}{3}I.
\]

The S3 marginal of w has density proportional e^{H_0w}(1-w²)^{1/2}. Integration by parts yields E w²=1-3A(H_0)/H_0, with A=Ew=I_2/I_1. Thus the scalar is 1-4I_2/(H_0I_1)=I_3/I_1 by the DLMF recurrence. At H_0=0 the Haar mean is zero. Restoring q proves (ES1.2). All steps are finite-volume exact. □

For W independent of g, put X_M(g)=<Ad_g,M>_F. Then

\[
 \left.\frac{d}{dt}\log\frac{J(H,tM)}{Z_4(H_0)}\right|_{t=0}
   =-\beta\frac{I_3(H_0)}{I_1(H_0)}
                 \langle\operatorname{Ad}_q,M\rangle_F. \tag{ES1.3}
\]

The coefficient is positive for H_0>0 and tends to one as H_0 grows. For rank-one M=e_3e_3^T and q=1, it is strictly nonzero. Therefore no uniform O(t²||M||²) correction around the free-Haar value is possible with arbitrary fixed endpoints.

There is nevertheless a valid centered bound. Since |X_M|<=||M||_*, Jensen and Hoeffding give

\[
 0\le \log\frac{J(H,M)}{Z_4(H_0)}
       +\beta\frac{I_3(H_0)}{I_1(H_0)}\langle\operatorname{Ad}_q,M\rangle_F
       \le\frac{\beta^2\|M\|_*^2}{2}. \tag{ES1.4}
\]

For a general nonnegative W, the same centered inequality uses E_{nu_H^W}X_M instead, with nu_H^W proportional W nu_H; neither (ES1.2) nor its zero-field cancellation is then automatic. The source normalizer integral W dnu_H must remain in the sector mass.

## 3. Adversarial test and repair

The exact nonzero derivative (ES1.3) is the counterexample to a naive fixed-endpoint R10. A finite residual norm is a valid price but can grow with stiffness, so this alone does not advance the physical gate. The repair passed to ES2 is to integrate **actual boundary collars**, retaining both center parities, before estimating the large even core tensor. No unsupported endpoint distribution has been introduced.

## 4. Verification scope

`checks.py` verifies quaternion identities with rational unit quaternions, and gives outward rational Bessel intervals for I3(H)/I1(H) at specified H. These certify finite algebra and constants, not a Wilson typical-event probability. Three-lab cards refreshed by the parent are not counted as ES1's mathematical proof. The source's simulation-efficiency statements are not imported.

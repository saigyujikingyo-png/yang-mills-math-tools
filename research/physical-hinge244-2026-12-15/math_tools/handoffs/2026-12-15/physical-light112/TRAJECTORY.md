# Ordered levels across longitudinal scales

Assume the nonzero residual alternative of LIGHT throughout. The following
statements concern the real limiting spectra on rectangles. They keep the
integer longitudinal momentum and the spectator labels fixed during each
change of length. No differentiation of a moving spectral projector enters.

## A cumulative law

Use [ARITHMETIC](ARITHMETIC.md) and [LA1, LA4 for every label including zero spectator momentum](../physical-lightaudit112/README.md). Along a sequence
\(u=2\pi m/S\to p>0\), fix \(h\) and pass to a subsequence on which
divisibility by every fixed integer stabilizes. Write \(\Omega\) for the
resulting limit of \(\Omega_{h,m}\). At length \(z\), let
\[
 a_i(z)=E_i(z)^2-(2\pi m/z)^2,\qquad
 N_z(A)=\#\{i:a_i(z)\le A\}.
\]
Order energies with multiplicities within the same joint label. For
\(z/S\to r\in(0,\infty)\), at continuity points of \(\Omega[0,A]\),
\[
 S^{-1} N_z(A)\longrightarrow
 T_r(A)=4\pi\sqrt{p^2+r^2A}\ \Omega[0,A].                         \tag{L30}
\]
In fact the ballistic single-mode formula has, per length, a contribution
\(4\pi(R_c\delta_{R_c}+1_{E>R_c}\,dE)\) for each threshold
\(R_c=\sqrt{(p/r)^2+c}\) integrated against \(d\Omega(c)\).
For a cutoff \(E_*=\sqrt{(p/r)^2+A}\), the integral of that contribution
equals \(4\pi E_*1_{c\le A}\), including the mass at threshold. Multiply by
\(z/S\). For a moving endpoint of the energy integral use fixed upper and
lower cutoffs first. This uses the full spectral law, including the
continuous part of the limit of counting measures.

At \(z/S\to0\) the following one-sided statement holds on **every**
such subsequence, without a typical-momentum restriction,
\[
 \limsup S^{-1}N_z(A)\le T_0(A)=4\pi p\,\Omega[0,A].              \tag{L31}
\]
Indeed \(v_i(z)=S(E_i(z)-2\pi m/z)/(2z)\) is nonincreasing in \(z\).
If \(a_i(z)\le A\), then \(v_i(z)\le A/(4u)\). At any larger length
\(R S\) one therefore has
\(a_i(RS)\le A+R^2A^2/(4u^2)\).
Apply (L30) with a slightly increased continuity cutoff, then send
\(R\downarrow0\) and the excess to zero. Right continuity includes atoms.
This argument needs no small error per Fourier coefficient.

## Quantile trajectories

For nonzero \(\Omega\), \(T_r\) is strictly increasing above the infimum of
its support and tends to infinity when \(r>0\). For \(i/S\to\theta>0\),
\[
 a_i(rS)\longrightarrow
 A_\theta(r)=\inf\{A\ge0:T_r(A)\ge\theta\}.                     \tag{L32}
\]
Sandwich the quantile between continuity points. If the lower endpoint is
zero, nonnegativity supplies the lower bound. The same argument works
for arbitrary moving \(r\to r_0>0,\theta\to\theta_0>0\), so the convergence
is locally uniform in both parameters and the limiting quantile is
continuous. It is nonincreasing in \(r\), with limit \(\inf\operatorname{supp}
\Omega\) at infinity. A spectral atom yields pinned quantiles even though
the cumulative function grows in \(r\) at every positive cutoff carrying
mass. At zero aspect ratio (L31) gives only a lower bound by the lower
generalized inverse, with an infinite inverse allowed.

## A compulsory change in every sufficiently high longitudinal mode

Take \(h=0\) and \(u\) in a compact subinterval of \((0,\infty)\). Suppose
the primitive measure for this label is nonzero. Fix \(0\le r_1<r_2<\infty\).
There are \(A,\eta,c>0\), independent of the divisors of \(m\), such that
whenever \(z_j/S\to r_j\), for all sufficiently large \(S\)
\[
 \#\{i:a_i(z_1)>A+\eta,\ a_i(z_2)\le A\}\ge cS .               \tag{L33}
\]
To see this, dominate every possible \(\Omega\) by the locally finite sum
with every divisor included. Choose a positive continuity cutoff \(A\)
of that sum above some positive cumulative primitive mass. The difference
\(T_{r_2}(A)-T_{r_1}(A)\) has a strictly positive uniform lower bound.
Increase the first-length cutoff to a continuity point \(A+\eta\) so little
that at least half this margin remains, using the common dominating
measure. Now (L30) and (L31) prove the claim by ordered counting and
subsequence contradiction. For \(r_1>0\) one can place both ends in a
fixed bounded defect window by (L30) at a sufficiently large cutoff.
For \(r_1=0\) that last step needs a lower count at the first length.
The statement about all integers at that endpoint is deliberately
one-sided.

In particular a rigid tower with defect independent of the longitudinal
length cannot realize this alternative. This does not exclude an interacting
spectrum with moving ordered levels. The comparison uses the same rank
within a momentum sector, with no assertion about eigenvector transport.

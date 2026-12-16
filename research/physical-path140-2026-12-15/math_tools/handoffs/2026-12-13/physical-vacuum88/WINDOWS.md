# 负幂矩、窄窗和临界量级

固定一个读者（原混合表或任一支撑相）。本页用 [BOOST](BOOST.md) 的记号。取 \(N\ge10\)。除明确写明的渐近条件，常数可逐相一致。

## 一　低质量窗

对 \(R\) 充分大，固定 \(d>2,\ \epsilon>0\)，令
\[
 M_R=\frac{(1+\epsilon)\log R-\log H(dR)}R,\qquad
 l_R=R^{-3-\epsilon}H(dR).
\]
这里 \(l_R\) 是质量平方，\(M_R\) 是质量。由 (B5) 得 \(M_R>0\)。将它代入 (B1)，由 \(S_N\lesssim R^{-4}\) 得阈上项至多 \(C R^{-\epsilon} H(dR)\)，可以吸收。再用 \(\sigma((0,l_R])\le C l_R^2\) 得
\[
 \boxed{\quad
    \sigma((l_R,M_R^2])\ge c R^{-6} H(dR)^2
                           B_m(R)^{-1+1/k}.
       \quad}                                                    \tag{W1}
\]
当 \(m\ge N\)，用 (B2) 可再把右侧的 \(B_m^{-1+1/k}\) 下界换成 \(c F_N(R)^{-(k-1)/(k+1)}\)。若无隙，Laplace 率为零，故 \(M_R\to0\)。有隙时 \(M_R\to d m_D\)，与 \(m_2\le2m_D\) 一致。

在 [LONGITUDINAL (54)](../physical-stress87/LONGITUDINAL.md) 的纵向极限情形，\(H\) 正慢变，\(\log H(dR)=o(\log R)\)。因此对任意 \(\delta>0\) 和充分小的 \(S>0\)，
\[
 \boxed{\qquad
 \sigma((S^{3/2+\delta},S))\ge S^{3+\delta},\qquad
 \int_{(S^{3/2+\delta},S)}s^{-2}d\sigma(s)\ge S^{1+\delta}.
 \qquad}                                                        \tag{W2}
\]
取 \(R=S^{-1/2-b}\)，选小的 \(b,\epsilon>0\) 使
\((3+\epsilon)(1/2+b)<3/2+\delta,\ 6(1/2+b)<3+\delta\)，再用 (W1)。这里“充分小”的范围可依赖此读者。相较 [CHARGE (59)](../physical-stress87/CHARGE.md)，两个区间和指数都收紧了。

## 二　逆矩

若
\(\int_{(0,1]}s^{-2-\alpha}d\sigma(s)<\infty\)
且 \(\alpha>1\)，则
\[
 \boxed{\quad
     c=0,\qquad
     \int_{(0,1]}s^{-2-u}(d\sigma+d\rho)<\infty
                      \quad\text{对所有 }0\le u<\alpha-1 .
 \quad}                                                         \tag{W3}
\]
取 \(m\ge N>4+2\alpha\)。此时 \(F_N(R)\lesssim R^{-2(\alpha-1)}\)，由 (B2) 控制 \(\beta([0,R^{-2}])\)，任取足够大的固定 \(k\) 使 \(u<(\alpha-1)k/(k+1)\)，分二倍带即得。若恰有 \(\int_{(0,1]}s^{-3}d\sigma(s)<\infty\)，则由支配收敛 \(F_N(R)\to0\)。也可先对 \(R\) 积分得
\[
  \int_1^\infty F_N(R)\frac{dR}R
    =\int_{(0,\infty)}s^{-3}\left[
       \int_{\sqrt s}^{\infty}\frac{z^5}{(1+z)^N}\,dz\right]d\sigma(s).
 \tag{W4}
\]
(B5) 的 \(O(S^3)\) 高端足以控制右侧高质量尾部。此时由 [CONE](CONE.md) 排除整个非零光锥投影，范围依该页的逐相或几乎处处说明。单有 \(\int s^{-2}d\sigma<\infty\) 不能使用这个推论。

## 三　当纵向原子为正时

若 \(c>0\)，则 \(H(dR)\to8c/\pi^2\)，故 (B1) 已给
\[
                     \liminf_{R\to\infty} F_N(R)>0.
 \tag{W5}
\]
[两尺度估计](TWOSCALE.md)把单相下界做成与 \(c\) 的大小无关。由 (W4)，这迫使 \(\int_{(0,1]}s^{-3}d\sigma=\infty\)，且发散至少为对数级（按 (W4) 截 \(R\) 的方式）。也有
\[
             \limsup_{S\downarrow0}\ \sigma((0,S])/S^3>0.        \tag{W6}
\]
若反之 \(\sigma((0,S])=o(S^3)\)，把 \(F_N\) 对质量累积量分部积分，或在 \(z=R\sqrt s\) 上分二倍带，用 \(N>6\) 求和，便得 \(F_N\to0\)。 (W6) 的上极限不能在没有附加上界时直接换为下极限。若另有 \(\sigma((0,S])\lesssim S^3\)，则可从 (W5) 中扣掉 \(R\sqrt s\) 特小和特大的部分，得到某个固定 \(0<b<B<\infty\) 和 \(c_0>0\) 使
\[
       \sigma([b^2 R^{-2}, B^2 R^{-2}])\ge c_0 R^{-6}
\]
在所有充分大半径成立。高端由同一读者的紫外上界保障。

这些条件是必要约束。没有把 \(R^6 S_N(1/R)\) 的紫外极限跨尺度搬到红外，亦未把达到临界量级解释成开隙。

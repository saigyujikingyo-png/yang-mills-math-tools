# 298 补充　多项式读数的有界可测测试

沿 [Uniform](Uniform.md) 与 [Gap (22)](Gap.md)。两组给同一份 \(O\) 后独立，分别有 \(q_i,m_i\ge1,\ d_i=1/(6\beta m_i),\ 0<\tau_i=q_i d_i\le T\)。保留 Charge (3) 的多项式 \(W\)。记
\[
 Z_i=A_i/|A_i|,\quad D^{\rm dir}=|\Im Z_1\times\Im Z_2|^2,\quad
 A=|A_1|^2|A_2|^2,\quad D=A D^{\rm dir}.
\]
给定 \(O\) 后有
\[
 \boxed{\quad
 {\rm TV}\bigl(\mathcal L(D\mid O),
       \mathcal L(|\Im H_1\times\Im H_2|^2)\bigr)
  \le C_T(\bar\delta_1+\bar\delta_2),\qquad H_i\sim k_{\tau_i}
        \ \text{独立}.\quad}                                      \tag{P1}
\]
因此 Gap (22) 的 \(C_T/\beta\) 上界对多项式版的任意有界 Borel 测试也成立，允许两段热时间同时趋零。此处要用独立组随机轴的平滑，单凭模长的一阶均值不能推出 P1。

## 1　先给全部层半径

重排两组使 \(\tau_1\ge\tau_2\)，写 \(q=q_1,\ \tau=\tau_1,\ d_*=\max d_i\)。以下期望都已给 \(O\)。可设 \(\bar\delta_1\le1/16\) 且 \(\beta\) 超过绝对常数，否则由 TV 至多一及 \(\delta_e\ge1/(4\beta+1)\) 足够。再给全部 \(u_{it}=|X_{it}|^2\) 后，\(A\) 确定，两组的单位方向仍独立且中心。Charge (4) 和 Uniform (U2) 后的矩界给
\[
       \|1-A\|_2\le C\sum_i q_i d_i^2\le C\tau d_* .               \tag{P2}
\]
因为 \(1-A\le\sum_{it}u_{it}^2\)，每项二范数由八阶矩控制。

除条件概率至多 \(Ce^{-cq}\) 的半径表外，给半径后的第一组方向有密度 \(p\)，并且
\[
           \|\nabla^r p\|_\infty\le C_T\tau^{-(3+r)/2},\quad
           r=0,1,2.                                               \tag{P3}
\]
确实至少 \(3q/4\) 层有 \(\delta_{1t}\le1/4\)。各该层独立地以至少固定正概率满足
\(c_0\sqrt{d_1}\le |X_{1t}|\le C_0\sqrt{d_1}\)，见 Heat (17) 前。除上述小概率外，至少 \(\kappa q\) 层在此区间。对满足区间的每个**给定**半径，字符本身就同时有 Heat (17) 与 (18) 的上界，后者只需 \(\sin\theta_t\ge c\sqrt{d_1}\)。故低频乘积至多 \(e^{-c\lambda_j\tau}\)，高频留六层给六次幂衰减，其余付 \(e^{-cq}\)。同 Heat §4 求和得 P3。若 \(q\) 小于所需固定阈值，整张表算例外即可，调整前面的绝对常数。

在例外表上，给定两只终点的虚部长度，两轴夹角的余弦 \(U\) 均匀于 \([-1,1]\)，长度为零时可添无关均匀轴。故剩余随机因子为 \(1-U^2\)。它与 \(a(1-U^2)\) 的 TV 恰为 \(\sqrt{1-a}\)，\(0<a\le1\)，由密度 \(1/(2\sqrt{1-v})\) 在 \((0,a)\) 上与缩放像比较即得。混合后例外表的总费用至多
\[
  E[\mathbf1_{\rm exc}\sqrt{1-A}]\le C e^{-cq/2}\sqrt{\tau d_*}
    \le C d_* .
\]

## 2　两维投影的缩放

在其余表上再给 \(Z_2\)。若虚部为零则两读数相等。否则取其正交虚平面，\(V\) 为 \(Z_1\) 在该平面投影的模平方，则 \(D^{\rm dir}=|\Im Z_2|^2 V\)。单位三球在此平面及其正交补中的坐标可写成
\[
       z(v,\phi,\psi)=(\sqrt v\,e^{i\phi},\sqrt{1-v}\,e^{i\psi}).
\]
Haar 为 \(dv\,d\phi\,d\psi/(2\pi)^2\)，\(V\) 的密度 \(g(v)\) 是 \(p(z)\) 的两角平均。由 \(|\partial_v z|=1/(2\sqrt{v(1-v)})\)，
\[
 \int_0^1 v |g'(v)|\,dv
       \le\tfrac12\int w(z)|\nabla p(z)|\,dz,\quad
 w(z)=\sqrt{v/(1-v)}.                                            \tag{P4}
\]
对 \(0<a\le1\)，\(V\) 与 \(aV\) 的 TV 至多
\(C(1-a)(1+\int v|g'|)\)。当 \(a\ge1/2\) 时对对数缩放参数积分，密度的导数费用为 \(\int|(vg)'|+g(1)\)，其中末端跳跃由 \(g(1)\le1+\int v|g'|\) 控制。可先对光滑有界测试求导，再用测度对偶。\(a<1/2\) 用一。

为使小时间一致，由 \(p\ge0\) 和沿梯度反向的测地 Taylor 式有
\(|\nabla p|^2\le2p\|\nabla^2p\|_\infty\)。与 P3 的一阶界插值得
\[
       |\nabla p|\le C_T\tau^{-3/2}p^{1/3}.
\]
以 \(\theta\) 表示到单位元的角。由 \(v\le\sin^2\theta\) 和 Haar 下 \(v\) 均匀，
\(\int(w/\theta)^{3/2}\le\int_0^1(1-v)^{-3/4}dv=4\)。Hölder 给
\[
      \int w|\nabla p|\le C_T\tau^{-3/2}
                       \left(\int\theta^3 p\right)^{1/3}.         \tag{P5}
\]
所有估计都与第二组的轴无关。

未给半径时 \(E\theta(Z_1)^4\le C_T\tau^2\)。为核对，设 \(v_t=d_1(1-\delta_{1t})\)。两只基本系数分别为 \(1-\tfrac32v_t+O(d_1^2)\)、\(1-4v_t+O(d_1^2)\)，乘积到线性阶的余项至多 \(C_T\tau^2\)。用 \(\cos^2\theta=(1+3\varphi_2)/4\) 展开 \(E(1-\cos\theta)^2\)，常数项和线性项都消掉。于是对非例外表的 \(M_3=\int\theta^3p\)，例外表取零，有 \(E M_3\le C_T\tau^{3/2}\)。

在 P4 的缩放界取 \(a=A\)，用 P2、P5 和 Cauchy，费用为
\[
 C_T\|1-A\|_2\{1+\tau^{-3/2}(E M_3)^{1/3}\}
       \le C_T d_* .
\]
合并例外表，得到给 \(O\) 后 \(D,D^{\rm dir}\) 的 TV 至多 \(C_Td_*\)（在第 1 节所设好记录及充分大 \(\beta\) 上）。再用 \(d_*\le(5/6)\max_i\bar\delta_i\) 和 U1 的两组乘积界，即得 P1。共用同一只力的两组、或报告四元数本身的随机模长时不能用这一步。

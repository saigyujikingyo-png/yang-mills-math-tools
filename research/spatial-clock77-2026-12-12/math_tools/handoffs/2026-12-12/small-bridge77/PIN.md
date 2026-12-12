# 常边路的变频 Gaussian 桥

取基本 \(SU(2)\)，三条空间周期 \(4\le L_i\le L=\max_i L_i\)，\(V=\prod_i L_i,\ N=9V,\ h=\beta^{-1/2}\)。假定 \(L=h^{-o(1)}\)。所有 \(\lesssim\) 允许乘一份 \(P(L,1+|\log h|)\)，其中 \(P\) 是固定多项式，逐处可变。写 \(O_*(h^a)\) 即指这种界。所有边和面的模都按归一实迹及全空间表的二范数。使用 [第 71 轮 (1002)–(1003)](../small-flat71/TRANSFER.md) 的原核 \(B_h\)、真空振子积 \(\Lambda=e^{-F_0}\)，以及 [第 76 轮 (C2)](../small-bridge76/CENTRE.md) 的不截断单轴定时。

## 1　给定路径及其任意子段

选单位虚四元数 \(H\)，令 \(i\) 向常边为 \(\exp(\pi s H/L_i)\)，其他边为单位，\(0\le s\le1\)，记场为 \(\Gamma(s)\)。定义
\[
 \begin{split}
 W(s)&=\operatorname{Tr}\omega(\Delta_{\Gamma(s)})-F_0=2\Phi_i(2\pi s),
 \qquad \omega(x)=2\operatorname{arsinh}(\sqrt x/2),\\
 \ell&=\pi\sqrt V/L_i,\qquad dt=\frac{\ell\,ds}{\sqrt{2W(s)}},\\
 T_i&=\ell\int_0^1(2W(s))^{-1/2}\,ds,\qquad
 S_i=\ell\int_0^1\sqrt{2W(s)}\,ds .
 \end{split}                                                        \tag{P1}
\]
\(\Phi_i\) 如 [AXIS (1)–(3)](../spatial-flux76/AXIS.md)。令 \(d(s)=\min(s,1-s)\)。由横动量零项以及 [第 76 轮 (B2)](../small-bridge76/BLOCK.md)，
\(c\,d(s)/L_i\le W(s)\lesssim1\)，\(W\) 一致到多项式因子 Lipschitz。故 \(T_i,\ell,S_i,\|\dot s\|_\infty\lesssim1\)。由 (3) 可见 \(W\) 随 \(\sin^2(\pi s)\) 单调，\(\dot s=\sqrt{2W}/\ell\) 先增后减，总变差也 \(\lesssim1\)。

可取任一子段，保留原定时，末端延长停驻至下一个格时。还可在左右各加 \(q=\lceil h^{-1/2}\rceil\) 步停驻，但加这两段时只在完整路径的两个中心端点做。沿所得路径以步 \(h\) 取样，写
\(\Gamma_j=\Gamma(s_j),0\le j\le n\)。对 \(c_j=h^{-1}(\Gamma_j-\Gamma_{j-1})\Gamma_{j-1}^*\) 逐边取矩阵乘积，有
\[
 \sup_j|c_j|+\sum_{j=1}^{n-1}|c_{j+1}-c_j|\lesssim1,\qquad
 \frac h2\sum_{j=1}^{n}|c_j|^2+h\sum_{j=1}^{n-1}W(s_j)
                  \le S_{\rm seg}+O_*(h).                            \tag{P2}
\]
\(S_{\rm seg}\) 为 (P1) 最后一份积分限到子段。第一项由 \((s_j-s_{j-1})/h\) 是速度的区间均值，且群指数在同一直线上 Lipschitz。取均值序列的相邻差总和不增大速度总变差。第二式中动能用积分 Cauchy，势用 Lipschitz 性和路径长度。延长不足一格只多付 \(O_*(h)\)，中心处两段停驻的势为零。整条路径和任一上述子段都满足
\[
 h\,\#\{j:d(s_j)\le h^{1/5}\}\lesssim h^{1/10}.                       \tag{P3}
\]
确实 (P1) 的时长被常数乘 \(\int_0^{h^{1/5}}s^{-1/2}ds\) 控制，另两段时长均为 \(O(h^{1/2})\)。

## 2　实的全程标架

记 \(\mathcal F_s(y)=(P_p(e^y\Gamma(s))-I)_p\)，其中 \(P_p\) 是面群积。置 \(C_s=D\mathcal F_s(0)\)。有实正交标架 \(O_s\)，使
\[
 O_s^*C_s^*C_sO_s=\operatorname{diag}(u_a(s))_{a=1}^N,\qquad
 \|O'_s\|_{\rm op}\lesssim1.                                         \tag{P4}
\]
每个 \(u_a\) 在有限个单调段上变化，段数有绝对上界。
证明用固定复 Fourier 变换和 \({\rm ad}\,H\) 的三个颜色。给定格动量 \(p\) 和颜色 \(\sigma=0,\pm1\)，令
\[
 k_j=1-\exp(\mathrm i(p_j+\sigma\,2\pi s\,\mathbf1_{j=i}/L_i)).
\]
按 [SPECTRAL (1011)](../small-flat71/SPECTRAL.md) 的面微分，三维分块的算子为 \(|k|^2 I-kk^*\)，两条横向频率平方同为 \(|k|^2\)，纵向为零。若有非零横动量，则 \(|k|\ge c/L\)。对 \(P=kk^*/|k|^2\) 用反自伴矩阵 \([P',P]\) 的正交运输，因 \([[P',P],P]=P'\)，可一直适配此投影。速度由 \(|k|^{-1}|k'|\) 控制。若无横动量，选固定的轴向和两个垂直方向，即使 \(k=0\) 也不换基。成对的共轭块取共轭标架后实化，自共轭块只涉及中性色、可选固定实标架。每个非零函数只通过一个余弦依赖 \(s\)，故可统一取三个单调段。允许在端点处额外出现零模。对 \(0<s<1\) 所有正奇异值均不小于 \(c\,d(s)/L\)。
另由 [平坦恒等式 (1017)](../small-flat71/SPECTRAL.md)，
\[
 \tfrac12\sum_a\omega(u_a(s))=F_0+W(s).                                \tag{P5}
\]

## 3　时间方向的正定行列式

固定
\[
                 \nu=7/10,\qquad b=1/5,\qquad \delta=h^\nu.
\]
在 \(w_0=w_n=0\) 之间的 \(n-1\) 层上取无归一密度
\[
 (2\pi)^{-nN/2}
 \exp\left[-\tfrac12\sum_{j=1}^n|w_j-w_{j-1}|^2
   -\tfrac12\sum_{j=1}^{n-1}\sum_a (u_a(s_j)+\delta^2)w_{ja}^2\right] .
                                                                    \tag{P6}
\]
记积分为 \(Z\)。每个实模都被钉住，未取周期迹。则
\[
 -h\log Z\le nh F_0+h\sum_{j=1}^{n-1}W(s_j)+O_*(h^\nu).               \tag{P7}
\]
证明如下。固定一个模，令 \(v_j=\omega(u_a(s_j)+\delta^2)\in[c\delta,C]\)。三对角精度矩阵的行列式是
\[
 e_1^\top M_{n-1}\cdots M_1 e_1,\quad
 M_j=\begin{pmatrix}2\cosh v_j&-1\\1&0\end{pmatrix}
     =V_j\operatorname{diag}(e^{v_j},e^{-v_j})V_j^{-1},\quad
 V_j=\begin{pmatrix}e^{v_j}&e^{-v_j}\\1&1\end{pmatrix}.
\]
这是按末行展开。因
\[
 \log\|V_j^{-1}V_{j-1}\|
 \le\log(1+C|v_j-v_{j-1}|/v_j)
 \le C'|\log v_j-\log v_{j-1}|,
\]
且 \(\log v_j\) 仅有固定数目的单调段，全乘积只在 \(\sum v_j\) 以外再付 \(O(1+|\log\delta|)\) 的对数，已含起末标架。空乘积取 1。每个模的积分是该行列式的负半次方乘 \((2\pi)^{-1/2}\)。求和，用
\(\omega(u+\delta^2)-\omega(u)\le\delta\)、(P5) 及 \(nh\lesssim1\)，得到 (P7)。这是频率总变差对数的估计，不需要绝对谱隙有正的统一下端。

## 4　截断及矩

对标量桥的二次型记
\(Q(y)=\sum|\Delta y_j|^2+\sum (u_a(s_j)+\delta^2)y_j^2\)，
\(\Delta y_j=y_j-y_{j-1}\)。任一线性泛函的方差为
\(\sup_{y\ne0}|\mathcal L(y)|^2/Q(y)\)，端点仍为零。因此
\[
 \operatorname{Var}(\Delta w_{ja})\le1,\qquad
 u_a(s_j)\operatorname{Var}(w_{ja})\le1,\qquad
 \operatorname{Var}(w_{ja})\le C/\delta.
\]
末式也可由 \(|y_j|^2\le2\|\Delta y\|_2\|y\|_2\) 得出。条件到
\(\max_j|w_j|\le h^{-2/5}\)，丢失概率至多
\(n\exp(C N-c h^{-1/10})\)，由单层 Gaussian 指数矩和并集。条件后的期望写 \(\mathbb E\)。以下 \(\|\cdot\|_p\) 表条件律的任意固定有限 \(p\ge1\) 阶矩根。令 \(x_j=O_{s_j}w_j\)，有
\[
 \|x_j\|_p\lesssim h^{-\nu/2},\qquad
 \|\Delta x_j\|_p+\|C_{s_j}x_j\|_p\lesssim1.
                                                                    \tag{P8}
\]
这是先在无条件 Gaussian 上取矩，再用事件概率至少一半。相邻标架之差 \(O_*(h)\)。若 \(d(s_j)\ge h^b\)，记 \(\Pi_j\) 为到 \(\ker C_{s_j}\) 的投影，还有
\(\|(I-\Pi_j)x_j\|_p\lesssim h^{-b}\)，由最小正奇异值下端。

条件律保留每个实模在全时间同时反号的对称性，故跨时协方差在 \(w\) 坐标仍对角。记 \(O_j=O_{s_j}\)，则
\[
 \begin{split}
 \mathbb E|\Delta x_j|^2-\mathbb E|\Delta w_j|^2
   &=\sum_a |(O_j-O_{j-1})e_a|^2\,\mathbb E(w_{ja}w_{j-1,a})
       =O_*(h^{2-\nu}),\\
 |\mathbb E[x_j,x_{j-1}]|&\lesssim h^{1-\nu}.
 \end{split}                                                       \tag{P9}
\]
括号逐边取矩阵交换子。第二式将 \(x_{j-1}\) 中的 \(O_{j-1}\) 换为 \(O_j\) 时均值严格为零，因为只剩同一基向量与自身的括号。换标架误差由 (P8) 支付。后面真实电步要用这两次相消。


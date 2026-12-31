# 用原电核直接控制路径矩形

沿 [本文 §1](README.md) 的普通圆，轴向任取，步数按格。接 [RMP3](../physical-ramp262/README.md) 的开段轴规和 [两端归一特征](../../2026-12-12/replica-shift/TILT.md)。所有矩形路径在用来判良的清单上预定。可枚举后选择。本文不用未投影闭迹比。

## 1　单键在球内的精确延拓

以 \(x\in S^3\) 记键，\(\xi\) 是四维标准高斯。令
\[
 R(z)=\frac{2z}{1+|z|^2},\qquad
 z=x+\xi/\sqrt\beta,\qquad
 E R(z)=c_\beta x .
\]
这里 \(c_\beta\) 只是读数系数，不是单面配分。\(R\) 和共轭相容，像落在闭单位球，切向与径向微分的模分别为 \(2/(1+|z|^2)\) 与 \(2|1-|z|^2|/(1+|z|^2)^2\)，均至多二。均值由正交等变性给出。精确有
\[
  1-x\cdot R(z)=\frac{|z-x|^2}{1+|z|^2},\qquad
  1-4/\beta\le c_\beta\le1 .                                     \tag{GP1}
\]
在初端空间取 \(h_P\ge1\) 条有向边的任一路 \(P\)，一路内不用同一无向边两次，允许共点。令 \(F_P\) 为按序的四元数积。逆边用共轭。令
\[
       \widetilde F_P(z)=c_\beta^{-h_P}\prod_{e\in P}R(z_e)
\]
按实际方向取积。给全部空间键 \(X\)，各坐标加独立同方差高斯后
\[
 E_\xi\widetilde F_P(X+\xi/\sqrt\beta)=F_P(X),\qquad
 \operatorname{Lip}_{e}(\widetilde F_P)\le4\,\mathbf1_{\{e\in P\}},
                 \qquad h_P\le\beta/8.                           \tag{GP2}
\]
确实因子相互独立，次序不变，且 \(c_\beta^{h_P}\ge1-4h_P/\beta\ge1/2\)。路径之间可共边。对同一时刻的路径族及实四维系数 \(\theta_P\)，置
\[
 \Phi(X)=\sum_P\theta_P\cdot F_P(X),\quad
 g(z)=\sum_P\theta_P\cdot\widetilde F_P(z),\quad
 D(\theta)=\sum_e\left(\sum_{P\ni e}|\theta_P|\right)^2 .
\]
沿每根键用 GP2 后作 Cauchy，得到 \(\operatorname{Lip}(g)^2\le16D(\theta)\)。对任意 \(X\)，高斯方差 \(1/\beta\) 下
\[
           E e^{\pm(g(X+\xi/\sqrt\beta)-\Phi(X))}
                          \le \exp(C D(\theta)/\beta).            \tag{GP3}
\]
可直接取 \(C=2\pi^2\)。确实，先以 Jensen 用独立 \(\xi'\) 代均值，再在 \(\xi\cos t+\xi'\sin t\) 上对两端之差积分。以 \([0,\pi/2]\) 的均匀测度对导数指数作 Jensen。每个 \(t\) 的切向高斯独立于点值坐标，条件矩母函数至多 \(\exp(\pi^2\operatorname{Lip}(g)^2/(8\beta))\)。这一证明也适用于任一有界光滑高斯延拓。

## 2　同时倾斜和完整余程

按 RMP3，开段轴规留出整条正物理空程，活动及其间空步用未投影核
\[
 C_*(X,Y)=w(X)w(Y)e^{-\beta|X-Y|^2/2}
\]
其中 \(w\) 带真实半磁权及共同标量。其算子范等于投影一步 \(B\) 的范数，因共同点规对易和非负首列可平均。实坐标下取 \(\zeta\sim N(0,I)\)，用
\[
 v_X(\zeta)=w(X)e^{\sqrt\beta X\cdot\zeta-\beta|X|^2},\qquad
 a_X=v_X e^{(\Phi(X)-g(\zeta/\sqrt\beta-X))/2},\qquad
 b_X=v_X e^{(g(\zeta/\sqrt\beta-X)-\Phi(X))/2}.
\]
\(v_Xv_Y\) 积分恰为 \(C_*(X,Y)\)。改权后 \(\zeta/\sqrt\beta=X+Y+\xi/\sqrt\beta\)，两头用同一只 \(\xi\)。Jensen 与 GP2 给
\[
 \langle a_X,b_Y\rangle\ge C_*(X,Y)e^{\Phi(X)-\Phi(Y)}.
\]
同侧两项的指数均值恰相消，Cauchy 与 GP3 给
\[
  \langle a_X,a_Y\rangle,\ \langle b_X,b_Y\rangle
           \le C_*(X,Y)e^{C D(\theta)/\beta}.
\]
由正核的逐点支配、两侧同侧范的平方根相乘，得
\[
 \left\|C_*(X,Y)e^{\Phi(X)-\Phi(Y)}\right\|_{\rm op}
        \le\|B\|e^{C D(\theta)/\beta}.                            \tag{GP4}
\]
左边是核逐点乘读数的算子范。没有把非负核一概当作正半定。

每路指定同一轴上的一段 \(I_P\)，长 \(n_P\ge1\) 格，所有段包含于同一条开弧，余程至少固定正物理长。各段可以交叠。在共同轴规读
\(\Delta_P=F_P(X_{\rm start})-F_P(X_{\rm end})\)。其模是路径及末层平移副本与两端轴向直路围出的环积至一的弦距。令 \(D_j\) 只计经过步 \(j\) 的路。逐步把 \(\pm\Phi\) 望远镜，对整个空程只取一次正迹，有
\[
 E_{\rm circ}\exp\left(\sum_P\theta_P\cdot\Delta_P\right)
       \le C_{\rm shape}\exp\left(\frac C\beta\sum_jD_j(\theta)\right).          \tag{GP5}
\]
这里左端在共同的轴规标架中读，逐路取模后与标架无关。实际支付的分母比为
\(\|B\|^d\operatorname{Tr}B^{N-d}/\operatorname{Tr}B^N\)，\(d\) 是整个开弧长度。这由 [普通热迹](../../2026-12-14/physical-mark107/README.md) 在共同菜单内控制。没有把各段看成独立样本。

## 3　按路径的交叠支付

令 \(b_P\ge0\)。按时步与无向横边作行标，路径作列标，写
\[
       A_{(j,e),P}=\frac{\mathbf1_{\{j\in I_P,e\in P\}}}{\sqrt{n_Ph_P}},
       \qquad G=\operatorname{diag}(\sqrt b)\,A^\top A\operatorname{diag}(\sqrt b).
\]
若 \(\|G\|_{\rm op}\le1/(8C)\)，令 \(\theta_P=\sqrt{2\beta b_P/(n_Ph_P)}\,Z_P\) 为独立标准四维高斯的倍数，\(d_P=|Z_P|\)。GP5 右边指数恰为 \(2C d^\top G d\)。于是
\[
 E_{\rm circ}\exp\left(\sum_P b_P\frac{\beta|\Delta_P|^2}{n_Ph_P}\right)
     \le C_{\rm shape}\exp\left(2(\log 2)\operatorname{rank}_+(b)\right),
 \quad \operatorname{rank}_+(b)=\#\{P:b_P>0\}.                    \tag{GP6}
\]
事实上只计正权时，\(2C d^\top Gd\le |d|^2/4\)，按四维高斯积至多 \(2^{2\operatorname{rank}_+(b)}\)。若需要随权消失的费用，给定允许的正权 \(b\)，再用 \(0\le t_P\le1\) 乘各权。独立按 \(t_P\) 概率保留该路，先 Jensen、后对保留子阵用同一范界，右端可改为 \(C_{\rm shape} e^{3\sum_{P:b_P>0}t_P}\)。

**无长度限制的平方版。** 若 \(h_P>\beta/8\)，反正 \(\beta|\Delta_P|^2/(n_Ph_P)\le32\)，先付 \(32b_P\) 再去掉该路。因此 GP6 对任意长度成立，取 \(C=2\pi^2\) 后每路 \(32b_P\le 4/C<2\log2\)。GP4–5 的任意线性倾斜只在 GP2 的长度内使用。更长路径的线性倾斜可另以 \(c_\beta^{-h_P}\) 付 Lipschitz 常数。

任一行被至多 \(m\) 条路覆盖时，\(\|A\|^2\le m\) 由逐行 Cauchy 和列单位性成立。特别 \(m=1\) 取常数权，由 GP6 得 [RB1、2、2a](Rectangles.md) 且**不需要** \(n_Ph_P(1+\log h_P)^2=O(\beta)\)。若正权相等，一批高度宽度至多 \(a,b\) 的矩形给出
\[
          \beta\sum_P|\Delta_P|^2
                   \le C_p ab\,m(\#P+\log k)
\]
的高概率上端。也可按余数分族分别支付，得到 RB11 使用的更小计数。所有结论只在共同原圆的概率下，给定特殊初端或极稀有后选记录时没有相同断言。

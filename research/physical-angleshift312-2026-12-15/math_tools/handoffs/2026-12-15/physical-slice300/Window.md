# 二维窗中的逐前缀窄谱检验

所有输入、几何和限序沿 [V9](Valley.md)。这里用同一批未筛选原场，保留硬窗投影在**逐边读取的实得值**上的谱权。不把辅助热浴的慢谱认作物理 Hamiltonian 的谱。

## 1　一条路径上的下尾

固定一个短矩形。用 [#299 F1–3](../physical-collar299/Prefix.md) 的两个私组 \(A,B\) 和短侧壁 \(Z\)，在普通律 \(\mu\) 给 \(Z\) 后依次揭示 \(A\)。令 \(\nu_j\) 为给前 \(j\) 条后 \(B\) 的真后验，\(i=\log(d\nu_n/d\nu_0)(B)\)。给当前边读数后的任何非负费用 \(g_j\ge \ell_j=D(\nu_j\Vert\nu_{j-1})\)，记 \(T=\sum_jg_j\)。所有费用都不得读实际 \(B\)。有
\[
 \Pr_\mu\{i\ge v,\ T\le h\mid Z\}\le (1+h)/v,\qquad v>0,\quad h\ge0 .             \tag{SW1}
\]
**证明。** 按 [Stopping 第 2 节](../physical-collar299/Stopping.md) 的单侧熵 \(D_j\) 及鞅差 \(m_j\)，
\(D_j-D_{j-1}\le m_j+\ell_j,\ D_{j-1}+m_j\ge-1\)。读过累计费用首次超过 \(h\) 的那步就停，未超则读完。读过的步集为 \(J\)，扣掉使累计超支的步后为 \(K\)。有
\[
 {\bf1}_{T\le h}\int[\log(d\nu_n/d\nu_0)]_0^v\,d\nu_n
 \le 1+\sum_{j\in J}m_j+\sum_{j\in K}g_j.
\]
超支时左边为零，右边由第二个不等式非负。未超支时右边至少为 \(1+D_n\)。取期望，\(J\) 的每一项在读前已定，且 \(K\) 的和不超过 \(h\)。SW1 得证。若分别在读前及读后支付 \(c_j,g_j\)，按 Stopping 的同一证明在右侧另加 \(\sum_{j\in J}(\ell_j-g_j)_+\)，遇读前超支不再读取。此时只须 \(E[(\ell_j-g_j)_+\mid Z,A_{<j}]\le c_j\)，SW1 仍适用于 \(T=\sum(c_j+g_j)\)。

对 \(0<\alpha<1\)，取 \(Y=v/(1+T)\)。SW1 给 \(t\ge1\) 时 \(\Pr\{Y\ge t,i\ge v\}\le 1/t\)，故
\[
 E_\mu{\bf1}_{i\ge v}Y^\alpha\le\frac{1}{1-\alpha}.                                  \tag{SW2}
\]
还有一个对**任意共同事件** \(E\subset\{i\ge v\}\) 的版本。设 \(p=\mu(E)>0\)，则
\[
 E_\mu[Y^\alpha\mid E]\le \frac{p^{-\alpha}}{1-\alpha},
 \qquad E_\mu[\log Y\mid E]\le 1-\log p.                                            \tag{SW3}
\]
从 \(\min(1,1/(pt))\) 积分，第二式可只积正部。\(E\) 可看 \(B\) 及其它试验，费用仍按原前缀选取。

## 2　有限传播给实得值的硬窗

在第 \(j\) 步已给 \(G=(Z,A_{<j})\)。令 \(d\) 为最近一端的法向格距，\(x\) 是当前边，\(\pi\) 为给 \(G\) 后它的真分布。用 [#299 Stopping](../physical-collar299/Stopping.md) 末段的任一方案。

* 四色完整条件热浴回文 \(P=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，首读 \(R_1=PI\)，\(m=\lfloor(d-1)/6\rfloor\)。重复色可合并。
* 随机一色 \(P=\sum_cQ_c/4\)，首读 \(R_1=Q_eI\)，\(m=d\)。读出前强制当前边完整热浴。先对每条色序用单面传播再平均。

这里 \(Q_e\) 只动当前边，\(I,J_B\) 分别为将当前边、两端函数嵌入全场的等距映射。两端仍活动，\(P\) 正半定自伴收缩。令 \(z_x=r_1(\cdot,x)-1\)，\(r_1\) 为首读相对 \(\pi\) 的密度。以 \(\sigma_x\) 表 \(z_x\) 关于 \(P\) 的谱测度，记 \(s_x=\int d\sigma_x\)。由 F2 有 \(\int s_xd\pi(x)\le K_\beta\)，\(K_\beta=O((1+\beta)^{3/2})\)。所有这些量均可依赖 \(G,j\)。

置 \(l=m-1\ge1\)。由于 \(J_B^*P^aR_1=J_B^*I\) 对 \(0\le a\le l\) 成立，按有限个幂同时取密度，在同一个 \(\pi\) 满测集上有
\[
 J_B^* q(P)z_x=d\nu_j/d\nu_{j-1}-1
 \quad\text{对所有 }\deg q\le l,\ q(1)=1.
\]
故可用以下逐值费用
\[
 \ell_j\le\log(1+\chi^2(\nu_j\Vert\nu_{j-1}))
 \le\log(1+\mathcal C_l(x)),\qquad
 \mathcal C_l(x)=\inf_{\deg q\le l,\,q(1)=1}\int q^2\,d\sigma_x.                  \tag{SW4}
\]
第一步为真后验下 Jensen。第二步只用了 \(J_B^*\) 为收缩。令 \(H_{ab}=\langle z_x,P^{a+b}z_x\rangle,\ 0\le a,b\le l\)，\(\mathbf1\) 为全一列。若 \(\mathbf1\notin{\rm ran}\,H\)，用零空间投影归一可得 \(\mathcal C_l=0\)。否则它等于 \(1/(\mathbf1^*H^\dagger\mathbf1)\)，在商掉零空间后配方即得。有限个密度、实对称半正定矩阵的广义逆均可测。各读数可独立优化多项式，保留同一预定的有限传播。

取 \(0<a<1\)。记 \(s_x(a)=\sigma_x((1-a,1])\)。给切比雪夫多项式 \(T_l\)，代
\[
 q(t)=\frac{T_l(2t/(1-a)-1)}{T_l((1+a)/(1-a))}.
\]
在 \([1-a,1]\) 绝对值至多一，在其余区间至多 \(2\exp(-2l\sqrt a)\)。这是因为
\(\operatorname{arcosh}((1+a)/(1-a))=2\operatorname{artanh}\sqrt a\ge 2\sqrt a\)。
因此
\[
 \mathcal C_l(x)\le s_x(a)+4 e^{-4l\sqrt a}s_x.                                   \tag{SW5}
\]
固定外层与物理菜单，按各矩形的 \(n,d,l\) 取
\[
 a=\left(\frac{\log(4nK_\beta d)}{4l}\right)^2,\qquad
 T_{\rm win}=\sum_{j=1}^n\log(1+s_{x_j}(a)).
                                                                                \tag{SW6}
\]
在 \(a<1\) 的格上，SW4 总费用 \(T\le T_{\rm win}+R\)，\(R\ge0,\ E_\mu R\le 1/d\)。用 F2 逐前缀积分即可。固定正距离、固定物理布局，\(n=O(d^3)\)。在 \(\log(1+\beta)=O(\log d)\) 的细化中窗宽为 \(O((\log d)^2/d^2)\)。一般情形保留显式 SW6，并要求其趋零才称窄窗。这里没有去掉对数。还可直接用 [F5、F7](../physical-collar299/Prefix.md) 及同一 \(G,x_j\) 上全部合法 SW4 的最小上端，菜单先固定。只有先在同一真实新增费用的上端取小，才能把所得 \(T\) 放入 SW1。

## 3　统一菜单的必要条件

取 [V9](Valley.md) 的一窗及其中任意非空固定有限表 \(\mathcal D\)。记
\(c=\tau/(32M^2)\)，\(\pi_0=p_0/(32M^2)>0\)，\(v=cb\)。
令 \(E\) 为该表所有**原始** \(i\ge v\) 的共同事件，\(p=\mu(E)\)。交换费用至多为原始正截断，所以 \(\liminf p\ge\pi_0\)。每个试验允许自己的位置、宽度、预定读序和热浴。给任意预定概率权 \(\lambda_D\)，线性平均 SW3，在同一原事件上得
\[
 \begin{aligned}
 E_\mu\!\left[\sum_D\lambda_D
  \left(\frac{cb}{1+T_D}\right)^\alpha\ \middle|\ E\right]
      &\le p^{-\alpha}/(1-\alpha),\\
 E_\mu\!\left[\sum_D\lambda_D\log\frac{1+T_D}{b}\ \middle|\ E\right]
      &\ge\log(cp)-1 .
 \end{aligned}                                                                 \tag{SW7}
\]
\(T_D\) 取逐值 SW4 总费用。若改用 \(T_{{\rm win},D}\)，第一行右端补
\((cb)^\alpha\alpha\sum_D\lambda_D/(p d_D)\)，第二行右端减
\(\sum_D\lambda_D/(p d_D)\)。因为 \(x\mapsto(1+x)^{-\alpha},\log(1+x)\) 在正半轴的 Lipschitz 常数分别至多为 \(\alpha,1\)。\(b\) 固定后格距先趋无穷，误差按原限序消失。

特别在 \(E\) 内保留至少一半条件概率，则可要求
\[
 \left[\sum_D\lambda_D
 \left(\frac{1+T_{{\rm win},D}}{b}\right)^{-\alpha}\right]^{-1/\alpha}
 \ \ge\ cp\big((1-\alpha)/2\big)^{1/\alpha}-o(1).                              \tag{SW8}
\]
这是 Markov 对第一行的直接推论。取 \(\alpha=1/2\) 给 \(cp/16\)。该幂平均不大于几何平均，也不大于算术平均。常数不随预列位置数下降。它没有给出每个位置独立于表长的逐一费用下端。若任一允许菜单及其预定权能把左端在普通律下压至依概率零，则对应的 \(\Delta_0>0\) 分支被排除。SW8 限于逐边的加权谱质量，不推出有同样多的全场独立本征向量。实际四维上端待证。

# 只向偏大的热概率收费

固定 [#115 L1](../physical-scaling115/CLOSE.md) 的群、历史、全 Gauss 谱、整数标记、实表与相传递。保留先加细、再扩外盒和共同四体积减法。下面只在这张表上改变物理长度。采用 [W1](../physical-weak116/README.md) 的记号，固定 \(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\)。用**一张**时间长 \(u_n\) 的普通圆，记完整对径片联合密度的逐点平方根核为 \(B_n\)，置
\[
 \rho_n=B_n^2,\qquad p_{ni}=e^{-w_{ni}}/K_n(1),\quad
 X_n=1/\operatorname{Tr}\rho_n^2,\quad z_{ni}=X_np_{ni}-1 .
\]
这里平方用算子乘积，\(p_{ni}\) 是 \(\rho_n\) 的特征值。令
\[
 A_n=K_n(1),\quad D_n=A_n-K_n(2),\quad
 d_n=\max_i z_{ni}=X_n/A_n-1,\qquad d_n/(1+d_n)=D_n/A_n .
\]
热概率为零的编号可删去。总有 \(\sum_i p_{ni}z_{ni}=0\)。时间乘子只在实表上固定后取极限，原格只需各个有限物理前缀。

## 1　一个共同上端与稀疏下端

只加一条后尾假设
\[
                 \sup_n X_n\sum_i p_{ni}z_{ni}^2<\infty .          \tag{S1}
\]
这是四次迹、六次迹的检验。见 §2，它与 \(\sup X_nJ_n<\infty\) 等价。\(J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2)\)。

**定理。** 如果没有 [#100 接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 的严格有限初值，那么对任一固定 \(r>0\)，
\[
 \boxed{\ \liminf_{N\to\infty}\frac1{\log N}\sum_{n<N}
    \sum_i p_{ni}(z_{ni})_+^r>0 .\ }                             \tag{S2}
\]
甚至只收首根一份，把内和换成 \(p_{n1} d_n^r\) 仍成立。还可以只在高热秩刚要更新纪录时和热秩很低时结算，见 §4。不同 \(r\) 的下端无须一致。没有把高阶正部的费用下端当作二阶费用的直接推论。

另有不用热概率幂的版本。对任一固定 \(\epsilon>0\)，
\[
 \boxed{\ \liminf_{N\to\infty}\frac1{\log N}\sum_{n<N}
 p_{n1}\mathbf1_{\{d_n\ge(1+n)^{-\epsilon}\}}>0 .\ }              \tag{S3}
\]
两条只要有一条在一条无穷前缀列上左侧趋零，再有 S1，即得严格初值和指定相的共同正隙。三式均为必要条件的逆否使用。本稿不声称已证明四维物理上端。

## 2　把全尾假设写回短圆

下文暂略层号，\(\mathbb E\) 表示按 \(p_i\) 平均。取 \(Y=(Xp_i)^{1/2}\)，\(\mathbb E Y^2=1\)。若 \(V=X\mathbb E z^2\)，则
\[
 V=X\left(\frac{\operatorname{Tr}\rho^3}{(\operatorname{Tr}\rho^2)^2}-1\right),
 \qquad d^2(1+d)\le V,\quad
 u^\circ=X(1-(\mathbb E Y)^2)\le X\mathbb E(Y-1)^2\le V.
\]
首根不删才有第二式。由 [#107 (23)](../../2026-12-14/physical-propagate107/PREFIX.md) 的两向估计，\(V\) 有界给 \(XJ\) 有界。反过来若 \(XJ\) 有界，\(u^\circ\le4XJ\)，而 \(b=\max Y\ge1\) 满足 \(b^2(b-1)^2\le2u^\circ\)，故
\[
       V\le (1+b)^2 X\mathbb E(Y-1)^2\le 2(1+b)^2u^\circ .
\]
所以在 S1 下统一有 \(d_n=O(1)\) 及 \(X_n\asymp A_n\)。这里没有取裸格的全层上确界。

## 3　每个新高点要在哪一层付费

设反面成立，即无严格初值。由 [W7](../physical-weak116/README.md) 或该式引用的 [#108 P1](../../2026-12-14/physical-windcheck108/PRESSURE.md) 与 W5，
\[
   d_n\ge c X_n^{-1/2}\quad(n\gg1).
                                                                  \tag{S4}
\]
若某一层精确 \(d_n=0\)，当层 \(D_n=0\)，W5 已够。下文允许增大固定初段损失，不需对该段用 S4。

使用 [R18–R20](../physical-pos116/README.md) 的**固定** \(e,k,\eta\)，记 \(M_n\) 为单位立方原指数至少 \(-e\) 的副本数，\(H_n=\max_{i\le n} M_i\)。由 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 以及 R20 前的计数估计，
\[
  M_n=X_n+O(1),\qquad |M_{n+1}-M_n|\le C,\qquad H_n\ge1 .
\]
这里 \(X_n=h_n+O(1)\) 也可直接将 \(Z_n(1),Z_n(2)=h_n+O(1)\) 代入 \(X_n=Z_n(1)^2/Z_n(2)\)。用 \(M_{n+1}>M_n\) 比要求创新高略强，R18 仍适用。

若 \(M_{n+1}>M_n\)，在 \(j=n-k-5\) 有
\[
 q_{n-k}\ge\eta,\qquad a_j\ge b_{n-k}/1024\ge\eta/1024,
 \qquad d_j\ge c_*>0.                                            \tag{S5}
\]
其中 \(q,b\) 为两向、一向无限后的单位首压强，\(a_j\) 是 \(S_*=(4,8,32)\) 的首指数。第一处换形用 \(\mathcal P_j(\infty,4,8,32)\ge\mathcal P_j(\infty,32,32,32)\)，后者等于 \(16^{-5} b_{j+5}\)。最后一式由 W9 及 \(a_{j-1}=O(1)\) 得到。亦可用 \(d_j=e^{a_j}Z_j(1)/Z_j(2)-1\) 处理高秩情形，再用 S4 处理有界部分。

把 \(\mathcal R\) 定为短圆可直接判断的集合
\[
 X_j^*=\max_{i\le j} X_i,\qquad
 \mathcal R=\{j:X_j^*-X_j\le C_*\}.
\]
取足够大的共同常数 \(C_*\)。若 \(H_{n+1}>H_n\)，则 \(X_j^*\le H_n+O(1)\)，\(X_j=H_n+O(1)\)，故 \(j\in\mathcal R\)。每个 \(n\) 的 \(j=n-k-5\) 互异，不按被跨过的整数个数重复读取。并且 \(p_{j1}\ge1/X_j\)，所以
\[
 \begin{aligned}
 \log(H_N/H_0)
 &=\sum_{n<N}\log(H_{n+1}/H_n)\\
 &\le C+C\sum_{\substack{j<N,\ j\in\mathcal R\\d_j\ge c_*}} p_{j1}.
 \end{aligned}                                                    \tag{S6}
\]
因为每个增量至多 \(C/H_n\)，而 \(X_j\le H_n+C\)。保留全部上升点而去掉 \(\mathcal R\) 可将左边改成 \(\sum_{n<N}(\log M_{n+1}-\log M_n)_+\)。这是一张表内的有向增量，不比较不同历史上的纪录。

更一般，对任意非增函数 \(f:[1,\infty)\to[0,\infty)\)，将左边换为 \(\int_1^{H_N} f(t)\,dt\)，右边换为
\[
 C_f+C\sum_{\substack{j<N,\ j\in\mathcal R\\d_j\ge c_*}}
              f\!\left(\max(1,X_j-C_1)\right) .                  \tag{S7}
\]
只需增大固定 \(C_1\) 使 \(X_j-C_1\le H_n\)，按每一段 \([H_n,H_{n+1}]\) 积分。这给出任何高秩区间的代价，特别是从 \(L\) 升到 \(2L\) 至少出现 \(cL\) 个不同的 S5 读数，令 \(X_j\) 的允许区间向两端各放宽固定常数。

## 4　小纪录和大纪录的费用合并

令 \(L_N=1+\max_{j<N}X_j\)。由增量界及 \(H_N=L_N+O(1)\)，可用 \(\log L_N\) 替换 S6 的左端，加固定常数即可。由 S4 每个充分晚的 \(j\) 都给
\[
            p_{j1}d_j^r\ge c_r X_j^{-1-r/2}.
\]
S6 因而给
\[
 \boxed{\quad
 1+\sum_{j<N} p_{j1}d_j^r
   \ \gtrsim_r\ \log L_N+\sum_{j<N}X_j^{-1-r/2}
   \ \ge\ \log L_N+N/L_N^{1+r/2}.
 \quad}                                                           \tag{S8}
\]
两个下界取最大再取一半，没有重复计算。\(a=1+r/2\)，若 \(L_N\ge N^{1/(2a)}\)，首项至少 \((\log N)/(2a)\)，否则末项至少 \(\sqrt N\)。这证明 S2。可以只保留 \(j\in\mathcal R\) 或 \(X_j\le(1+j)^\theta\) 的读数，其中 \(\theta>0\) 任意固定。取 \(0<\lambda<\min(\theta,1/a)\)。在 \(L_N\ge N^\lambda\) 时用 S6，否则在后半段全部用 S4。

对 S3，S6 的 \(d_j\ge c_*\) 最终满足阈值。取 \(0<\lambda<\min(2\epsilon,1)\)，仍在 \(L_N\ge N^\lambda\) 用 S6。否则在后半段 \(d_j\ge cN^{-\lambda/2}\)，全部通过阈值，首根权总和至少 \(\lfloor N/2\rfloor N^{-\lambda}\)。同理 S3 可在上述保留规则下使用，另取 \(\lambda<\theta\) 即可。所有 \(\mathcal R\) 的常数也可换成任意随 \(j\) 趋于无穷的预定半径。这些量都只读过去。

若已知某列前缀中 \(\sum_{j<N}J_j\le C N^\sigma\) 且 \(0\le\sigma<1\)，[#107 (26)](../../2026-12-14/physical-propagate107/INTERVAL.md) 要求 \(L_N\gtrsim N^{1-\sigma}\)。此时可以删去所有低纪录补偿项，S6 单独要求某个**固定正偏差**的费用至少为对数量级。若只有 \(J_j\to0\)，则沿全尾 \(L_N\to\infty\)，S6 仍要求那些固定正偏差上的首根权级数发散，但未得到对数速度。

## 5　反验

令 \(m\) 个相同的热权各为 \(1/m\)。此时 \(V=J=d=0\)，是纯平台，S2 与 S3 失效。若增加一个能量为 \(\log 2\) 的副本，\(A=m+1/2\)，\(K(2)=m+1/4\)，\(d=1/(4m+1)\)。此时 \(V=O(1)\)，正部高次矩为 \(O(m^{-r})\)，负部的任意固定正次矩却为 \(\asymp_r m^{-1}\)。即使把 \(m=n+1\) 逐层排开，正部高次和仍可有界，\(XJ\) 保持正量级。它没有相邻尺度共同形状关系，也没有满足反设下的 S4 与 S5。因而从单张概率表的方差不能凭空推出 S2。另见 [#103 FAMILY](../../2026-12-14/physical-affinex103/FAMILY.md) 的固定平台加光子对照，那里连格基变换也保留，S1 仍不能单独启动。

## 6　只读多项式，次数和物理层数先后取限

对每个非负整数 \(l\)，定义
\[
 \begin{split}
 C_n(l)&=\sum_i p_{ni}z_{ni}^2(1+z_{ni})^l\\
       &=X_n^{l+2}\operatorname{Tr}\rho_n^{l+3}
       -2X_n^{l+1}\operatorname{Tr}\rho_n^{l+2}
       +X_n^l\operatorname{Tr}\rho_n^{l+1},\\
 L(l)&=\liminf_{N\to\infty}\frac1{\log N}\sum_{j<N}C_j(l).
 \end{split}                                                       \tag{S9}
\]
因此 S1 正好是 \(X_n C_n(0)\) 有界。单个 \(l\) 只要同一短圆上不超过 \(2l+6\) 次核幂。差分的中间负项不能删掉。下述下端可将 \(N\) 的前缀列随 \(l\) 改变。
\[
 \boxed{\quad \text{S1 且无严格初值}\quad\Longrightarrow\quad
             \inf_{l\ge0}\frac{L(l)}{(1+c_*)^l}>0 .\quad}         \tag{S10}
\]
下端允许无穷。若对无界的整数列 \(l\) 得到 \(L(l)\le\exp(o(l))\)，即使常数很大，仍给严格初值。证明先固定 \(l\)。若 \(L_N\ge N^{1/3}\)，S6 及 \(C_j(l)\ge p_{j1}d_j^2(1+d_j)^l\) 给
\[
 \sum_{j<N} C_j(l)\ge c\, c_*^2(1+c_*)^l(\tfrac13\log N-C).
\]
若 \(L_N<N^{1/3}\)，S4 给出总和至少 \(c'N^{1/3}\)，除以 \(\log N\) 趋无穷。两项均保留首根一份。由此得到 S10，不必要求 \(l\) 与 \(N\) 联合增长。

还有一个共同次数任意缓慢增长的版本。取整数 \(l_N\to\infty\) 且 \(l_N=o(\log N)\)，在一整个长度 \(N\) 的前缀上都用 \(l_N\)。令 \(S_N(l)=\sum_{j<N} C_j(l)\)。仍有
\[
  \boxed{\qquad
   \liminf_N\frac1{l_N}\log\left(1+\frac{S_N(l_N)}{\log N}\right)
                   \ge \log(1+c_*)>0 .
   \qquad}                                                        \tag{S11}
\]
也可把 \(C_j(l)\) 换成 \(C_j(l)\) 的以下投影下端
\[
    \widetilde C_j(l)=
          X_j^l\operatorname{Tr}\!\left[\rho_j^{l+1}
                 (X_j\rho_j-I)^2 P_j\right] ,
\]
其中迹包住右侧整个算子积，\(P_j\) 为谱子空间的正交投影，允许只在最大热概率子空间保留一个方向。本证明只需这个下端保留至少一份最大热概率。使用实际核幂无需投影。

**测量精度。** 若 \(\log X\) 和各个 \(\log\operatorname{Tr}\rho^a\) 的绝对误差都不超过 \(\epsilon\)，将三项算出的带符号读数记为 \(\widehat C(l)\)。用各项自身的实测绝对值 \(B_i\) 有
\[
 |C(l)-\widehat C(l)|\le(e^{(l+3)\epsilon}-1)(B_1+B_2+B_3).
\]
这是逐层确定性界。实际有向舍入、统计联合误差和非独立重复测量都需单付。S10 不给这些误差上端。

**改用另一组多项式。** 比如只要求单个固定 \(l\) 并要排除过大偏差，可用 \(T_l(1+2z)^2\) 替换 \((1+z)^l\)，\(T_l\) 为第一类 Chebyshev 多项式。S10–S11 中 \((1+c_*)^l\) 则换为 \(\tfrac14\exp[2l\operatorname{arcosh}(1+2c_*)]\)，因为 \(z\ge0\) 时此多项式不小于一。负半段 \(-1\le z\le0\) 上其值至多一。这里仍用同一短圆幂，次数上端变成 \(4l+6\)。欲在有界时长区间内展开，可用 [R27–R30](../physical-pos116/README.md) 的另一窗口，须按该式的动点与分母换算，不能从有限幂直接推出无误差的插值。

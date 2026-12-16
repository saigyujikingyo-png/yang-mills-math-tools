# 高热秩纪录、热容和复温零点

## 1　单张谱的极限

本节不要求空间对称，只要求一个有非负能量的可数热谱，首能为零且取到，\(K(1)<\infty\)。每份重数单列。令
\[
 \begin{gathered}
 A=K(1),\quad p_i=e^{-w_i}/A,\quad X=(\sum p_i^2)^{-1},\quad L=\log X,\\
 u_i=Xp_i,\quad c=\log \max u_i=\log(X/A),\quad
 V=\sum_i u_i(u_i-1)^2,\qquad F(z)=\sum_i u_i^z=e^{cz}K(z).
 \end{gathered}                                                     \tag{T1}
\]
故 \(F(1)=F(2)=X\)，\(1\le A\le X\le A^2\)。级数在 \(\Re z>1\) 解析。本页只取 \(X\to\infty\) 的序列。

**定理。** 设 \(c>0\)，且
\[
                   \log(2+V/c^2)=o(L).                           \tag{T2}
\]
在实轴 \(t>2\) 上有唯一 \(F(t_*)=2X\)。沿此列
\[
 \boxed{\quad t_*c/L\longrightarrow1,\qquad
          \frac{F(t_*(1+z/L))}{X}\longrightarrow1+e^z .\quad}   \tag{T3}
\]
收敛在复平面任何固定紧集上一致，包含任意固定阶导数。定义热容、三时长凸差和第一个零点的相对距离
\[
 \begin{split}
 C(t)&=t^2(\log K)''(t),\\
 J(t,r)&=\tfrac12\log[K(t(1-r))K(t(1+r))]-\log K(t),\\
 \Xi&=\inf\{L|\Im z|/\Re z: K(z)=0,\ \Re z\ge2\}.
 \end{split}
\]
空集下确界取无穷。对每个固定 \(a>0\) 有
\[
 \boxed{\quad
 \sup_{t\ge2} C(t)/L^2\to\tfrac14,\qquad
 \sup_{t\ge2}J(t,a/L)\to\log\cosh(a/2),\qquad
 \Xi\to\pi .\quad}                                                \tag{T4}
\]
前两个上确界用同一个 \(t_*\) 即可渐近取到。最后一个有根
\(t_*(1+(\pm i\pi+o(1))/L)\)。所有式子只在实电谱的解析延拓上使用，未将非整数热幂解释成裸格时间步。

### 1.1　将大热概率从主体中分开

\(e^c(e^c-1)^2\le V\)，所以 T2 给 \(c=o(L)\)，也给
\(V(1+c^{-1})^2=X^{o(1)}\) 的上端。令
\(I=\{i:\log u_i\ge c/2\}\)，则 \(1\le |I|\le4V/c^2=X^{o(1)}\)。
对所有 \(\Re z\ge2\)，从
\(u^{z-1}=1+(z-1)(u-1)+R_z(u)\)
得到
\[
 |R_z(u)|\le C(1+|z|)^2 (u-1)^2\max(1,u^{\Re z-1}).
\]
在 \(u<1/2\) 用三项的绝对值，其余在 \([u,1]\) 或 \([1,u]\) 积分二阶导数。由于
\(\sum u_i(u_i-1)=0\)，对余部有
\[
 \left|\sum_{i\notin I} u_i^z-X\right|
 \le C(1+|z|)^2V(1+e^{c\Re z/2})
            + |I|e^c [1+(1+|z|)(e^c-1)].                              \tag{T5}
\]
最后一项恢复被抽走的常数和一次项。只要 \(|z|\le 2L/c\)，
\(2\le\Re z\le 3L/(2c)\)，右边至多 \(X^{3/4+o(1)}\)。
这里即使 \(c\) 很小也无需单独假设 \(1/c=X^{o(1)}\)。
当 \(0<c<1\)，在最后一项中保留
\[
       \sum_{i\in I}u_i |u_i-1|\le |I|e^c(e^c-1)\le 2e c |I| .
\]


\(F\) 严格凸，在 1、2 处相等，向右严格升至无穷。任意固定 \(0<\epsilon<1/2\)，在 \(t=(1-\epsilon)L/c\) 处，\(I\) 中各项之和至多 \(|I|X^{1-\epsilon}\)。在 \(t=L/c\) 处单个首根已贡献 \(X\)，其余主体贡献 \((1+o(1))X\)。取 \(t=(1+\epsilon)L/c\) 给严格上穿，故 \(ct_*/L\to1\)。在 \(t_*\) 处，\(I\) 中总和为 \(X+o(X)\)，其中 \(\log u_i\le (1-\epsilon)c\) 的部分为 \(o(X)\)。将这些项按 \(u_i^{t_*}/X\) 加权，\(t_*\log u_i/L\) 集中于 1，且一致有界。T5 在复邻域仍为 \(o(X)\)，证明 T3。导数用固定较大圆周上的柯西公式。

### 1.2　所有长时长的上端

这一步完全不需要 T2。对 \(t\ge2,\ a_t=1-1/t\)，在热概率 \(\nu_t(i)=e^{-tw_i}/K(t)\) 下，令 \(Y=tw_i/L\)。则
\[
 \boxed{\quad
 E_{\nu_t}e^{a_t L Y}=A/K(t)
      \le (X/K(t))^{a_t}\le X^{a_t},\qquad
 \Pr_{\nu_t}\{Y>1+s\}\le e^{-Ls/2}\quad(s\ge0).\quad}             \tag{T6}
\]
首个不等式是 \(\log K(2)\) 在 1 和 \(t\) 间的凸性。第二个只用至少有一份首根。由尾积分，对固定 \(b\) 有
\[
 \sup_{t\ge2,\ |z|\le b}
 \left|K(t(1+z/L))/K(t)-E_{\nu_t} e^{-z\min(Y,1)}\right|
 \le b e^b/(L/2-b) \qquad(L>2b).                               \tag{T7}
\]
故归一化后的任何极限函数都是 \([0,1]\) 上概率的拉普拉斯变换。对该区间上概率 \(\mu\)，令 \(m=\int y\,d\mu\)。有
\[
 \operatorname{Var}_\mu(y)\le m(1-m)\le1/4,\qquad
 \int e^{a y}d\mu\int e^{-a y}d\mu
 \le 1+2m(1-m)(\cosh a-1)\le\cosh^2(a/2).
\]
两式分别用 \(y^2\le y\) 与端点弦。对 \(|\theta|<\pi\)，
\(\Re\int e^{i\theta(1/2-y)}d\mu\ge\cos(\theta/2)>0\)。
每个极值取等，包含在 \(\theta=\pi\) 处变换为零，都强制
\(\mu=(\delta_0+\delta_1)/2\)。T7 的紧性、导数收敛及零点连续性因此同时给 T4 的三个单侧界。

由 T3 和 \(ct_*/L\to1\) 得
\[
 \frac{K(t_*(1+z/L))}{K(t_*)}\to (1+e^{-z})/2.
\]
这给相反方向。对 \(\pm i\pi\) 各取固定小圆，边界一致收敛及辐角原理给圆内各一根，再缩半径。对任意热谱序列，即使没有 T2，只要三个极值之一渐近取到，另两个也在同一中心的相对 \(o(1/L)\) 邻域渐近取到。确实每一极限概率都被迫为两端各半，反向再用上述论证。若热容或凸差的中心只取 \(t\ge2\)，还须保证复根的实部最终不小于 2。注意 \(K(t)\ge X e^{-tc}\) 以及 \(c\le L/2\)；一般序列可能恰在左端附近取极值。此时复根结论保留 \(\Re z\ge 2-o(1/L)\)。在 T2 下 \(t_*\to\infty\) 没有这个端点问题。

**失去的量也能定位。** 对任一热容趋于极值的时长列，T6 保留 \(K(t)\) 时给 \(\log K(t)=o(L)\)。又因 \(E_{\nu_t}e^{a_t L Y}\) 的对数至少为 \(a_t L-o(L)\)，有
\[
                          c=L/t+o(L).                            \tag{T8}
\]
这仅是加性误差。不能据 T8 在 \(t\to\infty\) 时断言 \(tc/L\to1\)。

### 1.3　用普通圈数据找中心

\(F(t)=X^t\operatorname{Tr}\rho^t\)，\(\rho\) 为两对径片的逐点根核的算子平方。只需归一化的实幂。每个固定层先给上括号 \(T\)，取 \([2,T]\) 内的最小二分上点使 \(F\ge2X\)。若 \(F(T)<2X\)，记为空。取
\[
 T=L\log(3+L),\qquad
 \text{二分至 }\ (t_{\rm hi}-t_{\rm lo})/t_{\rm lo}\le L^{-2}.   \tag{T9}
\]
当 \(L\) 很小使 \(T\le2\) 时也记为空。若 \(V=O(1),\ c\ge c_*>0\) 且 \(X\to\infty\)，T2–T3 保证最终有读数，仅需 \(O(\log(2+L))\) 次询问。以 \(t_{\rm hi}\) 代 \(t_*\) 相当于在 T3 中平移 \(o(1)\)。最后读三种物理时长的 \(J(t_{\rm hi},1/L)\)，无需估计复根或二次导数。所有二分均在极限实表上进行。若要在有限前缀先布置读数，预列整个二分树和各候选处的三点，只用有限个物理时长。相等时保留两种分支，闭区间中仍含真中心。也可向相邻的有理节点外包，网格误差要为 \(o(t_*/L)\)。测量误差及联合事件须另外付费。

## 2　同一物理历史

加用 [WT1–WT3](../physical-weighted117/README.md) 和该稿固定的上游输入，包括完整 Gauss 热谱、真实格基和同一减法。从有限物理前缀在原极限次序上得到表。空间为 \(u_n(4,8,32)\)，\(u_n=2^nu_0\)，仍以 \(u_n\) 为长度单位。令
\[
 E_n=X_n J_n,\quad J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),
 \qquad H_N=\max_{n\le N} X_n .
\]
这里固定的 \(J_n\) 与移动中心的 \(J(t,r)\) 分开。令 \(Y_n\) 为 T9 有读数且 \(L_n>2\) 时的 \(J(t_{\rm hi},1/L_n)\)，否则为零。记 \(y_*=\log\cosh(1/2)\)。

**判据。** 先假定在热秩接近纪录的高层上 \(E_j\) 有界。准确地，固定一个随 \(j\to\infty\) 趋于无穷的函数 \(g(j)>0\)，要求
\[
          X_j\ge H_j-g(j),\quad X_j\ge R_0
                       \quad\Longrightarrow\quad E_j\le B<\infty .   \tag{T10}
\]
由 WT1，一个充分条件是在间隔有界的无穷子列上有 \(E_j=O(1)\)。
若 \(H_N\) 无界，则每个足够大 \(M\) 上，至少有 \(c_0M\) 个不同层满足
\[
 \begin{gathered}
        M\le X_j\le2M,\quad  H_j-X_j\le C,\qquad c_j\ge c_*>0,\\
       Y_j\to y_*,\qquad C_j(t_{\rm hi})/L_j^2\to 1/4,\qquad
                    \Xi_j\to\pi .                                \tag{T11}
 \end{gathered}
\]
后三项随 \(M\to\infty\) 在这些层上一致，常数取决于共同历史。故任一固定 \(\epsilon>0\) 下若
\[
 \liminf_{M\to\infty}\frac{1}{M}
 \#\left\{j:M\le X_j\le2M,\ H_j-X_j\le g(j),\
                             Y_j\ge y_*-\epsilon\right\}=0,      \tag{T12}
\]
则 \(A_j\) 有界。等价替代是将最后一个筛选改成热容比例至少
\(1/4-\epsilon\) 或 \(\Xi_j\le\pi+\epsilon\)。
这里“替代”指各自都与有界性等价，未声称在一个有限热谱上选中同一批层。

证明取 WT2 的 \(B\) 至少如 T10。对每个足够大 \(M\)，停止在 \(H_N\) 首次达到 \(7M/4\) 的时刻。用 WT2 证明中区间版本对 \(5M/4\) 至 \(7M/4\) 的增量计费。每次刷新时 T10 自动适用，\(B<E_j\le K\) 的例外亦因固定 \(C\) 而消失。故至少有 \(c_0 M\) 个不同的 \(\mathcal P\) 点。其横坐标 \(X_j\) 距该区间有界，足够大时在 \([M,2M]\)。由 [S1 的等价性](../physical-spectra116/RECORDS.md) 的逐层估计，\(E_j\le B\) 给 \(V_j=O_B(1)\)。且
\(c_j=\log(1+d_j)\) 有固定正下端。套用 T3、T4、T9 证明 T11。若全尾 \(E_j\) 有界，也可直接用 S5–S7 的整数计数。反向由 \(X_j\le A_j^2\) 即得。

**接回相。** 另有
\[
                           \liminf_n J_n=0                        \tag{T13}
\]
时，T10、T12 给 [W5](../physical-weak116/README.md) 的严格有限初值，因在 \(A_n\) 有界的列上
\((\sqrt{A_n/K_n(32)}-1)^2\le 2A_n(1-e^{-J_n})\)。
由 [原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 得所有指定相共同正隙。无 T13 时这里只得到有界。比如 [FAMILY](../../2026-12-14/physical-affinex103/FAMILY.md) 有界的静态副本与无隙传播谱共存。

### 2.1　只用有限前缀

若 T10 成立且 \(H_N\to\infty\)，T11 的层在首次越过 \(7M/4\) 前已经出现。按 \(M=H_N/2,H_N/4,\ldots\) 分段，每点至多计两次，故对任何固定 \(\epsilon>0\)
\[
 \liminf_N\frac{1}{\log H_N}
 \sum_{\substack{j\le N,\ H_j-X_j\le g(j)\\ Y_j\ge y_*-\epsilon}}
                   X_j^{-1}>0.                                  \tag{T14}
\]
有 T10、T13 时，若左侧改用分母 \(\log(2+H_N)\) 并再将求和限制为
\(X_j\ge \sqrt{H_N}\)，下极限为零也已足够。因为在无界假设下，仍能使用上半数的对数分段。这里 \(H_N\) 只在该前缀中计算。

### 2.2　对照

一个首根与 \(m\) 份能量 \(b>0\) 的热谱，\(K(t)=1+m e^{-bt}\)，给
\(L=\log m+o(1),\ V=O_b(1),\ c\to b\)。在
\(t=(\log m)/b\) 上实轴两块权精确相等，复根为
\((\log m\pm i\pi)/b\)。T4 常数不能靠单张正热谱压小。将 \(b\) 改为 \(m^{-1/2}\) 后，T2 仍成立，但 \(t_*\) 超出 T9 的上限。全等权谱 \(K(t)=m\) 没有峰也没有零点。后两例说明高秩本身不能保证 T11，必须保留跨层输入。以上均未提供 T10、T12 或 T13 在真实四维 Wilson 历史上的验证。

## 3　真正粗带上的检验

沿用 [A22–A30](../physical-action117/README.md) 的物理盒、层级、相容聚点和全部原条件。只在**普通**两带上作本节的矩运算。两带可以交换，矩阵 \(B_\ell\) 不需要对称。将 \(B_\ell B_\ell^*\) 的正特征值按大小排列为 \(p_i^\ell\)，按 T1 置 \(X^\ell,L^\ell,c^\ell,V^\ell,F^\ell\)，\(K^\ell(t)=\sum(p_i^\ell/p_1^\ell)^t\)。\(Y_j^\ell\) 使用这个表自己的 T9，全部量只需时长 \(u_j\) 的一份标签联合律。没有假定缩小后的表是某个转移半群。

**先验收稀疏的费用。** 取任意有界间隔的无穷整数层列 \(\mathcal I\)，要求
\[
 \sup_{j\in\mathcal I} V_j^\ell<\infty,\quad
        I_j^\ell\le t_j+\sqrt{t_j}\quad(j\in\mathcal I,\ j\gg1),
          \qquad t_j=\log(2+u_j).                                  \tag{T15}
\]
则 \(\sup_j X_j J_j<\infty\)。反向也成立。事实上 [A28 的证明](../physical-action117/README.md) 在使用任何 \(D(B_\ell^0)\) 之前已给
\(\sqrt{A_j}\delta_j\to0\) 于该列，\(\delta_j\) 是 A25 的振幅误差。这只用了互信息、轴向粗增长和有界间隔。A27 后方的三次乘积扰动只需要这条列，故在其上 \(V_j\) 有界，由 S1 的逐层等价得 \(X_jJ_j\) 有界。WT1 向前传至全部层。反向由 A23。于是 \(X_j=O(1+j)\) 且在全尾
\[
 \delta_j\le u_j^{-1/2+o(1)},\qquad
 |X_j^\ell-X_j|+|c_j^\ell-c_j|+
 |J_j^\ell-J_j|\le u_j^{-1/2+o(1)}.                              \tag{T16}
\]
这里 \(J_j^\ell\) 用 \(K^\ell\) 的 1、32、\(33/2\) 三点。具体地，HS 振幅误差给特征值列的一范数差 \(\le2\delta_j\)，由奇异值二范数扰动再乘两列的和。对每个固定 \(p\ge1\)，幂和差至多 \(2p\delta_j\)，分母至少 \(p_1^p=A_j^{-p}\)。取对数、倒数、首根均只乘 \(j\) 的固定幂。先固定 \(j\) 作有限格比较，传到实表只需各个正整数幂和、首根及 \(33/2\) 次幂的极限。式中未以固定幂的 Lipschitz 常数外推到无穷阶。

**再验峰的数目。** 用 \(H_j^\ell=\max_{i\le j}X_i^\ell\)。在 T15 下，若 \(H_N\) 无界，T11–T14 对 \(Y^\ell\) 及粗表自己的 \(H^\ell,X^\ell,L^\ell\) 仍成立。取 WT12，先在真表的 \([5M/4,7M/4]\) 上取至少 \(c M\) 个有正 \(c_j\) 下端的点。由 T16，\(|H_j^\ell-H_j|=O(1)\) 且这些点最终在 \(M\le X_j^\ell\le2M\)。又 \(c_j^\ell\) 仍有共同正下端，\(V_j^\ell=O(1)\) 已由 A23 回到全尾。**在粗表自身应用 T2** 即得结论，避开长热幂的绝对误差放大。T14 的首个求和用略短的末段，例取 \(M\le H_N^\ell/4\)，仍有同阶下端。这里 \(\mathcal I\) 仅用于 T15，查峰时仍须读所有候选层。

因此在 T15 下，T12 的粗表版本与 \(\sup A_n<\infty\) 等价。补
\(\liminf J_j^\ell=0\) 则由 T16、T13 回到同一指定支撑相。不需估计无限状态的密度比。粗表同时张成两端全部标签，有限字母数可能非常大。没有有限样本读完整表的复杂度保证。

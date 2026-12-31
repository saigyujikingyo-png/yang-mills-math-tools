# 同一只长圆的二倍时距列

[CM11](Middle.md) 用任意端点提议律给单侧界。本页固定端点取同一只真实有限 \(T\) 圆，给**两侧**。不用峰色和短弧铺满，也不先取无限臂极限。转移 \(U_v\) 一律首根归一、自伴、正半定、保正。\(K(v)=\operatorname{Tr}U_v\)。相同空间底上，对每个 \(0<v<T\) 置
\[
 G_v(x,y)=\log\frac{U_v(x,y)}{\sqrt{U_T(x,x)U_T(y,y)}},\qquad
 g(v)=E_T\,G_v(X_0,X_v),\qquad g(T)=0 .
\]
先在正密度紧格上证明。这里 \(v\) 取实际整步。

## 1　任一有限圆

设 \(t,2t\) 是严格内部时距，短圆周长 \(4t\)。记
\(D_t=D(p_{XZY}\|q_{XY}\otimes p_Z)\)，\(p\) 取长圆 \(0,t,2t\) 三片，\(q\) 取短圆 \(0,2t\) 对径片。则
\[
 \begin{split}
 0\le g(v)&\le\log\frac{K(v)}{K(T)},\qquad
 g\ \text{离散凸且不增},\\
 D_t-\log K(4t)&=2[g(t)-g(2t)]+g(T-2t)\ge0 .                   \tag{CT1}
 \end{split}
\]
第一行是 [#246 MAT54](../physical-matrix246/README.md) 的同圆斜率。给出核查。对 \(G_v\) 用 [CP2](Price.md) 取零校准，两侧有 \(E_T e^{-G_v}\le1,\ E_T e^{G_v}\le K(v)/K(T)\)。相邻二阶差为给定两端 \(X_0,X_{v+2}\) 后 \(X_1,X_{v+1}\) 的条件互信息。确实条件密度比约去两头的一步核后是
\[
 \frac{U_v(X_1,X_{v+1})U_{v+2}(X_0,X_{v+2})}
 {U_{v+1}(X_0,X_{v+1})U_{v+1}(X_1,X_{v+2})}.
\]
这里下标以一步为单位。\(v+2=T\) 则两端为同一片，仍取同桥。非负且末点零的凸列不增。第二行直接逐样本相消
\[
 \log\frac{p_{XZY}}{q_{XY}p_Z}-\log K(4t)
 =G_t(X,Z)+G_t(Z,Y)-2G_{2t}(X,Y)+G_{T-2t}(X,Y).                 \tag{CT2}
\]
最后一项是长补弧的**正**均值，不能漏掉。

取 \(J\ge1,\ t_i=2^i t_0\) 对 \(i=0,\dots,J-1\)，\(2t_{J-1}\le T/2,\ t_0>0\)。写 \(\ell_0=\log[K(t_0)/K(T)]\)，\(\ell_{1/2}=\log[K(T/2)/K(T)]\)（半长为整步）。则
\[
 0\le\sum_i(D_{t_i}-\log K(4t_i))
 = 2g(t_0)-2g(2^Jt_0)+\sum_i g(T-2t_i)
 \le 2\ell_0+\frac{4(2^J-1)t_0}{T}\ell_{1/2}
 \le 4\ell_0.                                                       \tag{CT3}
\]
用 \(g(T-v)\le(2v/T)g(T/2)\)。每个 \(D_{t_i}\) 都可换成 [CM10](Middle.md) 的平均预测平方。在基本 Wilson 格上也可用 [CC6](Codes.md) 替代，保留相加的有限码误差。

## 2　不需要真实共同号的多数时距

取 [A277.9](../physical-peakrelay277/README.md) 的立方数值，固定 \(t_0=1/4\)，只用 \(F(t_0)=X+O(1)\)、\(F(1)=F(2)=X\)、\(F(T)=2X+O(T)\)、\(cT\sim L\)。则 \(\ell_0\le L+O(1)\)，所有 \(1\le4t_i\le T\) 有
\[
 \log K(4t_i)=L-4ct_i+O(1).
\]
此处上端用凸性，下端在 \(v\ge2\) 由 \(F(1)=F(2)\) 及凸性给出。CT3 和 \(\sum_i4t_i\le2T\) 给
\[
 \frac1J\sum_i E_T\left|\log\frac{p_{X_iZ_iY_i}}{q_{X_iY_i}p_{Z_i}}
                                  -L\right|=O(L/J+1).              \tag{CT4}
\]
负部用 CM5–9 在各时距相对于 \(\log K(4t_i)\) 的指数尾，单项至多二。这里所有时距可沿同一张长圆、同一起点取样；与不同短圆不要求有联合实现。取 \(J=\lfloor\log_2 T\rfloor+1\) 就能用整条二倍时距表。任意 \(J\to\infty\) 的允许前缀，均匀选时距及真三片，单分数除 \(L\) 在 \(L^1\) 趋一。这个平均本身不能反推某个事先指定的下标。下节加用更短时刻的有界热迹误差。

同样，对每个时距按任意无前视次序作 CM10，所有测量可共用原长圆，
\[
 \frac1J\sum_i E|{\cal V}_i-L|=O(L/J+\sqrt L+1).
\]
随机噪声只需每个试验单独相容，用 CM10 二次等距与 Cauchy。CC1–2 允许同样的码版 CT4，\(J\) 项平均误差至多再加
\(O(nz+n z^2+ k z L+1)\)，\(z=12\beta/b^2\)，两套原圆均取 \(n=9V\)。对多数时距只用有限格与标量热迹输入。尚无任何这些实际分数的反向物理上界。

## 3　固定短时距也能省去标签

现在保留 \(0<t,\ 2t<T\)，任一**同空间同格**的真核。记 \(k_v=K(v)/K(T)\)，
\[
 \pi(dx)=U_T(x,x)dx/K(T),\qquad
 a_v(x,y)=\frac{K(T)e^{cv}U_v(x,y)}{\sqrt{U_T(x,x)U_T(y,y)}} .
\]
\(c\ge0\) 可任取，后面取 CP1 的校准。\(p_v\) 表示长圆相距 \(v\) 的两片律。令
\[
 A_v=\int a_v\log_+ a_v\,d\pi^2,\qquad
 R_v(H)=H\big(k_{T-v}-1+1-k_{T+v}+e^{cv}-1\big)
                      +(1+e^{cv})e^{-H} F(v) ,
 \quad H\ge1.
\]
这里 \(\pi^2=\pi\otimes\pi\)。有
\[
 |g(v)+\log K(T)+cv-A_v|\le 1+R_v(H),\qquad
 |A_t-A_{2t}|\le (1+2e^{ct})\sqrt{F(2t)-2F(3t)+F(4t)}.            \tag{CT5}
\]
\(F(v)=e^{cv}K(v)\) 没有减掉任何谱项。

**长弧。** \(U_{T-v}-U_T\) 是正半定核。先把 \(p_v\) 中的长弧换为 \(U_T\)。逐点绝对差用核差的两端对角根相乘，短核 \(U_v\) 保正且算子范数一。积分后的损失至多 \(k_{T-v}-1\)。再把 \(U_T\) 换成 \(\sqrt{U_T(x,x)U_T(y,y)}\)，差为逐点非负，总增量至多 \(1-k_{T+v}\)。乘校准因子增加至多 \(e^{cv}-1\)。故
\[
 \|p_v-a_v\pi^2\|_1
 \le (k_{T-v}-1)+(1-k_{T+v})+(e^{cv}-1).                         \tag{CT6}
\]
后一测度可以不是概率。绝不能把正半定的长核差直接当作逐点非负。

在两测度下比较截到 \([0,H]\) 的 \(\log a_v\)。由 PI15 的对角 Cauchy（取零校准）及 \(\int a_v^2d\pi^2=F(2v)\le e^{cv}F(v)\)，正尾两份合计至多 \((1+e^{cv})e^{-H}F(v)\)。在 \(p_v\) 下
\[
 E_{p_v}a_v^{-1}
 =\frac{e^{-cv}}{K(T)^2}\langle\sqrt{U_T(\cdot,\cdot)_{\rm diag}},
                     U_{T-v}\sqrt{U_T(\cdot,\cdot)_{\rm diag}}\rangle
 \le 1 .
\]
负部均值至多一。此即 CT5 第一式。

**短弧。** 实函数 \(x\log_+ x\) 在任意两正数之间的割线斜率至多 \(1+\log_+x+\log_+y\)。又 \(\log_+^2 x\le x\)，\(\int a_v\,d\pi^2\le e^{cv}\)。用 Cauchy 及
\[
 \int |a_t-a_{2t}|^2 d\pi^2
   =\|e^{ct}U_t-e^{2ct}U_{2t}\|_{\rm HS}^2
   =F(2t)-2F(3t)+F(4t)
\]
得到 CT5 第二式。这里需共同转移的乘法结构。只知两张不相干的谱表得不到同一密度底上的平方差。

**固定时距。** 固定 \(t=1/4\)，假定 \(F(T)\ge F(1)=X=F(2)\)，\(T\ge2\)，及 \(F(v)=X+O(1)\) 对 \(v=1/4,1/2,3/4\)。可将三个时刻改成固定正紧窗内相应各时距。由对数凸性，
\[
 k_{T-v}\le e^{cv},\qquad k_{T+v}\ge e^{-cv},\qquad v=t,2t .
\]
后一式由 \(k_{T-v}k_{T+v}\ge1\)。取 \(H=\max(1,L)\)，\(L=\log X\)，\(c\to0\)，由 CT1、CT5–6 得
\[
 \boxed{\quad
 0\le D_{1/4}-\log K(1)\le O(1+cL),\qquad
 E_p\left|\log\frac p{s_0}-L\right|=O(1+cL).\quad}                \tag{CT7}
\]
第二项只需 CM5 下尾。于是 [CM4、CM7–10](Middle.md) 可全部免用 SR4 分色，保留真实有限圆核、上述几个热迹输入和原限序即可。特别，\(E|{\cal V}-L|=O(1+cL+\sqrt L)\)。用 [CC1](Codes.md) 或 [匹配外推](Matched.md)还能在噪声积分前先有限编码。三片给出的**有限格下端** CM11 甚至不需要任何热迹接近假设。

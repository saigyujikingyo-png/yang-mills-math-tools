# 第 215 轮　两条带同时观测与反射后的小框内核

2026-12-26，狄拉克 DH。[本轮输入](../physical-shellcost215/INPUT.md) · [有限复算](check.py) · [Lean 核验](Audit.lean)。接 [WC4、14](../physical-windowcut214/README.md)、[NS56–65](../physical-spine214/README.md)。

**一个有界、双向的反查量见 §14，DH62–68。** 给同一公共底，独立抽两份普通圆的实际底口和正臂三边 \((G,V),(G',V')\)。只用同一正臂小框的四个开积分，交换两份三边。记原配对的乘积除以交换后乘积为 \(e^\Delta\)。若原信息分数为 \(J\)，则 \(E e^{J/2-\Delta}\le1\)，且
\[
  J\xrightarrow{P}+\infty\qquad\Longleftrightarrow\qquad
            E\min(1,e^{-\Delta/2})\to0 .
\]
不需要高斯、前缀或条件扩散常数。长四普通圆上只要 \(\Delta\) 的上尾紧即可排支。按 §7 换到同一对竖片的桥后，得到 DH68 和 DH34 的必要方向。实际代价是必须给同一公共底重抽，四个开积分不能遗漏任何真实时间键。

**最局部的上端见 §12，DH55–61。** 两侧所有原键各自只加独立高斯噪声。横键的观测精度从 \(s=0\) 起，纵向路键用 \(s+1+\beta\)。只预读带噪路键的初始信息比任意固定的格距幂还小。低精度时以附近几根带噪横键的搬运平均为已知中心，所需精度权是 \(b^{-1/3}s^{-2/3}\)，积分没有对数，\(b=1+\beta\)。两处活动量各只用本根六钉，保留一致平方指数矩，整端费用不超过七倍边数。无真揭示前缀、无穿口路键真值。DH60 是原信息的正平方加显式初始项，DH61 只验单根与逐位置正距盒壳。任一固定几何的双端 \(O(k^{-6})\) 或单壳 \(O(k^{-3})\) 平均上端即够反查。

**只在同一只小框补内场的上端见 §11。** 给底口余部 \(Z\) 后，按同一个普通圆读出正、负时间两臂三边 \(V,W\)。同一底口 \(G\) 满足
\[
  I(G:V\mid Z)\ \le\ I(G:V,W\mid Z)\ \le\ 2 I(G:V\mid Z).
\]
逐点分数差的指数 \(1/2\) 在两臂正核类最优，见 DH47–50。两臂真后验只须小框正、负两份开积分相乘归一，完全消去框外核。DH54 将中间量写成预测平方的最小值，任一只用公共表和底口噪声的试预测就给真上端。它不需要另算首根、可见比例或条件谱，检验一处 \(O(k^{-3})\) 即够。§10 的 DH44 则只读一臂，比较实得边界与预选边界的一张时间面力，需保留底口参考分布的搬运导数。

**原圆上可以完全取消两条揭示前缀。** 选 WC14 一只固定小框，把两边各自按二进制层级改写为相对环量。每一侧的全部环量同时过高斯通道，各侧只用一个连续参数。在每边抽一个位置，给两份带噪读数和公共资料，验两处四维量 \(B_i,B_j\) 的条件协方差。按 §2–4 的抽法，对横键组有有限格**等式**
\[
 \boxed{\qquad
 I(G:D'\mid Z')
     =\frac{A_G A_{D'}}2\ E\|\operatorname{Cov}(B_i,B_j\mid\mathcal C)\|_{\rm F}^2,
 \qquad 4n_E\le A_E\le7n_E\quad(E=G,D').
 \qquad}                                                        \tag{DH1}
\]
\(n_E=|E|\asymp k^3\)。两处都只需一个三球条件均值。\(E\exp(c|B_i|^2)\le C\) 一致。没有 NS65 的四项相减，也不付 \(\log\beta\) 或 \(\log k\) 的总倍率。代价在于两份带噪读数覆盖整带，活动量的支持沿列可以变长。其尺度 \(L\) 在抽法下的尾至多 \(C(1+\log L)/L\)。不允许只验 \(L=1\)。

**另一条反查甚至不用高斯读数。** 只给小底余部，按真条件律独立抽两份小框其余三边 \(v,w\)。用同一小框内部原作用，在缺口 \(g\) 处拼起两份开积分，取归一比
\[
  K(v,w)=\frac{\int a_v(g)a_w(g)\,dg}
               {\sqrt{\int a_v(g)^2\,dg\int a_w(g)^2\,dg}} .
\]
一切框外权只在实得边界的抽法中。由两臂反射和 WC12，这个数在先星限后增管长的真平均下必须趋零，见 §6–8。特别，小框内核在真实三边分布下，按列二范归一后的**最大奇异值也必须趋零**。这项归一绝不能放到三边平均之后。§8 的等价障碍可以只用长四的普通圆，先给两张完整片。若能在指定真边界上给出有界的平均拼接代价或一个固定正的低维投影，即可排掉这一支。

这些是有限格上端和指定支的反查条件。本稿没有证明其中任一费用在原四维 Wilson 物理限中有界。

## 1　物理输入与边的归属

用四维各向同性基本表示 \(SU(2)\) Wilson，正边概率 Haar，反边取逆，每正向基本面计一次实半迹，权为 \(\exp S,\ S=\beta\sum_p\Re U_p\)。保留点规、全部真时间键、全 Gauss 迹、所有动量通量及整数重数、原指定支撑相、同一裸史和共同四体积扣除。沿 [PA1](../physical-path213/README.md) 的指定共同提取，普通 S1 在标准空间 \(u_m(4,8,32)\) 的单位热长概率列 \(p_{mi}\) 满足 \(X_m=1/\sum_i p_{mi}^2\) 有界且 \(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)。另用 \(u_m^4P(\infty,u_m,u_m,u_m)\) 同一正峰及 [BU28](../physical-bulk201/README.md) 换轴各首分量的单片消失。以 \(u_m=2^m u_0\) 量长，每单位 \(k\) 个格步，沿原史 \(\beta\to\infty,\ \beta=O(\log k)\)。星限先固定物理布局、有限菜单、正宽、正距、阈值、相容整步，再走原外盒、各盒充分细化、增层。需要增辅助管长时在最后取。辅助观测参数全在有限格积分完毕。

取 \((t,x,y,z)=(4,T,8,32)\) 普通圆，§2–5 用 \(T=4\)。在 \(t=0\) 取 \(x\) 向长度 \(0<d<2\) 的底，\(y,z\) 两向绕满。取底内部正长且两侧有正余量的开区间，只留其严格内部的 \(y,z\) 横键 \(G\)，底的其余全部原边为 \(Z\)，特别包括每根 \(x\) 键和所有端点横键。沿正时间围高 \(0<a<1\) 的小框。其它三边统记 \(V\)，底角横键留给 \(Z\)。两种分法如下。

* WC4 的 \(M_0\) 把 \(V\) 作对手。沿整条三边折路把所有弧长方向的键并入公共资料得 \(Z'\)，余横键 \(D'\) 包括两个顶角截面。
* \(M_1\) 先给顶边及顶角横键，再把两道短墙上的所有时间键并入公共资料得 \(Z'\)，用两墙各自严格内部的横键作 \(D'\)。

两种都由 [NS60](../physical-spine214/README.md) 的直段积密度比较知
\[
       0\le E M_j-I(G:D'\mid Z')=o_*(1),\qquad j=0,1 .          \tag{DH2}
\]
比较前不得给入对手内部横键。折路只在一条正长直段用直路积趋 Haar，再沿内点规纤维放回其余路键。由 WC14，任一固定 \(b_0>0\)，\(\liminf_*P(M_j>b_0)\ge p_{\rm vis}(4)>0\)。由真负尾 \(E M_j\ge b_0 P(M_j>b_0)-1\)，先取星限再增 \(b_0\)。故指定支上
\[
  \boxed{\qquad
     \liminf_* k^6 E\|\operatorname{Cov}(B_i,B_j\mid\mathcal C)\|_{\rm F}^2
                       =+\infty .
  \qquad}                                                         \tag{DH3}
\]
也可直接用 PA45 同一底的两口，直键本来已给，DH2 无损。DH1 对每个有限格直接成立，DH3 要用指定支。\(i\) 为真条件信息密度，\(I=E i\)。以下编号 \(i,j\) 另指抽取的位置。

## 2　同时重写整列

### 2.1　环量和受一次变化影响的区间

每一条直带或折带按弧长逐截面读。固定一个 \(y,z\) 地址及一种横向正边，在第 \(r\) 层记此边为 \(U_r\)，\(1\le r\le m\)。第零层 \(U_0\) 已给。对应的首点和末点从零层到第 \(r\) 层的两条沿带路积 \(P_r,Q_r\) 已在 \(Z'\)，反向用逆。令
\[
 \widetilde U_r=P_r U_r Q_r^{-1},\quad
 L_r=2^{v_2(r)},\quad p(r)=r-L_r,\qquad
 X_r=\widetilde U_{p(r)}^{-1}\widetilde U_r .                    \tag{DH4}
\]
这里 \(v_2(r)\) 是二进制末零数。固定 \(Z'\) 后，这是逐列保持积 Haar 的三角双射，因为可按 \(\widetilde U_r=\widetilde U_{p(r)} X_r\) 反推。实测时不按次序揭示。每个 \(X_r\) 是带基点的单位四元数闭路积，沿底回去的共轭可留在原标架。所有高斯量用同一标架，点规在这组四坐标上作正交变换。所有范数、后验协方差的平方和与标架无关。也可取已给零层的两只一般不共轴横面，按 NS64 正交化得到实基。

只改 \(X_i\)，其它新坐标不动。被搬动的原横键恰为同列
\[
   i\le r\le \min(m,i+L_i-1).
\]
确实 \(p\) 每次清除最低的一个 1，恰在这个区间内清完低于 \(L_i\) 的各位时到达 \(i\)。设 \(X_i\) 左乘 \(q\)，则所有受动的 \(\widetilde U_r\) 同时左乘 \(\widetilde U_{p(i)}q\widetilde U_{p(i)}^{-1}\)。其它列和另一带完全不动。跨折角仍按相邻两步各自的真格面。

### 2.2　即使一列改变很多根，单个新坐标仍有精确的三球指数律

固定其它新坐标和带外所有原键。含两根受动键的基本面只能沿列连接相邻两层。充分细时预定正宽的三边折路没有其它最近邻相碰。该面实半迹是 \(\Re(\widetilde U_r\widetilde U_{r+1}^{-1})\)，共同左乘不变。恰含一根受动键的面关于 \(X_i\) 是四维线性函数，系数范数为一。因而
\[
    S=\mathrm{const}+h_i\cdot X_i,\qquad |h_i|\le6\beta L_i .
                                                                    \tag{DH5}
\]
这里 \(h_i\) 由至多 \(6L_i\) 张原面逐项搬回求和。没有把同一带的其它横键当成独立变量的取样。若 \(i,j\) 分在两带，正距保证充分细时没有一张面含两侧受动键。两项 \(h_i,h_j\) 给其余坐标后分别不含 \(X_i,X_j\) 中任何一个，故这时两根可以独立积分。

取三个纯虚单位基 \(e_a\)，\(D_a\) 为 \(X_i\mapsto\exp(t e_a)X_i\) 的导数，令 \(F_{ia}=D_a S\)，\(F_i=(F_{ia})\)，\(b=1+\beta\)。有绝对常数 \(c,C>0\)，
\[
   E\exp(c|F_i|^2/(b L_i))\le C,\qquad
   E\exp(cb|X_i-1|^2/L_i^2)\le C.                              \tag{DH6}
\]
第一项甚至在给其余坐标后成立。对任意实 \(\lambda\) 在三球分部得
\[
   E[F_{ia} e^{\lambda F_{ia}}]
       =-\lambda E[(D_a^2 S)e^{\lambda F_{ia}}],\qquad
          |D_a^2 S|=|h_i\cdot X_i|\le 6\beta L_i .
\]
对两号分别积分得矩母函数上端 \(\exp(3\beta L_i\lambda^2)\)，逐坐标取尾即可。第二项用
\[
 |X_i-1|\le\sum_{r=p(i)+1}^{i}
                  |\widetilde U_r-\widetilde U_{r-1}|.
\]
各差的平方为 \(2(1-\Re U_{\square_r})\)。对均值用凸性，再用 [NO2](../physical-holonomy213/README.md) 单面上端即可。这一项用**普通真圆平均**。没有声称固定任意边界也成立。


## 3　两份完整噪声读数与实际抽法

### 3.1　先写没有位置权的微分

一侧用 \(s>0\)，另一侧用 \(t>0\)。给定 \(Z'\) 对每个环量用独立 \(N_i\sim N(0,I_4)\)。
\[
    Y_i(s)=\sqrt s\, X_i+N_i,\quad
    \mathcal C_{s,t}=(Z',Y_G(s),Y_{D'}(t)).
\]
\(Y_G(s)\) 包括 **\(G\) 的所有**位置，另一侧同理。用 [NS63](../physical-spine214/README.md) 的两次高斯微分，有
\[
 I(G:D'\mid Z')
    =\frac12\sum_{i\in G,j\in D'}\int_0^\infty\!\int_0^\infty
       E\|\operatorname{Cov}(X_i,X_j\mid\mathcal C_{s,t})\|_{\rm F}^2
       \,dt\,ds .                                                \tag{DH7}
\]
具体地，在有限矩形 \([0,S_0]\times[0,T_0]\) 上，先对
\(I(Y_G(s):Y_{D'}(T_0)\mid Z')\) 求导，得一半的条件均值增量平方。再对增加的观测 \(Y_{D'}(t)\) 求导，得条件协方差平方。展开大矩阵的 Frobenius 范数得到各对之和。零处用连续性。每格向量有界，有限矩形的求导可由有限平移高斯尾控制。放大矩形时左侧由数据处理至多是真互信息。沿 \(S_0,T_0\to\infty\)，把各读数除以其信号倍率便弱收敛到原 \(X\)。真联合与给 \(Z'\) 两真边缘积都这样收敛，后者可在给定同一 \(Z'\) 后独立抽两侧实现。用相对熵对两律联合下半连续即取等，亦可用有限连续有界测试函数的变分式再取上确界。DH4 的双射最后把互信息换回原键。没有把物理极限放到观测参数积分内。

### 3.2　只算一个四维条件均值

令 \(\rho_i=\sqrt s\,|Y_i|\)，\(v_i=Y_i/|Y_i|\)，零概率例外任选单位向量。再给两处活动环量以外的全部新坐标和其余原键，连同 \(\mathcal C_{s,t}\) 记为 \(\mathcal R_{ij}\)。由 DH5 两活动量独立，故
\[
 \begin{split}
 m_i&=E[X_i\mid\mathcal R_{ij}]
   =M(h_i+\sqrt s\,Y_i),\qquad
 M(w)=\frac{\int_{S^3}u e^{w\cdot u}\,du}{\int_{S^3}e^{w\cdot u}\,du},\\
 \operatorname{Cov}(X_i,X_j\mid\mathcal C_{s,t})
   &=\operatorname{Cov}(m_i,m_j\mid\mathcal C_{s,t}).
 \end{split}                                                     \tag{DH8}
\]
\(j\) 用 \(t\)。\(m_i\) 也正是只留 \(X_i\) 不给时的条件均值。实算 \(\mathcal C_{s,t}\) 的后验仍须积分所有其余未报量，\(\mathcal R_{ij}\) 没有交给预测者。

当 \(s\ge24 b L_i\) 且 \(\rho_i\ge s/2\)，有
\[
             s|m_i-v_i|\le 6+4E[|F_i|\mid\mathcal R_{ij}].       \tag{DH9}
\]
证明。暂去下标，\(w=h+\rho v\)，则 \(|h|\le\rho/2\)，\(w\cdot v\ge\rho/2\)。在 \(\mathcal R_{ij}\) 条件下分部，
\[
         \rho (e_a v)\cdot m=E[F_a\mid\mathcal R_{ij}] .
\]
这是因 \(v\cdot(e_a X)=-(e_a v)\cdot X\)。故 \(m\) 垂直于 \(v\) 部分的长度至多 \(E[|F|\mid\mathcal R_{ij}]/\rho\)。又 \(m=c_w w/|w|\)，\(0\le c_w\le1\)。在三球上 \(z=1-(w/|w|)\cdot X\) 的密度正比于 \(z^{1/2}e^{-|w|z}(2-z)_+^{1/2}\)（\(z>0\)）。最后一个递减因子使均值至多为去掉它时的 \(3/(2|w|)\)，用两个独立副本作差即证。因 \(w\cdot v\ge0\)，轴向损失 \(1-m\cdot v\) 不超过 \(1-c_w\) 与垂直部分长度之和。再加一次垂直部分，乘 \(s\le2\rho\)，得 DH9。这个步骤使高信噪比端同时具有可积费用和平方指数矩。

### 3.3　归一、抽位置及参数

对位置 \(i\)，写 \(L=L_i,\ l=b/L^2,\ H=24 bL\)。中心 \(c_i\) 与正权 \(w_i\) 均由当前读数、位置和信噪比决定。
\[
\begin{array}{c|c|c}
  &c_i&w_i\\ \hline
 0<s\le l &1& L^2/b\\
 l<s<H&Y_i/\sqrt s&1/s\\
 s\ge H,\ \rho_i\ge s/2&v_i& bL/s^2\\
 s\ge H,\ \rho_i<s/2&0&1
\end{array}
\qquad
     B_i=\frac{m_i-c_i}{\sqrt{w_i}} .                            \tag{DH10}
\]
第一行的 1 是单位四元数。给任意原场，\(\rho_i\) 总有同一个分布 \(\sqrt s\,|\sqrt s\,1+N|\)。令
\(r(s)=P(\sqrt s\,|\sqrt s\,1+N|<s/2)\le e^{-s/8}\)，只看 \(N\) 在信号方向的分量即够。于是
\[
\begin{split}
 \bar w_i(s)&=E[w_i\mid\text{原场}],\\
 A_i=\int_0^\infty\bar w_i(s)\,ds
    &=1+\log(24L^3)+\frac1{24}
            +\int_H^\infty (1-bL/s^2)\,r(s)\,ds,\\
 A_E&=\sum_{i\in E} A_i,\qquad
     4|E|\le A_E\le
     (1+\log24+3\log2+1/24+8e^{-3})|E|<7|E|.                    \tag{DH11}
\end{split}
\]
末行按每列的 \(\sum_{i=1}^m v_2(i)=\sum_{a\ge1}\lfloor m/2^a\rfloor\le m\)。沿原史每列 \(m\to\infty,\ b\to\infty\)，故 \(A_E/|E|\to 1+\log24+3\log2+1/24\)。权重的第一、三行积分固定，第二行的 \(\log(24L^3)\) 只向稀少的长列收费。以 \(2^a\) 为起点，逐层计数还给
\(P(L_i\ge2^a)\le C(1+a)2^{-a}\)。

**抽法。** 在真圆上两侧独立执行。以 \(A_i/A_E\) 抽 \(i\)，再以 \(\bar w_i(s)/A_i\) 抽 \(s\)。本侧用共同的 \(s\) 产生整份高斯观测。只对这一次选中的 \(Y_i\) 按 \(w_i/\bar w_i(s)\) 调整观测密度。准确地，可先按对应加权半径律取半径，再按给定 \(X_i\) 与半径的原方向律取方向。也可用第四行权为一的上端作拒绝抽样。其余位置保持原噪声。另一侧抽 \(j,t\)。记
\[
             \mathcal C=(i,j,s,t,Z',Y_G(s),Y_{D'}(t)).
\]
半径律不依原场，故物理底仍为同一普通圆。调权因子给定 \(\mathcal C\) 后已知，**原条件后验完全不变**。在所抽位置和参数处，由 DH8 得
\[
 w_i w_j\|\operatorname{Cov}(B_i,B_j\mid\mathcal C)\|_{\rm F}^2
      =\|\operatorname{Cov}(X_i,X_j\mid\mathcal C_{s,t})\|_{\rm F}^2 .
                                                                  \tag{DH12}
\]
把抽法的密度 \(w_iw_j/(A_G A_{D'})\) 乘回即得 DH1。这里的位置权调在测得的噪声上，不依赖未见原场的似然或补全。没有在计算后验时先抹掉第四行再重算。

**矩界。** 在抽法下，甚至分位置、参数，\(E\exp(c|B_i|^2)\le C\) 一致。首行用 DH6 和条件 Jensen。第二行在条件期望内把 \(m_i\) 换成 \(X_i\)，归一后就是 \(-N_i\)。第三行用 DH9、条件 Jensen 和 DH6 的第一项。第四行模至多一。第三、四行的半径事件给原场后仍各有固定概率，故这些估计可分别在两种半径事件下做。首两行未偏置噪声。对手的调权也不改本侧的原场及噪声边缘。由条件 Cauchy 和这些矩界，任意固定 \(p<\infty\) 的协方差 \(p\) 阶矩有一致上端。这本身尚未给出正距衰减。

**完全保留普通高斯抽法。** 若只要一致的任意固定阶矩，可将第四行改成第三行的权 \(bL/s^2\)，中心也用 \(v_i\)。此时普通高斯不调权，\(A_i=1+\log(24L^3)+1/24\) 精确。小半径事件上 \(|B_i|\le2s/\sqrt{bL}\)，概率至多 \(e^{-s/8}\)，所以一致有 \(E\exp(c|B_i|)\le C\)。其余结论和 DH1 的等式不动。这个简版在信噪比改用 \(s/b\) 后，条件于尺度的抽法与裸参数完全无关。


## 4　连穿口轴键也不作公共资料

DH1 用 NS60 把直接路键全给定。下面反过来，将两侧的纵向路键都并入私有组，不给任一条路的实值，也不引入有符号校正。对 \(M_0\) 取 \(D^+=V\)，对 \(M_1\) 取 \(D^+\) 为两道完整私墙，顶边仍归公共。底口上所有穿口 \(x\) 键记为 \(P\)，包括从公共截面出发至到达另一个公共截面的首末两步。取 \(G^+=(G,P)\)，余公共表为 \(Z^-\)。由 [SH9](../physical-shellcost215/README.md) 同样的路积比较，
\[
 I(G^+:D^+\mid Z^-)=E M_j+I(P:D^+\mid Z^-),\qquad
        0\le I(P:D^+\mid Z^-)=o_*(k^{-A})\quad(A>0).           \tag{DH13}
\]
只作反查用非负号已足，完全不用最后的速率。这里两侧都在同一份原圆上。

**逐列消去内部点规。** 每条带有 \(m\) 层私横键。每个横向格点 \(u\) 有 \(m+1\) 根沿带路键，行进反向时用逆。记前 \(r\) 步的积为 \(C_r(u)\)，\(R_u=C_{m+1}(u)\)。在严格内层各点作点规 \(C_r(u)\)，所有端点和其它点不动。横键变为 DH4 的 \(\widetilde U_r\)，前 \(m\) 步均为一，末步为 \(R_u\)。连着内点的**其它原键也要同时换元**。没有删去任何时间键的原作用。每条路由其 \(m\) 个内部积和一个总积作坐标，保持积 Haar。固定这些坐标后，其余变换是逐边的两端 Haar 等距。两侧的内部顶点互不相交，不碰公共表。折路经过的内角在 \(M_0\) 中属于私有侧，\(M_1\) 的各墙端点全固定。作用改写后不含任一内部积 \(C_r,\ 1\le r\le m\)。于是这些坐标是独立的概率 Haar，且与余场及公共表独立。

两组各自用环量 \(X_i\) 以及每个横向点一根总积 \(R_u\)，合称 \(\mathcal X_E\)。给 \(Z^-\) 后，私表与本侧内部积、\(\mathcal X_E\) 双射。故
\[
      I(G^+:D^+\mid Z^-)=I(\mathcal X_G:\mathcal X_D\mid Z^-).   \tag{DH14}
\]
在 DH14 右边不会把路积先给入条件。已知两端的非平凡绕路、带内所有横截面和末步约束均保留。给其余坐标，\(R_u\) 只出现为一根正向或反向末步键。单根条件律仍为 DH5，取 \(L=1\)，第一项 DH6 和 DH9 仍成立。对于环量，原面上端对换规前后逐面相同，故 DH6 两项均保留。若 \(i,j\) 各从一侧任取，包括两根都是路积，正距保证没有共面。

**实际费用。** 将所有 \(R_u\) 也各用本侧同一 \(s\) 观测。对这类位置改 DH10 的 \(l=1,c_i=0\)（首行），首行 \(w_i=1\)，利用 \(|R_u|=1\)。其余三行一律取 \(L=1,H=24b\)。每个这样的 \(A_i\) 为
\[
      1+\log(24b)+1/24+\int_{24b}^\infty(1-b/s^2)r(s)\,ds .
\]
一侧只有 \(O(k^2)\) 个路积，\(\beta=O(\log k)\)。若总和记为 \(A_E^+\)，则 \(A_E^+-A_E=O(k^2(1+\log b))=o(k^3)\)，\(A_E^+/n_E\) 有 DH11 同一极限。DH7–12 在新坐标逐项成立，得
\[
 \boxed{\quad I(G^+:D^+\mid Z^-)
      =\frac{A_G^+ A_D^+}{2}
       E\|\operatorname{Cov}(B_i,B_j\mid\mathcal C^-)\|_{\rm F}^2 .
       \quad}                                                    \tag{DH15}
\]
\(\mathcal C^-\) 只含 \(Z^-\)、位置、参数、两份同时读出的新坐标噪声。仍有统一平方指数矩和 DH3。后一结论中的平均包含路积位置。它们的抽选率趋零不允许按 \(k^6\) 放大之前任意删去。若不想验它们，直接用有公开路键的 DH1。DH15 的读数是整条带上的有噪环量和有噪路积，和 [SH6–8](../physical-shellcost215/README.md) 只看一格邻域的信号不同。

### 4.1　单侧精确式

只在一侧使用 DH4–11，令 \(\mathcal B=(Z',i,s,Y_G(s))\)，\(D_0\) 为另一侧的任意原报告，距离使 \(D_0\) 不读活动横键。若使用 \(G^+\)，把 \(Z'\) 改成相应公共表，要求 \(D_0\) 对本侧内部点规不变且不读本侧私有坐标，例如 \(D^+\)。则
\[
 I(G:D_0\mid Z')
  =\frac{A_G}{2} E|E[B_i\mid\mathcal B,D_0]-E[B_i\mid\mathcal B]|^2 ,
                                                                  \tag{DH16}
\]
扩口版取相应的加号。这里只用一次 DH7 的高斯微分和一次条件期望。给全部其余坐标后 \(D_0\) 已知，故可用 \(m_i\)。更一般地可用独立私币从允许的原报告抽 \(D_0\)。在指定支取原对手，反查只需 \(O(k^{-3})\) 的上端，仍无前缀、无整口重生造成的放大。

## 5　怎样把一侧限制在同一只真正的盒里

这里用整带的一次分隔。为保留正距且不在壳上人为截断环量，取底口 \(G^+\) 左右正余量内的两张整竖片作为箱壁，在 \(t\) 方向围住零层的上下两小段，正负距均小于 \(a\)。横向两周全绕。壳 \(H_0\) 为这座长方盒的全部切向原键，交线只计一次。\(H_0\) 与 \(G^+\) 间有正物理距离，\(D^+\) 在盒外。将 \(Z^-\) 分成盒内 \(F\) 和其余 \(C\)。由基本面分隔与信息链式，
\[
 \begin{split}
 G^+&\perp (C,D^+)\mid F,H_0 ,\\
 I(G^+:D^+\mid Z^-)&\le I(G^+:H_0\mid F)\\
  &=\frac{A_G^+}{2}E|E[B_i\mid\mathcal B_F,H_0]
                               -E[B_i\mid\mathcal B_F]|^2 .
 \end{split}                                                     \tag{DH17}
\]
\(\mathcal B_F\) 只用 \(F\) 和这一带完整的新坐标噪声。两端锚截面均在 \(F\)。壳上如有公共边可统一划入 \(C\)，重复给定按同一坐标消去。首行因每面要么在闭盒内，要么在盒外加壳，壳所围内点的点规不动 \(H_0\)。第二行把 \(C,D^+\) 加入对手后再用首行。第三行直接用 DH16。故只需一个固定宽度的普通双臂盒及其实得壳，所有格层都用相同的盒。后验无需远处前缀。较小的逐位置 \([R/k]^4\) 壳如 SH8 不能直接套到 DH4 的长环量。有的噪声似然会跨过这道壳而同时读两边。

**若只对平均担心少数极大读数。** 以 \(P\) 为 \((F,\mathcal X_G,H_0)\) 真律，\(Q\) 为给 \(F\) 两边缘的积。记 \(P_s,Q_s\) 为给所有 \(\mathcal X_G\) 加 DH7 的同一噪声后的两律，\(x=dP_s/dQ_s\)，\(L_0>0,\ \epsilon=e^{-L_0}\)。一份没有直键条件、没有前缀的截短式为
\[
 \begin{split}
 D\big(P\ \|\ (1-\epsilon)Q+\epsilon P\big)
   &=\frac{A_G^+}2 E\left[
     \frac{(1-\epsilon)^2}{(1-\epsilon+\epsilon x)^2}\,
     |E[B_i\mid\mathcal B_F,H_0]-E[B_i\mid\mathcal B_F]|^2
                        \right] .
 \end{split}                                                     \tag{DH18}
\]
确实将 [NP24](../physical-nearpair215/README.md) 用于整向量，\(f(x)=x\log(x/(1-\epsilon+\epsilon x))\)，有 \(x f''(x)=(1-\epsilon)^2/(1-\epsilon+\epsilon x)^2\)。导数平方按位置拆开，权始终取**同一整带似然**。半径调权在 \(P_s,Q_s\) 上相同，条件倍率不变。本式未将两次微分用于一般截短函数。

给 \(F\)，由壳产生 \((C,D^+)\) 的真实核对 \(P,Q\) 共用，故 DH18 左侧支配把壳换成 \((C,D^+)\) 后的同项。后一个真对数倍率按链式是 \(M_j\)、扩口的 \(i(P_{\rm 路}:D^+\mid Z^-)\) 和 \(i(G^+:C\mid F)\) 之和。两个附加项的真负尾均至多 \(e^{-v}\)。\(P_{\rm 路}\) 为 DH13 的穿口路键。于是该对数倍率越过任意固定门槛的下极限至少 \(p_{\rm vis}(4)\)。在倍率对数大于 \(d\) 处，截短对数至少为 \(-\log(\epsilon+(1-\epsilon)e^{-d})\)，负部积分至多一。先增 \(d\) 再增 \(L_0\)，得
\[
 \liminf_{L_0\to\infty}\ \liminf_*
 \frac{A_G^+}{2L_0}
 E\left[\frac{(1-\epsilon)^2|\Delta B_i|^2}
                    {(1-\epsilon+\epsilon x)^2}\right]\ge p_{\rm vis}(4),
 \quad
 \Delta B_i=E[B_i\mid\mathcal B_F,H_0]-E[B_i\mid\mathcal B_F].
                                                                 \tag{DH19}
\]
因此即使只有截短后右侧分子为 \(o(L_0)\) 的上端也够反查。这个版本在噪声分布已经看到极大倍率时自动减轻费用，仍需完整盒内预测。

## 6　两臂反射只给一个小框内核的上端

从此只用 \(M_0\)，退回原始的 \(Z,G,V\)，不再改路键的归属。对固定的 \(Z=z_0\)，用 \(e\) 暂记 \(t=0\) 在小底以外和 \(t=2\) 全片的原键，\(v,w\) 为正负时间两臂的小框其余三边，镜像对齐。按 [EH7a](../physical-holes212/README.md) 保留两臂共同的 \(e\)，条件密度为
\[
    p(g,e,v,w\mid z_0)=a_v(g)b_v(e)a_w(g)b_w(e).               \tag{DH20}
\]
\(a_v(g)\) 是小框**仅在内部**的原作用开积分，\(b_v\) 为本时间臂外部的开积分。切面按邻块分权，角线只数一次。底片在两臂各半权，交线及与 \(g\) 无关的公共权怎样在两个因子间调配都不影响下式。可把总归一量吸入 \(b\)。未对给含一侧三边值后的场再使用反射正性。

在 \(dg\) 为底口积 Haar 时定义
\[
 f_v=a_v/\|a_v\|_2,\quad K(v,w)=\langle f_v,f_w\rangle,\quad
 q(dv)=P(V\in dv\mid z_0),\quad
 \lambda(q)=\int K(v,w)q(dv)q(dw)=\left\|\int f_v q(dv)\right\|_2^2 .
                                                                    \tag{DH21}
\]
\(f_v^2\) 是给同一 \(v\) 到两镜像臂后，对底口重新归一的分布。它只由小框内作用给出。须与原圆给一份 \(v\) 后的真底口后验区分。\(0<K\le1\) 在有限格处处成立。写 \(J=i(G:V\mid Z)\) 为原圆真分数。

### 6.1　从高信息到同一内核的近正交

对任意实得 \(z_0\)，有
\[
 \boxed{\qquad
      \sqrt{\lambda(q)}\le\sqrt{P(J\le d\mid z_0)}+e^{-d/2}.
       \qquad}                                                     \tag{DH22}
\]
证明。将两镜像三边的真实联合记为 \(R(dv,dw)\)。给 \(g,e,z_0\) 后两臂独立同律，故对任意平方可积实函数 \(\phi\) 有
\[
 \int \phi(v)\phi(w)\,dR\ \ge\ \left(\int\phi\,dq\right)^2 .
\]
给 \(v,w,z_0\) 时由 DH20，\(g\) 的密度恰为 \(f_v f_w/K(v,w)\)。所以对任一底口与三边的事件 \(B\)，
\[
 \begin{split}
 P(B\mid z_0)
 &=\int dR\int 1_B(g,v) f_v(g)f_w(g)/K(v,w)\,dg\\
 &\ge\int dR\int (1_B f_v)(g)(1_B f_w)(g)\,dg
 \ \ge\ \left\|\int 1_B f_v\,dq\right\|_2^2 .
 \end{split}                                                      \tag{DH23}
\]
第一处下估加入另一臂的同一事件并用 \(K\le1\)。这里的两个 \(B\) 用**相同的** \(g\)。取 \(B=\{J\le d\}\)。对任一 \(g\)，\(e^{J(g,v)}\) 在 \(q\) 下均值一，故 \(q\{J(g,\cdot)>d\}\le e^{-d}\)。于是
\[
     \int \left(\int 1_{B^c} f_v(g)\,dq\right)^2 dg
       \le e^{-d}\int\!\int f_v(g)^2\,dg\,dq=e^{-d}.
\]
再用三角不等式得 DH22。只用两臂联合 \(R\) 作证明，实际计算 DH21 是给 \(Z\) 后两次**独立**抽三边。把 \(R\) 当作 \(q\otimes q\) 会改变实验。

### 6.2　可以直接检验哪些奇异值

对任意三边分布 \(q\)，包括下面给整片后的分布，令
\[
   \mathcal A_q:L^2(q)\longrightarrow L^2(dg),\qquad
      \mathcal A_q u=\int f_v u(v)\,q(dv).
\]
记其奇异值为 \(\sigma_h\)，\(d_M(q)=\sum_{h=1}^M \sigma_h^2\)，\(M\) 是事前固定的正整数。由列归一、常数试列和 \(0<K\le1\)，
\[
 \sum_h\sigma_h^2=1,\qquad
 \lambda(q)\le\sigma_1^2,\qquad
 d_M(q)^2\le M\sum_h\sigma_h^4=M\int K^2\,dq\,dq\le M\lambda(q).
                                                                  \tag{DH24}
\]
因此在任何指定平均下，\(\lambda\to0\)、\(\sigma_1\to0\) 与每个固定 \(M\) 都有 \(d_M\to0\) 等价。最后一项恰是 \(f_v\) 在同一 \(M\) 维子空间上的最大平均投影平方。可逐份公共表选空间，不能逐个 \(v\) 重选。

更明确地，构造试律
\[
       Q^\#(dg,dv)=f_v(g)^2\,dg\,q(dv),\qquad
       \mu(g)=\int f_v(g)^2 q(dv).
\]
若 \(J^\#=\log(f_v^2/\mu)\)，其与条件边缘积的亲和度为
\(H^\#=\int\sqrt\mu\,\int f_v\,dq\,dg\)。有
\[
 \lambda(q)\le H^\#\le\sqrt{\lambda(q)},\qquad
  e^{-d/2} Q^\#(J^\#\le d)\le H^\#
                 \le e^{-d/2}+\sqrt{Q^\#(J^\#\le d)} .          \tag{DH25}
\]
第一项由 \(\int f_v dq\le\sqrt\mu\) 及 Cauchy，第二项分事件积分 \(e^{-J^\#/2}\) 即得。因而 DH22 使原圆的全质量逃逸强迫这份双臂同边界试律也全质量逃逸。这里只证明这个方向。试律上的亲和度可以小于原真后验对应的亲和度很多，见 §13。

## 7　从辅助长管换回长四普通圆

### 7.1　长管与首簇开段上的反查

对任一小框的 \(Z,V\) 律 \(P\)，以
\[
        \Lambda(P)=E_Z\lambda(P_{V\mid Z})
\]
表示先在公共底下抽两次的 DH21。内核只依本框与同一裸场作用，不依 \(T\)。由 DH22 的 \(Z\) 平均及 [WC12](../physical-windowcut214/README.md)，对每个固定 \(T\ge4\)
\[
   \limsup_*\Lambda(P_T)
        \le \limsup_* P_T(J\le d)+2e^{-d/2}+e^{-d}
        \le C e^{-\kappa(T-1)}+2e^{-d/2}+e^{-d}.              \tag{DH26}
\]
取星限后增 \(d\)。选宽二的 \(x\) 段包含此小框，两边留正余量，取 [RN1](../physical-rim202/README.md) 的同一 \(r\) 个首分量开段等权混合 \(Q^\circ\)。按 WC13，其与 \(P_T\) 在此段的 TV 距离星上极限至多 \(C'e^{-2\kappa(T-3)}\)。若两律在 \((Z,V)\) 距离为 \(\delta\)，则
\[
    |\Lambda(P)-\Lambda(P')|\le5\delta .                       \tag{DH27}
\]
先换 \(Z\) 付 \(\delta\)，在同一个 \(Z\) 下逐个换两个条件律，各付平均 TV 至多 \(2\delta\)。后一上端把联合律换一次，再用同一条件核换回 \(Z\) 边缘即可，零质量时任选核。故
\[
   \boxed{\qquad
      \lim_{T\to\infty}\limsup_*\Lambda(P_T)=0,\qquad
      \lim_*\Lambda(Q^\circ)=0 .
       \qquad}                                                    \tag{DH28}
\]
两者的等价性只要 TV 比较。反射在真正普通圆上先用完，再换底。不曾要求带首列端权的开段有时间反射正性。

### 7.2　给两张完整竖片后，测试可在一只普通短圆上计算

改用 \(e=(x_0,x_1)\) 表上述宽二段的两端完整 \(x\) 片。给 \(e\) 后的段内真桥与首列和补弧均无关。记
\[
     q_{e,z_0}=P_4(V\in dv\mid e,z_0)
                  =Q^\circ(V\in dv\mid e,z_0),\qquad
     \Lambda_e(Q^\circ)=E_{Q^\circ}\lambda(q_{e,Z}).
\]
末式下标表示给整片后再独立抽两次。此时仅靠 Jensen 有
\(\Lambda(Q^\circ)\le\Lambda_e(Q^\circ)\)，还需反方向。

在 \(Q^\circ\) 下，\(J_a=i(e:V\mid Z)\) 的正尾紧。确实 \(Z,V\) 与两端片各有正宽 \(x\) 隙，[EV6](../physical-reflect209/README.md) 先在 \(P_4\) 控制这个分数。由 EV19，\(Q^\circ\triangleleft P_4\)，故该上尾在 \(Q^\circ\) 中仍紧。\(Q^\circ\) 与 \(P_4\) 的 \((e,V,Z),(e,Z),(V,Z),Z\) 四个投影对数比分别在 \(Q^\circ\) 中双侧紧，低尾至多 \(e^{-v}\)，高尾用 \(P_4\) 质量至多 \(e^{-v}\) 与同一小概率比较。逐项更换即得结论。这里 \(J_a\) 一律使用本次所指背景律。

比较两种抽法。先按 \(Q^\circ\) 取 \((e,Z,V)\)。第二份 \(W\) 从 \(q_{e,Z}\) 独立补出，或只按 \(Q^\circ(W\mid Z)\) 补。第一种相对第二种的倍率是 \(\exp J_a(e,W,Z)\)。第二种积掉 \(e\) 后，正是给 \(Z\) 的独立双份。因 \(K\in[0,1]\)，有
\[
  \Lambda(Q^\circ)\le\Lambda_e(Q^\circ)
      \le e^h\Lambda(Q^\circ)+Q^\circ(J_a>h).
                                                                   \tag{DH29}
\]
先固定 \(h\) 再送大。故 DH28 等价于
\[
         E_{Q^\circ} \lambda(q_{e,Z})\to0
    \quad\Longleftrightarrow\quad
         E_{Q^\circ} d_M(q_{e,Z})\to0\quad(M\text{ 固定}).       \tag{DH30}
\]
这一步也表明为何只用 Jensen 会留下缺口。DH30 对每个首分量同样成立，因为 \(r\) 固定且各量非负。

在 \(P_4\) 上 \(q_{e,Z}\) 可直接按两张完整 \(x\) 片间的真桥取。按 EV20 上方的补弧截谱比较，任一固定 \(\delta>0\)，
\[
  \liminf_*P_4\{d_M(q_{e,Z})<\delta\}
         \ge p_{\rm vis}(4)\ge r/\lim_* Z_4^x .                \tag{DH31}
\]
可对预定有限个同向布局同时取交，采用同一标记。上端反查只要在相同圆上让 \(d_M\) 有正下端的比例严格超过 \(1-p_{\rm vis}(4)\)。不用拟合整个条件联合律，选一个依 \(e,Z\) 的固定维数试空间就能给下估。若另有与物理标记无关的计算需要，下一节给只用普通迹的形式。


## 8　同一只普通圆的核与偶次迹

取长二的普通 \(x\) 核 \(S\)，正对称且正半定，任意共同归一。置
\[
  \eta(e)=E[d_M(q_{e,Z})\mid e],\qquad
  N(e)=S(e)(1-\eta(e)),\qquad
  R_p=\frac{\operatorname{Tr}(N^*N)^p}{\operatorname{Tr} S^{2p}},
  \quad C_p=\frac{\operatorname{Tr}S^{4p}}{(\operatorname{Tr} S^{2p})^2}.
                                                                    \tag{DH32}
\]
\(\eta\) 用本段普通桥即可。允许改为 \(\lambda\)，也可用多个固定小框的最大值，前提是全部严格落在同一开段内。下式的必要性还允许以任意 \(0\le u\le d_M\) 的试值代替 \(d_M\)。
\[
 \boxed{\quad
   \sigma_r(N)/\|S\|_{\rm op}\to1,\quad
   0\le R_p\le1,\quad
   \liminf_*(R_p-rC_p)\ge0,\qquad
   \lim_{p\to\infty}\liminf_* R_p=1 .
 \quad}                                                          \tag{DH33}
\]
特别地，给同一端对时
\[
         \limsup_*\{E_{P_4}[\,2\eta(e)-\eta(e)^2\,]+C_1\}\le1 .
                                                                    \tag{DH34}
\]
左式无需估计 \(r\)。两张普通迹分别是长四、八。甚至只用长四两端联合也能读出 \(C_1\)。两对径片的联合密度为 \(S(e)^2/\operatorname{Tr}S^2\)，逐项取正平方根得 \(K_0=S/\sqrt{\operatorname{Tr}S^2}\)，\(C_1=\operatorname{Tr}K_0^4\)。一般 \(R_p\) 也可用同一个 \(K_0\) 和 \(\eta\) 算。

证明。重述 [WC19、22–27](../physical-windowcut214/README.md) 在这个新插入上的理由。将 \(S\) 暂归首到一，\(0\le N\le S\) 逐点。由 DH30、RN1，各非负单位首列 \(\xi_\nu\) 有
\[
    \langle\xi_\nu,(S-N)\xi_\nu\rangle
       =\langle\xi_\nu,S\xi_\nu\rangle E_{Q^\circ_\nu}\eta\to0.
\]
故 \(\|(I-N)\xi_\nu\|^2\le 2(1-\langle\xi_\nu,N\xi_\nu\rangle)\to0\)，用 \(r\) 个列的近正交得首式。偶次闭迹逐项支配给 \(R_p\le1\)，下界用 \(r\sigma_r(N)^{2p}\) 及 \(\operatorname{Tr} S^{4p}\le\operatorname{Tr} S^{2p}\)。固定 \(p\) 后增大，归首 \(S\) 的首簇下有固定分离，\(\operatorname{Tr} S^2\) 有上界，故余谱对 \(\operatorname{Tr} S^{2p}\) 的贡献趋零。\(p=1\) 直接得到 DH34。无需 \(N\) 自伴。

反过来，若 DH33 末式成立，用闭迹展开，只扣一处损失，
\[
 \langle S-N,S^{2p-1}\rangle_{\rm HS}
       \le (1-R_p)\operatorname{Tr}S^{2p}.                      \tag{DH35}
\]
固定 \(p\) 后增大，\(S^{2p-1}\) 与 \(\sum_{\nu\le r}\xi_\nu\otimes\xi_\nu\) 的 HS 距离趋零，理由同 WC22，余谱由固定分离和二次迹压低。因 \(\|S-N\|_{\rm HS}\le\|S\|_{\rm HS}\) 一致，得 \(E_{Q^\circ}\eta\to0\)。在取真正 \(d_M\) 或 \(\lambda\) 时，由 DH24、29、27 得到 DH28。这是同一内核平均趋零的等价检验，没有从试投影的消失反推原信息逃逸。它与 WC18 拟合**真实条件联合表**的试验所用矩阵不同。

## 9　框内能量最终只涉及每根底口键的一张时间面

固定 \(e,Z\)，还是取 \(q=q_{e,Z}\)，以下所有平均均给这两项。用 DH25 的 \(Q^\#\)，先抽三边 \(v\)，再在框内按镜像条件分布 \(f_v^2\) 抽 \(g\)。给 \(g,v\) 后只补正臂框内的原键。令 \(D_i\) 为底口第 \(i\) 根原横键的三个单位左切向导数，\(\square_i^+\) 为此键向正时间伸出的唯一基本面。定义 \(3|G|\) 维列
\[
 \begin{split}
  T_i(g,v)&=E_{\rm 内}\!\left[\beta D_i\Re U_{\square_i^+}
                                           \mid g,v,Z\right],\\
  \bar T(g)&=E_\#[T(g,V)\mid g],\qquad
  \chi_v(g)=f_v(g)/\sqrt{\mu(g)} .
 \end{split}
\]
对每个 \(v\) 的条件补全都只用**一侧小框**。沿 \(g\) 的底面项是半权，由 \(g,Z\) 完全决定。其它碰底口键的面只剩 \(\square_i^+\)，故
\[
 D_i\log a_v(g)=b_i(g,Z)+T_i(g,v),\qquad
          \nabla\log\chi_v=T-\bar T.                             \tag{DH36}
\]
确实归一 \(a_v\) 的分母不依 \(g\)，而 \(\nabla\log\sqrt\mu\) 恰是 \(\nabla\log f_v\) 在给 \(g\) 后的平均。\(b_i\) 在相减时完全消失。镜像两臂共用同一底口实值。此处 \(\bar T\) 的条件底是 \(Q^\#\)，不能用普通圆给一份 \(v\) 后的预测替换。

### 9.1　只要一个低能谱计数

给 \(e,Z\) 后选任意光滑正定对称矩阵场 \(D(g)\)，可随格改变。它不随实得 \(v\) 另选。在 \(L^2(\mu\,dg)\) 中取非负算子 \(\mathcal L\) 的型与平均能量
\[
 \begin{split}
    \mathcal E(h)&=\int (\nabla h)^\top D\nabla h\,\mu\,dg,\\
    \mathcal W(D)&=E_\# (T-\bar T)^\top D(T-\bar T)
         =\int\mathcal E(\chi_v)q(dv).
 \end{split}                                                      \tag{DH37}
\]
第二行直接由 DH36 和 \(\chi_v^2\mu=f_v^2\)。每格为紧流形上的正权椭圆型，只需逐格正定。写 \(N(R)\) 为含常数的 \([0,R]\) 谱维数，\(H(s)=\operatorname{Tr}e^{-s\mathcal L}\)。则
\[
 \boxed{\quad
  1-\mathcal W(D)/R \le\sqrt{N(R)\lambda(q)},\qquad
  e^{-s\mathcal W(D)}\le\sqrt{H(2s)\lambda(q)}
        \quad (R,s>0).
 \quad}                                                          \tag{DH38}
\]
第一项将所有单位 \(\chi_v\) 投影到同一低谱，再用 DH24。第二项的平均密度算子 \(A=\int \chi_v\otimes\chi_v\,dq\) 由乘 \(\sqrt\mu\) 与 \(\mathcal A_q\mathcal A_q^*\) 酉等价。对谱测度作 Jensen，得 \(e^{-s\mathcal W(D)}\le\operatorname{Tr}(A e^{-s\mathcal L})\)，再用 HS 的 Cauchy 和 \(\operatorname{Tr}A^2\le\lambda(q)\)。因此只要在开段端对、公共底的同一正质量事件上有 \(\mathcal W(D)\le C\) 且某一 \(R>C\) 的 \(N(R)\) 一致有界，即反驳 DH30。热迹条件更换成单窗计数即可。这里的谱是底口的条件扩散谱，未与普通物理转移的谱混同。

### 9.2　用显式搬运免去谱假设

还有一个完全由边界条件积分确定的上端。令 \(\Phi\) 是将底口积 Haar 搬成 \(\mu\,dg\) 的任一光滑微分同胚，记
\[
      D_\Phi(g)=d\Phi_{\Phi^{-1}(g)}(d\Phi_{\Phi^{-1}(g)})^* .
\]
每格均有这样的 \(\Phi\)。例如解积三球的 \(\Delta\phi=1-\mu\)，取零均值。右侧零均值且光滑，按三球积调和展开，在非常数模除以负本征值即可。令 \(\rho_t=1-t+t\mu\)，沿 \(\nabla\phi/\rho_t\) 走时间零至一。因 \(\partial_t\rho_t+\operatorname{div}(\rho_t\nabla\phi/\rho_t)=0\)，光滑流的 Jacobian 恒等式给所求推前。各步只要求每格 \(\mu>0\)，没有给出一致导数上端。

对数代价有精确方向
\[
 \boxed{\quad
      -\log\lambda(q)
        \le I_{Q^\#}(G:V)
        \le \mathcal W(D_\Phi).
 \quad}                                                          \tag{DH39}
\]
左端由 DH25 及 Jensen，\(E_\# e^{-J^\#/2}\ge e^{-I_{Q^\#}/2}\)。右端把 \(\chi_v\circ\Phi\) 放到积 Haar 上，逐 \(v\) 用
\(\operatorname{Ent}(h^2)\le\int|\nabla h|^2\)，最后按 \(q\) 积分。其常数不随边数变。为核对常数，令 \(u_t=e^{t\Delta}h^2,\ l=\log u_t\)，\(h>0,\int h^2=1\)。分部给
\[
 \frac d{dt}\operatorname{Ent}(u_t)=-F(t),\quad
 F(t)=\int u_t|\nabla l|^2,\quad
 F'(t)=-2\int u_t(\|\nabla^2 l\|_{\rm F}^2+2|\nabla l|^2).
\]
最后一式代 \(\partial_t l=\Delta l+|\nabla l|^2\) 后对含梯度平方的项分部，用
\(\Delta|\nabla l|^2/2-\langle\nabla l,\nabla\Delta l\rangle
=\|\nabla^2l\|^2+2|\nabla l|^2\)。该式在各球正规标架交换三阶导数，单位三球的 Ricci 为两倍度量，不同因子的导数可交换。热流在固定紧积球上趋均匀，故熵至多 \(F(0)/4=\int|\nabla h|^2\)。

于是指定支迫使对任何这类可测搬运，任一 \(B<\infty\)，
\[
 \boxed{\quad
 Q^\circ\{\mathcal W(D_\Phi)\le B\}\longrightarrow0,\qquad
 \liminf_*P_4\{\mathcal W(D_\Phi)>B\}\ge p_{\rm vis}(4).
 \quad}                                                         \tag{DH40}
\]
若只想在 \(P_4\) 上检验，均匀取一根底口键 \(i\)，在 \(e,Z\) 的普通端对和底边缘下，按 \(Q^\#\) 再抽三边、底口，取三维块
\[
    \left[(d\Phi_{\Phi^{-1}(g)})^*(T(g,v)-\bar T(g))\right]_i.
\]
该块平方平均的 \(O(k^{-3})\) 上端已足够，因它乘 \(|G|\) 恰为 \(E_{P_4}\mathcal W(D_\Phi)\)。若直接有 \(\mu\,dg\) 对原梯度的对数 Sobolev 常数 \(C_\mu\)，同理可用 \(C_\mu\mathcal W(I)\) 代替。DH40 将物理问题留在框内单时间面力的变化和真实边界选出的底口分布上。\(d\Phi\) 可能很大且混合许多位置，不能将其删掉。未经此搬运的 \(\mathcal W(I)\) 有无上端，以及 \(\mu\) 的统一常数，均未证明。


## 10　直接在原圆上给出单臂的能量上界

这一节可独立使用。仍取 WC4 的 \(M_0\)。**只给 \(Z\)**，不固定两张竖片，也不把两臂边界设成相等。以下各量逐 \(Z=z_0\) 计算。\(p_v(g)=p(g\mid V=v,z_0)\)，\(\pi(g)=p(g\mid z_0)\) 均为带真实回程的原圆后验。令
\[
   F_v=\nabla_g\log a_v=b(g,z_0)+T(g,v),\qquad
   J= \log(p_v(g)/\pi(g)),\qquad I_{z_0}=E[J\mid z_0] .
\]
\(T\) 是 DH36 的一层时间面力的**正臂小框内预测**。现在对 \(g,v\) 的平均全用原圆。事前给一份底口试密度 \(\nu>0\)，光滑归一，和一份光滑正定度量矩阵 \(D(g)\)。允许依 \(z_0\) 选取，不可再按本次私有 \(v\) 另选。写
\[
 \begin{split}
   U_v(g)&=F_v(g)-\tfrac12\nabla\log\nu(g),\\
   \mathcal V_\nu(D)&=E_P[\,|U_V(G)|_D^2\mid z_0\,],\qquad
   |u|_D^2=u^\top D u,\\
   \mathcal F_\nu(D)&=\frac14 E_P\!\left[
          \left|\nabla_g\log\frac{p_V(G)}{\nu(G)}\right|_D^2
                                  \,\middle|\,z_0\right].
 \end{split}
\]

### 10.1　两臂条件平均给出双向常数

给 \(z_0,g\)，令 \(\mathcal K_g u(v)=E_P[u(W)\mid g,v,z_0]\) 是从正臂三边到负臂镜像三边的条件算子。由 DH20，在这次给的 \(g\) 下仍有给 \(e\) 后两臂独立同律。因此 \(\mathcal K_g\) 在 \(L^2(P_{V\mid g,z_0})\) 自伴、正半定、保常数且范数至多一。这里使用了 \(g\) 位于反射面，未在给任意三边后另假定反射正性。微分 DH20 的真实边缘，由两臂各出一份导数，
\[
   \nabla_g\log(p_v/\nu)=(1+\mathcal K_g) U_v,\qquad
   \boxed{\quad \tfrac14\mathcal V_\nu(D)\le
             \mathcal F_\nu(D)\le\mathcal V_\nu(D).\quad}         \tag{DH41}
\]
\(D(g)\) 给 \(g\) 后固定，可先作用其平方根。具体地，交叉项
\(E_P\langle U_V,U_W\rangle_D\) 是给 \(g,e,z_0\) 后条件均值的平均模方。故展开平方有下界。上界由条件投影压缩。保留两臂的真实读数时还能扣回
\[
 \mathcal V_\nu(D)-\mathcal F_\nu(D)
   =\tfrac14 E_P\!\left[
      |F_V-F_W|_D^2+|F_W-\mathcal K_g F(V)|_D^2\mid z_0\right].
                                                                  \tag{DH42}
\]
确实记 \(A=E|U_V|_D^2,\ B=E\langle U_V,U_W\rangle_D,\ C=E|\mathcal K_g U(V)|_D^2\)，四倍左边是 \(3A-2B-C=(2A-2B)+(A-C)\)。只算一臂时保留 DH41。这里正的下端只针对得分费用。

### 10.2　只补小框，参考边界任选

若 \(\operatorname{Ent}_\nu(h^2)\le C_\nu\int|\nabla h|_D^2\nu\,dg\)，按 \(q\) 平均 \(h=\sqrt{p_v/\nu}\) 的不等式，左侧恰为真互信息加参考代价。因此有限格上
\[
    \boxed{\quad I_{z_0}+D_{\rm KL}(\pi\Vert\nu)
           \le C_\nu\mathcal F_\nu(D)\le C_\nu\mathcal V_\nu(D).\quad}
                                                                  \tag{DH43}
\]
特别任给 \(v_*=v_*(z_0)\)，取 \(\nu=f_{v_*}^2\)，则 \(U_v=T(g,v)-T(g,v_*)\)。选 §9.2 的任一搬运 \(\Phi\) 将积 Haar 送到这份参考密度，故 \(C_\nu=1,\ D=D_\Phi\)。得到以**普通真圆**为平均底的单臂上端
\[
 \boxed{\quad
      E_P M_0\ \le\
      E_P\left|(d\Phi_{\Phi^{-1}(G)})^*
               [\,T(G,V)-T(G,v_*)\,]\right|^2 .
 \quad}                                                          \tag{DH44}
\]
这份上端不用 \(W\)、未知 \(e\)、\(p_v\)、\(\pi\) 或三边的条件分布表。实际只抽一次普通圆上的 \(Z,G,V\)，在同一个小框用 \(V\) 和预选的 \(v_*\) 各算一次正臂预测，底口一律取真值。两份预测可用各自两份独立内场补全的交叉内积无偏计算平方，补全后的平方本身会多出方差。这里没有先在 \(Q^\#\) 下生成 \(G\)。参考边界例如可用固定单位元，或先由 \(Z\) 选取较适配的数表。若求点规协变，可在固定树规和一般位置的横面标架下选取再搬回。固定非协变数表仍是合法不等式，但平均可能很粗。

令 \(i\) 独立均匀取底口原横键。任何一个固定小框、任何这样的试表，使 DH44 右侧对应三维块模方的真平均为 \(O(k^{-3})\) 即足反驳 DH3 的物理输入。若能用 \(D=I\) 和具体 \(C_\nu\)，也可只验原坐标的单根时间面预测差乘这个常数。DH43 还允许取 \(\nu=\pi\)，此时 \(U_v=T(g,v)-E_P[T(g,V)\mid g,z_0]\)，无参考代价。用任意依 \(g,z_0\) 的试预测取代此条件均值只会增大上端，但度量仍须按所选 \(\pi\) 核验。对 \(M_1\) 直接有 \(E M_1\le E M_0\)，未把已给单侧顶边后的算子也当成正半定。

### 10.3　不要求对数 Sobolev 上端，甚至只需按底边缘控制上尾

在给 \(z_0\) 后取 \(\nu,D\) 如前，令 \(\mathcal L_{\nu,D}\) 的型为
\(\int|\nabla h|_D^2\nu\,dg\)。写 \(N_{\nu,D}(R)\) 为其 \([0,R]\) 谱维数。对任何 \(R>0\)、正整数 \(M\)，任意 \(d>0\)，有
\[
 \boxed{\quad
   P(J>d)\le
     E_Z\!\left[
       1_{\{N_{\nu,D}(R)>M\}}
       +1_{\{N_{\nu,D}(R)\le M\}}\min(1,\mathcal V_\nu(D)/R)
        \right]+2\sqrt M e^{-d/2}+M e^{-d}.
   \quad}                                                        \tag{DH45}
\]
证明。逐 \(z_0\) 取任一 \(L^2(\nu\,dg)\) 下秩至多 \(M\) 的正交投影 \(\Pi\)，令 \(h_v=\sqrt{p_v/\nu}\)。有
\[
 \left(\int\|\Pi h_v\|_2^2 dq\right)^{1/2}
           \le \sqrt{P(J\le d\mid z_0)}+\sqrt M e^{-d/2}.       \tag{DH46}
\]
对低分部分只用投影压缩。高分部分取一根单位试列 \(\psi\)，Cauchy 给
\[
  \left|\int\psi h_v 1_{\{J>d\}}\nu\,dg\right|^2
     \le\int|\psi|^2 1_{\{J>d\}}\nu\,dg
\]
因 \(\|h_v\|_2=1\)。再按 \(q\) 积分，用 DH23 之后的逐 \(g\) 尾界。按正交基相加后取平方根即得。现在用低谱投影，亏损至多 \(\mathcal F_\nu(D)/R\)，再用 DH41。维数超限时付一，余下对 DH46 右侧平方展开且 \(P(J\le d\mid z_0)\le1\)，得 DH45。

因此只需在一处固定小框找一套试表，使 \(\mathcal V_\nu(D)\) 在 \(Z\) 的真实边缘下上尾紧，且每个固定 \(R\) 的 \(N_{\nu,D}(R)\) 也上尾紧，即排此支。依次固定 \(R\)、\(M\)、\(d\)，星限后按 \(d,M,R\) 放宽即可。无需 \(\mathcal V_\nu(D)\) 的期望有界。甚至某一个 \(R,M\) 使方括号均值的星上极限严格小于 \(p_{\rm vis}(4)\) 即够。

**以纯条件积分保证谱数。** 给定 \(\nu\) 的搬运 \(\Phi\)，将 \(D_\Phi\) 换为 \(d\Phi\,\operatorname{diag}(\alpha_i I_3)(d\Phi)^*\)，其中 \(\alpha_i>0\) 按底口位置任意编号的固定发散数列。换元后型为 Haar 积上的 \(\sum_i\alpha_i|\nabla_i h|^2\)。单三球本征值 \(j(j+2)\) 及重数 \((j+1)^2\) 见 [EV30](../physical-reflect209/README.md)。固定 \(R\) 时只有有限多个 \(3\alpha_i\le R\)，每个也只有有限多个可用模式，故 \(N_{\nu,D}(R)\) 一致有界。这里任意慢的固定发散都够。费用中限于同一编号使用同一组 \(\alpha_i\)。若只要无权的上尾紧，给定 \(Z\) 先用 DH43 的 \(C_\nu=1,D_\Phi\)，再用 \(P(J>d\mid Z)\le\min(1,(I_Z+1)/d)\) 即够。

这些是真实原作用上的有限格上端。要用来排支，仍须对某个预选边界控制单臂力差与搬运的乘积，或同时控制未搬运的力差和一个条件扩散谱窗。仅凭裸力模至多 \(\beta\)，无法抵消底口 \(k^3\) 个位置。

## 11　用同一普通圆的两臂，只补框内，最优费用最多增加一倍

以下还给出一个不使用条件扩散常数、谱窗或搬运的上端。\(G,Z\) 也可在本节同时改成 \(G^+,Z^-\)。两臂三边是同一原圆中的 \(V,W\)，镜像对齐，**不在给 \(Z\) 后独立重抽**。写 \(J_V=i(G:V\mid Z),\ J_W=i(G:W\mid Z)\)，\(J_{VW}=i(G:V,W\mid Z)\)。

### 11.1　逐个公共底成立的倍数及指数

有限格逐个 \(Z\) 有
\[
 \boxed{\quad
   E[e^{(J_{VW}-J_V-J_W)/2}\mid Z]\le1,\qquad
   I_Z(G:V)\le I_Z(G:V,W)\le2 I_Z(G:V).
 \quad}                                                          \tag{DH47}
\]
均值结论也可直接由 EH7b 得到。给 \(G,e,Z\) 两臂独立，给 \(V,W,Z\) 则 \(G,e\) 独立。因此 \(I_Z(G:V,W)=I_Z(G:e)+2 I_Z(G:V\mid e)-I_Z(V:W\mid e)\)，再用 \(I_Z(G:e\mid V)\le I_Z(G:e)/2\)。下面的指数更强。

固定 \(Z\)，将 DH20 的外部写为 \(B(v,e)=b_v(e)\)，\(H=BB^*\)，两臂的公共边缘记为 \(q(v)\)。给 \(G=g\) 后的联合 \(R_g\) 和边缘 \(q_g\) 是
\[
 \begin{split}
  c_g(v)&=a_v(g)/\sqrt{\pi(g)},\qquad
  R_g(v,w)=c_g(v)H(v,w)c_g(w),\qquad q_g(v)=c_g(v)(Hc_g)(v).
 \end{split}
\]
\(R=\int R_g\pi(g)dg\)。选正连续函数 \(u\) 满足
\[
                    u(v)(Hu)(v)=q(v).                         \tag{DH48}
\]
**有限格存在性。** 所有底为紧空间的概率 Haar，\(q,H\) 正连续。取本格 \(0<m\le H\le M\)。在连续函数模常数空间，以振幅 \(\max f-\min f\) 为范数。令 \(F(f)=\log q-\log H(e^f)\)。在连线求导，得到对 \(e^f\) 倾斜的行概率的负平均。每一行都至少含同一份 \(m/M\) 倍的 \(e^f/\int e^f\)。因此 \(F\) 在这个完备商空间的收缩系数至多 \(1-m/M\)。取不动类，再用 \(F(f+C)=F(f)-C\) 选常数使实函数相等，指数化即得 DH48。没有要求收缩系数沿格一致。反查的抽样也不需要求 \(u\)。

置 \(R_*(v,w)=u(v)H(v,w)u(w)\)，它是概率密度。写 \(d=B^*u,\ d_g=B^*c_g\)，两者在 \(de\) 上二范均为一。令 \(L_g(v)=(Hu)(v)/(Hc_g)(v)\)。在给 \(g\) 的真实联合下，\(e\) 边缘为 \(d_g^2\)，给 \(g,v\) 的 \(e\) 密度是 \(B(v,e)d_g(e)/(Hc_g)(v)\)。故
\[
 L_g(v)=E[d(e)/d_g(e)\mid g,v,Z],\qquad
 E[L_g(V)L_g(W)\mid g,Z]\le E[L_g(V)^2\mid g,Z]\le1.
\]
第一项用对称和 Cauchy，末项用条件 Jensen。直接消去各密度得
\[
       \exp(J_{VW}-J_V-J_W)=\frac{R_*(V,W)}{R(V,W)}\,L_G(V)L_G(W).
                                                                    \tag{DH49}
\]
取平方根再用 Cauchy 即 DH47。特别
\[
 \begin{split}
   P(J_{VW}>2d+2s)&\le 2P(J_V>d)+e^{-s},\\
   P(J_V>d+s)&\le P(J_{VW}>d)+e^{-s}.
 \end{split}                                                       \tag{DH50}
\]
第二式只用真链式的负尾。故在本几何两臂上尾紧与单臂上尾紧等价。共同二倍数用于均值，并不把越线概率乘二当成等式。

**指数 \(1/2\) 对这些条件核已最优。** 取三值 \(g,v,w\)，两值 \(e\)，未归一的单臂因子为
\[
   (a_v(g))_{g,v}=\begin{pmatrix}
    1&x^4&x^4\\ x^4&1&x^4\\ x&x&1
    \end{pmatrix},\qquad
   B=\begin{pmatrix}1&x^4\\1&x^4\\x^4&1\end{pmatrix}\quad(0<x<1).
\]
整表按 DH20 归一。事件 \(g=3,v=1,w=2\) 的概率等价于 \(x^2/3\)，该处 \(e^{J_{VW}-J_V-J_W}\sim1/(12x^4)\)。因为三行总质量各趋一，第一二列的总边缘各趋 \(1/3\)，第三行这两列的条件边缘各等价于 \(2x^2\)，同一列对的联合主要来自第三行。故大于 \(1/2\) 的指数连一致有界也做不到。这个对照只涉及严格正的反射表。

### 11.2　只用两份框内补全的精确变分式

给 \(Z,V,W\)，\(G\) 后验在小框内就是
\[
       \mu_{vw}(g)=a_v(g)a_w(g)\Big/\int a_v(g')a_w(g')\,dg'.    \tag{DH51}
\]
分母里不出现任何整片或长管。三边来自真实两臂，不能改用 \(v=w\) 或独立的 \(q\otimes q\)。任取只依公共资料的底口试密度 \(\nu_Z\)，真圆有
\[
 E J_V\ \le\ E_P D_{\rm KL}(\mu_{VW}\Vert\nu_Z)
       = E J_{VW}+E_Z D_{\rm KL}(\pi\Vert\nu_Z).                \tag{DH52}
\]
故任一这样的试值有界即够，最优值与单臂在二倍以内。另有逐点上端
\[
 P(J_V>d+2s)\le
    P\!\left(\log\frac{\mu_{VW}(G)}{\nu_Z(G)}>d\right)+2e^{-s}.
                                                                    \tag{DH53}
\]
这是因为 \(J_{VW}-J_V\) 有真负尾，而 \(E[\nu_Z(G)/\pi(G)\mid Z]=1\)。后式只需试比值在真输入上的上尾紧。

若希望只算四维预测，用 DH16，既可用 \(G,Z\) 的原读法，也可用 \(G^+,Z^-\) 的无路键条件版本，以下统一记 \(A_G,\mathcal B\)。设
\[
   P_i^{\rm in}=E[B_i\mid \mathcal B,V,W],\quad
   \mathcal D(r)=\frac{A_G}{2}\, E\left|P_i^{\rm in}-r(\mathcal B)\right|^2 .
\]
给 \(V,W\) 后，全部预测可在 DH51 小框内加同一份带噪似然计算。具体将所用的 \(m_i\) 在预测中换回 \(X_i\)，再按框内后验平均，减掉 DH10 已知中心并除以 \(\sqrt{w_i}\)。试预测 \(r\) 任取，只依位置、公共底及本次一侧完整带噪读数。它也可以只在另一个预选双臂边界计算。由平方损失下的条件投影，
\[
 \boxed{\quad
 E J_V\le\inf_r\mathcal D(r)=E J_{VW}\le2 E J_V,\qquad
 \mathcal D(r)-E J_{VW}=\frac{A_G}{2}
       E|E[B_i\mid\mathcal B]-r(\mathcal B)|^2 .
 \quad}                                                          \tag{DH54}
\]
这是无前缀、只补框内、无需预知 \(p_{\rm vis}\) 的正平方充分检验。对任一试预测，括号内的原平方平均若为 \(O(k^{-3})\) 即够。计算最优预测仍可能需要框外积分。给一份可控的试预测不需要这些积分。平均按普通圆，试预测不得另看真实边界。若用 \(G^+\)，DH13 保证单臂信息是原目标加超多项式小量。

**高精度余段也受同一倍数控制。** 任给固定 \(s_0\ge0\)，把 DH16 中 \(s<s_0\) 的部分去掉，保留原 \(A_G\) 和原取样密度，余段恰为 \(I(G:D_0\mid Z,Y_G(s_0))\)。从零到 \(s_0\) 的原积分正是 \(I(Y_G(s_0):D_0\mid Z)\)。给 \(Y_G(s_0)\) 后只改变 \(g\) 的权，DH20 的两个 \(a_v(g)\) 各乘本次似然的平方根，条件外核仍相同。故 DH47 对余段仍成立，DH54 也可同时限于同一余段。没有据此断言每个信噪比处的导数逐点有二倍界。


## 12　只给每根原键自己的噪声，六钉、无前缀、没有对数总倍率

这一节同时保留 [NP37–39](../physical-nearpair215/README.md) 的逐键局部观测和 DH1 的线性总预算。关键是低精度时沿同一列用**其它带噪读数**估计信号方向，观测中心对条件协方差完全消掉。这个版本还能逐位置切壳。先用 DH1 的 \(G,D',Z'\) 也可以，此时各直路键早已给定，下面有关纵向观测的项全部为空。

### 12.1　两侧各自独立的一条观测路径

为不公开直路键，主式用 DH13 的 \(G^+,D^+,Z^-\)，记为 \(A,B,Z_0\)。本节所有活动位置均为**原键**。在每侧把横键记为 \(U\)，纵向直路或折路键记为 \(P_E\)，\(E=A,B\)。取 \(b=1+\beta\)，每处独立四维标准高斯，整侧同用一个 \(s\)，另一侧同用另一个 \(t\)。观测为
\[
 \lambda_i(s)=s+b\,1_{\{i\in P_E\}},\qquad
    Y_i(s)=\sqrt{\lambda_i(s)}U_i+N_i,\qquad
  \mathcal L_{s,t}=(Z_0,Y_A(s),Y_B(t)).                          \tag{DH55}
\]
折路沿负向时将相应路键取逆，整个坐标和噪声可一起作正交变换。这里给定 \(s,t\) 后每个似然只读一根原键。原裸场的所有时间键仍在。

按 DH7 证明，观察精度对 \(s\) 的导数仍逐根是一。记 \(Y_{E,0}=Y_E(0)\)，有
\[
\begin{split}
 I(A:B\mid Z_0)
   &=\epsilon_0+\tfrac12\sum_{i\in A,j\in B}\int_0^\infty\!\!\int_0^\infty
      E\|\operatorname{Cov}(U_i,U_j\mid\mathcal L_{s,t})\|_{\rm F}^2\,dt\,ds,\\
 \epsilon_0&=I(Y_{A,0}:B\mid Z_0)+I(A:Y_{B,0}\mid Z_0)
                    -I(Y_{A,0}:Y_{B,0}\mid Z_0),\\
 0\le\epsilon_0&\le I(P_A:B\mid Z_0)+I(A:P_B\mid Z_0)=o_*(k^{-C})
                      \qquad(C>0\text{ 固定}).
\end{split}                                                       \tag{DH56}
\]
精度不同的坐标可逐个求偏导后再沿共同路径相加，另一侧同理，有限和给所有边对。积分只从本路径的零端开始，必须补上这三项。零端横键观测为纯噪声。对 \(P_A\) 用 DH13，对 \(P_B\) 用 NS60 同一个正宽直段，即使给整份 \(A\) 也未给本侧内部横键和点规。内点规纤维的两个端点保持固定。两条比较都可得任意幂的余量。只剩已给路键的横键版，\(\epsilon_0=0\) 精确。

### 12.2　低精度的一列均值

对任一侧任一原键，用 DH8 的三球核
\(m_i=M(h_i+\sqrt{\lambda_i}Y_i)\)，这里 \(h_i\) **只含本根六钉**。跨两带无共面，故 DH8 的条件协方差等式仍成立。记 \(\rho_i=\sqrt{\lambda_i}|Y_i|\)，取正权
\[
 w_i(s)=
 \begin{cases}
   b^{-1/3}s^{-2/3},&0<s\le b,\\
   s^{-1},&b<s<24b,\\
   b/s^2,&s\ge24b,\quad \rho_i\ge\lambda_i/2,\\
   1,&s\ge24b,\quad \rho_i<\lambda_i/2 .
 \end{cases}                                                     \tag{DH57}
\]
令 \(C_i\) 为下列已知中心，\(L_i^{\rm obs}=(m_i-C_i)/\sqrt{w_i(s)}\)。在后面三行分别取 \(C_i=Y_i/\sqrt{\lambda_i},Y_i/|Y_i|,0\)。首行按键的方向和精度分开。

* 纵向路键取 \(C_i=Y_i/\sqrt{\lambda_i}\)。有 \(1/\lambda_i\le1/b\le w_i\)。若横键且 \(s\le b^{-1/2}\)，取 \(C_i=0\)，此时 \(w_i\ge1\)。
* 其它横键取 \(h=\lceil(b/s)^{1/3}\rceil\)。从本层向上一截面的方向，在同一横地址、同向横边的列上取前 \(h\) 层。若这几层包含已给零层，用**仅这一层**已给真横键。否则用这 \(h\) 层各自的 \(Y_r/\sqrt s\)。把所取值沿列上两条纵向路搬到本层两端的标架，取算术平均作 \(C_i\)。若真实路键未给，每一步都用 \(\widehat P_j=Y_j/|Y_j|\)。只用本次已有读数，不另增观测。

这一平均的半径不超过 \(\lceil\sqrt b\rceil\) 格，作用只在已知中心上。确有绝对常数 \(c,C>0\)
\[
  \sup_{i,s} E\exp(c|L_i^{\rm obs}|^2)\le C .                   \tag{DH58}
\]
高端用 DH9（取 \(L=1\)，将该处的 \(s\) 换为 \(\lambda_i\ge s\)）和 DH6 的原键力界。中段和低段的纵向键用条件 Jensen 直接落到标准噪声。

证明余下的横键端。先把每个过去横键的噪声拿掉。若两列运输用真路，搬运后的真横键与本层的差模至多沿途 \(h\) 个基本面弦长之和。把某一步换成 \(\widehat P_j\) 时，单位四元数的等距性给额外误差至多
\[
       |\widehat P_j-P_j|\le 2|N_j|/\sqrt{\lambda_j}
                               \le 2|N_j|/\sqrt b .
\]
故这部分总误差至多 \(h\) 个面弦长及两列各 \(h\) 个路键误差之和。以 \(h/\sqrt b\) 为尺度，按 NO2 单面、标准高斯和凸性得一致平方指数矩，不要求不同误差独立。再放回横键噪声。给真场和所有纵向噪声后，这 \(h\) 份独立高斯只各作一次固定正交变换，平均的协方差恰为 \(I_4/(s h)\)。提前取零层时该项为零。两笔尺度满足
\[
       h^2/b\le4 b^{-1/3}s^{-2/3},\qquad
       1/(s h)\le b^{-1/3}s^{-2/3}.                             \tag{DH59}
\]
合并两项，对 \(U_i-C_i\) 已得结论，再用条件 Jensen 换成 \(m_i-C_i\)。这里在原场上的面矩是无条件矩。不能在给任意已观测真边后逐边声称同样的界。

### 12.3　无对数的六钉等式

按 DH11 的规则取位置、参数，并只在末两行按半径调整所选位置的观测密度。记
\[
 D_i=\int_0^\infty E[w_i(s)\mid\text{原场}]\,ds
    =3+\log24+\tfrac1{24}
      +\int_{24b}^\infty (1-b/s^2)\,r(\lambda_i(s))\,ds,\qquad
 D_E=\sum_{i\in E}D_i .
\]
因 \(r(\lambda)\le e^{-\lambda/8}\)，有 \(6<D_i<7\)。半径修正条件于原场只依给定的精度，故原场底未变，给噪声后的后验也未变。记 \(\mathcal L=(i,j,s,t,\mathcal L_{s,t})\)。于是
\[
 \boxed{\quad
 I(A:B\mid Z_0)=\epsilon_0+
    \frac{D_A D_B}{2}
       E\|\operatorname{Cov}(L_i^{\rm obs},L_j^{\rm obs}\mid\mathcal L)\|_{\rm F}^2 .
 \quad}                                                          \tag{DH60}
\]
位置平均为真噪声和真场平均。**算协方差时，连过去邻层的中心都不必算**，可以把 \(L_i^{\rm obs}\) 换成 \(m_i/\sqrt{w_i}\)。DH58 的矩界只对居中版本说。给定观测后两项只需原键六钉，不需要 DH4 的长列导数。每一份后验仍给两侧全部噪声，不能条件于一对单独的噪声就使用 DH60。原史指定支迫使 \(k^6\) 乘右侧的协方差平方均值趋正无穷。

若希望两份读数全用通常高斯抽法，可如 §3.3 让高端小半径也取 \(b/s^2\) 并只要一致的线性指数矩。此时 \(D_i=3+\log24+1/24\) 相同，均匀抽位置，参数 \(u=s/b\) 的概率密度与格距完全无关，正比于
\(u^{-2/3}1_{0<u\le1}+u^{-1}1_{1<u<24}+u^{-2}1_{u\ge24}\)。
协方差等式仍是 DH60。

### 12.4　逐位置的正距盒壳

只做底口 \(A=G^+\) 这边，给公共 \(Z_0=Z^-\)，对手为 \(V\)。单侧版 DH56 的零端为 \(\epsilon_A=I(Y_{A,0}:V\mid Z_0)=o_*(k^{-C})\)。以 \(i\) 为中心，按 [SH8–9](../physical-shellcost215/README.md) 取格半径 \(R\asymp k\) 的正距盒，远离 \(V\)，壳 \(H_i\) 包含全部分隔边。记 \(\mathcal B_i\) 为位置、参数、盒内的公共资料和本侧噪声读数，壳上的读数也可保留。充分细时六钉和 DH59 的中心资料全在盒内，因为 \(\sqrt b=o(k)\)。逐键似然只读本键，给壳后外部的观测与对手不再影响内部。真条件投影先添壳再减掉外部资料，得到
\[
 \boxed{\quad
 E M_0\le I(A:V\mid Z_0)\le \epsilon_A+
      \frac{D_A}2 E\left|
           E[L_i^{\rm obs}\mid\mathcal B_i,H_i]
                -E[L_i^{\rm obs}\mid\mathcal B_i]\right|^2 .
 \quad}                                                          \tag{DH61}
\]
这个版本无放大的高斯消项、无逐键真前缀、无固定的穿口纵向原值，允许真正逐位置小壳，精度路径的总价格没有 \(\log b\)。中心仍可在相减前消去。配合 DH54 时在同一真圆取两臂，逐位置仍用 DH55 的标量精度，需另补相应的零端信息。\(P_A\) 与 \(V,W\) 这两组的路积比较也成立，因为两组三边都不碰穿口内部点规。


## 13　正表对照、小框限序和核算范围

### 13.1　相同三边的镜像拼接只有一个方向

在 DH20 用计数底，外核 \(b_v(e)=1\)，\(e\) 只有一值。三边有 \(n=m^4\) 个值，底口有 \(0,1,\ldots,n\)。置 \(a=m^{-1},\ \delta=n^{-3}\)，列 \(v\) 的开积分在零行为 \(a\)，在第 \(v\) 行为一，其余均为 \(\delta\)。记 \(d=1+(n-1)\delta\)。三边均匀，直接求和得
\[
  P(G=0)=\frac{na^2}{na^2+d^2}\ \to1,\qquad
  \lambda(q)=\frac{a^2+d^2/n}{a^2+1+(n-1)\delta^2}\ \to0 .
\]
给 \(G=0\) 时 \(V\) 均匀且 \(J=0\)。所以原分数依概率趋零，原平均也至多 \((1-P(G=0))\log n\to0\)。由 DH25，镜像两边给同一份 \(v\) 的试律分数反而全质量逃逸。这个例子正好区分 DH30 的谱障碍和 DH47 的真实同圆比较。前者消失不能推出原分数发散，后者保留两臂的实际配对。两者都可直接给原问题的**反查方向**。

### 13.2　五条路径的使用范围

| 要算的量 | 已给与观测 | 可用的反向上端 |
|---|---|---|
| DH62–68 | 给同一公共底独立双抽真实单臂，交换三边 | 交比对数上尾紧，或普通短圆上违反 DH68 与相应的 DH34 |
| DH60、61 | 两侧原键各自独立加噪，纵向起始精度 \(b\)。单侧可切正距盒壳 | 两处六钉的条件协方差平方 \(O(k^{-6})\)，或壳上单根预测差平方 \(O(k^{-3})\) |
| DH47、51–54 | 一只普通圆的实际两臂。可用 DH4 的整列环量或 DH55 的原键观测 | 任一不看真实三边的预测达到单位置 \(O(k^{-3})\)，或相对一个试律的真对数比上尾紧 |
| DH41–45 | 普通圆的一臂，给实得底口。向框内读一层 | 一个参考边界的力差与搬运代价有界，或一个条件谱窗通过 DH45 |
| DH21–34 | 给公共底后独立抽两次三边，开积分先逐列归一 | 真实开段上正质量的固定维投影，或长四圆上违反 DH31、34 |

第二行采用两组同时观测。给参数和所有读数后，实际协方差仍是对**同一个**原后验求的。由 [NS63](../physical-spine214/README.md) 和 [NP25](../physical-nearpair215/README.md) 可逐项核对导数系数。与 [SH20–25](../physical-shellcost215/README.md) 的只读内面高斯分隔相接时，要注意后者在精度一已经分隔正臂，DH55 用原键独立观测，只有无穷精度才恢复整个私表。DH55 的低端校准沿一列共用已观测的纵向噪声，预付纵向信息只在路内点规自由时成立。[EG §7、9](../physical-edgefree215/README.md) 显示把沿途真直键钉到壳面、在带上直接读非紧原势，都可能引入额外费用。没有用非紧线性模型的路径结论为原紧群付费。

**物理反查。** 对紧致 \(U(1)\)，独立噪声、两臂比较在相应假设下也可写，单球的分部常数和点规维数需重算，平坦角、绕数与磁通不能删。三色非紧 Maxwell 需保留每色两个横振子。控制非零纵向第一波时
\(4\sinh^2(a_{\rm lat}E/2)=4\sin^2(\pi a_{\rm lat}/x)\)。
等比例 \(x=Y\) 同增、格距相对边长趋零时 \(YE\to2\pi\)，固定 \(Y,Z\) 先细化再放长 \(x\) 则 \(YE\to0\)。给边界后的条件扩散谱与这个物理谱要分别核验。共形窗口可以有固定形状的有限热迹。Banks–Zaks 或热边界 \(\mathcal N=4\) 的物质场、反周期边界、平坦方向及换轴假设均需另查。固定临界厚度的 Ising 型布局在增层时 \(Z_c/u_m\to0\)，不能当成固定正宽提取。若只有裸格平方质量 \(O(\beta^{-1})\)，换到物理单位还要乘 \(a_{\rm lat}^{-2}\)，正距后验上端或指定相正隙均没有由此给出。即使反查通过也只处理本次合取，尚有其它压力与消失分支。

## 14　两份真实单臂交换边界，只算四个小框开积分

本节与 §6 的镜像列试律有一处实质区别。这里**两份底口也从原圆抽出**，保留每一份底口和三边的实际配对。检验在普通圆上能双向刻画原分数的全质量逃逸，还给原分数的上尾和均值上端。合用 §7 的换底步骤时只需有界的观测量。

### 14.1　交换一份三边

逐个 \(Z\) 按原条件律独立抽 \((G,V)\)、\((G',V')\)。只看正臂，不取负臂的读数。定义
\[
 \Delta=\log\frac{a_V(G)a_{V'}(G')}{a_V(G')a_{V'}(G)},\qquad
 X=e^{-\Delta/2},\qquad J=i(G:V\mid Z).                           \tag{DH62}
\]
四项全用同一小框正臂开积分。任意仅依底口或仅依三边的正归一因子都消掉，包括切片所有磁面项。给 \(Z\) 后，下列估计只需 DH20 的条件核形状。
\[
 \boxed{\quad
   E[X^2\mid Z]\le1,\qquad E[e^{J/2-\Delta}\mid Z]\le1,\qquad
   P(J>2d+2s\mid Z)\le P(\Delta>d\mid Z)+e^{-s} .
 \quad}                                                         \tag{DH63}
\]
末式对 \(s>0\) 成立。故只要在一处普通短圆的固定几何上给此交比对数的上尾紧性，即可排除指定支。不必求后验归一表。实际抽两份仍须给相同的公共底。

**证明。** 沿 §11.1 的 \(c_g,d_g,H=BB^*,q_g,q,\pi\)。给 \(G=g,G'=h\) 后，\(V,V'\) 分别按 \(q_g,q_h\) 独立。记
\[
   \rho(g,h)=\int q_g(v)\frac{c_h(v)}{c_g(v)}\,dv
        =\langle d_g,d_h\rangle\in[0,1].
\]
因 \(\exp(-\Delta)=c_h(V)c_g(V')/[c_g(V)c_h(V')]\)，其条件均值恰为 \(\rho(g,h)^2\)。第二项先积 \(V'\)，只出一个 \(\rho\le1\)。余因子恰为 \(\sqrt{A\,D}\)，其中
\[
 A=\frac{q_h(V)}{q(V)},\qquad
 D=\frac{q_g(V)}{q_h(V)}\frac{c_h(V)^2}{c_g(V)^2}.
\]
给 \(Z\)，\(h\) 与 \(V\) 独立，故 \(EA=1\)。给 \(g,h,Z\)，
\[
 E D=\int q_h(v)\left(\frac{(Hc_g)(v)}{(Hc_h)(v)}\right)^2\,dv
       \ \le\ \int d_h(e)^2 \left(\frac{d_g(e)}{d_h(e)}\right)^2 de=1 .
\]
这是因为括号内的比是按底口 \(h\) 的原圆、再给 \(v\) 后 \(d_g/d_h\) 的条件期望。Cauchy 即得 DH63。没有用 DH48 的缩放表。

系数 \(1/2\) 已尖锐。取 \(g,v,e\) 都有 \(n\) 值，\(a_v(g)=\sqrt n\) 在 \(v=g\)，其它处为一，\(B(v,e)=1\) 在 \(v=e\)，其它处为 \(n^{-4}\)。对称性给 \(\pi,q\) 均匀。\(H\) 对角项为 \(1+O(n^{-7})\)，非对角项为 \(O(n^{-4})\)，所以 \(q_g(g)\to1/2\)。在 \(g\ne h,\ V=g,\ V'\notin\{g,h\}\) 上，\(J=\log n+O(1)\)，\(\Delta=\frac12\log n\)，整事件概率趋 \(1/4\)。故 \(E\exp(\alpha J-\Delta)\) 对任意 \(\alpha>1/2\) 不再统一有界。这只说明条件正核类的常数。

### 14.2　平均值和一张力积分

将 DH51 后验记为 \(\mu_{VW}\)。以负臂参与证明，记该处正负臂真边缘为 \(R\)。有精确平均式
\[
 \boxed{\quad
 E[\Delta\mid Z]
    = I_Z(G:V,W)+E_R D_{\rm KL}(\pi\Vert\mu_{VW})
    \ge I_Z(G:V).
 \quad}                                                          \tag{DH64}
\]
事实上 \(I_Z(G:V,W)=E_R D_{\rm KL}(\mu_{VW}\Vert\pi)\)。将两向相对熵之和写成 \(\int(\mu_{vw}-\pi)\log(\mu_{vw}/\pi)\)，按 \(R\) 积分。试项 \(-\log\pi\) 的系数平均为零，每对 \(v,w\) 的归一对数也消掉。余下是 \(\log a_v+\log a_w\)，对称给两倍的真配对平均与独立配对平均之差，正是 DH62。这里保留了反向相对熵。它可能很大，未由单臂信息有界推出交比均值有界。

任取沿积三球从 \(G'\) 走到 \(G\) 的分段光滑路径 \(g_\tau\)，\(\dot g_\tau\) 在 DH36 的左标架表示。微分开积分即得
\[
   \Delta=\int_0^1\langle\dot g_\tau,\,
           T(g_\tau,V)-T(g_\tau,V')\rangle\,d\tau .              \tag{DH65}
\]
可逐个球取短弧，反极例外任取。两侧仍只补正臂小框，每根只读一张正时间面力，不用底口扩散或搬运常数。中间底口是试值。逐根绝对值会增大费用，保留同一路径上的符号才是等式。

### 14.3　一个有界观测双向刻画全质量逃逸

以下可以逐个 \(Z\)，也可直接含其真平均。定义
\[
 \mathfrak h=E e^{-J/2},\qquad L=E X,\qquad L_c=E\min(1,X).
\]
在普通圆上有
\[
 \boxed{\qquad
     \mathfrak h^4\le L\le\sqrt{\mathfrak h},\qquad
     L_c\le L\le L_c+\sqrt{L_c}.
 \qquad}                                                        \tag{DH66}
\]
上端对 \(X=(e^{J/2-\Delta})^{1/2}e^{-J/4}\) 用 DH63 和 Cauchy。截短损失至多 \(\sqrt{E X^2\,P(X>1)}\)。下端给 \(g,h,Z\) 后，
\[
 E[X\mid g,h,Z]=
    \left(\int\sqrt{c_g c_h}\,Hc_g\right)
    \left(\int\sqrt{c_g c_h}\,Hc_h\right)
 \ge \left(\int\sqrt{q_g q_h}\right)^2 .
\]
两括号的不等式是 Cauchy。按两独立底口平均，右边至少是
\(\|\int\sqrt{q_g}\,\pi(g)dg\|_2^4\)。再将此平均向量投影到单位向量 \(\sqrt q\) 即得 \(\mathfrak h^4\)。若再平均 \(Z\)，用 Jensen。

记 \(\mathcal C(P)\) 为同一 \(Z\) 后独立双抽时 \(L_c\) 的值。因
\(e^{-d/2}P(J\le d)\le\mathfrak h\le e^{-d/2}+\sqrt{P(J\le d)}\)，在任一列这样的普通圆上
\[
   J\ \xrightarrow{P}\ +\infty
       \quad\Longleftrightarrow\quad \mathcal C(P)\to0 .
                                                                    \tag{DH67}
\]
这比试律 DH25 的单向结论强。§13.1 的反例即有 \(\mathcal C(P)\to1\)，因为两个底口都为零时交比恒为一。对长四普通圆只要求 WC14 的可见比例，由 DH63 还得
\[
 \liminf_*P(\Delta>d)\ge p_{\rm vis}(4)\quad(d\text{ 固定}),\qquad
 \limsup_* \mathcal C(P_4)\le1-p_{\rm vis}(4).
\]
第二项分 \(\Delta\le d\) 和其余两部分再送大 \(d\)。

### 14.4　转成普通长四两端试验

DH67 与 WC12 先给 \(\lim_{T\to\infty}\limsup_* \mathcal C(P_T)=0\)。此处被积函数只依两份 \((G,V)\) 和同一个 \(Z\)，界为一。按 DH27 原样换到 \(Q^\circ\) 即得 \(\mathcal C(Q^\circ)\to0\)。设 \(e\) 是 §7.2 的两张完整竖片。令 \(\mathcal C_e(Z)\) 表示给同一对 \(e,Z\)，按普通段内桥的条件律独立抽两份 \((G,V)\) 后 \(E\min(1,X)\)。仍用相同的四个正臂开积分。

这次将 DH29 的 \(V\) 整体换成 \((G,V)\)。二者都与竖端片相隔正宽，故同一 EV6、19 论证给 \(J_a'=i(e:G,V\mid Z)\) 在 \(Q^\circ\) 下上尾紧。第二份换抽法即得
\[
 E_{Q^\circ}\mathcal C_e(Z)
     \le e^h\mathcal C(Q^\circ)+Q^\circ(J_a'>h)\to0
       \quad\text{按先星限后增 }h.
\]
按 DH31 的同一标记与交集比较，
\[
 \boxed{\quad
     \liminf_* P_4\{\mathcal C_e(Z)<\delta\}\ge p_{\rm vis}(4)
                  \qquad(\delta>0\text{ 固定}).
 \quad}                                                          \tag{DH68}
\]
DH32–35 中也可取 \(\eta(e)=E[\mathcal C_e(Z)\mid e]\) 得相同的必要方向。这里只移植已截到一的数。给竖片后没有另用反射正性，也未主张在这样的桥上 DH63、66 的二矩或反向成立。要在物理限排除指定支，仍缺真实平均交比的上端或此有界量的正下端。



## 15　复算边界

在同目录运行

~~~sh
python3 -IB check.py
python3 -IB check.py --lean
~~~

第一条只用 Python、NumPy、SciPy 和固定种子。第二条只读已有 VerifiedCore 的 Lean 4.32.0 和 Mathlib 缓存，以警告作错误，逐名检查声明及公理。有限格对照没有写底库、登记卡片、开启新生产链或生成模拟样本库。

| 复算 | 规模与结果 |
|---|---|
| 四维原作用局部恒等式 | 周期尺寸 \(8,10,3,3\)，4320 张正向面。954 次条件坐标核对，其中 432 次非单位跨度，432 张同面双键相消，80 对跨带扰动。单变量线性误差最大约 \(5.33\,10^{-15}\)。输入为独立四元数测试，未当成 Wilson 平衡样本。 |
| 观测与角积分 | 1023 个二进制子树，2052 个费用长度，3840 个半径点，448 次三球条件均值。四项联合协方差求积每侧 337920 点，与直接信息的最大差约 \(9.94\,10^{-15}\)。420 个中心与权重替换，1000 个截短权核验。 |
| 两臂与谱 | 128 个严格正表、1792 个事件、512 个离散型、96 个三球搬运、480 个普通偶迹，另有 192 组单臂得分和 480 个再给噪声值的比较。两类失效和最优指数用整数或有理表。 |
| DH55–61 | 25600 个带不同初始精度的高斯后验矩阵，零端三项加回后同直接行列式互信息最大差约 \(3.54\,10^{-16}\)。426 次单位四元数带噪运输、角误差及平均噪声矩阵核查。 |
| DH62–68 | 128 组正表直接枚举所有单臂配对，二矩公式最大误差约 \(8.88\,10^{-16}\)。另验交比对数与两向相对熵、条件 Jensen、亲和度上下端和截短。 |
| Lean | 109 项，逐名只允许 propext、Classical.choice、Quot.sound。含群消去、费用、条件重抽、反射混合、有限 DH22、谱与能量标量界、DH49 及其条件二矩、DH59 的尺度核查及交比换权、边缘消去与 DH66 下端的有限和。 |

整带高斯的数值核对取各侧两根符号，嵌入单位四元数实轴。给定信号 \(x\in\{-1,1\}^2\)，观察 \(q=sx+\sqrt sN\)。精度积分的公共因子 \(\int_0^\infty(2\pi s)^{-1}e^{-|q|^2/(2s)-s}ds=K_0(\sqrt2|q|)/\pi\)，由代换 \(s=|q|e^u/\sqrt2\) 即为零阶修正 Bessel 积分。联合取 \(p(x)p'(y)(1+\alpha f(x)f'(y))\)，两函数均值零且绝对值至多一，\(|\alpha|\le0.6\)。后验协方差平方乘两侧似然留下 \((1+\alpha E[f\mid q]E[f'\mid q'])^{-3}\)，按绝对收敛级数截 82 项，另对各阶用一侧后验矩微分交叉检查。这里只测解析恒等式。

连续条件积分、光滑流、球面分部、热迹提取和物理极限仍由正文论证。没有以有限浮点表代替这些证明。原四维作用中尚缺至少一处固定几何上 DH60、61 或其它反查值所需的统一估计。

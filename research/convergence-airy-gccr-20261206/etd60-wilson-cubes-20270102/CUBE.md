# CU · 在同一裸参数上以对径面协方差控制立方差

**PROVED-DRAFT。** [ETD48 CR2](../etd48-fixed-buffer-20270101/CROSS.md) 以交换插值曲线的总弧长控制端点夹角，长度达到直角便不能保证一致界。这里更换插值，在普通单一时间圆上只改变等距的时间面层。沿传递的实数幂平均热熵，得到**无需小于直角**的充分条件。真实 Wilson 场可无条件支付一段近开口区间。剩余区间的截止一致协方差界仍 **OPEN**。

## CU1 · 一条闭合线和一段实幂

各向同性纯 SU(2) Wilson，概率 Haar、完整正周期 Gauss 迹、无磁扭转，裸参数 $\beta>0$。取 $4\mid s,\ s\ge12$，空间边 $L_k=((2s)^k,s^{3-k})$，$k=0,1,2,3$，体积 $V=2^k s^3$。记 $A_k=2\log Z(s,L_k)-\log Z(2s,L_k)$。由 [DL2](../etd56-wilson-dilation-20270102/DILATION.md) 的逐轴换位
$$
 C_s=16\log Z(s^4)-\log Z((2s)^4)=8A_0+4A_1+2A_2+A_3 .
$$
四项都在同一裸作用，逐项估计，不需要猜测空间放大时的真空能。

在每个截面上用 [PL1](../etd57-wilson-audit-20270102/PLAQUETTE.md) 的正传递 $T=T_\beta$，$T_u$ 只把一步中 $m=3V$ 张时间面的耦合改为 $u\in[0,\beta]$，两边空间半权仍使用 $\beta$。置
$$
 r=s/4,\quad M=M(u)=T^{(r-1)/2}T_uT^{(r-1)/2},\quad
 Z_q=\operatorname{Tr}M^q,\quad p_i=\lambda_i^q/Z_q,\quad
 S_q=-\sum p_i\log p_i .
$$
$\lambda_i$ 是 M 的正根，按重数列出。$M(0)$ 秩一，$M(\beta)=T^r$。$T_u$ 由指数核的 Gram 展开及 Gauss 投影正半定。令点表示对 u 导数。对 $q\ge2$ 定义
$$
 D_q=\frac{\operatorname{Tr}(\dot M M^{q/2-1}\dot M M^{q/2-1})}{Z_q}
 -\left(\frac{\operatorname{Tr}\dot M M^{q-1}}{Z_q}\right)^2 .
$$
$q=2$ 取零次幂为恒等。若 q 为偶整数，循环相乘后是长度 $qr$ 的单一普通圆，每隔 r 步出现一道参数 u 的缝。此时 $D_q$ 正是两道相距 $qr/2$ 的缝上时间面实半迹总和之间的连通协方差。对 q 非整数只用上式的谱定义，不把分数幂假作非负点态概率核。$M\to c(u)M$ 的任意正标量不改 $D_q,S_q$。

[Bercher，Theorem 9](https://perso.esiee.fr/~bercherj/New/pubs/SimpleModelPhysARevised.pdf#page=5) 给出改变实幂时的对数似然方差。[Baez](https://math.ucr.edu/home/baez/renyi.pdf#page=4) 阐明热态 Rényi 熵和自由能割线。下面同时改变缝强度与实幂，并保留非对易项。设 $a_i=\dot M_{ii}/\lambda_i$，取 M 的本征基。在 $3\le q\le4$ 有
$$
 D_q\ge\operatorname{Var}_{p}a,\qquad
 -\partial_q S_q=q\operatorname{Var}_{p}\log\lambda,\qquad
 \partial_u S_q=-q^2\operatorname{Cov}_{p}(\log\lambda,a).
$$
首式把分子中非对角的非负项去掉。后两式从 $S_q=(1-q\partial_q)\log Z_q$ 及 $\partial_u Z_q=q\operatorname{Tr}\dot M M^{q-1}$ 求导。重根不要求可微选基。严格论证可先用一列固定有限秩正交投影压缩 M，在有限维积分后取极限。M 与导数连续取值于 Hilbert–Schmidt 类，压缩在闭区间一致收敛，$\inf_u Z_q>0$ 在此紧参数域一致成立。对 $x^q\log x$ 除以 $x^2$ 后在零点连续，故熵迹可由多项式逼近。$D_q$ 中两个正分数幂在算子范数连续，两份导数按 Hilbert–Schmidt 范数相乘即可。零根处用零延拓，$u=0$ 可取单侧极限。

## CU2 · 没有小角门槛的估计

令 $H(u)=\int_3^4(q-3)S_q\,dq,\ J(u)=\int_3^4 q^3D_q\,dq$。分部积分得
$$
 \int_3^4(q-3)^2 q\operatorname{Var}_{p}\log\lambda\,dq=2H-S_4 .
$$
故 $|\dot H|\le\sqrt{(2H-S_4)J}\le\sqrt{2HJ}$。积分 $\sqrt{2H+\varepsilon}$ 再令 $\varepsilon\downarrow0$ 即可跨过零点。由于 $S_4\le2H$，而 $A_k$ 恰是 $M(\beta)^4/Z_4$ 的二阶 Rényi 熵，不超过其 Shannon 熵，故任意 $0\le u_0\le\beta$ 都有
$$
 \boxed{A_k\le\left[\sqrt{2H(u_0)}+\int_{u_0}^\beta\sqrt{J(u)}\,du\right]^2 .} \tag{CU}
$$
尤其 $H(0)=0$。为得到 $C_s=O(1)$，只须四个截面的上述长度一致有界，数值可以很大。若 $S_4$ 较大，分部积分还保留一项负修正。只读 $D_4$ 或单缝上面总和的方差均不能直接代替 J。

**为什么实幂有用。** 取对角矩阵 $M(u)=\operatorname{diag}(1,u,\ldots,u)$，u 出现 N 次。则 $D_q=Nu^{q-2}/(1+Nu^q)^2$，故每个固定 q 的长度 $\int_0^1\sqrt{D_q}du=(2/q)\arctan\sqrt N$ 全部有界，但终点熵 $\log(N+1)$ 发散。各阶峰的位置不同。不能将先对 q 求平方均值再对 u 积分换成相反次序。该例只检验论证，不是 Wilson 反例。

## CU3 · 用整数圆夹实幂，显式支付截断误差

受 [D'Hoker、Dong、Wu 的整数副本方法](https://arxiv.org/abs/2008.10076v1) 启发。这里需要的是两处插入的迹，且不假定最小正根有统一下界。置 $X=M/\sqrt{Z_2},\ Y=\dot X,\ W=X^2$，则 $\operatorname{Tr}W=1,\ \|Y\|_2^2=D_2$，二范数此处指 Hilbert–Schmidt。取 $\alpha=(q-2)/4$，$\delta=2\alpha$。有
$$
 D_q=\frac{N}{B}-\frac{L^2}{B^2},\quad
 N=\operatorname{Tr}(YW^\alpha YW^\alpha),\quad
 L=\operatorname{Tr}(YXW^\delta),\quad
 B=\operatorname{Tr}(WW^\delta).
$$
对 $0<z\le1$ 用
$$
 P_{z,l}(x)=1-\sum_{i=1}^l(-1)^{i-1}\binom zi(1-x)^i,\quad
 e_z=\prod_{i=1}^l(1-z/i)\le(l+1)^{-z}.
$$
在 $[0,1]$ 上 $0\le P_{z,l}(x)-x^z\le e_z$。这是二项级数同号余尾在零点的值。用 P 代幂得 $N_l,L_l,B_l$，则
$$
 0\le N_l-N\le2e_\alpha D_2,\quad
 |L_l-L|\le e_\delta\sqrt{D_2},\quad 0\le B_l-B\le e_\delta .
$$
首式在 W 本征基逐对比较，次式用 $\|X\|_2=1$。因此令 $b_l=\max(\operatorname{Tr}W^2,B_l-e_\delta)>0$，有
$$
 D_q\le \frac{N_l}{b_l}
 -\frac{[|L_l|-e_\delta\sqrt{D_2}]_+^2}{B_l^2}.
$$
所有幂的展开只需要偶数个 M 构成的圆，至多 $4l+2$ 个块（$l\ge1$），以及其中零至两处替换为导数。Y 中还须减去 $\operatorname{Tr}(M\dot M)/Z_2$ 乘 X。各迹需要相对 $Z_2$ 的归一，不能仅用整数协方差本身。若不愿读 $\operatorname{Tr}W^2$ 可只用严格为正的 $B_l-e_\delta$，其余位置按未决处理。固定截止上误差趋零，不保证 l 可跨截止固定。小分母与有符号矩消去仍是分析和实测的代价。

## CU4 · 真实 Wilson 弱缝先无条件去掉一段

[Lehner 第 8 章](https://homepages.uni-regensburg.de/~lec17310/teaching/wise2526/chapter8.pdf#page=1) 的 Haar 消元用在单层，体内裸耦合不要求小。令 $D(u)$ 为一根单位四元数上 $\exp(ux_1)$ 的 Haar 积分。将 $T_u$ 除以 $D(u)^m$。固定相邻两片的空间键后，时间键为独立 Haar 积分变量。每个面因子写成 $1+h_e$，对任意一个时间端点单独积分 $h_e$ 得零，且 $|h_e|\le e^{2u}-1$。展开后任一有叶的空间键子图都消失，单独的非空连通分量至少有四条边。含 n 条边的连通子图数至多 $V6^{2n}$，因为每条边复制两次有 Euler 闭游走，可由起点和 $2n$ 个方向恢复边集。把互斥的连通分量选择放宽至指数级数，得
$$
 \left|T_u/D(u)^m-T_0\right|\le\epsilon T_0,\quad
 z=36(e^{2u}-1)<1,\quad
 \epsilon=\exp[Vz^4/(1-z)]-1 .
$$
这是逐点核估计。若 $r-1$ 为偶数，夹在左右的 T 的整数幂保持该估计。即使 $r-1$ 为奇数，也可直接平方 Hilbert–Schmidt 差，循环得到 $\operatorname{Tr}(E T^{r-1}E T^{r-1})$，其中 $E=T_u/D(u)^m-T_0$。在核积分中取绝对值，便得
$\|M(u)/D(u)^m-M(0)\|_2\le\epsilon\|M(0)\|_2$。
由于 $M(0)$ 秩一，最佳秩一逼近给 $1-\lambda_{\max}^2/Z_2\le\theta=(\epsilon/(1-\epsilon))^2$，限 $\epsilon<1/2$。用阶数 $2/q$ 的 Rényi 熵上界，
$$
 S_q\le\frac q{q-2}\log(Z_2/Z_q^{2/q})\le3\log\frac1{1-\theta},
 \qquad 2H(u)\le3\log\frac1{1-\theta}.
$$
取 $u_0=\min(\beta,\tfrac12\log(1+V^{-1/4}/72))$ 即有 $\epsilon\le e^{1/8}-1<1/7,\ \theta<1/36$。取更小的 $u_0=o(V^{-1/4})$ 则起始代价消失。这里是**时间面耦合**的近零区间，与高斯通道信噪比区间不同。四个截面使用各自 V。在 [HT6](../etd59-wilson-thermal-20270102/HEAT.md) 另有共同有界输出噪声时，CU 所得 $C_s$ 界也可直接转回未归一标量差。尚未控制 $u_0$ 之后的积分。

[cube.py](cube.py) 核对非交换矩阵、整数与实幂、熵微分、截断、角长反例及无叶支撑。没有在目标轨道上测出该长度。

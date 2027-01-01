# P · 中间信噪比的单键判据，含常数、有限阶误差及抽样方差

**PROVED-DRAFT / CONDITIONAL。** [J2](JOINT.md) 把交换费用等同于四个切口记录的 KL。下面用有界的局部统计量在两个方向夹住它，可任意安排次序，避开连续信噪比求积。局部指每次检验的输出只有四个实数，**后验依然是全场后验**。

## P1 · 随机位置的平方优势

$P=P_{01}$ 来自普通 $4b$ 圆，$Q=p_0$ 来自按 $(12)(34)$ 连接的两条普通 $2b$ 圆，取在 J1 的记录边缘。圆平移和 J2 给 $D_b=D_{\rm KL}(P\Vert Q)$。令 $m=3V,\ k=\lceil\beta\rceil,\ \delta=\beta/k,\ N=4mk$。每个切口每条键将终端读数拆成 k 次
$$
 Z_i=\sqrt{\delta}\,Y_e+G_i,\qquad
 Y_e=U_e+V'_e,\quad |Y_e|\le2 .
$$
固定场后噪声独立标准四维高斯。同一键各次的和除以 $\sqrt k$ 就是原终端读数，其余正交方向均为纯噪声，故 KL 不变。按预先给定的顺序排列这 N 次，可每轮扫所有键，也可先看完一条键。取 $i$ 在 $1,\ldots,N$ 均匀，历史 $h=Z_{<i}$ **按 P** 生成。在完全相同的 h 上分别求出 P、Q 对下一次的条件输出密度 p、q。它们都是单位协方差、中心模长至多 2 的高斯混合。

给定 h 和 i，以等概率从 p 或 q 生成 z。令 $r=(p(z)-q(z))/(p(z)+q(z))$，它是给定 z 后正负标签的后验均值。定义 $B=\mathbb E r^2$，范围 $[0,1]$。那么
$$
 \boxed{N B\ \le\ D_b\ \le\ 74 N B.} \tag{P1}
$$
需付的尺度为 **$B=O((V\lceil\beta\rceil)^{-1})$**，在一个指定时长也双向成立。无须对最坏历史证明同样的界。仅有 $B\to0$ 不够。对 J2 的一般 $K_{st}$，在两种 Q 间再等概率取一次，P 固定为 $P_{st}$，同样成立。不能把 74 倍夹逼用于证明两个大数的差趋零。若要求小的有符号余项，应使用下面的精确读数或 J 的节点区间。

## P2 · 局部证明

固定 i 和 h，令 $T=\tfrac12\int(p-q)^2/(p+q)$。有 $T\le\int(\sqrt p-\sqrt q)^2\le D_{\rm KL}(p\Vert q)$。后一步由 Jensen 和 $-\log x\ge1-x$。记 $\ell=\log(p/q)$，
$$
 D_{\rm KL}(p\Vert q)=\int(p\ell-p+q).
$$
在 $\ell\le2$ 上被积函数至多 $(p-q)^2/q\le9(p-q)^2/(p+q)$。在 $E=\{\ell>2\}$ 上至多 $p\ell$，此时 $r>3/4$，故 $p(E)\le4T$。对 $W=(\ell-2)_+$，两项得分相减后只是两个后验中心之差，故 W 为 4-Lipschitz。各混合成分的密度除以标准高斯后介于 $e^{-2|z|-2}$ 和 $e^{2|z|}$ 之间，故 $W\le4|z|$。固定 p 的任一高斯成分 $\nu$，有
$$
 \operatorname{Var}_\nu W\le16\nu(E),\qquad
 (\mathbb E_\nu W)^2\le\nu(E)\mathbb E_\nu W^2\le128\nu(E).
$$
第一步是标准高斯 Poincaré，第二步用 $\mathbb E_\nu|z|^2\le8$。合并并混回后，$\int_E p\ell\le (2+12)p(E)$。两块相加给 $(18+56)T=74T$。全程取条件 KL 链式和即证。这个比较只对每个四维输出用，直接把整片作一个混合会失去固定常数。

**精确读数。** 同一抽样下定义 $A=2(p\ell-p+q)/(p+q)$。则 $D_b=N\mathbb EA$，$A\ge0$。由上面分割，$\ell\le2$ 时 $A^2\le324r^2$，其余部分二阶矩至多 $2\int_E p\ell^2\le2(2+12)^2p(E)$。故 $\mathbb EA^2\le1892 B$。这是能够计算条件密度时的方差界，不能把有限后验样本的对数密度估计当成无偏。关于高斯混合的 KL 与 Hellinger 比较，见 [Jia–Polyanskiy–Wu，定理 1](https://arxiv.org/pdf/2306.12308#page=4)，关于平方损失与三角散度，见 [Reid–Williamson，表及讨论](https://arxiv.org/pdf/0901.0356#page=21)。这里给出半径 2、维数 4 的独立证明。一般比较原理不计首创。

## P3 · 只用后验抽样，无须知道两个归一常数

固定 h 后只需从两种条件场抽待观测的信号，乘 $\sqrt\delta$ 得中心 c。用等权混合生成 z。给定 z，独立重复提议等权标签和对应条件中心，接受概率为
$$
 \exp\big[-\tfrac12(|z-c|^2-(|z|-2)_+^2)\big].
$$
接受标签的均值就是 r。对每个 h，平均每个成功标签所需提议数为
$$
 (2\pi)^{-2}\int_{\mathbb R^4} e^{-(|z|-2)_+^2/2}\,dz
 =\tfrac12\int_0^\infty x^3 e^{-(x-2)_+^2/2}\,dx<\infty .
$$
这是先固定 z 取几何分布的期望次数再按混合输出平均，不是最坏 z 的保证。提议时不能复用生成该 z 的中心。给定 z，取 d 个独立成功标签 $L_j=\pm1$，
$$
 U=\frac{(\sum_j L_j)^2-d}{d(d-1)},\quad
 \mathbb E[U\mid z,h,i]=r^2,\quad
 \operatorname{Var}(U\mid z,h,i)=\frac{4r^2(1-r^2)}d+
 \frac{2(1-r^2)^2}{d(d-1)} .
$$
展开成中心化标签的一阶和二阶项即可。U 可为负，逐条截零会产生偏差。$d=2$ 时方差仍可能接近 1。该方法未支付抽取独立的真实条件场所需计算量。相关 MCMC、热化、插补以及稀有历史的覆盖需另证。

## P4 · 确定性的有限阶替代

令 $\phi$ 为标准高斯密度。给定历史只读取中心的多指标矩 $m_\alpha=\mathbb E c^\alpha$，$|\alpha|\le d$，数目为 $\binom{d+4}4$。用概率论 Hermite 多项式
$$
 P_d(z)=\sum_{|\alpha|\le d} m_\alpha H_\alpha(z)/\alpha!,
 \qquad \widetilde p=\phi\max(P_d,0),
$$
同样得到 $\widetilde q$，无需重归一。由 $\exp(c\cdot z-|c|^2/2)$ 的正交展开及 Jensen，
$$
 \|p-\widetilde p\|_1^2\le\|p/\phi-P_d\|_{L^2(\phi)}^2
 \le\sum_{j>d}\frac{4^j}{j!}
 \le R_d=\frac{4^{d+1}}{(d+1)!}\frac1{1-4/(d+2)}\quad(d\ge3).
$$
非负象限上 $(x-y)^2/[2(x+y)]$ 的两个偏导模至多 $3/2$，原点以零连续延拓。故按同一真实历史用 $\widetilde p,\widetilde q$ 代入 T，整体 $NB$ 的误差至多 $3N\sqrt{R_d}$。若每种后验的矩误差满足 $\sum_{|\alpha|\le d}|\Delta m_\alpha|^2/\alpha!\le e^2$，再增加 $3N e$。还要计入四维积分及历史抽样误差。由阶乘增长，$d=O(\log N/\log\log N)$ 可使纯截断误差趋零。**这只是待观测键的条件矩阶数，未截断已读历史的长度。**

[probe.py](probe.py) 实现统计量、接受规则、方差核对及有理数截断预算。该脚本不负责产生 Wilson 样本。

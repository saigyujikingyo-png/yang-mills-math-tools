# WP · 用有限矩直接造试探，并确定标量短矩的最坏分辨率

针对 ETD45 的 W4–6 与 AS2。解析结果 **PROVED-DRAFT**，真实谱与积分 **OPEN**。同一各向同性四维纯 SU(2) Wilson 正传递，完整 Gauss 空间与所需电扇区，同一 Perron 根，物理时间 $Na\to\tau>0$。以下要求 $T=G/\lambda_0$ 已可靠归一，$0\le T\le I$，$H=N(I-T)$，中心化定向场 $f$ 已在同一表示。上界可逐个背景使用，不能把有符号扭转当正核。$\mu$ 是 $H$ 对 $f$ 的谱测度。目标是 W6 所需的 $\mu([0,g])$。本章算子不等式不假设已有谱隙。

## WP1 · 不再用未知高谱投影造逐窗试探

**障碍。** W2 的存在性构造在实际积分前要知道谱投影，且上界中交了 $K$ 倍缓冲窗质量。参照 [Colbrook–Horning, SpecSolve §3 (5)](https://arxiv.org/pdf/2201.01314#page=3) 的复移位读数。将 $[0,g]$ 等分为 $K$ 个闭窗，$h=g/(2K),\ c_j=(2j-1)h,\ z_j=c_j+ih$。写 $v_j=(H-z_j)^{-1}f$。有

$$
\mu([0,g])\le 2\sum_j h^2\|v_j\|^2
\le 8\mu([0,g+d])+\frac{g^2}{2Kd^2}\|f\|^2,\qquad d>0.
$$

因为每点在所属闭窗内至少有一项 $h^2/((x-c_j)^2+h^2)\ge1/2$。取最近中心，其他项之和至多 $2\sum_{n\ge1}(2n-1)^{-2}=\pi^2/4$。超过缓冲窗后各项至多 $h^2/d^2$。对任意试探 $v'_j$，把首个上界中的 $h\|v_j\|$ 逐项换成 $h\|v'_j\|+\|f-(H-z_j)v'_j\|$ 仍安全。$K$ 倍低能污染已去掉，**试探误差**仍须按窗求平方和。

## WP2 · 用总长对数级的短矩直接解复数系统

**障碍。** 全空间复逆需要长时间传播，静态图还有线性源误差。使用 [Bourgain 等，首返恒等式第 6 页](https://arxiv.org/pdf/1302.7286#page=6)；这里额外处理了不在保留空间的外源。沿用 W4 的 $P,Q,A=PTP,B=QTP,D=QTQ$，$\|D\|\le\delta<1$。固定一个窗，记 $z=z_j,\ s=1-z/N,\ r=1-g/N>\delta,\ \alpha=r-\delta,\ u=\delta/r$。令 $R=(s-D)^{-1}$，$R_m=\sum_{n=0}^{m-1}D^n/s^{n+1}$。取

$$
 Z=N(sI-A-B^*RB),\qquad \phi=Pf+B^*RQf,
$$

替换 $R$ 为 $R_m$ 得 $Z_m,\phi_m$。对任意 $p\in P\mathcal H$ 定义**只在证明中用到**的 $v'=(p,R(Bp+Qf/N))$。直接相乘得 $f-(H-z)v'=(\phi-Zp,0)$，且 $Z^{-1}=P(H-z)^{-1}P|_{P\mathcal H}$。因此

$$
 h\|v_j\|\le
 h\left(\sqrt{1+\alpha^{-2}}\|p\|+\frac{\|Qf\|}{N\alpha}\right)
 +\|\phi_m-Z_m p\|+\frac{u^m}{\alpha}(\|Qf\|+N\|p\|).
 \tag{WP2}
$$

这里 $\|B\|\le1,\ \|R-R_m\|\le u^m/\alpha$。若 $Nu^m/\alpha\le h/2$，则 $Z_m$ 可逆且 $\|Z_m^{-1}\|\le2/h$。直接选择 $p=Z_m^{-1}\phi_m$，无需未知真空正交补谱。若保留空间仍无限维，这只是算子构造；截全部空间边后为有限线性方程。

**怎样生成输入。** 用 $M_j=PT^jP$ 至 $m+1$ 阶，$w_j=PT^j f$ 至 $m$ 阶。$M_0=I_P$。按非交换次序递推

$$
 F_j=M_j-\sum_{i=1}^{j-1}F_iM_{j-i}\ (j\ge1),\qquad
 b_j=w_j-\sum_{i=1}^j F_i w_{j-i}\ (j\ge0).
$$

对不定元 $t$，$M(t)=P(I-tT)^{-1}P$。分块消元得 $M(t)^{-1}=I-tA-t^2 B^*(I-tD)^{-1}B$，且 $M(t)^{-1}w(t)=Pf+t B^*(I-tD)^{-1}Qf$。于是

$$
 Z_m=N\left(sI-F_1-\sum_{i=1}^m s^{-i}F_{i+1}\right),\qquad
 \phi_m=\sum_{i=0}^m s^{-i} b_i .
$$

只做形式级数运算，不要求 $M(1/s)$ 收敛。所有窗共享同一批矩。若漏掉 $w_j$ 并令源为 $Pf$，会漏掉完全落在 $Q$ 中的可见源。

**全矩输入有误差时。** 设零阶矩 $M_0$ 精确，定义
$e_M=\sum_{i=1}^{m+1}r^{-i}\|\widehat M_i-M_i\|$ 和 $e_w=\sum_{i=0}^{m}r^{-i}\|\widehat w_i-w_i\|$。令 $C_r=1+1/r+1/(r\alpha)$，要求 $C_r e_M<1$，记 $C'=C_r/(1-C_r e_M)$。则

$$
\|\widehat Z_m-Z_m\|\le Nr C_r C'e_M,
\qquad
\|\widehat\phi_m-\phi_m\|\le C'\big[e_w+e_M(\|f\|+\|Qf\|/\alpha)\big].
$$

证明在截断级数的加权系数和范数中，$\|M^{-1}\|\le C_r$ 由 WP5 的几何级数可见，故 $\|\widehat M^{-1}\|\le C'$。用逆差恒等式，求 $Z$ 时下调一次幂再代入 $1/s$，系数界多出 $r$。设 $b(t)=M(t)^{-1}w(t)$，则 $\widehat b-b=\widehat M^{-1}(\Delta w-\Delta M\,b)$，$\|b\|\le\|f\|+\|Qf\|/\alpha$。上式可直接加进 WP2 的残差，$Z$ 误差乘 $\|p\|$。固定 $K$ 时 $e_M=o(1/N)$、$e_w=o(1)$ 和趋零求解残差足够。此为**总**算子误差条件，不可把逐元误差直接代入。

**极限代价。** 固定 $K$、$\delta<1$ 和有界源，令 $Nu^m\to0$，可取 $m=O(\log N)$。精确解 $p$ 的范数固定 $K$ 时一致有界。又 $h\|p-Pv_j\|\le\|\phi-Zp\|=o(1)$，所以 WP2 的平方和经 W6 的物理限序后至多为 WP1 真逆平方和的 $1+(1-\delta)^{-2}$ 倍。再送 $K\to\infty$。这证明明确的短矩算法在 W6 匹配与有隙假设下不会留下常数误差，**不证明**原律必有隙。矩为算子与向量，不能只读取一个场的自相关。

## WP3 · 仅有一个场的标量矩时，最坏情况恰好需要平方根阶

**障碍。** 能否只把一个单位源的 $\langle f,T^j f\rangle$ 交给任意非线性算法？参照 [Wu–Yang §2–3](https://arxiv.org/pdf/1504.01227#page=5) 的同矩对照及区间缩放。下面直接把极值点插值做到取等。此节 $b=1-(g+d)/N,\ \theta=1-g/N$，$0<b<\theta<1$。在 $[0,1]$ 的概率谱中，若某个支撑于 $[0,b]$ 的谱与另一个谱前 $m\ge1$ 阶矩完全相同，则后者能隐藏在 $[\theta,1]$ 内的质量最大值为

$$
 \boxed{E_m=\frac{2}{1+\mathcal T_m(2\theta/b-1)}}.
$$

上界取非负多项式 $q_m(t)=(1+\mathcal T_m(2t/b-1))/(1+\mathcal T_m(2\theta/b-1))$。它在危险段至少为一，在安全段至多 $E_m$。为取等，令 $x_i=b(1+\cos(i\pi/m))/2$，以 $l_i$ 表示这组递减节点的 Lagrange 基。$l_i(\theta)$ 的符号为 $(-1)^i$。插值常数与 $\mathcal T_m$ 分别给有符号和一及绝对值和 $\mathcal T_m(2\theta/b-1)$。故

$$
 E_m\sum_{i\ {\rm even}} |l_i(\theta)|\delta_{x_i},
 \qquad E_m\left(\delta_\theta+\sum_{i\ {\rm odd}} |l_i(\theta)|\delta_{x_i}\right)
$$

是所需同矩概率对。两者可实现为对角正压缩，另加同一条真空轴，中心源分量取质量平方根。还可在严格正的可逆链中取等。对任一边的原子 $t_i$、权重 $p_i>0$，取状态 $(i,\sigma)$，$\sigma=\pm1$，稳态 $p_i/2$。写 $a_i=1-t_i$，$\bar a=\sum p_i a_i$。令

$$
 (Kv)(i,\sigma)=t_i v(i,\sigma)+\frac{a_i}{\bar a}\sum_j\sum_{\rho=\pm1}\frac{p_j}2 a_j v(j,\rho),
$$

其中 $j$ 遍历全部标签，$\rho$ 取两个符号。因所有 $a_i>0$，这是逐项正的 Markov 核。它在稳态内积下为非负对角加正秩一，顶根简单，第二根至多 $\max t_i$（在秩一项的核上比较 Rayleigh 商）。而源 $f(i,\sigma)=\sigma$ 均值零、逐点模一，$K^j f=t_i^j f$，正好实现指定矩。故同矩障碍甚至保留真实正核中常用的可逆性和正谱性。未证明该链具有原 Wilson 的群和空间几何。

当 $m=o(\sqrt N)$，$E_m\to1$。第一测度在 $b$ 的质量至少为 $E_m$，因为 $l_0(\theta)\ge1$。因此两边即便所有固定物理时长的矩极限存在，仍可分别只见能量 $(g+d)/\tau$ 和 $g/\tau$。把危险原子另取 $\theta=1-N^{-2}$ 同法给出极限零能原子，有限格顶根仍可单。至少要处理 $\sqrt N$ 级别的标量时间分辨率，或引入额外观测和原律结构。

取 $m=\lceil\kappa\sqrt N\rceil$，$E_m\to\operatorname{sech}^2(\kappa\sqrt d)$，而 $q_m(1)$ 对固定 $\kappa$ 有界。任意有界源有

$$
 \mu([0,g])\le\langle f,q_m(T) f\rangle
 \le E_m\|f\|^2 +q_m(1)\mu([0,g+d]).
$$

所以先固定 $\kappa$ 做 W6 的两重极限，再增大 $\kappa$，即有一致完备的标量判据。该次序不可随意交换。$q_m$ 的单项式最高系数为 $2^{2m-1}/(b^m(1+\mathcal T_m(2\theta/b-1)))$，独立原始矩误差直接累加会昂贵。取等构造也说明统一固定 $\kappa$ 无法将最坏情形误差压到任意小。

## WP4 · 换成逐步可审的递推，避开指数系数

参照 [Musco–Musco–Sidford，Lemma 10 的 (24)–(26)](https://arxiv.org/pdf/1708.07788#page=14)。$Y=2T/b-I$，取 $v_0=f$ 和任意试探 $v_1,\ldots,v_m$。令 $e_1=v_1-Yf,\ e_j=v_j-2Yv_{j-1}+v_{j-2}$。同一递推推出

$$
 v_m-\mathcal T_m(Y)f=\sum_{j=1}^m\mathcal U_{m-j}(Y)e_j.
$$

由第二类多项式的正弦与双曲正弦公式，在 $[-1,2/b-1]$ 上 $|\mathcal U_n|\le(n+1)\mathcal T_m(2/b-1)$ 对 $0\le n\le m$ 成立。故 WP3 上界的计算分子可改用

$$
 \|f\|^2+\operatorname{Re}\langle f,v_m\rangle+
 \|f\|\mathcal T_m(2/b-1)\sum_{j=1}^m(m-j+1)\|e_j\|.
$$

固定 $\kappa$ 时单步向量误差 $o(1/N)$ 足够。每个 $\|e_j\|^2$ 只需 0、1、2 步的原律双线性型，必须测离开试探空间的完整残差。向量制备成本另付；大数相减时独立平方误差仍可能要 $o(1/N^2)$。这没有将未知长向量变成免费局域函数。

## WP5 · 无整块算子误差时，对复试探作矢量审计

**障碍。** WP2 全块原始矩过大，WP4 要交付大量完整荷向量。取 WP2 的任意候选 $p$，设 $y=f-N(s-T)p$，则 $Py+B^*R Qy=\phi-Zp$。参照 [Griesemer–Hasler，Lemma 2 代回恒等式](https://pnp.mathematik.uni-stuttgart.de/iadm/Griesemer/GriHas.pdf#page=5)。另取任意保留空间向量 $a_0,\ldots,a_m$，仅验

$$
 E_j=PT^j y-\sum_{i=0}^j M_i a_{j-i},\quad
 C_r=1+1/r+1/(r\alpha).
$$

则 WP2 中 $\|\phi_m-Z_mp\|$ 一项可换成

$$
 \left\|\sum_{i=0}^m s^{-i}a_i\right\|+
 C_r\sum_{j=0}^m r^{-j}\|E_j\|.
$$

证明：对 $y$ 用 WP2 的源反卷积。真系数与候选之差等于 $M(t)^{-1}E(t)$，其 $r^{-j}$ 加权系数范数和受上式第二项控制，因为逆的系数范数和至多 $1+1/r+\sum_{i\ge2}r^{-i}\delta^{i-2}=C_r$。真系数截至 $m$ 在 $1/s$ 的值恰为 $\phi_m-Z_mp$。尾项仍照 WP2 支付。$\|E_j\|^2$ 的长度至多 $2j+2$，中间有真实 $P$。这允许在小基中提案、在原律完整输出范数上核验，未用未知全矩误差替代原律积分。若没有可靠根、源和外差，照旧保持 OPEN。

**建议实攻顺序。** 在一组真实匹配源上先试 WP5，同时以 WP3 的零能同矩对作盲测。若缺保留向量输入，转 WP4，按真实向量费用比较二者。脚本 new_witness.py 在有限有理对照上复验，含 $Pf=0$、近零能和精确同矩对。没有计算目标四维 Wilson 数据，未运行 Lean 或独立外审。

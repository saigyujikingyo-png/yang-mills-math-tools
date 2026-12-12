# 从一个格点值变成一整段判据

下面三层分别处理等号、符号和截尾。第一层依赖系列 382 的 Schanuel 陈述。后两层独立，只用整数、正积分和概率不等式。

## 1　有限指数和何时精确相消

**条件推论。** 假设[复 Schanuel 命题](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/Schanuel.lean#L40-L41)。取乘法独立的正实代数数 $b_1,\ldots,b_s$，可以取不同素数。记
$$
 K=\overline{\mathbb Q(\pi,\log b_1,\ldots,\log b_s)}\subset\mathbb C,\qquad
 \Lambda=\sum_j\mathbb Q\log b_j.
$$
有限个实指数 $\xi_i\in K$，系数 $c_i\in K$。按 $\xi_i\bmod\Lambda$ 分组，每组选一个代表 $\xi_*$。则
$$
 \sum_i c_i e^{\xi_i}=0
 \quad\Longleftrightarrow\quad
 \sum_{i\ {\rm in\ group}} c_i\prod_j b_j^{q_{ij}}=0
 \quad\text{对每组都成立},\qquad
 \xi_i-\xi_*=\sum_jq_{ij}\log b_j .                             \tag{1}
$$

**证明。** 在指数模 $\Lambda$ 的有理张成中选基 $\eta_1,\ldots,\eta_r$。它们与 $\log b_j$、$i\pi$ 在 $\mathbb Q$ 上线性独立，最后一项用虚部区分。前 $s+1$ 个已知指数的指数函数值是代数数。Schanuel 对整组给出超越次数至少 $s+1+r$。自变量都在 $K$ 中，故 $e^{\eta_i}$ 在 $K$ 上代数独立。把 $\eta_i$ 同除固定公分母再作同一论证。于是不同组的指数函数是不同 Laurent 单项式乘非零代数因子，不能跨组相消。反向直接合并。$s=r=0$ 时是空基。

**可用范围。** 若给定精确的代数表示、指数分组和域运算证书，有限带权格点求积的配分、交叉相乘的纯度比较、矩阵子式皆可这样验零。正归一化须先清分母。取 $b_1=3$，$y=e^{2\beta}$。$\beta=\log(3)/2$ 时 $y^j$ 均在同组，按 $3^j$ 真加总。$\beta=\log(3)/(2\pi)$ 时不同 $j$ 不同组，故 $y=3^{1/\pi}$ 在 $K$ 上超越。任何系数在 $K$ 的非零多项式都不能在该点消为零。对于已知非零且可计算的实值，逐步收紧包围会最终定号。该论证没有给出实用的精度上限。

条件里没有把整个连续 Haar 积分、未知真空本征值、任意探针的矩或所有特殊函数自动放进 $K$。例如[第 64 轮球表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/CUBATURE.md)还要对连续余边和未替换层做误差比较，(1) 只能处理实际化为有限指数和的步骤。位于相同组时，需真的核代数系数。任意跨精度的数值相等都不能充当精确相等。

## 2　小格的完整耦合区间

**有限格结果。** [第 61 轮小格](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/MEASURE.md) 的三维 $\mathbb Z_2$ Wilson，空间 $2\times2$、时间 4 与 8、全部规范轨道。令 $y=e^{2\beta}$。则 $u_4=Z_8/Z_4^2$ 在 $\beta>0$ 严格递减，从 1 降至极限 $1/4$。以第 64 轮的数值 $.93724$ 作任意对照线，仅有一次相交，交点满足
$$
 2.700486720301871< y_* <2.700486720301872 .                    \tag{2}
$$
这条线在该有限群只用来测试算法。没有把 $SU(2)$ 的扩盒推论移到这个几何。

**可逐项检查的证明。** 按两个二进位给 4 个点编号，正向边 $2i,2i+1$ 翻转第 2、第 1 位。用前三条树边定规，保留 32 个 $v$。相邻片间对根处为正的 8 个顶点符号取和，记相应边符号为 $g_e$，磁面和为 $M(v)$。一步矩阵乘一个所有状态共用的因子后为
$$
 K_{vw}(y)=\sum_g y^{[12+\sum_e g_ev_ew_e+(M(v)+M(w))/2]/2}.
$$
磁面乘积恒为一，指数是 $0$ 至 $12$ 的整数。规范数目和共同因子在比值中约去。写
$$
 V(X)=\operatorname{Tr}K(1+X)^8,\quad
 W(X)=(\operatorname{Tr}K(1+X)^4)^2,\qquad X=y-1
$$
其中幂取矩阵幂后作迹。$V,W$ 次数至多 96，系数非负。两者在 $X=0$ 值均为 $256^8=2^{64}$，平移前系数和也是这个数。平移后每项至多 $2^{64+96}$。在 $X=2^{161}$ 算一次整数矩阵即可按 161 位切出所有系数，无进位混淆。另外在 $X=0,1,\ldots,96$ 逐份重算比对。两个至多 96 次的多项式在这 97 点一致即相同。

设系数为 $v_i,w_i$。程序核出 $w_i>0$，且 $v_{i+1}w_i-v_iw_{i+1}$ 的 96 个符号从低至高是 7 个零、86 个负、3 个零。故系数比单调非增，并有严格项。$V/W$ 是以 $w_i X^i/W$ 为权的比值平均，对 $\log X$ 的导数是该比值与 $i$ 的协方差，在 $X>0$ 严格负。两端由 $v_0=w_0$、$4v_{96}=w_{96}$ 决定。$100000V-93724W$ 的系数另为 50 正 47 负，式 (2) 两端用整数交乘验证符号。所有断言在 [check.mjs](check.mjs) 的 polys 函数，输出见 [report.json](report.json)。

本证明对任意阈值 $p\in(1/4,1)$ 都给唯一穿越。$p$ 为有理数时 $y_*$ 是实代数数，可单调二分隔离。指定 $y$ 若本就有理，可直接比较，无须 Schanuel。这个格例还可验证「表达式精确为零」与「归一差值足够大」是两件事。

## 3　怎样在连续紧群上试同一办法

真实双圆和两短圆有相同面数 $N_f$，作用取实归一迹 $p_f\in[-1,1]$，令 $T=(\sum_f(1+p_f))/(2N_f)\in[0,1]$，$x=2N_f\beta$。在两种几何各自的概率 Haar 下记 $a_j=E_{\rm long}T^j,\ b_j=E_{\rm pair}T^j$。相同的指数常数抵消，余下纯度
$$
 u(x)=\frac{\sum a_j x^j/j!}{\sum b_j x^j/j!}.
$$
若 $b_j>0$ 且 $a_j/b_j$ 非增，同样由协方差得单调性。这是充分条件，未对真实 $SU(2)$ 证明。只检验前 $K$ 项时，有不依赖单调比假设的区间证书。对 $0\le x\le X<K+2$，只要
$$
 \sum_{j=0}^K (a_j-p b_j)x^j/j!
 -\frac{p b_K x^{K+1}}{(K+1)![1-X/(K+2)]}\ge0                  \tag{3}
$$
在整段成立，就有 $u\ge p$。因长圆尾非负，分母尾用 $b_j\le b_K$ 和等比级数控制。反向取前缀加上同式分子尾上端，$p b_K$ 换成 $a_K$，若和严格负则 $u<p$。有理包围可用区间细分或 Bernstein 系数查整段。大盒直接用 $X$ 会带来体积级阶数，仍须压缩连通项和控制其符号。本文没有把这个费用略去。

[工具卡](README.md) · [论文及衍生](METHODS.md) · [空间尺度](SCALE.md)

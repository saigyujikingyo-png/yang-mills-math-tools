# 成对与独立的二分类能读出多少热纯度

比较同一短圆完整两张对径片的联合律 $P$ 和两个独立同长短圆各取一张的乘积律 $Q$。这里的两个假设与[四片交换](SWITCH.md)不同。全程按总体概率。下列比较只用正性和 Hilbert 空间，圆的解释另需同参同盒、普通全迹和完整片。

## 1　四次迹、六次迹与公平后验

设 $p$ 为联合密度，$q(x,y)=p_X(x)p_Y(y)$，$C(x,y)=\sqrt{p(x,y)}$ 为逐点非负核。定义
$$
 H=\int\frac{2pq}{p+q},\qquad A=CC^*,\qquad u=\operatorname{Tr} A^2,\qquad v=\operatorname{Tr} A^3 .
$$
零分母取零。公平先验下，$\theta=(p-q)/(p+q)$ 是标签 $\pm1$ 的条件均值，$H=1-E_{(P+Q)/2}\theta^2$，也等于估计标签的最小均方误差。按[原对径公式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/PREFIX.md)，真实对径时 $u=Z_{2n}/Z_n^2$，$v=Z_{3n}/Z_n^3$。

**比较式。** 对任意这样的联合密度，包括矩形表，有
$$
 \boxed{\quad H^4\le u,\qquad 2u^2\le H(u+v),\qquad
              \frac{2u}{1+\sqrt u}\le H\le u^{1/4}.\quad}             \tag{1}
$$
调和均值至多几何均值，故 $H\le\int\sqrt{pq}=\langle\sqrt{p_X},C\sqrt{p_Y}\rangle\le\|C\|\le u^{1/4}$。另一向置 $B=AC$，有 $u=\langle C,B\rangle_{\rm HS}$。以调和均值加权用 Cauchy–Schwarz，
$$
 u^2\le\frac H2\left(\|B\|_{\rm HS}^2+\int pB^2/q\right).
$$
只需在 $p>0$ 处使用第二项。$\|B\|_{\rm HS}^2=v$，且 $B(x,y)^2\le p_Y(y)\int |A(x,z)|^2 dz$。再积 $p(x,y)/p_X(x)$，第二项至多 $u$。用 $v\le u^{3/2}$ 即得 (1)。

因此 $-\log H\le S_2\le-4\log H$。依[第 61 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/README.md)的量词，以 $na\sim C_0\log R$ 取得 $-\log H\le R^{\delta+o(1)}$，$0\le\delta<3$，则每支撑相 $\Delta\ge(3-\delta)/C_0$。对 $12^3\times6$ 真完整对径片，$H\ge.983926605$ 足够使 $u\ge.93724$，而 $H<.95242568$ 可否决此门槛。中间区域需更精的量。任何一个训练分类器的测试误差只上控最优风险 $H$。正向要做下控。

## 2　正向证书与未读前缀

**共同试验律。** 在 $P,Q$ 都支持的区域选归一密度 $w$，令 $D_P=\int w^2/p$、$D_Q=\int w^2/q$。则
$$
 H=\sup_w \frac{2}{D_P+D_Q}.                                      \tag{2}
$$
对 $\int w=1$ 用加权 Cauchy–Schwarz，最优 $w\propto pq/(p+q)$。若不相交则右端按零处理。可按同一前缀表构造一个中间律 $W$。令 $D_P(i)$ 只读前 $i$ 项，逐级积分恰有
$$
 \frac{D_P(i)}{D_P(i-1)}=
 1+E_{\zeta_{i-1}}\chi^2(W_i(\cdot\mid h)\Vert P_i(\cdot\mid h)),
 \qquad d\zeta_{i-1}=\frac{w_{<i}^2}{D_P(i-1)p_{<i}}\,dh .          \tag{3}
$$
$Q$ 另用自己的前缀权。若两组对数增量之和分别有上端 $B_P,B_Q$，则 $S_2\le4\log[(e^{B_P}+e^{B_Q})/2]$。必须用同一个完整 $W$。分开各取 $P,Q$ 会对任何分离模型都给零费用。试验也可在扩充空间上做，前提是两种扩充律投到正确的两片律，边缘化会降低两项费用。当前没有证明 Wilson 物理序列的统一上端。

**逐前缀门槛。** 令 $\ell_i=\log(p_{\le i}/q_{\le i})$，使用有限条真实条件密度，包括最后一项完整片。对 $b\ge0$ 写 $A_b=\{\max_i\ell_i\le b\}$。则
$$
 e^{-2b}P(A_b)^4\le u\le2[P(A_b)+e^{-b}].                         \tag{4}
$$
左边用 $\int\sqrt{pq}\ge e^{-b/2}P(A_b)$ 和第一节。右边在 $A_b$ 上用调和均值至多 $2p$，外部用 $2q$。按首次越过 $b$ 的互斥前缀求和，$Q(A_b^c)\le e^{-b}$，再用 $u\le H$。特别取 $b=S_2+\log4$ 时 $P(A_b)\ge u/4$。因此只须找到门槛 $b$ 及未越界路径质量的负对数都在目标阶内的族。仅核前几条而不控制余项不能用左边。

## 3　一般正转移中幂四不可提高

取 $r=2^j$，$j\ge1$，在 $\mathbb F_r^6$ 非零向量上选非退化交替双线性型。点数 $N=r^6-1$。当且仅当型值为一时置 $B_{xy}=1$，否则为零。特征二使 $B$ 对称，行和 $d=r^5$，对角线为零。记 $\mathcal L$ 为两向量共线的指示矩阵，$\mathcal J$ 为全一阵。两条独立约束留 $r^4$ 个解，故
$$
 B^2=dI+r^4(\mathcal J-\mathcal L).
$$
取严格正核 $K=r^3 I+B+r^{-6}\mathcal J$。常向量外 $B$ 的谱模至多 $\sqrt d<r^3$，故 $K$ 正定，可除行和变成可逆平稳转移。在其二步圆上 $p=K_{xy}^2/\operatorname{Tr}K^2$，$q=N^{-2}$。每行平方和 $\sim r^6$，对角以外的 $d$ 个大元使 $H\sim r^{-1}$，对角与其余项总共 $O(r^{-6})$。首根 $\sim r^5$，其余 $O(r^3)$，故 $\operatorname{Tr}K^4\sim r^{20}$，$u\sim r^{-4}$。若主张 $u\ge cH^\alpha$ 对全部此类转移成立，任何 $\alpha<4$ 及固定 $c>0$ 都不行。

[代码](check.mjs) 以 $N/(r-1)$ 条直线分解。直线常数空间去第一根后 $B$ 的谱为 $\pm r^2$，两个重数之差为 $-r^3$，因为直线压缩对角为零。每条线内和为零的空间上为 $\pm\sqrt d$，重数相同。$r=2$ 还直接验了 63 点矩阵。此例只约束一般正转移。

## 4　两次误判检查

* **精确反例。** $K=1000I+\mathcal J$，12 个状态，二步圆给 $u=0.0833370292\ldots$。只报常标签时，观测后的 $H=1$。因此对删去的信息没有独立预算时，粗读数的四次方会把极低的纯度报成一。
* **既有 Wilson 数据。** [第 51 轮核验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/audit51/README.md)的普通 $6^3$、$\beta=2.510363$，4 层对径两组三轴绕圈符号，8 层四等分点。按中心、轴置换对称性，Hamming 距离 0 至 3 的汇总为 $(2856,2568,664,56)$，总数 6144。距 $k$ 的有序标号对有 $8\binom{3}{k}$ 种。代入粗表，$H=0.7771201$、$H^4=0.3647141$、$u_{\rm coarse}=0.5947964$。对应[换接式 (5)](SWITCH.md) 用理想粗表后验也只复原 $0.5947952$ 左右的粗表下端。长圆同号四点计数 $578/3072$，按原文 (2) 的完整纯度上端公式，代入值是 $(2856/6144)^2/(8\cdot578/3072)=0.1435546875$。按编号成对删去一链，$H^4$ 减后者仍落在 $[.20881,.24183]$，删一标准误约 .03743。均为回溯代入数，无联合总体区间。原表见 [data.json](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/audit51/data.json)。

## 5　相关文献

$-\log u$ 的一般表形式见 [Cullina、Mittal、Kiyavash 的循环互信息](https://arxiv.org/pdf/1805.03829#page=2)。$1-H$ 是等先验的几何互信息，见 [Yasaei Sekeh 与 Hero](https://arxiv.org/abs/1905.08594)。最优乘积亲和度与首奇异值可对照 [Lapidoth 与 Pfister](https://arxiv.org/pdf/1607.02330#page=11)。先验积分和二分类的一般关系见 [Reid 与 Williamson](https://www.jmlr.org/papers/volume12/reid11a/reid11a.pdf)。独立推导 (1)–(4) 和反向例，未声称文献优先权。

[工具卡](README.md) · [尺度推论](SCALE.md) · [一次换接](SWITCH.md)

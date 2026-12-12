# 一份共同分布能否覆盖所有换接

[系列 382 的第二篇](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf)有一项量词要求，选定同一对嵌入后让它承担一组测试。下面把这个问题放在普通热圆上，用熵、排列和正转移求解。没有调用数域上的比较定理。

## 1　共同中间律的代价

设 $J(x,y)>0$ 是一份热圆完整两片联合密度，取有限字母表，或以概率 Haar 作底、$J$ 在紧空间上连续严格正。取 $m$ 份圆，$\sigma$ 遍历所有排列，写
$$
 P_\sigma=\prod_{i=1}^m J(x_i,y_{\sigma(i)}),\quad
 G_m=\int\prod_{i,j=1}^m J(x_i,y_j)^{1/m},\quad c_m=-\log G_m .
$$
则
$$
 \boxed{\displaystyle c_m=\inf_W\max_{\sigma}D_{\rm KL}(W\Vert P_\sigma),
 \qquad c_2=S_2=-\log u.}                                        \tag{1}
$$
所有 $P_\sigma$ 的几何平均恰是 $G_m$ 的被积函数。归一化后记为 $W_*$。把相对熵在排列上平均，得到 $D_{\rm KL}(W\Vert W_*)+c_m$。在 $W_*$ 下所有代价一样，得到 (1)。两份圆给[原换接](SWITCH.md)，最优分布正是双倍圆上四张等分片的联合分布。取不同的 $W_\sigma=P_\sigma$ 会令每个代价都为零，无法用于 (1)。

归一代价 $c_m/m$ 随 $m$ 不减，且对任意 $\alpha,\gamma$ 有
$$
 \frac12 S_2\le\frac{c_m}{m}\le D_{\rm KL}(\alpha\otimes\gamma\Vert J),
 \qquad m\ge2 .                                                     \tag{2}
$$
为证单调性，在 $W_*$ 上成对删掉 $x_i,y_i$，保留其余对。所有边缘对两个方向各自置换不变。每份边缘相对恒等排列的 KL 不小于 $c_{m-1}$。另一方面用关于 $\prod J(x_i,y_i)$ 的 KL 链式法则，把删除后各项求和，每个条件项出现 $m-1$ 次。少给条件时对固定参照的平均 KL 只会下降。得 $m c_{m-1}\le(m-1)c_m$。最后选 $W=(\alpha\otimes\gamma)^{\otimes m}$ 即得上端。

**只比较两个排列时。** 任两排列的亲和度等于相对排列各循环的 $\operatorname{Tr}(CC^*)^j$ 的乘积，$C=\sqrt J$ 逐元开根，$j$ 为循环长度，直接按点积分。用非负特征值 $\lambda_i$、$\sum\lambda_i=1$，在权 $\lambda_i$ 下对 $x^{j-1}$ 用 Jensen，得 $\sum\lambda_i^j\ge u^{j-1}$。长为 $m$ 的单循环有
$$
 u^{m-1}\le Z_{mn}/Z_n^m\le u^{m/2}.
$$
此处 $n$ 是原短圆格步，后一个上端由幂范数单调性。局部交换与同时优化全部排列的代价应分开。

## 2　接原有前缀预算

令 $\rho$ 是左边缘，$p_x$ 为右片给定左片后的密度，
$$
 w=E_{x,x'\ {\rm iid}\sim\rho}\operatorname{Aff}(p_x,p_{x'}),\qquad
 u=E\operatorname{Aff}(p_x,p_{x'})^2 .
$$
有 $w\ge u$，且[第 64 轮 (17)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/PREFIX.md) 给 $w\ge 1-C_{\rm pre}$。对每个有限 $m\ge2$，
$$
 \boxed{\ [1-(m-1)(1-w)]_+\le G_m^{1/m}\le\sqrt u.\ }              \tag{3}
$$
上端来自 (2)。下端取 $x_i$ 独立同律 $\rho$，$B(x)=\int\prod_i p_{x_i}(y)^{1/m}\,dy$，有 $G_m=E B^m$。逐 $y$ 取 $t_i=\sqrt{p_{x_i}(y)}$，使用
$$
 \frac1m\sum t_i^2-(\prod t_i)^{2/m}\le\sum_i(t_i-\bar t)^2 .
$$
这是 [Aldaz 的尖锐均值不等式](https://rgmia.org/papers/v15/v15a29.pdf)的等权上端。直接证明可把 $\sum t_i^2$ 定为一，最大化 $(\sum t_i)^2-m(\prod t_i)^{2/m}$。边界用 Cauchy 得至多 $m-1$。内部驻点每个 $t_i$ 满足 $\lambda t_i^2-(\sum_j t_j)t_i+(\prod_j t_j)^{2/m}=0$，$\lambda$ 恰是目标函数。只有一个根值时目标为零。若有两种正根 $r,s$ 且 $r$ 出现 $k$ 次，则 $\lambda=(kr+(m-k)s)/(r+s)\le m-1$。积分并取期望，得 $1-EB\le(m-1)(1-w)$，再用 Jensen。

在 $12^3\times6$，若真有 $C_{\rm pre}\le.03243$，则 $m=31$ 时 $G_m^{1/m}\ge.02710$。只用 $u\ge.93724$ 时，$m=16$ 给 $\ge.05860$。它们是可传递的下端，未表示已经量到，也未表示到下一阶就会失败。

[第 61 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/MEASURE.md)的三维 $\mathbb Z_2$ 小格可复算一项新量。给 32 点原矩阵 $K=T^{n/2}$，逐个三元组把
$$
 G_3=\frac{\sum_{i,j,k}[\sum_y(K_{iy}K_{jy}K_{ky})^{2/3}]^3}{(\operatorname{Tr}KK^*)^3}
$$
的每个立方根以整数夹住。$n=4$ 时 $u=0.85004423232\ldots$，$G_3=0.72243142311\ldots$。比较时要用 $-\log u/2$ 和 $-\log G_3/3$。五个圆长均通过 (3) 中以 $u$ 代 $w$ 的较弱下端及上端。程序用整数做不等式比较。

## 3　无限多项共用的代价会改变问题

在有限的 $a\times b$ 字母表上，设 $J$ 严格正，令 $R(J)=\min_{\alpha,\gamma}D_{\rm KL}(\alpha\otimes\gamma\Vert J)$。在 $G_m$ 中按 $x,y$ 两列各自的经验分布分组。每对直方图的排列数至多是两份熵之和乘 $m$ 后的指数。该组贡献至多 $e^{-mR(J)}$，因此
$$
 R(J)-\frac{(a+b-2)\log(m+1)}m\le c_m/m\le R(J).                 \tag{4}
$$
若字母数随细化失控，不可直接换限。

**严格正转移反例。** 取素数 $r$ 和 $\mathbb F_r^3$ 的一维子空间共 $N=r^2+r+1$ 个。两向量内积零时记 $B_{ij}=1$，否则为零。每行 $d=r+1$ 个一，且 $B=B^\top$、$B^2=r I+\mathcal J$，因为相异两点的公共正交方向只有一个。$\mathcal J$ 为全一矩阵。置
$$
 b_0=\lceil\sqrt r\rceil+1,\quad\epsilon=2^{-N^6},\quad
 K=b_0 I+(1+\epsilon)\mathcal J-B .
$$
$K$ 严格正且正定，常向量外的本征值为 $b_0\pm\sqrt r$ 中的值，可以除以公共行和。取二步圆 $J_{ij}=K_{ij}^2/\|K\|_{\rm HS}^2$。首根 $\sim N$，其余平方和 $O(Nr)$，故 $u\to1$。

然而 $R(J)=\log r+O(1)$。任取乘积试验律，令两侧概率至少 $N^{-2}$ 的点集为 $S,T$。若 $S\times T$ 含 $i\ne j$ 的正交对，该格在试验律下至少 $N^{-4}$，真概率至多 $\epsilon^2$。合并其它格并用二点熵至多 $\log 2$，得到 KL 至少 $2N^2\log2-\log2$。否则 $S\times T$ 里至多有对角正交对。用 $B$ 在常数外的范数 $\sqrt r$ 得
$$
 \frac dN |S||T|\le(\sqrt r+1)\sqrt{|S||T|}.
$$
故该矩形真质量至多
$$
 B_r=\frac{(1+1/N)^2N^2 b_0^2/d^2+N(2(1+1/N)b_0+b_0^2)}
                {N(N-d)}=O(1/r).
$$
而试验质量至少 $(1-1/N)^2$。二点 KL 下端为 $(1-1/N)^2\log(1/\min(1,B_r))-\log2$。反向取 $\lfloor N/(2d)\rfloor$ 行和所有未与这些行正交的列，至少剩 $N/2$ 列，矩形内每点的 $K$ 均至少一。取矩形均匀律即给 $\log r+O(1)$ 上端。

取 $r=65537$，核验程序只用整数维数和谱界，得到 $u>.99993$，$B_r<1/30000$，进而 $R(J)>9.6$。当 $m=r^3$ 时 (4) 的误差趋零。即使两份圆的纯度逼近一，要求同一份证书兼容越来越多排列，归一代价仍可发散。它反驳的是一般正转移上的量词外推。真实 Wilson 的结构能否排除这种情形仍需另证。

[工具卡](README.md) · [论文到方法](METHODS.md) · [原格范围](SCALE.md)

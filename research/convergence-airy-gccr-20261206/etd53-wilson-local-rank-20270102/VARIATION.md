# VA · 将整条加倍链换成逐档局部盒，误差按档结算

**PROVED-DRAFT / CONDITIONAL** · 记号及条件同 [CB](CUBE.md)。$A_L(j)=2j^4[p(j,L)-p(2j,L)]$，$\mathcal P(a)=\sum_{i<M}[a_{i+1}-a_i]_+$，$j_i=2^i j_0$，$J=j_M\asymp n$，三个空间边各为 $L_k\asymp n$。对任意两列，$|\mathcal P(a)-\mathcal P(b)|\le 2\sum_{i=0}^M|a_i-b_i|$。

## VA1 · 每档四只盒检查空间截断的代价

取整数 $4\le h\le\min L_i$，令
$$
 a_h(j)=2j^4[p(j,h^3)-p(2j,h^3)],\qquad
 b_h(t)=p(t,h^3)-p(t,(2h)^3).
$$
由 [CB](CUBE.md) 三轴插值，$0\le p(t,h^3)-p(t,L)\le8 b_h(t)$。先保留符号再合并，得到
$$
 -16j^4 b_h(2j)\le a_h(j)-A_L(j)\le16j^4 b_h(j). \tag{VA1}
$$
可对每档单独选择 h。若 $h\ge j$，令 $C_j=16\log Z(j^4)-\log Z((2j)^4)$，$K_j=j^4[p(j^4)-p_\infty]$，则
$$
 |a_h(j)-A_L(j)|\le 6(j/h)K_j\le6(j/h)C_j .
$$
将任意一条空间边由 h 延长至无限的压力差至多 $(j/h)[p(j^4)-p_\infty]$，t 取 j 或 2j 都成立。两种误差取较小者即可。h 无法缩小时可直接取原矩形并记零误差。

## VA2 · 等价的逐档压力差判据

令 $d=M-i$，$H_i=(1+d)^2$，$h_i=H_i j_i$，$r_i=\min(j_i,\min_k L_k)$，$b=\max(1,J/\min_k L_k)$。此处允许 h 大于原边长。定义
$$
 X_i=j_i^4[p(j_i,h_i^3)-p(h_i^4)],\quad
 Y_i=j_i^4[p(j_i,\infty^3)-p_\infty],\quad
 W=\sum_{i=0}^M\frac{C_{r_i}}{(1+M-i)^2}.
$$
若有锚点 $A_L(j_0)=O(1)$，且沿共同裸参数的每条链 $W=O(1)$ 一致成立，则
$$
 \boxed{\quad\mathcal P(A_L)=O(1)\quad\Longleftrightarrow\quad
 \mathcal P(X)=O(1).\quad} \tag{VA2}
$$
右侧每档只有两只盒，最长边是当前尺度乘距末档步数加一的平方。W 只用立方盒，在短档容许稀疏尖峰。不能省去 W 直接使用这个结果。

证明。$0\le X_i,Y_i\le b^4K_{r_i}$。由三轴、四轴分别延长，
$$
 |X_i-Y_i|\le4 b^4 K_{r_i}/H_i .
$$
这是两个非负损失之差。类似地，包括 $i=M$ 在内，令 $j_{M+1}=2J$ 并照式定义 $Y_{M+1}$，则
$$
 |A_L(j_i)-(2Y_i-Y_{i+1}/8)|\le 6 b^5 2^{-d} K_{r_i}.
$$
左边的非负误差来源是分别在 j 和 2j 延长三条空间边。因 $2^{-d}(1+d)^2\le 9/4$，两行误差各自有界可和。$Y_M,Y_{M+1}=O_b(W)$，故可将 $Y$ 换成 X，并设 $X_{M+1}=0$，只付 $O_b(W)$ 的总绝对误差。

令 $U_i=2X_i-X_{i+1}/8$。有符号的差分要求检查起点。若有锚点 $A_L(j_0)=O(1)$，则反向递推 $X_i=U_i/2+X_{i+1}/16$ 在 $\mathcal P(U)=O(1)$ 时给一致上界；反过来仅 $\mathcal P(X)=O(1)$ 并不足以由有符号的 U 控制 $X_0$。这里还要用 $U_0=O(1)$ 和 $X_1\le X_0+\mathcal P(X)$，得 $X_0=O(1)$。于是
$$
 \mathcal P(U)\le 2\mathcal P(X)+(\mathcal P(X)+X_0)/8,\qquad
 \mathcal P(X)\le \tfrac12\mathcal P(U)+\tfrac1{16}\mathcal P(X).
$$
第二式使用 $X_M\ge0=X_{M+1}$。这就证明有锚点的结论。锚点取 [ETD52 DY2](../etd52-dyadic-wilson-spectrum-20270101/DYAD.md) 的首档，或单独验证。X 在末档为零，末端总量保证来自 W。在 $W=O(1)$ 下，CB 对 $E=O(1/n)$ 的全谱计数已经在末档有界；VA2 处理的是更强的全程正变差。

## VA3 · 真场上可直接支付的一段，以及不预设 W 的缩盒

取 $\beta\asymp\log n$，$R,H_+$ 依 [ETD52 SH](../etd52-dyadic-wilson-spectrum-20270101/SHIFT.md)。有
$$
 K_j\le
 \begin{cases}
 C j^4\log(e\beta),&4\le j<2R,\\
 C (j/H_+)^3,&j\ge2R .
 \end{cases}\tag{VA3}
$$
第一行对每条键限制到单位元附近半径 $\beta^{-1/2}$，概率 Haar 至少 $c\beta^{-3/2}$，每面亏损至多 $C/\beta$。第二行依赖 SH、DY 的已写草稿。以偶 $u\asymp H_+$ 为锚，在任意三个横向长度均至少 $2R$ 时，$F(u)/V\le\mathcal D(u)/V=O(H_+^{-3})$。将 $j^4$ 的各方向依次延长到无限，单轴压差 $F(j)/(jV)\le C/(jH_+^3)$，已无限的方向用有限逼近。四项相加即得。$C_j\le16K_j$。

因此 W 中 $j_i<2R$ 的全部和无须假设，至多
$$
 O(R^4\log(e\beta)/(\log n)^2)
 =O(\beta^{-2/3}[\log(e\beta)]^{7/3})=o(1).
$$
同理将分界推到 $j_i\le H_+\beta^\eta,\ 1/4<\eta<2/3$，增加量 $O(\beta^{3\eta-2})=o(1)$。这仅支付 VA2 的换盒误差，未证明 X 的正变差已覆盖这个更大窗口。

另取任意 $2R\le J'\le\min L_k$ 与一条不超过 $J'$ 的加倍子链，短于 $2R$ 部分先略。固定 $\epsilon>0$，逐档取
$$
 h(j)=\lceil j (j/H_+)^3 (J'/j)^\epsilon\rceil.
$$
若超过最短空间边便沿用原盒。由 VA1 与 VA3，所有替换导致的正变差改变量之和上界为 $O_\epsilon(1)$。可把 h 再乘发散因子使误差趋零。取 $0<\epsilon<4$ 则 $h(j)$ 最大约 $(J')^4/H_+^3$。故 $J'=o((nH_+^3)^{1/4})$ 时可将该段全部换到边长为 $o(n)$ 的盒，仍可选缓慢发散因子。此结论不依赖 W。对更短档可用第一行按同法取 $h(j)=\lceil j^5\log(e\beta)(J'/j)^\epsilon\rceil$，例如取 $\epsilon=1$。对数宽只针对 [FL](FLOW.md) 的时间方向删管，不能把这里的空间窗口也改成对数宽。

## VA4 · 现场判停

1. 同一裸作用取 [CB3](CUBE.md) 的重叠求积区间。先算 C 以及 VA1 的两个 b。比较两种上端，若 b 的实测更紧，无需先证明整条 W。
2. VA2 使用同一批短档和长档，分开报告 W 与 X 的正变差。对 X 的符号检验，给某档与下一档联合区间求差。若累计下端发散且 W 有统一上端，原正变差也发散。单次有限样本无法判发散。
3. 控制 W 后要继续估计 X 的变差。非负有界序列如 $1+\frac14(-1)^i$ 已说明只看水平值不够。这是序列层面的失效例，并非 Wilson 反例。

[cube.py](cube.py) 核对 VA1 及 VA2 用到的逐档误差、正变差和尾端。

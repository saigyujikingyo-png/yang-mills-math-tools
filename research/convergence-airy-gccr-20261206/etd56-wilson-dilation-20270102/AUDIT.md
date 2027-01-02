# GA · 一次低值能否控制其后的全部物理尺度

**PROVED-DRAFT，条件判据。** 沿用 [ETD55 IR1](../etd55-wilson-local-transplant-20270102/RATE.md) 的正周期、完整重数、同一裸轨道与每个固定物理边上的 $C^+(R)<\infty$。不要求截止极限唯一。下述推导只用正传递、四轴单调性、[EN4](../etd55-wilson-local-transplant-20270102/ENTROPY.md) 和 [UV3](../etd55-wilson-local-transplant-20270102/LIMIT.md) 的子列部分。

## GA1 · 结论

写 $\sigma=\sigma(C^+)=\sigma(S^+)$，$m_*$ 是先加细后扩盒的全谱间隙下极限。对任意固定 $b>1$，令
$$
 D_b^+(R):=\limsup_N\big[(k/j)^4\log Z_N(j^4)-\log Z_N(k^4)\big],
 \quad j=\lfloor nR\rfloor,\quad k=\lfloor nbR\rfloor .
$$
$b=2$ 时也可取 $k=2j$，由 UV3 得 $D_2^+=C^+$。若 $m_*>0$，以下两者必居其一。

1. $\sigma=m_*$，因而 $C^+$ 指数衰减。
2. $\sigma=0$，并且对每个固定 $b>1$ 均有
$$
 \liminf_{R\to\infty}\frac{D_b^+(R)}{R}
 \ \ge\ \frac{b^4-b}{3}\,m_* . \tag{GA}
$$

由 $D_b^+(R)\le b^4R^4Q^+(R)$，第二种情形还要求 $\liminf R^3Q^+(R)\ge m_*/3$，此处固定 b 先取下极限，再令 b 发散。

特别地，若 $\liminf C^+(R)/R=0$，就有 $\sigma=m_*$，包括 $m_*=0$。相比 IR3 的 $C^+=o(R)$，只需一列任意稀疏的大盒。对 $m_*>0$，严格低于 $(14/3)m_*$ 的下极限也够。此处的“低值”需要固定的严格余量和充分大的物理尺度，普通单次有限格测量不能认证。未证明 Wilson 场满足低值条件或 $m_*>0$。

## GA2 · 早时热迹只付压力差

沿任一局部一致收敛的截止子列，记压力和热熵极限为 $Q,S$。固定 $0<A<B<H<m_*$，允许 $m_*=+\infty$。固定 $p>1$，写 $a=1-1/p$，定义
$$
 L_p(y)=\frac{y^3}{p-1}[Q(y/p)-Q(y)].
$$
对所有充分大 y，若 $L_p(y)\le B$，则 $S(y)\le M e^{-c y}$，常数及起点与所取子列无关。

证明。取 $j=\lfloor ny\rfloor,t=\lfloor ny/p\rfloor$，在同一 $j^3$ 空间截面上取首根归一的对数热迹 F。记 $u=t/j$、$x_i=jE_i$、$\mu_i=e^{-x_i-F(j)}$。**保留热权的归一分母。** 由 $1+F(j)\le e^{F(j)}$ 得 $F(j)\le(1+F(j))(1-e^{-F(j)})$。对 $0<\delta<1-u$，
$$
 \begin{aligned}
 S_j &\le \sum_{i\ge1}\mu_i[1+x_i+F(j)]\\
 &\le \delta^{-1}\exp\{F(t)-uF(j)-(1-u-\delta)x_1\}.
 \end{aligned}
$$
最后一步用 $(1+z)e^{-\delta z}\le1/\delta$ 于 $z=x_i+F(j)$，且 $F(j)\ge0$。把短时间盒的三条空间边同时缩至 t 即得
$$
 F(t)-uF(j)=t j^3[\pi_N(t,j^3)-\pi_N(j^4)]
 \le t j^3[\pi_N(t^4)-\pi_N(j^4)].
$$
右端沿子列趋于 $ayL_p(y)$。每个充分大 y 都有 $\liminf_N n E_1\ge H$，无需一个对 y 一致的截止起点。取 $0<\delta<a(1-B/H)$，则
$$
 S(y)\le \delta^{-1}\exp[-\{(a-\delta)H-aB\}y].
$$
这个有限格上界中的差值直接消去了同一空间截面的首根。它比只用 $F(t)$ 的估计更适合向外继续推。

## GA3 · 连续延拓排除后来的反弹

令 $p^3 A<B$。若某充分大 $y_0$ 有 $L_p(y_0)\le A$，则该极限曲线对全部 $y\ge y_0$ 都满足 $S(y)\le M e^{-cy}$。

若存在首次升至 B 的点 z，GA2 在 $[y_0,z]$ 上适用。按 EN4，
$$
 L_p(z)=\frac{4z^3}{p-1}\int_{z/p}^{z}S(v)v^{-5}dv .
$$
积分在 $v<y_0$ 的部分仅在 $z<py_0$ 时存在，贡献至多 $(z/y_0)^3 L_p(y_0)\le p^3 A$。余部贡献至多 $M(p^4-1)e^{-cz/p}/[(p-1)z]$。起点充分大即与 $L_p(z)=B$ 矛盾。只要求 L 连续，未对上包络求导。

## GA4 · 大窗口中找一次低值

若 (GA) 对某 b 失败，取 $0<A<B<H<m_*$ 使 $\liminf D_b^+(R)/R<A(b^4-b)/3$。令 $p=b^{1/d}$，选一个充分大的**固定**整数 d，使 $p^3 A<B$，且
$$
 \liminf D_b^+(R)/R
 < A(b^4-b)\frac{p-1}{p^3-1}.
$$
取一次满足此严格上界且超过 GA2–3 统一起点的 R。对任一极限曲线，写 $y_i=p^i R$。若所有 $L_p(y_i)>A$，$1\le i\le d$，则
$$
 D_b^+(R)\ \ge\ b^4 R^4[Q(R)-Q(bR)]
 > A R(b^4-b)\frac{p-1}{p^3-1},
$$
矛盾。因此每条曲线都在不迟于 $bR$ 处启动 GA3。低值点可随子列改变。任给 $y\ge bR$，沿实现 $S^+(y)$ 的子列再用 UV3、EN4 抽取，便有 $S^+(y)\le M e^{-cy}$。IR1–3 给正率、全列亚线性及 $\sigma=m_*$。这也解释了为何不能把不同截止子列上各自取到的局部最大值直接相加。若 $m_*=0$，IR1 已给等率。

## 回查范围

EN2 的混合差分望远镜逐项代价为 $B(h/j)^2$ 与 $B(h/j)^2/2$，放大到末档仍在 $[j,3j]$。EN3 中按 EN1 将余项写为 $(q^4-1-4v)(K_j-S_j)$，用 $|K_j-S_j|\le4M$，故 $96M+44M=140M$ 恰够。IR2 的积分须逐子列使用，UV3 的等连续性仅在 $R>0$ 的紧集上使用。未发现会推翻 EN2–4 或 IR1–3 的问题。本轮没有独立认证 UV1–2 的外部前提，也未做形式化验证。

[audit.py](audit.py) 检验含重复根的有限热权上界、平移消去、窗口积分和几何级数系数。

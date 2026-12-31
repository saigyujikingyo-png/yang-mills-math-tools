# 不留记录的长矩形与长网格

只在四维普通各向同性周期基本 \(SU(2)\) Wilson 场上工作，正键概率 Haar，面权 \(\exp[\beta(\Re U_p-1)]\)，\(\Re U=\operatorname{Tr}U/2\)。\(g=G_3(0)\) 的图拉普拉斯与 [H1](../physical-tube288/README.md) 相同。所有条件平均都对这一份原场取。下文没有改变作用、边序或周期。

## 1　结论

设 \(a,b\ge\lfloor\beta\rfloor\)，\(N_{\min}\ge4\max(a,b)\)。置
\[
 r=a/\beta,\quad s=b/\beta,\quad n\asymp\beta^{1/12},\quad p=2(a+b),
 \qquad q_j=\exp[-j(j+2)gp/(2\beta)] .
\]
对每个固定最高权 \(j\ge1\)，若 \(r+s\le n\)，有
\[
 \left|q_j^{-1} E\frac{\chi_j(H_{a,b})}{j+1}-1\right|
     \le C_j\left[\frac{r+s}{n}+\frac{(rs)^2}{n}\right].                  \tag{U1}
\]
这里 \(n\) 取不超过 \(\lfloor\beta\rfloor^{1/12}\) 的最大奇数。对正方形 \(a=b\)，置 \(\tau=b/\beta\)。当 \(1\ll\tau=o(\beta^{1/48})\)，
\[
 E\Re H_{b,b}= e^{-6g\tau}(1+O(\tau^4\beta^{-1/12})) .
                                                                         \tag{U2}
\]
长方形只需 \(rs=o(\beta^{1/24})\) 即有相对等价。粗边长度可为任意整数。以下的条件加强同时给出无记录网格检测的下侧。

## 2　把外周的每个热因子先除掉

沿两轴将每条边均衡分成长度在 \([d,2d]\) 的整段，\(d=\lfloor\beta\rfloor\)。用两张划分的直积剖分矩形。在**整个小网格**各边同时放开 [Mesh §1](../physical-tube288/Mesh.md) 的纵管，半宽 \(L=\lfloor n/32\rfloor\)，每段两端各留 \(2L+4\) 根。其余原键为 \(O\)。允许同时放开别处同样的管，只要求不共面且局部树、锚、端路均可读。写 \(M\) 为外周正序中心积，每根活动步用 [R4](../physical-tube288/Rows.md) 的单位中心，其余用原键。反读取逆。

对一个活动步 \(h\)，\(G_L=[(6I-\operatorname{Adj}_{[-L,L]^3})^{-1}]_{00}\)，记
\[
 z=\exp[-j(j+2)G_L/(2\beta)],\quad
 B_h=E[\pi_j(h)\mid O]/z,\quad U_h=\pi_j(m_h).
\]
则对每个 \(k\ge1\)，有
\[
 \big\|\,\|B_h-U_h\|_{\rm op}\,\big\|_{L^k}
          \le C_j n^{7/2} k^{3/2}\beta^{-3/2}.                      \tag{U3}
\]
给出增长阶的依据。[Time §1](../physical-tube288/Time.md) 的双曲余弦界对所有实参数成立，给每根树规键弦距 \(L^k\) 范至多 \(C\sqrt{nk/\beta}\)，因为只拼有界只数的单位宽短条。也可用 [Twist S4](../physical-tube288/Twist.md) 对单步单路径。R2 的余项逐点受有限个弦距平方控制，故 \(L^{2k}\) 范至多 \(Cnk/\beta\)。截断对数及其给定 \(O\) 后的中心化量在 \(L^{2k}\) 中都至多 \(C\sqrt{nk/\beta}\)。条件 Jensen、Hölder、\(G_D\) 行和 \(O(n^2)\) 给 R3 的 \(L^k\) 误差 \(C n^{7/2} k^{3/2}\beta^{-3/2}\)，导数的 \(\beta^{-1}\) 倍误差也被吸收。R4 的三阶 Taylor 余项及截断例外都由弦距三次矩支付，固定 \(j\) 时 \(z^{-1}\) 有界，得到 U3。逆读取伴随。其间只用局部截面，未限制整环长度。

令 \(J\) 为外周活动步数，\(D=\sum_h\|B_h-U_h\|_{\rm op}\)，只对外周活动步求和。不假设这些随机误差独立。按 Minkowski 与 \(\beta\asymp n^{12}\)，
\[
      \|D\|_k\le C_j (r+s)n^{-5/2}k^{3/2}.
\]
取 \(k=K_j n\) 并选足够大的固定 \(K_j\)，除概率 \(e^{-K_j n}\) 外 \(D\le C'_j(r+s)/n\)。给 \(O\) 后各步的条件积分独立，故 \(z^{-J} E[\pi_j(H)\mid O]\) 是各 \(B_h\) 与保留酉因子的有序积。它与 \(\pi_j(M)\) 的算子范差在好集上至多 \(e^D-1\)。坏集上用整积范数 \(\le z^{-J}\le e^{C_j(r+s)}\)。此处 \(K_j\) 只需大于后一指数的系数加二。又
\[
 |\log(z^J/q_j)|\le C_j\big[(r+s)/n+(r+s)n/\beta\big]\le C_j'(r+s)/n
\]
由 \(g-G_L=O(1/n)\) 和每段 \(O(n)\) 根留白。合并得
\[
 E\left\|q_j^{-1}E[\pi_j(H)\mid O]-\pi_j(M)\right\|_{\rm op}
                   \le C_j (r+s)/n.                              \tag{U4}
\]
若只求 \(r+s=o(n)\)，取 \(k=n\) 已够。U4 可逐只用于任意多预定外周，完全无需对总表作高概率并集。

## 3　共边在中心表中精确消去

对每个小胞 \(C\)，\(M_C\) 只读同一张中心表。由 [Sharp B6–7 的第二种输入](../physical-tube288/Sharp.md)，
\[
                         E|1-M_C|^2\le C/n .                      \tag{U5}
\]
直接复核时，各小胞最长边 \(d'\in[d,2d]\)，[Reset C1](../physical-tube288/Reset.md) 给原环实部下端 \(e^{-3g p_C/(2\beta)}-C/n\)。在共同的 \(n\) 管上用 U4 于 \(j=1\)，小胞的热因子有固定正下端，故 \(1-E\Re M_C\le C/n\)。这就允许每个小胞原下端使用自己的 \(n(d')\)，同时中心共用完全相同的剖分。放开邻胞的管不改变局部条件核。

从矩形一角到对角的两条边界路径，逐个相邻交换水平段与竖直段，每格交换一次。单位四元数双边乘法保弦距，交换代价恰为 \(|1-M_C|\)。没有复制共享边，也没有对各胞独立性作假设。因此
\[
                  \|1-M\|_2\le C rs/\sqrt n .                     \tag{U6}
\]
由张量提升及 \(SU(2)\) 字符为实，
\[
 0\le 1-\chi_j(M)/(j+1)
 =\|I-\pi_j(M)\|_{\rm HS}^2/[2(j+1)]\le j^2|1-M|^2/2 .
\]
U4–6 给出 U1，且左端可加强为
\[
 E\left|q_j^{-1}E[\chi_j(H)/(j+1)\mid O]-1\right|
   \le C_j\left[(r+s)/n+(rs)^2/n\right].                          \tag{U7}
\]
对任何子记录仍真。若保留原角框架读全矩阵，则同一相对误差在平均算子范中为 \(O_j((r+s)/n+rs/\sqrt n)\)。

## 4　网格下侧无需管外符号

沿 [Long LQ1–2](../physical-tube288/Long.md) 的 \(D\in\{2,3,4\}\) 维粗网格，边长为 \(b+o(b)\) 且一致，\(M_0\) 为各轴同阶点数，\(\tau=b/\beta\to\infty\)。在
\[
 \tau=o(\beta^{1/48}),\qquad
 \tau\le (1-\epsilon)D\log M_0/(12g)
\]
下，只看无记录的粗环迹表，相对独立 Haar 粗边的对应迹表，TV 趋一。上侧照 LQ2 作数据处理即可。下侧选取 \(J_0\asymp M_0^D\) 个同向顶点不交的粗方环，按 §2 放开其局部小格网管并取共同记录。可直接在整张粗网上按各轴均衡细分。若最小周期仅有 \(4b\)，U5 在小胞仍有充分提升空间，大环只用组合同边消去及局部核。不同选中环的外周活动键不共面。

令
\[
 S=\sum_i\Re Y_{\square_i},\qquad Q=\sum_i e^{-3g p_i/(2\beta)} .
\]
\(Q\) 完全确定。由 U7 及三角，\(E|E[S\mid O]-Q|=o(Q)\)。条件独立给 \(E\operatorname{Var}(S\mid O)\le J_0\)。独立 Haar 模型上 \(ES=0,\operatorname{Var}S\le J_0\)。由于 \(Q^2/J_0\ge J_0 e^{-(12g+o(1))\tau}\to\infty\)，只需以 \(Q/2\) 划分两律。统计量不含 \(O\)、符号或随机权重。这里的共同记录仅供证明，和 LQ6 留出长端段的记录不同。没有从 LQ6 的绝对值不等式去掉符号。

本页只刻画有限格裸 Wilson 读数的相对渐近及统计检测，没有取物理连续极限或给出物理质量、刚度判断。

## 5　加强与复算

[Wider D1–9](Wider.md) 把正方形的相对等价推到 \(\tau=o(\beta^{1/24})\)，相对误差 \(O(\tau^4\beta^{-1/6})\)。[Window W1–7](Window.md) 给临界窗口的精确 TV 和双向熵。两份推导可直接合用。

在本目录用标准 Python 运行 `python3 -B laws.py`。脚本用三次多项式精确的八点球面积分核对相邻两方环的基本表示标架投影、共享边的正交支撑二矩，以及任意非交换边表的逐胞换序。此复算不模拟 Wilson 场，不代替概率估计。

[Combine B1](Combine.md) 将 Wider 的小胞锚点代入主稿 Window 的双轴凸性。得到无长度上限的对数误差界。正方形的指数首项适用于 \(\tau=o(\beta^{1/6})\)，相对等价及无记录临界窗适用于 \(\tau=o(\beta^{1/12})\)。

[Resolvent E1–8](Resolvent.md) 用条件四阶矩和局部线性化将 \(n\) 提高到 \(\asymp(\beta/\log\beta)^{1/5}\)。独立剖分相对等价覆盖 \(\tau=o(n^{1/4})\)。合用主稿双轴凸性时，周界指数首项覆盖 \(\tau=o(n)\)，相对等价及临界窗口覆盖 \(\tau=o(\sqrt n)\)。

另用 NumPy 运行 `python3 -B resolvent_check.py`。两角周期非线性模型取 \(A_i=\sin x_i\) 以便全空间直接积分，\(B\) 非对称。E4 两条恒等式的最大逐项残差分别为 \(5.07\times10^{-16},2.80\times10^{-17}\)。开盒边长 5、9、17、33 时，点源至均匀面的平均步数除以盒边长依次为 0.986、1.057、1.094、1.112。此脚本仅核对矩阵次序及电流量的数值定义。

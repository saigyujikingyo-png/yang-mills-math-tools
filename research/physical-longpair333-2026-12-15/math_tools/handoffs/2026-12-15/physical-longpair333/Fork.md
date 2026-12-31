# 三向压强何时必须回到热秩的平方根尺度

2026-12-31。承接 [Actual (1)](Actual.md)、[相反斜缝 (1)–(2)](Gapseam.md)。这里用普通 S1 全尾、相容实表和 [#108 P1](../../2026-12-14/physical-windcheck108/PRESSURE.md) 的**全部**前件，反设无严格有限初值。读原来的二幂层 \(u_j=2^j u_0\)，令 \(X_j\) 始终是空间 \((4,8,32)\) 的热秩。\(p\le b\le a\) 是三、二、一向无限的三项压强。P1 原文依次写作 \(p,q,b\)。

## F1　短段内的必要读数

存在同史常数 \(C,c,\lambda_0>0\)。写
\[
 L(V)=\log(2+V),\quad
 D(V)=\left\lceil C L(V)^2\log(2+L(V))\right\rceil .
\]
若在充分晚的某层 \(j\) 有 \(V=X_j\) 足够大、\(b_j\le\lambda_0\)，则存在**原二幂层**
\[
 \boxed{j\le i\le j+D(V),\quad X_i/V=1+O((1+D(V))/V),\quad
       \sqrt{V}\,p_i\ge c .}                                      \tag{F1}
\]
取首个这样的 \(i\)。对从 \(u_j\) 到 \(u_i\) 的每一个实长度 \(v\)，还有
\[
 b(v)\le b_j+6c D(V)/\sqrt V,\qquad
 a(v)\le\max\{a_j,\ 3 b_j+18cD(V)/\sqrt V\}.                     \tag{F2}
\]
这条结论保留真实层号。它给出在一个可预设的窗口内同时测量的检验，并没有给最初一层 \(p_j\) 相同的下界。

**证明。** [A277.2](../physical-peakrelay277/README.md) 给 \(|X_i-V|\le C_1(1+|i-j|)\)。先将 \(C\) 视为任意固定常数，因而整个窗口 \(X_i\in[V/2,2V]\) 对充分大 \(V\) 成立。由 P1 存在 \(d>0\) 使每个足够晚的二幂层满足
\[
 X_i(p_i+b_i^3)(p_i+b_i^3/\log^2(2X_i))\ge d.
\]
窗口内 \(\log(2X_i)\ge1\)，取 \(c=\sqrt{d/2}/4\)。若所有层 \(p_i<c/\sqrt V\)，则
\[
 b_i^3\ge 3c/\sqrt V .
 \tag{F3}
\]
下文只用 (F3)。对中间的任意实倍率 \(1\le r\le2\)，用 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 的逐轴组合
\[
 p(ru_i)\le r^2p_i,\qquad b(ru_i)\le b_i+2(r^2-1)p_i,\qquad
 b(u_{i+1})\le16b(ru_i).
\]
第三式仅用逐轴非增。因此整个实段上
\[
 p\le4c/\sqrt V,\qquad
 g V^{-1/6}\le b\le b_j+6cD(V)/\sqrt V,\qquad
 g=(3c)^{1/3}/16.                                                 \tag{F4}
\]
这里 P1 只在原层使用。若仅假定到某个首达层前的读数都小，同样给出 (F2) 第一式。第二式由 [Actual (6)](Actual.md) 的 \(a'+2a\le6b\) 积分而得，导数用对数长度。

从左端 \(\lambda=b_j\) 启动。在每个已到达的高度 \(\lambda\) 等待至首次到达 \(.99\lambda\) 或 \(1.01\lambda\)。取 \(2\lambda_0\) 足够小，令 \(m=\lceil\log_2(1/\lambda)\rceil\)。由 (F4) 有 \(m\le C_2 L(V)\)，等候时间的上限为
\(W_\lambda\le C_3 L(V)\log(2+L(V))\)，因为在此带内
\[
 4c/\sqrt V < 2^{-136}\lambda/m^2\le e_\lambda .
\]
故 [相反斜缝 (2)](Gapseam.md) 不许它待满 \(W_\lambda\)。又由 \(b'\le4p\)，本次最多上升 \(16c W_\lambda/\sqrt V<.01\lambda\)，只能到达下边界。到达后以新高度重启。至多 \(C_4 L(V)\) 次下降就违反 (F4)，这里 \(C_2,C_3,C_4\) 可在选取 \(C\) 前固定。最后取 \(C\log 2>2C_3 C_4\) 确保整个过程有足够的对数长度，得到矛盾。若 \(b_j=0\)，仅 (F3) 已矛盾。

以上先在同史实表上取得紧盒常数，再对某个 \(j\) 和其中的每一个量值使用有限菜单。具体地 (F4) 限定了严格正的 \(\lambda\) 下端。[Gapseam](Gapseam.md) 的 (4) 用固定紧盒的统一常数、层增量和相对长度的显式多项式。其解析算子的建造可依赖各张表，使用的缩放圆盘和最终估计统一。若只有“对任一固定高度取子列后排平段”的定性版本，不能作此处的移动选择。没有把先取裸格上的某个分母与先在同史取实表交换。

## F5　对全零动量堆积的含义

在 [A277.4](../physical-peakrelay277/README.md) 假设下，按其 (5) 平移固定层后可取 \(V\to\infty,\ a_j\to0\) 的二幂层。严格有限初值与此不容。故另有一列同史二幂层满足
\[
 X_i/X_j\to1,\quad 0<p_i\le b_i\le a_i\to0,\quad
 \liminf_i X_i p_i^2>0.                                          \tag{F5}
\]
低立方压强且热秩大的层上若能独立证 \(X_i p_i^2=o(1)\)，就能排除此堆积。相较 P1，这项**在可移层的反证中**去掉了 \(b^3\) 成本。此处没有把 P1 降为同层只读 \(p_i\) 的判据。另由 \(p(u_i)\le4^{i-j}p(u_j)\)，初层仍有 \(p(u_j)\ge c\,4^{-D(V)}/\sqrt V\)。

若从一段 \(N\le V/(4(C_1+1))\) 的相邻层中每层起步均有 \(b\le\lambda_0\)，将其分成不交的 \(1+\max_{V/2\le x\le2V}D(x)\) 层小段。每个完整小段至少一个 \(p\ge c/\sqrt{2V}\)，不同小段分别计。没有假定相邻层的读数独立。该密度下界和 (F5) 都没有把辅助热秩还原为传递能隙。对照及尚缺输入见 [入口](README.md)。

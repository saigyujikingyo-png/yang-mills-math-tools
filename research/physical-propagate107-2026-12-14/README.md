# 第 107 轮　从一个短圆的四次迹和六次迹检验低温谱

**本轮结果是有上游条件的充分判据。** 选定同一群和同一物理历史后，只需在每个尺度的一个普通短圆上比较两种幂。允许少数尺度有很大的损失，也允许选一段向后移动的相邻尺度。此前用两种圆长的累计判据在对数界点也能检验。原四维 Wilson 运行是否通过其中任一项仍然开放。

## 1　最小的观测表

取 \(u_n=2^nu_0\)。从下表选一行，空间为 \(u_nS\)，时间长为 \(u_n\)。下标的三个数字是边长倍率的二进指数。

| 空间编号 | \(S\) | 四体积除以 \(u_n^4\) |
|---|---|---:|
| 122 | \(2,4,4\) | 32 |
| 123 | \(2,4,8\) | 64 |
| 124 | \(2,4,16\) | 128 |
| 125 | \(2,4,32\) | 256 |
| 235 | \(4,8,32\) | 1024 |

在原格用普通圆对径两片的联合密度逐点开根，所得积分算子记 \(A_n\)。各迹先按原限序进入同一实表。若 \(K_n(t)\) 是同空间、时间 \(tu_n\) 的首能归零全热迹，则
\[
 r_n=\operatorname{Tr}A_n^4=\frac{K_n(2)}{K_n(1)^2},\qquad
 s_n=\operatorname{Tr}A_n^6=\frac{K_n(3)}{K_n(1)^3}.
\]
实际只需同一个短圆的分布。取 \(X_n=1/r_n\)，写 \(B_n=A_n/\sqrt{r_n}\)，令
\[
 Q_n=\frac{s_n-r_n^2}{r_n^3}
      =\|B_n^3-B_n\|_{\rm HS}^2 .
\]
\(Q_n\) 测量各热概率相对其平方和的离散程度。它在任意个等权根上均为零。因此必须证明各尺度、各空间和各平移标记之间的约束，不能只从单个小 \(Q_n\) 推出正隙。

**判据。** 在下述同一表条件下，如果存在一列整数段 \(0\le a<b\)，使
\[
 \boxed{\displaystyle\quad
       \frac{1+\log X_a+\sum_{a\le n<b}\log(1+Q_n)}{b-a}
                         \longrightarrow0 ,\quad}                 \tag{1}
\]
则有严格有限初值，进而有各指定支撑相共用的正指数。若从 \(a=0\) 开始，只须对数平均的下极限为零。可用已证上端代替分子中各项。若一段长 \(N\)，在至多 \(o(N/\log N)\) 个位置上允许 \(Q_n\le N^C\)，其余位置的算术平均趋零，且 \(\log X_a=o(N)\)，也符合 (1)。

固定同一空间，(1) 中 \(Q_n\) 还可等价地换成
\[
 X_n-\frac{K_n(q)^2}{K_n(2q)}
 \quad\text{或}\quad
 X_n J_{n,T},\qquad
 J_{n,T}=\tfrac12\log[K_n(1)K_n(T)]-\log K_n((1+T)/2),
 \qquad q,T>1\ \text{固定}.
\]
取 \(q=2\) 即用四次、八次迹。等价仅指这些对数平均判据。没有允许每层临时切换空间、换真空归一或将 \(T\) 送到一。

证明顺序为[短圆比较及四种小空间 (A1)–(A12)](math_tools/handoffs/2026-12-14/physical-prefixaudit107/README.md)、[有限前缀 (18)–(23)](math_tools/handoffs/2026-12-14/physical-propagate107/PREFIX.md)、[任意段 (24)–(30)](math_tools/handoffs/2026-12-14/physical-propagate107/INTERVAL.md)。在 123 上，第一份体积直接相同，第二份先在旁观方向用半移凸性，再沿另一根边取时间。在 122 上还须从三个正时长向右外推，且用额外的 \((4,4,4,8)\) 形状启动闭包。这个空间只用了绝对误差 (A11)。

## 2　原热表、限序和回传

沿用[第 100 轮相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)和[本轮来源及审计](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)列明的纸面输入。包括十月原运行的固定紧群、忠实表示、同一裸参数、真实正核、实形状热表、压强比较、有序谱、整数平移以及原相传递。保留全部 Gauss 根、重数、中心和零能分支。先固定有限物理表及精度，再取所有充分晚的外盒和依该盒而定的充分细原格。先加细，再沿所选历史扩盒。放大段长、移动频窗和选幂都在同一实表上做。固定盒的抽样精度不能替代上述前提。

若无严格初值，(24)、(29) 给出不随段位置、长度而变的有限常数，把 \(b-a\) 上控于 (1) 分子的常数倍。(1) 使这项必要条件矛盾。由 [BRIDGE](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md) 获得同一严格初值 \(D_{h-1}<e^{-112h}\) 后，第一层的原递推和支撑相传递给 \(g=16h/T_0>0\)。本文没有给出这些参数的生产数值，也没有将纸面外推写入第 102 轮的 Lean 接口。

## 3　不测热秩时的累计门槛

下表按行使用。若有无穷多个 \(N\) 使 \(\sum_{n<N}J_{n,T}\le c\log N+O(1)\)，即可得到同一结论。还可把右端放宽到 \(c(\log N+\log\log N)+O(1)\)，此时要求对所有充分大 \(N\) 成立。

| 空间编号 | \(T\) | \(c\) |
|---|---:|---:|
| 235 | 32 | \(1647/4784\) |
| 235 | 16 | \(69/208\) |
| 125 | 16 | \(175/268\) |

更精确地，无初值要求 \(\sum_{N\ge1}\exp[-c^{-1}\sum_{n<N}J_{n,T}]<\infty\)。证明在[任意段 §3、§5](math_tools/handoffs/2026-12-14/physical-propagate107/INTERVAL.md)。利用 (1) 的段长上端，整数分段中无需再乘 \(1+\log X_n\)。在 235 的 32 倍行还可用三点割线差 \(j_n\) 和非线性费用。

另一种只用普通矩形的版本，设 \(Z_n(t;S)=e^{t a_n(S)}K_n(t;S)\) 只减共同全无限四体积项，\(a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_n S)\)。在 235 比较
\[
     D_{n,t}=\log Z_{n+1}(t;S)-\log Z_n(16t;S),\qquad t=1,2 .
\]
两项中四体积相同。只要 \(\sum_{n<N}D_{n,1}\le(1868/2093)\log N+O(1)\) 在无穷多处成立就够。保留 \(2D_{n,1}-D_{n,2}\) 时取[前缀最大值](math_tools/handoffs/2026-12-14/physical-winaudit107/PREFIX.md)，再用[任意段 (27)](math_tools/handoffs/2026-12-14/physical-propagate107/INTERVAL.md)。该比较不能分别减掉两空间各自的首指数。

## 4　证明中对高峰的控制

1. [同截面两时长](math_tools/handoffs/2026-12-14/physical-slitaudit107/README.md)取 235 的 \(H=\log K_n(1)\)、\(\Delta=\log(K_n(1)/K_n(4))\)，有
\[
      a_n\le \min\{(3/5)\sqrt{H\Delta},(3/5+H/6)\Delta\},
      \qquad a_n\le a_{n-1}/2+12\Delta\quad(n\ge1).
\]
   这控制早期高压强在段内的影响。另一条证明见[首指数收缩](math_tools/handoffs/2026-12-14/physical-propagate107/SLIT.md)。
2. 当 \(X_nJ_{n,32}\) 有界时，无严格初值要求立方最低奇动量能量乘边长上下均有正界。证明先在其下方计数，再沿各轴伸长，见[正时间外推](math_tools/handoffs/2026-12-14/physical-positive107/README.md)、[换轴证明](math_tools/handoffs/2026-12-14/physical-mark107/README.md)及[独立复核](math_tools/handoffs/2026-12-14/physical-proofcheck107/README.md)。故只须一条子列上固定的等体积矩形与方形普通迹之差趋零。没有预设立方首指数趋零。
3. 费用允许无界时，[移动窗](math_tools/handoffs/2026-12-14/physical-propagate107/WINDOW.md)按各层费用移动并折扣。见[折扣改进](math_tools/handoffs/2026-12-14/physical-winaudit107/README.md)、[无界首指数版本](math_tools/handoffs/2026-12-14/physical-winaudit107/POWER.md)和[两份体积](math_tools/handoffs/2026-12-14/physical-winaudit107/TWO.md)。段首末都可能很差。(24) 的反证把移动窗放在该段内部，截断只付已知端点。最后以覆盖计数排除段内处处向少数坏点借费。

## 5　原场读法和复算

在 \(SU(2)\) 上，[窄带换接](math_tools/handoffs/2026-12-14/physical-wilson107/README.md)和[算子幂](math_tools/handoffs/2026-12-14/physical-wilson107/TRACE.md)允许用伴随场有限分箱恢复各固定热幂的限值。普通圆每条带还要报三个中心位。带内时间边也须计入。若选电中性版本，在原投影上另有逆纯度 \(49/29\) 的单次检验，两种表分别归一。未验证任一门槛在原细化上成立。

主入口为 `OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-14/physical-propagate107/check.py`。解压后从根目录运行 `python3 -B replay-all.py` 复算全部分稿。精确标量、有限热核和小模型反查的范围见[来源](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)。第 265 阶段的原 24 根工作上端仍为逐弦预算的约 20.91 倍。没有开新生产链。

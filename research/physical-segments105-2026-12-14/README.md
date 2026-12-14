# 第 105 轮　从两段与四段的带值到小空间的物理谱

2026 年 12 月 14 日。主问题是同一物理历史里的小空间能否长时间保持几乎不动的状态，以及这能给共同扩盒多少信息。以下是有[上游纸面条件](math_tools/handoffs/2026-12-14/physical-segments105/SOURCES.md)的研究稿。**在小空间上找到了分开的三个能量尺度。尚缺四维大空间上的统一动力学估计。**

## 1　用同一归一读谱

采用十月构造的群和真实作用，李代数单且非交换。写 \(D=\dim G\)，
\(c_G=11C_A/(24\pi^2)\)，\(\mathbf a\) 取固定正有理三元组，
\(V_s=\prod_i a_i\)。先在空间 \(u\mathbf a\) 依原限序取物理极限，
再令 \(u\downarrow0,\ H=\log(1/u)\)。计完整普通谱，首根为一，能量自零起，
\(j=1,2,\ldots\) 含重数，使用 \(w_j=uE_j(u\mathbf a)\)。

令 \(F=\ker\operatorname{Ad}\)，\(\Gamma=G/G^\circ\)，
\(\mathcal C\) 是 \(F\) 中可交换有序三元组按全群同时共轭取商，
\(\nu=|\mathcal C|\)，\(m\) 为它在 \(\Gamma^3/\Gamma\) 中的像的大小。
对 \(f\in\mathcal C\)，\(K_f\) 为代表元的共同中心化子。
在每个 \(L^2(\mathfrak g^3)^{K_f}\) 取
\[
 {\cal H}=-\frac{\Delta}{2V_s}+\frac{V_s}{2}\sum_{i<j}|[X_i,X_j]|^2.
\]
直和算子 \({\bf H}\) 的谱从 \(\lambda_1=\lambda_0>0\) 计起，
\(\lambda_0\) 单独表示最低值。三种尺度如下。

| 范围 | 结论 | 关键推导 |
|---|---|---|
| 最低 \(\nu\) 根 | 前 \(m\) 根恰为零。对 \(m<j\le\nu\)，有 \(e^{-C\sqrt H}\le w_j\le e^{-c\sqrt H}\)。 | [下端及两侧合并](math_tools/handoffs/2026-12-14/physical-gapaudit105/README.md)，[上端及电型复核](math_tools/handoffs/2026-12-14/physical-shellcheck105/README.md) |
| 每个固定序号 | \(H^{1/3}w_j\to(\lambda_j-\lambda_0)/c_G^{1/3}\)。特别 \(w_{\nu+1}\) 等价于一个正数乘 \(H^{-1/3}\)。 | [矩阵积分](math_tools/handoffs/2026-12-14/physical-matrixwell105/README.md)，[转回原格 (24)](math_tools/handoffs/2026-12-14/physical-segments105/TRANSFER.md) |
| 非零整动量 | 最小 \(w\to 2\pi/\max_i a_i\)。固定整动量 \(p\) 中每个固定序号都满足 \(w\to2\pi|p/\mathbf a|\)。 | [动量证明](math_tools/handoffs/2026-12-14/physical-momaudit105/SHARP.md)，[复审和全频率证明](math_tools/handoffs/2026-12-14/physical-sharpreview105/README.md) |

对紧连通群 \(m=1,\ \nu=|Z(G)|^3\)。
\(SU(2)\) 有七个严格正的分裂能级，含重数。
它们的 \(w_j\) 指数小，物理能量 \(w_j/u\) 却随盒缩小趋于无穷。
非连通扩展中 \((SU(2)\times Q_8)/\langle(-1,-1)\rangle\)
给 \(m=22,\nu=92\)，不能用一个统一次数除掉所有轨道。
[分支记号](math_tools/handoffs/2026-12-14/physical-irfork105/COUNT.md) 给任意矩形 \(g_0\ge m\)，
这里的等号限充分小的空间。

## 2　为什么只用有限段的资料就能读长圆

1. 每个时间单位的正中读一条宽 \(1/4\) 的带，保留时间键。
   [BANDS (7)–(17)](math_tools/handoffs/2026-12-14/physical-segments105/BANDS.md) 在两段和四段上给出反射重合标记的密度。
   [SEGMENTS (1)–(6)](math_tools/handoffs/2026-12-14/physical-segments105/SEGMENTS.md) 用这些密度控制每个标记核的第一奇异方向，
   再用分段乘积校正左右标度，允许标记反射后发生变化。
2. [TRANSFER (18)–(24)](math_tools/handoffs/2026-12-14/physical-segments105/TRANSFER.md) 给任意预定 \(B\) 和 \(2\le k\le H^B\)
   的真实带值联合误差。先对每次替换用原收缩和环迹界，再求和。
   不能将同样的逐带范数上端直接取 \(k\) 次幂。
   [独立审计](math_tools/handoffs/2026-12-14/physical-segaudit105/README.md) 包括两种误用的反例。
3. 在 \(k/(c_GH)^{1/3}\to z>0\) 时，真空归一热迹趋于
   \(e^{z\lambda_0}\operatorname{Tr}\exp(-z{\bf H})\)。
   [辅助积分复核](math_tools/handoffs/2026-12-14/physical-matrixaudit105/README.md)
   给所需的截断误差、长时间相对误差及扭转读数。
   辅助行权可以跨多步。只对真实原转移使用正谱和首根归一。
4. [SPLIT (29)–(33)](math_tools/handoffs/2026-12-14/physical-segments105/SPLIT.md) 给连通群电通量的分列。
   [整层换元](math_tools/handoffs/2026-12-14/physical-shell105/README.md) 和[路径审计](math_tools/handoffs/2026-12-14/physical-shellcheck105/PATH.md)
   给更强的窗内组径估计及真实电缝。
   [MOMENTUM (34)–(37)](math_tools/handoffs/2026-12-14/physical-segments105/MOMENTUM.md) 与[短时长的锐版本](math_tools/handoffs/2026-12-14/physical-momaudit105/README.md)
   同时用多个实际中间周期排除整动量折叠。

## 3　压强、原作用和时长

令 \(B_{\mathbf a}(H)=u^4V_s P(\infty,u\mathbf a)\)，
\(B^\circ_{\mathbf a}=D V_s\sum_{n\ne0}|\mathbf a n|^{-4}/\pi^2\)。
[PRESSURE (25)](math_tools/handoffs/2026-12-14/physical-segments105/PRESSURE.md)、[SLOPE (38)](math_tools/handoffs/2026-12-14/physical-segments105/SLOPE.md)
和 [ROOTS (46)](math_tools/handoffs/2026-12-14/physical-segments105/ROOTS.md) 给出
\[
 B_{\mathbf a}(H)=B^\circ_{\mathbf a}
       -\frac{\lambda_0}{(c_G H)^{1/3}}+o(H^{-1/3}),
 \qquad
 B_{\mathbf a}'(H)\sim\frac{\lambda_0}{3 c_G^{1/3} H^{4/3}}>0 .
\]
绝对能量在压强中有贡献，归一热迹中首项被相减。
[另一套斜率审计](math_tools/handoffs/2026-12-14/physical-slopeaudit105/README.md)
取最低簇的平均再处理极小的内部分裂。
[RESPONSE (47)–(49)](math_tools/handoffs/2026-12-14/physical-segments105/RESPONSE.md) 给真实热迹在矩阵时间的交叉导数。
在 \(k=(c_G H)^{1/3} z\) 上固定 \(k\) 求导再代入，
\(3H\partial_H\log K_u(k)\) 趋于矩阵热能均值扣掉 \(\lambda_0\) 再乘 \(z\)。
照[原单顶点作用读法](math_tools/handoffs/2026-12-14/physical-masslower105/PROJECTION.md)，
三时长中第二种有符号响应 \(\eta_1\) 在改变 \(z\) 时有变号。

对 \(SU(2)\)，[矩阵热迹的短时有限部分 (T8)](math_tools/handoffs/2026-12-14/physical-matrixwell105/HOT.md)
给两温亲和度费用相对三份光子对照的一次交叉。
更长时的[电分裂窗口](math_tools/handoffs/2026-12-14/physical-gapaudit105/COOLING.md)会再次带来损失。
[反向对照](math_tools/handoffs/2026-12-14/physical-irfork105/FORK.md) 展示固定小盒的两项严格下降仍可与额外无隙扇区共存。
该对照没有实现原 Wilson 历史。
[小球和外围的全变差](math_tools/handoffs/2026-12-14/physical-irfork105/SHARP.md) 另用全原场检查短距读数。

## 4　哪些检验还决定低温

* 令 \(u_n=2^nu_0\)，保持 \(u_n(4,8,32)\) 的空间不动，
  用时间 \(u_n,32u_n\) 各自的完整对径片取亲和度负对数 \(J_n\)。
  [SPATIAL (84)](math_tools/handoffs/2026-12-14/physical-irfork105/SPATIAL.md) 用相同时长的空间热熵差
  双向控制 \(\sum J_n\)，保留末四项。
  [第 102 轮 §3](math_tools/handoffs/2026-12-14/physical-stiff102/README.md)
  的 \((256/45)\sum_{n<N}J_n\le\log N+O(1)\) 仍然足够。
* [单次纯度 (73)](math_tools/handoffs/2026-12-14/physical-irfork105/SEED.md) 只需一次空间 \((2s)^3\)，
  \(Z(s)^2/Z(2s)\le m+61/961\) 即给所有指定支撑相 \(\Delta_\xi\ge .04/s\)。
  [三时长原作用的独立检验](math_tools/handoffs/2026-12-14/physical-masslower105/README.md)
  用同一立方空间上两组星形作用差。
  这些判据沿用各自明确列出的正谱及相传递前提。
* 在固定小空间上无限延长时间，和时间与空间一起放大，所涉及的谱表不同。
  **本卷没有在真实低温历史上验证上述任一项，尚不能推出质量间隙。**

## 5　复算

在解包根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

主稿入口为 [check.py](math_tools/handoffs/2026-12-14/physical-segments105/check.py)，仅用随包输入。
它重算第 265 阶段的 24 根旧诊断，上端约 \(1.64473\times10^{-4}\)，
目标 \(7.86510\times10^{-6}\)，相差约 20.9 倍。
旧诊断没有通过。其他目录各有复核脚本，说明见[来源和范围](math_tools/handoffs/2026-12-14/physical-segments105/SOURCES.md)。

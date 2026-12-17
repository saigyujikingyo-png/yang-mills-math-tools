# 第 169 轮　原硬号在正辅助谱窗的质量趋零

2026-12-17。沿 [第 168 轮几何及归一](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)，三路的共同问题是能否从原始两片读出 \(X\) 个互异的极慢方向。这里的 \(X\) 来自 \(u(4,8,32)\) 上的热迹，工作圆是另一张四边均为 \(16u\) 的普通原格。所有物理推论都沿[指定历史](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)的原先后限序，保留指定支撑相。没有添生产场。

## 本轮削去的分支

在普通 S1 无界支，写 \(I_j=1_{\{A=j\}}\)，\(Z_*=XL^2\)，\(\ell=\log X\)。基本表示四维纯 \(SU(2)\) 单面 Wilson 的辅助扩散 \(H_0=\beta^{-1}d_\rho^*d\) 满足
\[
 \boxed{\quad
    \sum_j\langle I_j,\min\{Z_*H_0,X/R\}I_j\rangle
                         \le C/\log R\quad(R\ge2).
 \quad}
\]
令 \(R=X\) 即得同一批原硬号在 \(Z_*\) 时的错号率 \(p_*\le C/\log X\to0\)。故[式 (60)](math_tools/handoffs/2026-12-15/physical-stride168/WINDOW.md)中固定正失配的分支 A 已排除，剩下分支 B。对任一固定 \(0<a<b\)，落入 \([a,b]\) 的原号归一谱权趋零。并未断言该谱窗没有本征向量。这个方向迫使标签**更慢**，仍须在这批标签上证明反向下界。

建议先读 EX 路 [TRIPLE](math_tools/handoffs/2026-12-15/physical-press169/TRIPLE.md) 的 EX96–109 和 [FOUR](math_tools/handoffs/2026-12-15/physical-press169/FOUR.md) 的 EX110–118。两证用到同一条带权热流公式。第一证只要三条原宽带，使用精确梯度的空间分割。第二证另用固定正宽比较，四条较窄带互相支付梯度，直接给互斥平台。对 \(X-O(X^{7/10})\) 个编号，归一逼近平方和仍为 \(O(1)\)，归一梯度平方和降到 \(O(1/(L^2\ell))\)。[主控独核及推论](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md) 说明如何在原式 (56) 的同一批系数方向同时取这两项。两证均未把 (58) 的截断导数舍掉。

令 \(T=K_{\diamond,C}\) 为逐对固和的整色双副本核。先移除全部固定函数。对任意预定小比例删号，余下同批标签上每个归一反对称组合都在 \([1-C/(Z_*\ell),1)\) 保住固定正比例谱权。故原验收量满足
\[
   \Gamma_m\ge c\exp[-Cm/(Z_*\ell)] .
\]
若要在 \(m\) 扫内有 \(\Gamma_m\le C'X^{-\kappa}\)，固定 \(\kappa>0\)，必须 \(m\ge c_\kappa XL^2(\log X)^2\)。这是必要条件，没给这么多步之后的充分混合。另一条可反驳条件是 \(m=o(Z_*\ell)\) 时原号已经有固定损失。所有这些时间只计辅助更新。

| 读法 | 核心结论和仍需支付的量 |
|---|---|
| [EX 交叉检查](math_tools/handoffs/2026-12-15/physical-press169/README.md) | 原号的几何位置、真实分隔、热流通量、三次插入和四带预测。没有把给外部后的两个后验当成独立样本。 |
| [无坐标的圈读数](math_tools/handoffs/2026-12-15/physical-cut169/README.md) | 私边、同时释放与图上的容量，给何种稀疏根本读不到真号的判据。CT42 提供低带到逐边条件熵的桥，QT37–38 用在新平台。 |
| [双副本与能壳](math_tools/handoffs/2026-12-15/physical-shell169/README.md) | 在典型壳并集上同时检验全部反对称线性面波。一步损失按系数平方归一，除以真实方差要另付。SH38 把原号的另一方向压到力的真实配对。 |
| [同批合并](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md) | QT31–38 原号及其张量平方的统一谱投影、整色必要时间、同批条件熵及留在支撑内的原路径。 |

## 另一条进路，直接支付物理初值

这一路不以 S1 无界为前提。用同史短圆上的真平移，给第 107 轮前缀入口。令 \(q=2\) 或 \(4\mid q\)，\(s_n\) 是时间 \(2/q\) 的圆上沿长轴平移全长的 \(1/q\) 或相应互素倍数的归一迹下端，\(c_n=1-s_n\)。固定 \(q\)，若 \(c_n\to0\) 且
\[
  \liminf_N(\log N)^{-1}\sum_{n\le N}c_n\le 1-1/q,
\]
则在 QT7 的上游假设下达到同史严格初值，所有指定相有共同正隙。取充分大的固定 \(4\mid q\)，右端还可换为 \(1\)，同时改变了所需时长。**实际平移预算尚无证明。**

1. [TURN](math_tools/handoffs/2026-12-15/physical-quarter169/TURN.md) 以有理缝换轴及实际整格幂给出递推，不取假设保正的分数幂。
2. [VARIABLE](math_tools/handoffs/2026-12-15/physical-quarter169/VARIABLE.md) 允许分母变动，保留递推损失和降温三角的一部分。
3. [CREDIT](math_tools/handoffs/2026-12-15/physical-quarter169/CREDIT.md) 在原时长 \(1\) 可试十五个非零平移。另给带正负两票的配分比，分母由原两片上的有界试词上控。只对完整前缀乘积取历史最小值。
4. [FLOW](math_tools/handoffs/2026-12-15/physical-quarter169/FLOW.md) 将两次等体积比较写到共同基盒上。含原边的逐对交换即使适应地选交换位，所需流也至少在面积乘 \(\log\beta\) 的尺度损失。约去点规后的运输另议。

## 物理反查与适用边界

* 原硬号结论须有 B1、B11 等同史输入。与单独的紧致 \(U(1)\) 运动或三色自由 Maxwell 比较时，不能略去这些假设。自由无质量非零横模在 \(x=Y\) 有 \(YE=2\pi\)，而固定 \(Y\) 先让 \(x\to\infty\) 得零。对固定形状的自由谱，只要相应热动量在非平凡平移下有正质量，平移亏量就保持正值，不能满足 QT12。面积障碍在阿贝尔原坐标上也有，不能作为非阿贝尔红外收益。
* 等比例四维共形热表在选定平移上若保持非平凡谱权，同样不能使用 QT12。带物质的伴随 Banks–Zaks 候选和热边界超对称模型没有这里的纯单面条件律。本轮没有用有无物质单独推出物理正隙。
* 有限厚度 \(Z_c=1/T_c\) 的解禁闭临界布局需要另作比较。S1 工作圆四轴同比增大，固定厚度的三维临界窗口没有从一次小格检验中被排除。
* 高斯紫外双模及裸格 \(O(\beta^{-1})\) 抵消不能由辅助慢谱排除。EX96 通过原标量的分隔和加权能量得到，没有从单项正数、试验 Ritz 值或局部热浴速度读取物理质量。尚缺分支 B 的反向动力学，或独立满足物理初值的证书。

## 离线核验

在本目录和三个并列目录分别运行以下命令。前一条核有限例、反例及标量，后一条另需本地已有的 Lean 4.32.0 和 Mathlib 缓存。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[本目录复算](math_tools/handoffs/2026-12-15/physical-quarter169/check.py) 有 49,857 条检查，含权函数、有理缝交换、两个退化小覆盖、四元数符号展开、闭上链、噪声位反对称谱和台阶。退化例只审算术。四目录 [14](math_tools/handoffs/2026-12-15/physical-quarter169/Audit.lean)、[17](math_tools/handoffs/2026-12-15/physical-press169/Audit.lean)、[10](math_tools/handoffs/2026-12-15/physical-cut169/Audit.lean)、[8](math_tools/handoffs/2026-12-15/physical-shell169/Audit.lean) 共 49 条有限代数引理。Lean 未证明纸面上的条件分解、谱论、极限或四维质量间隙。三座底库和原七件快照均只读。本轮未把外部搜索条目列为新定理前提。

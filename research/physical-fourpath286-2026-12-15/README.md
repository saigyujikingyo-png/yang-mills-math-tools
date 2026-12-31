# 第 286 轮　四向路径与单层小能量的压缩

2026-12-29。保留 [SKT 的两只正热窗和完整原列](math_tools/handoffs/2026-12-15/physical-socket261/README.md)。本轮处理**任意一层控制**及达到全局隔距的多层。活动方向取横轴 \(x\)，其余为 \(t,y,z\)。下文依赖原有普通 S1 有界支和共同提取，不把辅助格步当物理能级。

## 1　门槛

沿 [RB §1](math_tools/handoffs/2026-12-15/physical-fourpath286/Bridge.md) 的原几何、控制、次概率表和整层中心校正。记 \(L=\log k,\ \ell=1+\log\beta\)，实际控制位移为
\[
             b=2\beta\sum_{\text{各层},\,e=ij}|V_e g_j-g_i V_e|^2 .
\]
\(V_e\) 为底片切向键，\(g_i\) 为左乘。特别地，控制可读取底片，并按 SKT6 先在原配对上掩膜。对事前选定的二幂 \(128\le R\le\sqrt\beta\)，多层格距至少 \(40R+100\)。令
\[
 T_R=\frac{\beta}{\ell^3+\beta/R^2},\qquad K_{\rm in}=K_{\{b\le c_p T_R\}} .
\]
则存在同格原词 \(G_+,G_-\ge0,\ G_++G_-\le1\)，使
\[
 \|\Pi_1(K_{\rm in}-V_{G_+}-V_{G_-}\tau)\Pi_2\|_{\rm op}
 \le C_p\big(k^{-1/12}+Rk^{-1/4}+k^{-p/2}\big).
\]
\(\tau\) 是整层中心翻号，奇偶值按全部改层合计。原词横宽至多 \((R+4)\lceil k^{3/4}\rceil\)，时间带在原带两端最多各加 \(20R+40\) 格。取 \(R\asymp\sqrt\beta/\ell^{3/2}\)，可截至 \(b\le c'_p\beta/\ell^3\)。此前 [BRC45](math_tools/handoffs/2026-12-15/physical-brace263/README.md) 是常数倍 \(\beta^{2/3}\)，原隔距可保留原幂次。新增区间包含任一固定幂 \(\beta^{1-\epsilon}\)，仍未达到 \(\beta/\log\beta\)。

在 [RB20](math_tools/handoffs/2026-12-15/physical-fourpath286/Bridge.md) 的独立上端检验 \(J\) 与同一配对下，未截全表的坏质量还满足
\[
 d_T+E_{p_T}(1-z)\le C_p(L/T_R)E_{p_T}(1-J)+O_p(k^{-p}).
\]
故 \(E_{p_T}(1-J)=o_*(T_R/L)\) 足以按 SKT29 去掉输出热窗，先保留点规投影。在实际 \(\beta\asymp L\) 与上述长槽下只需 \(o_*(\ell^{-3})\)。不能省略所需速率。多层额外信息、原列组及梯度矩阵的用法见 [RB §3](math_tools/handoffs/2026-12-15/physical-fourpath286/Bridge.md) 和 [GS9–10](math_tools/handoffs/2026-12-15/physical-fourpath286/Stack.md)。

## 2　复查次序

1. [Gaussian.md](math_tools/handoffs/2026-12-15/physical-fourpath286/Gaussian.md) 用一个球内延拓追踪非交换路径积。无向边用一次的路径逐边无偏。共用同一电层的两侧由一份高斯增量比较。平方矩估计 GP6 免除总面积的限制，允许重叠，按显式关联矩阵付费。
2. [Interpolation.md](math_tools/handoffs/2026-12-15/physical-fourpath286/Interpolation.md) 先给可独立阅读的四次对数版本。角度按位置和档次截断。横向离墙的两张坐标与两张切向坐标同时向下取整。路径只读未改键和较早动键，三次换元各自保 Haar。
3. [Stack.md](math_tools/handoffs/2026-12-15/physical-fourpath286/Stack.md) 把上述估计改成三次对数。第一处取平行路均值，按共享连接段的真实次数算成本。第二处把各档法向区间分开，在同一余程内对全部区间收一次尾概率。GS6–10 接回 RB16–21。
4. [Bridge.md](math_tools/handoffs/2026-12-15/physical-fourpath286/Bridge.md) 保留最初四次对数截取的完整推导、反例和接口。[Rectangles.md](math_tools/handoffs/2026-12-15/physical-fourpath286/Rectangles.md) 另留二分比较证明，该法需要额外长度条件。增强版由 GP6 支付全部长度，未将二分法的假设悄悄删除。
5. [INPUT.md](math_tools/handoffs/2026-12-15/physical-fourpath286/INPUT.md) 列出同史前提、物理对照、复算和未决项。

## 3　解决的分支

在同一完整原列组上，这部分控制只留下非负的 \(A_C I+B_C\tau\)，系数和至多一。因此若整个门的压缩仍能给出与该形式分离的矩阵元，且控制几何满足上文，则须有 \(b>c_pT_R\) 的非消失热窗质量。对任意近处控制尚无整表大能量删除。不能从压缩式推出只有一条中心轨道，也未排除无界支的全零动量堆积。

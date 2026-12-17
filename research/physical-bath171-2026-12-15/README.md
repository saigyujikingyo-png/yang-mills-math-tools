# 第 171 轮　固定两份的作用分层、原核的交换时间和盒内熵

2026-12-17。沿 [三路归一](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[第 169 轮](math_tools/handoffs/2026-12-15/physical-quarter169/README.md) 与 [第 170 轮](math_tools/handoffs/2026-12-15/physical-exchange170/README.md)。本轮回答同一双份能量在两份间重分时，能否比较多步而不要求每步更换储备。给出一个原场上的无条件面积阶上端（系数随 \(\beta\) 增长），再在 DA 单盒估计下给常系数版。极慢支还没有排除。

## 原核上的结论

四维基本 \(SU(2)\)，正边概率 Haar，每张正向面一次，\(V=L^4,\ 8\mid L,\ \beta\to\infty,\ \beta=O(\log L)\)。两份独立同参普通原场起步，按原 (29) 每轮同一整色、**每对同名边分别保住两份作用和**。\(T\) 表示这个正自伴核。\(P_{\diamond,C}\) 两侧的扫描同原约定。保总和使得极稀壳上的反对称慢方向仍存在，见 [D1](math_tools/handoffs/2026-12-15/physical-dirac168/README.md)。测量有界读数可以把这些稀壳按**真实原始质量**支付。

1. 对任意有界反对称向量表 \(v\)，[RT83–95](math_tools/handoffs/2026-12-15/physical-return171/SMOOTH.md) 给
\[
 \frac{\langle v,T^m v\rangle}{\|v\|_\infty^2}
 \le C(e^{-c\sqrt\beta L^3}+e^{C\sqrt\beta L^3}/m).
\]
这里 \(\infty\) 范数逐场取整列欧氏长度的上确界。沿 [DA §8.3、DA33–38](math_tools/handoffs/2026-12-15/physical-audit149/README.md) 的无源四开盒输入，[BT23–37](math_tools/handoffs/2026-12-15/physical-bath171/AREA.md) 把右端换为
\[
                 o(1)+C e^{C L^3}/m .
\]
两式同时适用于任意偶数份每轮重新均匀配对，对头两份交换取负，常数不涨。证明中保持能量的辅助变换、择刀和相对点规均未加入真实核。第一式不需 DA 或普通 S1。

2. 对普通 S1 无界支，保留同一原历史、空间 \(u(4,8,32)\) 的 \(X=K_n(1)^2/K_n(2)\to\infty\) 以及 \(X(K_n(1)K_n(3)/K_n(2)^2-1)=O(1)\)，工作圆 \(La_{\rm lat}=16u\)。先定有限布局和精度，再在充分晚外盒取充分细相容格，随后增长物理层。保留完整 Gauss 热迹、平移及颜色标记和指定相。记 \(p(t)\) 为原两片硬号在连续辅助扩散 \(H_0\) 的首末失配，\(m_A\) 为 \(p(m)\ge1/4\) 的首个整数。原反对称表留存 \(\Gamma_m\) 取保号**减**换号。由 [EX96](math_tools/handoffs/2026-12-15/physical-press169/TRIPLE.md)、[QT31–38](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md)、[RT58–71](math_tools/handoffs/2026-12-15/physical-return171/SWAP.md) 和 BT23，另用 DA 时
\[
 c XL^2\log X\le m_A\le\lceil e^{C L^3}\rceil,\qquad
 c e^{-C m/(XL^2\log X)}\le\Gamma_m\le o(1)+C e^{CL^3}/m .
\]
不用 DA 时上端的指数可换为 \(C\sqrt\beta L^3\)。这是辅助更新钟的双向估计，两界仍相距很远。第 168 轮的固定正失配支已由第 169 轮排除。眼下即使在 \(m=m_A\)，固定两份的 \(\Gamma_m\to1\) 仍未排除。

3. [BT1–11](math_tools/handoffs/2026-12-15/physical-bath171/PIN.md) 固定 \(N\) 份储备，合并总作用相距 \(\sqrt{NV}/16\) 的全部中心，原多步损失下控分层标量谱损失，时长 \(m/(1+L^2/N)\)。没有用共同能量方差或首根斜率。核验时保留权的导数、最后的完整散度与同一个极小函数。[BT19–22](math_tools/handoffs/2026-12-15/physical-bath171/HARDY.md) 用每根力的一条私边控制与被测场相关的逆力乘子。
4. [RT104–112](math_tools/handoffs/2026-12-15/physical-return171/PATH.md) 用这些中心把固定两份的失败分出更小的可能性。若分层空间通量 \(\mathcal G_{\rm lay}\) 有界且 \(\Gamma_{m_A}\to1\)，则在**已改号**的原扩散路径上
\[
       L^{-2}\sup_{0\le t\le m_A}
          |\beta S(U_t)-\beta S(U_0)|\to+\infty
\]
依概率成立。这里量的是整条行程，极值可能来自快波动。对照核每轮重新在两份之间指定位置搭档并归位。[BT12–18](math_tools/handoffs/2026-12-15/physical-bath171/MOVE.md) 给出至多 65 个胞双射或 \(O(\log L)\) 个平移即可去掉空间通量的 \(L^2\) 倍最坏代价。固定同名搭档不能直接使用这个改进。

## 三路独核

| 路径 | 推进与限制 |
|---|---|
| [诺特 ND1–66](math_tools/handoffs/2026-12-15/physical-density171/README.md) | 归一总作用同薄观察的高斯分离。单份能量格号表的名单命中率给同壳上反对称表投影维数的双向判据。半圆差及分号能量的检验可允许总作用有多峰。 |
| [EX 爱因斯坦 EF1–69](math_tools/handoffs/2026-12-15/physical-fibre171/README.md) | 同一张光滑原号表在格宽 \(R\le c\beta^{1/3}\) 的全部条件盒中多得一个 \(\log X\) 分母，物理宽度仍趋零。固定物理宽度的费用转交给同一批分隔壁。 |
| [狄拉克 RT1–146](math_tools/handoffs/2026-12-15/physical-return171/README.md) | 原匹配核的多步预解式、补能流、典型支撑交换及全程改号。\(N\ge C\beta^2 V\) 对一切时长的充分判据与 RT114 的 \(N\ge C[L^2+m_A(1+\log\beta)/\beta]=o(m_A)\) 原改号时充分判据分开。RT138 压低了未分层的非零动量费用。抽象稀有门模型只能否决一般算子推断。 |

## 复算与外推边界

每个目录各运行一次下面的命令。去掉末选项可只做离线代数验证。Lean 仅核有限标量命题，积分、路径、条件分解和原历史上游假设见逐式证明。未新开生产链。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
~~~

* 本轮的反对称交换估计、能量噪声和路径检验未推出四维物理低温费用上端。紧致 \(U(1)\) 没有 BT20 的两个逐点单位奇异值。无质量单色或三色 Maxwell 的最小纵模在方盒 \(x=Y\) 有 \(Y E=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则为零。分层噪声或辅助混合本身不能排除无隙场。
* 真实单面力、时间私边和保作用投影未包括伴随费米子行列式或其它物质作用。不能据本文排除 Banks–Zaks 或热边界超对称共形谱。有限热边固定到 \(Z_c\) 的 Ising 临界极限也没有在本轮用等边原圆排除。
* 未以紫外两份高斯独立性替代全场。DA 在 BT31–36 只用于建局部标架，保留中心场磁曲率和累积误差。辅助钟中 \(O(\beta^{-1})\) 的效应没有换算为正物理质量。

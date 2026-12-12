# 全部紧简单群的中心扭转读出时间

固定李代数非阿贝尔简单的紧连通群 \(G\) 和固定忠实酉表示，包括有限中心商。用真正的 Wilson 单面价与每边一次的电归一，\(h=\beta^{-1/2}\to0\)，三空间整数周期 \(4\le L_i\le L=h^{-o(1)}\)。物理投影保留全部站点 Gauss 变换。取非平凡的三轴中心特征 \(\chi\)，若无此特征则结论为空。

对每条 \(\chi_i\ne1\) 的轴，在单连通覆盖选一条被拉回特征检测的最短中心对数 \(2\pi J_i\)。写 \(Q_i=C_{\rm ad}|J_i|^2\)，\(c_i=\sqrt V/(L_i\sqrt{C_{\rm ad}})\)，使用 [原格单色势](../small-coulomb76/SHAPE.md)
\[
 \begin{split}
     S_i&=c_i Q_i\int_0^{2\pi}\sqrt{2\Phi_i(t)}\,dt,\qquad
     T_i=c_i\int_0^{2\pi}\frac{dt}{\sqrt{2\Phi_i(t)}},\\
     S&=\min_i S_i,\qquad T_{\rm req}=S\max_i(T_i/S_i).
 \end{split}
\]
除 \(D_r,\ r>4\) 可能有两个不同的 \(Q_i\) 外，\(T_{\rm req}\) 就是最长被检测轴的 \(T_i\)。两组并存时，每组仍只取最长被检测轴。

令 \(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)，其中 \(\lambda_0,\lambda_\chi\) 是真空与指定特征扇区的物理首值。按 [TWIST (12)](../spatial-clock77/TWIST.md)，\(Z_\chi\) 的真实末缝权为 \(1-\operatorname{Re}\chi\)，\(Z_0\) 为平凡扇区迹。对 \(n\) 至多为 \(1/h\) 的固定多项式，[LEVEL (D43)](LEVEL.md) 与 [DIRECTION (D51)](DIRECTION.md) 给
\[
 \boxed{\qquad
     nh\ge 2T_{\rm req}
       \ \Longrightarrow\
       Z_\chi(B_h)/Z_0(B_h)=n\delta_\chi(1+O_D(h^D))
                             \quad\text{对每个固定 }D>0 .
 \qquad}
\]
倍数二可以按下表改进。所有阈值都是充分条件。对标记核用 (D44) 上端，若要相对精度还需指定分裂的下端。

| 根系 | 可用的 \(T_{\rm req}\) 倍数 |
|---|---|
| \(A_r\) | \(1+h^\tau\)，任意固定 \(0<\tau<1/30\) |
| \(B_r,\ r\ge2\) | \(2-1/\max(5,r)\) |
| \(C_r,\ r\ge2\)，\(D_r,\ r\ge4\) | \(2\)，\(C_2=B_2\) 可用上一行 |
| \(E_6,E_7\) | [EXCEPTION (D23)](EXCEPTION.md) 的 \(b_6,b_7<2\) |

中心平凡的 \(E_8,F_4,G_2\) 无此读数。[第 80 轮 STATIC (B47)](../small-coulomb80/STATIC.md) 与 [ODD (D22)](ODD.md) 给出相反方向。统一所有群和长宽比的常数不能小于二。固定 \(B_r,\ r\ge5\) 且统一长宽比时，表中倍数已最优。

## 证明和精度

1. [PRICE (D1)–(D6)](PRICE.md) 给出单轴闭室的局部斜率与中心相位条件。高能权按固定总额在若干一维原函数间取极小。[SPIN (D7)–(D12)](SPIN.md) 证明辛群和偶正交自旋标记所需的方差下端。[VECTOR (D13)–(D18)](VECTOR.md) 处理向量标记及不同中心的拼接。[ODD (D19)–(D22)](ODD.md) 另给奇正交单连通群的改进。[EXCEPTION (D23)–(D27)](EXCEPTION.md) 对例外群用全四次根矩和最近中心距离。
2. [FIELD (D28)–(D36)](FIELD.md) 在原群上使用全部空间场，不要求三条绕圈能同时放入同一极大环面。高能 \(w\ge h^{1/8}\) 时，保留的严格作用余量为 \(w^2/P\)，在有界势窗内覆盖 \(h^{1/4}/P\)。这里 \(w\) 是归一谱值绝对值的负对数，\(P\) 可为 \(L,1+|\log h|\) 的固定多项式。
3. [LIFT (D37)–(D40)](LIFT.md) 只在低能段把有限商的兼容分块等距提升。[LEVEL (D41)–(D49)](LEVEL.md) 用 \(R_w=\max(h^{7/15},w^{9/10})\) 扩大共同井并在真实谱阈值处取首返。低能 \(w\le h^{1/8}\) 的作用余项为 \(P(h^{7/10}+w^{27/20})\)。与半单中心化子能量合并后，首对之外至少再付 \(c\kappa T_{\rm req}\)，\(A_r\) 的改进时间付 \(c\kappa h^\tau T_{\rm req}\)，其中 \(\kappa=(h^2/V)^{1/3}\)。[DIRECTION (D50)–(D52)](DIRECTION.md) 给不同轴之间的合并。
4. [CRITICAL (D53)–(D62)](CRITICAL.md) 只讨论领先作用。对所有被检测中心缝取最小时，真实平坦商路的变分式精确缩并到单条轴的闭室路。\(T^\sharp_\chi\) 是从此领先作用恒等于 \(S\) 的最早时间。(D56) 给势和动能的精确上确界，(D57) 给
\(\max_{S_i=S}T_i\le T^\sharp_\chi\le bT_{\rm req}\)，其中 \(A_r\) 在领先阶取 \(b=1\)。单凭领先作用的等号不能推出真分裂的相对误差。

## 来源与复算

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 及 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 固定群、概率 Haar、正边和几何面。全表转移、首态分离与共轭距离分别见 [TRANSFER](../small-flat71/TRANSFER.md)、[SPECTRUM](../spatial-well71/SPECTRUM.md)、[CONE](../small-coulomb79/CONE.md)。
* 根表及文献见 [ORBITS](../small-bridge79/ORBITS.md) 和 [第 79 轮来源](../small-coulomb79/README.md)。一维格势的两个形状方向来自 [CONVEX](../small-coulomb78/CONVEX.md)、[SUPPORT](../small-coulomb80/SUPPORT.md)。真实原场的两侧谱界见 [CURVATURE](../small-coulomb77/CURVATURE.md)、[LOW](../small-coulomb77/LOW.md)、[OUTER](../small-coulomb79/OUTER.md)、[ENTRY](../small-shape79/ENTRY.md)、[SPLIT](../small-bridge78/SPLIT.md)。有限覆盖的定标使用 [COVER](../spatial-centre79/COVER.md)。真实定时变分式使用 [ACTION](../spatial-action81/ACTION.md) 和 [LOWER](../small-bridge81/LOWER.md)。
* [check.py](check.py) 的 SHA-256 为 19c68dfddc803d5c431d5bf6787fcd25fa2db0ac539416b2c6698bd76f9ac6f6。仅使用 Python 标准库，不读取本地数据，不联网或写入。

    python3 -IB check.py

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb81/check.py

脚本对 \(E_6,E_7\) 逐项有理验证全部二次与四次矩、闭室 Gram 比较及根计数，另核 48 张经典根表的度量、误差指数和小边系数。122150 个半室点及 12606 个根对参数用浮点抽样，包含三种真实格势。抽样不替代任意秩证明。本轮结果仍限小格盒，未建立连续物理质量隙。

# mirror-width 独立审阅与全空间响应框架接口

日期：2026-12-03。审阅固定版 `e90768aa2b641eba45eb1f99927955f40f7fd57a`，以及其 `mirror-state` 上游 `c4e6da85b88489c665ac2520fbe6a6a4f96969c5`。本报告不启动 Wilson 生产链，不写远端；交给主报告整合。

## 1. 结论与证明状态

本轮确有无限空间上的实质进展：固定有限耦合的指定平移不变 Wilson Gibbs 态下，可以控制任意平方可和空间平移系数的时间逆矩，并控制一个局域交换奇词被整个远半空间预测的份额。另一方面，真实时间块的重接保留了同一有限时间表的完整 Gram，给 `Pv,P²v` 的最弱相消方向一个显式有限空间逼近宽度。

这三项都是有内容的估计，不只是一张新归约图。但它们不证明质量间隙，也不证明固定物理宽度、任意晚阶的共同响应。原稿对此明确保留限制，并给出无质量对照。

本次已逐项读取 README、ODD、GRAM、BLOCKS、WIDTH、TEST，以及上游 README、SPECTRUM、INNOVATION、ODD。对局部有限反演、两列分母及指数预算作了实质检查，没有在这些所读步骤发现确定性代数反例。上游“同一指定态的整片 Markov 性、半整数/斜反射正性、联合格锥”是重要的独立输入；本报告没有完整重证其全部 DLR、条件独立、极限及反射重构分析，不能把标量复算描述成对这些定理的形式化验证。

## 2. 新成果究竟覆盖多大的空间

固定一个空间镜奇局域词 `g`，共同格宽 `W`，物理反射像记 `[g]`。原稿 ODD(C) 给

\[
 \sum_{j\ge0}\langle[g_b],P^j[g_b]\rangle
 \le C_g\|b\|_{\ell^2(\mathbb Z^3)}^2,
 \qquad C_g=810W^4\|g\|_{\rm raw}^2,
 \quad g_b=\sum_xb_xU_xg.
\]

先对有限系数表，后经闭性扩展到 `ℓ²`。这包括任意大立方内按体积平方根归一的求和；常数不再随求和盒的体积增长。它不是周期盒换极限的自动结论，也不能给空间 Haar 零测集上的零动量谱纤维随意赋值。其控制量是有限逆矩，不是谱支撑离开零的距离。

普通旧半空间法向与交换镜对易时，距离 `n≥4W` 得

\[
 \|\Pi_Ag\|^2/\|g\|_{\rm raw}^2
 \le e^{-n}+810\frac{(11/10)^3}{6\pi^2}
                  \frac{49}{16e}(W/n)^4 < .082.
\]

不对易的一般普通法向用另一估计，在 `n≥5W` 得 `<.071`。`n` 是空间分隔，不能解释为传播时间。原稿不把包围物体的多个方向的预测成本直接相加。四次幂上界允许无质量模型。

若对同一目标 `m` 已找到中央盒内投影 `g`，满足 `||m−g||²≤.01||m||²`，且旧域与盒按上述真实间隔分开，则嵌套投影给新增份额 `>.84||m||²`。该表述需选择正交投影，或另支付一般近似词的范数成本；原上游 INNOVATION 使用了前一种合法选择。

## 3. 真实时间块比逐片压缩多保留了什么

BLOCKS 在接缝给定中央有限盒，用真实 `J+1` 片边缘分别接出两臂。对 `1≤i,j≤J`，

\[
 E_\sigma[\overline v_{-i}v_j]
   =\langle B_\Lambda P^iv,B_\Lambda P^jv\rangle,
 \qquad
 E_\rho[\overline v_{-i}v_j]
   =\langle P^iv,P^jv\rangle.
\]

两矩阵之差正好是完整投影残差 Gram。这里并未使用一般错误的 `B P^i=(BPB)^i`。这一点是可以吸收进工具箱的结构改进：保留真实块内全部时间交叉，然后只在明确接缝丢信息。

对 `v=sgn(p_xz−p_yz)`、`2≤β≤3`、固定 `J≥2`，原稿取 `m≥8J+6`，在

\[
 \log_2R\ge 2^{7J+1}m2^m
\]

时给每列

\[
 \|(I-B_R)P^iv\|^2\le(2J+3)2^{-m2^m/2}
          \le(2J+3)R^{-1/2^{7J+4}}.
\]

这是绝对误差。任意相消方向的相对误差仍需相同时间 Gram 的最小特征值。

GRAM 利用符号源的真跳跃、高次 Chebyshev 检验及高斯墙，给两列

\[
 \|aPv+bP^2v\|^2\ge2^{-2^{25}}(|a|^2+|b|^2).
\]

其检测跳跃、再传播的逻辑避免把一个已平滑源当成原跳跃。结合上式，`J=2,m=22` 时充分宽度

\[
 W=2^{3023656976385}
\]

保证相对范数误差 `<1%`。这个数是确定存在性的极保守上界，不能当作可部署字典，也不能说明实际最低宽度接近它。逐边多项式次数上限 `R^8` 同样不能实际枚举。

单列普通幂的扩展 `J≤(log₂log₂R)/16` 随 `R` 增大给相对误差趋零；它允许的空间宽度仍以传播阶的双指数规模增长，远未支付固定物理宽度或先前扩散尺度 `R∼√t` 的目标。任意增长时间表的相消方向还没有共同 Gram 分母率。

## 4. 无质量对照必须一同保留

TEST 使用四维无质量最近邻高斯场，源为 `sgn(φ(e_x)−φ(e_y))`。这是另一个模型，不能把数值移给 Wilson 磁面符号。

中央立方包含全部可测信息，时间表仍是 1、2。在保留最弱相消方向后，最坏相对平方误差：

| 中央立方半径 | 误差区间 | 1% 平方门槛 |
|---|---:|---|
| 4 | 2.0475%–2.0477% | 不通过 |
| 5 | 0.7279%–0.7282% | 通过 |

其符号源第一高斯混沌含有任意小正能量，因而源谱底仍为零。固定早期表的全可测预测成功，即使宽度很小，也不构成有隙证据。注意这张表是 1% **平方**误差；Wilson 理论巨大宽度结果是更强的 1% **范数**误差，两者不能直接比宽度优劣。

## 5. 可直接新增的工具：逆矩 Gram 到全空间响应

下面是标准 Hilbert 空间 Cauchy/Schur 原理对已付 Wilson 逆矩估计的应用；不主张一般算子引理的原创性，也不声称真实晚态响应已得到。

令 `D=I−P`，`0≤P≤I`。在零能正交补上用广义逆二次型。定义合成算子

\[
 A_g:\ell^2(\mathbb Z^3)\longrightarrow\mathcal H,
 \qquad A_gb=\sum_xb_x[U_xg].
\]

逆矩估计等价于

\[
 M_g=A_g^*D^{-1}A_g\preceq C_gI.
\]

严格地说，先在有限支撑系数上定义 `Z=D^{-1/2}A_g`；上界将其延拓成有界算子，再写 `A_g=D^{1/2}Z`。因此 `A_g` 的像没有零能分量。定义辅助正算子

\[
 \mathcal F_g=A_gA_g^*
   =\sum_x|[U_xg]\rangle\langle[U_xg]|.
\]

和以有界二次型/强极限理解。由 `||Z||²≤C_g`，

\[
 \boxed{\mathcal F_g\preceq C_g(I-P).}
\]

它是物理 Hilbert 空间的观测框架算子，不是新增的热浴转移，也没有把辅助更新的混合率当成物理质量。

对任意同源晚态 `m_n=P^nv`，若能证明

\[
 \eta_n:=\frac{\sum_x|\langle[U_xg],m_n\rangle|^2}
                    {\|m_n\|^2}\ge\eta>0
\]

沿一个无界子列成立，就有

\[
 \frac{\langle m_n,(I-P)m_n\rangle}{\|m_n\|^2}
 \ge\eta/C_g.
\]

对于 `P=e^{-hH}`、没有剩余零能量的指定源，正谱极限给该源阈值

\[
 \Delta_v\ge -h^{-1}\log(1-\eta/C_g),
\]

当右端参数落在 `(0,1)` 时适用。这里可以读完整空间，真正未付的输入是**归一晚态的共同响应下端**。符号源至 Ward 应力源和全谱的传递仍是独立问题。

### 5.1 保留全部交叉的矩阵版

取有限或已闭合的词表 `A`，所有空间、方向、词和时间交叉均在同一个物理内积中。若有认证上界

\[
 \overline M\succeq A^*D^{-1}A,
 \qquad b=A^*m,
\]

则正块 Gram 与 Schur 补给

\[
 \boxed{\langle m,Dm\rangle\ge b^*\overline M^{\dagger}b.}
\]

有限维时，`ker(overline M)⊂ker A`，因此 `b` 自动位于其值域；不应在未核对核和公共支撑时随意求逆。无限维用相应闭二次型/对偶上确界解释。正定预算时就是普通逆矩阵。此版比将响应、覆盖、系数成本分别用三角不等式估算更省。

单词可先用 `overline M=C_gI`。对有限多个词 `g_α`，只靠各自界时保守合用 `C=Σ_α C_α`；更好的预算必须保留或上界交叉逆矩，不能把词族默认成正交。新增词、移动词或传播词后都应重新记录支架与成本。

### 5.2 稳定合成的充分条件

若同一晚态有

\[
 \|m_n-A b_n\|\le\epsilon\|m_n\|,
 \qquad\|b_n\|\le K\|m_n\|,
 \qquad A^*D^{-1}A\preceq CI,
\]

则

\[
 (1-\epsilon)\|m_n\|^2
 \le|\langle m_n,Ab_n\rangle|
 \le\sqrt{\langle m_n,Dm_n\rangle}\sqrt{C}\|b_n\|,
\]

这里要求 `0≤ε<1`、`m_n≠0`、`0<C,K<∞`，所以缺陷比例至少 `(1−ε)²/(CK²)`。原稿固定早期表的逼近没有给统一晚阶 `K`。重标定词 `g→cg` 会使 `C→|c|²C`、`K→K/|c|`，不能靠重标定降低实质预算 `CK²`。

## 6. 固定物理步长的精确压缩

对任意整数 `r≥1` 和 `0≤λ<1`，

\[
 \frac1{1-\lambda^r}
 \le 1-\frac1r+\frac1{r(1-\lambda)}.
\]

乘正分母后，差的非负性归于 `λ[1−rλ^{r−1}+(r−1)λ^r]≥0`；括号在 `[0,1]` 单调下降并在 1 为零。函数演算给

\[
 A^*(I-P^r)^{-1}A
 \preceq(1-r^{-1})G+r^{-1}M,
 \qquad G=A^*A,\quad M=A^*(I-P)^{-1}A.
\]

若 `G≤BI`、`M≤CI`，则新成本是 `B+(C−B)/r`。这保留了原 Gram 的开销，并把长逆矩部分按物理块长度压缩；不能只写 `C/r`，因为转移值零的端点需要单位成本。该式不提供 `B,C` 的连续缩放、不支付晚态响应，也不自动把 `β∈[2,3]` 扩展到连续重整化轨迹。

## 7. 反向边界：这是充分判据，不是所有有隙理论必过

固定有限观测框架可能漏掉一个有隙晚态。取 `P` 在 `L²([1/4,1/2],4dλ)` 上乘以 `λ`，`v=1`。该理论的源间隙是 `log 2`，但只用词 `v` 的响应比例为

\[
 \frac{|\langle v,P^nv\rangle|^2}{\|P^nv\|^2}
 =\frac{c_n^2}{c_{2n}}\sim\frac4n\longrightarrow0.
\]

更一般，底谱端没有原子时，这里的归一晚态弱趋零，所以任何固定有限秩框架都可失败。全空间平移框架有无限秩，但在每个动量纤维只用有限词时仍可能保留连续质量阈值的同类障碍。必须分析具体谱纤维和观测重叠；有隙不保证这份指定字典给共同响应。

还有一个不同障碍：若词本来是空间差分 `g=(U_x−U_y)f`，它在零动量有确切因子 `e^{ip_x}−e^{ip_y}`。即使有正质量、晚态集中于小动量，这个框架的归一响应仍可趋零。**空间交换奇本身不等于空间差分。** Wilson 的取向剪切 `p_xz−p_yz` 不是同一词的两个平移；可耦合非平凡自旋在静止点的分量，不能只凭交换奇就宣称其零动量重叠为零。需要核对表示、静止态矩阵元和源匹配。

因此应并行检验：固定早期表、真实晚态、同一物理布局、完整空间响应、系数/逆矩成本、质量阈值是否原子、低动量是否被词的导数因子人为压掉。新增框架失败只否定这份充分证书，不是否定质量间隙。

## 8. 本次可复算范围

重新运行 `blocks.py`、`gram.py`、`odd.py`、`free.py`，输出均与固定版对应 JSON 相同。计数包括 200 组指数预算、1140 个有限真实块配对、40 个三角积分、196 个高斯多项式关系、49 组折叠弧、2624 个 Abel 对照、576 个复时间尾。自由场部分用已发布的 458 个 Green 元整数区间重算全部有限矩阵残差与有理判号，并运行脚本的独立浮点积分诊断；未重跑其整数热核区间生成器。

另附 `frame_bridge_check.py`：用有理数检查三项完整交叉 Schur/框架关系、1040 项物理步长压缩关系及一个严格有隙连续谱的固定秩失败例。解析证明在本报告，有限算例只检查实现与边界，不构成 Wilson 动力学证明。没有运行 Lean，没有生产链。

## 固定来源

- [mirror-width README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/README.md)
- [ODD](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/ODD.md)
- [BLOCKS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/BLOCKS.md)
- [GRAM](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/GRAM.md)
- [TEST](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/TEST.md)
- [mirror-state INNOVATION](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/INNOVATION.md)


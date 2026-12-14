# 第 99 轮　真实四维原场的两路径、协变谱与热态信息

2026 年 12 月 14 日。**本轮识别了一条能区分 \(SU(2)\) 和 \(U(1)^3\)
的真实短程机制，也给出了它的适用上限。尚未证明原支撑相的正质量间隙。**
取原四维各向同性 Wilson 律，不作弱磁替换。用 \(a\) 表十月轨道的物理格距，
\(\beta\) 表裸参数，左乘速度的度量取给定忠实表示的归一实迹。
本轮的三个不同谱必须区分。

| 对象 | 尺度 | 结论 |
|---|---|---|
| 一份原场上的 \(H_U=d_U^*d_U\) | 开盒宽度 \(\sqrt\beta\) 个格步 | [固定表示的逐根极限](math_tools/handoffs/2026-12-14/physical-holonomy99/LIMIT.md)，[两路径过渡曲线](math_tools/handoffs/2026-12-14/physical-holonomy99/KERNEL.md) |
| 配置空间的 Wilson 扩散 \(\mathscr L\) | 整个原场 | [水平和轨道二阶精确分解](math_tools/handoffs/2026-12-14/physical-holonomy99/ORBIT.md)，真实负方向仍在 |
| 普通 Gauss 转移及指定真空的能量 | 固定物理时距，或 \(s=C_0\log R\) | 以下三项充分条件，仍缺各自的动力学输入 |

## 一　从双旋转到真正的伴随运输

给定开盒两点，从给定首尾的格林路径中独立抽两条 \(\gamma,\gamma'\)。
每路权 \(8^{-1-|\gamma|}\)，归一和为 \(G_0(x,y)\)。
在**同一场**上读
\[
 \tfrac12G_0^2 E\|\operatorname{Ad}U_\gamma-\operatorname{Ad}U_{\gamma'}\|_{\rm HS}^2
        =(\dim G)G_0^2-\|G_U(x,y)\|_{\rm HS}^2 .
\]
\(G_U\) 是伴随开盒逆核。逐点改规范不影响读数，绕行差是闭环和乐上的伴随迹差。
\(U(1)^3\) 对所有场严格零，三个独立向量分量的人工叉积却可非零。
[有理矩阵及旧场](math_tools/handoffs/2026-12-14/physical-holonomy99/REPLAY.md) 复算这一区别。

令 \(g_4=\int_{[-\pi,\pi]^4}[\sum_j(2-2\cos p_j)]^{-1}dp/(2\pi)^4\)。
在固定紧连通群及任一固定光滑正交表示 \(\rho\) 上，
固定开矩形 \(\mathcal O\)，取 \(\epsilon=\beta^{-1/2}\)。
当各偶周期除以 \(\sqrt\beta\) 后趋无穷，
\[
  \lambda_j(\beta H_U|_{\epsilon^{-1}\mathcal O})
     \ \longrightarrow\
  \lambda_j(-\Delta_{\mathcal O}^{\rm Dir} I+3g_4 C_\rho)
       \quad\text{依概率，对每个固定 }j.
\]
\(C_\rho=-\sum d\rho(e_i)^2\)。
基本 \(SU(2)\) 的伴随势为 \(24g_4 I\simeq3.71840137 I\)。
设 \(m_i^2\) 为势的非零本征值，按重数计。
在距根 \(r\sqrt\beta\) 至 \(R\sqrt\beta\) 求两路径读数和，盒边远离，
其 \(L^1\) 极限为
\[
 {1\over8\pi^2}\sum_i\int_r^R (1-(m_i u K_1(m_i u))^2)\,{du\over u}.
\]
这里 \(K_1\) 表修正 Bessel 函数。再扩大外壳时，
对数首项每个活跃方向为 \(\log R/(8\pi^2)\)。
在十月裸轨道上 \(a\sqrt\beta\to0\)。
有色辅助传播在该长度上已经受到抑制，留下的正对数来自**自由项**。
带电圆群字符也可给正势，不能换掉所选表示。

推导依次见 [BUBBLE (1)–(4)](math_tools/handoffs/2026-12-14/physical-holonomy99/BUBBLE.md)、[SCALE (5)–(6)](math_tools/handoffs/2026-12-14/physical-holonomy99/SCALE.md)、
[FRAME (7)–(13)](math_tools/handoffs/2026-12-14/physical-holonomy99/FRAME.md)、[CROSS (14)–(19)](math_tools/handoffs/2026-12-14/physical-holonomy99/CROSS.md)、
[LIMIT (20)–(26)](math_tools/handoffs/2026-12-14/physical-holonomy99/LIMIT.md) 与 [KERNEL (27)–(30)](math_tools/handoffs/2026-12-14/physical-holonomy99/KERNEL.md)。
核心是只在固定格步模板上使用原曲率矩极限。
构造标架后先截到固定多项式阶，再取原格极限，然后放大阶数；
曲率乘积的二矩不可在阶数上免费取统一常数。

## 二　四维对数在哪里

1. [ROTATION (31)–(34)](math_tools/handoffs/2026-12-14/physical-holonomy99/ROTATION.md) 对任意非平坦背景、任意有钉子域和
   有符号顶点表，控制表示同一方向的二阶系数平方。
   三维至四维均受自由瞬态格林核控制；余维二的绕行对数是输入的能量。
   磁权及共同后验协方差留在 (34)。
2. [ORBIT (35)–(37a)](math_tools/handoffs/2026-12-14/physical-holonomy99/ORBIT.md) 在规变轨道上算完整二阶导。
   [TRANSVERSE (38)–(39)](math_tools/handoffs/2026-12-14/physical-holonomy99/TRANSVERSE.md)、[ANNULI (40)–(43)](math_tools/handoffs/2026-12-14/physical-holonomy99/ANNULI.md)
   及 [OPTIMAL (44)–(47)](math_tools/handoffs/2026-12-14/physical-holonomy99/OPTIMAL.md) 对横向动量 \(q\) 扣去零动量。
   在真实场上允许所有逐点有界方向，最优增量每格为
   \[
           {\kappa\over48\pi^2}q^2\log\min(\sqrt\beta,1/q)+O_{L^1}(q^2),
   \]
   其中 \(\kappa=C_{\rm ad}\) 为单群伴随 Casimir 的标量。
   纵向方向无首项。若允许任意稀疏方向只限总平方，
   [CONCENTRATED (48)–(50)](math_tools/handoffs/2026-12-14/physical-holonomy99/CONCENTRATED.md) 的高概率算子界仍只给同阶。
   固定物理动量需要跨越的 \(\log(1/a)\) 与这里的 \(\log\beta\) 不同阶。
3. [SEWING (51)–(55)](math_tools/handoffs/2026-12-14/physical-holonomy99/SEWING.md) 及 [TAIL (56)–(59)](math_tools/handoffs/2026-12-14/physical-holonomy99/TAIL.md)
   给所有接缝值共用的好盒，按坏盒中位数给低谱乘积的真实逆矩。
   对固定物理长度的两处重接，四个布局的轨道体积交叉比
   在任意固定阶矩下趋一，误差超任意格距幂。
   可以用格程 \(\beta^{7/4}\) 的闭路和替换对数轨道体积，连坏盒也积分。
   单缝费用、有限中心重数和水平商度量都未自动消失。
   不可用这一项代表整条接受率。

## 三　还需要哪一笔真实低温输入

下列为独立路线，均按所引上游条件回到原历史及其每个指定支撑相。
尚无任一项的无条件 Wilson 物理估计。

* [普通热态的四带熵差](math_tools/handoffs/2026-12-14/physical-spectrum99/README.md)。
  同一只 \(s=C_0\log R+O(1)\) 热圆、空间周期 \(R\)，
  第一空间轴切四等带，\(D_s\) 为三连续带减一带的热态 von Neumann 熵差。
  若同一提取有 \(D_s\le R^{\alpha+o(1)}\)，\(\alpha<3\)，
  则 \(C_0\Delta_\xi\ge\min(3-\alpha,2)>0\)。
  分离带之间的量子互信息已由沿横向读的普通迹上控。
  可另取[条件谱判据](math_tools/handoffs/2026-12-14/physical-spectrum99/CONDITIONAL.md)。
  两端仅一端钉单位物理小盒，另一端原条件二阶矩保留前
  \(\lceil e^{R^2}\rceil\) 根。若其平均权重超过 \((1+\delta)/R^3\)
  且 \(\delta>0\) 固定，可取 \(C_0\Delta_\xi\ge1\)。
* [同圆两端局部报告](math_tools/handoffs/2026-12-14/physical-swap99/LOCAL.md)。
  只用四个原积分的有界票，若预算 \(b\le R^{\alpha+o(1)}\)、
  平均票数下端 \(R^{-\zeta+o(1)}\) 且两指数都小于三，
  则 \(C_0\Delta_\xi\ge3-\max(1+\zeta/3,\alpha)>0\)。
  [四元数群](math_tools/handoffs/2026-12-14/physical-swap99/README.md) 为有限群精确对照。
* [固定物理小胞的条件核](math_tools/handoffs/2026-12-14/physical-bridge99/README.md)。
  在已读历史下评估中心条件律对所选参考的变化。
  按 [REVEAL](math_tools/handoffs/2026-12-14/physical-bridge99/REVEAL.md) 只需控制各自一份真实场上
  异常位置的连通集概率。非连通情形的有限商有独立处理。
  这一处所需的异常概率不是 (51) 的辅助颜色坏盒概率。

[来源与审计范围](math_tools/handoffs/2026-12-14/physical-holonomy99/SOURCES.md)　[复算入口及数表](math_tools/handoffs/2026-12-14/physical-holonomy99/REPLAY.md)　[卡片](math_tools/handoffs/2026-12-14/physical-holonomy99/card.json)

四卷冷包在解压根运行 `python3 -B replay-all.py`。
第 265 阶段空间亲和度的旧预算仍用[第 94 轮复核](math_tools/handoffs/2026-12-13/physical-speed94/LEGACY.md)，
旧 24 根签名不能支付 .94636 的目标。没有新增生产链。

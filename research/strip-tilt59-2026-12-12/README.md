# 第 59 轮　同一 Wilson 电缝的顺序观测与热迹检验

本轮把整片的空间响应与标签的互信息直接比较。四组稿件同时给出短矩形的原作用界、条件原面矩、后验协方差及两次空间反射的热迹二分。**没有取得连续正质量隙。** 这里把十月构造作为输入，支撑相、共同格族和极限顺序见[核对记录](math_tools/handoffs/2026-12-12/strip-tilt59/SOURCES.md)。

## 1　一个不需要预设空间试词的有限格不等式

一条真实时间电缝的两端在同一个平行框架内记为 \(X_j,X'_j\)，令 \(S_j=X_j+X'_j,\ D_j=X_j-X'_j\)。若 \(Y\) 为从原场生成的任意辅助数据，\(\xi\) 为另抽的标准高斯，则
\[
 \frac{\beta}{2}\sum_j\int_0^1
     E\big|E[D_j\mid Y,S_j+\xi/\sqrt{\beta t}]\big|^2\,dt
     \le I(Y;\Omega).
\]
上式整张空间片一次读取，所有分量用同一标签，所有时间步共用右端。允许观测按本缝中途的结果换方向，见 [ADAPTIVE (16)–(20)](math_tools/handoffs/2026-12-12/strip-tilt59/ADAPTIVE.md)。关键是在每步中对同一核拆分高斯强度，左右用相反的平移，同侧的两个 Gram 精确不变。Gauss 投影和每根时间键的框架都保留在原路径积分内。

* [HEAT (21)–(24)](math_tools/handoffs/2026-12-12/strip-tilt59/HEAT.md) 给终端场的逆二次型及无次数截断的延拓。真实后验协方差是一项单独的非负费用。在标量高斯检验中，单取前两项给 1.5，实际最优约 1.62945，显式延拓约 1.63629。
* [ARITHMETIC (10)–(15)](math_tools/handoffs/2026-12-12/strip-tilt59/ARITHMETIC.md) 处理整段可反射读数。半带长度一致的比较给 Jensen–Shannon 散度及奇异成本矩阵的对偶。这个比较没有把先验低秩当成随标签旋转的后验低秩。
* [LINEAR (1)–(4)](math_tools/handoffs/2026-12-12/strip-tilt59/LINEAR.md) 保留开弧的末端规范投影。[PRODUCT (5)–(9)](math_tools/handoffs/2026-12-12/strip-tilt59/PRODUCT.md) 允许一般环境函数。特别地，沿 \(\beta\asymp\log L\)，真 \(k\times m\) 矩形的弦长 \(p\) 阶矩至多 \(C_{G,p}\min\{1,(km/\beta)^{p/2}\}\)。该结论控制短环波动。

## 2　物理接入条件

\(R\) 为物理周期，\(a\) 为原格距，\(L=R/a\)。\(Z(t)\) 是最大本征值归一且包含真空的原转移热迹，\(S_2(t)=2\log Z(t)-\log Z(2t)\)。在 \(t_R/\log R\to C>0\) 的同一抽取上，若有 \(S_2(t_R)\le R^{\delta+o(1)}\)，有以下两种独立的充分条件。

| 额外要证的原场输入 | 对每个被覆盖的支撑相的推论 |
|---|---|
| [BUDGET (25)–(30)](math_tools/handoffs/2026-12-12/strip-tilt59/BUDGET.md) 同一有界词的反射误差趋零，归一费用 \(\mathcal B\le R^{\rho+o(1)}\)，\(\rho+\delta<3\) | \(\Delta_\xi\ge(3-\delta-\rho)/C\) |
| [对角反射](math_tools/handoffs/2026-12-12/innovations59/THERMAL.md) 同体积斜环与方环的配分对数差 \(\Gamma=o(R)\)，\(\delta<2\) | \(\Delta_\xi\ge(2-\delta)/C\) |

第二种比较也有完全不依赖于新试词的**反向**结论。若某支撑相在 \(0<E<g\) 有谱权，存在 \(c_g>0\)，对充分大的每个物理周期和各自充分细的格，必有
\[
    \Gamma\ge c_g R\qquad\text{或}\qquad
    \log Z(t)\ge c_g R^2(1+t)e^{-gt}\quad(0<t\le R/4).
\]
原格几何给 \(0\le\Gamma\le S_2(R/2)\)。[标量迹对照](math_tools/handoffs/2026-12-12/innovations59/MOMENTS.md)解释为何不能从已列出的短圆矩比较中自动删掉第一支。

## 3　同轮的原作用与后验结果

* [原面与方向导数](math_tools/handoffs/2026-12-12/bulk-soft59/README.md) 运用短矩形、轴向规范、离散 Hodge 分解及局部积分分部。以格步 \(r=\lfloor\beta^\alpha\rfloor,\ 1/4\le\alpha<1/3\) 计，给定半宽 \(2r+4\) 之外的原场后，面作用 \(\beta s_p\) 的条件均值与 \(\dim G/4\) 之差在固定阶矩范数中为 \(O(r^{-2}\log^C\beta)\)。大热窗的有界观测指数可取任意 \(\eta<4/3\)。
* [逐输出点与空间带](math_tools/handoffs/2026-12-12/heat-variance59/README.md) 将不同结论的分母分开。规范不变的任意 \(L^2\) 输入表在 \(Ne^{-4ct}\le\beta^{2+\eta},\ \eta<2/3\) 上有相对的预测和梯度上端。真实 \(b\) 步块以每 \(r\) 步一份中介的读法重构时，误差平方至多 \(r^2(C_0-C_b)/(4b^2)\)。这里的 \(t\) 是辅助群热噪声时间，\(N\) 为观测图顶点数。它与第 2 节的物理热迹时间不同。
* [空间复制及反射](math_tools/handoffs/2026-12-12/innovations59/README.md) 在原切片给定后复制一条短带，再用斜向的反射移动这两份观测。反射时共同边界的条件律与体积改变都需单独计入。

## 4　复算

用 Python 3、NumPy、SciPy。在解压目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

单独核对本页的有限代数可在项目根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/strip-tilt59/check.py
~~~

离线检查包括线性与非线性高斯特征、完整热圆的半段矩阵与标签、随记录改变且不对易的两次观测、逆费用，以及三个配套目录的独立检验。没有用有限模型替代无限体积或细化证明。

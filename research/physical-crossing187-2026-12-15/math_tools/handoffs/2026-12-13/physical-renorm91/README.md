# 第 91 轮　原 Wilson 裸参数平移与物理短周期

**本轮的核心是同一表示、同一真实 Wilson 作用上的精确尺度律。** 对十月指定群、原周期与 \(N,p\to\infty\) 联合极限，按第 83–90 轮注明的纸面输入，得到下列纸面推导。原 Lean 工程没有这些新定理。辅助时钟的逐字段转移和压强极限的分析均未形式化。质量间隙仍未解决。

## 1　尺度变换和相对常数

写 \(D=\dim_{\mathbb R}G,\ c_G=11 C_A/(24\pi^2)>0\)。裸参数在原 \(B_{N,p}\) 上加实数 \(h\)。\(P_h\) 是每物理四体积的对数配分，减去同一裸参数的全无限体积密度。\(S_h\) 为真空最高特征值归一后的普通对数迹，计全部 Gauss 投影后的重数。无位移下标表示 \(h=0\)。有
\[
 \boxed{\displaystyle
       P_h(\ell)=e^{-4h/c_G}P_0(e^{-h/c_G}\ell),\qquad
       S_h(\ell)=S_0(e^{-h/c_G}\ell).}
\]
第一式允许任意无穷边。第二式用于四根正有限边，亦确定按重数的普通能谱缩放。先对每个固定实 \(h\) 取得连续极限，形状和 \(h\) 在紧集上可以同时变化。上述恒等式成立后，可在极限表上让 \(h\) 无界变化。

若仅在最后一步把 \(d_N\) 换成 \(d'_N\)，\(d'_N/d_N\to\alpha>0\)，裸值不动，则新坐标中的位移是 \(h-c_G\log\alpha\)。压强变成 \(\alpha^4P_h(\alpha\ell)\)。要得到原来同名的表，在裸值上加 \(c_G\log\alpha+o(1)\) 即可。原盒固定 \(p\) 和联合极限的零点相差 \(a_p=\lim_N(B_{N,\infty}-B_{N,p})\)。两份完整历史即使同群同表示也须保留一个相对常数，见 [SCALING (R3)](SCALING.md)。还可用一条光滑单调的标定函数覆盖**任意**实格距趋零和**任意**实裸参数趋于正无穷，见 (R9)–(R11)。

证明按以下顺序阅读。

1. [CLOCK](CLOCK.md) 从十月 Bardo 的原量词选择整段时钟，使同一份辅助历史分别命中至多可数列给定格距的子列，误差为对数格距 \(o(1)\)。预先固定一个原周期。
2. [SUFFIX](SUFFIX.md) 在原固定周期上截取高段并提高参考强度，保证裸位移 \(h\to+\infty\) 时一直到 \(d_m=(\log h)^{A+o(1)}\) 的真实逐层推前。[PRICE](PRICE.md) 另给一种保留原全程标量结论的改写。两种改写的源码检查均未编译。
3. [DET](DET.md)、[HOLONOMY](HOLONOMY.md) 由树规的四个整圈、统一的扭转行列式和对径读数，证明真实原半时长的对数迹至少为 \((D/4-o(1))\log h\)。这一结论允许 \(h\) 与 \(N\) 同时发散，只要 \(b_N\ge200(1+h)\)。[ESCAPE](ESCAPE.md) 另处理低于这个门槛的全部 \(N\)，把标定中的裸值搜索范围扩大到整个正半轴。
4. [SCALING](SCALING.md) 用这一下端排除相配网格上的无界裸差和非零位移周期。以有限格热迹的最右合格裸值定标，证明任意有界对数格距增量对应的裸增量都有极限，再用已知一阶斜率的 Cesàro 平均定出数值。无需假设热迹随裸参数单调。[CHECKPOINTS §1](CHECKPOINTS.md) 展示了单靠标量漂移界的两个反例。

## 2　物理短圆和任意矩形

[THERMODYNAMICS](THERMODYNAMICS.md) 给固定形状和至少一根无穷边的畸变形状公式。令 \(p_h(t)=P_h(t,\infty,\infty,\infty)\)，则
\[
 \lim_{t e^{-h/c_G}\to0} t^4p_h(t)=\frac{D\pi^2}{45},\qquad
 \sup_{0<t\le1} t^4P_0(\infty,t,t,t)<\infty .
\]
更一般地，若 \(1\le k\le3\)，
\[
 \lim_{X\downarrow0} X^4P_0(X^k,\infty^{4-k})
     =\frac D{\pi^2}\sum_{0\ne j\in\mathbb Z^k}|j|^{-4}.
\]
这里形状中的幂表示边数。每色的 \(k=1,2,3\) 系数约为 \(0.219325,\ 0.610644,\ 1.675074\)。其中 \(k=1\) 与第 90 轮单轴结论一致。后两式给对应上端的反向。

[UNIFORM (T7)–(T9)](UNIFORM.md) 可同时处理四根任意变动的边。写 \(X\downarrow0,\ b_i\in[1,\infty],\ V_b=\prod b_i\)，则
\[
           X^4P_0(X\mathbf b)
               = \frac{L(X)}{V_b}+\mathcal P(\mathbf b)+o(1)
\]
的误差在整个倒长度紧立方体上一致趋零。\(\mathcal P\) 连续，显式级数见 [RECTANGULAR (E1)](RECTANGULAR.md) 和 [UNIFORM §1](UNIFORM.md)。无穷体积的倒数取零。四个谐分量给
\[
 \begin{split}
 b(X)&=1+\log(1/X),\\
 L(X)&=\tfrac D2\log b(X)+\mathbf1_{D=3}\log(1+\log b(X))+\Lambda_G .
 \end{split}
\]
\(\Lambda_G\) 在 [SHAPE (A2)](SHAPE.md) 给出，使用指定颜色度量并保留不连通群的有限分支。标准二维表示的 \(SU(2)\) 有 \(\Lambda_G\simeq-5.1767924368\)，复核见 [CHECKPOINTS](CHECKPOINTS.md)。四根有限边同时缩小时 \(L(X)/V_b\) 一般不能省略。

对有限三维空间周期 \(\mathbf L\)，若 \(t\to0,\ \min_iL_i/t\to\infty,\ W=(\prod_i L_i)/t^3\)，则
\[
             S(t;\mathbf L)=L(t)+\tfrac{D\pi^2}{45} W+o(W),\qquad
             H(t;\mathbf L)=L(t)+\tfrac{4D\pi^2}{45}W+o(W).
\]
\(H\) 为热谱 Shannon 熵。即使 \(W\) 与 \(L(t)\) 同阶也适用。有限形状的时间导数和两种谱计数见 [STATISTICS](STATISTICS.md) 及 [UNIFORM (N3)](UNIFORM.md)。

## 3　证明路线与风险集中点

| 论证 | 直接使用的页面 | 应优先复核的环节 |
|---|---|---|
| 较粗的双对数幂上端 | [SEAM](SEAM.md) 或 [第 90 轮 FOUR](../physical-infra90/FOUR.md) | SEAM 先用下一尺度粗压强选停止层，按四轴棋盘控制所有指定坏胞，再只对切口边分箱。使用 MULTI 的第 1 节，无循环。 |
| 单轴首项的短证明 | [WIRING](WIRING.md)、[DIAGONAL](DIAGONAL.md)、[TORUS](TORUS.md)、[SHORT §5](SHORT.md) | 真实高层后验不作逐条件概率假设。固定输出时只做单向比较，反向来自整圈对角带积分。 |
| 有限形状的常数 | [SLICE](SLICE.md)、[VOLUME](VOLUME.md)、[SHAPE](SHAPE.md)、[RECTANGULAR](RECTANGULAR.md) | 扭角剔零的行列式与规变纤维体积相消。三维代数多一层对数。 |
| 多轴缩短和真空归一 | [REVERSAL](REVERSAL.md)、[COMPRESSION](COMPRESSION.md)、[MULTI](MULTI.md)、[SMALL (V4)](SMALL.md)、[THERMODYNAMICS](THERMODYNAMICS.md) | 以三带倒序给有界范数检验，上一矩形的全变差近似足够。最后用时间单调确定无限时间端。 |
| 另一条立方盒证明 | [MOMENTS](MOMENTS.md) | 对径两带平方根的矩与半整数热时。 |
| 不经短格拼接的上界 | [ORBIT](ORBIT.md)、[GAUSS](GAUSS.md)、[BANDS](BANDS.md)、[UV](UV.md) | 互信息上界与真空归一下界使用同一零模总量，差为 \(O(1)\)。 |
| 不经短格反向的单轴下界 | [COLLISION](COLLISION.md)、[BOSON](BOSON.md) | 原格可逆转移上的正定检验、有限个横向模。 |

## 4　未解决的部分

由尺度律和原 \(t^2p_0(t)\) 非增，负位移有 \(p_{-A}(t)\le e^{2A/c_G}p_0(t)\)。统一的 \(A\ge0\) 上端 \(p_{-A}(1)\le C\) 等价于 \(\sup_{t\ge1}t^4p_0(t)<\infty\)，本轮未获该界。短尺度结果没有建立低温指数下降、支撑相唯一、无限体积物理谱正隙或完整四维构造的质量间隙。

[来源及复算说明](SOURCES.md) 列出十月代码的直接回查、依赖纸面结果、数值与只读源码检查。[CHECKS.txt](CHECKS.txt) 为本次运行结果。

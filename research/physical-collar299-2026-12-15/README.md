# 第 299 轮　从三向交角到一根原边的双支返回

2026-12-30。沿 [#277 A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#290 SR1](math_tools/handoffs/2026-12-15/physical-relay290/Clockwork.md) 和 [#297 FX24–27](math_tools/handoffs/2026-12-15/physical-flux297/Exchange.md)。本轮的结论均为有限格不等式及其同史必要条件。**大交线费用迫使一只小截面在读完真实前缀后仍保留可见的返回。** 需要检验的长时刻与两端距离的格步数平方同阶，步数分布显式给出。

## 1　直接可证伪的条件

固定同一裸史、指定相，普通全尾 S1、真实短时正格步、完整 Gauss 热迹及所有重数和 A277.4–5 的无界支。取 A277.9 的原立方主峰，记 \(L=\log X\ge e^{5m},\ T\sim mL,\ b=L^2\)。下列平均全按未筛选峰圆。分母和留缝见 [几何输入](math_tools/handoffs/2026-12-15/physical-collar299/RectangleMain.md)。先列每个物理前缀、布局和分母，在原外盒走相容整步细限，再沿同一提取扩外盒，最后升物理层。未假设不同裸史可互换。

* **二向。** 同一处交线，一只窄矩形给两堵短侧壁，中央私墙与两端合并的交换均值记 \(R\)。[CF1–6](math_tools/handoffs/2026-12-15/physical-collar299/Rectangle.md) 给 \(s_2\le6R+o(b)\)。可同时摆 \(e^{o(b)}\) 种预定尺寸，并对同一份首样本逐交点取小。几何余量包含 \(T\lambda^{-3}\)，必须 \(o(b)\)。
* **三向。** [T1–7](math_tools/handoffs/2026-12-15/physical-collar299/Triple.md) 和 [A1–8](math_tools/handoffs/2026-12-15/physical-collar299/Angle.md) 把问题缩到一个短方柱及一只上项矩形。短方柱只给四堵短侧壁，三张私横截面的同一读法记 \(Q\)。在 A8 的几何下
\[
          s_3\le 12Q+132R+o(b).
\]
例如一组相容二幂 \(0<r\le\alpha<\delta/8,\ \delta<1/(8M)\)，方柱为 \([0,\delta]^2\times[-r,r]\)，矩形为 \([0,\alpha/2]\times[-\alpha/4,\alpha/4]\)，未列轴绕满，\(T\alpha^{-3}=o(b)\)。[两张严格正对照表](math_tools/handoffs/2026-12-15/physical-collar299/Models.md) 说明只看普通热表或二向短矩形仍会漏项。
* **原单边。** 对上两种几何都给真短壁 \(Z\)。逐条读取中央私墙 \(A\)。每次只钉实得 \(G=(Z,A_{<e})\)。两端 \(B\) 保持活动。在同一真实根上独立做两支原条件热浴，先共抽步数 \(N\)。令 \(r_{e,N}(\omega,x)\) 为给原根后的单边末值密度对这一前缀下的原边缘密度比。定义
\[
 \begin{split}
 k_{e,N}(x)&=E_{\omega\mid G}\,r_{e,N}(\omega,x)^2,\qquad
 H=\sum_{e\in A}\log E_N k_{e,N}(U_e),\\
                 R\ \text{或}\ Q
 &\le 1+\frac{\mathrm e}{\mathrm e-1}E_\mu\min(b,H).              \tag{1}
 \end{split}
\]
\(U_e\) 是当前实得值。定义 \(k\) 时积分的根只给前缀，不能再钉该值。平方在给步数和根后作，未将两支私币或不同前缀混合。整墙最多付一次 \(b\)。更好的是可以按已读值对预列合法检验取小。原边更新本身仍须满足 [F3](math_tools/handoffs/2026-12-15/physical-collar299/Prefix.md)。[停止论证](math_tools/handoffs/2026-12-15/physical-collar299/Stopping.md) 给出读前、读后两种费用的相容版本。若 \(s_2\ge\epsilon b-o(b)\)，必须 \(E\min(1,H/b)\ge(1-e^{-1})\epsilon/6-o(1)\)；若三向费用同样大而二向短矩形已小，短方柱的相应下端为 \((1-e^{-1})\epsilon/12-o(1)\)。

**指定步数。** 用 [F6–11](math_tools/handoffs/2026-12-15/physical-collar299/Prefix.md) 的四色回文单边热浴，令 \(d\) 为两端到中央的格步数，\(m_0=\lfloor(d-1)/6\rfloor\)。回文的相邻同色投影合并如 [复核第 4 节](math_tools/handoffs/2026-12-15/physical-collar299/Stopping.md)。固定 \(k\ge2\)，\(l=\lfloor(m_0-1)/k\rfloor\ge1\)，\(\theta=2l(l+1)/3\)。取 \(N=1+\sum_{i=1}^k J_i\)，各 \(J_i\) 独立几何、从零起、均值 \(\theta\)。在任何固定正物理前缀，墙有 \(O_{\rm geom}(d^3)\) 根边，若 \((1+\beta)^{3/2}=d^{o(1)}\)，任一 \(\xi<2\) 取 \(k>3/(2-\xi)\) 后，\(N\le d^\xi\) 的总超额贡献已趋零。放大 \(k\) 仍须先固定。另一种可从随机色步接末次指定原边重抽，使用 \(m_0=d\)。

这给出一个可检验的目标。在指定两只局部试验上，若 \(H/b\to0\) 依概率，即可从该布局的 SR1 消去 \(s_2,s_3\) 两笔。**还缺原 Wilson 实际的 \(H\) 上端。** 本轮没有把辅助更新的时间或谱识别为物理传递时间或质量，也没有把消掉 \(s_j\) 直接说成排除 A277.4。

## 2　可替换的原场检验

|正文|可检验量与限制|
|---|---|
|[CF7–13、20–21](math_tools/handoffs/2026-12-15/physical-collar299/Transfer.md)、[CF14–19](math_tools/handoffs/2026-12-15/physical-collar299/Force.md)|单臂开核的任一正长子段，或朝内各一张电面力的连通协方差。外部两端的真实耦合始终保留。|
|[CA1–10](math_tools/handoffs/2026-12-15/physical-collar299/Pairing.md)、[G1–3](math_tools/handoffs/2026-12-15/physical-collar299/Spectrum.md)|给定两臂后用真端边缘加权的迹范数与平均亲和度。把实得半侧壁放回端点可用共同 Gram 谱。|
|[CR1–8](math_tools/handoffs/2026-12-15/physical-collar299/Loop.md)、[P1–13](math_tools/handoffs/2026-12-15/physical-collar299/Cross.md)、[短回路反查](math_tools/handoffs/2026-12-15/physical-collar299/Rare.md)|两笔单端信息、一笔闭合 Perron 修正和三笔条件 KL。不同短壁下名义反射正性不保证修正非正。|
|[R1–6](math_tools/handoffs/2026-12-15/physical-collar299/Rank.md)|有符号试核的实际绝对比只收一阶。两端同时用时保留给中墙与远墙后的二阶费用。|
|[D1–6](math_tools/handoffs/2026-12-15/physical-collar299/Diagonal.md)、[观测投影](math_tools/handoffs/2026-12-15/physical-collar299/Projection.md)|热核对角、实际方向和有限观测余量。原中墙概率上的对数均值可替代全热迹对数，逐样本截断可免对数损失。|
|[W1–10](math_tools/handoffs/2026-12-15/physical-collar299/Walk.md)、[单程截断](math_tools/handoffs/2026-12-15/physical-collar299/Stopping.md)|有限辅助更新的返回和路径似然。精确差式需可积性，截断版允许路径均值发散。|

普通 \(U(1)\) 亦有局部条件传播。三色 Maxwell 的 \(E=2\pi/x\) 在方盒 \(x=Y\) 时 \(YE=2\pi\)，在固定 \(Y,Z\) 后纵长 \(x\to\infty\) 时趋零。固定形状同比放大的共形候选若热表有界就没有当前立方峰输入。固定 \(Z_c=1/T_c\) 后才扩大的三维 Ising 临界极限另计。未排除这些对照下的单边慢方向。没有证明生产 S1、有限纵长单尺度 32 或指定相正隙。

## 3　复算和来源

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[主入口](math_tools/handoffs/2026-12-15/physical-collar299/check.py) 运行九个独立脚本。[first](math_tools/handoffs/2026-12-15/physical-collar299/first.py)、[triple](math_tools/handoffs/2026-12-15/physical-collar299/triple.py)、[cuts](math_tools/handoffs/2026-12-15/physical-collar299/cuts.py)、[models](math_tools/handoffs/2026-12-15/physical-collar299/models.py) 核对真实几何、条件分母和有限反查。[loop](math_tools/handoffs/2026-12-15/physical-collar299/loop.py) 核对 768 张异臂表及镜像、两组锐例、无进位等差计数和 CR7 有理夹逼。[cross](math_tools/handoffs/2026-12-15/physical-collar299/cross.py) 核对 1,024 个正原子、16 对侧壁和稀有反查。[rate](math_tools/handoffs/2026-12-15/physical-collar299/rate.py) 复算 660 列后验与 180 组球条件式。[paths](math_tools/handoffs/2026-12-15/physical-collar299/paths.py) 检查 1,000 组条件更新路径、18 条多走一步即失配的链、5,959 个有理多项式点、2,124 组随机时刻尾界、693 项停止试验及 1,728 组有限谱式。[stops](math_tools/handoffs/2026-12-15/physical-collar299/stops.py) 另核 528,320 项实得停止估计和 12 条随机色更新。浮点测试只查实现与等式的一致性。以 [Audit.lean](math_tools/handoffs/2026-12-15/physical-collar299/Audit.lean) 核标量式，允许的公理只有 propext、Classical.choice、Quot.sound。未形式化路径条件律或连续极限。没有新生产链。

[无等差构造与图论来源](math_tools/handoffs/2026-12-15/physical-collar299/Loop.md) 和 [谱熵方法](math_tools/handoffs/2026-12-15/physical-collar299/Diagonal.md) 均在对应页注明；所需论证在本目录内给出。外部更新复查使用 [公开数学稿固定提交](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，不引用未经独核的四维红外推断。

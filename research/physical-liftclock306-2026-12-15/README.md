# 第 306 轮　短横周期上的原路热核与中心缝

2026-12-30。解决 [第 305 轮第 7 节](math_tools/handoffs/2026-12-15/physical-sequence305/Sequence.md) 留下的常号投影问题。改用整圈的伴随表示、允许重复提升，并把高频换元的比较高斯平移到截面均值。本轮也给出最短横周更短、号序不周期、不同步极少或总纵长任意大的统一结论。没有取得物理低温上界。

## 原场与结论

四维纯基本表示 \(SU(2)\) 周期 Wilson 场，正边概率 Haar，反边读逆，作用
\(S=\sum_p(1-\operatorname{ReTr}U_p/2)\) 每个正面一次，密度正比于 \(e^{-\beta S}\)。纵周 \(N\to\infty\)，三横周最小值为 \(n_0\)。取
\[
              \beta\to\infty,\qquad n_0\ge c_0\beta^{1/16}\log\beta
               \quad(c_0>0\text{ 固定}).                     \tag{1}
\]
任意 \(k\le N\) 连续纵步，用同一条横轴作固定整数宽 \(h,h'\ge1\) 的借道。三条原路按负侧、原边、正侧记为 \(X_1,X_2,X_3\)。各步
\(A=X_1 X_2^{-1}, B=X_3 X_2^{-1}\)，正号读 \(ABX_2\)，负号读 \(BAX_2\)。两张预定表 \(\sigma,\tau\in\{\pm1\}^k\) 的有序积分别记 \(G_\sigma,G_\tau\)。不在原场上插入新噪声或重抽原键。

记 \(s_a=(\sigma_a-\tau_a)/2,\ d=\sum_a s_a^2\)。沿 [原滞后表](math_tools/handoffs/2026-12-15/physical-alternating304/Alternating.md)，\(J_{a,1},J_{a,2}\) 是 \(A_a,B_a\) 的有向边流，\(G_4\) 为无限四维格边分量上的正拉普拉斯逆。令
\[
 \delta_j=\det(\langle J_{0,l},G_4J_{j,r}\rangle)_{l,r=1,2},
 \qquad D=\sum_{a,b<k}s_a s_b\delta_{|a-b|}.
\]
对每个固定非平凡最高权 \(i\)，精确到一致的绝对 \(o(1)\)，
\[
       \frac{E\chi_i(G_\sigma G_\tau^{-1})}{i+1}
              =\exp\!\left[-4i(i+2)D/\beta^2\right]+o(1).     \tag{2}
\]
若 \(\liminf d/\beta^2>0\)，相对及联合密度分别与 \(k_{4D/\beta^2}(x)\)、\(k_{4D/\beta^2}(xy^{-1})\) 的一致差趋零。\(k_t\) 用单位三球、概率 Haar。联合趋积 Haar、相对趋 Haar 与 \(d/\beta^2\to\infty\) 等价，含满周。对 \(d=o(\beta^2)\) 只给相对元依概率趋一，不给在一点附近的一致密度逼近。

这把 [C1](math_tools/handoffs/2026-12-15/physical-sequence305/Capacity.md) 的原平均最优热误差也带到 (1)。给总长 \(k/\beta^2\to u\in(0,\infty)\)，热分辨率 \(t\downarrow0\)，事先分配在至多 \(M\le2^k\) 个号表上的概率，在一份原场读得 \(\mu_U\)。
当 \(Mt^{3/2}\to\gamma\in(0,\infty],\ k^{-1}\log(t^{-3/2})\to R\)，有
\[
       \min E\|k_t*\mu_U-1\|_2^2\longrightarrow
       \frac{\sqrt\pi}{4\cdot2^{3/2}\gamma}+k_{2uF(R)}(1)-1.
                                                               \tag{3}
\]
\(F(R)\) 是平稳符号过程在熵率至少 \(R\) 下的单位长度最大滞后二次型。特别，单纯增加码本大小不能替代总长度超过 \(\beta^2\) 量级。预定性不可丢。

## 证明次序与两项容易混淆的误差

1. [Torus HT1–11](math_tools/handoffs/2026-12-15/physical-liftclock306/Torus.md) 先在 \(n_0\gtrsim\beta^{1/12}\) 做完整长短图和原分母论证。HT8 同时保留所有允许横向绕数并先按每条非负的迹差下换概率。HT11 将一块偏角大事件在不整除的真周期上复制。[Audit](math_tools/handoffs/2026-12-15/physical-liftclock306/Audit.md) 核对迹、压缩逆及原边重复求导，并给不能在任意长圆同时控制全位置的例子。
2. [Chart](math_tools/handoffs/2026-12-15/physical-liftclock306/Chart.md) 及 [Support L2](math_tools/handoffs/2026-12-15/physical-liftclock306/Support.md) 将第一次规变半径从 \(Ce r^2/n_0\) 改为 \(Cer\)。每改一根短轴走法只插一个整圈；循环余数要在缝处重新提升。对高频估计，[Direct](math_tools/handoffs/2026-12-15/physical-liftclock306/Direct.md) 用固定正交投影。[Trace T6–11](math_tools/handoffs/2026-12-15/physical-liftclock306/Trace.md) 再将比较高斯平移到此输出的平均值，保留 \( -\beta\|F_*\|^2/4\) 支付行列式交叉。这样容许一阶逆对角长到 \(O((1+r^2/v(r))\log\beta)\)。
   另见 [Hybrid Y1–12](math_tools/handoffs/2026-12-15/physical-liftclock306/Hybrid.md) 的独立截面证明，只移动最短横周以内的点规，对低频按有效秩付一次。两法取一，共用 G29 的压缩体积和小场覆盖。
3. [Log Z2–8](math_tools/handoffs/2026-12-15/physical-liftclock306/Log.md) 在 (1) 重定全部尺度。令 \(H=\log\beta\)，取 \(r=\beta^{1/4}H^{-3/2}, s=\beta^{1/4}H^{-11/4}\)。由 HT8–11 及新估计，对每条预定横向 \(M'\) 圈
\(\|\operatorname{Ad}H_{M'}-I\|_p\le C_p M'/s\)。它不控制基本表示，中心缝使 \(E|H_{M'}-1|^2=2\)。
4. 用 [Second E3–25](math_tools/handoffs/2026-12-15/physical-liftclock306/Second.md)，按 [Trace T14](math_tools/handoffs/2026-12-15/physical-liftclock306/Trace.md) 改 E22、按 [Log Z7–8](math_tools/handoffs/2026-12-15/physical-liftclock306/Log.md) 改尺度。大半径 \(R_0=\beta^{5/32}H^{-23/16}\) 只在通用覆盖使用，E19、E25 的原嵌入小盒取半径至多 \(\lfloor n/128\rfloor\)。对重复提升的原边只作一次分部，散度保留。E17 中对非零移格先求完一张面上的有向和，再付伴随误差。归一后的三处主要余量为 \(H^{-1/8},H^{-5/4},H^{-1/8}\)。[Lift](math_tools/handoffs/2026-12-15/physical-liftclock306/Lift.md) 给原幂次的另一推导。
5. 用 [Support 第 3–4 节](math_tools/handoffs/2026-12-15/physical-liftclock306/Support.md) 的稀疏支撑和全段切口，得到 (2) 及 (3)。L1 与 T1 分别保留只用有界一阶逆、允许一阶逆增长的两种中间证明；在 (1) 采用 Z1。三种证明的尺度不能逐项混选。

## 对照、余项与复算

* 紧致 \(U(1)\) 或三份逐分量对易的 Maxwell 变量逐场 \(AB=BA\)。真实交叉积来自基本表示的群乘法，不能给三色交换模型硬置叉积。整个论证都未由方盒 \(x=Y\) 的 \(Y(2\pi/x)=2\pi\) 推出固定 \(Y,\ x\to\infty\) 的纵模下端。
* 伴随物质的 Banks–Zaks 或热边界 \(\mathcal N=4\) 改变电核、外场下的私键律和高频行列式。本文只用纯作用，没有排除一般共形窗口的论证。
* 两表按原边计数相同，中心翻转在相对词中消去。在 \(Z_c=1/T_c\) 的 Ising 解禁闭临界态，此工具没有给中心奇模间隙。也未付固定物理厚度、指定相的低温真迹或全零动量反向上端。

本轮使用标准经典有限格积分、实分析与表示论。端点 \(n_0\asymp\beta^{1/16}\) 仍开放。未测新生产场。Lean 只核 [25 条标量](math_tools/handoffs/2026-12-15/physical-liftclock306/Audit.lean)，不涵盖完整原场论证。用下式从本目录复算，Lean 4.32.0 及 mathlib 由项目环境提供。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
```

八份程序检查尺度、懒步、整圈、跨缝、原边微分、支撑和行列式。有限取样及数值对照的用途是查错，所有极限依赖上述解析论证。固定参数的替代值与逐项误差见 [复算入口](math_tools/handoffs/2026-12-15/physical-liftclock306/check.py) 和各页。

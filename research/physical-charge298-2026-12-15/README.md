# 第 298 轮　同一批面力的两条真接路

## 1　可以保留和可以丢掉的信息

四维各向同性基本表示 \(SU(2)\) 普通 Wilson 原场，每个正向面计一次，正边概率 Haar。每一层从 \(m\) 根互不共面的原时间键读六钉面力，沿片内预置接头搬至同一根点取平均。两路共享每一份力，只改变纵向接路。分别乘回自己接路的逆，得到一对单位四元数 \(Z,Z'\)。正票原样读出，负票保留每一份力的模长，把第二路的方向逐层独立旋转。目标是从多组末端读数区分两票。所有组都在同一只原圆中使用同样的两根纵线。接路不交给判别者。

沿 [SY1–2](math_tools/handoffs/2026-12-15/physical-charge298/Sync.md) 的几何，层数 \(q\le N_0\)，\(t=q/(6\beta m)\to t_*\in(0,\infty)\)，\(\beta,m,N_{\min}/\beta\to\infty\)。两根线的横距 \(a\ge2\)，固定或沿 \(a\to\infty,\ a/\beta\to A\)。为简洁用 \(t\) 再表极限 \(t_*\)。\(J\) 由[原矩形](math_tools/handoffs/2026-12-15/physical-tube288/README.md)校准，固定距时为 \(1/[8(g-G_a)]\)，增长距时为 \(e^{-8g A}/(8g)\)。取 \(J>0\)。各组在给定接路和全部未入组记录后独立。总组数为 \(G\)，每层须同时容下 \(Gm\) 个选点和两条线，备用组另计。

| 每组读数 | 非退化判别所需组数 | 达到极限的统计量 |
|---|---:|---|
| 两端点，所有组共同共轭取商 | \(m\) 量级 | 九个联合分数之和的平方长 |
| 每组单独取共同共轭类 | \(m\) 量级 | 两路热得分的内积求和后平方 |
| 只给重连符号 \(\operatorname{sgn}(\Im Z\cdot\Im Z')\) | \(m\) 量级 | 正负号总和的平方 |
| 只给两个半迹，按 LA6 分组 | \(m^2\) 量级 | 两个径向得分的样本协方差 |

相对表中组数趋零，最优事件概率差趋零。比值发散，最优差趋一。[LA1–6](math_tools/handoffs/2026-12-15/physical-charge298/Test.md) 及 [BT1–5](math_tools/handoffs/2026-12-15/physical-charge298/Bit.md) 给临界处的精确差。特别地，\(m\ll G\ll m^2\) 时**一个重连符号足以几乎无误地区分，两个未重连半迹却失去判别力**。一位读法用预置分组即可，负票也可在同场上由备用选键实现。共同共轭轨道保留相对方向。

## 2　证明和复算的分界

1. [六面力](math_tools/handoffs/2026-12-15/physical-charge298/Charge.md) 给出不同选键组、同一接路的交换子曲线 \(\frac38(1-e^{-4t})^2\)。[热核](math_tools/handoffs/2026-12-15/physical-charge298/Heat.md)、[一致 TV](math_tools/handoffs/2026-12-15/physical-charge298/Uniform.md)、[多项式读数](math_tools/handoffs/2026-12-15/physical-charge298/Polynomial.md) 处理单路。[审计](math_tools/handoffs/2026-12-15/physical-charge298/Audit.md) 的中心偶性与接头约定在主文生效。
2. [同步极限](math_tools/handoffs/2026-12-15/physical-charge298/Sync.md) 用同一原场上接路的相对伴随矩阵和，得到九维正态及半迹协方差的卡方极限。[联合平滑](math_tools/handoffs/2026-12-15/physical-charge298/Smooth.md)、[任意阶尾](math_tools/handoffs/2026-12-15/physical-charge298/Cutoff.md) 及[两格反查](math_tools/handoffs/2026-12-15/physical-charge298/Sharp.md) 处理高频。两次展开均相对真实条件边缘积，见 [MI1–6](math_tools/handoffs/2026-12-15/physical-charge298/TwoOrders.md)。先平均外部再取 KL 会改变第二阶的系数。
3. [物理边界](math_tools/handoffs/2026-12-15/physical-charge298/Gap.md) 说明为何补上一个未测空隙不会增加这类读数的热时间。即使物理横距消失也可有 \(J=0\)，例如 \(\beta=m=n,\ q=6n^2,\ N_{\min}\ge6n^2,\ a_{\rm lat}=n^{-2},\ a=\lfloor n^{3/2}\rfloor\)。此时上表的有限比值极限均为零。不给变化 \(J\) 的相对估计。原交换群伴随恒等，两路同向，所用混合证明失效。方盒、固定横向后增长纵边的 Maxwell 对照、共形窗与固定临界短周分别见 Gap。人为的 \(t\) 尚未给出长距物理转移、S1、单尺度 32 或指定相正隙。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
~~~

本目录内运行。[选键](math_tools/handoffs/2026-12-15/physical-charge298/first.py)、[两路角向](math_tools/handoffs/2026-12-15/physical-charge298/smooth.py)、[有理数](math_tools/handoffs/2026-12-15/physical-charge298/exact.py) 和[端点](math_tools/handoffs/2026-12-15/physical-charge298/endpoints.py) 各在独立进程。包含 256 个表示迹、2,000 对重连与 24,000 次共同旋转、24 组普通热核和极限分布标定。取示意参数 \(t=1,J=1/2,\ell=1\) 时，表中前三行 \(G/m\to\ell\) 的 TV 约 .002028、.000591、.000372。末行 \(G/m^2\to\ell\) 的 TV 约 .023912，用了不同数量的组。数值积分只作常数反查。没有生成生产场或测量 Wilson 极限。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-charge298/Audit.lean) 只核 49 条标量代数与不等式，概率、光滑性、条件极限与几何选择均为纸面论证。

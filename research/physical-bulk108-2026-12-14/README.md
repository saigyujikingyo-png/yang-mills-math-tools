# 第 108 轮　立方空间的短圆、整数绕数和原热浴

**目标仍开放。** 本轮推进了三个环节。一个固定物理立方空间可替代上一轮的长方盒。整数绕数排除了剩余谱中沿长轴仅一次增长的分支。基本 \(SU(2)\) 原格上可同时控制固定物理盒内每一对共面边的条件热浴隙。尚缺对整片热谱或等效动力学量的低温上端。

本页用「严格初值」简称[原相回传](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)中的严格有限初值。沿用[第 107 轮来源与范围](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)中的紧单群、表示、共同原历史、全 Gauss 谱、中心、时钟及指定支撑相。固定每一组有限物理形状、缝及误差，先在每个充分大的原外盒上作细化，再沿同一提取放大原盒，随后才在同一张相容实表中研究物理长度放大。结论有赖于上游纸面前提，包括四轴正转移、实际斜缝和逐相回传。没有在抽取过程中改变群或删去非平凡中心扇区。

## 1　只看一只空间立方的短圆

在 \(u^3\) 的空间，时间取 \(\tau u\)，\(1/2\le\tau\le\tau_*<1\)。下标 \(j\) 表示 \(u_j=2^j u_0\)，其中 \(u_0>0\) 固定。每层都可独立选 \(\tau\)。令 \(A\) 为该普通圆上完整两对径片联合密度的**逐点**平方根。其算子幂给出
\[
        r=\operatorname{Tr}A^4,\qquad s=\operatorname{Tr}A^6,\qquad
        X=1/r,\qquad Q=(s-r^2)/r^3 .
\]
各量先在真实有限圆上形成，再按原限序取值。缺少严格初值时，所有整数段 \([a,b)\) 必满足
\[
       b-a\le C\left[1+\log X_a+\sum_{a\le j<b}\log(1+Q_j)\right].
\]
在一列任意段上右侧括号除以段长趋零，足以推出所有指定支撑相的共同正隙。段从固定点出发时，不需要另给 \(X\) 增长界。用 \(u=u_0e^x\) 与可测的 \(\tau(x)\) 时，还有同样的积分版。见[半边长 (1)–(10)](math_tools/handoffs/2026-12-14/physical-bulk108/CUBE.md)、[可变比例 (16)–(19)](math_tools/handoffs/2026-12-14/physical-bulk108/RATIO.md)与[独立核查](math_tools/handoffs/2026-12-14/physical-windcheck108/CUBE.md)。

当 \(Q_j=O(1)\) 时，无严格初值另要求
\[
        \liminf_j Q_j>0,\qquad
        \liminf_j \frac{\|A_j\|_{\rm op}^2-r_j}{r_j^{3/2}}>0 .
\]
第二式用下节的整数绕数和压强下端。只看一张抽象热谱不能从第一式推出第二式。其[有限幂读法](math_tools/handoffs/2026-12-14/physical-windcheck108/CUBE.md)保留了大重数下的误差。

**局部作用差。** 用 \(u/2\) 作时间单位，\(K_t\) 为本空间首根归零的普通热迹，\(X_t=K_t^2/K_{2t}\)。记 \(\delta=1-K_{3/2}^2/(K_1K_2)\)。在无初值反设下，对任何正、连续、非增的 \(w\) 必有
\[
    \int_0^\infty \frac{w(x)}{X_2(x)}
             \exp\left[-\int_0^x w(z)\delta(z)\,dz\right]dx<\infty .
\]
这里逆热秩可以在**等边长**的普通圆读取，\(\delta\) 仍来自短圆。见[有符号原作用 (12)–(15)](math_tools/handoffs/2026-12-14/physical-bulk108/ACTION.md)、[去掉历史最大值 (I1)–(I3)](math_tools/handoffs/2026-12-14/physical-windcheck108/ACTION.md)和[单端计费与逐层读法 (J1)–(J6)](math_tools/handoffs/2026-12-14/physical-windcheck108/INTERVAL.md)。原格一次差的强度系数与方向均在积分内核对。只取绝对值会损失相消。

## 2　绝对费用有界后，压力能否一直很小

本节 \(X_n\) **改取**空间 \(u_n(4,8,32)\) 的时间一短圆，\(J_n\) 是同一空间的两时长普通热概率负对数亲和度，
\[
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\qquad
 p_n=u_n^4P(\infty,\infty,\infty,u_n),\quad
 q_n=u_n^4P(\infty,\infty,u_n,u_n),\quad
 b_n=u_n^4P(\infty,u_n,u_n,u_n).
\]
每张 \(P\) 只扣同一四轴无限密度。设 \(\sup_n X_nJ_n<\infty\)。无严格初值时必有
\[
 \boxed{\quad
 \liminf_n X_n(p_n+q_n^3)
              \left(p_n+\frac{q_n^3}{\log^2(2X_n)}\right)>0,\qquad
 \liminf_n X_n b_n^2>0.\quad}
\]
特别 \(X_n=O(n+1)\) 给出 \(b_n\ge c/\sqrt{n+1}\)。见[子列局部化 (P1)–(P3)](math_tools/handoffs/2026-12-14/physical-windcheck108/PRESSURE.md)。没有预先假设整段 \(b_n\) 趋于零。结合 [S2–S4](math_tools/handoffs/2026-12-14/physical-windcheck108/CUBE.md)，也可以只在上一节的立方短圆验证有界费用。

证明使用以下四步，需按顺序读。

1. 先在 \(b_n\to0\) 的子列连同固定层移上，将原迹减去同一层的热权总量。其聚点 \(G\) 的时间二阶导数有非负 Laplace 表示。将零能量处质量写成 \(2A_G\)，它可由大批原无量纲能量趋于零的项共同产生。[长轴比较](math_tools/handoffs/2026-12-14/physical-cusp108/README.md)和[一次增长](math_tools/handoffs/2026-12-14/physical-cusp108/MELLIN.md)把 \(A_G\equiv0\) 化为带标记热和随单根长轴至多线性增长。
2. [整数绕数 (W1)–(W16)](math_tools/handoffs/2026-12-14/physical-winding108/README.md)按真实整数基换向，保留横向缝。在一次增长情形，长轴上每一动量格点的正能根计数在固定窗中有界，并能作强收敛提取。回到原整数重数，一个正整数必须被任意素数整除。[独立推导](math_tools/handoffs/2026-12-14/physical-windcheck108/README.md)只用二的幂即给矛盾。若丢掉傅里叶反演中的 \(1/b\)，这一推导失效。
3. 于是必须保留非零二阶原子。沿三根长边追踪二阶差，先在每个固定物理层内迭代，再作聚点比较，得到[平方体积界 (89)](math_tools/handoffs/2026-12-14/physical-cusp108/QUADRATIC.md)与上面的必要下端。上述子列只需控制固定层移，故可用压强单调与 (P3) 去掉全尾趋零假设。
4. 在全尾 \(b_n\to0\) 及有界费用的假设下，[渐近计数 (W17)–(W18)](math_tools/handoffs/2026-12-14/physical-winding108/SIX.md)迫使**剩余聚点**在能窗 \([1,T]\) 内有 \(\asymp T^6\) 个根。还得到[动量上端](math_tools/handoffs/2026-12-14/physical-winding108/CONE.md)、[三坐标联合取余](math_tools/handoffs/2026-12-14/physical-winding108/RESIDUES.md)与[局部热和](math_tools/handoffs/2026-12-14/physical-winding108/LOCAL.md)。先取聚点再增大能窗。平方体积增长时单格点重数可能发散，不能重复第二步的整除论证。[放宽模型](math_tools/handoffs/2026-12-14/physical-cusp108/MODELS.md)分别检验非整数重数和连续正谱的缺口。

## 3　基本 SU(2) 上已经支付的原格费用

[原场证明与复算](math_tools/handoffs/2026-12-14/physical-holonomy108/README.md)用各向同性基本 \(SU(2)\) 及同一裸运行 \(\beta=(11/(3\pi^2)+o(1))\log(1/a)\)。固定物理四维盒，格距 \(a\) 充分小。对每一对共面边冻结其它所有边，两根边各以速率一作单边条件热浴。除去概率至多 \(a^{39.49/\pi^2-4+o(1)}\) 的原场事件，**全盒每一对**这类条件热浴的隙同时至少为 \(1/5002\)。见[三球场](math_tools/handoffs/2026-12-14/physical-holonomy108/STAR.md)、[单边合力](math_tools/handoffs/2026-12-14/physical-holonomy108/SECOND.md)、[共面计算 (34)–(35)](math_tools/handoffs/2026-12-14/physical-holonomy108/PAIRS.md)。指数很小，未给生产格的概率门槛。

[十五个六步环的正多项式](math_tools/handoffs/2026-12-14/physical-holonomy108/ACTION.md)给单星作用的严格截断余项。[同一真圆的谱比较](math_tools/handoffs/2026-12-14/physical-holonomy108/TRACE.md)把短圆读数联系到真实配置热浴的低谱。比较需要控制 \(O(a^2)\) 慢谱的总贡献。冻结块的局部条件隙没有给出这项整圆上端。文中另计紧 \(U(1)^3\) 对照。

## 4　审计与复算

12 月 14 日的公开数学仓、评阅仓、项目拉取请求及文献扫描沿用[本日上一轮的版本和来源记录](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)。保留十月输入、纸面接口与数值检验三个层级。没有从外部结果加入低温假设。[第 265 阶段旧根上端](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)仍高于逐弦预算，本轮未开生产链。

在项目根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-14/physical-bulk108/check.py
~~~

主脚本只用标准库，执行 320 组比例参数、3456 组谱与深尾、768 组对数收缩、1080 组有符号斜率和 5000 个积分小段。改反符号的 1080 组均失败。在发行包根目录执行 `python3 -B replay-all.py` 可复算五个入口。分稿另含整基换向、分圆权重、局部立方几何和原场条件力检查。有限脚本不构成无限体积证明，本轮新推导未在 Lean 中形式化。

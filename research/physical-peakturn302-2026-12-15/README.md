# 第 302 轮　立方主峰换轴后的计重窗和原墙实验

2026-12-30。接 [#301](math_tools/handoffs/2026-12-15/physical-spectrum301/README.md)。本轮把反设变成两组可单独攻击的必要条件。在同一只立方峰上，三个短轴换成时间以后，谱必须分别有大批负指数窗口。在一个短轴上，可同时对许多长度做检验，观测两堵真实对径整墙的统计代价和观测换轴热谱编号的代价相近。下文给窗数、原热概率和实验替换误差。没有证明原场违反这些必要条件。

## 原输入、范围和单位

沿 [A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 和 [#290 输入](math_tools/handoffs/2026-12-15/physical-relay290/INPUT.md)。四维各向同性基本表示 \(SU(2)\) Wilson 同一原史，正边概率 Haar、负边取逆、每面权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\) 一次。保留真实时间键、完整 Gauss 迹、整数重数、换轴、平移、动量通量、共同四体积减法及指定支撑相。沿普通全尾 S1 的 \(X_jJ_j=O(1)\)，用 A277.2 的固定正紧实表控制与 A277.5 的标记上升输入，反设 A277.4 的固定正紧形状内全零动量近零根计重无界。每层先固定有限物理参数、分母、余量和所需位置，原史上取充分晚外盒及其中充分细的相容整步，最后升物理层。对于随整数 \(m\) 变化的结论，先固定充分大的 \(m\)，在任意晚的候选段中选取足够晚的层，末了才对角送 \(m\) 增长。

以所选立方边为单位，\(X\) 为该立方局部量，\(L=\log X,\ T\sim mL\)。任取短轴 \(x\)，两旁观边长一，置
\[
  Z(t,x)=\sum_i e^{t\lambda_i(x)}=\sum_j e^{x\mu_j(t)},\qquad
  p_j=e^{\mu_j(T)}/Z(T,1),\qquad D=-2E_p\mu/L .
\]
\(\mu<0\) 指共同减法后的转移指数为负，首能归零后的能量仍非负。原时间峰头的熵记 \(H(\pi)\)。可选用 [#85 两向压强 P3](math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md) 并取 \(B=\max(D,1/3,1-2q/a)\)，\(q=P_{\rm unit}(\infty,\infty,1,1),\ a=\max_i\lambda_i(1)\)。不调用该输入时取 \(B=D\)，保留 \(D\ge1/3-O_m(1/L)\)。几篇文稿的字母局部使用，以下链接均以页内编号为准。

## 一　能被证伪的谱条件

[原下穿峰 OB1–11](math_tools/handoffs/2026-12-15/physical-peakturn302/Axis.md) 及 [独核 (1)–(3)](math_tools/handoffs/2026-12-15/physical-peakturn302/Audit.md) 中可用最后一次向下穿越邻近的网格立方。三个短轴的数值热谱按整数重数相同。令 \(C_\perp=\operatorname{Var}_p\mu\)，则
\[
 H(p)\ge \tfrac76L+\log2-\tfrac16H(\pi)+o_m(1),\qquad
 C_\perp\ge(E_p\mu)^2+c_m L,\qquad H(\pi)\le\log(Cm^2).
\]
[严格余量证明](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md) 在根碰撞时用厄米矩阵指数的二阶导，保留非对角项。不能把余量径直加到 \(L^2/36\) 上。首根在有限格单重时也要保留 [极限聚组](math_tools/handoffs/2026-12-15/physical-peakturn302/Copies.md)。

令 \(H=\sqrt{L\log L}\)。[同一峰的加强 SA1](math_tools/handoffs/2026-12-15/physical-peakturn302/Transfer.md) 给至少 \(c_m H\) 个相异半开宽一格 \(J\)，整批在未倾斜真热概率下合计至少 \(c_m H/L\)，逐格有
\[
 J\subset[-C_mL,-BL-c_mH],\qquad
 p(J)\ge c_m H/L^2,\qquad
 \#J\ge X^{1+B}\exp(c_mH).
\]
整批允许 \(O_m(L)\) 格，若仅取约 \(H\) 格，合计只保证 \(c'_m\log L/L\)。[热容版 H1–6](math_tools/handoffs/2026-12-15/physical-peakturn302/LocalHeat.md) 在 \(C_\perp-(E_p\mu)^2=O_m(L)\) 时给距离 \(c_m\sqrt L\) 以外的常数比例热权。[远窗 R1–9](math_tools/handoffs/2026-12-15/physical-peakturn302/Range.md) 在 \(H\le R\le c_m L/\log L\) 给至少 \(c_mR\) 格，距离至少 \(c_mR\)，逐格概率至少 \(\exp(-C_mR^2/L)\)。
[有符号检验 (1)–(15)](math_tools/handoffs/2026-12-15/physical-peakturn302/Linear.md) 与 [第二次复核](math_tools/handoffs/2026-12-15/physical-peakturn302/LinearAudit.md) 将上截提高到 \(L\)。在这些格上同时有 \(\#J\ge X^{1+B}e^{c_mR}\)。每个 \(R\) 可选不同批次，不对各批的并集重复计数。只用非负对称核逐点压指数尾，不能直接作此提升。

推导顺序为 [负带局部上端 L1–9](math_tools/handoffs/2026-12-15/physical-peakturn302/Negative.md)、[平台消元](math_tools/handoffs/2026-12-15/physical-peakturn302/Windows.md)、[热权定位 N1–5](math_tools/handoffs/2026-12-15/physical-peakturn302/Near.md)、[固定宽平滑 W6–10](math_tools/handoffs/2026-12-15/physical-peakturn302/Spread.md)、[SA1](math_tools/handoffs/2026-12-15/physical-peakturn302/Transfer.md)。[独核](math_tools/handoffs/2026-12-15/physical-peakturn302/TransferAudit.md) 标出竖段、整步和有限精度条件。[固定倍时长 A1–8](math_tools/handoffs/2026-12-15/physical-peakturn302/Multiply.md) 覆盖 \(t=rT\)，保留 \(r<1\) 时额外的 \(X^{r-1}\) 概率损失。[负峰与正峰 H1–16](math_tools/handoffs/2026-12-15/physical-peakturn302/Bands.md) 改变长边后沿同一短轴寻找另一只峰，[W1–5](math_tools/handoffs/2026-12-15/physical-peakturn302/Patches.md) 在预列的小盒中找到至少一个位置，给定此前的真实观测后，两来源下条件平方 Hellinger 距离的均值均至少 \(c/t\)。这项检验不能删掉已读历史。

## 二　把热谱比较换成真实两墙检验

[三轴极限 C1–8](math_tools/handoffs/2026-12-15/physical-peakturn302/Cone.md) 与 [反查](math_tools/handoffs/2026-12-15/physical-peakturn302/ConeAudit.md) 在单一直线上用 [Stahl 的 BMV 定理](https://arxiv.org/abs/1107.4875) 得正矩。三轴联合正矩仍需别的输入。[C9–14](math_tools/handoffs/2026-12-15/physical-peakturn302/Walls.md) 和 [C15–18](math_tools/handoffs/2026-12-15/physical-peakturn302/Quantitative.md) 将同一轴的热倾斜与两张实际对径整墙比较。令 \(x=1+a/L,\ N=mL,\ |a|\le L/4\)。本节 \(a\) 为长度参数。记 \(P_a\) 为墙律，\(p_a\) 为换轴热概率，\(z=\mu/N\)。对共同减法后的半长核 \(V_a\) 读
\[
 d_a=\frac{2\partial_a V_a}{m V_a},\qquad
 W_2({\cal L}_{P_a}(d_a),{\cal L}_{p_a}(z))\le C/\sqrt N .
\]
分子求导时不除以长度依赖的配分常数。原格前两矩精确相等，分布误差按原上极限理解。实际可用相容对称整步差商。证明见 [DS1–7](math_tools/handoffs/2026-12-15/physical-peakturn302/Score.md)、[独核说明](math_tools/handoffs/2026-12-15/physical-peakturn302/ScoreAudit.md)、[三种精度](math_tools/handoffs/2026-12-15/physical-peakturn302/Phase.md) 及 [平方根率 S1–9](math_tools/handoffs/2026-12-15/physical-peakturn302/Zero.md)。[仅小复盘的备选证明](math_tools/handoffs/2026-12-15/physical-peakturn302/Split.md) 给 \(N^{-2/5}\)。[S10–14](math_tools/handoffs/2026-12-15/physical-peakturn302/Local.md) 给截断、多个插入和局部投影的 Fisher 损失。只读一堵墙时可能完全失去信号。误差也大于单位谱窗的归一宽度，不能逐根识别。

[带权两点比较 S15–16](math_tools/handoffs/2026-12-15/physical-peakturn302/TV.md) 给 TV 差至多 \(C\rho\min(1,|a-b|\sqrt{m/L})\)，其中 \(\rho\) 是两边相同的亲和度。[多长度 E1–5](math_tools/handoffs/2026-12-15/physical-peakturn302/Experiments.md) 给共用的两向随机核，任一候选长度的平方 Hellinger 损失之和至多
\[
           C\min\{1,m(\operatorname{diam}\mathcal A)^2/L\}.
\]
表长不出现在误差里。重复 \(n\) 次时 \(nm(\operatorname{diam}\mathcal A)^2=o(L)\) 足以保住所有有界决策风险至 \(o(1)\)。这是存在性，依赖真条件律，尚无统一采样成本。

## 三　物理检验和下一处缺口

若对全部候选立方峰能排除上述任意一条必要性质，便排除 A277.4。换轴得到的大量根处在另一张截面，未标成原来的全零动量根。保留单位长度时改变共同减法也会移动负窗。尚缺在同史原作用上排除这种换轴峰的动力学上端，未核实普通 S1、有限纵长的单尺度 32 或所有指定相正隙。

* 紧致 \(U(1)\) 及三色自由 Maxwell 同样可作正核实验比较。方盒 \(x=Y\) 的纵模 \(YE=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 的 \(YE=2\pi Y/x\to0\)。本轮没有从任一种限序推出另一种的正隙。
* Banks–Zaks 与热边界 \(\mathcal N=4\) 是共形对照。单线正矩、实整步和热峰本身不区分这些模型。纯 Wilson 的反向输入仍缺。
* 固定物理盒 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界响应也可有大热容。单一厚度上的响应不能替代任意晚候选段、同史多形状的排除。

## 复算

在本目录用 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。普通脚本只用 Python 标准库，Lean 4.32.0 只读已有 Mathlib 缓存。参见 [原下穿有限例](math_tools/handoffs/2026-12-15/physical-peakturn302/Tests.md)、[双峰对照](math_tools/handoffs/2026-12-15/physical-peakturn302/BandTests.md)、[热窗整数反查](math_tools/handoffs/2026-12-15/physical-peakturn302/Examples.md)、[得分独核记录](math_tools/handoffs/2026-12-15/physical-peakturn302/RootTests.md) 和 [多实验代码](math_tools/handoffs/2026-12-15/physical-peakturn302/experiment.py)。十一入口含穷举、有理数和浮点检验，所有根号与复数浮点例只作误差检查。[Lean 文件](math_tools/handoffs/2026-12-15/physical-peakturn302/Audit.lean) 证明 54 条标量式，逐项检查公理。复延拓、矩阵紧性、上游物理输入及本轮定理整体未形式化。未开生产链。

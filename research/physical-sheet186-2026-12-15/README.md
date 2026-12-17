# 第 186 轮　从一张中心缝的变号记录读热指数

2026-12-17。主控、诺特、EX、狄拉克。承接 [第 185 轮](math_tools/handoffs/2026-12-15/physical-veil185/README.md) 与 [第 168 轮输入](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)。四维基本表示 \(SU(2)\)，每张正面一次，正边概率 Haar。所有结论保留原 Wilson 历史、完整 Gauss 正迹、共同减法、指定相与相容格步。先固定有限物理布局和分点，按原外盒与细化限序提取，最后沿普通 S1 的无界列。工作方圆四边 \(16u_n=La_{\rm lat}\)，\(8\mid L\)，\(u_n=2^nu_0\)。沿用 [B1–3、B11–12、B18、B22](math_tools/handoffs/2026-12-15/physical-bands140/README.md) 与 [PE2–5](math_tools/handoffs/2026-12-15/physical-pressure137/README.md)，
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad X[(K_n(1)K_n(3)/K_n(2)^2)-1]=O(1).
\]
这里 \(K_n\) 在 \(u_n(4,8,32)\) 取。方圆首根归零后另作调平，单位热时为一周，迹 \(\mathcal X=X+O(1)\)。\(G=\mathbf F_2^3\) 为普通单片中心群。

## 主结果

在长一周的真实原格中插一张电缝 \(g\)。全部概率都除以**原普通圆**的配分。读固定几个有间隔的窗口，每窗用两端号的第一次重复作报告。在 \(O(1/X)\) 的总误差外，扭转记录只有两种。

* 某个 \(g\) 固定号持续一周。在任何留下固定正宽空隙的真带上，这部分带有编号的完整场律和普通圆限制到固定号的律只差 \(O(1/X)\)。
* 在 \(i,gi\) 之间恰好变化一次。给这一类及轨道、初号后，变号间隙在等距网格上均匀。以 \(\mathcal X\) 乘该事件带初号 \(i\) 的未归一质量，记 \(a_{ig}\)。若 \(f_i\) 是带号热核的主方向，\(\Lambda\) 是调平热核在固定谱窗内的对数，则
\[
  \sum_{i:gi\ne i}|a_{ig}-\langle f_i,\Lambda f_{gi}\rangle|\le C .
\]
  另可只用原号与中心商号的先验按各自真迹计费，见 SS24。算子核之间没有按号逐项对易的假定。

**剩余分支。** 若 \(G\) 轨道大小只有常数个例外，则一次变化的总质量也降到 \(O(1/X)\)。若它是 \(D/X\) 且 \(D\) 发散，至少两种轨道大小必须各占 \(\gtrsim D^2\) 个轨道。给单轴正传递和分角色一次矩抵消时仍可有 \(D\asymp\sqrt X\)。第 187 轮可检验同一扭转换轴时还能否保留这类混合。

1. [SS1–9](math_tools/handoffs/2026-12-15/physical-sheet186/ORBITS.md) 逐片取所有中心子群的商后，在两张对径片上以加性常数的计数精度恢复相应轨道。
2. [SS10–20](math_tools/handoffs/2026-12-15/physical-sheet186/JUMP.md) 先用两段无交叠的真实稀少事件，再在同一圈上排除相邻的两次变号。
3. [SS21–37](math_tools/handoffs/2026-12-15/physical-sheet186/RATES.md) 窗距差与投影先验的双重测量、每个轨道的电角色约束。
4. [SS38](math_tools/handoffs/2026-12-15/physical-sheet186/EXAMPLE.md) 分角色迹抵消的严格正半群例。

## 三路独立回件

* [诺特 NQ](math_tools/handoffs/2026-12-15/physical-lattice186/README.md) 对原七行网用 294 对格室量化最后一位的代价。两组奇偶错开的双步小矩形各补一位，恢复四向同时轨道至 \(O(1/X)\)。十六向的交边还须按规定变换右表，不能将重合的原连续变量当成两次独立报告。
* [EX FE](math_tools/handoffs/2026-12-15/physical-lens186/README.md) 在两室只换入一侧的实验中，两份反向相对熵之和至少为 \(\log X-O(1)\)。同根两室较小重叠的均值为 \(O((\log X)^{-4/3})\)。固定费用一的逐边响应给出可核的反向阈值。未给出原场响应严格缺额。
* [狄拉克 DPL](math_tools/handoffs/2026-12-15/physical-pulse186/README.md) 将三份半圈交换和条件预测长度并到一个窗积分。若 \({\cal I}_\nu\ge a>0\)，则原总作用猜号的平方亏损 \(Q\ge c_a e^{-C_a/\nu^2}\)。额外离散场的例子区分了向量交换和原作用的实际条件分母。

## 反查与复算

中心投影和本页的热核比较在有相同代数结构的阿贝尔表上也可用，未凭它们排除紧致 \(U(1)\) 或三色 Maxwell。自由纵模在方盒 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 再送 \(x\to\infty\) 给零。未用前者约束后者。固定形状热表有界的共形支不在无界前件内，仅有伴随中心对称性无法区分 Banks–Zaks、热边界 \(\mathcal N=4\) 与纯 Wilson。三维 Ising 解禁闭临界热宽的单盒结果不能替代整段原历史。没有把裸格 \(O(1/\beta)\) 或高斯紫外双模的辅助松弛当作物理质量。仍缺真正反向动力学界，未排极慢标量或所有零标记堆积。

~~~sh
for t in sheet lattice lens pulse
do
  OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-${t}186/check.py --lean
done
~~~

[有限核验](math_tools/handoffs/2026-12-15/physical-sheet186/check.py) 含 5632 个子群与角色比较、1870 个提升路径跳转、96 组严格正半群检查、168 个双窗口导数及 SS38 闭式复算。最后一个例子按重数计算到九亿状态，不展开九亿维矩阵。[Lean](math_tools/handoffs/2026-12-15/physical-sheet186/Audit.lean) 只核 45 条标量关系，包含绝对误差分配、计数和消元。测度、转移、迹和限序论证在正文中。四份复算都不启动生产链。

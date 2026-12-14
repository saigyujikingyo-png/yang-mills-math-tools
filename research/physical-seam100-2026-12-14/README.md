# 第 100 轮　原 Wilson 两片的共享信息、换接与低温判据

2026 年 12 月 14 日。**本轮在短距上得到了可计算的首项。低温原动力学上界仍未证明。**
研究对象为十月构造中同一历史的普通周期 Wilson 格，保留完整规范投影。
结果为有明确上游依赖的数学推导及独立复算。新增证明均未经整体形式化。

## 两张原格空间片需要多少共同信息

取物理边 \(R\) 的四方周期，格距 \(a\)，时间片距 \(\delta=ab\)，
格步 \(b\to\infty,\ \delta\to0,\ \mathcal N=(R/\delta)^3,\ D=\dim G\)。
固定 \(R\)，或满足 [NOTATION (5)](math_tools/handoffs/2026-12-14/physical-seam100/NOTATION.md) 的增长条件。
不同的时间圆必须用同空间、同一裸格、同一组转移和同一首根。
所有对数为自然底。写 \(P_b\) 为相隔 \(b\) 步的两张**完整原片**的联合律，
\(Q_b\) 为时间改取 \(2b\) 步后两张对径片的律。
\(r_\epsilon\) 是用非负乘积混合逼近 \(P_b\) 到总变差 \(\epsilon\) 所需的最小项数。

| 真量 | 除以 \(\mathcal N\) 后的极限 | 依据 |
|---|---:|---|
| 两片互信息 \(I_b\) | \(a_D=D\pi^2/720\) | [SANDWICH (25)](math_tools/handoffs/2026-12-14/physical-seam100/SANDWICH.md) |
| \(D_{\rm KL}(P_b\Vert Q_b)\) | \(a_D\) | [两笔费用](math_tools/handoffs/2026-12-13/physical-source98/LAW.md) 及同裸格热迹 |
| 使两片给定 \(J\) 后独立的最小 \(I(J:X,Y)\) | \(c_D=D\pi^2/48\) | [GENERATOR (31)](math_tools/handoffs/2026-12-14/physical-seam100/GENERATOR.md) |
| \(\log r_\epsilon\)，任意固定 \(0<\epsilon<1\) | \(c_D=15a_D\) | [生成及抽字典](math_tools/handoffs/2026-12-14/physical-seam100/GENERATOR.md) |

两项对数密度也按原律在一范数中收敛。允许共同标号之后仍有剩余关联时，
完整折中曲线见 [GENERATOR (30)](math_tools/handoffs/2026-12-14/physical-seam100/GENERATOR.md)。
\(SU(2)\) 两个系数分别约为 \(0.04112335,0.61685028\)。
若固定整数格步，须取 [SHORT (47)](math_tools/handoffs/2026-12-14/physical-seam100/SHORT.md) 的布里渊区积分。
固定奇数步直接截最近整数中片会多付首项，
[ODD (49)–(52)](math_tools/handoffs/2026-12-14/physical-seam100/ODD.md) 给保留真分布的正分解。
[同期审计](math_tools/handoffs/2026-12-14/physical-oddaudit100/README.md) 补上时间周期二的单独处理，
因此固定步的两项 KL 仍有相同首项。

## 任意改权与低秩排除

给定 \(\rho=\lim\log k/\mathcal N<c_D\)，
与 \(k\) 项非负乘积混合的最优亲和度和最大公共质量
都至多 \(\exp[-(\mathcal E_D(\rho)-o(1))\mathcal N]\)。
曲线在 [独立计算](math_tools/handoffs/2026-12-14/physical-costaudit100/README.md) 给出，
其中 \(\mathcal E_D(0)/D\) 约为 \(0.003502979666571892\)。
两份独立真圆的末端配对与交叉配对，其对应指数下端恰可取 \(a_D\)。
[POWER](math_tools/handoffs/2026-12-14/physical-costaudit100/POWER.md) 在 \(b\le B_N^\gamma,\ \gamma<1/33\)
的原格分支证明这些指数可达。其余分支尚不主张最优。
这里 \(B_N=\bar\beta+c_G\log(1/a)\)，各固定 \(\gamma>0\) 先选定。

带符号的任意有限秩密度近似若要求质量一且 \(\limsup\log k/\mathcal N<a_D\)，
最小一范数误差趋二。局部辅助振幅的同一速率下，最大亲和度指数小。
见 [OPEN (53)–(56)](math_tools/handoffs/2026-12-14/physical-seam100/OPEN.md)。有符号情形只用了 \(a_D\) 这一门槛。
这些结论只排除满足各自保留坐标、真边缘和秩条件的换接。
在固定正物理时长上，不能从短距指数推出正质量间隙。

### 推导的检查顺序

1. [BAND](math_tools/handoffs/2026-12-14/physical-seam100/BAND.md) 从原片出发，在中间层给完整胞及局部保护带。
   两个历史同时保留时需 [HISTORY](math_tools/handoffs/2026-12-14/physical-wallaudit100/HISTORY.md) 的未钉粗边补集。
2. [WALL](math_tools/handoffs/2026-12-14/physical-seam100/WALL.md) 先处理真实整带，给壁及成败标签再在非树边比较条件密度。
   [MODES](math_tools/handoffs/2026-12-14/physical-seam100/MODES.md) 用行权的零频归一消去多余极化。
   [核查表](math_tools/handoffs/2026-12-14/physical-modeaudit100/README.md) 验证有边界的频率和及缺项反例。
3. [CUT](math_tools/handoffs/2026-12-14/physical-seam100/CUT.md) 与 [SANDWICH](math_tools/handoffs/2026-12-14/physical-seam100/SANDWICH.md) 分别用向外生长和覆盖读锥，
   取回同一间距的原片。这里不要求粗场有时间马尔可夫性。
4. [TILING](math_tools/handoffs/2026-12-14/physical-seam100/TILING.md) 和 [REPEAT](math_tools/handoffs/2026-12-14/physical-seam100/REPEAT.md) 对完整原段作交替反射。
   先在原格构造所有反射段边缘相同的改权，再下推，
   把四维体积误差分配给每段。无需对实际所选场假定反射正。
   [RARE](math_tools/handoffs/2026-12-14/physical-seam100/RARE.md) 仅用第一节和计数，原拟议的额外拓扑尾假设已由反射步骤去掉。
5. [开段](math_tools/handoffs/2026-12-14/physical-costaudit100/OPEN.md) 令两边盖片各自由本端生成。
   与 [独立审计](math_tools/handoffs/2026-12-14/physical-repeataudit100/README.md) 和
   [高斯精确支撑式](math_tools/handoffs/2026-12-14/physical-repeataudit100/DUAL.md) 合用，
   只计一次选场相对熵。两套配对的外段随机数须共用，见 [CYCLE](math_tools/handoffs/2026-12-14/physical-costaudit100/CYCLE.md)。

## 固定物理厚度和冷端

以下给出三种测量目标，均依赖相应上游的指定真空相提取和低窗回传。
三者各自独立，未将它们的误差相加。

* [普通十盒](math_tools/handoffs/2026-12-14/physical-roofaudit100/README.md)。取 \(u_n=4^n u_0\)，
  每个 \(n\) 只需边长取自 \(u_n,4u_n,16u_n\) 的十个普通盒。
  对同裸格的未归一对数配分按该表取权，再按原限序给出 \(H_N\)。
  若 \(\liminf[H_N-\log N+\log\log N]=-\infty\)，则所有指定支撑相有共同正隙。
  [第一次推导](math_tools/handoffs/2026-12-14/physical-ir100/README.md) 及
  [实轴响应](math_tools/handoffs/2026-12-14/physical-roofaudit100/RESPONSE.md) 表明逐盒方差非负还不够。
* [两条活动带](math_tools/handoffs/2026-12-14/physical-annuli100/WORK.md)。两份独立真圆，活动宽度
  \(b/2,\ b=C_0\log R+O(1)\) **按物理长度计**，间隔固定正物理宽。
  成对重接的总作用差扣去换元 Jacobian 为 \(C_1+C_2\)。
  若在同一提取满足
  \(\Pr(C_1+C_2\le2R^{\alpha+o(1)})\ge\exp[-R^{\alpha+o(1)}]\)，
  \(0\le\alpha<3\)，则 \(C_0\Delta_\xi\ge3-\alpha\)。
  几何交叉的消失不意味着统计交叉消失，见该页 (42)。
* [同位半片](math_tools/handoffs/2026-12-14/physical-recovery100/README.md)。在 \(s=C_0\log R+o(\log R)\)
  以热核规范纯化作偏迹，半片核 \(G_P\) 的
  \(2\log\operatorname{Tr}\sqrt{G_P}\) 夹在
  \(\log K_{s/2}\) 和 \(3\log K_{s/4}\) 之间。
  保留真实链接张量积、边界表示和全 Gauss 投影。

### 伴随平行运输的检验

[固定窗口和稀有低根](math_tools/handoffs/2026-12-14/physical-limitaudit100/README.md)
及 [增长谱序号](math_tools/handoffs/2026-12-14/physical-edgeaudit100/README.md) 检验
第 99 轮的协变 Laplace 算子。单李代数伴随的体积过渡参数为
\(\log V/\beta^2\)。固定裸耦合先扩至无限体积，低端可到零；
固定物理盒先细化时，原盒的 \(\log V=O(\beta)\)。
[非交换两路径与商体积](math_tools/handoffs/2026-12-14/physical-holonomy99/README.md) 的
\(U(1)^3\) 试验仍逐场为零，而短距离熵的横向项只计维数。
这里检验的是两个不同算子。物理谱所需的原带分位数、半片或冷端上界均未得到。

## 复算与证据

从压缩包根执行下列两种检查。第一条只跑主稿，第二条逐卷运行。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-14/physical-seam100/check.py
python3 -B replay-all.py
~~~

主稿使用 Python 3、NumPy。合卷另需 SciPy。各程序离线运行，无新增生产链。
主稿的 \(Q_8\) 模型以一个空间顶点、两条周期空间边及完整时间键平均得到
28 条非零物理方向。整数核对两时长的迹，浮点核对 252 个原、开段和换接比较，
648 个带符号和辅助空间不等式及其对角临界例。
它只是有限非交换对照。多尺度输入、上游原件和反例见 [SOURCES](math_tools/handoffs/2026-12-14/physical-seam100/SOURCES.md)。

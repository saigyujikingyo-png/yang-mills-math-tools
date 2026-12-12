# 第 67 轮　原格矩形的周长常数与整张粗网格的联合律

四维普通周期 Wilson 作用，各向同一裸参数 \(\beta\)，每个几何面计一次，保留全部中心扇区。取固定紧连通矩阵群 \(G\) 和忠实酉表示 \(\rho\)，李代数度量用 \(\rho\) 的归一实 Frobenius 内积。以 \(\pi\) 为固定不可约酉表示，\(\mathcal C_\pi\) 为正 Casimir，\(w_\pi\) 为矩形环在 \(\pi\) 下的归一实迹的期望。以下长度均为格步。

## 矩形与开路

设 \(\beta\to\infty,\ u\ge v\to\infty\)，四周期至少 \(4u\)。[WIDE (21)](math_tools/handoffs/2026-12-12/spatial-perimeter67/WIDE.md) 给
\[
   v=O(\beta)\quad\Longrightarrow\quad
   -\log w_\pi(u,v)
      =\big(\mathcal C_\pi\mathscr G(0)+o(1)\big)(u+v)/\beta .
\]
长边 \(u\) 可以任意快地增长。三维单位导纳 Green 函数由[有理返回级数](math_tools/handoffs/2026-12-12/spatial-perimeter67/GREEN.md)夹定，\(\mathscr G(0)=0.2527310098586630030260020266135701299925\ldots\)。基本 \(SU(2)\) 的系数为 \(0.7581930295759890\ldots\)，若以全部边数 \(2(u+v)\) 为分母，系数减半。相隔固定 \(x\ne0\) 的两条长边用同一固定横路封口时，[TUBES (20)](math_tools/handoffs/2026-12-12/spatial-perimeter67/TUBES.md) 的长边系数为 \(\mathcal C_\pi(\mathscr G(0)-\mathscr G(x))\)。基本 \(SU(2)\) 相隔一格给 \(1/2\)。

证明的两个方向使用同一原作用。[COST](math_tools/handoffs/2026-12-12/spatial-perimeter67/COST.md) 在带端点电转移上用高斯特征控制一步损失，[FLOW](math_tools/handoffs/2026-12-12/spatial-perimeter67/FLOW.md) 以三维电流摊开路径。[TUBES](math_tools/handoffs/2026-12-12/spatial-perimeter67/TUBES.md) 给定管外原场，沿同一电层的多根边作联合分部积分。最后必须把直路换回去，把直路损失与端点传播分别收费。[RATE (43)–(46)](math_tools/handoffs/2026-12-12/spatial-perimeter67/RATE.md) 给绝对误差与每格面积负对数的 \(O_\pi(\beta^{-2}/\log\beta)\) 上端，后一项仍需除以物理格距的平方才能换到物理单位。

## 同时读取所有粗边

每条直粗边长 \(l_e\) 在固定正倍数的 \(\beta\) 之间，每轴粗分段数趋于无穷。取逐边独立的群热核 \(Z_e\)，生成元 \(\Delta_G/2\)，时长 \(\mathscr G(0)l_e/\beta\)，另取逐顶点独立的 Haar 框架 \(H_x\)。则原粗边表与 \(H_x Z_e H_y^{-1}\) 的双向相对熵之和除以粗边数趋零。固定开盒有联合密度的一致收敛。见 [MOMENTS](math_tools/handoffs/2026-12-12/spatial-perimeter67/MOMENTS.md) 的高角色尾与 [NETWORK (39)–(42)](math_tools/handoffs/2026-12-12/spatial-perimeter67/NETWORK.md)。没有将每边熵趋零升级为整表总变差趋零。

## 同轮独立计算

* [常值模与热迹](math_tools/handoffs/2026-12-12/current-audit67/README.md) 给短圆上 \(S,S_2\) 的共同截距。李群维数 \(d\)，李代数中心维数 \(z\)，\(\mathfrak{su}(2)\) 简单因子数 \(u_2\)，截距为 \((d/2+z)\log\beta+u_2\log\log\beta\)。还给沿最长空间轴先延长的截距估计。
* [原动力学](math_tools/handoffs/2026-12-12/bulk-seven67/README.md) 给四维动量与记录读数的条件判据，保留真实粗层的抽取和指定极限顺序。
* [基本 SU(2) 的定量扩大](math_tools/handoffs/2026-12-12/variance67/README.md) 给 \(0\le\beta\le .870\) 时普通 \(4^3\) 空间上 \(\operatorname{Tr}T^4/(\operatorname{Tr}T^2)^2>.94406\)，沿同一参数扩盒得 \(a\Delta_{L,\beta}>.04827\) 对 \(L\ge4\) 成立。另由[短盒绕圈](math_tools/handoffs/2026-12-12/variance67/WIND.md)知 \(\beta\ge1.878\) 时这项纯度严格低于 .94345，故不能直接沿用该四格起点。前轮单调性所需充分条件的补记也在同页。

这些结果没有证明生产耦合沿细化和扩盒的统一质量隙。尤其当 \(\beta\) 只按逆格距对数增长时，本页的粗边对应趋于零的物理长度，开路和矩形的结果仍是短距估计。

## 复算

在解压根运行以下命令。发行包另有根目录离线总入口。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-perimeter67/check.py
~~~

[程序](math_tools/handoffs/2026-12-12/spatial-perimeter67/check.py)复核返回概率的有理尾、有限盒流与带端点转移恒等式。数学证明在各页，程序仅核有限实例和算术。外部来源及沿用的上游材料见 [SOURCES](math_tools/handoffs/2026-12-12/spatial-perimeter67/SOURCES.md)。

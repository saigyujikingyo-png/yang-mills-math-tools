# 第 308 轮　增长截面的共同整数、精确三维全零和热动量信息

2026-12-30，主控与独立复核合订。沿 [#307](math_tools/handoffs/2026-12-15/physical-axialband307/README.md) 的同史条件，消去 [G21](math_tools/handoffs/2026-12-15/physical-rootmarks308/Consequences.md) 中“只有排除指数多个不同纵整数后才能推出三维全零高计重”的限制。对每个充分晚下穿峰，在空间 \((T,1,1)\) 的**深负带**有精确三维全零的指数计重。即使另有指数多个不同纵整数，结论也成立。三个整数都非零的射线族同样有强制计重。这些都在归首高能区。

## 1　先说明物理输入和限序

四维各向同性基本表示纯 \(SU(2)\) Wilson，正向原边概率 Haar，反向取逆，正向面一次权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。真实时间键与所有切口的平移缝、全 Gauss 表、整数重数、通量和同一实际四体积的公共减法保留。按 [A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[几何及真实换轴](math_tools/handoffs/2026-12-15/physical-rootmarks308/MarksMain.md) 的原相与历史假设。先定有限物理列表、相容分母、精度和能窗余量，原提取中对充分晚外盒取充分细格，再升物理层，最后可沿物理层取子列。连续长度的陈述在相容实表成立，回裸格只取有限多个目标。未要求一个有限原格同时实现无穷多分母。

普通 S1 全尾 \(X_jJ_j=O(1)\)，沿用固定正紧盒扣平台上端和标记上升。为取得下穿，反设固定正紧形状的全零三维动量归首近零根计重无界。固定充分大的 \(m\)，取任意晚的 [下穿峰](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md)。\(X,L=\log X,T\sim mL\) 按 A277.3、9 的本地量。换轴以 \(x\) 为短时间，\(T\) 为长空间边，横向两边为一。
\[
 Z(T,x)=\sum_i e^{T\lambda_i(x)}=\sum_j e^{x\mu_j(T)},\quad
 p_x(j)=e^{x\mu_j(T)}/Z(T,x),\quad P_j=(k_j,\ell_{j,1},\ell_{j,2}).
\]
负带指 \(\mu_j<0\)，归首能量 \(w_j=\max\mu-\mu_j\) 非负。第一根动量的物理量是 \(2\pi k/T\)。\(B_n\) 沿 [#307](math_tools/handoffs/2026-12-15/physical-axialband307/Short.md)。本页的 \(m\) 先于所有晚层极限固定。

## 2　精确全零可以直接在原峰上读

* [CH1–2](math_tools/handoffs/2026-12-15/physical-rootmarks308/Chirp.md) 给长向整数概率尾 \(p_x(|k|\ge K)\le C T^2/K\)，以及 \(p_x(P=0)\ge c_m/T^3\)。相对估计用旁观方向的正热谱来控制带着同一真实缝的斜时间变化。两种读法的四体积各按其实际值扣除。
* [CH11–13](math_tools/handoffs/2026-12-15/physical-rootmarks308/Counts.md) 给 \(A_m\sqrt{T\log T}\le R\le c_m T\) 时至少 \(c'_m R/\sqrt{T\log T}\) 个互不交的宽一窗 \(I\subset[-D_mT,-B_n L-c'_mR]\)，每窗同时有
\[
   p_1\{P=0,\mu\in I\}\ge e^{-C_m R},\qquad
   \#\{P=0,\mu\in I\}\ge X^{1+B_n}e^{c'_mR}.
\]
  若右端改为 \(-(B_n-\delta)L\)，\(0<\delta<1/6\)，一只宽一窗可有原概率至少 \(T^{-C_{m,\delta}}\)。这里从完整正迹投零，再删两侧，避免了筛后特征函数失去非负性。
* [独立短斜切](math_tools/handoffs/2026-12-15/physical-rootmarks308/LineMain.md)、[实长方形](math_tools/handoffs/2026-12-15/physical-rootmarks308/Line.md) 与 [回传](math_tools/handoffs/2026-12-15/physical-rootmarks308/Return.md) 从原峰选短时，在同层任意 \(s\ge T\) 上给全零高能下端和单位立方体上的能窗。用到的 [横向混合行列式矩](math_tools/handoffs/2026-12-15/physical-rootmarks308/Moments.md) 还可单独使用。
* [I1–5](math_tools/handoffs/2026-12-15/physical-rootmarks308/Information.md) 与 [I6–8](math_tools/handoffs/2026-12-15/physical-rootmarks308/Thermal.md) 说明 \(H(P)\le3\log T+C_m\)，而 \(H(i\mid P)\ge(7/6-o(1))\log X\)。横向有无残差的全部固定阶热矩 \(E_{p_x}|\ell|^{2r}\le C_r T^r\)。因而任意 \(1/2<\alpha<1\) 都有 \(\sum_v p_x(P=v)^\alpha\le C_{m,\alpha}T^{3(1-\alpha)}\)。对至多 \(N\) 个不交能窗，联合标签的信息尾在 \(3\log T+\log N+u\) 以上至多 \(C_{m,\alpha}e^{-(1-\alpha)u}\)，给实际抽中组的计重下端。它不对热权极小的每一根逐个作保证。

## 3　同一纵整数适配多个连续截面

[标记主稿](math_tools/handoffs/2026-12-15/physical-rootmarks308/MarksMain.md)、[实支](math_tools/handoffs/2026-12-15/physical-rootmarks308/Transport.md)、[短时源](math_tools/handoffs/2026-12-15/physical-rootmarks308/Marks.md) 和 [平台消去](math_tools/handoffs/2026-12-15/physical-rootmarks308/Uniform.md) 给 G1–27。按 [固定代表](math_tools/handoffs/2026-12-15/physical-rootmarks308/Range.md)、[审计](math_tools/handoffs/2026-12-15/physical-rootmarks308/Audit.md) 及 [M7–15](math_tools/handoffs/2026-12-15/physical-rootmarks308/Tail.md)，在同一充分晚层的单位立方体首指数 \(a_n\ge1/(2m)\) 时，给定固定模 \(Q\ge2\)、固定 \(0<\alpha\le1\)，先为横余类选固定代表 \(H\)，也可指定 \(H=0\)。对任意预列有限个二维本原方向 \(v\) 和整数幺模变换 \(U\in SL_3(\mathbb Z)\)，任意充分大辅助长度 \(R\) 和所选纵余类，存在**同一** \(k\) 属于该余类，
\[
 cR^2\le |k|\le e^{\alpha R}.
\]
在每一只 \(1\le t\le cR\) 的 \((t,1,1)\) 空间，精确动量 \((k,Hv)\) 在
\[
       [c\min\{ R^{4/3}t^{-1/3},\,2^nR\},\; CR^2/t]
\]
内的一只宽 \(e^{-R}\) 归首能窗中有至少 \(e^{5R}\) 份根。\(t=1\) 也允许换到任意上述 \(U(k,Hv)\)。窗的位置可逐只改变。若另有 \(R\ge\log(2+h_n)\)，还能加上精确三维全零的同级结论。辅助 \(R\) 与原峰 \(T\) 分开选。这里的 \(k\) 可按横代表、纵余类、层和 \(R\) 变化。

[闭合换基复核](math_tools/handoffs/2026-12-15/physical-rootmarks308/Shear.md)、[方向代价](math_tools/handoffs/2026-12-15/physical-rootmarks308/Directions.md) 及 [正转移前缀比较](math_tools/handoffs/2026-12-15/physical-rootmarks308/KyFan.md) 另给任意精确动量 \(p\) 上的
\(\sum_{j\le r}E_j(0)\le2\sum_{j\le r}E_j(p)\)，并说明如何让全部本原射线共用清单。带缝平面只证明同一商格的两次读法，没有假定半群酉共轭。射线比较与 M15 各有自己的量词。

## 4　可检验的反向门槛

若沿候选峰列，固定 \(m\) 和充分小的固定 \(c>0\)，在 \(R=cT\) 的 CH11 指定全零深带内所有宽一窗计重均为 \(X^{1+B_n}e^{o_m(T)}\) 以下，则该列不能实现上述下穿。另可在 M15 上排除固定整数在指数窄窗中的重复。仍缺将真实 Wilson 低温条件推进到这些上端的证明。既未核实原族 S1，也未给有限纵长单尺度 32 或任何指定相的正隙。

紧致 \(U(1)\) 需保留平坦角及电磁通量。三色 Maxwell 的 \(2\pi/x\) 在 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y,Z\) 只延长 \(x\) 才有 \(YE\to0\)。单条射线或热矩与无隙振子相容。Banks–Zaks 及热边界 \(\mathcal N=4\) 若有四轴同比固定形状的有界热迹，便缺少发散平台前件。物质和自旋结构也须另核。三维 Ising 解禁闭在固定 \(Z_c=1/T_c\) 延长其余轴，\(Z_c/u_n\to0\)，没有本推导所需的正紧形状限序。

## 5　复算

见 [七个入口和 26 条标量的核验范围](math_tools/handoffs/2026-12-15/physical-rootmarks308/Checks.md)。资料与工具跟踪沿用项目规程，外部仓缓存与公开检索均未给本轮增加定理前件。仅本地合订，不涉及新的生产场。

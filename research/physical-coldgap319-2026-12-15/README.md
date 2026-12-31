# 第 319 轮　有界真能量、冷端压强差与真实余类

2026-12-31。上接 [#318](math_tools/handoffs/2026-12-15/physical-peaklaw318/README.md)。这是在全零动量堆积反设下对普通热迹的限制。最直接的判别量是长边乘两项同单位压力之差。它有界时，只能有固定有限份根具有有界真能量，沿任一固定正倍长能量线性变化，三个真实动量整数全部为零。它发散时，删掉平台后，任意固定真低能窗的热质量都消失。

## 同史量词

使用 [#277 A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的普通 S1 反设和 [#302](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md) 的末下穿。四维各向同性基本表示 \(SU(2)\) Wilson 原格，正边概率 Haar，原时间键及 Gauss 全迹，同一四体积减法、实际偶步、指定相、真整数平移及缝。每个固定物理清单先取足够晚外盒，再在其中足够细化，取实表后升层。固定充分大的 \(m\) 后以三条立方短边为单位。\(h=X+O(1),\ H=\log h,\ T\sim mH\)。读长边 \(Y=\tau T\) 和热时间 \(x\) 时
\[
     Z(Y,x)=\sum_i e^{x\mu_i(Y)}=\sum_j e^{Y\lambda_j(x)},\quad
     A(x)=\max_j\lambda_j(x),\quad a=A(1)\to a_*=1/m.
\]
两次切分只在整迹上对齐。以下 \(q=P_{\rm unit}(\infty,\infty,1,1)\) 在部分分稿记为 \(b\)，\(\Delta=a-q\ge0,\ D=T\Delta\)。动量余类的模数另用字母 \(q\) 时取文内定义。压力随层，\(D\) 的下标省略。

## 结论与可独核入口

1. [Spectrum (1)–(11)](math_tools/handoffs/2026-12-15/physical-coldgap319/Spectrum.md) 与 [Finite](math_tools/handoffs/2026-12-15/physical-coldgap319/Finite.md) 用两向整重数固定 \(D=O(1)\) 下的低能谱。先取共同子列。对每个 \(\tau>0,\ x>1\)，有 \(e^{-qxY}(Z(Y,x)-h)\to\sum_{j=1}^l e^{-x\tau u_j}\)，\(0=u_1\le\cdots\le u_l\)。[Plate G1–G3](math_tools/handoffs/2026-12-15/physical-coldgap319/Plate.md) 覆盖发散支。若同时 \(\Delta\to0\)，在原峰 \(T\) 有 \(\log\Pr\{A(T)-\mu_i(T)\le C(1+D)\}=-D+o(D)\)，任意固定 \(C>0\)。
2. [Endpoint EP1](math_tools/handoffs/2026-12-15/physical-coldgap319/Endpoint.md) 用同一有限批给出联合极限中 \((0,\tau a_*)\) 的真原子下端。由 [Nodes](math_tools/handoffs/2026-12-15/physical-coldgap319/Nodes.md) 和 [Fractions M1–2](math_tools/handoffs/2026-12-15/physical-coldgap319/Fractions.md)，对每个固定模数，删中心窗及这批真根后，纵余类与缩放动量、热指数联合极限均匀独立。覆盖所有固定 \(\tau>0\)，保持整数重数。没有把极限速度零的全部质量认作整数零。
3. [Angle A1–8](math_tools/handoffs/2026-12-15/physical-coldgap319/Angle.md) 在 \(1\le \tau\le M\)、\(x=1+v/T\) 上控制全部 \(Y\|\theta\|_{\mathbb R/\mathbb Z}\ge1+\epsilon\) 实角，归一化后余量至多 \(C\exp(-cY\Delta)\)。[Filter](math_tools/handoffs/2026-12-15/physical-coldgap319/Filter.md) 给远离端点的筛选，[High](math_tools/handoffs/2026-12-15/physical-coldgap319/High.md) 给对应高频估计。[Review](math_tools/handoffs/2026-12-15/physical-coldgap319/Review.md) 说明短侧可用宽度，[Sign](math_tools/handoffs/2026-12-15/physical-coldgap319/Sign.md) 和 [Spectator](math_tools/handoffs/2026-12-15/physical-coldgap319/Spectator.md) 分别处理额外斜率条件。全短圆的全角上端在本轮不作无条件引用。
4. [Selection](math_tools/handoffs/2026-12-15/physical-coldgap319/Selection.md)、[Clock](math_tools/handoffs/2026-12-15/physical-coldgap319/Clock.md)、[Cold](math_tools/handoffs/2026-12-15/physical-coldgap319/Cold.md)、[Exchange](math_tools/handoffs/2026-12-15/physical-coldgap319/Exchange.md) 比较同截面不同热时间和相邻峰，双峰比较的尺度比须保持非退化。[Heat](math_tools/handoffs/2026-12-15/physical-coldgap319/Heat.md) 与 [Residue](math_tools/handoffs/2026-12-15/physical-coldgap319/Residue.md) 核查动量与热权。[Slope](math_tools/handoffs/2026-12-15/physical-coldgap319/Slope.md)、[Rescale](math_tools/handoffs/2026-12-15/physical-coldgap319/Rescale.md)、[Fluctuation](math_tools/handoffs/2026-12-15/physical-coldgap319/Fluctuation.md) 给空间导数和热波动。一般的波动结论须移动短边到 \(x_n<1\)，固定间隔的单首值情形可在原峰读取。见 [Moving](math_tools/handoffs/2026-12-15/physical-coldgap319/Moving.md) 与 [Audit](math_tools/handoffs/2026-12-15/physical-coldgap319/Audit.md) 的复核。

## 反例范围和复算

* 本轮使用先前已在原作用上建立的平台、真实带缝正性和短时间传递。一般 #117 T5 只有 \(O(1/t_*)\) 时继续用单边匹配界。未由同谱 \(B_\pm\) 推出标签。仍未排除全部全零堆积，未得单尺度 32、\(X_nJ_n=O(1), b_n\to0\) 或原相正隙。
* 紧致 \(U(1)\) 和三色 Maxwell 的纵模 \(2\pi/x\) 在方盒 \(x=Y\) 乘 \(Y\) 后为 \(2\pi\)，固定 \(Y\) 再取 \(x\to\infty\) 为零。没有用前者排除后者或通量扇区。Banks–Zaks 与热边界 \(\mathcal N=4\) 若同比盒热迹有界，则不具这里的发散平台。固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界盒没有这里的同史同比前件。这些检查不能代付四维动力学输入。
* 本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。七个程序覆盖两向根表、余类、斜率、频率估计和冷端分支。Lean 4.32 的 26 条声明只核标量，三标准公理白名单。外部更新筛选沿用 [#316 记录](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md) 的同一时段，本轮无新增外部定理。下一步检查原平台远大于有效热权时的实角传递，及有界支可否还保留其余的零运动方向。

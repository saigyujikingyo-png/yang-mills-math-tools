# 第 285 轮　相邻两层所见的位移

2026-12-29。[共享片的三点比较 PR](math_tools/handoffs/2026-12-15/physical-stagger285/Pressure.md) · [相邻反例与逐层信息 ST](math_tools/handoffs/2026-12-15/physical-stagger285/Stagger.md) · [过去短带 SB](math_tools/handoffs/2026-12-15/physical-stagger285/Sideband.md) · [边界和复算](math_tools/handoffs/2026-12-15/physical-stagger285/INPUT.md) · [主入口](math_tools/handoffs/2026-12-15/physical-stagger285/check.py) · [标量](math_tools/handoffs/2026-12-15/physical-stagger285/Audit.lean)

同一层操作若能根据整张下端选轴，[第 284 轮](math_tools/handoffs/2026-12-15/physical-hinge284/README.md) 给出热窗内的指数尾。现在把层距减到一格。此时可以同时大幅移动两层时间键，保持两步积逐点相同，在正热窗上仍趋于恒等。本轮给出实际代价、可回原词的充分条件及两类原 Wilson 反例。

## 1　同一历史

四维各向同性基本表示 \(SU(2)\) Wilson，正键概率 Haar、反向取逆，正面各一次，面价 \(1-\Re P\) 用实半迹。保留真实时间键、点规、Gauss 普通全迹、整数重数、原支撑相、共同四体积扣除和 [SKT §1](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 的原提取。每个 \(u_j=2^j u_0\) 有 \(k\) 格，标准空间 \((4,8,32)\) 单位热长概率 \(p_i\) 用普通全尾 S1 有界支
\[
 X_{\rm th}=(\textstyle\sum p_i^2)^{-1}=O(1),\qquad
 X_{\rm th}\textstyle\sum p_i(X_{\rm th}p_i-1)^2=O(1).
\]
取 [NS4](math_tools/handoffs/2026-12-15/physical-polar218/README.md) 或 \(\liminf\beta/\log k>1/3,\ \beta=O(\log k)\)。先固定有限菜单、正物理形状、正热窗、带宽余量及相容整步，取共同充分晚外盒和每盒充分细格，随后升物理层，记为 \(*\)。门槛随裸格的地方在各式内明写。没有把两支的热根数合用。

取 \((t,x,y,z)=(s,2T,8,32)\)，沿 \(x\) 测谱，在 \(x=0\) 墙上改相邻两层时键 \(a_0,a_1\)。令 \(V_j\) 是第 \(j\) 张片上的 \(y,z\) 键。逐点 \(g_j=a'_j a_j^{-1}\)，原两层能量
\[
 b_{\rm raw}=2\beta\sum_{j=0,1}\sum_{e=il}|g_{j,i}^{-1}V_{j,e}g_{j,l}-V_{j,e}|^2 .
\]
用 [第 263 轮](math_tools/handoffs/2026-12-15/physical-brace263/README.md) 及 FJ 的原配对约定。保持非负的算子不一定半正定。截取在非负配对测度上作，允许先配对再筛选。

## 2　正面结论

令 \(\ell=1+\log(2+\beta)\)。对 \(S_h:(a_0,a_1)\mapsto(a_0h^{-1},ha_1)\)，只在共享片上计
\[
                    b_1=2\beta\sum_{e=il}|h_i^{-1}V_{1,e}h_l-V_{1,e}|^2 .
\]

| 可用观测或控制 | 两只固定正热窗之间得到什么 | 原因 |
|---|---|---|
| \(h\) 可读所有未动带内键，配对掩膜还可读两张时键 | 所有 \(b_1\le c_p\beta/\sqrt\ell\) 的配对由**一只**非负短横窗原词实现，误差 \(o_*(1)\) | PR4、PR10–12 |
| 选轴只看共享片、远段和私币 | 全表可用同一结论。\(b_1\) 有统一指数矩，\(b_{\rm raw}\) 可按 \(R/\ell\) 删尾 | PR13、PR15 |
| 不交的相邻层对，控制任意相关 | 以各对较小的单向信息相加，若连层对数在内为 \(o_*(\beta/\sqrt\ell)\)，则全表可用，无层距费 | PR14 |
| 逐层左乘，不要求两步积不变 | 逐层条件信息给删失，逐层加权密度给指数矩。可读给定下端后独立的额外控制 | ST19–21 |
| 一层左乘再读过去的时键森林 | 每连通块只接已知图的一个顶点时免费。再加逐面闭合的横键每根只付固定因子 | SB15–17 |

第一行与第三行的多对版本按总能量用同一门槛。原词结论须在有固定余量的同一带内。\(s=4\) 的完整原列组上，前两层的共同中心号相消，PR4 在组内给同一标量乘恒等。若另加整层中心翻转，按总奇偶分开。第二行同时选固定多对时保留正物理间隔。这些充分条件的分母取真实普通圆。没有把两只独立抽取的邻层表替成后验联合表。

## 3　不能删去的条件

* [ST1](math_tools/handoffs/2026-12-15/physical-stagger285/Stagger.md) 只用两层下端选位置和轴。在任意 \(1\ll b=o(\log\beta)\) 上可以令 \(b_{\rm raw}\ge c b\) 的配对本身在热窗上趋于恒等。PR2 的 \(b_{\rm raw}\le C_p\ell b_1\) 在统一好场上达到对数阶。原大位移不必打破任何一个原列号。
* [ST2](math_tools/handoffs/2026-12-15/physical-stagger285/Stagger.md) 限定真正的左乘表后，也只有 \(\exp[-Cb/\log b]\) 的首列下端可挡住统一指数上端。\(b=\beta\) 时可用双层盒内 Haar 投影。该下端仍允许删失趋零。
* [SB1](math_tools/handoffs/2026-12-15/physical-stagger285/Sideband.md) 只改一层。对每个 \(a>0\)，让表多读固定 \(N_a\) 格过去就可在 \(\beta E\ge\beta\) 上得首列重合至少 \(e^{-a\beta}\)。这里先定 \(a\) 才能选深度。SB19–20 另给只看一格过去便能击败**原判决**的表。单独这一格是否也击败任意两端指数界，仍有区别。

这排除了直接将 FJ 的原能量尾统一外推到贴邻控制。余下关键是热窗内**跨不同原列**的配对能否存在，以及共享片外的可读量需要多大。没有证明实际 S1、完整组连通或正质量隙。

# 第 113 轮　两根长轴的整数谱、形变与模变换

沿用[第 112 轮](math_tools/handoffs/2026-12-15/physical-light112/README.md)的十月 Wilson 运行、同一原历史、完整 Gauss 谱与平移标记。以下全部结果要求 \(X_nJ_n=O(1)\) 和 \(b_n\to0\)。这里 \(X_n=K_n(1)^2/K_n(2)\)，\(J_n=\log(\sqrt{K_n(1)K_n(32)}/K_n(33/2))\)，\(K_n(t)\) 取同一 \((4,8,32)u_n\) 空间、时间 \(t u_n\)、首能归零的全迹，\(b_n\) 是 \(u_n\) 立方用共同全无限四体积减法时的首指数。先固定有限物理前缀及精度，沿原历史取所有充分晚外盒和依该盒而定的充分细原格，在实表上用 \(u_n=2^n u_0\) 取剩余聚点 \(G\)。所有变形、动量、温度和辅助极限都在该表上，**未证实际运行的费用假设，也未证正质量间隙**。

## 1　一个支撑在临界线上的项消失

固定 \(Y,Z>0\)，将正时间和纵长以固定比 \(y\) 一起送到无穷。先扣同一面积的方形读数，保留相同的 \(Y,Z\)。按[第 112 轮 O1–O10](math_tools/handoffs/2026-12-15/physical-orderaudit112/README.md)，其极限 \(F(y,\alpha)\) 对 \(\alpha+i y\) 模不变。这里 \(\alpha\) 为沿纵向的时间缝比例。为统一记号，定义
\[
 D=8\omega_{(0,0)}(Y,Z)\{0\}=\lim_{t\to\infty}t^2d(t,Y,Z).
\]
这等于 R 稿的 \(w\)，是 S 稿的 \(w\) 的八倍。原热迹二阶谱测度的零能质量为 \(2A_G\)，与 \(D\) 不同。

[逐根形变 R19–R22](math_tools/handoffs/2026-12-15/physical-rigid113/README.md)得到在每张剩余表上 \(D\) 与两根旁观长度无关。固定三个整数，改变一边 \(Y\)，若另两轴动量模为 \(p>0\)，则同一序号的 \(\operatorname{arsinh}(\sqrt{E^2-|\mathbf p|^2}/p)\) 对 \(\log Y\) 是常数一的 Lipschitz 函数。出发点在锥面时只花二次误差。作用到非零纵标记的计数后，伸长的总费用可用任意多小步消掉。

[旁观伸长 S1–S24](math_tools/handoffs/2026-12-15/physical-scale113/README.md)独立给出
\[
 c(Z)=\lim_{t\to\infty}t^3[B_G(t,Z)-t^2 C_G(Z)],\quad
 \lim_{Y\to\infty}\frac{D}{8Y}
                 =\frac{\zeta(4)c(Z)}{6\zeta(5)}.
\]
合并即得 \(c(Z)=0\)。所以 [S4、S20](math_tools/handoffs/2026-12-15/physical-scale113/README.md) 的两项小量和全部非零旁观行的锥面原子消失，均**无需**再假定 \(D=0\)。具体 \(B_G(t,Z)-t^2 C_G(Z)=o_Z(t^{-3})\)。固定 \(h\ne0\) 时，\(\omega_h\) 在下端 \(|2\pi h/(Y,Z)|^2\) 处无原子。零旁观行仍可能有 \(D>0\)。[独立核查与形变张量 T1–T13](math_tools/handoffs/2026-12-15/physical-stress113/README.md)进一步将有序比较推广到同一平面内的剪切与伸缩，并给非零旁观行质量分布的严格增长条件。需要每个根按重数比较，不能用大量高能的弱极限替代。

## 2　左右两种热时间

[正测度 M1–M6](math_tools/handoffs/2026-12-15/physical-modular113/POSITIVE.md)证明 \(H(y)=\int_0^1 F(y,\alpha)d\alpha\) 的 \(H''-2D\) 完全单调。用 \(l=y-i\alpha,\ r=y+i\alpha\) 将 \(F\) 延拓至两个独立的右半平面，混合导数是权 \((2,2)\) 的正谱。非零纵整数 \(m\) 上，\(W_{mi}=\lim_{x\to\infty}xE_i(x)\) 的有限项保留整数重数，每项混合权为 \((W_{mi}^2-4\pi^2m^2)/4\)。恰好光状的根从混合导数消失。

[整数条件 M7–M11](math_tools/handoffs/2026-12-15/physical-modular113/INTEGER.md)将零行的整数条件约化到所有编号都逃逸且下端无限累积的特殊情形。例子直接给出整数弦的连续极限。[独核 ZA1–ZA3](math_tools/handoffs/2026-12-15/physical-zeroaudit113/README.md)说明若零行不能保持整数性，每一处的全零标记近零计数都须增长快于对数。[复时间 M17–M19](math_tools/handoffs/2026-12-15/physical-modular113/HERGLOTZ.md)另给纯点判据，并用非零纵行的整数重数得到复时间均方下端。

若留下任何非零纵标记，[R1–R18](math_tools/handoffs/2026-12-15/physical-rigid113/README.md) 强迫无穷多根在所有纵长严格位于锥内且乘过纵长平方的质量平方至多 \(O(\log^2 m)\)。若 \(D>0\)，[M12–M16](math_tools/handoffs/2026-12-15/physical-modular113/DIFFERENCE.md) 将严格锥内的余量窗缩到 \(1/R\)，其中 \(R^3=o(S)\)、\(m\asymp S\)。[二次矩 P1–P10](math_tools/handoffs/2026-12-15/physical-pack113/README.md)给每个固定正余量窗占据正比例的整数，并对短区间给出例外数。

[双变量测试 W1–W8](math_tools/handoffs/2026-12-15/physical-weight113/README.md) 在 \(D>0\) 时，对每个充分大的实 \(L\) 强迫有一根
\[
 L^{1/3}/21<2\pi m<40L,\quad 0<W_{mi}-2\pi m<80/L,\qquad
               0<W_{mi}^2-4\pi^2m^2<529/16 .
\]
同一序号的根在所有有限纵长都严格处于锥内，最后一项上端也保留，能量须乘以该纵长。此处有一份整数多项式证书，独立于外部球堆积定理。[W9 与 P11–P18](math_tools/handoffs/2026-12-15/physical-pack113/README.md) 另用八维径向函数审查极端情形。所有这些结果都没有排除 \(D>0\)，也未证明某个非零纵标记必会留下来。

## 3　复算和外部对照

本目录执行 python3 -B check.py。解压后在根目录运行 python3 -B replay-all.py 可重放本轮各子目录。有限检查分开验证每个系数、边界等式和反向例。没有新生产抽样。公开源版本沿用[第 107 轮清单](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)。

[Viazovska，八维球堆积，定理 3](https://arxiv.org/pdf/1603.04246v2#page=4) 给归一化的径向 Schwartz 函数、变换符号和离开指定半径的非零性。W9 使用缩放，P11–P18 另保留零点和两个倍率。先证正谱变换并控制零行，然后才使用径向函数。实轴整数多项式检查不承担外部定理的证明。[Pal、Qiao、Rychkov 的光锥论文](https://arxiv.org/abs/2212.04893)和[Pal、Qiao 的模变换与 Tauber 型论证](https://arxiv.org/abs/2307.02587)在二维共形场论部分使用中心荷与 Virasoro 初级场谱等条件。这里只对照左右温度和正谱测试的组织方式，未引用其谱结论。最小反查是加入一条 \(W=2\pi m\) 根，普通热迹有响应，混合导数逐项为零。它不能直接作低余量正下端。

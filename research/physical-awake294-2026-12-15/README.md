# 第 294 轮　长矩形的周界首项与整网格的检验

2026-12-30。[卡片](math_tools/handoffs/2026-12-15/physical-awake294/card.json)。普通四维各向同性基本表示 \(SU(2)\) Wilson 周期格，正边概率 Haar，正面一次，\(\Re=\operatorname{Tr}/2\)。记 \(g=G_3(0)\)，格 Laplace 为 \(6I-\mathrm{Adj}\)。最短原周期至少所用最长边的四倍。以下是有限格解析推导及明确限序下的推论。全篇尚未形式化。

## 两条可分开使用的结论

1. 令 \(X=x/\beta,Y=y/\beta\) 均趋无穷，\(n\) 为不超过 \(\sqrt\beta\) 的最大奇数。对一只长 \(x\) 宽 \(y\) 的真实矩形，
\[
 -C[(X+Y)/n+XY/n^2]\le \log E\Re H+3g(X+Y)\le C(X+Y)/n .
\]
详见 [T1–6](math_tools/handoffs/2026-12-15/physical-awake294/Thick.md)。边长 \(b=\beta\tau\) 的正方形在 \(\tau=o(\sqrt\beta)\) 给相对误差，在 \(\tau=o(\beta)\) 给对数首项。后者不可直接代入条件密度。

2. 取 [Higher](math_tools/handoffs/2026-12-15/physical-awake294/Higher.md) 的二至四维坐标粗网格，粗边长 \(\ell_e=b+o(b)\) 一致，粗点数各向同阶趋无穷，\(1\ll\tau=o(\sqrt\beta)\)。原边积的联合律为 \(P\)，以独立 Haar \(Q\) 作对照。令 \(w_e=e^{-3g\ell_e/(2\beta)},\rho_c=\prod_{e\in c}w_e,I=4\sum_{|f|=4}\rho_f^2,J=4\sum_{|h|=6}\rho_h^2\)。两个量都依赖网格，以下不设网格体积上限。

* [D1–9](math_tools/handoffs/2026-12-15/physical-awake294/Information.md) 给出方环及六步环的两档统计，包含 \(D(P\Vert Q)\sim I/2\)。当 \(I\to v\) 有限时，两向熵趋 \(v/2\)，总变差趋 \(2\Phi(\sqrt v/2)-1\)。在 \(I\to\infty\) 时，\(D(Q\Vert P)\sim I/2\) 需要另控记录的负尾，D8 覆盖 \(I\le(2+o(1))\log(\sqrt\beta/\tau)\)。
* [N1–15](math_tools/handoffs/2026-12-15/physical-awake294/Normal.md) 将逆向熵、固定阶对数矩与任意先验赔率的平滑错误代价同时化为标准高斯噪声加**真实联合的随机均值**。记录先验到纯噪声后验的平均 KL 为 \(\mathsf R\)。当 \(I\to\infty\)，\(\mathsf R=o(I)\) 与逆向熵达到 \(I/2+o(I)\)、所有赔率达到高斯错误指数分别等价。N13–15 给两个可试算的标量条件。若 \(\mathsf R\) 和 \(I\) 同阶，替换本身不提供逆向等价。
* [有限块插值](math_tools/handoffs/2026-12-15/physical-awake294/Blocks.md) 将绝对误差改进至 \(O(J)\)。加上六环的联合随机均值，降为 \(O(Nw^{14})\)，其中 \(w=\max w_e,N\) 为粗边数。[共边面 S1–3](math_tools/handoffs/2026-12-15/physical-awake294/Seam.md) 算出实系数。令 \(S=\sum\rho_f\rho_{f'}\rho_{f\triangle f'}\)，求和遍历共一边的不同方环的无序对。相对四、六环联合高斯混合，正向熵为其正向熵减 \(4S+o(S)\)，逆向熵在 S3 窗口内为其逆向熵减 \(8S+o(S)\)。超过该窗时，逆向保留 S1 的真实后验乘积。
* 以 \(e^{-aI}\) 的概率把整表均值同时改零，\(0<a<1/2\)，其余记录取通常均值，单环均方误差可趋零而逆向熵只有 \(aI+o(I)\)。该对照属于混合模型。原作用是否实现这个机制另需证明。

## 交叉核对路径

* [原输入](math_tools/handoffs/2026-12-15/physical-awake294/Inputs.md)、[有限步反查](math_tools/handoffs/2026-12-15/physical-awake294/AuditLong.md)、[较短锚](math_tools/handoffs/2026-12-15/physical-awake294/AnchorRead.md)、[四端展开](math_tools/handoffs/2026-12-15/physical-awake294/Anchor.md) 与 [A1–18 核对](math_tools/handoffs/2026-12-15/physical-awake294/Audit.md)。放大截面用 [Frame](math_tools/handoffs/2026-12-15/physical-awake294/Frame.md) 和 [Spread](math_tools/handoffs/2026-12-15/physical-awake294/Spread.md)。
* 长直路从 [Bridge](math_tools/handoffs/2026-12-15/physical-awake294/Bridge.md) 取真实余弧，比对 [Pairs](math_tools/handoffs/2026-12-15/physical-awake294/Pairs.md) 的二、四阶矩。[Energy](math_tools/handoffs/2026-12-15/physical-awake294/Energy.md) 只对片内试函数计导数。[Scales](math_tools/handoffs/2026-12-15/physical-awake294/Scales.md) 使端盒按各档实长计费，再用 T5 换回四根真边。[Higher](math_tools/handoffs/2026-12-15/physical-awake294/Higher.md) 另列精简端部与周期条件。
* [Spectrum](math_tools/handoffs/2026-12-15/physical-awake294/Spectrum.md) 给宽管最高权界及热核比较。[Statistics](math_tools/handoffs/2026-12-15/physical-awake294/Statistics.md)、[Window](math_tools/handoffs/2026-12-15/physical-awake294/Window.md)、[Heat](math_tools/handoffs/2026-12-15/physical-awake294/Heat.md)、[Hexagons](math_tools/handoffs/2026-12-15/physical-awake294/Hexagons.md) 和 [AuditWindow](math_tools/handoffs/2026-12-15/physical-awake294/AuditWindow.md) 说明比较对象及余项。N3 从 H3 及 D2 的局部展开重新出发，不需猜测不同记录的独立性。
* [Law](math_tools/handoffs/2026-12-15/physical-awake294/Law.md)、[Resolvent](math_tools/handoffs/2026-12-15/physical-awake294/Resolvent.md)、[Unsigned](math_tools/handoffs/2026-12-15/physical-awake294/Unsigned.md)、[Combine](math_tools/handoffs/2026-12-15/physical-awake294/Combine.md)、[Wider](math_tools/handoffs/2026-12-15/physical-awake294/Wider.md) 留作不同宽度或方法的对照。各页的 \(n\) 与网格步长按该页声明，不能把小管的 Taylor 余项搬至 \(n\asymp\sqrt\beta\)。

## 复算与来源

在项目根使用 Python 3、NumPy、已安装的 Lean 4.32.0 与只读 Mathlib 缓存。脚本无下载、无生产链。

```bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-awake294/check.py --lean
```

[九入口](math_tools/handoffs/2026-12-15/physical-awake294/check.py) 中 [首项检查](math_tools/handoffs/2026-12-15/physical-awake294/Check.md) 覆盖端盒、换序和几何，[normal.py](math_tools/handoffs/2026-12-15/physical-awake294/normal.py) 独立算条件混合、矩母函数和相关符号，[blocks.py](math_tools/handoffs/2026-12-15/physical-awake294/blocks.py) 核对共边及三路积分。有限代数检查与浮点求积各自标明。[Audit.lean](math_tools/handoffs/2026-12-15/physical-awake294/Audit.lean) 检验实数标量式，未覆盖 Wilson 正性、插值、统计极限或 P1/P2。2026-12-30 复查项目公开源和 [OpenAI 数学仓 0364b3e](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，未发现改变这次论证的更新。仓内分支名含 astra 的检索为空，仅说明此次匹配情况。

## 三种反向对照和剩余缺口

* 群上表示维数、三球半迹、中心的奇偶筛选依赖基本 \(SU(2)\)。观测噪声的高斯化在交换情形也可成立。周界衰减和宽网格可辨识性本身不能排紧致 \(U(1)\) 或三色 Maxwell。纵模 \(2\pi/x\) 在方盒 \(x=Y\) 上乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 送 \(x\to\infty\) 时趋零。
* 纯单面 Boltzmann 权给活动管的条件独立。伴随物质的 Banks–Zaks 和热边界 \(\mathcal N=4\) 不直接给这个条件核。N5 的一般信息不等式也未排除共形低能谱。
* 以通常对数裸斜率趋于连续时，文中的多项式格步窗口物理宽度趋零，故未测试固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界长模。尚缺指定物理长距离下的低温动力学输入。未达 \(Y e_*\ge32\)，未控 \(X_nJ_n\) 与 \(b_n\)，未排除全零标记近零堆积。

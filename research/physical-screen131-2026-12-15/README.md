# 第 131 轮　完整片上的冷类与真实留口热浴

本轮检验一条具体的逃逸分支。若近零平台的号在一切可分开的原带上都难读，却能由整张片复现，给定带外原边之后，它是否仍须在未筛 Wilson 条件律中留下许多独立的慢方向？

[HI11–13](math_tools/handoffs/2026-12-15/physical-screen131/HIDDEN.md) 给出肯定回答，适用范围如下。固定有正宽开口的实验，给定开口外的一整段实际原边。在原冷圆上，若一批弥散类的先验质量不消失，这些类在原场单位速率热浴中强制出无界秩。在普通短圆上，若冷热单片还有共同质量，秩必须至少达到平台规模的 \(1-o(1)\) 次幂，概率不消失。窗口宽为 \(O(d^{-2})\)，\(d\) 是中片到端片的裸格步数。在该窗口中数的是**条件采样热浴**的方向。没有从其速率推出物理转移能量。若没有冷类质量，或者热浴确有这么多慢方向，窗口试验本身不排除平台。

## 1　同一场和假设

沿用 [#107 原历史](math_tools/handoffs/2026-12-14/physical-mark107/README.md)、[S1 全尾](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)、[#129 CP1–36](math_tools/handoffs/2026-12-15/physical-compression129/README.md)、[#130 RK1–4](math_tools/handoffs/2026-12-15/physical-rank130/README.md) 的条件。群为基本表示 \(SU(2)\)，普通各向同性原 Wilson 作用，完整 Gauss 空间、同一四体积减法、真实平移与斜缝。当前单位为 \(2^n u_0\)，三空间周长在固定正紧窗。每层先排有限个物理形状、时长、位置和所需整除，同历史取充分晚外盒及充分细原格，再沿物理层取列。有限前缀允许对角化，不从有界时宽的估计直接取增长宽度。正整数格步的真实转移逐元非负。插值或谱分拆时不假定非整数格步核逐元非负。

令 \(h=h_n\to\infty\) 为平台规模。记共同校准的转移为 \(W_s\)，生成指数为 \(\lambda_i\)，\(c_n=\max_i\lambda_i\to c>0\)，本轮取这一支。\(K_s=e^{-c_ns}W_s\) 为真空归零的转移。用 [SL1–2](math_tools/handoffs/2026-12-15/physical-slit131/README.md) 的正紧时长热表和近首分组。普通短圆周长固定，冷圆周长 \(T\to\infty\) 且 \(h e^{-c_nT}\to0\)。普通单片律和冷单片律分别记 \(\pi,q\)。SL2 中的正权组指极限权严格为正的有限个近首组，组内仍可有发散个弥散类。各稿局部记号见各自定义。与之独立，[PS1–23](math_tools/handoffs/2026-12-15/physical-screen131/POISSON.md) 仅用一只有限原格，不需要平台、S1 或冷圆。

## 2　从两带到真实动力学的四步

1. [SL1–11](math_tools/handoffs/2026-12-15/physical-slit131/README.md)、[SX1–16](math_tools/handoffs/2026-12-15/physical-slit131/SLIT.md) 处理任意固定时间宽。两份报告只要有时间正隙，且各自在同一空间轴留出一道固定正宽开口，给冷组的联合律便有定精度的有号乘积逼近。两个开口可不同。沿另外两轴均可绕满。证明先对齐开口，延长空间周长，在有限个大周长节点分开两份报告，再用反射加权的平方迹送回原周长。[SB3](math_tools/handoffs/2026-12-15/physical-slit131/BRIDGE.md) 把它变成联合律及其真子律相对各自边缘积的小集控制。
2. [FT9–19](math_tools/handoffs/2026-12-15/physical-filter131/README.md) 从冷组单片的正半群中提取不交冷类 \(C_j\)。记 \(p_j\) 为本组单片先验，可有 \(\sum p_j<1\)，未覆盖的星号保留。相隔 \(b\) 仍同一冷类的质量按 \(e^{-c_n b}p_j\) 计。共同先验的真子律下，名单检验及分段拍摄给出 [HI2–4](math_tools/handoffs/2026-12-15/physical-screen131/HIDDEN.md)。在两端和中片同类的那部分上，给整段开口外的原边，还缺 \((1-o(1))\log(1/p_j)\) 的意外度。若 \(b(1+\log h)=O(1)\)，只亏 \(O_{\Pr}(1)\)。冷类在普通圆极罕见也适用。
3. [SB15–17](math_tools/handoffs/2026-12-15/physical-slit131/BRIDGE.md)、[HI5、HI10](math_tools/handoffs/2026-12-15/physical-screen131/HIDDEN.md) 用早端片决定要猜的字母，只按未筛律给定两墙、两端之后的真内桥算信息。普通圆上单格室 \(I(M:E\mid W)\ge(1-\mathrm{TV}(q,\pi)-o(1))\log h\)。冷圆上按各组自己的先验付费。若某组有正的弥散质量，纵使 \(\log(1/p_j)=o(\log h)\)，冷圆的条件信息也趋于无穷。
4. [HI11–13](math_tools/handoffs/2026-12-15/physical-screen131/HIDDEN.md) 在给定整段留口报告后把两张正交指示表同原场端片条件期望核配对，按截断后的谱秩结算。令 \(R\to\infty\) 为意外度门槛，\(m\) 为达到门槛的冷类总质量。给定原报告 \(Y\) 后的热浴生成元为 \(L_Y\)，置
\[
  r_\theta(Y)=1+{\rm dim}\,1_{(0,13J^2/\ell^2]}(L_Y),
 \quad \ell=\lfloor(d-1)/2\rfloor,\quad
 J=\lceil\log(6/\theta^2)\rceil\le\ell .
\]
对任意固定 \(0<\epsilon,\theta<1\)，
\[
\begin{split}
 (1-\theta)\mathbb E_{Q_T}\min(1,e^{-(1-\epsilon)R}r_\theta)
    &\ge(e^{-c_n b}-\theta)m-o(1),\\
 \mathbb E_\rho\min(1,h^{-1+\epsilon}r_\theta)
    &\ge1-\mathrm{TV}(q,\pi)-o(1).
\end{split}
\]
第二行的普通短圆 \(\rho\) 须在包带外留固定正宽补弧。薄带时分别可用 \(D_n e^{-R}\) 与 \(D_n/h\)，\(D_n\to\infty\) 任意。每个 \(Y\) 的条件方向可以不同。不能把 \(Y\) 换成只含两墙的 \(W\) 后沿用同一谱秩结论。

## 3　未筛原圆的局部平方检验

[PS1–4](math_tools/handoffs/2026-12-15/physical-screen131/POISSON.md) 复核分析侧的有理高斯读数，允许整批同时加噪。精度 \(u/(1-u)\) 从零走到无穷，雅可比正好由球面分部积分的两份 \(1-u\) 消去。条件于给墙和读数后，整圆 Poisson 试探的异边项有 [WD33](math_tools/handoffs/2026-12-15/physical-ward130/README.md) 的原二阶导数，观测势仅改单边项。PS6 必须保留残差的一次交叉。PS9–12 可按每层倒数和分摊，只收过渡段内部的梯度。PS13–16 对远端给出不含初始梯度上界的有限热流估计。改用单位边热浴后，PS19–22 的窗口免裸 \(\beta\)。对归一化的单个中片函数，便是第 2 节所用的固定 \(J\) 上端，无须为每根原边另加对数。

只在 [GG22](math_tools/handoffs/2026-12-15/physical-grid130/README.md) 的同一错位子列另用 PS24。若错位率为 \(\delta\)，\(b=K_0(\log X)^{-1/3}\) 在此表示格室半宽，\(\mathcal B\) 为 PS 中任一 \(2I\) 上端，则
\(b^3\mathcal B(b)\ge(\delta-o(1))K_0^3\)。
充分条件允许 \(O(b^{-3})\) 且常数与 \(K_0\) 无关，先固定 \(K_0\) 过原限再放大。新增根与试探都按真实未筛圆取。尚未取得所需上端。

## 4　什么时候能把窄带换成完整外臂

* [FT1、FT30、FT36–41](math_tools/handoffs/2026-12-15/physical-filter131/README.md) 在 \(x\) 宽趋零、时间宽 \(w(1+\log h)=O(1)\) 下撤去 [AP16](math_tools/handoffs/2026-12-15/physical-active130/PEAK.md) 对外侧的空间缺口。可同时读两张完整外片以及其间整条外弧，内外两侧仍各留正时间隙，给定冷组后 TV 优势趋零。对任意收缩率，FT28、FT54–61 识别残余优势与起片冷类报告律的关系，并给双时距、单片密度的实际检验。[正半群反例](math_tools/handoffs/2026-12-15/physical-filter131/COUNTER.md) 说明单轴输入有边界。
* [WL0–27](math_tools/handoffs/2026-12-15/physical-curtain131/README.md) 只需各有关组与普通片有正共同质量，便可控制时间宽趋零的多面分开竖墙与整段平移不变报告。[WM1–11](math_tools/handoffs/2026-12-15/physical-curtain131/MULTI.md) 给无共同质量的多墙补充。固定正时间宽需额外的 WL4 等条件。[SD1–7](math_tools/handoffs/2026-12-15/physical-slit131/SPARSE.md) 另列了谱上可验证的替代条件。

## 5　独立反例与剩余缺口

[光滑块作用稿](math_tools/handoffs/2026-12-15/physical-red131/README.md) 核实分析侧提出的 24 面元构造，补齐极小集道路连通、块反射正性、实热时间及全零块动量。按第 117 轮的参考四体积 \(1024n^4\) 调整区间质量即可有 \(X\sim2^n,\ c\sim n^{-2},\ V\to1\)。但按真无限体积压强减法检验，第 107 轮 (3) 和 W5 已失败。它没有原 Wilson 单面权及全原格反射。该例排除了仅由平滑连通几何推出结论的做法。

本轮把一个物理缺口转成可单独证伪的条件慢谱问题。**仍缺 S1 的原场证明、排除弥散热浴慢方向的动力学输入，以及冷类全部消失时普通平台的控制。** 对照保持原限序。

* 紧致 \(U(1)\) 与三色 Maxwell 的单模也有慢采样。局部信息公式本身不区别群。自由纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(YE=2\pi\)，在固定 \(Y,Z\) 后送 \(x\to\infty\) 给零。上面的条件谱秩逆否只针对 \(h\to\infty,c>0\) 平台，不从后者推出方盒 32。
* 固定形状全迹有限的四维共形窗口不走该平台分支。对 Banks–Zaks、热边界 \(\mathcal N=4\) 的物质、热权与中心条件须另验。未给出破除共形饱和的原场不等式。
* 固定 \(Z=1/T_c\) 的三维 Ising 临界点不在四向同比增长的紧形状假设内。PS 的有限格部分在临界附近仍不提供统一谱隙。

## 6　复算

在本目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

主稿含 130,388 项有限检查。四元数切向恒等式和噪声矩用有理数。高斯积分用分段求积，最大归一化残差约 \(2.01\cdot10^{-14}\)。有限正链检验分部配方、混合项、非邻投影、给墙角度与真实前缀。Ising 周期对照在一自旋线性扇区精确闭合，另按独立乘积检验维数。全部五个目录从发行包顶层运行

    python3 -B replay-all.py

这些检验覆盖有限代数和所列反例，没有把实限解析步骤交给 Lean。沿用 12 月 15 日开始的目录序列。无新生产采样。

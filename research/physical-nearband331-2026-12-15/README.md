# 第 331 轮　每个余类的窄窗计数与有限热迹判据

2026-12-31。接 [第 329 轮](math_tools/handoffs/2026-12-15/physical-propagate329/README.md) 和 [第 330 轮](math_tools/handoffs/2026-12-15/physical-rates330/README.md)。关键结果在 [Short (S1)–(S2)](math_tools/handoffs/2026-12-15/physical-nearband331/Short.md) 和 [Read (R1)–(R7)](math_tools/handoffs/2026-12-15/physical-nearband331/Read.md)。

## 本轮削去的分支

保留原四维各向同性基本表示 \(SU(2)\) Wilson 的普通 S1 全尾、同一原史、真实时间键、完整 Gauss 迹、通量、正谱和相容平移、实际四体积乘同一密度的减法及指定支撑相。先在原提取上实现每批所需整步、偶步、分母及有限几何，再在一张相容实表上取旁观边 \(1,1\)，固定 \(B>0\) 支和真实首簇，最后送纵长 \(S\) 到无穷。这里的偏差 \(d_i=bS-\nu_i\) 按同一 \(b\) 计，\(M\) 为去首簇后的极限下缘。

对任意固定上端 \(U>M\)，开窗 \(M\le E<E+h\le U,\ 0<h\le1\)，令
\[
 H=S/q,\qquad w=\sqrt{E+h-M}-\sqrt{E-M}.
\]
每个允许的双横缝、每个由 \((1,j')/q\) 产生的余类，在 \(Hw\ge C_U\log S\) 时分别至少有
\[
  c_U H w\ \text{个不同能值},\qquad
  c_U H w/\log S\ \text{个不同纵向组合标记}.
\]
普通表取 \(j'=0\) 即真纵整数。两种去重无需假设一一对应。特别是 \(q=1\) 时，紧贴下缘宽度 \(C(\log S/S)^2\) 的开窗内已有对数多不同能值。任意大重数集中在少数能值上的方案在此范围内被排除。常数和起效长度可依赖表，不能直接放到随层移动的原峰。

## 推导与可核读数

1. [Mass](math_tools/handoffs/2026-12-15/physical-nearband331/Mass.md) 给同一能窗内按重数的下端和首簇压力约束。[Models](math_tools/handoffs/2026-12-15/physical-nearband331/Models.md) 列出比较表。[Scar](math_tools/handoffs/2026-12-15/physical-nearband331/Scar.md) 和 [Flat](math_tools/handoffs/2026-12-15/physical-nearband331/Flat.md) 在额外的首簇形状假设下进一步去掉端点对数。
2. [Divisor](math_tools/handoffs/2026-12-15/physical-nearband331/Divisor.md) 与 [独核](math_tools/handoffs/2026-12-15/physical-nearband331/DivisorAudit.md) 把有理平移投影按小分母展开，保留约数修正。不同余类的整数性可排空窗。[Short](math_tools/handoffs/2026-12-15/physical-nearband331/Short.md) 再用短实段相容、局部多项式和整值计数，把对数平方改成一次对数，同时得到上述去重下界。[Resolution](math_tools/handoffs/2026-12-15/physical-nearband331/Resolution.md) 给可调分辨率与第一阶谱密度的下端。
3. [Read](math_tools/handoffs/2026-12-15/physical-nearband331/Read.md) 用有限个整热时的真平移迹构造一个实对称矩阵。窗外谱只给负半定项，正惯性指数是不同能值数的可检下界。判据保留首簇，至多 \(S\) 个复读数足以覆盖给定 \(q,j',\psi\) 的全部余类。保证检测到上述阶数可需 \(e^{-C H}S^{-P}\) 的绝对精度。两个严格正连续时间半群的反例显示，单盒热迹的任意多次实热时观测仍可能需要指数精度。
4. [Windows](math_tools/handoffs/2026-12-15/physical-nearband331/Windows.md) 和 [Array](math_tools/handoffs/2026-12-15/physical-nearband331/Array.md) 分别补核上轮幂宽门槛与奇阶例外。仅保留实数组的逆例不提供真实换轴或原作用。

## 边界及复算

本轮只在固定表上限制哪些谱能实现逃逸。未排除同史全零标记近零堆积，未证明原低温费用、单尺度 32 或任何指定相的正隙。紧致 \(U(1)\) 的通量与三色 Maxwell 无质量模仍须另查。纵模 \(Y(2\pi/x)\) 在方盒 \(x=Y\) 为 \(2\pi\)，在固定 \(Y\)、\(x\to\infty\) 时趋零。Banks–Zaks 与热边界 \(\mathcal N=4\) 的有界共形形状表不提供普通 S1 无界输入。三维 Ising 解禁闭临界厚度固定 \(Z_c=1/T_c\)，保留临界边的极限未被同比放大覆盖。

本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。七个入口检查代数、插值、合流节点、有限反例及有理对称消元。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-nearband331/Audit.lean) 只核 32 条标量声明。热迹极限、局部计数和上游原史留作纸面证明。沿用 12 月 31 日外部筛选，无新增外部定理前提或生产链。

# 第 332 轮　移动峰上开窗内的真实动量和不同能值

2026-12-31。接 [第 328 轮](math_tools/handoffs/2026-12-15/physical-omni328/README.md) 的横行与 [第 331 轮](math_tools/handoffs/2026-12-15/physical-nearband331/README.md) 的局部插值。这里允许 \(Y\asymp T\) 随层变化。只取上一轮有限多项式的做法，固定表的质量、起效长度和首簇均未代入移动峰。

## 本轮的限制

沿 [第 277 轮 A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的普通 S1 同史和全零动量近零堆积反设，取 [末次下穿](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md)。四维各向同性基本表示 \(SU(2)\) Wilson，正边概率 Haar、反向边取逆、每个正面一次。保留真实时间键、完整 Gauss 迹、通量、真平移、整重数、指定支撑相和实际四体积乘共同密度的减法。先固定有限前缀、平移分母、整步和所需同奇偶偶步，沿原史加细扩盒取得相容实表，先固定充分大 \(m\) 再升层。实角和实长按 [Compare](math_tools/handoffs/2026-12-15/physical-across332/Compare.md) 的顺序补全。

普通长空间 \((Y,1,1)\)，\(a=A(1)\to1/m>0,\ H=\log Y\)。在横标 \(\ell=L\in\mathbb Z^2\) 内只数 \((k,\ell)\ne0\) 的份，最低 \(d_i=aY-\mu_i(Y)\) 为 \(d_L\le AH\)。取开窗 \(d_L\le E<F\le A'H\) 和纵整数余类 \(k\equiv r\bmod q\)。令
\[
 X=\frac{Y}{q}\left(\sqrt{(F-b)/H}-\sqrt{(E-b)/H}\right).
\]
这里 \(b\) 为起算点，\(X\) 表示窗宽的倍数。每类可从自身底部算起，整行、横零行的各类、\(d_L\le2H\) 的各类及若干算术情形可从 \(d_L\) 算起。详见 [Grid (G2) 的表](math_tools/handoffs/2026-12-15/physical-across332/Grid.md)。在 \(X\ge C H,\ b\le E\) 时，
\[
\begin{aligned}
 N\ \text{份谱}&\ \ge c H X,\\
 V\ \text{个不同纵整数}&\ \ge c X \frac{\log H}{\log\log H},\\
 Z\ \text{个不同能值}&\ \ge c\frac{H X}{\log(2+HN/X)}\ge c' X.
\end{aligned}
\]
开窗两端均不计入。三项对应各自的去重，未把不同整数当作不同能值。因而在下缘右边宽度 \(C H^3/Y^2\) 的整行开窗中，至少有 \(cH^2\) 份谱、\(cH\log H/\log\log H\) 个真纵整数和 \(c'H\) 个不同能值。能值间隔可要求大于某个统一负幂。大重数集中在少数能值上的逃逸方式受此限制。

## 关键接口

1. [Transfer (T1)](math_tools/handoffs/2026-12-15/physical-across332/Transfer.md) 在所有双横空间缝上，把与普通最低纵根比较的损失从 \(O(H/Y)\) 压到 \(O(H/Y^2)\)。[Visible (V1)](math_tools/handoffs/2026-12-15/physical-across332/Visible.md) 处理某个根的整数恰被选定模数整除的情形。[Compare](math_tools/handoffs/2026-12-15/physical-across332/Compare.md) 保留各固定标记有序前缀和的三点凹性，[Reading](math_tools/handoffs/2026-12-15/physical-across332/Reading.md) 给两档热读数及同一条件下的压强判据。
2. [Audit](math_tools/handoffs/2026-12-15/physical-across332/Audit.md)、[Resid](math_tools/handoffs/2026-12-15/physical-across332/Resid.md) 与 [Scale (10)](math_tools/handoffs/2026-12-15/physical-across332/Scale.md) 给最低窗的独立核对与不同纵整数的尺度和。对同一横行，\(V(r)\) 只计 \(d_i-d_L\le r^2/H\) 内不同真纵整数，有 \(\sum_{j\ge0}Y2^{-j}/V(2^{-j})\ll_A H\)。多数二进窗有更强下界，不能替换预先指定的单窗。
3. [Grid (G1)–(G11)](math_tools/handoffs/2026-12-15/physical-across332/Grid.md) 逐小分母保留真实缩短行。模数提升后，按全部子类相加并用两个整数切点间的二阶差分给计重下端。不同整数用同一批正权分组。零横零余类先取一个非零提升，避开全零三整数的未定项。
4. [Inertia (I1)–(I7)](math_tools/handoffs/2026-12-15/physical-across332/Inertia.md) 对每个小窗用同一批 Hermite 插值点同时测试全部提升。两个未通过的窗若夹有谱份，其中的正整数须被整个模数族的最小公倍数整除。用局部份数选择模数，再作有理横角投影与实对称矩阵检验。只需计数大于误差阈值的正特征值。输入精度仍可需指数小。

## 反查与复算

紧致 \(U(1)\) 须另保留通量，三色 Maxwell 的 \(Y(2\pi/x)\) 在方盒 \(x=Y\) 为 \(2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 趋零。Banks–Zaks 和热边界 \(\mathcal N=4\) 的有界共形形状表不满足本轮无界支前件。三维 Ising 解禁闭临界路径固定 \(Z_c=1/T_c\)，不在同比放长前件内。仍未证明普通 S1、原相正隙、单尺度 32，也未排除全零堆积。未新增生产链。

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。六个标准库入口复算有限代数与反例。[31 条 Lean 4.32 声明](math_tools/handoffs/2026-12-15/physical-across332/Audit.lean) 限于标量及整数推理。连续谱提取、插值误差和物理前件未形式化。沿用 12 月 31 日的外部成果核查，本轮无新增外部证明输入。

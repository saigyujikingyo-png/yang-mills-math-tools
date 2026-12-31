# 第 305 轮　预定两路的精确热时与码本代价

## 一　实际同场的两张表

在四维各向同性基本表示 \(SU(2)\) Wilson 原格，每正面权 \(e^{-\beta(1-\operatorname{Tr} U_p/2)}\) 计一次，保留概率 Haar、时间键和原周期。纵周期 \(N\) 偶，最短周期 \(N_*\ge16(\lfloor\beta^{1/12}\rfloor+2)\)。每个纵步取三路 \(X_1,X_2,X_3\)，横向借道 \(-h,0,h'\)，固定正整数 \(h,h'\)。按号 \(+\) 或 \(-\) 走
\(X_1X_2^{-1}X_3\) 或 \(X_3X_2^{-1}X_1\)。连续 \(k\le N\) 步各走一次，两张表 \(\sigma,\tau\) 都在看场前给定。按原顺序相乘得 \(G_\sigma,G_\tau\)。令
\[
 s=(\sigma-\tau)/2,\quad d=\sum s_a^2,\quad
 E(s)=\sum_{0\le a,b<k}s_a s_b\delta_{|a-b|}.
\]
\(\delta_j\) 是[上轮](math_tools/handoffs/2026-12-15/physical-alternating304/Alternating.md)两条固定面带边流在时间差 \(j\) 的四维格林配对行列式，含真实同位值。

若 \(N_*/\beta^{1/10}\to\infty\)，则不论同步段多长，固定最高权 \(i\ge1\) 都有
\[
   \frac{E_\rho \chi_i(G_\sigma G_\tau^{-1})}{i+1}
     =\exp\{-4i(i+2) E(s)/\beta^2\}+o(1).
\]
当 \(\liminf d/\beta^2>0\)，相对与联合密度一致逼近单位三球热密度 \(k_{4E(s)/\beta^2}(x)\)、\(k_{4E(s)/\beta^2}(xy^{-1})\)。相对趋 Haar、联合趋积 Haar 与 \(d/\beta^2\to\infty\) 等价。这包括满周。

[Sequence](math_tools/handoffs/2026-12-15/physical-sequence305/Sequence.md) 先证 \(k=O(\beta^2)\)，[Projection](math_tools/handoffs/2026-12-15/physical-sequence305/Projection.md) 在真实前缀后消去一次非中心项。[Sparse](math_tools/handoffs/2026-12-15/physical-sequence305/Sparse.md) 以不同步数量 \(d\) 代替总长度。纵向每隔 \(A\lfloor\beta\rfloor\) 步取一切口，均移后每个不同步的整段开销至多 \(C/(A\beta^2)\)。因而可先过 \(\beta\) 再放开 \(A\)。[Audit](math_tools/handoffs/2026-12-15/physical-sequence305/Audit.md) 独核两次分部、Schatten 归一与零滞后修正，[Review](math_tools/handoffs/2026-12-15/physical-sequence305/Review.md) 核对稀疏的长同步空档和热尺度。

在最短周期仅有原下界时，本轮仍得同一角色绝对值上端。[Spectral](math_tools/handoffs/2026-12-15/physical-sequence305/Spectral.md)、[Moments](math_tools/handoffs/2026-12-15/physical-sequence305/Moments.md) 与 SP6 给出可替代的子段平衡或常号二阶输入，[ShortPeriod](math_tools/handoffs/2026-12-15/physical-sequence305/ShortPeriod.md) 与 SP7 保留无附加输入的必要速率，在最薄边为 \(d/\beta^{11/6}\to\infty\)。若要在该端恢复任意号序的完整公式，必须另证绕短横周的回归误差足够小。

## 二　热分辨率和表数的两个费用

\(N_*/\beta^{1/10}\to\infty,\ k/\beta^2\to u>0\) 有限。在看原场前选至多 \(M\le 2^k\) 张表和非负概率权 \(p\)，令 \(\mu_U=\sum p_\sigma\delta_{G_\sigma(U)}\)。取
\(t\downarrow0,\ Mt^{3/2}\to\gamma\in(0,\infty],\ k^{-1}\log(t^{-3/2})\to R\)，则
\[
 \inf_p E_\rho\|k_t*\mu_U-1\|_2^2
 =\frac{\sqrt\pi}{4\cdot2^{3/2}\gamma}+k_{2uF(R)}(1)-1+o(1),\qquad
 F(R)=\max_{h(\nu)\ge R}\Big(\delta_0+2\sum_{j>0}\delta_j E_\nu \sigma_0\sigma_j\Big).
\]
\(\nu\) 跑过双向平稳符号律，\(h\) 为自然对数熵率。首项来自同表，次项随 \(R\) 严格增加。即使允许全部表，在更细的热尺度上仍可能付得更多。若 \(\gamma=0\)，首项已发散。

* [Capacity C1–8](math_tools/handoffs/2026-12-15/physical-sequence305/Capacity.md) 证明相等，含极近对、最高熵率和无放回抽样。有限块长 \(b\) 的压力计算给双向误差 \(2\sum j\delta_j/b\)。
* [Process P1–4](math_tools/handoffs/2026-12-15/physical-sequence305/Process.md) 给出内点最优过程唯一性、严格凹性和导数。所有近优码本按权独立取固定多张，共同起点滑窗的频数依概率趋最优过程的独立积。零熵端的极限为两种常号公平混合。
* [Low L1–9](math_tools/handoffs/2026-12-15/physical-sequence305/Low.md) 在 \(p_R\) 为二元熵精确反解时给出固定间距双翻号的分数幂修正，首个幂在 \(3/2\) 与 \(2\) 之间。[High H1–5](math_tools/handoffs/2026-12-15/physical-sequence305/High.md) 给出高熵端按 \(\sqrt{\log2-R}\) 的收敛递推。二者按原场极限后的函数 \(F\) 表述，无移动端点的原场高阶精度保证。

## 三　适用界面及复算

这里消去的是 [CB6 后](math_tools/handoffs/2026-12-15/physical-order293/Code.md) 在实际原场平均、任意预定表和极细热核之间的缺口。未允许看见原键再按场定码。原场两条路径平均不能替代同场逐点控制或任意四条路径的联合律。

* 紧致 \(U(1)\) 及三色 Maxwell 的逐群元交换使每步两路恒同，第一步差已消失。方盒 \(x=Y\) 的 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 伸长 \(x\) 才趋零。
* Banks–Zaks 和热边界 \(\mathcal N=4\) 有物质及边界条件，未给出纯 Wilson 的私键和对称正核。不能从短距的非交换效应排除四维共形。
* 固定 \(Z_c=1/T_c\) 再放开旁向的三维 Ising 临界限序没有提供同史的正紧形状堆积。以上没有证明物理单尺度 32、P1 反向或指定相正隙。

从本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[原路](math_tools/handoffs/2026-12-15/physical-sequence305/first.py)、[稀疏](math_tools/handoffs/2026-12-15/physical-sequence305/sparse.py)、[码本](math_tools/handoffs/2026-12-15/physical-sequence305/capacity.py)、[投影](math_tools/handoffs/2026-12-15/physical-sequence305/project.py)、[独核](math_tools/handoffs/2026-12-15/physical-sequence305/recheck.py)和[整数与熵率](math_tools/handoffs/2026-12-15/physical-sequence305/entropy.py)检验有限恒等式及对照，不生成原场。[Lean](math_tools/handoffs/2026-12-15/physical-sequence305/Audit.lean) 编译 27 条标量声明，允许的公理仅 propext、Classical.choice 与 Quot.sound。连续积分、谱极限、平稳过程及整篇证明未机证。外部登记核查[公开数学库](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，本轮未把外部新主张充作前提。

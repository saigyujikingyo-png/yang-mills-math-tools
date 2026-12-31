# 第 330 轮　压强差的指数衰减率与各次热谱计数

2026-12-31。沿 [#329](math_tools/handoffs/2026-12-15/physical-propagate329/README.md) 四维各向同性基本表示 \(SU(2)\) Wilson 普通 S1 同一历史、全零近零堆积反设、完整 Gauss 迹及指定相输入。保留真实时间键、整重数、换轴、平移、正核及实际四体积乘同一密度的减法。每批有理菜单和全部原格分母先固定，在原外盒加细再同史扩盒，得到同层实表。旁观两边为一，\(b=P_{\rm unit}(\infty,\infty,1,1)\)，\(A(s)\) 为 \((s,1,1)\) 空间的首指数，\(B(s)=A(s)-bs\)。

## 可以随层使用的上界

沿用 \(b\ge b_0>0\)，\(u\) 在固定正紧段，\(RB(u)\le C_0\)，\(R\) 充分大。[Uniform (1)](math_tools/handoffs/2026-12-15/physical-rates330/Uniform.md) 对所有 \(u\le v\le y\) 给
\[
 B(y)\le C B(v)e^{-L(y-v)/2},\qquad
 L=(\log R+\tfrac12\log\log R-C_*)/u.
\]
若第二份斜率 \(\beta_2>0\)，另有 \(CB(v)(1+B(v)/(y\beta_2))e^{-L(y-v)}\) 上界。未假设 \(\beta_2\) 在各层有一致正下界。[Energy](math_tools/handoffs/2026-12-15/physical-rates330/Energy.md) 复核短区间导数与两份、三份低根的例子。全段指数不直接控制每个点的导数。

## 固定表上的精确率

在一张 \(B>0\) 的实表上，记 \(d_i(s)=bs-\nu_i(s)\) 为相对体积项的有序偏差，\(J\) 为同层零斜率份数，\(M=\lim_{s\to\infty}d_{J+1}(s)\)。按全部真实重数计。[Finite](math_tools/handoffs/2026-12-15/physical-rates330/Finite.md)、[Shift](math_tools/handoffs/2026-12-15/physical-rates330/Shift.md)、[Powers](math_tools/handoffs/2026-12-15/physical-rates330/Powers.md) 依次给
\[
 \mu=\lim_{s\to\infty}-\frac{\log B(s)}s\in[M/2,M],\qquad
 \frac{b-A'_\pm(s)}{B(s)}\to\mu,\qquad
 -e^{\mu s}d_i(s)\to z_i\in\mathbb R\quad(i\le J).
\]
全部 \(z_i\) 都可以为零。[Model](math_tools/handoffs/2026-12-15/physical-rates330/Model.md) 的四维投影热表实现整个区间。这些对照保留整换基、正谱、平移与整数重数，未给出原作用历史。

令 \(T_k\) 为 \(i>J\) 且 \(d_i(t)\le E\) 的计数对 \(t\) 至少有 \(k\) 次增长所需的能量下确界。[Count (C1)–(C5)](math_tools/handoffs/2026-12-15/physical-rates330/Count.md) 证明用上极限或下极限定义都相同，且
\[
 T_k=k\mu+\lim_{s\to\infty}\min\{\mu,-s^{-1}\log|U_k(s)|\},
 \qquad U_k(s)=\frac{e^{k\mu s}}{k!}\sum_{i\le J}(-d_i(s))^k.
\]
有 \(T_1=M,\ T_{2j}=2j\mu\)。[Envelope (R1)](math_tools/handoffs/2026-12-15/physical-rates330/Envelope.md) 给出对全部正奇数的约束。超额 \(T_k-k\mu\) 位于有限条非减仿射函数的下包络上方，严格偏离的次数至多 \(\lfloor(J-1)/2\rfloor\)，最终超额恒定。[Odd](math_tools/handoffs/2026-12-15/physical-rates330/Odd.md) 给相同 \(b,J,M,\mu\) 下三种不同的奇数门槛。[Audit](math_tools/handoffs/2026-12-15/physical-rates330/Audit.md) 列出核查细节。

## 未解决的输入与复算

固定表结论允许起效长度依赖表和阶。若没有统一控制，不能在逐层移动的原峰 \(T\) 上用 \(T_k\) 排除全零堆积。尚未给出原 Wilson 低温上界、单尺度 32 或指定相正隙。

- 紧致 \(U(1)\) 的通量、三色 Maxwell 的平坦模及压强输入要另查。纵模在方盒 \(x=Y\) 时 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 再送 \(x\to\infty\) 时趋零。
- Banks–Zaks 和热边界 \(\mathcal N=4\) 的共形表若在固定长宽比上有界便缺普通 S1 无界支。本轮未给群特异动力学。
- 有限盒三维 Ising 临界点固定 \(Z_c=1/T_c\)。留此边不动和全部物理长度同比增长是不同的极限。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。四个标准库入口核查指数、插值、有限谱和计数。Lean 4.32 仅核 [30 条标量声明](math_tools/handoffs/2026-12-15/physical-rates330/Audit.lean)，分布支撑、极限及原史假设未形式化。无新增生产链。沿用 12 月 31 日外部筛选，未增加外部物理定理前提。

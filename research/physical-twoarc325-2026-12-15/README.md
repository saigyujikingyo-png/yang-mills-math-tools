# 第 325 轮　全横向整数的余类定律和对数下界的单位首项

2026-12-31。采用四维各向同性基本表示 \(SU(2)\) Wilson 的普通 S1 无界支。保留 [#277](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的同一历史、完整 Gauss 迹、三根真平移整数、全部重数和实际四体积减法，斜切按同奇偶层的两步正核。先固定相容的有限几何菜单和分母，按原提取加细与扩盒，取同一层实表。再取大层。固定充分大的峰参数 \(m\)，用 [#318](math_tools/handoffs/2026-12-15/physical-peaklaw318/Turn.md)、[#319](math_tools/handoffs/2026-12-15/physical-coldgap319/Spectrum.md) 的 \(T,h,a,b\)，其中 \(a\to1/m,\ \Delta=a-b\ge0\)。

## 可先读的两个结论

在普通空间 \((Y,1,1)\) 上，\(Y/T\) 留在正紧段。写 \(x=1+v/T,\ v\) 有界，\(d_i=aY-\mu_i(Y),\ p_i=e^{-xd_i}\)。纵向真整数为 \(k_i\)，余下两根为 \(\ell_i\)。[One L1–2](math_tools/handoffs/2026-12-15/physical-twoarc325/One.md) 给固定 \(K,B_0\)：
\[
   \#\{i:d_i<\log Y-B_0\}\le K,\qquad
   d_i<\log Y-B_0\ \Longrightarrow\ (k_i,\ell_i)=0 .
\]
后续判据可把 \(B_0\) 加大任一固定量。若 \(Y\Delta=O(1)\)，则从第 \(K+1\) 份起及在任何非平凡角色上，**归首真能量** \(A(Y)-\mu_i\ge\log Y-O(1)\)。对一般层，先扣 \(aY-A(Y)\)，不能直接读成真能量。证明用 \(O(\log Y)\) 阶实际幂和，同时控制近重根的位置和重数。

从真表删 [#322 R1](math_tools/handoffs/2026-12-15/physical-hardzero322/Review.md) 的固定平台批次和上述至多 \(K\) 份，记所剩非负质量表为 \(p^\circ(k,\ell)\)。纵行总质量的最大值至多 \(C/Y\)，包括 \(k=0\)。对每个固定 \(\epsilon>0\)，存在 \(\delta>0\) 使
\[
 \sup_{2\le q\le Y/(1+\epsilon)}
 \ \sum_{\ell\in\mathbb Z^2}\sum_{j\bmod q}
 \left|\sum_{k\equiv j(q)}p^\circ(k,\ell)-
        \frac1q\sum_{k}p^\circ(k,\ell)\right| \le CY^{-\delta}.
\]
这是整张未另作概率归一的表。没有下界时不能随意再除一行质量。

## 复核顺序

1. [Torsion](math_tools/handoffs/2026-12-15/physical-twoarc325/Torsion.md) 留一根横角，处理换基带来的空间缝和时间缝。[Three (1)](math_tools/handoffs/2026-12-15/physical-twoarc325/Three.md) 留两根横角并能让三个角同时移动。无横角的辅助表负责取得所需的短二差，另按同一斜切谱的平方范数比较。
2. [Narrow (13)–(15)](math_tools/handoffs/2026-12-15/physical-twoarc325/Narrow.md) 在最简有理数的分子和逆元上各放一张插值网，两边都落在例外区才单独收费。给出的幂误差在所有非零频点和全部两横向整数上按绝对值相加。若只在投影前把主项换成极限，误差可能被模数放大。
3. [Quant Q1–7](math_tools/handoffs/2026-12-15/physical-twoarc325/Quant.md) 在正二差上插值。面积 \(P=xY\) 同一且两条长度超过固定下端时，保缝迹减平台后与 \(H(\sqrt P,\sqrt P)\) 比较。任意预定幂精度对应自己的长度下端。Narrow、Quant 的相邻分稿各自有局部记号，One 中一律用 \(e^{aP}\) 作分母。
4. [One](math_tools/handoffs/2026-12-15/physical-twoarc325/One.md) 先由非零余类压每个真非零整数，经过换基及大幂检验再压剩下的零行。数重数时要在第二次多项式里放入原表其它大组。只用比较表的零点可能让远处大根泄漏。

## 适用范围与复算

本轮排除普通 S1 假设下长空间中超过固定数目的 \(d_i\le(1-\eta)\log Y\) 分支，\(\eta>0\)。删去的平台本身仍可有指数多份全零根。尚未排除全零无限堆积，未得原四维的普通 S1 费用上界、32 门槛或指定相正隙。紧致 \(U(1)\) 通量和三色 Maxwell 的纵模 \(2\pi/x\) 仍须独验，\(x=Y\) 时乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 再令 \(x\to\infty\) 时为零。Banks–Zaks 和热边界 \(\mathcal N=4\) 若在同比盒热迹有界则不满足这里的发散平台前件。固定 \(Z_c=1/T_c\) 的三维 Ising 临界盒缺少同比历史。没有据这些对照给出任何无条件动力学增益。

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。五个程序复算换基、角色、插值、实幂、余类及双轮重数检验。Lean 4.32 单独核 36 条标量引理与公理表。真实传递、同史前提和极限证明未整体机器化。按项目短轮约定沿用 [12 月 31 日外部核查](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md)，未增加外部物理假设和生产采样。下一步查该下端在斜空间的延续及真整数重数能否再压低一份的权重。

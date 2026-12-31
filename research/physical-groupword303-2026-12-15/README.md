# 第 303 轮　同一批原键上的多路换序

2026-12-30。[登记卡](math_tools/handoffs/2026-12-15/physical-groupword303/card.json)。接 [#293](math_tools/handoffs/2026-12-15/physical-order293/README.md) 的两根私键，在 P2 检查多条确定接路能否给相互独立的颜色标记。所有路径在每个纵步共用同一份原场，登记时不按私键的取值改表。本轮不调用 [#302](math_tools/handoffs/2026-12-15/physical-peakturn302/README.md) 的热峰反设。

## 一　该数什么

普通四维各向同性基本表示 \(SU(2)\) Wilson 有限格，正边概率 Haar，反向取逆，每正面作用一次 \(\beta(1-\Re U_p)\)，\(\Re\) 为实半迹。沿 [Single](math_tools/handoffs/2026-12-15/physical-order293/Single.md) 取三路 \(-h,0,h'\)，两外键不共面，每步只用一次，横向有余量使外键独立邻位可按 [N2](math_tools/handoffs/2026-12-15/physical-groupword303/Necessary.md) 设置。置 \(A=X_1 X_2^{-1},B=X_3X_2^{-1}\)。在每步只调换 \(ABX_2\) 与 \(BAX_2\)，每行照纵向原序相乘，得 \(p\) 个输出。给除两外键之外的全部原边，取与独立 Haar 的总变差上确界 \(V_p\)。下文另标出的逐场与原场平均结论不要求能看到这份精细外部。

置 \(a=I_2(6\beta)/(6\beta I_1(6\beta))\)，零钉取 \(1/4\)，\(q=1-12a^2,\ A_0=\lceil a^{-2}\rceil\)。行间最小 Hamming 距离记为 \(d\)。

* 两路及三路时，\(q^d/2\le V_p\le C_p q^d\)，见 [G1–8](math_tools/handoffs/2026-12-15/physical-groupword303/Group.md)、[独核](math_tools/handoffs/2026-12-15/physical-groupword303/Audit.md)。两路在极弱钉 \(\beta\downarrow0\) 时的第二个慢项也会贡献首阶，见 [Pair (1)–(4)](math_tools/handoffs/2026-12-15/physical-groupword303/Pair.md)。
* 四路时对每段把单独分出一行的列全数计入，再加三种二二分组中除最常见一种之外的次数。每到 \(A_0\) 截段并从零开始，完整段数记 \(B_*\)。任意 \(\beta\) 序列都有
\[
 \boxed{\quad V_4\to0\quad\Longleftrightarrow\quad
    a^2 d\to\infty,\quad B_*\to\infty .\quad}
\]
  [F1–7](math_tools/handoffs/2026-12-15/physical-groupword303/Sufficient.md) 给 \(V_4\le C(q^d+(1-1/4096)^{B_*})\)，\(d\ge A_0,B_*\ge61\) 时有同阶的连续密度上界，即上述常数倍表达式也控制密度与一的一致偏差。[N1–4](math_tools/handoffs/2026-12-15/physical-groupword303/Necessary.md) 以两种真实外键设置、补投影插值与模四缩并给反向。取最坏外场允许精确指定各处的钉，平均时不能保证这些设置有足够概率。
* 五路时仅改四个长段的排列，行距逐对不变，所有真子表都趋于独立，整表原场 TV 却可在趋零与下极限至少 \(1/54\) 之间变化，见 [T5](math_tools/handoffs/2026-12-15/physical-groupword303/Limits.md)。另有只挪动全同列的例子 [H1–3](math_tools/handoffs/2026-12-15/physical-groupword303/Five.md)，弱裸耦合时最坏外场还要看 \(am\)，\(m\) 为放在两只指定单列之间的全同列数。

任意固定路数，最短可重复字有 \(\lceil\log_2 p\rceil\) 列，见 [T1–4](math_tools/handoffs/2026-12-15/physical-groupword303/Singlet.md)；整段数固定且每段只用一个二分划分，最少则要 \(p-1\) 段，见 [T14–15](math_tools/handoffs/2026-12-15/physical-groupword303/Minimal.md)。若只把两行与其余行分开，[T7–13](math_tools/handoffs/2026-12-15/physical-groupword303/Pairs.md) 以有限配对图精确计算理想独立长段下最大的非平凡 Fourier 块范数及联合 TV 的上下常数界。未混合短段可用 [P1–7](math_tools/handoffs/2026-12-15/physical-groupword303/General.md) 的逐槽消元作充分检验，或 [E1–4](math_tools/handoffs/2026-12-15/physical-groupword303/Even.md) 给删列后的必要性。对有界 \(\beta\)，[T6](math_tools/handoffs/2026-12-15/physical-groupword303/Limits.md) 另有逐不可约块的充要条件。

## 二　路数可增长时的两个不同长度

选 \(p\ge3\)，恰取 \(p-1\) 个二分段，且满足 T15 的保 Haar 条件。可直接选一棵树，每条树边以删边后的两分支分组，段序任取。段长 \(m_j\)，令 \(r_j=q^{m_j}\)。[R1–7](math_tools/handoffs/2026-12-15/physical-groupword303/Growth.md) 及 [任意切点 (5)–(8)](math_tools/handoffs/2026-12-15/physical-groupword303/Split.md) 给
\[
 V_p\to0\iff\sum_j r_j^2\to0,\qquad
 \sup_{\mathcal F}\left\|\frac{d\nu_{\mathcal F}}{dH^p}-1\right\|_\infty\to0
    \iff\sum_j r_j\to0 .
\]
若 \(\max_j r_j\to0,\ \sum_j r_j^2\to s\)，则 \(V_p\to2\Phi(\sqrt s)-1\)。\(\Phi\) 为标准正态分布函数。若 \(s=+\infty\)，还得 \(-\log(1-V_p)\sim\sum_jr_j^2/2\)。

## 三　同史使用边界与复算

* 紧致 \(U(1)\) 与三色自由 Maxwell 的真实相位乘法都交换，两词逐场相等，以上混合不能成立。若人为添加非交换探针，已改变原词。这里不使用方盒 \(x=Y\) 的纵模 \(YE=2\pi\) 代替固定 \(Y\) 后 \(x\to\infty\) 的 \(YE=2\pi Y/x\to0\)。
* Banks–Zaks 及热边界 \(\mathcal N=4\) 的物质权不提供本页的独立六钉假设，非交换性本身仍允许共形动力学。固定 \(Z_c=1/T_c\) 处也不能由局部换序推走三维 Ising 解禁闭临界。
* 当 \(\beta\) 沿通常的对数裸斜率，固定路数的 \(O(\beta^2)\) 格步仍只有趋零的物理厚度。没有把这些混合界用作物理中性传递的反向估计。原同史 \(X_nJ_n=O(1),\ b_n\to0\)、单尺度 32、P1 的全零动量近零堆积排除及指定相正隙均未由本轮证明。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。七个 Python 入口用标准库，覆盖有理消元、非交换矩阵、配对图、树坐标复原和条件卷积。`greedy.py` 中两点律的二项窗只校准正态极限常数，未作原 Wilson 采样。[Audit.lean](math_tools/handoffs/2026-12-15/physical-groupword303/Audit.lean) 在 Lean 4.32.0 只读 Mathlib 缓存下核 52 条标量式，逐条列标准公理。多路 Fourier 分解、解析极限和物理输入未经整体形式化。未开生产链。

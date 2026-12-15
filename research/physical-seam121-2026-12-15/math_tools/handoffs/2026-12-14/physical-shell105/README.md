# 第 105 轮　原格最低簇的平方根指数和分支重数

本目录给出纸面证明，前提为项目第 86、89–91 轮的原热表、一次移位运行与分支修补，以及下表指定的本轮输入。没有重新形式化十月工程。设空间 \(u\mathbf a\)，其中 \(\mathbf a\) 为任一预定的正有理三元组，\(H=\log(1/u)\to\infty\)。在每个 \(H\) 后令原格层 \(N\) 充分大，再取物理极限。群 \(G\) 取十月允许的紧矩阵群，实李代数非阿贝尔单，**允许非连通**。写
\[
  F=\ker\operatorname{Ad},\quad P=G/G^\circ,\quad
  \mathcal C=\{f\in F^3:[f_i,f_j]=1\}/G,\quad
  \mathcal D=\operatorname{im}(\mathcal C\to P^3/P),\quad
  \nu=|\mathcal C|,\quad m=|\mathcal D|.
\]

## 主要结论和接续

在普通真空归一物理能级中，按重数从 \(E_1=0\) 起排。由 [RATE (C1)](RATE.md)，
\[
          u H^{1/3} E_\nu\le e^{-c\sqrt H}.
\]
特别它小于每个固定 \(a<1/2\) 的 \(e^{-H^a}\)。与 [COUNT (70)](../physical-irfork105/COUNT.md)、[GAP (11) 的矩形版](../physical-gapaudit105/RECTANGLE.md) 和 [矩阵极限 (24)](../physical-segments105/TRANSFER.md) 合用，得到
\[
 \begin{array}{ll}
     E_j=0, &1\le j\le m ,\\
     e^{-C\sqrt H}\le uE_j\le e^{-c\sqrt H}, & m<j\le\nu ,\\
     uH^{1/3} E_{\nu+1}\longrightarrow
          c_G^{-1/3}(\lambda_{\nu+1}(\mathbf H)-\lambda_0)>0 .
 \end{array}
\]
空的中间区间跳过。对其中每个正根，\(\log[-\log(uE_j)]/\log H\to1/2\)。对 \(SU(2)\)，\(m=1,\nu=8\)。对 \(SU(3)\rtimes C_2\) 的复共轭作用，\(m=1,\nu=14\)，全群中心平凡。后一个例子不能靠全群中心在同一分支纤维上的传递性取得十三个正根的上端。

| 文稿 | 传出的量和额外输入 |
|---|---|
| [SHELL](SHELL.md) | 用真实单面指数矩和一次对数幂时长的 (18) 取得同标失败上端 \(e^{-c\sqrt H/(\log H)^C}\)。保留中间格 \(n=(\log H)^{A+o(1)}\)，无须重选截点。 |
| [LIFT](LIFT.md) | 真实全塔加入竖边，补平坦分支。用单层缺陷计数和跨层几何把所有中心类闭迹写成同一原核的稳定子投影，余量小于任意 \(e^{-D\sqrt H}\)。输入为 [原核与预算](../../2026-12-12/physical-rg83/INPUT.md)、[SUFFIX](../../2026-12-13/physical-renorm91/SUFFIX.md)、[MULTI §2](../../2026-12-13/physical-renorm91/MULTI.md) 和 [R86 COMPONENTS](../../2026-12-13/physical-confinement86/COMPONENTS.md) 的确定性修补。 |
| [RATE](RATE.md) | 利用 [PRODUCTS](../physical-gapaudit105/PRODUCTS.md) 和 [RECTANGLE](../physical-gapaudit105/RECTANGLE.md) 的三段尾估计，改读伴随角的空间平均，去掉对数损失。也列出 [EIGHT](../physical-gapaudit105/EIGHT.md) 的替代入口。第 2 节用真实长圆和群平均直接给 (C1)，第 3 节只用幂次时长并增加固定时间的矩阵极限。 |
| [PATH](PATH.md) | 将跨层限制分给相邻两条整段记录，用真实四段圆估计路径算子平方的扰动，给原受限谱与共同投影谱的逐项比较 (P1)。固定 \(uE\le b\) 的小正窗口内可按 [ENERGIES](../physical-segaudit105/ENERGIES.md) 的表示倍数 \(c_\alpha\) 分组，组内 \(uE\) 直径 \(\le e^{-c\sqrt H}\)。 |
| [WINDOW](WINDOW.md) | 对固定的矩阵单位能窗，辨认每个极限能量和表示的组数。通过中心根的群运输重验 [SEGMENTS](../physical-segments105/SEGMENTS.md) 的短圆密度，并给不使用 PATH 的另一种谱矩配对。 |
| [ELECTRIC](ELECTRIC.md) | 真实中心电通量中的零根重数和最低簇重数，分别是 \(\mathcal D,\mathcal C\) 的置换表示重数。\(G=(SU(2)\times Q_8)/\langle(-1,-1)\rangle\) 上为平凡电型 22 个零根，七个非平凡电型各 10 个正根。 |

建议先读 SHELL §1、§4 的标记和相邻对算子，再读 LIFT 和 RATE §§1–2。若只求任意 \(a<1/2\)，可舍去 RATE §1，直接以 SHELL §2–4 和 RATE §3 完成。PATH、WINDOW、ELECTRIC 均是额外结果。小立方空间另有 [HIGH](../physical-gapaudit105/HIGH.md)、[FRAMED](../physical-gapaudit105/FRAMED.md) 的独立分支标架途径，供核查本页上端。

## 误差和优先复核处

1. **指数的来源。** [第 104 轮 FOLD](../physical-bend104/FOLD.md) 和 [BANDS](../physical-segments105/BANDS.md) 不承担平方根指数的逐点相对误差。SHELL 在一个对数幂时长只需 \(o(1)\)，RATE 在 \(O(\log H)\) 段只需固定负幂。更长圆上用原转移的范数及核的逐点非负性。跨层只对真正的有限分支缺陷或密集坏胞收取指数尾，没有要求每个 \(r_0\) 超限事件都极小到该精度。
2. **分支兼容性。** LIFT §§3–5 的复核重点是竖边补法唯一，以及接触同一局部因子的例外边是否都能取同一套点势。只在各层分别证明坏盒不绕行还不够。第 4 节的分块论证避免了假设上下层缺陷独立。时间元要求稳定最近的实际 \(F\) 三元组，若只稳定其分支像会多计。
3. **路径谱。** PATH (P4) 先对转移取一次平方才有函数核。限制后的路径核可以非正规，精确幂迹先给非零谱计数，范数扰动则用未受限核的 resolvent。一般单凭加性近似矩不能得到同样的逐根精度。
4. **计重和窗口。** PATH 给固定 \(uE\) 窗的存在性分组，允许在窗端补齐同一组。WINDOW 在固定矩阵单位窗才辨认各组的极限能量。除 ELECTRIC 的真实中心扇区外，未给原场指定新的守恒荷。这些结果没有给出最优隧穿常数，也没有证明共同放大空间时的质量间隙。

## 复算

从项目根执行

    python3 -B math_tools/handoffs/2026-12-14/physical-shell105/check.py

仅依赖 Python 3 标准库。本地只读，无网络，不写文件。[脚本](check.py) 用 \(D_{10}\times S_3\) 及正规子群 \(C_5\) 作有限群代数对照，其中 \(D_{10}\) 指十元二面体群。它不是原李群的数值模拟。

* 交换三元组 6000，全轨道 1323，分支像 21，商群符号表示的组倍数 1302。逐轨道逐时间元检验稳定子投影计数，并测试四段有根运输。
* 粗细两层的 432 个水平和混合环含 6 个分支缺陷。按局部点势换元保留所有环的共轭类。若不管例外边，一律右删切口，会改错一个环。
* 有理数检查非对称路径转移的两端权、四步闭合、平方差界与近重根的高次幂检验。再枚举 \(Q_8\) 给 (Z1) 的 \(22+7\times10\) 对照。脚本同时检查相对链接和几何指数。

这些计算只核对所列有限等式和反例，不替代渐近概率、谱极限和群修补的纸面证明。

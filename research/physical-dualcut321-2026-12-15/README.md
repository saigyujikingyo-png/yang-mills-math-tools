# 第 321 轮　普通四圆两次换轴与低温费用的单层检验

2026-12-31。对象为四维各向同性基本表示 \(SU(2)\) Wilson 同一原史。取 \(u_n=2^n u_0\) 为单位，\(Z(t)=Z(t,4,8,32)\)。完整 Gauss 迹、原时间键、全中心扇区、真整数、共同四体积减法及指定相不变。先固定有限物理前缀和相容的格点菜单，在原外盒内加细，再沿原历史扩盒，随后才升物理层。每个固定裸格可用正整步版本。由有限格向实表过渡沿用 [#115 第 1 节](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 的条件。

## 最短入口

把 \(A=(1,4,8,32)\) 的时间取为 1，把 \(B=(2,4,8,32)\) 的时间取为 4。每盒用两个独立同参普通圆，保留各自真正对径的两片。两副本交换一个端点前后的亲和度依次记为 \(u,v\)。在本节 \(u\) 是概率量，\(u_n\) 是物理长度。令
\[
 X=1/u=Z(1)^2/Z(2),\quad
 E=X\log\frac{\sqrt{Z(1)Z(32)}}{Z(33/2)},\qquad L=1/u-1/v.
\]
由 [Race R1–R3](math_tools/handoffs/2026-12-15/physical-dualcut321/Race.md) 有
\[
      0\le L\lesssim E(1+E),\qquad E\lesssim L(1+L)^7 .
\]
故普通 S1 的 \(E_n=O(1)\) 等价于 \(v\le u+C u^2\)。充分方向只用两种正热谱与一次方形比较；必要方向用真实平移和 [T9](math_tools/handoffs/2026-12-14/physical-flataudit103/TRIANGLE.md)。[Race R4–7](math_tools/handoffs/2026-12-15/physical-dualcut321/Race.md) 在两方向分别取上证和下证，用预定参数或两份独立估计的乘积合为一次带号读数。尺度很小时绝对误差的目标也须相应缩小。

## 只用同一普通盒的版本

* [Window (1)–(8)](math_tools/handoffs/2026-12-15/physical-dualcut321/Window.md) 在 \(B\) 上沿 2 和 4 各读一次。若根核为 \(A_2,A_4\)，则 \(X=(\operatorname{Tr} A_2)^2\)，\(D=X-X^{3/4}\operatorname{Tr} A_4^{3/2}\) 满足 \(0\le D\lesssim E,\ E\lesssim D(1+D)^{15}\)。只读固定中心窗内的根数还不够，还要控制窗内对数和。
* [Kernel (3)–(16)](math_tools/handoffs/2026-12-15/physical-dualcut321/Kernel.md) 把 \(D\) 接到三重积分、真实列的 Gram 矩阵和行列式积分。列数可取约 \(3X/2\)，用对数次复合后可取最接近 \(X\) 的整数。全零动量版保留原热分母。[Review A–B](math_tools/handoffs/2026-12-15/physical-dualcut321/Review.md) 证明任意给定列空间可只用两张 Gram 矩阵。只收敛每个固定有理缝还可能漏掉随细化移动的整数。
* [Ordinary O1–7](math_tools/handoffs/2026-12-15/physical-dualcut321/Ordinary.md) 与 [Twisted (1)–(3)](math_tools/handoffs/2026-12-15/physical-dualcut321/Twisted.md) 只用 \(B\) 的真平衡根和改接处的原作用。第一条路径在原盒自由更新，第二条固定两张完整切向片更新。两条平均和任意预定正标量给一个非负数，均值上控 \(D\)。每个固定格上所有标量及有限步长的下确界为 \(D(2-D/X)\)。最坏步数仍可达切片体积的指数。未假定已知混合率，有限步未混合时只保上证方向。
* [Race 第 3 节](math_tools/handoffs/2026-12-15/physical-dualcut321/Race.md) 的严格正星形跳链说明只抽长圆、没有原权或额外信息时，整路径样本也可能漏掉短圆热秩。此例只限抽象核。原格路径方案保留真实 Wilson 权。

## 与原目标的关系

这些上端任一在有界间隔的无穷层列成立，配合 [WT1](math_tools/handoffs/2026-12-15/physical-weighted117/README.md) 可得普通 S1 全尾。在 [#115 L1](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 列出的聚点谱、相传递等条件下还要 \(b_n\to0\)。另可在 [#107 (18)](math_tools/handoffs/2026-12-14/physical-propagate107/PREFIX.md) 的完整条件下改查 \(\liminf_N N^{-1}\sum_{n<N}\log(1+L_n)=0\)。本轮没有验证这些量在真场达到阈值，没有排除全零堆积或证明指定相正隙。

单层比较允许四边同比时的无隙有限形状谱。紧致 \(U(1)\) 的对数裸轨迹还可能缺少所需有限热表。三色 Maxwell 纵模 \(2\pi/x\) 在 \(x=Y\) 时 \(YE_{\rm ph}=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则为零。等比盒的界也没有排除带有合适正谱的 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形比较模型。固定 \(Z_c=1/T_c\) 的三维 Ising 临界比较有 \(Z_c/u_n\to0\)，不在本轮形状窗内。细节见 [Window 第 5 节](math_tools/handoffs/2026-12-15/physical-dualcut321/Window.md)。

## 复算

本目录 `OPENBLAS_NUM_THREADS=1 python3 -B check.py`。完整树可加 `--lean` 核 [29 条标量式](math_tools/handoffs/2026-12-15/physical-dualcut321/Audit.lean)。五个脚本分别核对有限模型、列选择、审计改进、原权改接及亲和度判据。星形和幂次的十进制抽查使用 520 位精度，不用于证明极限。没有新增生产链。本轮沿用 [#316](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md) 的当日外部成果筛查，未采用新外部假设。

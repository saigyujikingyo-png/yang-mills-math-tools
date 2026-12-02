# 在 \(12^3\times6\) 的真实 Wilson 构型上读取四个开段核

从 8 条独立的 \(SU(2)\) Wilson 热链中各取两份已存的全格构型，\(\beta=2.299188\)。在每份构型上固定相同端面，用真实热浴平均一格与两格的开段作用，直接形成四时间片的核导数 \(Y\)。在这一粗格上一格就是四片的相邻时距。以全场平均面能作独立参考，四片估计的均值与核微分恒等式相容。未投影的四片涨落很大，空间树弦的单一径向流也未显示出降幅。[四片公式](mixed_paired_kernel_response.md) · [采样前设计](mixed_paired_kernel_bridge_data/design.md) · [八条原链](mixed_paired_cover_probe.md)

每份快照分别冻结全部、偶数与奇数空间切片，使短桥和长桥接受各自的 Wilson 条件更新。三组骨架均从原内场、独立 Haar 内场、单位内场分别启动，预热 128 扫，随后的 384 扫分成四块。每次热浴保留时间链接的 Gauss 积分。快照采用单精度四元数，载入时归一化。逐份快照用中心差分验证 \(\beta V\cdot\nabla S\) 的符号与单位。两种核的端面空间作用在四片比值中逐样本消去，程序只读全部电面及内部空间面。[原始读数、预热和完整工作区间](mixed_paired_kernel_bridge_data/analysis.json) · [开段源码](mixed_paired_kernel_bridge.cpp)

\(V_s=12^3\)，真实短圆上 \(E[Y]=12V_s\langle P\rangle\)。减去常数 \(12V_s(0.60)\) 后，继承原场的读数为 **\(38.00\pm4.75\)**。独立的裸耦合梯短圆末端给 **\(42.52\pm0.54\)**。树弦伸缩对均值的附加量理论值为零，同一批开段给 \(1.70\pm1.30\)。Haar 和单位内场开局的原始 \(Y\) 均值之差为 \(0.49\pm4.72\)。这些标准误以 8 条外链为独立单位。[同体积普通圆的热力学读数](mixed_paired_pressure_ladder_data/analysis.json)

对同一份外构型及同一四片时移，将两种独立内场开局所得读数交乘；均值平方用不同外链之间的乘积。所得原始 \(Y\) 的交叉协方差为 **\(718\pm163\)**，加上径向流后为 **\(745\pm127\)**。两份内读数之差的均方根除以 \(\sqrt2\) 为 28.6 和 28.9。直接按时间前后半重算原始交乘得到 \(775\pm300\) 与 \(643\pm175\)。这些数是有限内链的诊断，未独立认证每对端面的平衡时间。它们也没有控制大格数的梯度响应。仅 6 个时移的均值可共同用于估压力；要估单个半圆支撑的方差，应先在同一时移下交乘，再平均时移。

后续由半群乘法把中间两张片也作精确条件积分。这个投影的方差可直接由普通短圆上两个反射条带的连通关联计算，避免分别估四个大开段作用。进一步达到的谱下限与这批未投影交乘属于不同量。[两端投影及其谱下限](mixed_paired_kernel_midpoint.md) · [真实短圆上测中央力与散度](mixed_paired_transport_probe.md)

~~~bash
g++ -O3 -march=native -std=c++17 scalar/mixed_paired_kernel_bridge.cpp -o /tmp/ym-four-slice-bridge
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_paired_kernel_bridge --generate --workers 7
~~~

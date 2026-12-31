# 第 323 轮　补齐纵向实位移与物理动量的带限

2026-12-31。普通 S1 无界支的条件推导。结论中的峰、大层、固定参数与真整数全取同一原历史。沿用 [#318](math_tools/handoffs/2026-12-15/physical-peaklaw318/Turn.md)、[#319](math_tools/handoffs/2026-12-15/physical-coldgap319/Spectrum.md)、[#320](math_tools/handoffs/2026-12-15/physical-subarc320/Arc.md)、[#322](math_tools/handoffs/2026-12-15/physical-hardzero322/Review.md)。本轮不另设强预紧、连续旋转或实倍正半群。

## 结论

固定足够大的 \(m\)，\(T\) 为下穿峰，\(Y/T=\tau\) 在正紧段。先给定有限几何菜单，按原先后加细与扩盒，取同一张实表，最后才沿大层取列。令 \(a=A(1)\)，\(D=\lim T(a-b)\)。扣原平台以及有限 \(D\) 时的有限支全零根后，余谱按 \(e^{\mu-aY}\) 收费。对每个 \(\epsilon>0\)，其纵整数 \(k\) 的 Fourier 变换在
\[
            Y\,\mathrm{dist}(\theta,\mathbb Z)\ge1+\epsilon
\]
一致趋零。热时改成 \(1+v/T\) 后在每个有界 \(v\) 段仍成立。有限 \(D\) 时不能省去第二笔扣除。新覆盖的是该支上全部实位移，包含偏离小分母有理数很近的移动角。

记 \(P=2\pi k/Y\)。任意随动中心的局部极限在位移变量上带限于 \([-1,1]\)。单位质量密度最多 \(1/(2\pi)\)，关于任意中心的二阶矩至少 \(\pi^2\)。原列的下界能按全部余质量计。若峰上二阶矩有界，沿子列在一段 \(0<\tau<\delta\) 上二阶矩局部一致发散。若没有间隙乘 \(T\) 趋无穷的快根，则至少需要三份普通慢根。总共只有两份普通首簇副本时，第二份的间隙乘 \(T\) 必在 \(\log\log T-O(1)\) 与 \(C\log T\) 之间。

## 核查顺序

1. [Whole W1–7](math_tools/handoffs/2026-12-15/physical-allarc323/Whole.md) 给证明主干。先用 [Grid](math_tools/handoffs/2026-12-15/physical-allarc323/Grid.md) 约掉有理网覆盖区，再为剩余角找三个真整换基。三个端点的普通热迹与保缝迹分别见 [End](math_tools/handoffs/2026-12-15/physical-allarc323/End.md)。这些等式均按实际四体积减法。
2. [Filter](math_tools/handoffs/2026-12-15/physical-allarc323/Filter.md) 从两个半周期角色提取带零区间的正乘子。只在活跃质量上比较相邻算子的幂。两个相邻弦比较同时压住上下端。[Review](math_tools/handoffs/2026-12-15/physical-allarc323/Review.md) 独核交叉谱、符号与可比间距，给两条去前提的反例。
3. [Band](math_tools/handoffs/2026-12-15/physical-allarc323/Band.md) 处理动量迁移和局部极限的失重，另有四阶常数及稳定性。[Tight](math_tools/handoffs/2026-12-15/physical-allarc323/Tight.md) 对物理二阶矩消去一份倍长因子后计根。其辅助模型只检验给定工具的强度，用实权实现整数格，未构造真 Wilson 表。

## 复算与适用范围

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py`。七个独立入口核对取整、三端归一、插缝滤波、非交换三点估计、弦比较、带限取样与快慢根。加 `--lean` 用 Lean 4.32 复编 [Audit.lean](math_tools/handoffs/2026-12-15/physical-allarc323/Audit.lean) 的 30 个标量声明。未机器化全纯转移、取列、真实四维假设或整篇证明。沿用本轮周期内 2026-12-31 的来源检查，未引入新的外部物理结论。未取生产链，未修改封箱资产。

本轮压缩 P1 中峰点二阶矩有界分支。尚未排除额外的全零近零根。所得必要条件不足以推原四维物理质量隙，也未给 P2 单尺度费用上端。紧致 U(1) 与三色 Maxwell 的纵模在 \(x=Y\) 有 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 送 \(x\to\infty\) 却趋零。带限这一步没有赋予非阿贝尔动力学优势，未排 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形行为，也不能把有限盒的三维 Ising 解禁闭点 \(Z_c=1/T_c\) 当作安全盒。三个检验仍须在独立的物理输入上落实。

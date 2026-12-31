# 第 333 轮　低压段内的三向压强和两条长边上的真实热谱

2026-12-31。普通 S1 无界支的条件研究。主结论是 [Fork F1–F5](math_tools/handoffs/2026-12-15/physical-longpair333/Fork.md)。给低压层一个晚端的热秩 \(V\)，向后只查 \(O(\log^2 V\,\log\log V)\) 个二幂层。若无严格初值，其中某一层的三向无限压强 \(p\) 满足 \(Vp^2\ge c>0\)，期间热秩只变了 \(o(V)\)。因此全零动量近零堆积要求在 \(X\to\infty,\ a\to0\) 的子列仍有 \(\liminf Xp^2>0\)。在这些层独立证 \(Xp^2\to0\) 就能切掉该支。未验证这一动力学小量。

## 输入与读法

同一原四维各向同性基本表示 \(SU(2)\) Wilson 历史，采用 [A277.1–7](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[P1](math_tools/handoffs/2026-12-14/physical-windcheck108/PRESSURE.md) 和分篇列明的真实整步、解析谱、标记与换轴输入。先固定每个有限物理前缀、同奇偶整步、分母和误差，按原提取在各外盒内加细再扩盒，取相容实表后才升层。保留真实时间键、完整 Gauss 迹、通量、指定支撑相、整数重数和按实际四体积的共同减法。\(a,b,p\) 以当前长度为单位，分别将一、二、三条边送至无穷，其余为一。只在 Fork 中把 \(V\) 固定为起点热秩。

1. [Actual](math_tools/handoffs/2026-12-15/physical-longpair333/Actual.md) 给高热秩低压端与后续回升，明确回升末端未必高秩。[Rebound](math_tools/handoffs/2026-12-15/physical-longpair333/Rebound.md) 用同一横移缝经过两次缩短，排除小正 \(b\) 平台且 \(p\) 消失的固定形状极限。[独立界](math_tools/handoffs/2026-12-15/physical-longpair333/PlateAudit.md) 与 [Gapseam](math_tools/handoffs/2026-12-15/physical-longpair333/Gapseam.md) 给定量版本。后者用 [N1](math_tools/handoffs/2026-12-15/physical-plateau313/Operator.md) 在相反斜缝取二阶消去。F1 只用其显式有限段估计。
2. [两长边导读](math_tools/handoffs/2026-12-15/physical-longpair333/Guide.md)、[Peak](math_tools/handoffs/2026-12-15/physical-longpair333/Peak.md)、[Sharp](math_tools/handoffs/2026-12-15/physical-longpair333/Sharp.md) 在同一高秩段作联合真实整数余类计数。按 \(b\) 的实际末下穿可取面积 \((\log h)/b\) 给出平方指数的份数。这是高能窗口的下端。
3. [Stratum](math_tools/handoffs/2026-12-15/physical-longpair333/Stratum.md)、[Neighbour](math_tools/handoffs/2026-12-15/physical-longpair333/Neighbour.md)、[Gap](math_tools/handoffs/2026-12-15/physical-longpair333/Gap.md) 和 [Across](math_tools/handoffs/2026-12-15/physical-longpair333/Across.md) 讨论接触所需形状和邻域。更强 \(a-p\) 小的前提见 [Transfer](math_tools/handoffs/2026-12-15/physical-longpair333/Transfer.md)、[Classes](math_tools/handoffs/2026-12-15/physical-longpair333/Classes.md)、[TwoSlope](math_tools/handoffs/2026-12-15/physical-longpair333/TwoSlope.md)、[Rate](math_tools/handoffs/2026-12-15/physical-longpair333/Rate.md)、[Fourier](math_tools/handoffs/2026-12-15/physical-longpair333/Fourier.md)、[Model](math_tools/handoffs/2026-12-15/physical-longpair333/Model.md)。F1 不需要这些额外接触前提。内页题头的三位工作编号标记各独立稿来源，公开引用以本轮路径与式号为准。

## 反向检验

* 固定 \(Y\) 放长 \(x\)，自由 Maxwell 纵模 \(2\pi/x\) 趋零。方盒 \(x=Y\) 则 \(YE=2\pi\)。紧致 \(U(1)\) 还要跟踪零模及通量。没有从两长边高能计数排除任一模型，亦未在它们上证明 S1 和 \(Xp^2\to0\)。
* 四维 Banks–Zaks 和热边界 \(\mathcal N=4\) 的共形尺度可保持无量纲压强正值。这里只排小 \(b\) 与更小 \(p\) 的特定组合，不给出打破共形行为的 Wilson 专用动力学。
* 三维 Ising 型解禁闭临界厚度 \(Z_c=1/T_c\) 要将一边固定。本轮沿相容实表变换整个物理单位，不推出该临界盒的衰减。未推出单尺度 32 或指定相质量间隙。

## 复算与来源

执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。九个确定性入口检验整步换基、热和、截断、分段与常数。最后的 `forkcheck.py` 含 88,082 个有理标量检验。`Audit.lean` 的 28 个声明只核对标量桥，不含谱构造或四维物理证明。无新增生产链。外部筛查沿用 [第 316 轮](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md) 的本日固定来源，本轮没有代入新增外部定理。

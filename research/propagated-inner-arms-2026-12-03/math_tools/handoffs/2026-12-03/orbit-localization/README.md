# 双列响应和角度定位

2026 年 12 月 3 日。[推导](../../../../scalar/shear_orbit_localization.md) · [常数与原四帧表](report.json) · [卡](card.json)。在独立包根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_orbit_localization`，需 Python 3、NumPy 和 SciPy，保留断言。新的概率论证见正文，未作 Lean 形式化。数值表用于观察量级。

核准[工具侧 electric-orbit 固定包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/electric-orbit-2026-12-03) 的 SHA256、30 个清单条目、六个复算入口和 30 条上游 Lean 算术。用其 replay.recover 另在临时目录还原四个首帧，逐一匹配 42 列和完整场散列。小包从 672 组角度系数起算。angles.npy 依次为四帧、七个半宽、24 个起点、磁作用及源、两组三角基系数。附加参数 `--frames DIR` 可从上游 recover 输出重建全部角度系数并逐值核对。原四帧另从原包生成，小包没有重新附带采样器。

半宽 4、8 的轨道方差和得分均复得上游数。长带的零作用自检改用行列式的导数，将应消去的同一乘积配对，再与旧展开式按相对量级逐点核对。积分分别用两个周期网格，核对零均值、分部积分和磁面正交。没有追加链或独立置信区间。

另核准[工具侧 mask-time](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/mask-time-2026-12-03) 的两项输入复算、三份新报告和 27 条上游 Lean 算术。该包测同一一格传播余项的三词成本。本稿不将其训练读数用于真实平滑态或完整桥。48 小时来源快照 3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915。外部对照见正文末段。

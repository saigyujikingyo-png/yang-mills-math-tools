# 两个平移旧层对同一三层磁剪切波的预测差

在 \(4^3/6^3\times288,\ \beta=2.299188\) 的普通 Wilson 热圆上，把已冻结的两时间磁剪切波投到同一三层 \(J\)。两种有限扫描检验都未分辨最弱方向上的正预测差。保留二维 Wilson 层的归一化给出另一条可直接使用的面积估计。下表中 \(N=\|P_Jm\|^2,\ D=\|m\|^2,\ V=\|(P_J-P_A)m\|^2\)。[事前冻结合同](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f120e0534aedc185796dc0d660a568005f344848/research/translated-predictor-2026-12-04/math_tools/handoffs/2026-12-04/translated-predictor/DESIGN.md)

| 结论 | \(4^3\) | \(6^3\) |
|---|---:|---:|
| 异支预测差给整张两时间表的 \(V/N\) 工作下端 | 0 | 0 |
| 真实原条件律的确定性 \(V/N\) 下端，\(N>0\) | \(>2.3950\,10^{-179}\) | \(>5.6327\,10^{-402}\) |
| 沿用上游同源范数事件后的整表 \(V/D\) 工作下端 | \(>7.36\,10^{-186}\) | \(>4.97\,10^{-409}\) |

**预测差。** 保留两处位于 \(J\) 内、彼此不交的旧层。各从同一实际外场做有限条件扫描，用四个独立分支测得两预测之差、校正余项和带符号的全矩阵成本。两盒各 24×16 帧，整链名义联合风险 .05。两条预定抵消波的直接净行均跨零，对偶也未过线。[原投影及误差证明](math_tools/handoffs/2026-12-04/translated-predictor/PREDICT.md) · [读数、区间与原档说明](math_tools/handoffs/2026-12-04/translated-predictor/DATA.md)

**面积估计。** 规范平均消去旧层的悬空边。把层内完整二维 Wilson 律作共同参考，归一化分母用二维环面字符和与单边外场积分共同上控。三个平移在同一 \(J\)，故可对任意时间组合使用同一角度界。两盒 \(V/D\) 只调用上游原工作事件，名义风险 \(<.015264\)。有理截断包括全部 Bessel 余项及表示尾。[解析证明](math_tools/handoffs/2026-12-04/translated-predictor/AREA.md) · [上游原范数估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6175239e0aa2c41edb9a0d3ff207b29a59124eb2/research/local-word-angle-2026-12-04/math_tools/handoffs/2026-12-04/filter35-measure/PROOF.md)

**何时该换试词。** 可逆自旋对照中，同一 \(M\) 的两时间抵消波完全消去单旧层预测，却在三层中有非零范数，\(V/N=1\)。此时无限精度的两处旧层预测差也为零。若优化旧层措施后响应仍小，可直接测只在同时读两层后出现的混合词，且让它与两个旧预测都作有符号交乘。新词需独立选择、验收。[精确对照](math_tools/handoffs/2026-12-04/translated-predictor/exact.py)

固定物理参考步 \(h\) 后，本批 \(a=h\)，时距 \(h,2h\)，空间长分别 \(4h,6h\)。面积估计和数值只在上述有限热圆成立。连续物理时间、指定真空及扩盒后的共同正下端仍开放。[外部文献及方法边界](math_tools/handoffs/2026-12-04/translated-predictor/SOURCES.md)

### 复算

在解压目录使用 Python 3、NumPy、SciPy、SymPy、GCC 和指定的 Lean 工具链。前一命令核全部已存观测及有理预算，冷编译两盒颜色对照并重放每盒首帧。后一命令从零重跑全部 48 条链，以原档逐值相等验收。临时编译文件由程序管理。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/translated-predictor/check.py --lean --fixture --spot
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/translated-predictor/check.py --replay --jobs 8
~~~

13 条 Lean 命题核对标量恒等式和计数。概率条件化、规范群积分、有限圆的几何及统计覆盖条件见正文。[Lean 标量](math_tools/handoffs/2026-12-04/translated-predictor/TranslatedPredictor.lean) · [固定输入散列](math_tools/handoffs/2026-12-04/translated-predictor/inputs.json)

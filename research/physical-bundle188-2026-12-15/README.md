# 第 188 轮　同一平移试验检验条件独立与中心变号

2026-12-18，主控、诺特、EX、狄拉克。沿[第 168 轮定义](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[第 187 轮](math_tools/handoffs/2026-12-15/physical-crossing187/README.md)，保持同一裸历史及指定相。四维基本表示 \(SU(2)\) 纯 Wilson，正边概率 Haar，正面一次。先固定各有限物理层、所需的有限布局、分点、精度，再取足够晚的外盒和足够细的相容格，沿原限序，最后才令普通 S1 的物理层增加。空间 \(u_n(4,8,32)\) 的原 Gauss 热迹取真空归零，沿
\[
 X=K_n(1)^2/K_n(2)\longrightarrow\infty,\qquad
 X(K_n(1)K_n(3)/K_n(2)^2-1)=O(1).
\]
在四边 \(16u_n\) 方圆计周长为一。\(F_d\) 是沿第 \(d\) 向读两张完整片的原号。各先验 \(p_i\) 沿 [NT4](math_tools/handoffs/2026-12-15/physical-transfer188/README.md)。\(a_{ig}\) 按 [SS21](math_tools/handoffs/2026-12-15/physical-sheet186/RATES.md) 用真实电缝变一次号的质量乘调平迹，\(D_g=\sum_{gi\ne i}a_{ig}\)，\(D=\sum_{g\ne0}D_g\)。

## 本轮排掉什么

* [主控 RU1–7](math_tools/handoffs/2026-12-15/physical-bundle188/THIN.md)。沿 \(t\) 取固定有限张窄带，沿空间任意轴以固定正隙分开。给 \(F_t\) 后，各室真联合律到本号边缘积的 TV 若超过任意固定正数，这种号至多常数个。检验可以针对每个号分别择优。窄带可读宽 \(o((\log X)^{-61/48})\) 内全部原边和时间键。若另一轴薄，时间宽度也可固定，须留明列的换向空间。
* [主控 RU8–17](math_tools/handoffs/2026-12-15/physical-bundle188/EXCHANGE.md)。四向都有固定厚度时，两处联合与条件乘积的差记 \(\Delta_i\)。两列四段移位给 \(\|\sum p_i\Delta_i^{\otimes2}\|_{\rm var}\le C/X\)。若正比例号上可检出固定差，则各号自己的最优事件在真实响应表中至少需要 \(\Omega(X)\) 个方向。甚至任意 \(o(X)\) 秩截断后仍剩正平方质量。有限字符表给锐例，限制了只靠固定次数交换的推理。
* [诺特 NT1–41](math_tools/handoffs/2026-12-15/physical-transfer188/README.md)。多批候选与同一真平移网将条件律判错率降为 \(O_\epsilon(1/X)\)，在普通真号间直接控制逐对 TV。局部可区分的中心变号总权至多常数。若 \(D_g\) 无界，几乎全部这种变号权都必须隐藏在条件行距离 \(O((\log D_g)^{-1/12})\) 内。
* [EX FMC1–44](math_tools/handoffs/2026-12-15/physical-conduit188/README.md)。两室条件风险用一次整数最小割判别。完整条件票用 \(O(N\log^2(2N))\) 次，\(N=\lceil4X/h\rceil\)。保平衡的有限更新可给一侧界，真条件重抽费用仍要另付。
* [狄拉克 DFL1–59](math_tools/handoffs/2026-12-15/physical-filter188/README.md)。用真实低谱窗控制相位半圈，保留半磁端点相位。给号作用表的十六份卷积若有持续正错质量，得到相应的 \(Q\) 正下端。另给作用联合带记录的误差和整轴名单判据。

## 核验和边界

主稿复算 19,683 条分数测试、5,760 项响应秩和平方尾、5,601 份四段摆放及 466,452 个字符和项。各支路独立入口如下。Lean 4.32 通过只读依赖核标量，未形式化热核、极限和整个条件推导。没有新生产链。

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in . ../physical-transfer188 ../physical-conduit188 ../physical-filter188
do
  python3 -IB "$d/check.py" --lean || exit 1
done
~~~

RU8 允许高秩暗藏依赖，RU2 依赖真实短时乘积、谱分离及空隙。尚缺无缝厚区与跨尺度的代价。普通 S1 的剩余无界支、四维统一低温上端、单尺度 32 及指定相正隙均未闭合。

紧致 \(U(1)\) 或三色 Maxwell 不能仅由伴随方向数排除，纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(2\pi/Y\)，固定 \(Y\) 令 \(x\to\infty\) 则趋零。交换的代数同样适用于其它模型，原纯 Wilson 的 S1 和强谱输入没有由它在伴随 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形例上得到。固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界布局在 \(u_n\) 倍长时离开本轮的正紧形状。裸格紫外双模和辅助钟的 \(O(\beta^{-1})\) 变化未充作物理质量。

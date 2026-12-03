# 曲墙规范与不同平移墙的共同预测

本轮从 [757b7b76 原稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/757b7b76dc5944b5bcf16704f7b46eea0d41f847/research/propagated-inner-arms-2026-12-03/scalar/shear_exchange_energy.md) 的式 (7) 回到真实时间链接积分，再检查式 (8) 的块长。适用模型是普通四维各向同性纯 SU(2) Wilson 格。

**最影响后续路线的结果是块长。** 取 \(d=h/(4a)\)，\(n=\lceil a^{-\epsilon}\rceil\)，下述两种盒宽均使 \(4dB_{\mathcal W}(P^dz)/(n\|z\|^2)\) 一致趋零。保留原有 \(n\) 作分母时，任何平移墙凸平均都补不回固定正份额。把记忆估计放到更短步数后，应当连证明中为方差配的分母一起改。

| 项目 | 本轮结果 | 下一项需付 |
|---|---|---|
| [对齐、时间键与压力](GAUGE.md) | \(D_0\le40R^2E\)，原积分记忆指数 \(200000R^5\) 可降为 \(770R^5\)，盒宽分母 400000 可改为 1600 | 继承上游大 \(\beta\) 压力，未给生产点起效值 |
| [预测与交替投影](WALLS.md) | \(n_*=\max(24,2+\lceil e^{800R^5}(8\beta m+\log(Md^2))\rceil)\)，旧归一甚至容许 \(o(n/n_*)\) 次换墙仍衰失 | 先固定 \(R\) 研究短步。若 \(R\to\infty\)，用 770 再筛可知 \(n_*\) 也过长 |
| [固定格正号及取向行](WALLS.md) | 覆盖全部中央边时 \(\sum B_j\ge e^{-2\beta N}\operatorname{Var} f\)，三张平移墙有四维奇子空间的双副本估计 | 跨组面费用随体积增长，核查真源方向及局部分块 |
| [两盒与局部单边](AUDIT.md) | 裸磁剪切的方差和分别严格大于 0.000086110686、0.000034019036，整组交换遇到大幅抑制 | 双副本最坏方向不控制方差上端，裸源下界不能移给传播态 |

这里 \(M\) 在记忆步数中指释放的盒数，局部试验中的 \(M\) 是磁剪切，定义见各页。分母无关时精确共同预测只有常数。逼近共同预测仍可能携带低能信息。没有得到各向同性连续正质量间隙。

## 复算

在仓库根或独立发行包根目录运行。快速检查使用 Python 3.11 以上和 NumPy。选项 `--lean` 以 Lean 4.36.0 核查算术，`--fixture` 用复矩阵独立核查面。完整重放另需 g++、C++17、相同浮点环境，只在临时目录生成程序与原链。

~~~sh
p=math_tools/handoffs/2026-12-03/translated-walls
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay --jobs 6
~~~

[工具卡](card.json) · [输入摘要](inputs.sha256) · [有理与数值控制](controls.json) · [逐配对结果](orbits.json) · [局部原作用](local.json)

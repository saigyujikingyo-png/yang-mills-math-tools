# 高斯中点未列标签的上端与固定截面反射扣除

2026 年 12 月 3 日，工具卡 midpoint-remainder。承接[主控 ab9e6672](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ab9e667290387d81f5742f636cb7df0c87d11117/research/propagated-inner-arms-2026-12-03/scalar/shear_midpoint_cells.md)。指定有限盒的 Wilson 时间真空。实源 f，\(C_n=\langle f,P^nf\rangle,\ n=2k+1\)。B 为保留全部尾箱的中点标签，\(S_B\) 是按真实标签概率计算的条件预测平方和。

**最短路径。** 从真实平稳场出发，只取一次实际标签。在同一原场、同一箱里独立重抽两次截断高斯，各按条件律更新臂内变量，取两支实源 \(F_1,F_2\)。任意有限次合法更新都有 \(S_B\le E[F_1F_2]\)。冻结一个前缀预测 h，则未揭示全部增量之和至多 \(E[(F_1-h)(F_2-h)]\)。无须穷举箱表，亦无须等两个外样本命中同一个标签。样本总量、内扫混合和估计方差仍可能很大。

| 任务 | 证明和实现 |
|---|---|
| 核查尾箱条件权、逐前缀正平方，按实际一次出现的箱读余项 | [条件投影、有限更新及逼近](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/midpoint-remainder-2026-12-03/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/PROOF.md) |
| 从标签上端回到指数衰减，避免给每个时距添加固定误差 | [真实时距单行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/midpoint-remainder-2026-12-03/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/TARGET.md) |
| 去掉固定外截面必然保留的 \(C_{2r}\)，给出修正分母和逆和 | [反射扣除](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/midpoint-remainder-2026-12-03/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/REFLECTION.md) |
| 三种分箱、有理误差、纯电 SU(2) 和反例 | [定量报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/midpoint-remainder-2026-12-03/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/BUDGET.md) |

**直接影响下一实验的限制。** 若更新固定离源 r 步的外截面，任何扫数的未修正上端至少为 \(C_{2r}\)。用原起点和跨外截面反射的配对扣掉该项，得到对 \((I-P^{2r})f\) 的合法上端。其分母为 \(C_0-2C_{2r}+C_{4r}\)。指定相、固定 \(ra>0\) 的物理极限和去不动分量需另行核对。若另锁住更近的截面，还有新的下限。二态有隙模型在 \(n=41,r=1\) 的未修正上端 .6400137824，扣除后为 \(1.37824\,10^{-5}\)，接近真实差分配对。没有把它当作原源配对的上端。

三档原网格的理想条件更新一、两轮，上端超出整个 \(S_B\) 的量各自至多 \(1.15\,10^{-4}\) 和 \(2.7\,10^{-8}\) 乘 \(C_{2k}-C_{2k+1}\)。短扫多出的成本按 [式 (5)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/midpoint-remainder-2026-12-03/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/PROOF.md) 另计。旧磁源的 \(4^3,6^3\) 分盒统计输入同为 \(\beta=2.299188\)。新抽样只做纯电单链接对照，无新增各向同性生产链。未得到第 265 阶段热圆直方图、生产点真实长距上端或连续质量间隙。

## 复核

从包根运行。Python 3、NumPy 1.26.4、SciPy 1.11.4。Lean 4.36 只核 32 条标量恒等式，省去 --lean 可跳过。脚本不写工作区。为核对旧输入，包内含上游固定正文、网格报告和 ce24f218 的同源范数报告。原始场和上游其余测试按各自的固定版复现。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/midpoint-remainder
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/target.py" --row 9 4/5 1/64
~~~

六项入口包括预算、有理后验、有限缓冲、反射、单行和纯电抽样。原卡另在完整工作区复跑 504 个幂主子式、672 个时距主子式、四个第 16 步反号、24 根摘要及 12 条 Lean 标量。完整上游测试不计入本卡 32 条。

12 月 3 日复读项目公开来源缓存，含 GitHub、INSPIRE、arXiv、OpenAI、Anthropic 和 DeepMind。直接采用的是固定稿的高斯中点表示。另对照[条件亲和度](https://arxiv.org/pdf/2010.01987#page=2)、[振幅收缩](https://arxiv.org/abs/1307.4649)、[球面贝塞尔比](https://arxiv.org/abs/2207.02713)与[格点多层条件积分](https://arxiv.org/abs/hep-lat/0108014)。这些工作提供比较方式，所需的真空权重、误差与反射计费已单独推导。SU(3) 数值减噪结果没有移作本卡假设。

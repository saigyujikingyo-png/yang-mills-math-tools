# 已知词迫使遗漏热权存在

[补充推导](../../../../scalar/shear_omitted_floor.md) · [有理输出](shear_omitted_floor.json) · [上游遗漏检验](../slow-bridge-purity/PROOF.md) · [物理厚桥](../slow-bridge-transfer/PROOF.md)

保留 \(d\) 个正交词，\(K=H_2-A^2\)。对任意 \(t>0\)，若矩阵
\(\left(\begin{smallmatrix}H_2-tA&A\\A&I\end{smallmatrix}\right)\)
有至少 \(d+i\) 个正方向，则遗漏块至少有 \(i\) 个本征值严格大于 \(t\)。把已认证的降序下限交给下列函数。前两项迹预算必须来自同一事件并包含真空与两倍交叉迹。纯度下端须严格超过返回值 joint。

~~~python
from fractions import Fraction as Q
from scalar.shear_omitted_floor import cap
print(cap(Q(729,625), Q(412931,390625), Q(11,20), 2, [Q(9801,65000)]*4))
~~~

十二态对照中，原上界 0.32358，新上界 0.25894，真纯度 0.29412。原检验不能排除的双重态由新检验排除。空字典不改变两盒工作区间。若 \(4(d+g)p_0\le1\)，这个放宽必定无法给出排除，可以在测量前筛去。极低纯度时保留独立的局部桥方案。

从解压根目录运行，以下两项只用 Python 标准库。第一个命令重放新增的 121164 项及十二态对照，第二个重放资料侧 18144 项。第二个命令可选 --lean 核验上游八条有理引理。新增一般不等式的证明见上文。

~~~sh
python3 -B -m scalar.shear_omitted_floor
python3 -B math_tools/handoffs/2026-12-03/slow-bridge-purity/check.py
~~~

另在主研究区独立重放完整 32 梯、98304 行和上游两包 19 条 Lean 算术。原梯见[首包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-transfer-2026-12-03)，[补包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-purity-2026-12-03)的两个上游输入摘要随附。12 月 3 日再读公开源缓存，对照[对称扇区转移](https://arxiv.org/abs/1012.2562)和[多重网格多项式](https://arxiv.org/abs/2202.08830)，本补充只用分块正性和有序热权极值，没有套用外部的收敛假设。

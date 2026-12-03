# 无偏基本面试词的门槛与有序条件更新

2026 年 12 月 3 日，工具卡 face-response。采用[50ab41f5 修订](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/50ab41f504efc107ef05ef11df9b7ed7fd4af856/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md)。固定时间真空、原 SU(2) 作用和同一物理分母。

* [高斯方向的成本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/face-response-2026-12-03/research/face-response-2026-12-03/math_tools/handoffs/2026-12-03/face-response/PROOF.md)给 \(R/379\le\mathcal Q\le R/D_\beta\)，其中 \(D_\beta>48.12\)。下端需包含修正试词，上端对整个无偏基本面族成立。单付四分之一须 \(R>12.03\)。另给按不同边数和同色占用计费的多色递推。
* [原时距读取](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/face-response-2026-12-03/research/face-response-2026-12-03/math_tools/handoffs/2026-12-03/face-response/MEASURE.md)直接从已验收的 \(\|PM\|^2\) 上端约束同一盒全部 d、所有非零普通及投影波。\(4^3,6^3\) 在 \(\beta=2.299188\) 的工作上端分别为 .000337607、.000302969。独立分列的回溯诊断给出新条件方向最低份额。旧档欠 \(c_5,c_9\)，未称测得真实 \(Pz_2\) 的精确 R。
* [有序条件更新](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/face-response-2026-12-03/research/face-response-2026-12-03/math_tools/handoffs/2026-12-03/face-response/OPERATOR.md)先改变中央变量，再利用固定中心的更新。两臂和一份独立源读数可测同一响应与成本。反序会失去收益。多次更新可把全部有符号交叉通过逆序投影回代。未在生产点新采样。
* [资料侧四组复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/face-response-2026-12-03/research/face-response-2026-12-03/math_tools/handoffs/2026-12-03/face-response/REVIEW.md)含倒数律、接缝梯、后验多列损失及第三热权。两盒的倍圆非恒等标签尚无可靠的平衡下端。

以上各限界只适用于注明的试词和观测律，未取得连续质量间隙。最有价值的下一项是会改变条件均值的阈值或跨片试词。只为原固定均值降低成本，在两盒原统计事件下无法达到目标。

## 复算

从发行包根执行。Python 3、NumPy 1.26.4、SciPy 1.11.4。可选 Lean 4.36，20 条标量算术，未形式化整份场论推导。复算只读原档，无新增生产链。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/face-response
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/gate.py" --lags 1 2 --projected
python3 -B "$p/gate.py" --lags 1 2
~~~

包内包括[确认档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/z2-column-wall-2026-12-03)及[新增列](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/prefix-force-2026-12-03)的计算输入、[原接缝流](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/shear-third-floor-2026-12-03)。三个原包提供其余种子或上游重放。当前包只需核对本卡使用的输入。

# 三向矩形、场依赖刷新和下一矩的锐区间

**结论有两层。** 对同一 \(y=P(Pv-J)\)，三向矩形在旧两词没有响应时仍可提供带符号配对。新 80 条外链读出了它。接着按一对精确反例选择中央试词，在另 72 条外链上检验，二阶合成行仍跨零。下一步最有信息的输入是等时和一步切片的联合 Gram。给定本卡的二十三个精确矩，可以求出正自伴转移这一模型类中 \(W_5\) 的锐区间。

本轮为各向同性 SU(2) Wilson，\(4^3\times224,\ \beta=2.299188,\ h=a\)。仅研究固定盒中的原剪切源，\(J=(M+R)/64\)。两批各有自己的名义 95% 工作事件，各自使用同盒热迹输入，不能拼成同一个 95% 事件。抽样、热化和 Student 近似的误差没有得到严格概率保证。本轮没有得到固定物理距离的统一质量隙。

[原波、归一与分层证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cyclic-transfer-2026-12-03/research/cyclic-transfer-2026-12-03/math_tools/handoffs/2026-12-03/cyclic-transfer/PROOF.md) · [下一矩补全与三种对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cyclic-transfer-2026-12-03/research/cyclic-transfer-2026-12-03/math_tools/handoffs/2026-12-03/cyclic-transfer/COMPLETION.md) · [第一批公开冻结](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/617a31ea654134e3052fad4ffd10f3c69340b6d2) · [第二批公开冻结](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/62ceace8b2a26ab35adc39557eeefdba5298e667)

## 先分离三向矩形的交替分量

\(R_a\) 是共同长方向高二格的矩形差，\(U=\sum_a R_a/3\)，\(A_s=\langle U,P^sU\rangle\)。先在每片上平均三个取向，再做配对。80 条新链各 64 帧，四步块独立条件臂各取八个读数。每条链给一个观测。以下工作端点均向外取整。

| 量 | 均值 | 标准误 | 工作范围 |
|---|---:|---:|---:|
| \(A_0\) | .06811580 | .00014666 | [.06766661, .06856500] |
| \(A_1\) | .00078745 | .00002473 | [.00071408, .00086081] |
| \(b\)，三向响应 | .00321829 | .00013242 | [.00285410, .00358248] |
| \(r\)，匹配墙方向响应 | −.00021293 | .00025679 | [−.00092004, .00049418] |
| \(C\)，场依赖成本 | 10.700066 | .003839 | <10.710528 |
| 相对常率节省的绝对成本 | 6.471172 | .000746 | >6.469051 |
| 时间平方增益，单位 \(10^{-9}\) | 6.92183 | 4.54097 | [−5.93760, 19.78126] |

直接取三列时距二至四的增益区间跨零。利用同一事件的零、一步和谱切线，得到

- \(\langle PU,(I-P)y\rangle < -1.14994\times10^{-7}\)。这个信号来自 \(J\) 的交替分量，原剪切 \(v\) 的三向和仍为零。
- 相对上一轮时间试向量，\(\Delta>2.07111\times10^{-9}\)。若把交替两步半能量也完整结算，\(2.97886\times10^{-9}<\Gamma<2.77016\times10^{-8}\)。四步矩在 \(\Gamma\) 中精确消掉。
- 对同一原波六色平均的场刷新方差，\(D_{\rm sym}(y)>1.85681\times10^{-10}\)，匹配色单独的下端为零。场依赖成本比常率节省超过 37.655%。这里只测得分可见部分，完整双抽样方差未测。原始冻结方式用 \(\Delta+D_{\rm sym}/2\) 给出 \(2.16395\times10^{-9}\) 的下端。若已用 \(\Gamma\)，只能另计双重态损失。
- 冷、热起步的三向响应分别为 .00322014 和 .00321644。二步矩均值分别为 \(5.36045\) 和 \(-2.46009\) 乘 \(10^{-5}\)，所以保留了所有原始带符号列。

## 独立再验中央试词

按第一批及 90 态对照冻结 \(D=3(R-U)-5M,\ w=D/10000,\ H=\langle D,(I-P)D\rangle\)。令 \(B=\langle D,(I-P)y^\circ\rangle\)，其中 \(y^\circ=y+PU/64\)。以下各项在同一原帧上结算。72 条全新链各 64 帧，主目标是
\[
 S+(A_2-A_3)/4096+2B/10000-H/10^8,\qquad S=N_2(J)-W_4/16 .
\]

| 量 | 均值 | 标准误 | 工作区间 |
|---|---:|---:|---:|
| 主目标，单位 \(10^{-6}\) | 3.442263 | 8.314604 | [−17.35637, 24.24089] |
| \(H\) | 1.677433 | .002353 | [1.671197, 1.683670] |
| 中央试词贡献，单位 \(10^{-9}\) | −1.48963 | 24.78475 | [−72.30087, 69.32161] |
| 交替整笔损失，单位 \(10^{-9}\) | 5.06609 | 3.83283 | [−6.35994, 16.49211] |

冷、热起步主目标均值分别为 \(-5.68895,\ 12.57348\) 乘 \(10^{-6}\)。同一方向任意实数倍的最优贡献由已付区间包围为 \([0,1.11047\times10^{-7}]\)。真实双重态的完整损失不受这一上端限制。第一批的切线区间没有并入第二批。

## 用反例选词，再用新数据检验

1. [原 61 态对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2210188017be111b44eb2f74f234b3cc7a57a3b1/research/propagated-inner-arms-2026-12-03/scalar/shear_k2_joint_control.md)的三批重算通过。在原模型每个能级的 Gram 固定时，两档给 \(A_0\) 的容量至多 .000501280 和 .002123042。新下端 .06766661 超出两者。另对旧 192×96 的前十二列做回溯检验，两档容许热修正后的平方距离仍大于 54.35。这两项检验分别报告。
2. 新 90 态严格正可逆对照有实际的轴置换对称性，同时进入原四批十二列工作椭球和三向五列工作椭球。原两投影为零，\(S=\pm1/160000000\)。在两模型上预置中央试词都能把下界推正。第二批独立 Wilson 数据却测到 \(H>1.671197\)，两模型共同的 \(H=.79317126\) 已被排除。
3. 事后用低节点插值构造 99 态对照，补足等时成本，同时精确保留 \(G_{1..3}\) 和全部词源配对。两模型进入第二批全部 23 列的工作椭球和四个单项区间。即使优化中央两词，所得下界仍异号。把 \(M,R-U,PM,P(R-U)\) 四词一起使用，能把两模型的下界都推正。它们只涉及矩相容性，没有拟合 Wilson 条件场响应。
4. 通用函数 complete 给出后一矩的允许闭区间。四词在 99 态对照上的结论已用精确分数核过。在第二批真实数据上，四词固定行回溯均值与标准误为 \((3.67861\pm8.82177)\times10^{-6}\)。真实信号仍未分辨。此行在第二批之后挑选。

## 边界与复算

固定物理 \(h=4a\) 的原普通整墙 \(\kappa=.25\) 两盒上端沿用主控更新的 .000264082 和 .000213779。以[确认档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/z2-column-wall-2026-12-03)及其后订正为准，停用开发档 9106755e。四分之一列、固定匹配色、六色平均和完整物理桥须分别解释。[上一批的独立预算](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/joint-omission-2026-12-03) · [场刷新率的有理证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03) · [主控对时间列外场秩的补证](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/08c1afa179c814cb567a235f13b0d525f4570cb6)

从发行 ZIP 根目录运行。只需 Python、NumPy、SciPy、支持 C++17 的 g++ 和 Lean 4 标准库。两个归档分别保留原帧与独立分层臂。先用独立复矩阵导数核 12,288 条链接，再核第二批 115 个合成切分值和第一批八项原对照。两次全链重放均逐浮点位核对。Lean 检查标量恒等式与常数，算子证明和抽样假设见正文。

~~~sh
sha256sum -c SHA256SUMS
python3 -B -m scalar.shear_cyclic_transfer fixture
python3 -B -m scalar.shear_cyclic_transfer report
python3 -B -m scalar.shear_cyclic_audit
python3 -B -m scalar.shear_k2_joint_control
python3 -B -m scalar.shear_cyclic_control
python3 -B -m scalar.shear_cyclic_pair
python3 -B -m scalar.shear_cyclic_trial fixture
python3 -B -m scalar.shear_cyclic_trial report
python3 -B -m scalar.shear_cyclic_trial_audit
python3 -B -m scalar.shear_cyclic_extension
python3 -B -m scalar.shear_cyclic_completion
python3 -B math_tools/handoffs/2026-12-03/masked-r0-response/pin_bounds.py certify
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/cyclic-transfer/Cyclic.lean
python3 -B -m scalar.shear_cyclic_transfer replay-all --jobs 6
python3 -B -m scalar.shear_cyclic_trial replay-all --jobs 6
~~~

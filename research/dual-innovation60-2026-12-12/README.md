# 第 60 轮　低能谱权对 Wilson 短圆热迹的三维下界

本轮把上轮[热端与斜环的二分](math_tools/handoffs/2026-12-12/strip-tilt59/README.md)改成一个仅含热配分量的条件定理。空间有 \(M\asymp R^3\) 个平移锚点。以前需要对各个低窗源另外假设弱观测后仍有共同的方差份额。本轮在反射配对中读两侧的条件预测差，用两份真实条件二矩对消了这个假设。**没有证明所需的 Wilson 热端上界。**

## 结论和量词

给定[十月构造的输入](math_tools/handoffs/2026-12-12/dual-innovation60/SOURCES.md)，对其中同一群、同一物理周期 \(R\) 的四维普通 Wilson 方环，沿其指定体积抽取，先细化，再放大体积。相的范围是该构造中由支持集给出的真空，沿用[有界词和真空传递](math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)的条件。记 \(T\) 是含 Gauss 投影且按最大特征值归一的转移，\(a\) 是格距，
\[
 {\cal H}(t)=\log\frac{\operatorname{Tr}T^{t/a}}{\operatorname{Tr}T^{R/a}},
 \qquad
 \Gamma=\log\frac{{\cal Z}((R/2,R/2),(R,-R))}
                        {{\cal Z}((R,0),(0,R))}.
\]
右式的两维周期向量只改动一对轴，另两轴仍长 \(R\)，使用同一裸作用的未归一配分函数。不要在另一盒重选裸耦合。

若任一支撑相在 \(0<E<g\) 有谱权，则任取 \(K<\infty\)，存在 \(c,C>0\)，在所有充分大的所选体积和各自充分细的格上都有
\[
 \frac{{\cal H}(t)}{R^3}
 \ge \frac{c\, e^{-gt}}{(1+t)^3}
 \exp\left[-C\sqrt{\frac{(1+t)(1+\Gamma)}R
                   \log\left(2+\frac{R}{1+t}\right)}\right],
 \quad 1\le t\le K\log R .
\]
证明及两种不同极限顺序的推论见 [PRESSURE (P6)–(P8)](math_tools/handoffs/2026-12-12/dual-innovation60/PRESSURE.md)。

* 沿同一无界体积子列，每盒有任意细格同时满足
\(\Gamma=o(R)\) 和 \({\cal H}(t_R)\le R^{\delta+o(1)}\)，其中 \(t_R/\log R\to C_0>0\) 且 \(\delta<3\)，即得所有支撑相 \(\Delta_\xi\ge(3-\delta)/C_0\)。
* 若已能对固定物理 \(t\) 取得 \(\Gamma=O(R/\log R)\) 且 \({\cal H}(t)/R^3\) 的大体积上端为 \(p(t)\)，前式常数与 \(t\) 无关，则 \(\limsup_{t\to\infty}[-\log p(t)]/t>0\) 给出相同大小的质量下界。只需无界 \(t\) 列。
* 斜环的上端可用两个普通轴、不同空间截面的负对数纯度之差支付。若直接知道 \(S(t_R)=\log\operatorname{Tr}T^{t_R/a}\le R^{\delta+o(1)}\) 且 \(\delta<1\)，则自动有斜环条件。

## 核查路线

1. [CROSS](math_tools/handoffs/2026-12-12/dual-innovation60/CROSS.md) 将两臂的条件四点代价放到同一个点态乘积上，以过去可测的真实平移作预测。空间分离后，沿坐标轴和对角面作反射与解析移位。[CROSSNOTE](math_tools/handoffs/2026-12-12/variance60/CROSSNOTE.md) 给出更小的外推费用和完全保总长的格点复制。取整和斜向扭转都保留。
2. [SHIFT](math_tools/handoffs/2026-12-12/dual-innovation60/SHIFT.md) 分开移动靠近源和远离源的两个端片。仅在两种三片律的共同部分交换端点，对小分母只使用格点非负性。[DRIFT](math_tools/handoffs/2026-12-12/innovations60/DRIFT.md) 给出另一部分的 Hellinger 平方和。
3. [LABEL](math_tools/handoffs/2026-12-12/innovations60/LABEL.md) 将条件相对熵与二矩逐项配对。两条链分别望远镜求和，[低窗传递](math_tools/handoffs/2026-12-12/innovations60/README.md)保留同一有界源的真实热反向跃迁。负臂空距固定为一，使热端指数保留 \(g\)。
4. [PRESSURE](math_tools/handoffs/2026-12-12/dual-innovation60/PRESSURE.md) 直接扣已知外片的互信息，允许 \(S(R)\) 沿细格发散。[SHARP](math_tools/handoffs/2026-12-12/dual-innovation60/SHARP.md) 核对自由场指数，给出无隙而热迹次体积的反例及三维有限群的精确整数核对。
5. 并行的[局部自由盒](math_tools/handoffs/2026-12-12/bulk-box60/README.md)将独立群热观测的预测衰失范围扩至 \(N e^{-4ct}\le\beta^{2+\eta}\)、任意固定 \(\eta<2\)，保留原子图大小假设。[终端矩和原电缝](math_tools/handoffs/2026-12-12/variance60/README.md)给仿射观测的逆费用、稀有标签反例及原管宽度限制。这些辅助观测的时间与物理热圆长度不同。

## 复算

从工程根目录执行以下四项，或在离线包中运行顶层复算程序。

~~~sh
export OPENBLAS_NUM_THREADS=1
for folder in dual-innovation60 innovations60 variance60 bulk-box60
do
    python3 -B "math_tools/handoffs/2026-12-12/$folder/check.py"
done
~~~

核验覆盖有理外推、有限群配分的两套实现、热臂和四点矩、正算子取整、多项式矩、原盒小场与局部投影。解析不等式及原构造的极限传递是纸面证明。这里没有把有限模型、计算检查或统计样本作为连续定理的假设。

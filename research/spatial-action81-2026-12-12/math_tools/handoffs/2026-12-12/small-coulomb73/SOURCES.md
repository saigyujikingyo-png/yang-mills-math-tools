# 原始价格、证据边界与精确复算

## 输入

使用 [十月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的[酉表示价格和弦距](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120)、[正边概率 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L184-L200) 和 [Wilson 作用及配分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。两份原文件的 SHA-256 分别为 6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8、8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c。各轴不同周期沿用原局部价格。本轮使用每根电边除 \(z_\beta\) 后的转移。真实酉切片保留同时共轭不变条件，没有对常值方向再除一次体积。

* [ZERO (C1)–(C7)](../small-coulomb72/ZERO.md) 固定根图和零均值规变的 Haar 比，SHA-256 为 a24e67bd8e07b39619c8d19721c2ef1cf5f233b25cfe579e45f988f03689702d。
* [FREEZE (C8)–(C15)](../small-coulomb72/FREEZE.md) 坐标缩放、窄 Gaussian 比较和二次度量，SHA-256 为 d02f4a3fcc3869589defd68f00f9f9030c051ec0e609fc1c3e9d5f8b5dc669fe。[COVARIANT (C16)–(C25)](../small-coulomb72/COVARIANT.md) 给快电项与协变色动量的核验，SHA-256 为 d8d1aa4ec7c9f54be8e11a19dc1c20fdd9825d377e72822feef68d4d22ed3ffe。
* 第 72 轮的 [SERIES](../spatial-shape72/SERIES.md)、[REDUCE](../spatial-shape72/REDUCE.md)、[SECOND](../spatial-shape72/SECOND.md) 给有限阶展开、两级消元与完整二次谱系数。三份文件 SHA-256 依次为 adbbf31fa5f13f0877294226f4d79882048eb1070a204362d7f741f6b2ce211a、6a408b1d6c2e8fd371b20dfd6f99dde188aefb7f759f1bcf3e61532c0b0cfb83、f9ecf78620dbec2d8ef0d47326fd9bfd6a94f915c715b6bbe92cb5243d862c3a。
* 本轮可与 [METRIC (1092)–(1097)](../small-shape73/METRIC.md) 的电项和 [KINETIC (1114)](../small-shape73/KINETIC.md) 的角向算子交叉核对。这两页不作为本文六阶系数的前提。
* 第四阶动能的延伸另用 [MOTION (1100)](../small-shape73/MOTION.md)、[PROJECT (1109)](../small-shape73/PROJECT.md) 及 [KINETIC (1115)–(1116)](../small-shape73/KINETIC.md)。方向排序、任意长宽比渐近式、极限零点及其有理证书由本目录推导。

## 重放与有限结果

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb73/check.py

脚本 SHA-256 为 250fcc2d7dd300493143081ea08027099dfbad5c3b0501bfcbfa68825ae247be。仅 Python 3 标准库，不访问网络，不需外部数据，不写文件。用 -IOB 也会执行所有判断。以下各个等式测试用整数、有理数和根式系数进行，十进制展示不参与通过判断。

1. 取基本 \(SU(2)\)，生成元为虚四元数单位，归一基有 \(c=24,\ t_\rho=9\)。直接作四元数基乘法得到四次矩三种配对的系数 \(9,-3,9\)，给 \(c_z=-3/8\)。枚举原弦价四份有序指数的全部总次数四单项式，和 (E23) 的缩并式比较。
2. 在 \(4^3\) 原空间环面，对每个非零动量取
\(t_p=\sqrt{\ell(\ell+4)}/(\ell+4)\) 及 \(t_p^{-1}=\sqrt{\ell(\ell+4)}/\ell\)。相位是四次单位根。用平方自由整数的平方根作基，逐项在 \(\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)\) 中计算。各根式乘积用公因子提取平方，不用浮点判断。检验 \(P=I-DRD^*\)，\(P,U,U^+\) 散度均为零，\(\operatorname{Tr}P=129\)。用物理坐标的逐边乘积和 (E26) 证明中的 Fourier 卷积独立重算 \({\mathfrak M}(P,P),{\mathfrak M}(U^+,U)\) 的第二项，精确相同。
3. 检验 (E21) 的两种切片体积缩并、(E22) 的 Haar 投影迹和 (E8) 的 Markov 恒等式。结果为 \(r=1517/7680,\ C(P)=924919/5120\)。再按 (E15) 使用实际端点协方差，得 \(C(P-U)\simeq95.052799885374\)，\(\mathfrak M(S_{\bar z},U)\simeq28.090450495785\)，\(\Delta V_e\simeq484.573206377334\)。这也说明不能以无磁行积分代替真实快端点对。
4. (E15) 与 (E20) 的标量完全相同。\(c_F\simeq5244.306427595996\)，精确结果为下表的 \(\sum_n q_n\sqrt n\)。

| \(n\) | \(q_n\) | \(n\) | \(q_n\) |
|---:|---:|---:|---:|
| 1 | 1573037/140 | 2 | −91441/120 |
| 3 | −4983/16 | 5 | −827/15 |
| 6 | −13315/24 | 10 | −7282/75 |
| 15 | −384 | 21 | −8483/525 |
| 30 | −4676/75 | 35 | −576/7 |
| 70 | −1947/875 | 105 | −1522/525 |
| 210 | −3561/350 | | |

5. 由 (E24) 对每轴各作一次对称协方差差分。因 \(C(S)\) 为二次式，步长一的中心差分给出精确导数。合并快中点项后，和 (E29) 的逐频求和结果一致。任取单轴单位颜色方向，三轴结果相同，均为
\[
 \tfrac{193}6+\tfrac32\sqrt2+\tfrac{181}{54}\sqrt3
       -\tfrac{13}9\sqrt6-\tfrac{16}{27}\sqrt{15}
       -\tfrac{272}{875}\sqrt{35}
                    \ \simeq\ 32.42125596590449 .
\]
6. 对 \(n=4,5,7,13\) 的一维环，仅有一个常值方向，快模为空，\(J_2(v)=-n|v|^2/3\) 由 [闭环切片](../small-frame71/SOURCES.md) 得到。将 (E15) 的 \(-c/32\) 改为单方向的 \(-c/96\)，在各个环均精确得到 \(c_F=n^2/2\)。这是独立的低维归一检验。
7. 取一个三维慢方向，\(M_0(x)=(|x|^2I-xx^*)/3\)，\(V_e(x)=5|x|^2/7\)。标准位移每个坐标在 \(0,\pm1,\pm2\) 上分别取 \(1/2,1/6,1/12\) 的逐点概率，足以精确积分至四次。代入脚本中的固定函数值、梯度及 Hessian，(E13) 与散度及反对易形式均给 \(30785/42\)。其中五阶电项和一次平移的交叉为 \(-242/21\)，若漏掉该项会得到不同的结果。

## 方向符号的重放

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb73/shape.py

脚本 SHA-256 为 a3b417edb09df5776beeff3cd2df82a3d3cf7c4a102575ac4dce9b0571e7f151。仅用 Python 3 标准库，所有通过判断均使用有理数，整数平方根只作区间端点。由 [SHAPE §4](SHAPE.md) 的证明，极限零点下端处 \(\Phi_1\) 的下界超过 \(10^{-13}\)，上端处的上界小于 \(-10^{-13}\)。由极限函数的严格单调性得到 (E39)。

这些精确重放检验有限格恒等式与符号。余项、增长率和原谱对应由文稿中的分析证明，未作整体形式化。

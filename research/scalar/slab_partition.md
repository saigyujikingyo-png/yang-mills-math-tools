# 四维 Wilson 平板的 Dirichlet 配分函数比

空间格取三向周期 \(L=6\)，两个时间端面上的全部空间链接固定为单位元，内部空间链接和所有时间链接按归一化 Haar 概率积分。所有时空面的裸 Wilson 系数均为 \(\beta=2.299188\)。测量的量是
\[
 Z_s(\beta)=\int e^{-\beta S_s(U)}\,dU,\qquad
 j(r,n)=\frac{Z_{2r+2n}Z_{2r}}{Z_{2r+n}^2},\qquad
 S_s=\sum_p(1-\operatorname{ReTr} U_p/2).
\]
在这一段 \(s\) 是两个时间端面之间的格点步数。令 \(u=T^r\delta_{\bf1}\)，其中 \(T\) 是正的、含规范投影的 Wilson 转移。\(r\ge1\) 时 \(u\) 已是平方可积向量。\(1/j\) 等于 \(u\) 与 \(T^nu\) 的归一化重叠模平方，故模型精确满足 \(j\ge1\)。在 \(L=6\) 的单个裸耦合上，这个量读取固定端面选出的完整传播方向。连续质量谱还需要增长物理时间和不同格距的数据与估计。[Wilson 正转移](https://doi.org/10.1007/BF01614090) · [固定时端面的 Schrödinger 泛函](https://arxiv.org/abs/hep-lat/9207009)

**主点 \(r=2,n=2\) 的测量为 \(j=3.72\)，点对点 95% 蒙特卡洛区间为 \([1.81,7.65]\)。** 单独使用四倍暖化、三倍测量的独立复测得到 \(3.01\)，区间为 \([1.32,6.85]\)。两批合并后，主点的 \(1-1/j\) 约为 \(0.731\)，对应区间为 \([0.447,0.869]\)。这是 \(T^nu\) 在初始一维方向之外所占的范数平方比例。表中三个几何的联合区间保留了同一配分函数被多次使用产生的相关性。[合并点估计和误差](slab-partition/combined-joint-estimates.csv) · [独立长暖化结果](slab-partition/validation-joint-estimates.csv)

| \(r,n\) | 使用的平板长度 | \(\log j\) 及标准误 | \(j\) 点值 | 点对点 95% | 三项同时 95% |
| --- | --- | ---: | ---: | --- | --- |
| 2, 2 | 4, 6, 8 | \(1.314\pm0.367\) | 3.72 | [1.81, 7.65] | [1.54, 8.98] |
| 2, 4 | 4, 8, 12 | \(3.596\pm0.563\) | 36.46 | [12.06, 110.23] | [9.43, 140.98] |
| 4, 2 | 8, 10, 12 | \(-1.576\pm0.885\) | 0.207 | [0.036, 1.179] | [0.025, 1.737] |

最后一行是未经约束的抽样估计，低于精确下界 \(j\ge1\)，该几何还无法分辨。\(s=10,12\) 保留了首批的较短热化设置，后二行也共享 \(Z_{12}\)。上表顺序的三个 \(\log j\) 的估计协方差为
\[
 \begin{pmatrix}
 0.13466&-0.04337&0.02903\\
 -0.04337&0.31740&0.12850\\
 0.02903&0.12850&0.78404
 \end{pmatrix}.
\]
用八个整轮重复删一的标准误依次为 \(0.295,0.694,0.659\)，八组的偶然跨长度协变会影响这些数。表中的误差使用实际分窗独立设计及同窗的两条相邻桥。[完整精度的协方差](slab-partition/combined-joint-covariance.csv) · [各窗口的方差贡献](slab-partition/combined-joint-windows.csv)

## 计数与 Haar 基准

每个时间步有 \(3L^3\) 个电面，每个空间切片有 \(3L^3\) 个磁面，总面数是 \((6s+3)L^3\)。两个端面的 \(6L^3\) 个纯空间面缺额恒为零，故活跃面数为 \(N_s=(6s-3)L^3\)。动态链接有 \(sL^3\) 条时间边和 \(3(s-1)L^3\) 条空间边。原采样器将每面实迹从 1 中减去后作和，热浴条件密度正比于 \(\exp(\beta U_e\cdot H_e)\)，与此处作用符号一致。端面磁权分半或整计均给单位因子。将 \(Z_s\) 乘上任何 \(A(\beta) B(\beta)^s\)，作用的面数常数、每步时间卷积归一及两端共同的常数都在 \(j\) 中抵消。[原始热浴与平板几何](../slabs/heatbath.cpp) · [十月公开 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33)

归一 Haar 给 \(Z_s(0)=1\)。在所有测量的 \(s=4,6,8,10,12\) 上，一个活跃面 holonomy 在 \(\beta=0\) 时服从 Haar。两个不同活跃面的乘积总有一条只出现一次的动态边，故两面实迹协方差为零。单位四元数的任一分量均方为 \(1/4\)，因此 \(\mathbb E_0 S_s=N_s,\ \operatorname{Var}_0 S_s=N_s/4\)。每批的零耦合原始样本均保留在文件中。

## 有限差分配分比与不确定性

各窗口为 \(\beta_k=k(2.299188)/96\)，\(0\le k\le96\)。每个长度、耦合窗和热浴重复单独播种、独立初始化。令 \(\delta_k=\beta_{k+1}-\beta_k\)，\(x_k=-\log[Z_s(\beta_{k+1})/Z_s(\beta_k)]\)，\(\sigma(u)=(1+e^{-u})^{-1}\)。用样本解 Bennett 两窗方程
\[
 \big\langle\sigma(x_k-\delta_k S)\big\rangle_{\beta_k}
 =\big\langle\sigma(\delta_k S-x_k)\big\rangle_{\beta_{k+1}},
 \qquad \log Z_s(\beta)=-\sum_{k=0}^{95}x_k.
\]
将相邻平衡密度的确切比值代入即得这个等式，对任意窗宽成立。每个估计只需要同一作用 \(S\)，没有对 \(\int\mathbb E S\,d\beta\) 做数值求积。表中重叠定义为方程左右两均值之和，完全相同的分布对应 1。另以两端分别计算 \(\log\langle e^{-\delta S}\rangle_{\beta_k}\) 和 \(-\log\langle e^{\delta S}\rangle_{\beta_{k+1}}\)，并用二倍和三倍窗宽重算。对能量 \(0,1\) 等权且 \(\delta=\log2\) 的精确计数样本，两方向和 Bennett 解均重现 \(\log(3/4)\)。[Bennett 原文](https://doi.org/10.1016/0021-9991(76)90078-4)

每一批有八个独立重复，四次从全单位场开始，四次从动态链接独立 Haar 场开始。每扫完整个平板一次便读取 \(S_s\)。初测在每窗暖化 96 次后保留 384 次扫描。主点独立复测在每窗暖化 384 次，随后保留 1152 次扫描，并更换整套随机种子。\(s=10,12\) 的扩展只使用初测方案。原始文件的 \(\texttt{action}[i,k,t]\) 是一个长度、第 \(k\) 个耦合窗、第 \(t\) 个保留扫描的双精度作用，新旧主批的 \(i\) 依次对应 \(s=4,6,8\)。文件也含耦合值、各窗口的 64 位种子、起点类型及暖化长度。

误差分析在每个 \((s,\beta_k)\) 窗口整条删去一个独立热浴时序，同时重解此窗口左右两条桥，构造八个 jackknife 伪值。这保留了同一窗口对两条桥的相关性及扫次自相关。对独立的窗口与平板长度相加方差。按 \(s=(4,6,8,10,12)\) 排序，三个对数比的系数行读取 \((1,-2,1,0,0)\)、\((1,0,-2,0,1)\)、\((0,0,1,-2,1)\)。若 \(C\) 为此矩阵，各 \(\log Z_s\) 的方差为 \(v_s\)，则三量的协方差为 \(C\,\mathrm{diag}(v_s)C^\top\)。给单一量的双侧 95% 区间使用独立窗口的 Welch–Satterthwaite 自由度，同时区间对三次比较作 Bonferroni 调整。另以每次删掉所有窗口同编号的重复，得到整轮 jackknife 误差，并在每批内定量比较冷热起点、前后半和保留步距。这些是基于平衡抽样的蒙特卡洛误差估计，剩余热化偏差要靠独立长暖化对照检验。[分窗删链及联合协方差代码](slab_partition_joint.py) · [按整轮、窗口和历程重算](slab_partition_analysis.py)

## 主点的独立复测与误差检查

下表除最后一列外均为 \(\log j(2,2)\)。首次冷热分组的差接近其标准误的 2.4 倍，启动了更长的独立复测。新批的冷热差改变符号，且其绝对值约为一个标准误。两次独立中心估计之差为 \(-0.844\)，按两批的分窗误差合成为 \(0.849\)。初测单独只用于比较。两批的前后半差仍有较大误差。[首次逐链数据](slab-partition/primary-chains.csv) · [复测逐链数据](slab-partition/validation-chains.csv) · [合并逐链数据](slab-partition/combined-chains.csv)

| 批次 | 汇总及分窗标准误 | 冷起始 / 热起始 | 后半减前半及配对标准误 | 热减冷及标准误 | 逐格观测总数 |
| --- | --- | --- | --- | --- | ---: |
| 首次 | \(1.946\pm0.739\) | \(3.174/0.723\) | \(2.875-1.019=1.856\pm1.911\) | \(-2.451\pm1.021\) | 893,952 |
| 独立复测 | \(1.103\pm0.419\) | \(0.788/1.421\) | \(1.709-0.495=1.213\pm1.057\) | \(0.632\pm0.629\) | 2,681,856 |
| 两批合并 | \(1.314\pm0.367\) | \(1.384/1.245\) | 两批时序独立 | \(-0.140\pm0.634\) | 3,575,808 |

主点合并后，每隔两扫或四扫保留一次，得到 \(1.194,1.108\)。两者相对逐扫估计的配对标准误分别为 \(0.123,0.425\)。使用二倍和三倍耦合窗宽，分别得到 \(0.616,1.707\)，相对细窗的差为 \(-0.698\pm0.548,\ 0.393\pm0.612\)。仅用单向指数重加权，正向与逆向分别得到 \(1.705,0.828\)。长暖化新批三个长度的最小相邻 Bennett 重叠均值为 \(0.793,0.717,0.650\)。整个首次五长度的最小值为 \(0.520\)，三倍宽窗口在 \(s=12\) 时最小值降至 \(0.014\)。因此正式估计采用原先的 96 个窄间隔。[复测设置差异的逐项标准误](slab-partition/validation-comparisons.csv) · [合并配对比较](slab-partition/combined-comparisons.csv) · [首批五种长度的全部对照](slab-partition/initial-all-checks.csv)

独立复测各长度、窗口与链的作用自相关长度，用成对正项截断估算，按整扫计，独立样本取 1。\(s=4,6,8\) 的中位数为 \(1.45,1.45,1.42\)，最大值为 \(34.34,24.94,22.82\)。零耦合三种长度的测量均值为 \(4535.84,7127.77,9719.12\)，精确值为 \(4536,7128,9720\)。方差测量为 \(1140.10,1839.04,2372.94\)，Haar 预测依次为 \(1134,1782,2430\)。合并后的未校正 Bennett 对数配分函数为 \((-7290.20046,-11558.08475,-15824.65477,-20089.29537,-24355.51228)\)。报告的比值还作了删链有限样本偏差修正，主点的 \(\log j\) 因此从 \(1.314253\) 调整为 \(1.314085\)。[各耦合的热化诊断和重叠](slab-partition/validation-windows.csv) · [Haar 窗和两种扩展长度](slab-partition/initial-all-windows.csv)

## 复算

下列命令在新目录中生成同一组种子、耦合和扫描历史。每一批最多占用八个采样进程。原始模型的作用、Haar、热浴和几何所有数值代码都从原文件编译，新入口只负责参数、逐扫作用记录和输入检验。标准输出的二进制作用由 Python 封装为带元数据的压缩 NumPy 数组。[独立 C++ 入口](slab_partition.cpp) · [抽样程序](slab_partition_sample.py)

~~~bash
g++ -std=c++20 -O3 -march=native -DNDEBUG scalar/slab_partition.cpp -o /tmp/ym-slab-partition-20261128
export OPENBLAS_NUM_THREADS=1
python3 -B -m scalar.slab_partition_sample /tmp/ym-slab-partition-20261128 --output /tmp/ym-partition-rerun
python3 -B -m scalar.slab_partition_sample /tmp/ym-slab-partition-20261128 --output /tmp/ym-partition-rerun --tag extension --lengths 10 12
python3 -B -m scalar.slab_partition_sample /tmp/ym-slab-partition-20261128 --output /tmp/ym-partition-rerun --tag validation --seed 202611291 --warmup 384 --samples 1152
~~~

使用已经保存的原始数据可以直接复算统计表。

共保留 24 个原始归档、4,171,776 个作用读数，暖化共 1,266,432 个整扫。归档内的浮点数组带字节序信息。采样时原热浴文件的 SHA-256 为 \(\texttt{2bd107e1769b5b9434ad00d21ae7d99fe4703176aee5df85c2bbd5b5e01844ed}\)，独立入口为 \(\texttt{a32c5a02b9b64c902f4cc36eab36d022f69d887837a164783be0789f1c029f5a}\)。[原始数据目录](slab-partition/) · [24 个原始文件的校验清单](slab-partition/raw.sha256)

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 -B -m scalar.slab_partition_analysis
python3 -B -m scalar.slab_partition_analysis --tag validation --prefix validation
python3 -B -m scalar.slab_partition_analysis --second-tag validation --prefix combined
python3 -B -m scalar.slab_partition_analysis --extra-tag extension --prefix initial-all
python3 -B -m scalar.slab_partition_joint --phase initial
python3 -B -m scalar.slab_partition_joint --phase validation
python3 -B -m scalar.slab_partition_joint --phase combined
~~~

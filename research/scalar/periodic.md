# 阶段十六　全周期四维 Wilson 格点的正时间测量

在各向同性纯 \(SU(2)\) Wilson 作用下，对全部时空链接做热浴更新。在每一时间切片测两个空间立方标量。第一项 \(O_r\) 是 \(3L^3\) 个空间小方格的 \(\operatorname{Tr}U_p/2\) 的均值。第二项 \(O_s\) 先把该切片的空间链接同时做两轮 APE 平滑，再取同一个平均。每轮旧链接和四条空间绕行路径的均值各占一半，按四元数长度归一化。此操作只使用同一切片。主检验预先选为 \(6^3\times16,\ \beta=2.6\) 下 \(O_s\) 的 \(D_2/D_1\)，其中 \(D_n=C(n)-C(n+1)\)，\(C\) 为同一探针的周期时间两点函数。

## 原始观测和单步对照

对每个构型平均全部时间原点，直接计算先作差的乘积。可从第一因子减去这个构型的时间均值，因对第二因子的时间差求和严格为零。对不同探针 \(i,j\) 取实对称部分。第一次测量用每组八条独立链，冷热起点各半，预热 1024 个全格 sweep，随后每链 32 批、每批 96 个 sweep，每四个 sweep 测一次。误差以整条独立链为单位，差值用 Student 区间，比值对同一链内的分子分母保留协方差，用 Fieller 区间。下表区间为各项单独的名义 95% 抽样区间。时间、空间大小与 \(\beta\) 的比较属于有限格点诊断。

| \(L^3\times T\) | \(\beta\) | 两轮平滑的 \(D_2/D_1\) 初测 | 95% 区间 |
|---|---:|---:|---:|
| \(4^3\times16\) | 2.4 | 0.273 | [0.178, 0.385] |
| \(4^3\times16\) | 2.6 | 0.177 | [0.058, 0.298] |
| \(4^3\times24\) | 2.6 | 0.203 | [0.113, 0.316] |
| \(6^3\times16\) | 2.6 | 0.293 | [0.218, 0.367] |

在主格点用全新种子独立复测，12 条链各预热 2048 个 sweep，随后 48 批、每批 192 个 sweep，每两个 sweep 测一次。得到 \(D_2/D_1=0.193\)，95% 区间为 \([0.149,0.237]\)。有符号对比量 \(L^3(D_1/2-D_2)\) 在初测和复测分别为 \(8.67\times10^{-5}\)、\(1.30\times10^{-4}\)，相应区间均高于零。第二个比值 \(D_3/D_2\) 初测为 \(-0.221\)，区间 \([-0.470,0.078]\)，复测为 \(0.186\)，区间 \([0.011,0.442]\)。区间保留原始抽样的不确定度，未裁剪到物理允许范围。复测时 \(O_s\) 的 \(D_1,D_2\) 分链诊断 split-\(\widehat R\) 分别为 0.997、1.036。初测和复测的中心值有明显散布，后续时间的信号更弱。[初测整批数据](periodic/chains.csv) · [初测汇总](periodic/summary.csv) · [独立长链数据](periodic/replication/chains.csv) · [独立长链汇总](periodic/replication/summary.csv)

实现保留了先前固定时间端面的采样入口，公开 C 代码提供归一化空间小方格的惯例对照。编译时的自检逐边比较完整 Wilson 作用与热浴所用的条件作用，对一组随机逐点规范变换前后比较两种标量。另在 \(\beta=0\) 校验 \(D_0^{rr}=1/(12L^3)\)，\(D_n=0\) 对 \(1\le n<T-1\) 成立。后式源于不同时间切片的独立性。文献中的胶球谱学已广泛采用空间平滑提高与低能态的重叠。[Wilson 热浴与测量实现](../slabs/heatbath.cpp) · [Bonati 的空间小方格](https://github.com/claudio-bonati/yang-mills/blob/c402df8d7f2909a60d9cdde948fdaabcefd76fb8/lib/gauge_conf_meas.c#L21) · [Lucini、Teper、Wenger 的算子平滑比较](https://arxiv.org/abs/hep-lat/0404008) · [Chu 等的四维纯 \(SU(2)\) 标量格点研究](https://arxiv.org/abs/2402.03959)

## 有限周期时间本身就产生缩小因子

对任意实标量，有限空间格点的正转移核给周期迹表示。将本征能 \(E_a<E_b\) 的正反跃迁配对，令 \(x=e^{-(E_b-E_a)}\in(0,1)\)，得到非负权的谱和
\[
 C(n)=C_{\rm const}+\int(x^n+x^{T-n})\,d\nu_T(x).
\]
故 \(D_n=\int(1-x)(x^n-x^{T-n-1})\,d\nu_T(x)\)。所有探针组合均成立，允许实对称的关联矩阵。当 \(n+1<(T-1)/2\) 时，
\[
 0\preccurlyeq D_{n+1}\preccurlyeq\frac{T-2n-3}{T-2n-1}D_n .
\]
证明可对每个 \(\omega=-\log x>0\) 单独做，逐频率比值是
\(\sinh((h-1)\omega)/\sinh(h\omega)\)，\(h=(T-1)/2-n>1\)。由 \(\sinh(y)/y\) 单调递增得上界。即使允许任意小的跃迁频率，只要 \(T=16,n=1\)，精确比值也至多为 \(11/13\)。固定时间间隔取 \(T\to\infty\) 时该几何上界趋于一。有限周期时间还含激发态之间的能量差。这些原因都需要在把抽样收缩与真空谱相联系时处理。

**阶段判断。** 在真四维各向同性模型中，最早的正时间差分已有可重复测量的信号。两组独立数据都分辨出 \(D_2<D_1/2\)，一条更长时间序列上的共同收缩和具有物理单位的常数仍待建立。[下一阶段](conditional.md) 在未改变 Wilson 测度的前提下，冻结相隔四层的空间切面，对中间全部动态链接重复条件采样，独立复核后续时间。

~~~bash
c++ -std=c++17 -O3 -DNDEBUG slabs/heatbath.cpp -o /tmp/wilson-positive-time
/tmp/wilson-positive-time --self-test
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.periodic_sample /tmp/wilson-positive-time
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.periodic_sample /tmp/wilson-positive-time --primary-only --out scalar/periodic/replication --seed 20261129 --workers 6 --replicates 12 --burn 2048 --blocks 48 --batch 192 --stride 2
~~~

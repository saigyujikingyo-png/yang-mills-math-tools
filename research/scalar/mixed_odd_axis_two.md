# 五格四维 Wilson 盒的两格轴向扭移配分

在 \(5^4\) 周期格上取纯 \(SU(2)\) 基本表示、各向同性 Wilson 作用和 \(\beta=2.299188\)。普通缝把末时片的 \(x\) 接至零时片的 \(x\)，轴移缝接至 \(x+2e_1\)。所测量

\[
 R_{20}=\frac{Z(2e_1)}{Z(0)}
 =\frac{\operatorname{Tr}(T^5U_1^2)}{\operatorname{Tr}T^5}
 =\mathbb E_{\mathrm{th}}\cos(2p_1),\qquad p_1\in(2\pi/5)\mathbb Z\pmod {2\pi}.
\]

\(T\) 为规范不变空间上的正转移。扭移缝的正 Wilson 积分给 \(R_{20}>0\)，平移的幺正性给 \(R_{20}\le1\)。\(R_{20}\) 读取总动量分布。若另有独立的 \(R_{10}=\mathbb E\cos p_1\)，五阶平移群角色正交给出 \(\Pr_{\rm th}(p_1=0)=(1+2R_{10}+2R_{20})/5\)。此式针对单一动量分量。把它用于多分量联合推断时，应保留各输入的误差。[Giusti 与 Meyer，式 (3)–(6)](https://arxiv.org/pdf/1011.2727#page=2) · [Lüscher 的格点正转移构造](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [普通周期 Wilson 概率 Haar、归一配分与规范不变性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L25-L77)

两批 12 条独立梯给出 **\(R_{20}=1.00511\pm0.01678\)**，误差为比值的线性化工作标准误。原始双侧 95% 区间为 \([0.96884,1.04272]\)。与精确谱范围相交，得到 \(0\le1-R_{20}\le0.03116\) 的相应有限盒工作区间。这次精度尚未分辨正的配分亏量。供联合动量分析使用的独立坐标为 \(\log R_{20}=0.00509239740545\)，工作方差 \(0.000278696192567\)，自由度 11。裸耦合、时空边长和移位均固定，这一读数没有提供连续极限中的质量尺度。[全统计与种子核对](mixed_odd_axis_two_data/results.json)

| 独立批 | \(\log R_{20}\) 与工作标准误 | 比值点估 | 比值双侧 95% 工作区间 |
|---|---:|---:|---:|
| A | \(0.00285\pm0.02883\) | 1.00286 | [0.93123, 1.07999] |
| B | \(0.00732\pm0.02484\) | 1.00734 | [0.94503, 1.07377] |
| A、B 合并 | \(0.00509\pm0.01669\) | 1.00511 | [0.96884, 1.04272] |

批间对数差为 \(0.00446\pm0.03805\)，双侧 Welch \(p=0.909\)。后半减前半的逐梯配对差在 A 为 \(0.08131\pm0.04006\)（\(p=0.098\)），在 B 为 \(0.01705\pm0.05064\)（\(p=0.750\)），合并为 \(0.04918\pm0.03227\)（\(p=0.156\)）。两个点估同向，因此半段检查仍容许较小时间漂移。冷热起点的组间检查在 A、B 的 \(p\) 分别为 0.818、0.790。事前约定的告警条件均未触发。[A 批原始同步行](mixed_odd_axis_two_data/a) · [B 批原始同步行](mixed_odd_axis_two_data/b) · [独立批检验](mixed_odd_axis_two_data/results.json)

合并后相邻窗重叠为 0.34413–0.37621，交换率为 0.35654–0.42430，中位数 0.40027。每梯共记录 498–545 次完整端点往返，每个副本标签至少记录 22 次。主估计减隔窗 BAR 为 \(0.01259\pm0.01614\)，其最小隔窗重叠 0.14369。整梯 jackknife 标准误为 0.01597，512 轮与 1024 轮块的标准误分别为 0.01669、0.01668。另由既有 \(\texttt{path_summary}\) 入口逐份重读 12 个压缩文件，点估与工作标准误相同。补充检查中，普通端点的基本面半迹均值为 \(0.6048882\pm0.0000422\)，两格端点为 \(0.6048400\pm0.0000420\)。新旧两条独立普通端点的均值差为 \(-0.0001377\pm0.0001112\)（\(p=0.246\)）。旧 A/B 两路全部 16 个原始头的种子均通过不重合检查。[诊断、逐梯 SHA-256 和原始路径](mixed_odd_axis_two_data/results.json) · [既有独立普通端点](mixed_volume_partition_data/combined.json)

## 五格端点和反向缝

令 \(H_x\) 为末时片至零片的时间边，\(U_j(x)\) 为零片空间边。把原积分的末片时间边改作

\[
 H_x^\pm=H_x D_x^\pm,\quad
 D_x^+=U_1(x)U_1(x+e_1),\qquad
 D_x^-=U_1(x-e_1)^\dagger U_1(x-2e_1)^\dagger .
\]

在固定空间边下，每一条时间边上的右平移保持 Haar。若 \(H_x\mapsto g_{4,x}H_xg_{0,x}^{-1}\)，两种 \(D_x^\pm\) 均取得正确的末点规范矩阵，\(H_x^\pm\mapsto g_{4,x}H_x^\pm g_{0,x\pm2e_1}^{-1}\)。顺轴向的时间面经相邻边相消恢复原式。横向 \(j=2,3\) 各有 \(125\) 个过缝面，它们在原坐标写成八边闭圈。每端仍有 \(6\cdot5^4=3750\) 个四边基本面、\(4\cdot5^4=2500\) 个独立正向链接。两端在共同坐标下对半迹之和 \(S_0,S_2\) 作仿射插值，密度为 \(\exp[\beta((1-\lambda)S_0+\lambda S_2)]\)。与 \(1-\operatorname{Tr}U_p/2\) 约定相差的常数在比值中相消。[原正路径采样器](mixed_wilson_measure.cpp)

在五格圆上 \(+2\) 与 \(-2\) 分属两个格点。反射 \(r(t,x_1,x_2,x_3)=(t,-x_1,x_2,x_3)\) 与两种胶合相容。反射场在方向 1 上取 \((rU)_1(x)=U_1(rx-e_1)^\dagger\)，其余方向取 \((rU)_j(x)=U_j(rx)\)。每个面按共轭或反向一一对应，乘积 Haar 保持，故 \(Z(-2e_1)=Z(2e_1)\)。对调 BAR 梯的首尾则给 \(-\log R_{20}\)。前者是空间反射，后者是同一路径的逆向估计。

源程序在实际 \(5^4\), branch 0、distance 2 上独立重建两个四边端点，验证中间作用和每条链接的热浴场。另一个四元数实现用六个随机全格场逐构型验证普通／正移／负移四边作用、正负扭移上的任意顶点规范变换、以及胶合与反射可交换。最大作用差 \(9.95\times10^{-14}\)，重新规范变换与先胶合的最大单链接分量差 \(7.78\times10^{-16}\)。[程序](mixed_odd_axis_two.py) · [独立几何核验](mixed_odd_axis_two_data/geometry.json)

## 正路径、统计和复算

小试取 17 个均匀参数窗，两条独立冷热梯的合档最小相邻 Bennett 重叠为 0.34270，交换率中位数为 0.41016。按事前门槛选 17 窗。两批正式数据各有三冷三热、共六梯，每梯保留预热后 32768 轮，每四轮记录一次。A、B 预热分别为 8192 和 16384 轮。12 梯都使用独立新种子，与此前的一格轴移、面对角移样本分开。小试仅确定窗数。[预登记及种子](mixed_odd_axis_two_data/design.md) · [小试](mixed_odd_axis_two_data/pilot.json)

记 \(d=\beta(S_2-S_0)\)，相邻窗距为 \(1/16\)。对第 \(j\) 段解 \(\langle\sigma(d/16-f_j)\rangle_j=\langle\sigma(f_j-d/16)\rangle_{j+1}\)，其中 \(\sigma(x)=(1+e^{-x})^{-1}\)。主估计 \(\log R_{20}=\sum_{j=0}^{15} f_j\)。每梯保留一整行同步分数以计算各 \(f_j\) 的相关性。工作标准误取整梯 jackknife 与 16 至 2048 轮分块影响函数标准误的最大者。区间在对数量上使用两侧 Student 系数，再取指数。单批自由度为 5，合并为 11。其覆盖率取决于采样进入平衡和链级统计近似。[Bennett 原估计](https://research.ibm.com/publications/efficient-estimation-of-free-energy-differences-from-monte-carlo-data) · [既有 BAR 和重叠函数](mixed_wilson_measure.py) · [既有整梯及分块统计](mixed_volume_partition.py)

复核现有数据可从项目根目录运行

~~~bash
python3 -B scalar/mixed_odd_axis_two.py geometry
python3 -B scalar/mixed_odd_axis_two.py analyze
~~~

在尚无本次原始档案的干净副本中，生成同种子原始行的顺序为

~~~bash
python3 -B scalar/mixed_odd_axis_two.py build
python3 -B scalar/mixed_odd_axis_two.py sample pilot --workers 2
python3 -B scalar/mixed_odd_axis_two.py pilot
python3 -B scalar/mixed_odd_axis_two.py sample a b --workers 6
python3 -B scalar/mixed_odd_axis_two.py geometry
python3 -B scalar/mixed_odd_axis_two.py analyze
~~~

本次使用 g++ 13.3.0、标准 C++17 与本机优化编译。构建器在临时副本添加五格自检入口，共用采样的更新及输出函数沿用原件。同一平台、编译环境和标准库可核对压缩原始行的 SHA-256。程序拒绝覆盖已有正式原始档案。

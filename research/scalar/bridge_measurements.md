# 固定两端以后，中心方环还保留多少涨落？

在全动态的四维纯 \(SU(2)\) Wilson 格上，取物理长度 \(\ell=1/(2T_c)\)，冻结间距 \(2d\) 的空间切片，取 \(d=\ell,2\ell\)。用十六条独立链复测后，六种几何都在名义联合 95% 的检验中支持 \(B_8\succeq S/4\)。这里 \(B_8\) 为共享初始构型、各做八次条件更新的双副本半平方差，\(S\) 为三个等时标量围绕独立先导中心的二阶矩。这一结果约束了指定的三个探针及其全部实线性组合在**有限周期盒**里的涨落。它没有给出无限时间真空的质量数值。[物理标尺与三个算符](matched.md) · [双边条件方差的谱判据](infrared_identity.md)

## 有限更新次数给出下界

记 \(Y\) 为所有冻结切片，\(X\) 为周期 Wilson 平衡构型。令 \(K_Y\) 是一次更新非冻结链接的全扫，保持 \(\mu(dX\mid Y)\)。时间链接全部动态。在同一个 \(X\) 上启动两份使用独立随机流的更新，\(X'_m,X''_m\) 都运行 \(m\) 扫。对一个中心切片标量 \(F\)，条件独立性与平稳性给出

\[
 B_m(F)=\tfrac12\mathbb E|F(X'_m)-F(X''_m)|^2
 =v_{d,P}(F)-\mathbb E\big|K_Y^mF(X)-\mathbb E(F\mid Y)\big|^2 ,
\]

其中 \(P\) 为物理时间周期，\(v_{d,P}=\mathbb E\operatorname{Var}(F\mid Y)\)。给定端面后，中心只依赖本块的两端。Markov 算子在条件 \(L^2\) 空间是压缩，故 \(B_1\le B_m\le v_{d,P}\)。推导允许按固定顺序扫链接。增加 \(m\) 能改进这一族下界。模拟器在两次更新之间恢复原构型，测完仍恢复原构型；外层随机流与两份内层流分开。对每个线性组合应用标量恒等式，即得矩阵序关系。[更新与双副本测量器](../slabs/heatbath.cpp) · [Lüscher 与 Weisz 的分层积分](https://arxiv.org/abs/hep-lat/0108014) · [Bonati 的独立格点实现](https://github.com/claudio-bonati/yang-mills/blob/c402df8d7f2909a60d9cdde948fdaabcefd76fb8/lib/gauge_conf_multilevel.c)

令 \(\boldsymbol F=(P_s,W,Z)\)。\(P_s\) 为基本空间小方格平均，\(W\) 为物理边长 \(\ell\) 的平滑方环，\(Z\) 为分离 \(\ell\) 的中心偶空间绕线对。三者的处方同阶段十八。给定独立先导链确定的向量 \(c\)，
\[
 S=\mathbb E[(\boldsymbol F-c)(\boldsymbol F-c)^\top]
 =\operatorname{Cov}(\boldsymbol F)+(\mathbb E\boldsymbol F-c)(\mathbb E\boldsymbol F-c)^\top .
\]
所以检验中的分母同时是中心化方差的上界。\(S\) 用两副本最后一层的等时二阶矩平均估计。

## 两次独立计算

空间边长 \(L=3b\)，时间格数 \(8b\)，\(b=N_t/2\)，所以 \(\ell=ba\)。物理盒大小和方环涂抹固定。第一批每个几何各十条独立链，冷热各半，768 扫预热、12 批、每批 24 次外扫、每六扫测一次。第二批改用独立种子，每个几何各十六条链、1024 扫预热、24 批，其他计数相同。每次同时量取一和八次内扫。该标尺来自退禁闭临界点的实际测量，仍须与存在性构造选定的物理标尺匹配。[初始批次](bridges/) · [独立复测的全部批次](bridges/replication/) · [Berg 与 Clarke 的尺度原始数据](https://arxiv.org/pdf/1612.07347)

| \(N_t\) | \(d/\ell\) | 复测的 \(B_8(W)/S(W)\)，逐点 95% | \(B_8,S\) 的最小广义本征值，点估计 | \(B_8-S/4\) 联合检验余量 |
|---:|---:|---:|---:|---:|
| 4 | 1 | 0.953 [0.935, 0.972] | 0.942 | 0.107 |
| 4 | 2 | 0.932 [0.902, 0.962] | 0.931 | 0.028 |
| 6 | 1 | 0.901 [0.878, 0.925] | 0.888 | 0.248 |
| 6 | 2 | 0.908 [0.876, 0.940] | 0.881 | 0.177 |
| 8 | 1 | 0.854 [0.825, 0.883] | 0.835 | 0.306 |
| 8 | 2 | 0.888 [0.854, 0.922] | 0.852 | 0.253 |

每条链各贡献一个总体均值。比值用 Fieller 区间。矩阵目标固定为 \(1/4\)；对六个几何的各六个独立矩阵元作双侧 \(t\) 区间与 Bonferroni 校正。取得误差幅度矩阵 \(E\) 后，在用 \(S\) 的样本对角作单位缩放的坐标中，以中心矩阵的最小本征值减去非负 \(E\) 的最大本征值。表中末列为该无量纲余量，正值才通过。对角缩放在同一矩形涵盖全部真值的事件上逐点合法。余量依赖归一化，不能当作最小广义本征值的置信下界。误差建模依赖热化与独立链均值的近似 \(t\) 分布。[矩阵分析代码](bridge_analysis.py) · [复测矩阵与统计诊断](bridges/replication/forms.csv) · [各单探针和冷热起点结果](bridges/replication/ratios.csv)

第一批的两个粗格联合余量为 \(-0.035,-0.106\)，另四组为正。复测对 \(S,B_1,B_8\) 三个探针对角的分链 \(\widehat R\) 最大为 1.027。以 \(d=\ell\) 为例，只做一次内扫时三个格距的 \(W\) 比值降为 0.624、0.567、0.487。内扫长度的影响与精确的非负余项方向一致；八次更新仍可低估完整桥内方差。[第一批矩阵](bridges/forms.csv) · [一和八次内扫的独立区间](bridges/replication/ratios.csv)

## 对有限周期谱的含义

对中心化的同一 \(F\)，用有限空间转移能量 \(E_i\)，令 \(p_i=e^{-P E_i}/\sum_j e^{-P E_j}\)。在 \(\omega=E_j-E_i\)，\(i<j\) 处放权重 \((p_i+p_j)|F_{ij}|^2\)，另在零处加入对角权重 \(\sum_i p_i|F_{ii}|^2\)，得质量为 \(\operatorname{Var}(F)\) 的正测度 \(\nu\)。当 \(P/(2d)\) 为偶数时，对间距 \(2d\) 的中心交替求和，有
\[
 v_{d,P}(F)\le Q_{d,P}(F)
 =\int \tanh(d\omega)\tanh(P\omega/2)\,d\nu(\omega).
\]
这是有限圆上全部热跃迁的严格关系，含绕回。在这里 \(P=8\ell\)，\(Q_{\ell,P}=C(0)-2C(2\ell)+C(4\ell)\)，而 \(Q_{2\ell,P}=C(0)-C(4\ell)\)。若同一方向有 \(B_m\ge\kappa S\)，则
\[
 \nu([0,u])/\nu([0,\infty))\le
 \min\{1,(1-\kappa)/(1-\tanh(du)\tanh(Pu/2))\}.
\]
这允许少量任意慢的谱权。进一步研究须提高慢谱权在探针中的比例，下一阶段实际把方环向正时间传播后重新检验。[有限迹的逐项证明](infrared_identity.md) · [时间滤波的直接测量](bridge_projection.md)

~~~bash
c++ -O3 -std=c++17 -DNDEBUG -Wall -Wextra -pedantic slabs/heatbath.cpp -o /tmp/ym-wilson-bridge
/tmp/ym-wilson-bridge --self-test
python3 -B -m scalar.bridge_sample /tmp/ym-wilson-bridge
python3 -B -m scalar.bridge_analysis
python3 -B -m scalar.bridge_sample /tmp/ym-wilson-bridge --out scalar/bridges/replication --seed 28112640 --replicates 16 --burn 1024 --blocks 24
python3 -B -m scalar.bridge_analysis --source scalar/bridges/replication
~~~

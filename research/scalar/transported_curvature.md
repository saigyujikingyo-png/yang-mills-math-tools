# 中央切片上的平行传输磁曲率

在空间 \(6^3\)、\(\beta=2.299188\)、两端各留两格的纯 \(SU(2)\) Wilson 盒上，先用中央切片的 \(P,W,Z\) 预测侧面平滑方环 \(W\)，再加入相隔一格和两格的磁曲率双线性。总时间间距 \(n=2\) 时，两项合计多解释 **0.03148%** 的单侧 \(W\) 方差，合并两批数据的同时约 95% 区间为 **[0.00827%, 0.07716%]**。其中短距离 \(d=1\) 的带符号正交投影在两批独立链中都为正。到 \(n=4\)，新增贡献的点估计降到 **0.00269%**，区间为 **[0, 0.03015%]**。训练回归器在独立样本上降低预测均方误差的检验，两种时间间距的区间均含零。[投影及误差](transported-curvature/estimates.csv) · [独立预测检验](transported-curvature/holdout-gain.csv)

## 磁曲率和连接

两端的空间链接固定恒等元，空间三向周期，端内的空间链接和层间时间链接均动态。两张侧面在 \(t=2,2+n\)，中间切片 \(Y\) 在 \(2+n/2\)。空间格距为 \(a\)，两种直线连接长 \(a,2a\)，分别占空间边长的 \(1/6,1/3\)。两个曲率与连接全部取未经平滑的中片链接。沿用的基线为未平滑基本面 \(P\)、一次空间 APE 平滑后的 \(2\times2\) 方环 \(W\) 及用同一平滑链接构造的中性绕线对 \(Z\)。[原有三个探针](midpoint_modes.md) · [格点实现](transported_curvature.cpp)

给定 \(i<j\) 和基点 \(x\)，取方向序列 \((i,j,-i,-j)\) 的四个循环移位，在 \(x\) 出发各走一周。记四个基本面为 \(P_\ell(x)\)，并定义

\[
 X_{ij}(x)=\frac18\sum_{\ell=1}^4(P_\ell-P_\ell^\dagger),
 \qquad v_{ij}(x)=\tfrac14\sum_{\ell=1}^4\operatorname{Im}_{\mathbb H}P_\ell(x).
\]

\(v\) 是反厄米无迹矩阵 \(X\) 的三维实四元数坐标。令 \(L_{x,y}\) 为从 \(x\) 沿指定格轴到 \(y\) 的有向直线链接积，\(V=6^3\)。测量的两个实标量为

\[
 O_d=\frac1{18V}\sum_{x,i<j,k,\sigma=\pm1}
 v_{ij}(x)\cdot\operatorname{Ad}(L_{x,x+\sigma d\hat k})\,
 v_{ij}(x+\sigma d\hat k),\qquad d=1,2.
\]

这里 \(k\) 遍历三个空间轴，包括曲率面内及垂直的轴。交换两端并用 \(L_{y,x}=L_{x,y}^{-1}\)，正反方向总和逐构型相等，故程序计算正向总和、除以 \(9V\)。局部规范变换将两个曲率输运到 \(x\) 的同一颜色坐标系。立方群的轴置换与反射会将同一面的两个曲率同时变号或同时保号。空间一形式中心翻转在每个闭合基本面和伴随连接中消去。固定端面系综的中心对称性与这个中片观测量的逐构型中心不变性是两个不同的性质。[Lüscher 的四叶定义，图 1](https://arxiv.org/pdf/1006.4518#page=10) · [Di Giacomo 与 Meggiolaro 的平行传输场强关联，式 (1.1)](https://arxiv.org/pdf/hep-lat/0203012#page=2) · [QUDA 的四叶与反厄米投影实现](https://raw.githubusercontent.com/lattice/quda/develop/include/kernels/field_strength_tensor.cuh)

在单位链接附近写 \(U=\exp(\epsilon A)\)，固定有界格点 \(A\)，取 \(\epsilon=\beta^{-1/2}\) 并把生成元的常数吸收到 \(A\) 中。\(v_{ij}=\epsilon\,\overline{dA}_{ij}+O(\epsilon^2)\)，其中横线是四叶对有向离散旋度的平均。直线伴随作用为 \(I+O(\epsilon)\)。因此 \(O_d\) 的首项是 \(\beta^{-1}\) 乘两处线性曲率的颜色内积平均。前一阶段的非零动量基本面标量振幅从 \(O(\epsilon^2)\) 起，其功率从 \(O(\epsilon^4)\) 起。两个实验采用独立链，分别检验这两类算符。在本次粗格上的估计来自完整 Wilson 权重。[基本面 Fourier 测量](midpoint_modes.md)

在可手算的周期场上，令唯一非恒等方向 \(U_2(x)=\exp[e_3\eta\sin(2\pi x_1/6)]\)。若 \(f_x=\eta\sin(2\pi x/6)\)，\(c_x=[\sin(f_{x+1}-f_x)+\sin(f_x-f_{x-1})]/2\)，则 \(O_d=(9L)^{-1}\sum_x c_x(2c_x+c_{x+d})\)。二次系数在 \(d=1,2\) 分别为 \(5/48,1/16\)。程序对照了两个振幅的精确值，还在随机非阿贝尔链接上检验局部规范协变、48 个立方变换、7 个非恒等中心扭转和反向连接。全部检验的最大绝对误差为 \(4.45\times10^{-16}\) 以下。[曲率及自检](transported_curvature.cpp)

## 条件测量与正交投影

两个独立批次各在 \(n=2,4\) 跑 24 条链，每格几何冷热各 12 条。512 扫热化后，每条链记录 320 次，每次先做 4 次全盒热浴，再冻结中央空间切片做 8 次条件热浴。在平衡下，固定 \(Y\) 后左右两侧条件独立，并因时间反射有相同的 \(m(Y)=\mathbb E[W_{\rm left}\mid Y]\)。以两侧内扫均值的平均估计回归目标，以两侧均值乘积估计 \(\mathbb E[m^2]\)，以原始单侧观测的平方均值估计 \(\mathbb E[W_{\rm left}^2]\)。因此分母 \(V_W=\operatorname{Var}(W_{\rm left})\) 保留原始单侧涨落。中心化中的均值乘积来自不同的整条链。96 个种子各不相同，且与前一轮 Fourier 原始档案无重叠。[固定参数](transported-curvature/settings.json) · [抽样与分析](transported_curvature.py)

将 \(O=(O_1,O_2)\) 的每一列对常数和 \(P,W,Z\) 作线性正交投影，取剩余量 \(R\)。令 \(H=\operatorname{Cov}(R,R)=CC^\top\)，\(C\) 为正对角下三角矩阵。两个正交方向的带符号振幅为 \(s=C^{-1}\operatorname{Cov}(R,m)/\sqrt{V_W}\)。其中 \(s_1^2\) 是 \(O_1\) 的独立贡献，\(s_2^2\) 是在 \(O_1\) 和基线之后 \(O_2\) 的追加贡献。新增的总体投影平方等于 \(V_W(s_1^2+s_2^2)\)。两种间距各有 48 条合并链，整链删一标准误乘 \(t_{47,1-.05/8}\)，构造覆盖四个带符号分量的约 95% Bonferroni 盒，再取平方和的端点。这样可先检验零振幅，再报告容易向上偏移的拟合平方。[逐批及合并矩阵推断](transported-curvature/estimates.csv)

| 总间距 \(n\) | 全中片传输占 \(V_W\) | 三探针基线占 \(V_W\) | \(s_1\) 同时区间 | \(s_2\) 同时区间 | \(s_1^2,s_2^2\) 各占 \(V_W\) |
|---|---:|---:|---:|---:|---:|
| 2 | 7.303% | 5.698% | 0.01754 [0.00909, 0.02598] | 0.00268 [−0.00446, 0.00982] | 0.03076%, 0.00072% |
| 4 | 1.732% | 0.989% | 0.00516 [−0.00381, 0.01414] | 0.00045 [−0.00918, 0.01008] | 0.00267%, 0.000020% |

在 \(n=2\) 总间距，新增投影占原三探针尚未解释的中片传输约 **1.96%**，这里是三项同期点估计的比值。单独对两批、两距、两个带符号方向同时校正八个区间，\(n=2,d=1\) 的训练批为 \(0.01888\ [0.00468,0.03308]\)，独立批为 \(0.01620\ [0.00249,0.02991]\)。在 \(n=4\) 两个探针和 \(n=2\) 的第二个正交方向上，本实验的误差仍覆盖零。[逐批校正结果](transported-curvature/estimates.csv)

独立预测检验先在首批拟合含截距的三个及五个预测量模型，在整个第二批冻结两个模型的系数。每条留出链给出两模型的均方误差之差，以首批原始侧面方差作固定尺度。对两种时间间距同时校正后，\(n=2\) 的改善为 **0.02472% [−0.01644%, 0.06588%]**，\(n=4\) 为 **0.00246% [−0.00971%, 0.01462%]**。这项检验包含训练系数有限精度的预测代价，其误差针对给定训练模型的留出表现。[留出均方误差](transported-curvature/holdout-gain.csv)

8 项带符号分量的冷热与前后差异以及 24 项原始探针、目标均值的差异，各自的同时区间全部含零。最大的均值差为 \(n=2\) 的 \(O_1\) 后半减前半，约为 1.93 个链间标准误。只使用每条链的后半段，总间距 2 的新增贡献区间为 **[0.00482%, 0.10616%]**，总间距 4 为 **[0, 0.05173%]**。上述区间仍依赖链已达平衡及整链标准误的近似。测量范围为这一个空间体积、裸耦合和两种直线长度。[原始均值对照](transported-curvature/input-contrasts.csv) · [带符号分量对照](transported-curvature/group-contrasts.csv) · [半链投影](transported-curvature/estimates.csv)

## 复算

从项目根目录执行。分析命令读取随附四份原始表，共 30,720 行，并逐行校验左右均值乘积及原始单侧二阶矩。采样命令复用已通过完整性核验的归档，可在新的工作副本中从头生成。[训练批间距 2](transported-curvature/training-gap2.csv.gz) · [训练批间距 4](transported-curvature/training-gap4.csv.gz) · [留出批间距 2](transported-curvature/holdout-gap2.csv.gz) · [留出批间距 4](transported-curvature/holdout-gap4.csv.gz)

~~~bash
g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -pedantic scalar/transported_curvature.cpp -o /tmp/ym-transported-curvature
/tmp/ym-transported-curvature --self-test
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.transported_curvature sample /tmp/ym-transported-curvature --workers 12
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.transported_curvature analyse
~~~

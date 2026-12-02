# 阶段五十三　中央切片的两组长波基本面强度

在固定恒等时间端面的四维纯 \(SU(2)\) Wilson 盒，用中央切片预测侧面平滑方环 \(W\)。先计入中央的基本面 \(P\)、平滑方环 \(W\) 和中性绕线对 \(Z\)，再加入基本面标量在头两个非零空间动量壳上的功率。在 \(L=6,\ \beta=2.299188,\ r=2\) 的两次独立测量中，新增功率的贡献都小于本实验分辨率。合并后，两个总间距的新增投影平方点估计分别为侧面方差的 **0.00167%** 和 **0.00505%**，同时约 95% 区间的上端为 **0.0188%** 和 **0.0335%**。[合并结果](midpoint-modes/combined.csv) · [独立预测验证](midpoint-modes/independent_validation.csv)

## 格点算符

空间三向周期，\(V=L^3\)。左右测量面在 \(t=2,2+n\)，中央面 \(Y\) 在 \(2+n/2\)，盒长 \(T=4+n\)，取 \(n=2,4\)。两端的空间链接固定为恒等元，所有时间链接和内切片空间链接均动态。原探针 \(P\) 是三取向的基本面平均。\(W\) 是做一次空间 APE 平滑（\(\alpha=1/2\)）后的 \(2\times2\) 方环平均。\(Z\) 是用相同平滑链接构造、横向分隔两格的平行绕线半迹之积，对位置和方向平均。这里的 \(\beta\) 沿用周期热格 \(N_\tau=4\) 的公开标定值，模拟本身使用上述固定端面。[原 Wilson 算符](../slabs/heatbath.cpp) · [Berg–Clarke 表 I](https://arxiv.org/pdf/1612.07347)

令 \(P_{ij}(x)=\tfrac12\operatorname{ReTr} U_{ij}(x)\) 为未平滑的空间基本面，\(c_{ij}(x)=x+(\hat e_i+\hat e_j)/2\) 为其几何中心。对整数动量 \(m\) 定义
\[
 B(m)=\frac{1}{3\sqrt V}\sum_{x,i<j}
          P_{ij}(x)e^{-2\pi i m\cdot c_{ij}(x)/L},
 \qquad I_q=\frac1{|\mathcal O_q|}\sum_{m\in\mathcal O_q}|B(m)|^2,
 \quad \mathcal O_q=\{m\in\mathbb Z^3:\ |m|^2=q\},\quad q=1,2.
\]
两个壳分别含 6、12 个向量。由于 \(B(-m)=\overline{B(m)}\)，程序只计算 3、6 个代表。各面取向先加在振幅中，平方保留取向间交叉项。空间平移给每个振幅乘一个共同相位。格点轴的置换和反射将面中心及壳内动量一起置换，基本面反向的实迹相同。因此 \(I_q\) 具零总动量和完整立方对称。每个基本面的闭合链积也保证局部规范不变和空间中心中性。在一份 Haar 随机链接构型上逐项检查随机规范变换、三个中心翻转以及带平移的全部 48 个立方变换，三个测量量 \(P,I_1,I_2\) 的最大绝对漂移为 \(2.64\times10^{-16}\)。每条生产记录另用原程序交叉核对 \(B(0)/\sqrt{V}=P\)。[独立算符和几何检验](midpoint_modes.cpp)

## 投影及测量误差

令 \(S(Y)=\mathbb E[W_{\rm left}\mid Y]\)，\(\sigma^2=\operatorname{Var}(W_{\rm left})\) 取实际侧面边缘方差。对 \(X=(P,W,Z)\) 和 \(I=(I_1,I_2)\) 中心化，置 \(Q=I-\operatorname{Cov}(I,X)\operatorname{Cov}(X)^{-1}X\)。记 \(D=\mathbb E[QQ^\top]=CC^\top\) 为带正对角的 Cholesky 分解，\(v=\operatorname{Cov}(Q,W_{\rm left})\)。原始残差的联合回归斜率为 \(\gamma=D^{-1}v\)。在单位范数的有序基底 \(C^{-1}Q\) 上，有符号的无量纲系数为 \(\alpha=C^{-1}v/\sigma\)。第一项对应 \(I_1\) 扣去三个基准探针，第二项对应 \(I_2\) 再扣去第一项。新增投影平方有精确关系
\[
 \Delta=\|\Pi_{X,I}S\|^2-\|\Pi_XS\|^2
       =v^\top D^{-1}v,\qquad \Delta/\sigma^2=\alpha_1^2+\alpha_2^2.
\]
反射对称和固定中片后的半盒条件独立允许用左右两侧内扫均值的平均估计 \(v\)。实际单侧平方另行累加以估计 \(\sigma^2\)。左右内扫均值之积估计 \(\mathbb E[S^2]\)，同侧的连续内扫可以相关。[Lüscher–Weisz 的条件测量方法](https://arxiv.org/abs/hep-lat/0108014) · [同盒投影恒等式](open_gram_measurements.md)

每个间距每批 24 条独立链，冷热启动各 12 条。每条先作 512 次完整热浴扫描，再每 4 次完整扫描记录一次中片，冻结该片后作 8 次左右条件扫描，继续使用所得状态。每链 320 条记录，总计两批、两种几何共 30,720 个中片。各协方差用不同链均值的交叉乘积估计总体均值的乘积。标准误以整条链为单位删一。对两个间距的四个带符号系数作 Bonferroni 校正的 Student 区间，再取矩形内 \(\alpha_1^2+\alpha_2^2\) 的范围。由此避免把接近零的平方点估计直接当成信号。区间为蒙特卡洛近似，依赖链的平衡与链间标准误的近似。[首批设置](midpoint-modes/settings.json) · [独立复测设置](midpoint-modes/replication/settings.json) · [统计程序](midpoint_modes.py)

| 总间距 \(n\) | \(\alpha_1\)，含一标准误 | \(\alpha_2\)，含一标准误 | \(\Delta\)，侧面 \(W\) 平方单位 | \(\Delta/\sigma^2\) | \(\Delta/\sigma^2\) 同时约 95% 区间 |
|---:|---:|---:|---:|---:|---:|
| 2 | \(-0.00401\pm0.00270\) | \(+0.00079\pm0.00283\) | \(2.76\times10^{-8}\) | \(1.67\times10^{-5}\) | \([0,1.88\times10^{-4}]\) |
| 4 | \(-0.00710\pm0.00354\) | \(-0.00033\pm0.00308\) | \(8.61\times10^{-8}\) | \(5.05\times10^{-5}\) | \([0,3.35\times10^{-4}]\) |

原始单位的联合斜率 \((\gamma_1,\gamma_2)\) 为 \((-0.00613\pm0.00412,+0.00186\pm0.00666)\) 和 \((-0.01087\pm0.00541,-0.00079\pm0.00727)\)。两壳扣去 \(P,W,Z\) 后的相关系数分别为 \(-0.0058,-0.0025\)。同一批样本能分辨 \(Z\) 扣去 \(P,W\) 后的贡献，其投影平方占侧面方差 \(0.00473\pm0.00046\) 和 \(0.00235\pm0.00035\)。两种距离上 \(P,W,Z\) 共捕获 \(0.05331\pm0.00179\) 和 \(0.01010\pm0.00070\) 的侧面方差。这里的预测目标是固定几何下 \(W_{\rm left}\) 在中片的条件均值。[所有系数与误差](midpoint-modes/combined.csv)

## 独立复测

两批各自估得的 \(\Delta/\sigma^2\) 在 \(n=2\) 是 \(1.73\times10^{-5},\,1.65\times10^{-5}\)，在 \(n=4\) 是 \(2.41\times10^{-5},\,8.87\times10^{-5}\)。另冻结首批全部 24 条链训练出来的两个预测器，在复测的 24 条独立链上比较平方误差。归一化使用训练组侧面方差，正值表示加入两个壳后误差下降。两个间距的区间按两项同时约 95% 计算。[首批投影](midpoint-modes/estimates.csv) · [复测投影](midpoint-modes/replication/estimates.csv) · [跨批验证](midpoint-modes/independent_validation.csv)

| \(n\) | 留出组预测改善 / 侧面方差 | 一标准误 | 同时约 95% 区间 |
|---:|---:|---:|---:|
| 2 | \(+1.58\times10^{-5}\) | \(3.50\times10^{-5}\) | \([-6.83\times10^{-5},9.98\times10^{-5}]\) |
| 4 | \(+6.63\times10^{-5}\) | \(5.11\times10^{-5}\) | \([-5.63\times10^{-5},1.89\times10^{-4}]\) |

每批预定的前 12 条训练链与后 12 条检验链同样没有分辨到改善。合并链的分半诊断中，\(n=4\) 的 \(Z\) 前后半均值相差 2.92 个链间标准误，侧面方环相差 2.51 个。只用各链后半段时，两距的新增比例上端放宽至 \(6.22\times10^{-4},\,8.28\times10^{-4}\)，区间仍含零。这里最小非零空间波数为 \(2\pi/(6a)\)，此单一体积对更小动量或其他中片算符的传输尚无约束。[首批留出](midpoint-modes/validation.csv) · [复测留出](midpoint-modes/replication/validation.csv) · [分半诊断](midpoint-modes/equilibration.csv) · [半链投影](midpoint-modes/sensitivity.csv)

## 复算

在项目根目录读入随附的原始有序记录即可生成全部估计表。已从最终源文件重新生成首批与复测各两条完整链，四条链的 1,280 行与各自归档逐值一致。八份压缩原始表中的 30,720 行均通过左右均值乘积及单侧二阶矩核验。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B scalar/midpoint_modes.py analyse
~~~

下面命令从头生成样本，写入相同的数据目录。首批归档的编译另外使用了本机优化选项，独立复测采用标准构建。种子和冷热启动随每一行归档，换编译器或处理器可改变逐步热浴轨迹。[首批原始数据目录](midpoint-modes/) · [复测原始数据目录](midpoint-modes/replication/) · [公开 Wilson 模拟代码对照](https://github.com/claudio-bonati/yang-mills)

~~~bash
g++ -O3 -std=c++17 scalar/midpoint_modes.cpp -o /tmp/ym-midpoint-modes
/tmp/ym-midpoint-modes --check
g++ -O3 -std=c++17 -march=native scalar/midpoint_modes.cpp -o /tmp/ym-midpoint-modes-native
python3 -B scalar/midpoint_modes.py sample /tmp/ym-midpoint-modes-native
python3 -B scalar/midpoint_modes.py sample /tmp/ym-midpoint-modes --replicate
OPENBLAS_NUM_THREADS=1 python3 -B scalar/midpoint_modes.py analyse
~~~

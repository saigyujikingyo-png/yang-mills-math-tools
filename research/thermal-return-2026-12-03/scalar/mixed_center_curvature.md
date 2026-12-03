# 在普通 Wilson 时间圆上测量四、六、八层的配分交比

取四维各向同性基本表示 \(SU(2)\) Wilson 作用，空间周期 \(L=6\)，裸耦合 \(\beta=2.510363\)。写 \(Z_t=\operatorname{Tr}T^t\) 为普通周期配分。被测量为

\[
 c_{\mathrm{per}}=\log\frac{Z_4 Z_8}{Z_6^2}\ge0 .
\]

非负性由正转移的热迹对数凸性给出。名义格距满足 \(aT_c=1/8\)，空间物理边长为 \(3/(4T_c)\)，三个时间周期依次是 \(1/(2T_c),3/(4T_c),1/T_c\)。格距由热力学极限的退禁闭耦合标定，本次取有限空间。所有时间圈的总格点数相同，功用在于测量单个时间段的参考热迹曲率。[Berg–Clarke 表 I](https://arxiv.org/pdf/1612.07347#page=2) · [原有限格 Wilson 作用与概率 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

## 短梯测量和长梯复核

| 正式样本 | \(c_{\mathrm{per}}\) | 工作标准误 | 双侧 95% 工作区间 |
|---|---:|---:|---:|
| A，六梯 | 0.65354 | 0.26020 | \([-0.01532,1.32240]\) |
| B，六梯 | 0.53827 | 0.35540 | \([-0.37530,1.45185]\) |
| 预定合并，十二梯 | **0.59602** | **0.19464** | **\([0.16761,1.02442]\)** |
| 第一长批，四梯 | **1.25634** | **0.15716** | **\([0.75621,1.75648]\)** |
| 第二长批，四梯 | **0.76721** | **0.15448** | **\([0.27559,1.25883]\)** |

两次长批的点估范围为 **\(0.76721\) 至 \(1.25634\)**；这是一段观测范围。八条长梯均有完整往返，第二批减第一批仍为 \(-0.48913\pm0.22037\)，相差 \(2.22\) 个工作标准误，双侧 Welch 95% 差区间为 \([-1.02839,0.05013]\)。第二长批较原短梯高 \(0.17120\pm0.24850\)。两长批的后半段估计均低于各自前半段。这些独立结果支持在该有限空间已经可以观测到普通热配分的曲率，而批差限制了可报告的精度。[第二长批](mixed_center_curvature_data/extended-repeat.json) · [两长批的独立差](mixed_center_curvature_data/long-a-long-b.json) · [短梯与第二长批的独立差](mixed_center_curvature_data/short-long-b.json)

第一长批较原十二梯高 \(0.66033\pm0.25017\)，相差 \(2.64\) 个独立工作标准误，差异的双侧 Welch 95% 工作区间为 \([0.11388,1.20677]\)。它达成了原短梯缺少的全梯往返。由原十二梯得到的单侧 95% 工作上端 \(0.94557\) 仍为该批自己的估计，其数值偏紧的可能性需要一并保留。[第一长批逐链档案](mixed_center_curvature_data/extended.json) · [两种时长的独立差](mixed_center_curvature_data/short-long-a.json)

工作区间保留 Monte Carlo 估计的原始符号。独立的四层与六层扭移配分数据通过动量三类给出普通曲率下界函数的点估 \(0.53831\)，其单侧约 95% 下端为 \(0.20122\)。这项动量检查在本次 Bennett 拟合之外。设 \(\pi_t(i)=\lambda_i^t/Z_t\) 为按重数计的转移热谱概率，则 \(\chi^2(\pi_6\Vert\pi_4)=e^{c_{\mathrm{per}}}-1\)，\(\sum_i\sqrt{\pi_4(i)\pi_8(i)}=e^{-c_{\mathrm{per}}/2}\)。这里直接测到有限盒的热谱曲率，建立中心延长链的物理指数还需要沿增长空间的整串估计。[A 批](mixed_center_curvature_data/production_a.json) · [B 批](mixed_center_curvature_data/production_b.json) · [十二梯合并](mixed_center_curvature_data/combined.json) · [独立的动量下界](mixed_center_iteration.md#用已经测得的热动量给实际曲率下界)

原十二短梯的冷热起点估计为 \(0.71724,0.47420\)，前后时间半段为 \(0.54647,0.64584\)，两半的配对差标准误为 \(0.37573\)。跳过一个窗重估为 \(0.77260\)，与主估计的差为 \(0.17658\)，同样本配对标准误为 \(0.17583\)。所有 48 对相邻窗的 Bennett 重叠在 \(0.2137\) 至 \(0.2661\) 之间，尝试交换的接受率在 \(0.1431\) 至 \(0.2178\) 之间。十二梯在各自 2048 轮的已记录端点中，完成全梯往返的计数均为零。两端的平均基本面半迹为 \(0.654905,0.654924\)。[逐梯、逐窗与分块诊断](mixed_center_curvature_data/combined.json)

## 任意串中心延长的严格对照

把同一空间、同一移位对下的四角正参考记为 \(W_t\)。每个扭移接缝均有正配分，且正热转移乘酉平移的迹的绝对值不超过 \(Z_t\)。因此

\[
 \tfrac14\le f_t=\frac{W_t}{Z_t}
 =\frac{1+2Z_t(se_1)/Z_t+Z_t(s(e_1+e_2))/Z_t}{4}\le1.
\]

对 \(n_j=n_0+jh,\ h>0\)，定义 \(C_J^Z=\sum_{j=0}^{J-1}\log[Z_{n_j}Z_{n_{j+2}}/Z_{n_{j+1}}^2]\)，对 \(W\) 同样定义。各项相消给

\[
 C_J^W-C_J^Z=\log\frac{f_{n_0} f_{n_{J+1}}}{f_{n_1} f_{n_J}},
 \qquad |C_J^W-C_J^Z|\le2\log4.
 \tag{1}
\]

该代价与段数、格距、耦合和同一行采用的固定空间体积均无关。沿一行测得的 \(C_J^Z=o(J)\) 即可用于相应四角参考。本次测量的是 \(h=2,n_0=4,J=1\)。[不同真实圆长的切片边缘式](mixed_time_ratio.md) · [四角参考的原格点定义](mixed_fixed_circle.md)

对本次一个时间段，尚可保留短、长两端已有的移位读数。严格地有
\[
 c^W=c_{\mathrm{per}}+\log f_4-2\log f_6+\log f_8
      \le c_{\mathrm{per}}+\log f_4-2\log f_6 .
\]
由独立的三接缝档案，\(f_4,f_6\) 的点估为 \(0.642846,0.982855\)。上界函数的点估为 \(0.18875\)，尚有未测的 \(\log f_8\)。将十二梯普通曲率及两个圆的四条独立配分路径一起传播误差，各增量的标准误取原工作值和所有分块值的最大值，所得标准误为 \(0.20287\)。采用最小自由度七的单侧 95% 线性化工作上端为 \(0.57311\)。也可对五个分量各取单侧 99% 工作端点，以单调性及 Bonferroni 合并，所得较宽上端为 \(1.00361\)。这两项使用同一批数据，不相互增加覆盖率。[上界函数的不确定度与算法](mixed_center_curvature_data/soft-reference.json) · [原始四层数据](mixed_wilson_measure_data/refine-t4.json) · [原始六层数据](mixed_wilson_measure_data/refine-t6.json)

第一长批代入同一公式给上界函数点估 \(0.84908\pm0.16724\)，线性化与 Bonferroni 工作上端分别为 \(1.24265,1.84848\)。短梯所得 \(0.57311\) 尚未通过独立复核。两次换算复用了同一份时间四、六的扭移数据，二者的差异来自本次普通配分测量。[第一长批的四角参考换算](mixed_center_curvature_data/soft-reference-long-a.json)

第二长批给上界函数点估 \(0.35995\pm0.16473\)，对应工作上端为 \(0.74761,1.34720\)。长短三组都没有测量 \(f_8\)。保留各批工作上端及其统计前提，方能把有限盒量与 (1) 的体积一致确定性对照衔接。[第二长批的四角参考换算](mixed_center_curvature_data/soft-reference-long-b.json)

## 正权重接与每条正时间边

共享边空间有十二个时间片。四个有向开段 \(A,B,C,D\) 依次占 \(0,1\)，\(2,3\)，\(4,5,6,7\)，\(8,9,10,11\)。旧接法的圈为 \(AB,CD\)，新接法的圈为 \(AD,BC\)。两次成对交换改变下表的四个正向层，其余正向时间链接始终到 \(t+1\)。

| 从时间片出发 | 1 | 3 | 7 | 11 |
|---|---:|---:|---:|---:|
| 旧接法的后继 | 2 | 0 | 8 | 4 |
| 新接法的后继 | 8 | 4 | 2 | 0 |

在每个空间点这四条时间边彼此不共端点。两端拓扑都可将它们作时间森林规范固定。固定目标端的规范为单位阵，在起点用时间链接之逆作局域规范变换即可把该链接化为单位阵。给定这四条原时间链接，所有其余边都只作固定的左右乘，联合概率 Haar 不变。新旧后继仅在四套被固定的边上有别，各候选目标端的变换都为单位阵，因此这一次共同的变量代换同时保持新旧两套作用。将它们作任意凸组合后也可原样积掉四套规范变量，体积为一。两端直至所有中间正窗均可用同一组剩余的 \(44L^3\) 个动态链接变量，每一个端点物理面按一次计数。

每个起始层 \(t\in\{1,3,7,11\}\) 的跨时面半迹化为单位四元数点积 \(U_{t,i}(x)\cdot U_{t',i}(x)\)。将所有这类面的旧、新和分别记为 \(S_o,S_n\)。每种接法均含 \(12L^3\) 个这样的面。其余的 \(60L^3\) 个磁面和电面共同构成 \(S_c\)。用

\[
 \pi_\lambda(U)\ \propto\
   \exp\{\beta[S_c+(1-\lambda)S_o+\lambda S_n]\},\qquad
 D(U)=\beta(S_n-S_o)
 \tag{2}
\]

插值。每个中间窗都是共享坐标上的正密度。每个空间点在层组 \(\{1,2,7,8\}\) 上共同作同一规范变换，在 \(\{0,3,4,11\}\) 内也共同作同一规范变换，其他切片可各自变换，(2) 在此剩余规范群下不变。两端分别恢复该物理圈相应的规范对称。整个比较没有空间平移扭转。Buividovich–Polikarpov 的附录 B 用线性插值处理格点纠缠区域边界的改变并讨论了插值两半的大量抵消。Bonanno 的代码实现了边界条件上的平行回火。此处改变整片的时间接法，目标是上述三个普通时间周长的配分交比。[Buividovich–Polikarpov，附录 B](https://arxiv.org/pdf/0802.4247#page=10) · [Bonanno 等的边界平行回火源码](https://github.com/Claudio-Bonanno-93/yang_mills_PTBC)

## 采样和可复算检查

每轮在每窗依次作一次完整的 \(SU(2)\) 单链接热浴和一次保作用的过松弛扫，然后交替尝试奇、偶相邻窗的副本交换。相邻步长记为 \(d\lambda\)，相同样本数下对每对相邻窗解

\[
 \left\langle \frac{1}{1+e^{-d\lambda D+f}}\right\rangle_{\lambda}
 =
 \left\langle \frac{1}{1+e^{d\lambda D-f}}\right\rangle_{\lambda+d\lambda},
 \qquad f=\log\frac{Z(\lambda+d\lambda)}{Z(\lambda)} .
\]

因此目标 \(c_{\mathrm{per}}=-\sum f\)。正负号由 \(Z(0)=Z_4Z_8,\ Z(1)=Z_6^2\) 决定。C++ 自检逐头检查两套后继的圈长，比较任意未固定场的普通四边环总作用和分别固定规范后的端点作用，核对中间窗的公共规范变换、局部热浴方向以及过松弛的作用守恒。另对十二个 Ising 时间自旋的全部 \(4096\) 个状态直接求和。逐窗的总体 Bennett 根和解析周期配分一致，耦合 \(0.91\) 时该模型的 \(c=0.046773092\)。[C++ 真实 Wilson 几何](mixed_center_curvature.cpp) · [Python 档案与符号复核](mixed_center_curvature.py) · [Bennett 原文](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/FreeEnergy/BennettJCompPhys1976.pdf)

初步冷热两梯各预热 60 轮、测量 90 轮，49 个等距窗的最低相邻 Bennett 重叠为 0.187。正式测量另取两批独立种子，每批三条冷起点及三条热起点梯，采用相同的 49 窗、512 轮预热与 2048 轮测量，各相隔两轮保存一次。第二批在查看第一批正式结果前确定。主估计使用所有相邻窗和全部正式梯，误差取删去一整梯的 jackknife 与预设 \(16\) 至 \(2048\) 轮分块影响函数标准误的最大值，每种分块要求每梯至少三个块。双侧工作区间采用以独立梯数减一为自由度的 \(t\) 分位数。蒙特卡洛区间的覆盖依赖热化和方差估计，不具严格的有限样本覆盖保证。[初步梯完整汇总](mixed_center_curvature_data/pilot.json)

从工作区根目录编译与复算。此次使用 AMD Ryzen 9 7900X、GCC 13.3.0、Python 3.12.3、NumPy 1.26.4、SciPy 1.11.4。两批短梯的每条用时 \(134\) 至 \(136\) 秒，各批用六个 CPU 核并行。为保护档案，生成程序检测目标单梯文件是否已经存在。

~~~sh
g++ -std=c++17 -O3 -march=native -DNDEBUG scalar/mixed_center_curvature.cpp -o /tmp/ym-center-curvature
/tmp/ym-center-curvature --check
python3 -B scalar/mixed_center_curvature.py check
python3 -B scalar/mixed_center_curvature.py run production_a --binary /tmp/ym-center-curvature --windows 49 --warm 512 --measured 2048 --stride 2 --seed 921153703 --chains 6 --workers 6 --over 1
python3 -B scalar/mixed_center_curvature.py run production_b --binary /tmp/ym-center-curvature --windows 49 --warm 512 --measured 2048 --stride 2 --seed 927309113 --chains 6 --workers 6 --over 1
python3 -B scalar/mixed_center_curvature.py analyze production_a production_b --output combined.json
python3 -B scalar/mixed_center_curvature.py reference combined.json --output soft-reference.json
~~~

## 延长遍历复测的预设规则

另取四条新种子独立梯，两冷两热，各预热 \(2048\) 轮、正式测量 \(16384\) 轮、每八轮保存分数和基本面。同时在每次交换后记录每个副本到达左、右端的次数；从一次端点访问出发，跨至另一端再返回才算一次完整往返，所有三次访问都须发生在预热结束之后。原十二梯没有逐扫计数，报告的是已保存行给出的往返数下界。

第一次长梯和十二条短梯相差 \(2.64\) 个独立工作标准误。为区分批次波动与热化问题，在读取后续样本前固定最后一次独立复测。另取四条同样的冷热长梯，首种子 \(943891927\)，梯号每加一便加 \(104729\)，将预热延至 \(4096\) 轮，其余取样和误差口径与第一次长梯相同。比较两组长梯的独立差、时间分段、全梯往返，以及它们与原短梯的差异。三组估计均分别保留。

各窗在交换前的热浴与过松弛彼此独立。延长复测将随机数流固定到窗口，每梯分配三个 CPU 线程；所有交换仍用同一窗序和串行决定，因而每轮使用的转移核保持相同。用 \(L=6\) 的固定种子对照，同一窗口流在一、二、三线程上所得的得分、磁面和交换决定逐字节相同。逐扫端点计数也经对照证实没有改变样本。长梯单独估计，不按是否出现漂移或区间宽度与原十二梯合并。[采样与端点计数代码](mixed_center_curvature.cpp)

~~~sh
g++ -std=c++17 -O3 -march=native -DNDEBUG -fopenmp scalar/mixed_center_curvature.cpp -o /tmp/ym-center-curvature-omp
python3 -B scalar/mixed_center_curvature.py run extended --binary /tmp/ym-center-curvature-omp --windows 49 --warm 2048 --measured 16384 --stride 8 --seed 937155521 --chains 4 --workers 4 --over 1 --threads 3
python3 -B scalar/mixed_center_curvature.py analyze extended --output extended.json
python3 -B -m scalar.mixed_center_curvature compare combined.json extended.json --output short-long-a.json
python3 -B -m scalar.mixed_center_curvature run extended_repeat --binary /tmp/ym-center-curvature-omp --windows 49 --warm 4096 --measured 16384 --stride 8 --seed 943891927 --chains 4 --workers 4 --over 1 --threads 3
python3 -B -m scalar.mixed_center_curvature analyze extended_repeat --output extended-repeat.json
python3 -B -m scalar.mixed_center_curvature compare extended.json extended-repeat.json --output long-a-long-b.json
python3 -B -m scalar.mixed_center_curvature compare combined.json extended-repeat.json --output short-long-b.json
python3 -B -m scalar.mixed_center_curvature reference extended.json --output soft-reference-long-a.json
python3 -B -m scalar.mixed_center_curvature reference extended-repeat.json --output soft-reference-long-b.json
~~~

第一长批的每条梯耗时 \(383\) 至 \(390\) 秒。逐扫完整往返依次为 \(4,8,5,8\)，只用相距八扫的留存行则为 \(4,6,5,8\)。冷热起点的估计分别为 \(1.36317,1.15145\)，两半分别为 \(1.42181,1.09190\)，两半配对差的标准误为 \(0.25537\)。最小相邻 Bennett 重叠为 \(0.2141\)，最小相邻交换接受率为 \(0.1446\)。保存更多扫数后，实际观察到了完整遍历，同时显露了估计对采样时长的敏感性。[第一长批完整诊断](mixed_center_curvature_data/extended.json)

第二长批各梯耗时 \(457\) 至 \(474\) 秒，逐扫往返数为 \(3,1,4,6\)，与相隔八扫的保存行在这组数据中给出相同计数。冷热起点估计为 \(0.74178,0.79252\)，两半为 \(0.91028,0.62357\)，半段差 \(0.28671\pm0.12905\)。顺次四分段估计为 \(0.81049,1.01128,0.47147,0.77492\)。最小相邻 Bennett 重叠 \(0.2150\)，最小相邻交换接受率 \(0.1460\)。两次长批各自的普通曲率单侧 95% 工作上端是 \(1.62619,1.13076\)。完整往返改善了短梯的遍历诊断，现有批差与半段波动仍应反映在结论中。[第二长批完整诊断](mixed_center_curvature_data/extended-repeat.json)

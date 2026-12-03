# 用退禁闭温度标定的三接缝细化

在纯 \(SU(2)\) 基本表示四维 Wilson 作用上，以热力学极限退禁闭温度 \(T_c\) 定格距。Berg 与 Clarke 表 I 给 \(N_\tau=4\) 的 \(\beta_c=2.299188(61)\)，\(N_\tau=8\) 的 \(\beta_c=2.510363(71)\)。名义格距满足 \(a_c T_c=1/4,\ a_f T_c=1/8\)。空间周期固定为 \(3/(4T_c)\)，移距为 \(1/(4T_c)\)。两个时间周期为 \(1/(2T_c)\) 和 \(3/(4T_c)\)。粗格 \(3^3\times2,3^3\times3\) 与细格 \(6^3\times4,6^3\times6\) 因而可以在同一小物理盒上比较。两组耦合来自大空间外推，本次观测盒的体积保持有限。[原论文表 I](https://arxiv.org/pdf/1612.07347#page=2) · [半迹 Wilson 作用和概率 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L67)

粗格原始链在 \(\beta=2.30\)。每条配分路径的两个端点都保存了全格平均半迹 \(P\)，各端点的精确再加权因子为 \(\langle\exp[(2.299188-2.30)N_{\rm face} P]\rangle\)，公共的 Wilson 常量消去。分子分母与原窗口来自相同链时保留其协方差。再标定的两个粗格混合量为 \(0.692215\pm0.003049\) 和 \(0.042414\pm0.008747\)，端点权重的最小有效样本比例超过 0.99991。[原始粗格测量](mixed_wilson_measure.md) · [端点再标定程序](mixed_scale_calibration.py) · [两层再标定](mixed_wilson_measure_data/calibrated-t2.json) · [三层再标定](mixed_wilson_measure_data/calibrated-t3.json)

## 匹配后测到的差异

同一物理短周期下，细格的混合亏量约为粗格的一半。在较长周期上，细格测量的精度仍容许零值及粗格中心值。下表列主估计，\(\pm\) 是一个 Monte Carlo 标准误。

| \(P T_c\) | 粗格 \(D_1\) | 细格 \(D_2\) | 细格减粗格 | 差值的 95% 工作区间 |
|---:|---:|---:|---:|---:|
| 0.50 | \(0.69221\pm0.00305\) | \(0.33894\pm0.03059\) | \(-0.35327\pm0.03074\) | \([-0.42596,-0.28059]\) |
| 0.75 | \(0.04241\pm0.00875\) | \(0.02905\pm0.04441\) | \(-0.01337\pm0.04526\) | \([-0.12039,0.09366]\) |

在较短的 \(P T_c=0.50\)，细格 \(R_x=0.55811\pm0.01936\)，\(R_{xy}=0.45516\pm0.02567\)。两批给 \(D_2=0.33312\pm0.05263\) 和 \(0.34518\pm0.04338\)，独立批差为 0.18 个标准误。合并的 \(D_2=0.33894\pm0.03059\)，双侧 95% 工作区间 \([0.26662,0.41127]\)。细格减去再标定粗格为 **\(-0.35327\pm0.03074\)**，工作区间 \([-0.42596,-0.28059]\)。两点使用相同物理盒、时间与平移，数据分辨出这一级细化的格距效应。[两批四层汇总](mixed_wilson_measure_data/refine-t4.json) · [独立粗细差](mixed_wilson_measure_data/refine-match4.json)

短圆上，细格两轴字符均非平凡的概率为 \(0.15064\pm0.01359\)，单轴为 \(0.29459\pm0.01290\)。两个事件的协方差为 \((4/9)(R_{xy}-R_x^2)=0.06386\pm0.00936\)。相邻窗主估计的冷热启动分别给 \(0.33222\pm0.04580,\ 0.34554\pm0.04745\)。时间后半减前半为 \(0.05710\pm0.04918\)，误差保留同一链两半的相关。隔一窗给 \(0.35384\)，25 窗未分箱似然给 \(0.34356\pm0.02861\)。两路径在公共轴移位端点的全格平均半迹之差为 \(0.000019\pm0.000063\)。按原论文临界耦合的一倍统计误差，将细格 \(\beta\) 改动 \(\pm0.000071\) 的端点精确再加权使 \(D_2\) 改动约 \(\pm0.000008\)，配对标准误 \(0.000015\)。[首批](mixed_wilson_measure_data/refine-a4.json) · [复测](mixed_wilson_measure_data/refine-b4.json) · [全窗及成对时间分半](mixed_wilson_measure_data/refine-t4-all.json)

长圆细格得到 \(R_x=0.97559\pm0.03249,\ R_{xy}=0.98023\pm0.04463\)。两次独立批为 \(D_2=0.01919\pm0.06778,\ 0.03908\pm0.05969\)，相差 0.22 个合成标准误。合并后的**有符号双侧 95% 工作区间为 \([-0.07596,0.13405]\)**，单侧 95% 上界为 \(0.11318\)。中心值相当于 \(0.65\) 个标准误，当前样本未分辨正值。冷热启动分别为 \(0.06039\pm0.06356,\ -0.00316\pm0.06746\)，两者相差 \(0.69\) 个标准误。后半减前半为 \(-0.04301\pm0.12207\)，隔一窗给 \(0.04817\)，未分箱全窗给 \(0.02519\pm0.04417\)。两条路径在公共轴缝的平均半迹之差为 \(0.000026\pm0.000040\)。临界 \(\beta\) 上下移动 \(0.000071\) 的配对 \(D_2\) 变化约 \(\pm0.000003\)，其标准误约 \(0.000032\)。[六层合并](mixed_wilson_measure_data/refine-t6.json) · [首批](mixed_wilson_measure_data/refine-a6.json) · [复测](mixed_wilson_measure_data/refine-b6.json) · [全窗核验](mixed_wilson_measure_data/refine-t6-all.json) · [独立粗细差](mixed_wilson_measure_data/refine-match6.json)

同一细格的独立时间差 \(D_2(4)-D_2(6)=0.30990\pm0.05392\)，95% 工作区间 \([0.18239,0.43740]\)。所以增大时间周期引起的热权下降在细格可分辨，长点的正值与粗细长点之差仍需更高精度。若采样效率保持当前水平，把六层一个标准误从 \(0.0444\) 降至 \(0.01\) 约需当前正式数据量的 20 倍。这是按平方根采样率估出的工作量。本次采用预跑后固定的两批预算。[两种细格时长的联合结果](mixed_wilson_measure_data/refine-contrast.json)

## 相同物理能窗下的有限格谱权

令 \(c_N=\langle C\rangle_N\)、\(q_N=\langle Q\rangle_N\) 为两个平移字符均非平凡或均平凡的热概率。长圆的 \(c_6=0.01291\pm0.01974\)。写 \(U_N=D_2(N)/q_N\)，则 \(U_4=0.60369\pm0.06338,\ U_6=0.02963\pm0.04566\)。从四层到六层跨两格，真空归一转移的两个扇区衰减均值之比为

\[
 r=\frac{U_6}{U_4}=0.04908\pm0.07581 .
\]

对短圆 \(C\) 扇区中的归一热权，\(\mathbb E_{C,4}\exp(-2a_f E)\le r\)。因此 \(\Pr_{C,4}(2a_fE\le1)\le e\,r\)。主分析取 \(U_6\) 的单侧 97.5% 上界 \(0.137601\) 和 \(U_4\) 的单侧 97.5% 下界 \(0.453808\)。保留各时间 \(D_2,q_N\) 的相关后，Bonferroni 给 **\(r\le0.30322\)，匹配低能窗份额至多 0.82422** 的约 95% 单侧工作读数。相应 \(\mathbb E_{C,4}(2a_fE)\) 的工作下界为 1.19331。原粗格在同一 \(\Delta P E\le1\) 窗口的工作上界为 0.07911。两个上界各自限制对应格距下的热权，实际低能份额之差仍待测定。这些量属于给定热圆和动量子群，质量隙仍需长物理时间、体积和连续极限上的控制。[主三接缝统计](mixed_wilson_measure_data/refine-contrast.json) · [正谱推导](mixed_doubling.md#改变时间周期的有限格检验)

另作结构性误差对照，令 \(p=\Pr(e^{isp_1}\ne1)\)，则 \(c\le p\)，\(q=1-2p+c\)。当 \(p<1/2\)，有 \(U\le (9/4)p/(1-p)\)。若同时使用长点轴配分的下限、长点 \(U_6\) 的上限、短点 \(U_4\) 的下限，再选最小的可用上限，需覆盖三次选择。每条使用单侧 \(1-0.05/3\) 分位，这次给软份额上界 0.93631，宽于主分析。[三条单侧界的复算](mixed_wilson_measure_data/refine-sector-bound.json)

## 两格移位的真实 Wilson 端点

将第零层正向空间边记为 \(U_i(y)\)。沿待增加的方向 \(u\) 定义 \(A_u(y)=U_u(y)U_u(y+u)\)。从位移 \(b\) 到 \(b+2u\) 时，把末层时间链接换为 \(H'_x=H_xA_u(x+b)\)。条件于空间链接，所有 \(H_x\) 的右乘保持乘积 Haar。原来在缝处的空间边 \(U_i(y)\) 变为

\[
 A_u(y)U_i(y+2u) A_u(y+i)^{-1},\qquad y=x+b.
\]

当 \(i=u\) 时，这个五边乘积消去为 \(U_u(y)\)。两个横向方向各生成一张八边环，包含末层空间边、首层五条边和两条时间边。因此每条路径有 \(2\cdot6^3=432\) 张替换面。路径 A 用 \(b=0,u=e_1\)，路径 B 用 \(b=2e_1,u=e_2\)。每个八边环的链接互异，线性插值的条件单边分布可照常作精确 \(SU(2)\) 热浴。独立的四边形边界遍历与上述八边环作用在两端相等。在两种时间长度、两条路径上，随机局部规范变换和逐一扰动全部链接的作用差均通过自检。[接缝代码](mixed_wilson_measure.cpp) · [有限热移位的路径积分表述](https://doi.org/10.1103/PhysRevLett.106.131601)

两组几何的平移阶均为 \(L/\gcd(L,s)=3\)。以下动量投影按所测子群定义，\(C=\mathbf 1_{\{e^{isp_1}\ne1,\ e^{isp_2}\ne1\}}\)，\(Q=\mathbf1_{\{e^{isp_1}=e^{isp_2}=1\}}\)，且 \(D_s=\tfrac94\langle C\rangle\)。粗格的零相位只有小格动量 \(p_i=0\)。细格的零相位还包含 \(p_i=\pi\)（无量纲格点单位），即细傅里叶标号 \(0,3\bmod6\)。\(\langle C\rangle,\langle Q\rangle\) 在两格距上测的是同一物理平移的字符。两时长差 \(\Delta P=1/(4T_c)\)，对照低能区应使用统一的 \(\Delta P\,E\le1\)，对应粗格 \(a_c E\le1\)、细格 \(2a_fE\le1\)。能量均减去各自有限空间的真空能。[两时长的精确参考扇区消元](mixed_doubling.md#改变时间周期的有限格检验)

## 预采样与正式预算

每种细几何的两条路径各自在 25 个等距窗上做热浴与相邻窗副本交换。预跑每路径 4 个独立随机流，两个单位启动、两个 Haar 启动，先暖化 512 次、再测 1,536 次联合扫。单核完成整个 25 窗联合扫的典型耗时在四层为 9.2 毫秒，在六层为 13 毫秒。相邻窗的 Bennett 重叠介于 \(0.359\) 与 \(0.407\)，每窗对交换的接受率介于 39% 与 50%。标签完成的已记录往返次数为 0–2。四层的预跑 \(D_2=0.284\pm0.109\)，六层为 \(0.137\pm0.255\)。预跑仅用于定预算，独立保存。[四层预跑](mixed_wilson_measure_data/refine-pilot4.json) · [六层预跑](mixed_wilson_measure_data/refine-pilot6.json)

正式样本按时间长度、配分路径和批次使用独立种子。主估计沿用相邻窗 Bennett 方程，对每个对数增量取整链 jackknife 和 512、1,024、2,048 次联合扫的同步分块误差中的最大值。同一时长的两个最终配分比共享首个对数增量，其协方差在 \(D_s\) 与 \(D_s/\langle Q\rangle\) 的误差内保留。另用全部窗的未分箱似然方程独立复核。全窗方程只以带权分箱作初始值，最后用每一次原始分数牛顿求解。两种估计共用同一批链。[Bennett 方程](https://doi.org/10.1016/0021-9991(76)90078-4) · [Shirts 与 Chodera 的全窗估计](https://doi.org/10.1063/1.2978177) · [全窗与双格距对照程序](mixed_wilson_refinement.py)

合并两批后，各细格窗对的成功交换率为 40.2%–49.4%，每个副本标签在记录中完成 4–15 次全程往返。四层、六层共保存 32 份正式压缩链文件及 16 份单列预跑链文件。8 核的两批正式采样约 19 分钟。工作区间假设正式链已达平稳，对独立链均值作 Student 近似。精确端点映射和有限格谱不等式不依赖这种统计近似。[原始链目录](mixed_wilson_measure_data/)

旧归档没有移距字段时，分析器按一步读取。扩容八边环后，新编程序对一步路径仍产生同一条件分布，但浮点舍入可沿长随机轨道放大。需要逐样本复播历史结果时，使用原时间层数对应的旧源码。两份压缩快照在当时的本机工具链重新编译，所得二进制 SHA-256 分别与三层和两层真实生产程序完全一致。[三层的原单步源码](mixed_wilson_measure_data/replay-coarse-three.cpp.gz) · [两层的原单步源码](mixed_wilson_measure_data/replay-coarse-two.cpp.gz)

## 复算入口

在项目根目录使用下列命令。分析只需已保存的逐链分数。每种时间长度每个正式批次含两条配分路径，每路径 4 条独立链。每链正式测 16,384 次联合扫，每 4 次扫保存所有窗的分数。首批暖化 4,096 次，第二批改用全新种子并暖化 6,144 次。

~~~bash
g++ -O3 -march=native -std=c++17 scalar/mixed_wilson_measure.cpp -o /tmp/ym-mixed-refine
/tmp/ym-mixed-refine --check-fine
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_wilson_refinement check
python3 -B -m scalar.mixed_wilson_measure analyse refine_a4 refine_b4 --save refine-t4.json
python3 -B -m scalar.mixed_wilson_measure analyse refine_a6 refine_b6 --save refine-t6.json
python3 -B -m scalar.mixed_wilson_measure contrast refine-t4.json refine-t6.json --save refine-contrast.json
python3 -B -m scalar.mixed_wilson_measure contrast calibrated-t2.json calibrated-t3.json
python3 -B -m scalar.mixed_wilson_refinement match calibrated-t2.json refine-t4.json --save refine-match4.json
python3 -B -m scalar.mixed_wilson_refinement match calibrated-t3.json refine-t6.json --save refine-match6.json
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_wilson_refinement all-windows refine_a4 refine_b4 --save refine-t4-all.json
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_wilson_refinement all-windows refine_a6 refine_b6 --save refine-t6-all.json
python3 -B -m scalar.mixed_wilson_refinement sector-bound refine-t4.json refine-t6.json --save refine-sector-bound.json
~~~

重新采样可用以下参数，替换批名可以保留原始文件。种子按每条路径和链编号再加固定偏移。六层首批和二批的基种子分别为 2386611179、3182371409，四层分别为 2048617621、2731428403。两种时间长度各用四核并行时，总用八核。

~~~bash
python3 -B -m scalar.mixed_wilson_measure run another_a4 \
  --binary /tmp/ym-mixed-refine --L 6 --T 4 --beta 2.510363 --shift 2 \
  --windows 25 --warm 4096 --measured 16384 --stride 4 --chains 4 --workers 4 --seed 2048617621
~~~

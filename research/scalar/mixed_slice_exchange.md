# 一个 Wilson 时间圆上的内部方差损失与规范积分

取完整四维纯 \(SU(2)\) Wilson 时间转移 \(K_j=T^j\)，空间移距为 \(s\)，仍用四个角的标签 \(d,e\) 和符号 \(\sigma_d=(-1)^{d_1+d_2}\)。令 \(z\) 为公共参考片，一条真实路径从 \(U_dz\) 出发，在 \(N\) 步后到达 \(U_ez\)。标签与路径共同的归一常数为 \(W_+=(Z_0+2Z_{\rm axis}+Z_{\rm diag})/4\)，求和时每个标签对的裸先验为 \(1/16\)。记 \(g_b(x,z)=\mathbb E[\sigma_d\mid X_b=x,z]\)，\(V_b=\mathbb E g_b^2\)，\(u_N=\mathbb E[\sigma_d\sigma_e]\)。\(u_N\) 是三种配分给出的四角末初方差比。本篇讨论 \(1\le b<c\le\lfloor N/2\rfloor\)。[原固定圆恒等式](mixed_fixed_circle.md) · [正三几何的实测公式](mixed_slice_observation.md) · [Wilson 正转移矩阵](https://doi.org/10.1007/BF01614090)

## 已经存在于单个时间圆的两条路径

写 \(A=X_b,\ A'=X_{N-b},\ Y=X_c,\ Y'=X_{N-c}\)。给定 \((z,Y,Y')\)，左右两臂条件独立，左臂对早片的密度为 \(S_b(A,z)K_{c-b}(Y,A)/S_c(Y,z)\)，右臂的相同公式用 \(Y'\)。给定两个早片和 \(z\)，两个初签有条件均值 \(g_b(A,z), g_b(A',z)\)，且条件独立。因此
\[
 \begin{aligned}
 V_b-u_N &=\tfrac12\mathbb E[(g_b(A,z)-g_b(A',z))^2],\\
 2(V_b-V_c)&=\mathbb E\operatorname{Var}
             (g_b(A,z)-g_b(A',z)\mid Y,Y',z).                         \tag{1}
 \end{aligned}
\]
第一式也适用于 \(2b=N-1\)，此时两片之间只隔中心一步。偶数圆在 \(c=N/2\) 两臂具有同一个端点，\(u_N=V_c\)。对任何规范不变读数 \(h\)，用 \(H=h(A,z)-h(A',z)\)，第一式给
\[
 B_0(h)=\frac{\{\mathbb E[(\sigma_d-\sigma_e)H]\}^2}
                  {2\mathbb E H^2}\le V_b-u_N,\qquad
 1-u_N/V_b\ge B_0/(B_0+u_N).                                        \tag{2}
\]
取 \(h=g_b\) 达到等号。即使 \(u_N\) 本身的统计区间覆盖零，(2) 的分子仍可直接用轴移位圆测量。实际误差由左、右读数在同一个构型上的协方差决定。[匹配时距的实测](mixed_slice_measure.md) · [对称约束格点计算的原文](https://arxiv.org/abs/1012.2562)

## 对任意内部区间消去两臂的平均差

给定各对称时刻 \(j,N-j,\ b\le j<c\) 的无序切片对，保留 \((Y,Y',z)\) 的次序。给每对选定一个可测的排列，让 \(\eta_j=\pm1\) 表示左侧占哪一个。固定 \(\eta_c\)。端点因子 \(S_b(A,z)S_b(A',z)\) 对交换不变。相邻两对分别用 \(x,x'\) 及 \(y,y'\) 表示，只有「同序」与「反序」两种权。因此这些标签的条件律恰为一维零外场 Ising 链，键和剩余方差为
\[
 J_j=\tfrac12\log\frac{K_1(x,y)K_1(x',y')}{K_1(x,y')K_1(x',y)},\qquad
 w=1-\prod_{j=b}^{c-1}\tanh^2 J_j .
 \tag{3}
\]
固定终端后，逐键变量 \(\eta_j\eta_{j+1}\) 独立且均值是 \(\tanh J_j\)。令 \(G=g_b(A,z)-g_b(A',z)\)。给定上述信息，交换 \(b\) 端改变 \(G\) 的符号，而 \(G^2\) 固定；故条件方差为 \(wG^2\)。将 (1) 的条件方差再分解一次，并对可测 \(H\) 用 Cauchy–Schwarz，得到
\[
 V_b-V_c\ \ge\ \tfrac12\mathbb E[wG^2]
       \ \ge\ \frac{\{\mathbb E[w(\sigma_d-\sigma_e)H]\}^2}
                        {2\mathbb E[wH^2]}.                           \tag{4}
\]
任何对无序对可测的 \(0\le\underline w\le w\) 都可代入这个下界。偶数圆若 \(Y=Y'\)，最后一个键为零，\(w=1\)。其他几何上，从 \(b\) 到中心的权与 \(b\to c\) 的权需要分别取值。若只保留上述时间格中的一组分界片，可以将 (3) 的 \(K_1\) 换成各完整块的 \(K_k\)。更少的条件信息在总体上提高 \(\mathbb E[wG^2]\)，由条件方差的单调性即得，无须假定逐场构型的权单调。把交换自由度写成 Ising 自旋已有蒙特卡洛先例。[Hasenbusch 的交换簇估计](https://arxiv.org/abs/1512.02491) · [Lüscher–Weisz 的时间分块](https://arxiv.org/abs/hep-lat/0108014)

也可只观察一项小维数的试函数。给定 \(y,z\)，记 \(\nu_y\) 为实数 \(h(A,z)\) 的条件律；\(\nu_{y'}\) 为右臂的相应律。在固定两端下，令 \(P=\nu_y\otimes\nu_{y'}\)，\(P^\leftarrow\) 为交换后的分布，以 \(P+P^\leftarrow\) 作控制测度。取 \(\alpha=d\min(P,P^\leftarrow)/dP\)。此时 \(F=\alpha H\) 的条件均值为零，且只读两臂的可见数与两个端面。故无需假定 \(g_b\) 只由 \(h\) 决定，就有
\[
 V_b-V_c\ge
 \frac{\{\mathbb E[(\sigma_d-\sigma_e)F]\}^2}{2\mathbb E[F^2]} .
 \tag{5}
\]
证明是在 (1) 的第二式中将 \(G\) 换成 \(G-\mathbb E[G\mid Y,Y',z]\) 与 \(F\) 配对。单个实数也可分箱，此时接受比只用左右两臂的箱概率。箱概率仍需在固定的实际端面下取得。该估计允许用小维数的探针比较物理块，不要求两个完整规范场能互相配准。

## 在原弱裸耦合轨迹上排除直接交换整张细切片

如果保留中段每一条原始时间链接，(3) 的四个电核可以逐构型计算。把从 \(b\) 到 \(N-b\) 的**开放**时间段置于 \(H=I\) 的时间规范，使用时间平行移动后的空间四元数 \(u_j(x,i)\)。公共的磁面因子相消，这时
\[
 J_r^{\rm raw}=\frac\beta2\sum_{x,i}
       [u_r(x,i)-u_{N-r}(x,i)]\cdot[u_{r+1}(x,i)-u_{N-r-1}(x,i)] .
 \tag{6}
\]
这是原细格上规范不变的量。令 \(P_{j,m}(x,i)\) 为起于 \(j,x\)、空间边长一格、时间边长 \(m\) 格的矩形 Wilson 半迹，\(m=N-2r-1\)。括号的空间和等于两个紧邻时间面的和 \(\sum(P_{r,1}+P_{N-r-1,1})\) 减去两个长矩形的和 \(\sum(P_{r,m}+P_{r+1,m})\)。

**原物理格上的估计。** 取三个空间边长为偶数，\(V_s\) 为空间点数。在构造的格距轨迹上固定物理空间/时间周期 \(P\) 和 \(d>0\)，\(ac\le P/2-d\)。存在与格距无关的 \(C,\gamma>0\)，使充分细的格上
\[
 \mathbb E_{\rm four}\!\left[1-\prod_{r=b}^{c-1}\tanh^2 J_r^{\rm raw}\right]
          \le C N e^{-\gamma V_s}.                                    \tag{7}
\]
这里 \(\mathbb E_{\rm four}\) 就是三种原正接缝的四角混合。由于 \(|G|\le2\)，保留原始时间链接的整个方向变量对 (4) 所能给出的损失不超过 (7) 右边的两倍。对有一个非平凡支撑相且 \(P\) 足够大的原盒，前期从局域词谱得到 \(V_b\ge u_N\ge D_s/4\ge c_M e^{-MP}\)，其中 \(s\) 固定、\(M\) 大于该相的谱阈值。先固定这样的 \(P\) 细化格距，(7) 所给**相对**证书也趋零。这个结论涉及远离时间圆中点的裸切片交换。中心处可以直接使用 (2)。[原构造的格距与周期排程](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L76) · [原格局域谱导出的必要下界](thermal_momentum_transport.md#一个只需时间谱的直接证明)

证明分两项。先控制单个界面的三个取向共 \(3V_s\) 个普通电面。用作用 \(\beta(1-P_p)\) 和概率 Haar，不除任何单步电配分标量。令 \(T_<\) 只在时间面将 \(\beta\) 减半，两个磁半权照旧。两算子都正，取 Schatten 范数的 Hölder 不等式有
\[
 |\operatorname{Tr}(T_< T^{N-1}U)|\le
       [\operatorname{Tr}(T_<^N)]^{1/N} Z_0^{(N-1)/N}
 \quad (U\text{ 为任一空间平移}).
\]
其中各因子对应的归一测度使 \(\operatorname{Tr}(T_<^N)\le1\)。把全体细边限制到单位元半径 \(\beta^{-1/2}\) 的球内，得 \(-\log Z_0\le C NV_s\log(2+\beta)\)。将四角全部正迹加权并用 \(W_+\ge Z_0/4\)，可知固定界面 \(\sum(1-P_{r,1})>3\theta V_s\) 的概率至多为 \(4\exp[-3\theta\beta V_s/2+CV_s\log(2+\beta)]\)，对 \(r\) 一致。[原格弱裸自由能估计](shell_equilibrium.md#如何在原测度中取得可控制的壳)

再看高度为 \(m\) 的原矩形。把空间偶子格每个顶点上的整段 \(m\) 条时间链接留出，对其他链接作条件化。一张基本面至多接触一个留出链接，故它们条件独立。单边条件均值是模长至多 \(A(6\beta)=I_2(6\beta)/I_1(6\beta)\) 的四元数。每个偶点的时间乘积 \(H_x\) 条件均值模长至多 \(A(6\beta)^m\)。将每条空间边分配给它的唯一偶端点，各点的至多六个矩形迹之和是 \(H_x\) 的实线性函数，绝对值至多六，条件均值绝对值至多 \(6A(6\beta)^m\)。于是空间平均绝对值超过 \(\theta>A(6\beta)^m\) 的概率至多为 \(2\exp[-V_s(\theta-A(6\beta)^m)^2/4]\)。高重叠的两个矩形族各自套界后取并，不需假设两族独立。两段均在原开时间带内，空间移位时间接缝可以留在它们之外。固定 \(d>0\) 时 \(m\gtrsim d/a\)，原 \(\beta=O(\log(1/a))\) 给出 \(A(6\beta)^m\to0\)。[SU(2) 单边条件特征与整线估计](winding_haar.md) · [Simon–Yaffe 周长上界](https://www.sciencedirect.com/science/article/pii/0370269382908152)

取 \(\theta=1/4\)。在全部上述好事件上，两个单面均值分别至少 \(3/4\)，两族矩形均值绝对值分别至多 \(1/4\)，故每个 \(J_r^{\rm raw}\ge3\beta V_s/2\)。利用 \(1-\prod(1-v_r)\le\sum v_r\) 与 \({\rm sech}^2 J\le4e^{-2|J|}\)，好集上权至多 \(4N e^{-3\beta V_s}\)；坏集上的权至多一。对至多 \(N\) 个位置取并即得 (7)。

## 只在电面上积分规范自由度

令 \(D(x,y)=\int\prod_e\exp[\frac\beta2\operatorname{Tr}(x_e h_{t(e)}y_e^{-1}h_{s(e)}^{-1})]\prod_jdh_j\)，可省去全部场无关常数。真正的单步 \(J^{\rm inv}\) 在 (3) 中使用这个完整积分，因为 \(K_1=M D M\) 的四个磁因子完全相消。空间有限且 \(\beta\downarrow0\) 时，这一步和保留时间链接的差异可用解析估计说明。在 \(36(e^{2\beta}-1)<1\)、\(V_s[36(e^{2\beta}-1)]^4/(1-36(e^{2\beta}-1))\le1/20\) 下，已有 Gauss 展开给 \(D_{\max}/D_{\min}\le10/9\)。因此完整单步 \(|J^{\rm inv}|\le\log(10/9)\)，即使空间点数同时增至 \(O(\beta^{-4})\)。[Gauss 平均的可验体积窗](mixed_fixed_circle.md#gauge-bridge-volume)

固定物理细格的检验使用 \(6^3\times6,\ \beta=2.510363\)，移位为两格，选用轴移正几何和唯一非中心单步 \(b=1,c=2\)。两个固定场的种子在读取结果前选择，一个以单位元起步，一个以 Haar 起步，均先做 4,096 次完整四维热浴。每个固定场有两条独立的规范自旋配分路径，分别把 \(D(A,Y)\) 变到 \(D(A,Y')\)、把 \(D(A',Y')\) 变到 \(D(A',Y)\)。使用 25 个线性插值窗口上的精确单顶点热浴和相邻窗交换。令两条路径的对数配分变化为 \(f_0,f_1\)，则 \(J^{\rm inv}=-(f_0+f_1)/2\)。实际计算只读取真实 Wilson 场，不改动生成四维场的物理作用。[规范积分及四维场生成](mixed_slice_exchange.cpp) · [多窗估计与原始分数归档](mixed_slice_exchange.py) · [Bennett 的配分比估计](https://doi.org/10.1016/0021-9991(76)90078-4)

| 固定四维场种子 | 裸时间链接的 \(J\) | 规范积分的 \(J\)，均值及一倍标准误 | 裸 \(\log_{10}w\) | 积分后的 \(\log_{10}w\)，约 95% 区间 |
|---|---:|---:|---:|---:|
| 93837702 | 560.4993 | \(23.3590\pm0.0502\) | −486.241 | −19.687 [−19.826, −19.549] |
| 419857001 | 532.3064 | \(15.5389\pm0.0434\) | −461.753 | −12.895 [−13.015, −12.775] |

首批每场每路四条独立链，暖化 1,536 扫，再测 6,144 扫。第一场的一条路径出现明显前后段漂移，因此重新取独立种子，每场每路四链各暖化 4,096 扫、测 16,384 扫。表内仅用这次较长的复测。第一批两个 \(J\) 分别为 \(23.3939\pm0.0890,\ 15.4223\pm0.0755\)。复测的相邻窗最小交换接受率为 0.264，隔一窗重做所得两个 \(J\) 为 23.3449、15.5172。对每条积分路径取整链删除法和多种连续分块（至 2,048 扫）的最大标准误，两条独立路径的方差相加，再用三个自由度的 Student 分位点给工作区间。表中的不确定度只反映给定这两个场时的规范积分。两场说明积分可能把交换权提高数百个数量级，同时在这些给定端面上仍远小于一。真实场系综的平均权和固定物理厚度的完整 \(K_k\) 仍需另求。[首批统计](mixed_slice_exchange_data/primary.json) · [独立复测与误差分解](mixed_slice_exchange_data/replicate.json)

## 对照计算与复算

独立有限状态核验直接枚举 \(3\times3\) 平移状态上的所有左右臂、端点和四个标签。\(N=8,\ b=1,\ c=3\) 时，真实损失为 0.26252281，保留中间无序片对的方向方差下界为 0.18896924，把这对片积分后为 0.20896827。在 \(N=4,\ b=1,\ c=2\) 的真正中心，完整方向方差 0.21288299 等于真实损失。另有 \(N=7\) 的非中心步、三值分箱 (5) 和负 Ising 键的直接枚举。四维程序用随机逐顶点规范变换核验开放段时间平行移动，逐项比较两个端面的电作用差，并逐顶点重算热浴接触的全部键。[有限核的逐态求和](mixed_slice_exchange.py) · [四维规范自检](mixed_slice_exchange.cpp)

~~~bash
g++ -std=c++17 -O3 -march=native scalar/mixed_slice_exchange.cpp -o /tmp/ym-slice-exchange
/tmp/ym-slice-exchange --check
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_slice_exchange check
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_slice_exchange analyse primary
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_slice_exchange analyse replicate
~~~

重跑原始采样时使用新的目录名。下列命令的其余参数与归档一致，每一条命令均含两个固定场及两条配分路径。

~~~bash
python3 -B -m scalar.mixed_slice_exchange sample repeat-pilot --binary /tmp/ym-slice-exchange
python3 -B -m scalar.mixed_slice_exchange sample repeat-primary --binary /tmp/ym-slice-exchange --windows 25 --chains 4 --warm 1536 --measure 6144 --stride 4 --seed 1758611210
python3 -B -m scalar.mixed_slice_exchange sample repeat-replicate --binary /tmp/ym-slice-exchange --windows 25 --chains 4 --warm 4096 --measure 16384 --stride 4 --seed 2983762440
~~~

估计 (7) 排除了用裸整片交换在物理连续极限内认证内段正比例损失的路线。式 (5) 将另一条路线的未知输入具体化为固定实际端面后、少量规范不变量的条件分布。条件热浴的双支恒等式进一步允许对这些内段给出有限更新次数的单侧估计。[条件热浴与可测的局部损失](mixed_slice_observation.md)

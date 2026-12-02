# 从两个普通四维热圆测中央面能的有符号响应

在同一空间 \((2m)^3\)、同一裸耦合 \(\beta\)，令 \(Z_t=\mathrm{Tr}\,T^t\)，\(p_m=Z_{2m}/Z_m^2\)，\(s_m=-\log p_m\)。令 \(\mu,\nu\) 分别是普通 \(m,2m\) 圆上相距 \(H=m/2\) 的一对端面的律。两端间长度为 \(H\) 的正 Wilson 桥相同。取 \(h=m/6\)，令 \(F\) 为桥中央 \(h\) 个时间胞上六种取向的面半迹平均。两个边界时间片上的空间磁面各取半权。指标无量纲，时间平均空间平移给出

\[
 D_m=\frac{ds_m}{d\beta}=96m^4\,(\mathbb E_\mu F-\mathbb E_\nu F).
\]

下文将端点期望自然延伸到该端点律下的真实桥。以前面的有符号比较为基础，这次用独立训练的两个连续函数，直接量出有限四维盒上的估计误差。在所选物理盒上，单个 \(D_m\) 是一段压力积分的被积函数。用它沿格距细化归纳还需整段积分及其初值。[压力的格距迭代](mixed_paired_pressure_flow.md) · [真实 Wilson 作用与归一化](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L51)

## 给定两个固定端面函数后的精确误差

以 \(L=d\nu/d\mu,\ H_F=\mathbb E(F\mid x,y)\) 记两端核比和桥内均值。任取两个有界实函数 \(f,g\) 依赖端面，可从独立链学习。定义

\[
 d(f,g)=\mu f-\nu f-\operatorname{Cov}_\mu(g,F-f),\qquad
 B(g)=2(\nu g-\mu g)-\operatorname{Var}_\mu g .
\]

用 \(\operatorname{Cov}_\mu(L-1,u)=\nu u-\mu u\) 展开有

\[
 \frac{D_m}{96m^4}-d(f,g)=-\operatorname{Cov}_\mu(L-1-g,H_F-f),\qquad
 \left|\frac{D_m}{96m^4}-d(f,g)\right|
 \le \sqrt{(\chi^2-B(g))\,V_f},\qquad V_f=\operatorname{Var}_\mu(H_F-f).
\]

这里 \(\chi^2=\operatorname{Var}_\mu L=Z_m Z_{3m}/Z_{2m}^2-1\)，且 \(\chi^2-B(g)=\operatorname{Var}_\mu(L-1-g)\)。因此任何固定 \(g\) 都给 \(\chi^2\) 下界，即使其验证点估计为负，公式仍成立。若已知 \(s_m\le u\)，正热谱的 \(\ell^3\) 范数不超过 \(\ell^2\) 范数，给 \(\chi^2\le e^{u/2}-1\)。利用这一上端需要一个独立的热纯度输入，或处在首次达到 \(s_m=u\) 的条件论证中。[三倍圆与首次过线条件](mixed_paired_cover_remainder.md)

短圆的两个反射半桥给条件独立的 \(F_+,F_-\)。故

\[
 V_f=\mu[(F_+-f)(F_--f)]-(\mu F-\mu f)^2,\qquad
 V_0-V_f=2\operatorname{Cov}_\mu(f,F)-\operatorname{Var}_\mu f .
\]

两条式子都可直接测。第二式避开了两次反射交乘的统计相消。这里的下标 \(0\) 指 \(f\equiv0\)。若 \(V_0-V_f<0\)，所用预测器在总体验证中会增加剩余方差。给 \(g,f\) 同时加任意常数不会改变这些量。有符号项、完整压力和两者之差共用验证读数，保留了三者间的协方差。

## 数据怎样产生

两种时间周期对每个几何各有独立的冷热启动链。训练、验证各占一半。短圆两臂、长圆四臂以同一组态为单位，所有从同一条链取得的读数一起进入或离开删链估计。两个均值的乘积使用不同独立链的 U 统计量。训练集上的短圆特征先中心化、标准化，同一协方差加 \(0.25 I\) 后分别回归 \(F\) 和两种端面律的均值差。将 \(f\) 限在 \([-1,1]\)，将 \(g\) 限在 \([-1,2]\)。验证时系数冻结。独立检查平移所有原点后的中央胞平均等于真实全圆作用，四个几何的误差均小于 \(2.4\times10^{-14}\)。同时逐条检查了冻结空间边及其余动态边，检查了时间片上的独立规范变换和空间中心翻转。[实验设计](mixed_paired_endpoint_measure_data/design.md) · [采样器](mixed_paired_endpoint_measure.cpp) · [生成独立链](mixed_paired_endpoint_measure_run.py) · [统计与诊断](mixed_paired_endpoint_measure.py)

端面读数包括原始和 APE 平滑后的纯空间方环、中央片两个局部标量图样的交乘，以及三个方向的空间绕圈。平滑半径以相同的 \(\sqrt{\text{迭代数}}\,a\) 量级配准。空间绕圈在中心翻转下变号，成对乘积给端面间保留的相对符号。物理长度采用 \(N_t=4,8\) 的临界裸耦合配准。[SU(2) 标度研究](https://arxiv.org/abs/1612.07347) · [四维规范理论的胶球与弦谱](https://arxiv.org/abs/2106.00364) · [Grid 的规范场平滑源码](https://github.com/paboyle/Grid/tree/develop/Grid/qcd/smearing) · [固定边界的多层更新](https://arxiv.org/abs/hep-lat/0108014)

## 三个四维盒的验证

下列误差为独立验证链间的一个标准误。物理长度 \(\ell=ma\)，三条空间边均为 \(2\ell\)。

| \(m,\ell T_c\) | 全压力 \(D_m\) | 端面估计 \(96m^4d(f,g)\) | 直接测得的余项 | \(B(g)\) |
|---|---:|---:|---:|---:|
| 6，0.75 | \(35.56\pm4.10\) | \(2.36\pm1.32\) | \(33.20\pm3.43\) | \(0.0601\pm0.0071\) |
| 6，1.5 | \(-2.73\pm5.56\) | \(-1.34\pm2.06\) | \(-1.39\pm5.19\) | \(-0.00213\pm0.00362\) |
| 12，1.5 | \(-36.15\pm34.64\) | \(-8.42\pm6.37\) | \(-27.73\pm30.59\) | \(-0.01605\pm0.00555\) |

较暖组中，剩余压力的工作 95% 区间为 \([25.82,40.58]\)。这 11 项端面读数虽然能辨认两种热圆，仍遗漏了大部分压力漂移。较冷粗格的冷启动与热启动验证链分别给 \(7.27\) 与 \(-12.73\)，细格两种起点分别给 \(-3.85\) 与 \(-68.44\)。这两种冷格的导数符号均无定论。[较暖组原始验证](mixed_paired_endpoint_measure_data/hot6_results.json) · [冷粗格](mixed_paired_endpoint_measure_data/cold6_results.json) · [冷细格](mixed_paired_endpoint_measure_data/cold12_results.json)

| \(m,\ell T_c\) | 反射交乘 \(m^8V_0\) | 测得的方差减益 \(m^8(V_0-V_f)\) | 剩余交乘 \(m^8 V_f\) |
|---|---:|---:|---:|
| 6，0.75 | \(0.3044\pm0.0561\) | \(0.1936\pm0.0196\) | \(0.1108\pm0.0535\) |
| 6，1.5 | \(0.6617\pm0.1655\) | \(0.5971\pm0.0519\) | \(0.0646\pm0.1361\) |
| 12，1.5 | \(-3.3040\pm3.1936\) | \(-0.2419\pm0.3947\) | \(-3.0620\pm3.1535\) |

精确 \(V_0,V_f\) 均非负。表中保留未截断的反射估值，避免把统计上跨过零的结果错作严格上端。冷粗格给 \(m^8 V_0\) 的训练外下界估值 \(0.5971\)，其工作 95% 区间下端为 \(0.4744\)。这是由确定的总体不等式 \(V_0\ge V_0-V_f\) 得到。前阶段纯正方差路线采用的充分值为 \(7.3133\times10^{-5}\)，因而在这张粗格上已有数量级上的分辨。该条件在原理论所有足够细格的真值，仍须按其原有量词判断。[原正方差界](mixed_paired_kernel_midpoint.md) · [格距减半的较早反射读数](mixed_paired_refined_reflection.md)

## 粗格发现的单一空间方环

把预测器缩到两端涂抹方环的平均 \(x\)，用同一粗格的训练链归一化为单位方差。训练得到 \(c=0.84715966\)，以 \(f=c x/m^4\) 代入。独立粗格验证给 \(m^8(V_0-V_f)=0.6064\pm0.0679\)，改用原始方环为 \(0.3376\pm0.0413\)。在见到粗格结果后冻结 \(c\)，细格只用其训练集归一化 \(x\)，首批细格验证给 \(0.4125\pm0.5673\)。这组误差促成使用全部时间原点的独立确认。[冻结的发现与验证设计](mixed_paired_endpoint_measure_data/scalar_design.md) · [单方环复算](mixed_paired_endpoint_scalar.py) · [跨格距读数](mixed_paired_endpoint_measure_data/single_scalar_results.json)

在 16 条新细格短圆链的 4,096 个组态上，每次对所有 12 个时间原点平均，同一组态内保留乘积。令 \(\gamma=m^4\operatorname{Cov}(F,x)\)。得到 \(\gamma=0.59963\pm0.09651\)、\(\operatorname{Var}x=1.00294\pm0.01418\)。用先验指定的正协方差方向，各取一个 97.5% 单侧链间 \(t\) 端点，由 Bonferroni 和总体投影不等式得到
\[
 m^8 V_0\ \ge\ \gamma^2/\operatorname{Var}x,\qquad
 \text{约 95% 工作下端}=\frac{0.393923^2}{1.033167}>0.15019.
\]
冷热启动两组的 \(\gamma\) 分别为 \(0.5327\pm0.1544\) 和 \(0.6675\pm0.1183\)，前后半段分别为 \(0.6893\pm0.1443\)、\(0.5150\pm0.1721\)。粗格固定系数直接代入细格的减益为 \(0.2962\pm0.1593\)，其双侧工作区间仍过零。单一方环的投影下端则超过此前正方差充分阈值约 2,054 倍。这将两档已测格上的障碍定位到一个明确的物理标量。有限热浴的平衡偏差和原连续轨迹的下极限仍须另作控制。[全原点采样器](mixed_paired_endpoint_scalar_confirm.cpp) · [独立短圆确认](mixed_paired_endpoint_measure_data/fine_scalar_confirmation.json) · [统计程序](mixed_paired_endpoint_scalar_confirm.py)

同一个方环在热压力中的有符号贡献为 \(96c(\mu x-\nu x)\)，其绝对值可以远小于分别估计边界方差得到的预算。较冷粗格给 \(-1.89\pm2.27\)。在细格首次探索中为 \(-15.03\pm4.75\)，换成互不共链的短圆和长圆后为 \(+3.15\pm3.63\)。又新增 16 条长圆链，各取 192 个组态、平均所有 24 个时间原点，与此前的 16 条全原点短圆比较。结果为 **\(+1.39\pm2.64\)**，全压力是 \(+23.29\pm18.66\)。末次比较中的长圆全部独立，短圆与第二组共用。最初的负号未获复现。即使正方差的实测下限高出三个数量级，短圆和长圆对该标量的有符号均差仍与零相容。[首次有符号贡献](mixed_paired_endpoint_measure_data/signed_single_scalar.json) · [分组复核](mixed_paired_endpoint_measure_data/fine_signed_recheck.json) · [全原点长短圆对照](mixed_paired_endpoint_measure_data/fine_all_origins_pressure.json)

## 从归档的独立链复算

在项目根目录运行下列命令即可复算表格，含条件桥的数据、短圆全原点确认和长圆全原点确认分别来自独立的生成程序。

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 -B scalar/mixed_paired_endpoint_measure.py cold6 hot6 cold12
python3 -B scalar/mixed_paired_endpoint_scalar.py
python3 -B scalar/mixed_paired_endpoint_scalar_confirm.py --analyze
python3 -B scalar/mixed_paired_endpoint_scalar.py --signed
python3 -B scalar/mixed_paired_endpoint_scalar_confirm.py --long --analyze
python3 -B scalar/mixed_paired_endpoint_symmetries.py --analyze cold6 hot6 cold12
~~~

从头产生链时，三个 C++ 入口各用 C++17、优化级别 O3 编译，分别将可执行路径传给对应生成程序。种子、格点尺寸、每链读数和热浴间隔均在代码与设计记录中给出。

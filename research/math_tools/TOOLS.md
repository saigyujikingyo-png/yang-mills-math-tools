# 数学工具与组合条件

按命题查假设、结论及未闭合的条件；每个代号也可交给命令行的 show 或 route。

## 从相邻块的字符重叠经整圆倾斜到谱阈值

`character-tilt`　phase-test → sampling → limit-counterexample

固定 J 个物理块，令 Y=A/J。以 exp(−sA) 对整圆加权，在步长 h=JΔs 的每一层提供 EₛY 的同时下界 m。tilt-blocks 用 c=(2h+h²)/(2+2h+h²) 给出配分比上界 Π(1−cm) 及逐段的负对数下界 Σcm/J。

**待证输入**　每一层的 m 都属于其标出的倾斜整圆律，所需字符要一致。连续质量界还需固定物理段厚，并沿细化再扩盒保留正速率。普通热圆的单个平均值不足以确定长圆指数。 有质量的独立站反例在扩盒时可完全记住整片平移。

阶段摘要导航

- 第 173–173 阶段　八步与十步圆上远处方环的响应减弱，促使改用相邻入口、出口的平移重叠。
- 第 180–181 阶段　相邻片字符核、正重叠和真实四维小盒的整圆倾斜。分清普通均值、倾斜均值和完整乘积。
- 第 182–183 阶段　独立站与相对论自由标量场在扩盒时保存整片平移。逐段取模可能给零指数，保留前层符号的双臂递推仍能传递正指数。

## 固定重抽次数下双短臂的幸存权重与留存率

`paired-blocks`　sampling → phase-test → limit-counterexample

用 paired-block 输入原正圆上的端点对及两侧独立提议。每个端点 A 为活签比例，B 为观察到的异号质量，T 为恰一份活签时的未辨认质量。两臂 L=A−B−T/2、U=A−B 的乘积均值除以同一活率分母，夹住第 178 阶段正振幅的单段留存比。连续各段若有同时成立的上界，可送入 circle_loss_product。 非中心处用 v=EΓ[qq′]、D=EΓ[(q−q′)²] 得失配率 (1−v)/2−D/4。

**待证输入**　外层需按原正圆端点律取样，两臂条件独立，固定全部共同条件和上一层的精确前驱历史律。低活率的端点在幸存分布中占多少，决定固定重抽次数能否在扩盒、格距趋零时仍分辨净收缩。独立样本误差与有限重抽宽度分别计算。

阶段摘要导航

- 第 164–165 阶段　固定移位的谱指数与末段方环的检出力。核对相同物理移位及原平移签名。
- 第 166–170 阶段　比较细盒的两层衰减、较大盒的联合误差及单链接翻转。对应时间段和配分的共同归一各自保留。
- 第 171–173 阶段　交叉接缝校准使五格首箱得到有条件的单侧结果。八步与十步长圆上的原方环读数尚未分辨整段损失。
- 第 174–177 阶段　全步零面流、可记住冗余符号的边界、多数签区间及 2³ 开邻域的独立连续短桥。
- 第 178–179 阶段　每段在前层幸存权重上比较同一端点的两份独立活签。有限格正界的空间体积代价保留。
- 第 182–183 阶段　在有质量的对照模型及自由场中保留前层符号得到正指数。检验实际幸存端点的活率尾部。
- 第 184–184 阶段　真实六格空间八步与十步圆的中心末块异号率有工作下端。非中心块扣除两端条件偏差平方差均值的四分之一，offcenter-block 可由目标失配反算所需精度。 在同一 2³×8 圆的两个非中心步和一个末步，平均异号率已有正的联合工作下端，数值随同阶段原表。

## 独立正桥的签名见证与有限时间圆的符号损失

`sign-replicas`　sampling → phase-test

复制法记 e 为按 g²/u 加权的中心符号最优错误率，u=E g²>0，P 为非负见证所得有符号信号的正部，Q 为见证平方的第三中心条件权。若 P²≤2uQe，且证实 0≤l≤P、uQ≤C、C>0、2Cd≤l²，则 replica_error_budget 给出 d≤e。等先验的两种端点律的共同质量为 2e。该 e 给中心前相对损失下界。

**待证输入**　第 162 阶段的同圆 H 乘积使用两臂振幅加权的端点律 Γ，每段需估计 EΓ p。第 163 阶段的 e 按中心平方加权。若要把 e 代入 H 乘积，还需两种权重间的比较。走变圆中心路线则保留换圆因子；两条路线的物理输入都需要沿细化和扩盒一致。

阶段摘要导航

- 第 160–161 阶段　在每张参考片上中心化签名，在匹配格上测八标签中心前损失；保留所用分支的配分归一。
- 第 162–162 阶段　固定一个完整时间圆。每段的两臂加权抵消量控制 H 的留存因子，有限段乘积可用主控的 telescope 和共享库的 circle_loss_product 核验。
- 第 163–163 阶段　保持端点 Y、参考片 z 和分支 r 一致，条件独立抽取两至三个中心。用真实短臂的签名乘积给最优辨认错误率下界。

## 从双端点损失，经换圆代价，到局域谱阈值

`endpoint-to-spectrum`　sampling → phase-test

先在同一长圆取得绝对损失下界 L 和中心二阶矩上界 U，认证相对损失 d。使用残余力时，选同一损失及归一，把残余协方差和条件均方分母的上界接入 band_witness_gain。然后保持空间和裸耦合固定，使用短圆到长圆早片的分布改变因子上界 Aⱼ，逐段相乘 (1−dⱼ)Aⱼ。对同一签名，若短圆签名二阶矩有正下界 l，长圆早片二阶矩有上界 h，可取 Aⱼ=h/l。四角与八标签读数各自须使用对应的中心归一。

**待证输入**　固定正物理带厚 t 和空间移距、初始物理周长约为 θP（0<θ<1）。沿原格距再体积的限序，须证明这些因子的平均负对数下极限为 γ>0。工作稿由此给各支撑相 Δᵢ≥(1−θ)γ/(2t)。每个有限步证书以给定的总体上、下界为前提。

阶段摘要导航

- 第 113–121 阶段　移位热响应、低能动量窗及开放弧的局限。检查计算使用的时间长度是固定物理长度还是随格距趋零。
- 第 122–130 阶段　三种正接缝、同圆的有符号投影及逐段方差损失。核对空间移距、共同圆周和条件路径律。
- 第 131–141 阶段　匹配粗细格、平滑方环、自由场对照和换圆曲率。中心损失与延长圆周的配分代价可分别估计。
- 第 142–150 阶段　整带作用力、扩大盒、磁作用约束及动量滤波。比较跨盒探针时需固定物理定义和归一。
- 第 151–156 阶段　平均力最小分母、两层条件积分和完整带内更新。核对残余协方差、同场分母及统计区间。
- 第 157–159 阶段　中心方向字典、独立留出的端点字典及两圆的单侧变分界。分别估计条件损失和延长时间圆的代价。

## 截断热迹或中性墙 → 零通量短圆 → 指定相

`neutral-cutoff`　spin-cutoff → neutral-wall → flux → short-circle

谱分支中，截断矩阵和原矩阵的 n、2n 热迹共用同一格距、同一空间及投影。墙分支用原先的中性正路径律。两种输入不必同时证明。

**待证输入**　在对数增长的正物理时长上得 d+2e≤L^(−s+o(1))，或直接给中性墙的总条件距离这个量级的上界。

## 墙轨道 → 条件块误差 → 短圆热纯度 → 原纯相

`wall-to-gap`　wall → block-purity → short-circle → thermal-limit

同一 SU(2) 裸轨迹和原提取。墙和块使用同一个真实细块前缀。固定 P 先取 a→0，之后增大 P。

**待证输入**　若每块对整张对面片在 Cℓ log L 的短圆达到 L^(−v+o(1)) 且 v>3，就有 s=v−3 和 m≥s/(Cℓ)。剩余输入是墙上实际红外动力学。

## 真实四切片比较 → 有限真空隙 → 指定相

`bridge-to-phase`　open-block → bridge → limit-counterexample → thermal-limit

匹配闭空间、格距标度与物理厚度；开放小图只校准第一步。

**待证输入**　既要全空间一致的 c<1/2，又要原圆真空占比趋 1 或有足够的重整化场控制。

## 正扭曲迹 → 中性短圆估计 → 局域场谱隙

`neutral-sector`　flux → finite-spectra → thermal-limit

只对中心投影后的同一转移应用谱算术，返回全模型时使用 flux 卡的局域词守通量论证。

**待证输入**　中性 1−u₀(n) 的正物理速率。全迹允许跨通量近简并。

## 指定相中的稠密场词 → 正质量处的零值

`phase-spectrum`　phase-test → limit-counterexample

两簇须来自同一相，全部局域谱由同一稠密词族覆盖。

**待证输入**　从真实红外动力学推出 Jᵢ(M)=0。高质量壳积分可作归一校验。

## 固定原应力读者，经整段方差或 Wilson 重叠，读出长距质量阈

`rest-ward-tail`　uv-point-anchor → rest-diagonal-anchor → uv-variance-floor → rest-variance-endpoints → ward-overlap-tail → ward-overlap-wilson

点锚点与静止锚点分别接各自的预算。静止同源端点方差可上控相邻段曲率，也可在 Wilson 上独立尝试重叠行。热圆有严格反号的尺规先行筛除。

**待证输入**　生产耦合下同一原 Ward 真空源的无界长距上界，以及沿原提取的均匀性及全谱覆盖。

阶段摘要导航

- 第 323–325 阶段　点、静止读者的锚点和真实紫外方差的必要下端。
- 第 326–328 阶段　端点证书、Ward 尾闭合和真实 Wilson 有限盒障碍。

## 命题与复算

### spatial-prefix-purity · 完整空间切片的顺序亲和损失与条件均力

**性质**　有限格正转移恒等式、强耦合逐边界与弱耦合实格检验

**所需假设**　在同一普通 Wilson 短圆固定一张远片，另一张片按实际前缀读入。两张独立远片对应的下一块条件律必须保留完整动态环境。使用密度差乘积时各库须在给定外片前缀后独立且逐点无偏。

**可得结论**　热纯度等于两个远片的整片条件亲和度平方的平均。若普通前缀的逐块 H² 和为 C，则 p≥(1−C)₊²。树边精确零成本。对全片的有向条件 KL 求和也正好得到双向熵 μ。独立正库及切面给出 H² 或 KL 的总体上、下端。

**待补或适用边界**　弱裸耦合轨迹上需要固定物理尺度的整片上界。粗细格的空间方环提供熵下端。粗格随机弦边的条件均力与四份密度库尚受采样波动、条件平衡影响。

原稿　[mixed_paired_spatial_affinity.md](../scalar/mixed_paired_spatial_affinity.md) · [mixed_paired_spatial_clone_bound.md](../scalar/mixed_paired_spatial_clone_bound.md) · [mixed_paired_spatial_dirichlet.md](../scalar/mixed_paired_spatial_dirichlet.md) · [mixed_paired_spatial_coupled_probe.md](../scalar/mixed_paired_spatial_coupled_probe.md) · [mixed_paired_spatial_boundary_covariance.md](../scalar/mixed_paired_spatial_boundary_covariance.md) · [mixed_paired_spatial_clipped_covariance.md](../scalar/mixed_paired_spatial_clipped_covariance.md) · [mixed_paired_spatial_clipped_probe.md](../scalar/mixed_paired_spatial_clipped_probe.md) · [mixed_paired_spatial_purity_observations.md](../scalar/mixed_paired_spatial_purity_observations.md) · [mixed_paired_spatial_block_entropy.md](../scalar/mixed_paired_spatial_block_entropy.md) · [mixed_paired_spatial_harmonics.md](../scalar/mixed_paired_spatial_harmonics.md) · [mixed_paired_spatial_pin_entropy.md](../scalar/mixed_paired_spatial_pin_entropy.md) · [mixed_paired_last_plaquette.md](../scalar/mixed_paired_last_plaquette.md) · [mixed_paired_spatial_force_probe.md](../scalar/mixed_paired_spatial_force_probe.md) · [mixed_paired_spatial_force_calibration.md](../scalar/mixed_paired_spatial_force_calibration.md) · [mixed_paired_spatial_information_probe.md](../scalar/mixed_paired_spatial_information_probe.md)

代码与证书　[mixed_paired_spatial_affinity_control.py](../scalar/mixed_paired_spatial_affinity_control.py) · [mixed_paired_spatial_affinity.py](../scalar/mixed_paired_spatial_affinity.py) · [mixed_paired_spatial_clone_bound.py](../scalar/mixed_paired_spatial_clone_bound.py) · [mixed_paired_spatial_dirichlet.py](../scalar/mixed_paired_spatial_dirichlet.py) · [mixed_paired_spatial_coupled_probe.cpp](../scalar/mixed_paired_spatial_coupled_probe.cpp) · [mixed_paired_spatial_coupled_probe.py](../scalar/mixed_paired_spatial_coupled_probe.py) · [mixed_paired_spatial_clipped_covariance.py](../scalar/mixed_paired_spatial_clipped_covariance.py) · [mixed_paired_spatial_clipped_probe.py](../scalar/mixed_paired_spatial_clipped_probe.py) · [mixed_paired_spatial_purity_observations.py](../scalar/mixed_paired_spatial_purity_observations.py) · [mixed_paired_spatial_block_entropy.py](../scalar/mixed_paired_spatial_block_entropy.py) · [mixed_paired_spatial_harmonics.py](../scalar/mixed_paired_spatial_harmonics.py) · [mixed_paired_last_plaquette.cpp](../scalar/mixed_paired_last_plaquette.cpp) · [mixed_paired_last_plaquette.py](../scalar/mixed_paired_last_plaquette.py) · [mixed_paired_spatial_force_probe.cpp](../scalar/mixed_paired_spatial_force_probe.cpp) · [mixed_paired_spatial_force_probe.py](../scalar/mixed_paired_spatial_force_probe.py) · [mixed_paired_spatial_force_calibration.py](../scalar/mixed_paired_spatial_force_calibration.py) · [mixed_paired_spatial_pin_entropy.py](../scalar/mixed_paired_spatial_pin_entropy.py) · [mixed_paired_spatial_information_probe.py](../scalar/mixed_paired_spatial_information_probe.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014) · [Kalligiannaki 等，条件平均力的变分刻画](https://arxiv.org/abs/1504.02152)

整理后发生变更或尚未登记　[mixed_paired_spatial_affinity.md](../scalar/mixed_paired_spatial_affinity.md) · [mixed_paired_spatial_clone_bound.md](../scalar/mixed_paired_spatial_clone_bound.md) · [mixed_paired_spatial_dirichlet.md](../scalar/mixed_paired_spatial_dirichlet.md) · [mixed_paired_spatial_coupled_probe.md](../scalar/mixed_paired_spatial_coupled_probe.md) · [mixed_paired_spatial_boundary_covariance.md](../scalar/mixed_paired_spatial_boundary_covariance.md) · [mixed_paired_spatial_clipped_covariance.md](../scalar/mixed_paired_spatial_clipped_covariance.md) · [mixed_paired_spatial_clipped_probe.md](../scalar/mixed_paired_spatial_clipped_probe.md) · [mixed_paired_spatial_purity_observations.md](../scalar/mixed_paired_spatial_purity_observations.md) · [mixed_paired_spatial_block_entropy.md](../scalar/mixed_paired_spatial_block_entropy.md) · [mixed_paired_spatial_harmonics.md](../scalar/mixed_paired_spatial_harmonics.md) · [mixed_paired_spatial_pin_entropy.md](../scalar/mixed_paired_spatial_pin_entropy.md) · [mixed_paired_last_plaquette.md](../scalar/mixed_paired_last_plaquette.md) · [mixed_paired_spatial_force_probe.md](../scalar/mixed_paired_spatial_force_probe.md) · [mixed_paired_spatial_force_calibration.md](../scalar/mixed_paired_spatial_force_calibration.md) · [mixed_paired_spatial_information_probe.md](../scalar/mixed_paired_spatial_information_probe.md) · [mixed_paired_spatial_affinity_control.py](../scalar/mixed_paired_spatial_affinity_control.py) · [mixed_paired_spatial_affinity.py](../scalar/mixed_paired_spatial_affinity.py) · [mixed_paired_spatial_clone_bound.py](../scalar/mixed_paired_spatial_clone_bound.py) · [mixed_paired_spatial_dirichlet.py](../scalar/mixed_paired_spatial_dirichlet.py) · [mixed_paired_spatial_coupled_probe.cpp](../scalar/mixed_paired_spatial_coupled_probe.cpp) · [mixed_paired_spatial_coupled_probe.py](../scalar/mixed_paired_spatial_coupled_probe.py) · [mixed_paired_spatial_clipped_covariance.py](../scalar/mixed_paired_spatial_clipped_covariance.py) · [mixed_paired_spatial_clipped_probe.py](../scalar/mixed_paired_spatial_clipped_probe.py) · [mixed_paired_spatial_purity_observations.py](../scalar/mixed_paired_spatial_purity_observations.py) · [mixed_paired_spatial_block_entropy.py](../scalar/mixed_paired_spatial_block_entropy.py) · [mixed_paired_spatial_harmonics.py](../scalar/mixed_paired_spatial_harmonics.py) · [mixed_paired_last_plaquette.cpp](../scalar/mixed_paired_last_plaquette.cpp) · [mixed_paired_last_plaquette.py](../scalar/mixed_paired_last_plaquette.py) · [mixed_paired_spatial_force_probe.cpp](../scalar/mixed_paired_spatial_force_probe.cpp) · [mixed_paired_spatial_force_probe.py](../scalar/mixed_paired_spatial_force_probe.py) · [mixed_paired_spatial_force_calibration.py](../scalar/mixed_paired_spatial_force_calibration.py) · [mixed_paired_spatial_pin_entropy.py](../scalar/mixed_paired_spatial_pin_entropy.py) · [mixed_paired_spatial_information_probe.py](../scalar/mixed_paired_spatial_information_probe.py)

### opposite-slice-entropy · 普通短圆的相对切片信息与热纯度

**性质**　正转移恒等式、凸性界与四维实格检验

**所需假设**　相隔半周的两张完整空间片取自同一普通 Wilson 短圆。需要对联合律与两片独立边缘律的双向相对熵之和作上界。奇数半周格步时可用真实半臂测量全部参数积分。

**可得结论**　热纯度 p 与双向相对熵和 μ 满足 sqrt(1−p²) arcosh(1/p)≤μ。沿原裸轨迹的严格 μ<0.11655226568 是此前有限物理尺度扩盒的充分输入。

**待补或适用边界**　实际弱裸耦合格族的平衡条件和一致熵上界待证。已测有限格的预热、根间波动和参数随机积分都须计入误差。

原稿　[mixed_paired_fixed_anchor_entropy.md](../scalar/mixed_paired_fixed_anchor_entropy.md) · [mixed_paired_fixed_anchor_probe.md](../scalar/mixed_paired_fixed_anchor_probe.md) · [mixed_paired_reflected_anchors.md](../scalar/mixed_paired_reflected_anchors.md)

代码与证书　[mixed_paired_fixed_anchor_entropy.py](../scalar/mixed_paired_fixed_anchor_entropy.py) · [mixed_paired_fixed_anchor_probe.cpp](../scalar/mixed_paired_fixed_anchor_probe.cpp) · [mixed_paired_fixed_anchor_probe.py](../scalar/mixed_paired_fixed_anchor_probe.py) · [mixed_paired_fixed_anchor_winding.py](../scalar/mixed_paired_fixed_anchor_winding.py) · [mixed_paired_reflected_anchors.py](../scalar/mixed_paired_reflected_anchors.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014)

整理后发生变更或尚未登记　[mixed_paired_fixed_anchor_entropy.md](../scalar/mixed_paired_fixed_anchor_entropy.md) · [mixed_paired_fixed_anchor_probe.md](../scalar/mixed_paired_fixed_anchor_probe.md) · [mixed_paired_reflected_anchors.md](../scalar/mixed_paired_reflected_anchors.md) · [mixed_paired_fixed_anchor_entropy.py](../scalar/mixed_paired_fixed_anchor_entropy.py) · [mixed_paired_fixed_anchor_probe.cpp](../scalar/mixed_paired_fixed_anchor_probe.cpp) · [mixed_paired_fixed_anchor_probe.py](../scalar/mixed_paired_fixed_anchor_probe.py) · [mixed_paired_fixed_anchor_winding.py](../scalar/mixed_paired_fixed_anchor_winding.py) · [mixed_paired_reflected_anchors.py](../scalar/mixed_paired_reflected_anchors.py)

### reflected-seam-purity · 相隔半周的两处副本交换与普通热纯度

**性质**　研究稿中的精确有限格恒等式及条件谱下界

**所需假设**　原始各向同性 Wilson 正转移，空间周期为 2m，偶数短圆长 m。两层各带动态的自连接与交叉连接，物理间隔 am/2。

**可得结论**　两层得分连通相关在插值正方形上的积分等于 −2 log p_m。对角及反对角上的相关还给出半段路径的奇分量上界，从而给出普通热纯度下端。强耦合实例使用原四维 Wilson 作用，固定质量的横向高斯场另有连续尺度的向外舍入对照。

**待补或适用边界**　在存在性构造的运行耦合上，须给真实连通相关的整段积分以统一控制，使普通热纯度以严格余量越过扩盒门槛。单点实测、有限热化和可解对照不能提供此输入。

原稿　[mixed_paired_reflected_path.md](../scalar/mixed_paired_reflected_path.md) · [mixed_paired_reflected_seams.md](../scalar/mixed_paired_reflected_seams.md) · [mixed_paired_internal_bridges.md](../scalar/mixed_paired_internal_bridges.md) · [mixed_paired_internal_decay.md](../scalar/mixed_paired_internal_decay.md)

代码与证书　[mixed_paired_reflected_path.py](../scalar/mixed_paired_reflected_path.py) · [mixed_paired_reflected_seams.cpp](../scalar/mixed_paired_reflected_seams.cpp) · [mixed_paired_reflected_seams.py](../scalar/mixed_paired_reflected_seams.py) · [mixed_paired_internal_decay.py](../scalar/mixed_paired_internal_decay.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014)

整理后发生变更或尚未登记　[mixed_paired_reflected_path.md](../scalar/mixed_paired_reflected_path.md) · [mixed_paired_reflected_seams.md](../scalar/mixed_paired_reflected_seams.md) · [mixed_paired_internal_bridges.md](../scalar/mixed_paired_internal_bridges.md) · [mixed_paired_internal_decay.md](../scalar/mixed_paired_internal_decay.md) · [mixed_paired_reflected_path.py](../scalar/mixed_paired_reflected_path.py) · [mixed_paired_reflected_seams.cpp](../scalar/mixed_paired_reflected_seams.cpp) · [mixed_paired_reflected_seams.py](../scalar/mixed_paired_reflected_seams.py) · [mixed_paired_internal_decay.py](../scalar/mixed_paired_internal_decay.py)

### spin-cutoff · 把有限电表示的纯度证书传回原转移

**性质**　工作稿的热迹比较；误差合成已形式化

**所需假设**　原 SU(2) 各向同性 Wilson 转移，n 为偶数。对同一空间和裸耦合取 T_J=P_J T P_J。相对短圆迹损失 ≤e，截断纯度误差 ≤d，0≤e,d≤1。

**可得结论**　由 u≥(1−e)²u_J 得 1−u≤d+2e。该合成在任意满足相应实例的线性有序交换环上经 Lean 核验。物理格上 e 可取 12nVₛ exp[−6β I(J/(6β))]。

**待补或适用边界**　要把 d 输进预算，需对日益增大的整个有限表示矩阵给出带余量的上界；有限秩本身没有给 d 的值。

原稿　[physical_spin_cutoff.md](../scalar/physical_spin_cutoff.md) · [neutral_wall_transfer.md](../scalar/neutral_wall_transfer.md)

代码与证书　[physical_spin_cutoff.py](../scalar/physical_spin_cutoff.py) · [YMTools.lean](../math_tools/lean/YMTools.lean)

Lean　`YMTools.cutoff_purity_budget`、`YMTools.trace_cutoff_deficit`

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)

### neutral-wall · 零中心通量下的两条红外检验

**性质**　工作稿中的组合判据

**所需假设**　原 SU(2) 裸耦合与偶周期，中性两片正测度，先取固定 P 的连续极限，再沿原子列取大体积；短圆时长 Cℓ log L。

**可得结论**　可分别检验中性墙条件距离的总和，或同一中心投影下有限表示转移的短圆纯度误差。新整墙分解在两端读累积轨道，对每对新块条件于两端旧轨道，给 1−u₀≤196 Σeᵢⱼ+r。r 是固定物理盒的重建误差。任一入口达 L^(−s+o(1)) 且 s>0，均给局域场 m≥s/(Cℓ)。

**待补或适用边界**　两者是可替代的充分输入。原 Wilson 墙的局部条件独立性不能直接套到截断矩阵的核上。

原稿　[neutral_wall_transfer.md](../scalar/neutral_wall_transfer.md) · [local_flux_purity.md](../scalar/local_flux_purity.md)

代码与证书　[physical_spin_cutoff.py](../scalar/physical_spin_cutoff.py) · [local_flux_purity.py](../scalar/local_flux_purity.py)

Lean　`YMTools.wall_pair_budget`

对照　[de Forcrand、von Smekal，扭曲边界与电通量](https://arxiv.org/abs/hep-lat/0107018) · [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562) · [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28)

### swap-boundary · 局部复制交换中的紫外边界代价

**性质**　工作稿中的反向估计

**所需假设**　真实四维 SU(2) 弱裸耦合周期格，切口有 k 个满足分离条件的角，空间周期满足原稿的下界。

**可得结论**　任意对面接线的局部交换权至多 (C/β)^k。可检验把很小的交换读数当作红外衰减的论证是否混入边界电自由度。

**待补或适用边界**　应转向中性两片的真实条件距离或整体短圆热迹，以鉴别红外传播。

原稿　[gauge_swap_boundary.md](../scalar/gauge_swap_boundary.md)

代码与证书　[gauge_swap_boundary.py](../scalar/gauge_swap_boundary.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562)

### wall · 从完整 Wilson 块移到薄带内的墙轨道

**性质**　工作稿中的归约

**所需假设**　各向同性 SU(2)，偶周期，β 与 log(1/a) 同阶。固定物理体积与正的近远间距，旧前缀 A 保留真实细块读数。

**可得结论**　先取固定周期的格距极限，可把块内额外依赖控制到格距的任意固定正幂。剩余上界涉及近远整段墙历史的联合轨道条件距离。

**待补或适用边界**　证明这些墙轨道在短时间圆上的条件依赖有随物理体积衰减的统一上界。单层墙、若干环的边缘或把真实前缀换成旧墙均缺少这个上界。

原稿　[block_uv_disclosure.md](../scalar/block_uv_disclosure.md)

代码与证书　[block_uv_disclosure.py](../scalar/block_uv_disclosure.py)

对照　[Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28) · [Florentino，二阶矩阵的同时共轭不变量](https://arxiv.org/abs/math/0603049) · [Bałaban，小场四维重整化](https://www.researchwithrutgers.org/en/publications/renormalization-group-approach-to-lattice-gauge-field-theories-i-/) · [Kazakov、Zheng，有限 N 的格点回路 bootstrap](https://arxiv.org/abs/2404.16925)

### block-purity · 由条件块距离加出全周期纯度误差

**性质**　工作稿中的条件不等式，常数组合已形式化

**所需假设**　K=T^(N/2) 是同一空间和裸耦合的对称正密度核，N 偶。两片联合律是 K²/Z_N；δᵢ 比较给定真实旧前缀后，第 i 块看到整张对面片前后的条件分布。H²=1−亲和度。

**可得结论**　1−u_N ≤ 4 H²(r,r_Xr_Z) ≤ 28 Σᵢδᵢ；逐块对条件变化另得 196 Σᵢⱼεᵢⱼ。

**待补或适用边界**　目标轨迹上仍需真实块预算的上界。Lean 只合成两个不等式的系数；F.2 的测度论和 Wilson 两片恒等式见原文。

原稿　[opposite_slice_purity.md](../scalar/opposite_slice_purity.md)

代码与证书　[opposite_slice_purity.py](../scalar/opposite_slice_purity.py)

Lean　`YMTools.block_purity_budget`

对照　[Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28) · [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

### short-circle · 短时间圆的纯度误差推出物理质量阈值

**性质**　工作稿中的条件定理

**所需假设**　同一空间、同一裸耦合、同一转移。固定 ℓ,C>0，L=1+P/ℓ，短圆物理时长趋近 Cℓ log L。固定 P 先细化，再沿原体积提取。

**可得结论**　若短圆 1−u≤L^(−s+o(1))，且 s>0，经时间延长和分离四词可得 m≥s/(Cℓ)。块数为 O(L³) 时，每块对整张对面片的指数 v 要支付 3，每块对逐块的指数要支付 6。另可用热熵 S₂(r)=2 log Z(r)−log Z(2r) 追踪各尺度。J 次倍增各损失至多 K 时，Lean 给出 S₂(n)≤S₂(2ᴶn)+JK。

**待补或适用边界**　逐尺度的 K 和最长圆余项都需要沿原轨迹控制。第 112 阶段工作稿提出在对数时间圆上中性热迹至多按 L 的固定幂增长即可推出逐相阈值 3/(Cℓ)。弱耦合下的增长界与多簇传递的完整形式化均待建立。原短圆路线的速率 s>0 也待证。

原稿　[opposite_slice_purity.md](../scalar/opposite_slice_purity.md) · [thermal_purity_transfer.md](../scalar/thermal_purity_transfer.md) · [thermal_multicluster_rank.md](../scalar/thermal_multicluster_rank.md)

代码与证书　[opposite_slice_purity.py](../scalar/opposite_slice_purity.py) · [thermal_purity_transfer.py](../scalar/thermal_purity_transfer.py)

Lean　`YMTools.long_circle_deficit`、`YMTools.dyadic_entropy_telescope`、`YMTools.dyadic_entropy_budget`

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)

### finite-spectra · 有限谱的精确有理纯度与长圆证书

**性质**　Lean 形式化

**所需假设**　xs 是以真空权 1 归一的有限非负有理激发权列表。三热迹插值只需各时长使用同一谱。长圆收缩另要求各项 ≤1，d<1，1−d≤purity(xs)，(1−d)q≥d，整数倍数 k≥1。

**可得结论**　记 Z(mr)=1+Σxᵐ。三热迹满足 Z(2r)³≤Z(r)²Z(4r)，故 u(2r)≥u(r)。例如激发权 1/2、1/4 给出 u(r)=3/7、u(2r)=13/21。长圆另有 Σxᵏ≤qᵏ 且 1−purity({xᵏ})≤2qᵏ。取 d<1/2、q=d/(1−d) 即有 q<1。命令 bound 可产生带此假设的 Lean 实例。

**待补或适用边界**　用于算术检查、有限谱模型和有界截断。真实紧群有限格的转移也可有无穷谱；真实谱、尾余量、连续相提取均需单独建立。

原稿　[opposite_slice_purity.md](../scalar/opposite_slice_purity.md) · [thermal_multicluster_rank.md](../scalar/thermal_multicluster_rank.md)

代码与证书　[YMTools.lean](../math_tools/lean/YMTools.lean) · [Audit.lean](../math_tools/lean/Audit.lean)

Lean　`YMTools.sum_nonneg`、`YMTools.purity_nonneg`、`YMTools.short_circle_weight`、`YMTools.long_circle_weight`、`YMTools.purity_to_long_circle`、`YMTools.purity_deficit_le`、`YMTools.long_circle_deficit`、`YMTools.dyadic_trace_interpolation`

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [mathlib，有限非负实谱矩的 Lyapunov 对数凸性](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/MeanInequalities.html#Real.lyapunov_inequality_of_nonneg)

整理后发生变更或尚未登记　[Audit.lean](../math_tools/lean/Audit.lean)

### thermal-limit · 用同一周期的分离四词传递有限体积真空隙

**性质**　工作稿中的条件定理

**所需假设**　原格距后体积的提取上，热真空概率趋 1（例如 u_N→1）且有限空间物理真空隙下极限 ≥ m>0，重整化的分离四词满足原有界。

**可得结论**　对每组固定时距先传过两次极限，再用时间差和稠密性把 (0,m) 中的空谱窗传到指定相。反向测试 spectral-window 用三个时距的热关联和同扇区纯度给出真空开能窗权重下界。thermal-geometry 给出前向读数能取正的尖锐周期条件。中点模式直接对称化正反跃迁，可在六格热圆的双能级对照中检出轻态。

**待补或适用边界**　若只有有限空间真空隙，需补热权或另一足够的场控制。空间格距固定的已控例需保持该标度。热谱窗使用单重地态、自伴收缩探针和有限 Gibbs 迹。spectral-band-upper 利用二阶差分上控闭区间的真空谱权乘以热真空概率。要排除整个开低能窗，需把同一物理指数上的上界传给稠密词族。反向检出则需将有符号组合的严格正余量传到指定相。

原稿　[thermal_purity_transfer.md](../scalar/thermal_purity_transfer.md) · [local_word_density.md](../scalar/local_word_density.md) · [thermal_local_spectral_window.md](../scalar/thermal_local_spectral_window.md)

代码与证书　[thermal_purity_transfer.py](../scalar/thermal_purity_transfer.py) · [thermal_spectral_window_pilot.py](../scalar/thermal_spectral_window_pilot.py) · [tool.py](../math_tools/tool.py)

Lean　`YMTools.purity_le_vacuum_weight`、`YMTools.window_kernel_cap`、`YMTools.window_kernel_outside`、`YMTools.thermal_window_budget`、`YMTools.six_step_pair_factor`、`YMTools.six_step_pair_nonpos`、`YMTools.midpoint_pair_factor`、`YMTools.midpoint_kernel_cap`、`YMTools.midpoint_thermal_budget`、`YMTools.curvature_paired_floor`

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)

整理后发生变更或尚未登记　[tool.py](../math_tools/tool.py)

### bridge · 四张真实切片的最坏钉端最大相关

**性质**　工作稿中的条件定理

**所需假设**　物理厚度 ab→ℓ>0，对全部端面、全部中间切片函数及所需格距、空间尺寸有统一 c_b≤c<1/2。

**可得结论**　c_(kb)≤1/[2 cosh(k arcosh(1/(2c)))]。有限空间物理真空隙下界为 arcosh(1/(2c))/ℓ。在各周期至少四的各向同性四维 SU(2) Wilson 格，0≤9β<1 时，任意过去重加权与相隔图距离 d 的 k 条链接之间最大相关平方至多 min(1,k(9β)^d)。再作未来局部筛选可除以逐边界条件接受率下界。基本方环的正迹筛选可用 1/(1+exp(12β)) 作此下界。

**待补或适用边界**　原轨迹的统一 c 仍待证明。把局部结果拼成整层估计还要控制遗漏链接的记忆，尺度细化还须控制物理支撑与影响矩阵。要到指定相还要 thermal-limit 的热或场输入。

原稿　[bridge_recursion.md](../scalar/bridge_recursion.md) · [blocked_bridge_audit.md](../scalar/blocked_bridge_audit.md) · [weighted_local_wilson_block.md](../scalar/weighted_local_wilson_block.md)

代码与证书　[bridge_recursion.py](../scalar/bridge_recursion.py) · [physical_bridge_seed.py](../scalar/physical_bridge_seed.py) · [tool.py](../math_tools/tool.py)

Lean　`YMTools.right_filter_event_budget`

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [Leake、Li，区块动力学定理 3](https://arxiv.org/html/2611.05228v1#S1.SS2) · [Peyre，最大相关的张量化](https://arxiv.org/abs/1004.1602) · [Rebeschini 与 van Handel，Gibbs 测度比较定理，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8) · [Polyanskiy 与 Wu，强数据处理不等式，定理 1 与式 (9)](https://arxiv.org/pdf/1508.06025#page=5)

整理后发生变更或尚未登记　[tool.py](../math_tools/tool.py)

### open-block · 从共边方格检验边界影响

**性质**　受限几何的数值证书

**所需假设**　开放的两张共边空间方格，积分图中全部时间边。

**可得结论**　β_t=2.299188 时一格步证书给 c₁<0.412983。适合检验电核和共享边通道的符号、抵消与截断。

**待补或适用边界**　要用于周期三维空间切片，须控制接回去的外部通量及全部截面函数。

原稿　[two_loop_pinned.md](../scalar/two_loop_pinned.md) · [star_exterior_transfer.md](../scalar/star_exterior_transfer.md)

代码与证书　[two_loop_pinned.py](../scalar/two_loop_pinned.py) · [star_exterior_transfer.py](../scalar/star_exterior_transfer.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [Kazakov、Zheng，有限 N 的格点回路 bootstrap](https://arxiv.org/abs/2404.16925)

### flux · 用中性电通量扇区覆盖局域场

**性质**　工作稿中的条件定理

**所需假设**　周期 SU(2) 有八个中心电通量扇区，固定紧支架的局部场词保持通量，同空间同裸耦合。短时 t 与 P−t 均趋无穷。

**可得结论**　八个正扭曲迹的平均给中性迹。若 1−u₀(n)≤exp(−mt+o(t))，中性热预算和同扇区能级估计可将 (0,m) 中无局域谱传到原相。另一入口用两份独立的同标签插入测 V_F。八项中心化幅度和为零，单项平方 ≤ 总平方的 7/8，给原周期与中性均值差平方 ≤56 V_F。

**待补或适用边界**　中性短圆的速率是独立动力学输入。其它群的中心和扇区须重建；直接用全迹纯度会丢掉近简并通量态的信息。

原稿　[local_flux_purity.md](../scalar/local_flux_purity.md)

代码与证书　[local_flux_purity.py](../scalar/local_flux_purity.py) · [YMTools.lean](../math_tools/lean/YMTools.lean)

Lean　`YMTools.eight_sector_projection`

对照　[de Forcrand、von Smekal，扭曲边界与电通量](https://arxiv.org/abs/hep-lat/0107018) · [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562) · [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)

### mesoscopic · 尺度反检验，过短的时间圆容纳很多激发

**性质**　工作稿中的适用范围障碍

**所需假设**　真实各向同性弱裸耦合 SU(2)，三个空间周期 ≥β^(1/20)，n=⌊β^α⌋，0<α<1/20。

**可得结论**　任意固定缩放正能窗 [A/n,B/n] 含增长的态数，时间步数 O(n) 的热纯度趋零。其物理时长趋零。

**待补或适用边界**　这个窗口约束选尺度的方法；固定正物理时长或对数增长的物理时长需另作分析。

原稿　[mesoscopic_thermal_count.md](../scalar/mesoscopic_thermal_count.md) · [replica_block_transfer.md](../scalar/replica_block_transfer.md)

代码与证书　[mesoscopic_thermal_count.py](../scalar/mesoscopic_thermal_count.py)

对照　[Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

### phase-test · 指定纯相的质量壳、移位热动量和真空时间矩判据

**性质**　研究工作稿中的谱判据与双向检验

**所需假设**　两体质量壳判据使用同一纯相中稠密局域时间差词的谱、两簇的同相因子化及能动量谱条件。移位判据在原等边 Wilson 圆上固定两个轴向物理移距，先在每个物理盒细化，再按原提取增加盒长 P。时间矩使用同一物理 h 和同一真空去零能源；全谱上界取稠密族的固定正权聚合。

**可得结论**　两体壳量 Jᵢ(M)=0 当且仅当该相的谱阈值 Δᵢ≥M/2。若两个移位配分比的混合亏量 1−2R₁₀+R₁₁ 在原提取上有物理指数 m>0，则各支撑相 Δᵢ≥m。相邻片字符投影另有整圆倾斜判据。Jacobi 枢轴和离散 Hardy 窗口给真空转移缺陷的双向检验。固定 0<a<1，若反射平方 Yₙ=∫Tₙ(2x/a−1)²dμ/∫dμ 沿无界子列至多亚指数增长，则 Δ≥−log(a)/h。有限阶的正下界也可证明候选边之上的谱权严格为正。依赖局域剪切阈和 Ward 归一的点 T00，指定相全部谱可由单源门槛检验，十二次固定时间差的连续符号已核验到四十二阶。对一次时间差的能量密度，预算 C=533/500 下的方程 (1−2X)u=v 等价于所有阶的显式时间矩阵半正定，159 阶真实试解相对残差小于 0.750%，明确无隙壳权对照中任何试解均大于 0.730%。同相点迹组合 K=CΘ(32h)−CΘ(16h)/2048 为正时，所有试解的残差下端为 min(1,K/‖v‖²)/(32√C)，且 Δ<11log(2)/(16h)。物理倍距路线将整个时距区间的质量壳方差控制化成三个时距的两条原场线性不等式，可联合选择质量平方中心和有理尺规。逐相真实迹的短距展开保证能量密度和时间无迹源在某个固定缓冲、任意小起始时距有运动学修正比大于任意预定的 c<4。

**待补或适用边界**　两体壳量的精确零、混合亏量的物理指数及倾斜均值下界均待证明。时间矩路线需对固定物理 h 的真实稠密源控制一个无界阶数子列的正平方，或给出全阶窗口预算。用点 T00 的 n=4k、时间差 k 方案，另须沿无界子列控制真实平方的 2n 次根不超过 4/3。新单源方程需在某个固定的较长物理 h 上由原 Wilson 动力学上控全阶对偶代价，或在同一相无界的一列 h 上排除候选质量门槛。短距原场已排除有界解，热圆裸剪切与真空点场还要分别匹配。物理倍距线仍需在同一真空、同一缓冲的无界时距上取得与锚点相容的方差总预算。

原稿　[physical_phase_pressure.md](../scalar/physical_phase_pressure.md) · [local_word_density.md](../scalar/local_word_density.md) · [thermal_momentum_transport.md](../scalar/thermal_momentum_transport.md) · [mixed_center_iteration.md](../scalar/mixed_center_iteration.md) · [mixed_signed_circle_penalty.md](../scalar/mixed_signed_circle_penalty.md) · [mixed_character_blocks.md](../scalar/mixed_character_blocks.md) · [mixed_character_overlap.md](../scalar/mixed_character_overlap.md) · [mixed_character_memory.md](../scalar/mixed_character_memory.md) · [casimir_transfer_hardy.md](../scalar/casimir_transfer_hardy.md) · [lorentz_jacobi_tail.md](../scalar/lorentz_jacobi_tail.md) · [shear_gap_transfer.md](../scalar/shear_gap_transfer.md) · [energy_gap_square.md](../scalar/energy_gap_square.md) · [energy_transfer_range.md](../scalar/energy_transfer_range.md) · [energy_range_dual.md](../scalar/energy_range_dual.md) · [energy_range_affine.md](../scalar/energy_range_affine.md) · [energy_casimir_doubling.md](../scalar/energy_casimir_doubling.md) · [casimir_dyadic_drift.md](../scalar/casimir_dyadic_drift.md) · [casimir_fixed_ruler.md](../scalar/casimir_fixed_ruler.md) · [ward_diagonal_density.md](../scalar/ward_diagonal_density.md) · [ward_casimir_shear.md](../scalar/ward_casimir_shear.md) · [dyadic_thermal_single_link.md](../scalar/dyadic_thermal_single_link.md)

代码与证书　[physical_phase_pressure.py](../scalar/physical_phase_pressure.py) · [HalfPeriodParity.lean](../scalar/HalfPeriodParity.lean) · [CenterCurvature.lean](../scalar/CenterCurvature.lean) · [tool.py](../math_tools/tool.py) · [check_paired_wilson.py](../math_tools/check_paired_wilson.py) · [casimir_transfer_hardy.py](../scalar/casimir_transfer_hardy.py) · [YMTools.lean](../math_tools/lean/YMTools.lean)

Lean　`YMTools.tilt_chord_budget`、`YMTools.casimir_relative_margin`、`YMTools.hardy_window_telescope`、`YMTools.jacobi_pivot_square`、`YMTools.schur_ratio_bound`、`YMTools.square_tail_weight`、`YMTools.range_two_squares`、`YMTools.range_five_moments`、`YMTools.source_curvature_step`、`YMTools.source_surplus_doubling`、`YMTools.wilson_equal_time_peak`、`YMTools.mass_variance_from_moments`、`YMTools.mass_square_trial`、`YMTools.midpoint_defect_bound`、`YMTools.diagonal_offset_variance`、`YMTools.anchor_block_exists`

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf) · [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727) · [Neal，退火重要性抽样的中间分布](https://glizen.com/radfordneal/ais-pub.abstract.html) · [mathlib，实指数的二次下界](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Complex/Exponential.html#Real.quadratic_le_exp_of_nonneg) · [Miclo，带权离散 Hardy 不等式，命题 1](https://perso.math.univ-toulouse.fr/miclo/files/2012/04/Hardy.pdf) · [Webb 与 Olver，Jacobi 算子的谱测度和计算](https://link.springer.com/article/10.1007/s00220-021-03939-w) · [SpectralMeasures.jl，结构化自伴算子的谱测度](https://github.com/JuliaApproximation/SpectralMeasures.jl) · [Lasserre，用矩阵矩的广义特征值逼近谱支撑](https://arxiv.org/abs/1011.0138) · [Douglas，算子值域、分解与有界二次型](https://doi.org/10.1090/S0002-9939-1966-0203464-1) · [Prékopa，对数凹测度及函数的边际](https://acta.bibl.u-szeged.hu/14411/) · [Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925)

整理后发生变更或尚未登记　[energy_gap_square.md](../scalar/energy_gap_square.md) · [energy_range_affine.md](../scalar/energy_range_affine.md) · [tool.py](../math_tools/tool.py)

### limit-counterexample · 有限真空隙与钉端收缩仍可丢失到极限

**性质**　工作稿中的正转移反例

**所需假设**　工作稿中的显式非 Wilson 张量积转移，按固定周期先细化、再令体积趋无穷。

**可得结论**　各有限系统的真空隙恒为 1，同时存在统一的桥收缩，所取极限有趋零的正能量。可用来检验省略热权或场匹配的拼接。有质量的独立站模型在扩盒时逐块取模可丢失全部衰减指数，保留前层符号的双臂递推仍有正指数。同样的退化也出现在先细化再扩盒、质量已知的自由相对论标量场上。另一个四维标量对照中，各个有隙相的混合态与单个无隙广义自由场的全部基本场两点函数相同。相平均见证的均值下界 M>0 与同相二阶矩上界 S 给出有低能谱的相所占概率下界 M²/S。

**待补或适用边界**　这些对照均需另行核实目标 Wilson 测度上的估计。逐阈值检测时必须固定相分解测度。两团观测独立重抽相所得的二阶数据会抹去相间波动。

原稿　[bridge_phase_transfer.md](../scalar/bridge_phase_transfer.md) · [mixed_character_memory.md](../scalar/mixed_character_memory.md) · [mixed_character_free_field.md](../scalar/mixed_character_free_field.md) · [thermal_local_spectral_window.md](../scalar/thermal_local_spectral_window.md)

代码与证书　[bridge_phase_transfer.py](../scalar/bridge_phase_transfer.py) · [tool.py](../math_tools/tool.py)

Lean　`YMTools.phase_coverage_atom`、`YMTools.phase_coverage_finite`

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Dütsch 与 Rehren，广义自由场](https://arxiv.org/abs/math-ph/0209035)

整理后发生变更或尚未登记　[tool.py](../math_tools/tool.py)

### sampling · Wilson 格的端点探针、条件均方与双臂留存

**性质**　有限格统计证据和经 Lean 核验的条件不等式

**所需假设**　固定同一 Wilson 圆的参考片和两端。端点字典的系数由训练样本冻结，在独立样本上计算 B(c)=cᵀm−cᵀMc/2。带内均方 Dₘ 使用条件平稳的起点、自伴热浴和 2m 步相关。早期 6³×24 复测另使用两组独立系综及单一标量方环。 双短臂阶段以同一元组固定两侧端点、参考片和分支，各臂独立抽取完整的精确前驱标记。

**可得结论**　端点读数给绝对损失 Δ 的下界。若 0≤d≤1、L≤Δ、u≤U 且 d(U+L)≤L，则 d(u+Δ)≤Δ。带内热浴给完全条件平均分母 D*≤Dₘ，与中心残余协方差界合用可提高绝对损失的下界。6⁴ 上八次内扫使同批试场分母下降 3.999%±0.060%（一倍工作标准误）。匹配细盒的留出样本中，四项端点字典比原方环多检出 0.0001580±0.0000448 的绝对损失。早期 32 链、6144 个外构型的两组主对比也均通过。固定每臂提议数即可夹住下一段的留存比。有限有理端点律的区间和低活率造成的宽度经 Lean 核验。orbit-merge 计算普通平移轨道桥上可连续应用的单臂留存上端。在同盒短圆工作事件上，三个等厚块中第三块的条件损失在粗、细格至少为 74.769565%、74.768462%。主控独立用中段正性将下端提高到 74.9335678003%、74.9310403739%。三盒共同工作事件上，所有容许 J≥1 的偶圆另有真实留存 h_J≤min(1,38·0.656^(2⌊(J−1)/2⌋))。

**待补或适用边界**　内扫次数属于数值条件积分。把总体下界用作物理输入需要相同几何、同时成立的误差界及沿细化和扩盒的控制。六格所得探针增益向扩大五格盒的迁移仍待检验。深层留存可由普通两段轨道桥中的条件切换量控制，跨格距和物理体积的统一界仍待证明。对带内裸基本面，积分四条链接给 H₀/2 ≤ Var(两端预测) ≤ Var(四边外部预测)。wilson-face-moments 对一个实际外场的条件一、二阶矩作有理包围。12³×6 旧档上四边外部预测方差的样本值为 0.00456987。在 β=2.299188、2.510363 及周期至少四的原格上，扩入一条相邻时间边使该外部预测方差严格减少超过 10⁻¹⁸³⁵，一致于体积。重整化插入和各物理层的相对方差损失仍需估计。exchange-parity 核验双副本活动方程对有符号插入的约束。

原稿　[iterated_measurement.md](../scalar/iterated_measurement.md) · [mixed_fixed_circle.md](../scalar/mixed_fixed_circle.md) · [mixed_band_mean_force.md](../scalar/mixed_band_mean_force.md) · [mixed_band_bridge_relax.md](../scalar/mixed_band_bridge_relax.md) · [mixed_endpoint_dictionary.md](../scalar/mixed_endpoint_dictionary.md) · [mixed_odd_wilson.md](../scalar/mixed_odd_wilson.md) · [mixed_odd_translation.md](../scalar/mixed_odd_translation.md) · [mixed_odd_sign_transfer.md](../scalar/mixed_odd_sign_transfer.md) · [mixed_odd_replica.md](../scalar/mixed_odd_replica.md) · [mixed_odd_cross_witness.md](../scalar/mixed_odd_cross_witness.md) · [mixed_odd_deeper_slice.md](../scalar/mixed_odd_deeper_slice.md) · [mixed_odd_majority.md](../scalar/mixed_odd_majority.md) · [mixed_odd_forest_bridge.md](../scalar/mixed_odd_forest_bridge.md) · [mixed_odd_paired_blocks.md](../scalar/mixed_odd_paired_blocks.md) · [mixed_odd_absolute_floor.md](../scalar/mixed_odd_absolute_floor.md) · [mixed_odd_paired_terminal.md](../scalar/mixed_odd_paired_terminal.md) · [paired_survival_orbit_kernel.md](../scalar/paired_survival_orbit_kernel.md) · [wilson_exchange_parity.md](../scalar/wilson_exchange_parity.md)

代码与证书　[iterated_measurement.py](../scalar/iterated_measurement.py) · [iterated_measurement.cpp](../scalar/iterated_measurement.cpp) · [CenterCurvature.lean](../scalar/CenterCurvature.lean) · [OddSignTransfer.lean](../scalar/OddSignTransfer.lean) · [YMTools.lean](../math_tools/lean/YMTools.lean) · [Audit.lean](../math_tools/lean/Audit.lean) · [tool.py](../math_tools/tool.py) · [check_paired_wilson.py](../math_tools/check_paired_wilson.py) · [paired_survival_orbit_kernel.py](../scalar/paired_survival_orbit_kernel.py) · [wilson_exchange_parity.py](../scalar/wilson_exchange_parity.py) · [wilson_exchange_parity_results.json](../scalar/wilson_exchange_parity_results.json)

Lean　`YMTools.band_witness_gain`、`YMTools.endpoint_relative_budget`、`YMTools.circle_change_budget`、`YMTools.circle_loss_product`、`YMTools.replica_error_budget`、`YMTools.capped_retry_identity`、`YMTools.capped_arm_bounds`、`YMTools.paired_law_bounds`、`YMTools.paired_tail_width`、`YMTools.offcenter_mismatch_budget`、`YMTools.orbit_weighted_square`、`YMTools.third_survival_budget`、`YMTools.exchange_flip_cancellation`、`YMTools.exterior_variance_split`、`YMTools.independent_redraw_square`

对照　[Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014) · [Gaugefields.jl，SU(2) 热浴回归用例，固定提交](https://github.com/akio-tomiya/Gaugefields.jl/blob/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a/test/heatbath_su2_regressions.jl) · [Kalligiannaki 等，条件平均力的变分刻画](https://arxiv.org/abs/1504.02152) · [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727) · [Hoeffding，独立有界变量的有限样本指数界](https://doi.org/10.1080/01621459.1963.10500830) · [SciPy 1.11.4，超几何分布的固定实现](https://github.com/scipy/scipy/blob/5e4a5e3785f79dd4e8930eed883da89958860db2/scipy/stats/_discrete_distns.py#L451-L481) · [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562) · [Barker，有限标签切换的接受规则](https://doi.org/10.1071/PH650119) · [Hasenbusch，交换团簇的连通两点函数估计](https://arxiv.org/abs/1512.02491) · [Duncan 与 Schweinhart，Potts 格点规范关联的拓扑公式](https://arxiv.org/abs/2607.02434v2)

整理后发生变更或尚未登记　[mixed_odd_wilson.md](../scalar/mixed_odd_wilson.md) · [mixed_odd_translation.md](../scalar/mixed_odd_translation.md) · [mixed_odd_sign_transfer.md](../scalar/mixed_odd_sign_transfer.md) · [wilson_exchange_parity.md](../scalar/wilson_exchange_parity.md) · [Audit.lean](../math_tools/lean/Audit.lean) · [tool.py](../math_tools/tool.py)

### uv-point-anchor · 第 323 阶段 · 点能量短距锚点和质量平方读数

**性质**　逐相连续场推导，有理幂律对照

**所需假设**　正能、守恒应力的类时壳表示及原相 OPE 上下界。质量导数次数 k 固定，选定 t 后冻结 b=t/32，在 t、2t 和后续传播用同一读者。

**可得结论**　T₀₀ 或 Y=T₀₀−Θ/4 的原点源有各相共用的任意短尺度使 A=[C_b(t)/C_b(2t)]·[(t+b)/(2t+b)]⁸>3.37。T₀₀ 的单一类时壳允许对每个原始时距用 ∂²+7∂/u 精确读取一次 S=H²−P² 插入。

**正向衔接**　把锚点及同源 C、B、D 送到点源 Casimir 漂移。若此前已证明所有后续固定物理倍距段的质量方差预算与该锚点相容，就可给正谱底。

**怀疑派核查**

- 检查 OPE 的各相余量能否选择共同的 t；有理参照只是幂律基准，逐相传递另有证明。
- 系数 7/u 要用各项自己的分离时距，仅适用于已经匹配的点 T₀₀ 单壳幂。Y 的其余壳幂有不同系数。
- k≥1 时零锥被去掉。报告全谱下界须保留正类时剪切谱的探针覆盖，并用同一重新加权源支付尾部预算。

**反例或否证条件**

- 无隙幂律 W(u)=u⁻⁸、同一 b=t/32 给 A≈3.372767767，足以推翻从锚点单独定隙的推论。原场上同一固定源的一个严格预算违例可否证所选的共同预算。

**复算入口**

- `python3 -B -m scalar.uv_rest_anchor` 核对调整后的锚点和有理夹逼。
- `python3 -B -m math_tools.check_stage_cards 323` 用纯有理幂律重算无隙对照。

**待补或适用边界**　原 Wilson 点应力分量的格点相对归一及固定物理源上的无界尾预算。

原稿　[uv_point_anchor.md](../scalar/uv_point_anchor.md)

代码与证书　[uv_rest_anchor.py](../scalar/uv_rest_anchor.py) · [check_stage_cards.py](../math_tools/check_stage_cards.py)

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Prékopa，对数凹测度及函数的边际](https://acta.bibl.u-szeged.hu/14411/)

### rest-diagonal-anchor · 第 324 阶段 · 静止时空对角应力、双通道谱和倍时锚点

**性质**　原连续读者的解析推导，另有三盒裸场整链对照

**所需假设**　原构造固定的应力截面，配对 D=J₄₄−J₁₁。先固定物理涂抹窗 R，按原顺序细化、扩盒并取得真空配对，之后 R→∞，最后长时间。

**可得结论**　静止质量律为 dβ/(2m)，dβ=dρΘ/9+4dσ/3，所见谱底满足 Δ≤m*≤m₂≤2Δ。一次差在各相共用的任意短尺度可取 b=t/32，C_b(t)/C_b(2t)>104。

**正向衔接**　把同一静止读者交给第 326 阶段的整段质量方差行或第 327 阶段的 Ward 长距重叠。证明 m*>0 后才能用 m*/2 给全谱下界。

**怀疑派核查**

- 核对 Wick 符号使 D 对应 T₀₀+T₁₁，及静止谱的迹、剪切归一和对指定相的匹配。
- 44/11 两分量的格点代表须按固定截面识别。旧档裸量的缓冲 b=t=ℓ、归一及误差与 104 的原场读数各有自己的条件。

**反例或否证条件**

- 无隙 W(u)=u⁻⁵ 的质量密度正比 m⁴ dm，低质量 Ward 逆矩有限，且同一 b/t=1/32 的比值约 104.17032，否证锚点或逆矩单独定隙。

**复算入口**

- `python3 -B -m scalar.uv_rest_anchor --anchor 5 1/32` 核对参照精确比值。
- `python3 -B -m math_tools.check_stage_cards 324` 检查无隙参照；恢复归档且装有 NumPy、SciPy 时运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.rest_diagonal_archive` 复算 36 条整链。

**待补或适用边界**　原截面的有限格环系数和体积一致的长距动力学。旧档的统计精度未得到原场正锚点的实格见证。

原稿　[uv_rest_anchor.md](../scalar/uv_rest_anchor.md) · [rest_diagonal_archive.md](../scalar/rest_diagonal_archive.md)

代码与证书　[rest_diagonal_archive.py](../scalar/rest_diagonal_archive.py) · [uv_rest_anchor.py](../scalar/uv_rest_anchor.py) · [check_stage_cards.py](../math_tools/check_stage_cards.py)

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Dütsch 与 Rehren，广义自由场](https://arxiv.org/abs/math-ph/0209035)

### uv-variance-floor · 第 325 阶段 · 固定缓冲下的紫外质量方差必要下界

**性质**　原连续场的必要条件和精确谱对照

**所需假设**　在每个 [t,t^θ] 内冻结同一 0<b(t)≤at、差分阶与读者；0<θ<1。额外剪切缓冲固定为正。点 T₀₀ 的质量结论使用单一壳内方差上界。

**可得结论**　每个足够短的静止一次差窗口，sup s²Var_s(m)≥7−o(1)。点 T₀₀ 一次差为≥2−o(1)。固定缓冲静止读者在 b/t=1/32 的起点标定约 6.222189006。

**正向衔接**　用三个同源时刻的方差下端淘汰过紧的第 326 阶段预算，或改走第 327 阶段仅从充分晚的尺度要求上界的路线。

**怀疑派核查**

- 区分起点方差、窗口上确界和晚时尾预算。检查时间用固定参考物理长度无量纲化，且整窗没有改变 b。
- 确认静止时 E=m；点读者先控 Var(E)，再扣除同壳运动学方差。用额外剪切缓冲时要复查类时支撑保留。

**反例或否证条件**

- 无隙 W(u)=u⁻⁵ 在起点给 6.222189006，冻结 b 后在 s/b→∞ 给 7，推翻从起点把 γ<7 传播到全窗的规则。原场三读数下端若已超过拟报 γ，也可直接否证该窗口上界。

**复算入口**

- `python3 -B -m scalar.uv_rest_anchor` 核对起点。
- `python3 -B -m math_tools.check_stage_cards 325` 精确比较同一 b 的起点和后续时刻；真实场三读数公式见原稿式 (3)。

**待补或适用边界**　必要下界用于筛选证书；它对晚时尾的原 Wilson 上界没有给定值。

原稿　[rest_buffered_shear.md](../scalar/rest_buffered_shear.md) · [uv_variance_floor.md](../scalar/uv_variance_floor.md)

代码与证书　[uv_rest_anchor.py](../scalar/uv_rest_anchor.py) · [check_stage_cards.py](../math_tools/check_stage_cards.py)

对照　[Prékopa，对数凹测度及函数的边际](https://acta.bibl.u-szeged.hu/14411/) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)

### rest-variance-endpoints · 第 326 阶段 · 独立端点中心的整段方差证书

**性质**　正谱插值推导、有理单副本行和越界对照

**所需假设**　同一正静止谱 C、同一 b 和差阶 n；0<u<v，中点 w=(u+v)/2，C(w)>0。两个端点分别可选 0<δₓ<x、pₓ>0 和正尺规。原始分离与热圆匹配须同时成立。

**可得结论**　用 V=CC″−(C′)²。若 w⁴ C(v)²V(u)≤γ v² C(w)⁴ 且 w⁴ C(u)²V(v)≤γ u² C(w)⁴，则整个区间 s² Var_s(m)≤γ。正有限差和两组有理尺规把两条预算各转为一条单副本线性行。

**正向衔接**　把各段 γ 送入第 327 阶段的邻段权重公式；逐段原 Wilson 端点行必须有同时有效的非正上端。

**怀疑派核查**

- 核对 V 和 C²/s² 的对数凸性所使用的正谱。端点行须共享中点、同源联合界和相同时间单位；放宽为原 Wilson 区间要同时支付格点、热回绕和重整化误差。
- 两个单副本线性行只是各自足够；某组尺规失败可再找联合界或更合适尺规，或用原始正双副本量直接验证。

**反例或否证条件**

- 两质量 C(s)=2⁻ˢ+512·4⁻ˢ 在 [1,17] 两端 s²Var_s(m)<1，中点 9 处 >1。它推翻只看原始端点方差的办法；本卡的含中点乘积证书会排除这类反例。

**复算入口**

- `python3 -B -m scalar.rest_variance_endpoints` 核对 10 个固定源算例及可分别选中心的联合区间。
- `python3 -B -m math_tools.check_stage_cards 326` 用有理界核查两质量中点超预算；编译原始 W 系数的参数见 `python3 -B -m scalar.rest_variance_endpoints --help`。

**待补或适用边界**　对原 Wilson 长距同一静止应力源证两条线性行在无界倍距段同时成立。

原稿　[rest_variance_endpoints.md](../scalar/rest_variance_endpoints.md)

代码与证书　[rest_variance_endpoints.py](../scalar/rest_variance_endpoints.py) · [check_stage_cards.py](../math_tools/check_stage_cards.py)

对照　[Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925) · [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

### ward-overlap-tail · 第 327 阶段 · Ward 逆矩与临界重叠尾判据

**性质**　静止连续谱充分条件、热圆保护及固定小耦合盒定理

**所需假设**　固定 b,n,t₀,h 的同一真空静止源，c(s)=C(t₀+s)/C(t₀)，sⱼ=2ʲh。p=2n+3，低端 Ward 逆矩给 Σⱼ 2^(pj)c(sⱼ)<∞。尾包络用正对数凹 wⱼ、Σ1/wⱼ₊₁=∞、log wⱼ=o(2ʲ)。

**可得结论**　若充分晚的全部 j 有 Rⱼ=c(2sⱼ)/c(sⱼ)²≤D·2^(pj)wⱼ 且 D<∞，则 m*≥−log Zⱼ/sⱼ>0 对某个 Zⱼ=2ᵖD wⱼ₊₁2^(pj)c(sⱼ)<1 成立。可取 wⱼ=(j+1)Hⱼ₊₁。也可证 κⱼ=Rⱼ₊₁/Rⱼ≤2ᵖwⱼ₊₁/wⱼ，或者在全部充分晚方差段给出 γ≤p。

**正向衔接**　把重叠三时刻、三倍距曲率的有理尺规送第 328 阶段编译。原源的谱阈换成全谱下界时再用静止读者的剪切覆盖。

**怀疑派核查**

- 检查逆矩属于匹配后的同一正真空谱。全部充分晚 j、固定 t₀,b,n 和可控的共同 D 是平方递推所需的量词。要从某个 Zⱼ<1 给数值下界，必须已覆盖它之后的全部步。
- 真空负行须结算反向热支并核对两弧与激发态匹配。固定盒小耦合的 R、κ≤10/3 使用 β≤10⁻¹²(L³)⁻² 的范围，须另证体积与细化所需的统一动力学。

**反例或否证条件**

- 满足逆矩的无隙低端密度 m^(p−1)/[log(1/m)(log log(1/m))^(1+ε)] 产生 Rⱼ 量级 2^(pj)·j(log j)^(1+ε)，否证把窗口再放宽一个正对数幂仍可定隙。
- 严格有隙的对数周期阈密度能无限次不满足局部 κ 门槛，否证把局部充分界当成必要条件。两能级热圆可在同一尺规把向上支正值翻成负值。

**复算入口**

- `python3 -B -m scalar.ward_overlap_checks` 核对谐和尺规、热回绕反号和两种保护条件。
- 低端密度及有隙对数周期逆向对照按原稿的 Laplace 积分复算，小耦合参数代入见固定盒原稿。

**待补或适用边界**　原生产耦合、原截面、连续及扩盒极限上的全尾共同上界。

原稿　[ward_overlap_tail.md](../scalar/ward_overlap_tail.md) · [rest_overlap_strong_box.md](../scalar/rest_overlap_strong_box.md)

代码与证书　[ward_overlap_checks.py](../scalar/ward_overlap_checks.py)

对照　[十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

### ward-overlap-wilson · 第 328 阶段 · 三盒 Wilson 重叠与曲率行的系统审计

**性质**　有理有限盒证书、截断松弛反例及三盒整链统计

**所需假设**　固定 t₀=b=s₀=ℓ、n=1；用零空间动量裸对角方环比较两档生产耦合的三个盒。真正应用需匹配原重整化截面、同一正真空谱及原极限。

**可得结论**　117 个预定组合中 71 行有两条严格自由弧，14 行在存在非零热能差时有确定反号。四个生产耦合的单锚点线性松弛均有严格正的有理可行点。三盒联合整链工作椭球均严格含原点。

**正向衔接**　单点旧见证已用反射正行排除，可复用相同检验寻找全空间残余正可行点违反的 Gram 约束或附加环方程。再检验上端是否严格降低、是否能在固定物理尺度沿原极限传递。

**怀疑派核查**

- 对每行检查两个弧长、原始插入和折叠系数，保留原始归一。区分热圆符号障碍、线性松弛的可行点以及带误差的真实构形读数。
- 观测量是裸场。若换剪切扇区、热圈或基底，重做相对混合、物理匹配与共同误差，避免把固定单尺规的反号当作重叠积不等式反号。

**反例或否证条件**

- 12ℓ 圆上 K=64、z=1/16 的 κ 行折叠为 C(2)/8+C(3)>0，否证该尺规在这个热圆取非正。
- W(k)=128⁻ᵏ+2⁻²⁰⁰/(1+k)⁴ 是可复算的无隙谱，锚点近 128，最初三级两行全过，第四级曲率违例。截断正可行点还否证只靠该批等式和热浴半径即可推出非正目标。

**复算入口**

- `OPENBLAS_NUM_THREADS=1 python3 -B -m math_tools.check_stage_cards 328` 只读地核对保存的 117/71/14、符号折叠、无隙前缀和八组单点有理证书。
- 恢复公开档案后，在独立副本运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.ward_overlap_attack.attack` 重建三盒表，运行 `python3 -B -m scalar.ward_overlap_attack.local_sd` 重建单点环证书。两条重建命令写入副本的结果文件。

**待补或适用边界**　从原截面和生产耦合站稳一条真正长距符号，并证明该动力学约束可沿无界深度及原极限传播。

原稿　[REPORT.md](../scalar/ward_overlap_attack/REPORT.md) · [rows.json](../scalar/ward_overlap_attack/rows.json) · [WARD_OVERLAP_RETURN.md](../WARD_OVERLAP_RETURN.md)

代码与证书　[attack.py](../scalar/ward_overlap_attack/attack.py) · [local_sd.py](../scalar/ward_overlap_attack/local_sd.py) · [local_loops.json](../scalar/ward_overlap_attack/local_loops.json) · [local_loop_certificates.json.gz](../scalar/ward_overlap_attack/local_loop_certificates.json.gz) · [check_stage_cards.py](../math_tools/check_stage_cards.py)

对照　[Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925) · [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)

## 外部原始材料的用途

- 给定正质量壳上的运动学涨落上界，和质量壳间通过原场配对估计的涨落合并。 [Prékopa，对数凹测度及函数的边际](https://acta.bibl.u-szeged.hu/14411/)
- 在单源循环空间上，由所有多项式的有界线性泛函得到预算内解。有限负二次型排除一个候选能量。 [Douglas，算子值域、分解与有界二次型](https://doi.org/10.1090/S0002-9939-1966-0203464-1)
- 带权路径最优常数与累积质量乘尾电阻之比在 1 至 4 之间。真空转移的路径系数需由原场矩求出。 [Miclo，带权离散 Hardy 不等式，命题 1](https://perso.math.univ-toulouse.fr/miclo/files/2012/04/Hardy.pdf)
- 用谱测度与 Jacobi 矩阵的对应构造有隙、无隙及共享任意长前缀的对照。 [Webb 与 Olver，Jacobi 算子的谱测度和计算](https://link.springer.com/article/10.1007/s00220-021-03939-w)
- 可用于常系数尾部的独立模型对照。Wilson 真场的尾部需要单独控制。 [SpectralMeasures.jl，结构化自伴算子的谱测度](https://github.com/JuliaApproximation/SpectralMeasures.jl)
- 提供有限时间平移子空间的矩判据。项目另做有理联合区间核验及反向试词提取。 [Lasserre，用矩阵矩的广义特征值逼近谱支撑](https://arxiv.org/abs/1011.0138)
- SU(2) 单迹环方程为线性闭合方程，可为选定的有限反射配对寻求上下界。时距、词长和原极限的统一性仍需证明。 [Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925)
- 以副本交换条件平均去除可翻转的得分。连续规范格上的面权分解由本项目逐面验证。 [Hasenbusch，交换团簇的连通两点函数估计](https://arxiv.org/abs/1512.02491)
- 参照离散规范群中 Wilson 关联与拓扑事件的联系。此处二元约束来自两份 SU(2) 原场的交换标记。 [Duncan 与 Schweinhart，Potts 格点规范关联的拓扑公式](https://arxiv.org/abs/2607.02434v2)
- 在阶三等概率提议另一个移位时，平衡接受概率给出轨道平均单臂损失系数。 [Barker，有限标签切换的接受规则](https://doi.org/10.1071/PH650119)
- 对钉边后链接应用单点比较，求从输出首次到达历史的影响路径和。 [Rebeschini 与 van Handel，Gibbs 测度比较定理，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8)
- 用信道总变差直径控制任意输入先验下的最大相关平方。 [Polyanskiy 与 Wu，强数据处理不等式，定理 1 与式 (9)](https://arxiv.org/pdf/1508.06025#page=5)
- 用正的质量谱测度构造局域自由场叠加，并由 Wick 规则确定其高阶关联。 [Dütsch 与 Rehren，广义自由场](https://arxiv.org/abs/math-ph/0209035)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
- 用条件期望作粗变量上的正交投影，可对照 Wilson 带中将作用力对内部链接积分的步骤。 [Kalligiannaki 等，条件平均力的变分刻画](https://arxiv.org/abs/1504.02152)
- 取两端指数 1 与 4、权重 2/3 与 1/3 得到二阶矩插值。可对照本包在有限有理谱上的纯多项式证明。 [mathlib，有限非负实谱矩的 Lyapunov 对数凸性](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/MeanInequalities.html#Real.lyapunov_inequality_of_nonneg)
- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
- 给定其余站点的两块相关比较和边缘化。将所得静态比较应用于真实 Wilson 时间核才得到项目的拼接。 [Leake、Li，区块动力学定理 3](https://arxiv.org/html/2611.05228v1#S1.SS2)
- 比较独立乘积中的最大相关，对照最坏端面范数。 [Peyre，最大相关的张量化](https://arxiv.org/abs/1004.1602)
- 单侧平方 Hellinger 链式不等式，前缀按第一个联合律采样，常数 7。 [Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28)
- 比较 SU(2) 墙回路迹坐标和取向信息。 [Florentino，二阶矩阵的同时共轭不变量](https://arxiv.org/abs/math/0603049)
- 分扇区计算转移谱的外部做法。 [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562)
- SU(2) 通量扇区与扭曲配分函数的离散 Fourier 关系。 [de Forcrand、von Smekal，扭曲边界与电通量](https://arxiv.org/abs/hep-lat/0107018)
- 与固定外层、内部重复更新的取样方法对照。 [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014)
- 独立实现的核和归一约定可供复核，接入测量前须对齐 beta、面迹与几何。 [Gaugefields.jl，SU(2) 热浴回归用例，固定提交](https://github.com/akio-tomiya/Gaugefields.jl/blob/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a/test/heatbath_su2_regressions.jl)
- 候选补充工具。有限回路方程和正性可夹逼已选回路的期望。 [Kazakov、Zheng，有限 N 的格点回路 bootstrap](https://arxiv.org/abs/2404.16925)
- 候选补充工具。比较局域有效作用和尺度误差，应用到当前带墙条件测度需另证一致估计。 [Bałaban，小场四维重整化](https://www.researchwithrutgers.org/en/publications/renormalization-group-approach-to-lattice-gauge-field-theories-i-/)
- 两体壳卷积的运动学归一，可独立检查固定质量核。 [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)
- 对同一端点对的分子与共同活率作差。以独立外层端点对为单位，对真留存比使用两个单侧界。 [Hoeffding，独立有界变量的有限样本指数界](https://doi.org/10.1080/01621459.1963.10500830)
- 对照在 k 个活签中无放回取一对时异号的概率。独立重抽本身的律由项目的 Wilson 正桥给出。 [SciPy 1.11.4，超几何分布的固定实现](https://github.com/scipy/scipy/blob/5e4a5e3785f79dd4e8930eed883da89958860db2/scipy/stats/_discrete_distns.py#L451-L481)
- 比较沿一列中间分布估计配分的方法。此项目的逐层单侧证书要求各自倾斜律上的总体均值下界。 [Neal，退火重要性抽样的中间分布](https://glizen.com/radfordneal/ais-pub.abstract.html)
- 取 x=hY≥0，把实指数估计接到这里的有序环弦界。 [mathlib，实指数的二次下界](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Complex/Exponential.html#Real.quadratic_le_exp_of_nonneg)

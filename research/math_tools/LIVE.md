# 主控研究动态

主索引最新编号为**三百二十八**，共收录 328 个已编号阶段和 499 份研究稿。日期来自源文件或公开源。直接共引或引用给出候选组合，命题的适用范围见专项工具。

[可调用的数学工具](TOOLS.md) · [命令和复核方法](README.md)

从项目根目录运行 `python3 -B math_tools/tool.py stage`，可读出最新编号的工具、Lean 定理及待证输入。命令末尾可接任意已收录的阶段编号。

本阶段可直接查阅的路线　`python3 -B math_tools/tool.py route rest-ward-tail`

近六个已有阶段记录、尚待整理为工具卡的编号　三百零九、三百一十二、三百一十三、三百一十五、三百一十六、三百一十七

## 最近改动的研究稿

### [Four-dimensional Wilson Yang–Mills research snapshot](../SNAPSHOT.md)

2026-12-02 16:44 UTC · 未在阶段表中单列

The

原稿小节　Reading and verification

已有工具　本稿尚未单列。原稿直接引用相关工具的材料　ward-overlap-tail

原稿引用　[Clay problem description](https://www.claymath.org/yangmills/) · [October construction and assessments](https://github.com/yang-mills-group/YM) · [Frozen baseline and data assets](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/research-snapshot-2026-12-02)

### [主控返回清单 · 2026-12-02](../WARD_OVERLAP_RETURN.md)

2026-12-02 16:43 UTC · 三百二十八

在周长 \(12\ell\) 处，\(K=64,z=1/16\) 的曲率行折叠为 \(C(2)/8+C(3)\)，对有非零热能差的读者严格为正。混合源的同一组时距上，三盒的整链均值联合工作椭球都包含原点；更密的尺规格点无法使该统计检验产生非正上端。裸源与 Ward 指定的有限格截面仍需匹配。各固定时距先在原家族细化、扩盒，之后才取空间投影极限及无界倍距。

原稿小节　原 Wilson 行与接收位置

已有工具　ward-overlap-wilson。原稿直接引用相关工具的材料　rest-variance-endpoints、ward-overlap-tail

关联代码　[attack.py](../scalar/ward_overlap_attack/attack.py) · [local_sd.py](../scalar/ward_overlap_attack/local_sd.py)

引用本稿的研究稿　[README.md](../README.md)

### [Ward 逆矩、临界重叠增长和热圆回绕](../scalar/ward_overlap_tail.md)

2026-12-02 16:43 UTC · 三百二十七

用固定 \(b,n,t_0\) 的静止时空对角差，或带额外固定剪切缓冲的读者。令 \(c(s)=C(t_0+s)/C(t_0)\)，\(p=2n+3\)，\(s_j=2^jh\)。归一谱 \(d\nu\) 在低质量端至多为 \({\rm const.}\,m^{2n-1}d\beta\)，故 Ward 的 \(\int_0^1m^{-4}d\beta<\infty\) 给 \(\int m^{-p}d\nu<\infty\)。写 \(Y_j=2^{pj}c(s_j)\)。因 \(\sup_{x>0}\sum_{j\…

原稿小节　带额外有理对数因子的充分界 · 把端点方差工具直接接入长距重叠 · 哪些热圆的线性行有回绕保护

已有工具　ward-overlap-tail。原稿直接引用相关工具的材料　phase-test、rest-diagonal-anchor、rest-variance-endpoints

原稿引用　[指数谱积分](https://dlmf.nist.gov/5.9.E1)

引用本稿的研究稿　[README.md](../README.md) · [SNAPSHOT.md](../SNAPSHOT.md) · [WARD_OVERLAP_RETURN.md](../WARD_OVERLAP_RETURN.md)

### [静止 Ward 重叠的三盒 Wilson 检验](../scalar/ward_overlap_attack/REPORT.md)

2026-12-02 16:43 UTC · 三百二十八

冻结 \(t_0=b=s_0=\ell,\ n=1,\ p=5\)，在 \(s=2^j\ell,\ j=0,1,2\) 检验三时距积和局部三倍距积。在普通周期 \(12^4,24^4,16^4\) 的 6,144 个原 Wilson 构形上，117 个预定几何、预算和有理尺规组合有 71 个保留两条严格自由弧。71 个带符号行的全空间 Wilson 确定上端均为正。三盒联合整链工作区间也均未给出非正上端。**其中 14 行可证明，一旦读者含有非零热能差，热圆上的带符号行就严格为正。** 这个结论指指定尺规，积条件还…

原稿小节　原场、裸场和热圆 · 两个带符号判据 · 全空间环方程和两弧确定界

已有工具　ward-overlap-wilson。原稿直接引用相关工具的材料　rest-diagonal-anchor、ward-overlap-tail

关联代码　[ir_reflection_cut.py](../scalar/ir_reflection_cut.py) · [rest_diagonal_archive.py](../scalar/rest_diagonal_archive.py) · [shear_wilson_archive_replay.cpp](../scalar/shear_wilson_archive_replay.cpp) · [attack.py](../scalar/ward_overlap_attack/attack.py)

原稿引用　[原家族指定的截面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L43-L49) · [截面选择的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L91-L99) · [Wilson 正转移构造](https://bib-pubdb1.desy.de/record/396349)

引用本稿的研究稿　[README.md](../README.md) · [WARD_OVERLAP_RETURN.md](../WARD_OVERLAP_RETURN.md)

### [OPE 对同一短距起点的尾预算也有下界](../scalar/uv_variance_floor.md)

2026-12-02 16:43 UTC · 三百二十五

固定一个原真空相、\(0<\theta<1\)、\(a>0\) 和参考物理长度（下式取为一）。从 \(t\downarrow0\) 出发，可以任意选 \(0<b=b(t)\le at\)，然后在每个区间 \([t,U]\) 内冻结这个 \(b\)，其中 \(U=t^\theta\)。取 \(n\ge1\) 次时间差。令 \(d=8+4k\) 对应点源 \(S^k T_{00}\) 或 \(S^kY\)，\(d=5\) 对应

原稿小节　三个固定传播读数即可检验有限窗口 · 两个尺度端点足以推出极限

已有工具　uv-variance-floor。原稿直接引用相关工具的材料　phase-test、uv-point-anchor、rest-diagonal-anchor

引用本稿的研究稿　[README.md](../README.md) · [rest_buffered_shear.md](../scalar/rest_buffered_shear.md)

### [从同一个无迹 Wilson 截面读取静止质量与短距倍时锚点](../scalar/uv_rest_anchor.md)

2026-12-02 16:43 UTC · 三百二十四

取原应力的一个欧氏对角差 \(J_{44}-J_{11}\)，第四轴为时间。它 Wick 转动到 \(D=T_{00}+T_{11}\)，容许共同负号。按相扣除真空。在每个原截断，对角差只使用一个固定局部截面乘以非零实数。以下先取固定空间涂抹的原连续真空极限，再扩大涂抹。原格上具体的短环系数仍需恢复或由包含它的基底覆盖。

原稿小节　静止读者同时覆盖迹和剪切 · 可以预先指定缓冲比例 · 固定源上的精准方差代价

已有工具　rest-diagonal-anchor。原稿直接引用相关工具的材料　phase-test

关联代码　[casimir_wilson_stencil.py](../scalar/casimir_wilson_stencil.py) · [uv_rest_anchor.py](../scalar/uv_rest_anchor.py)

原稿引用　[有限格 Wilson 正转移](https://doi.org/10.1007/BF01614090)

引用本稿的研究稿　[README.md](../README.md) · [rest_buffered_shear.md](../scalar/rest_buffered_shear.md) · [rest_diagonal_archive.md](../scalar/rest_diagonal_archive.md) · [rest_variance_endpoints.md](../scalar/rest_variance_endpoints.md)

### [点能量倍时锚点的固定宽度比例与质量导数](../scalar/uv_point_anchor.md)

2026-12-02 16:43 UTC · 三百二十三

记 \(S=H^2-\mathbf P^2\)，\(O=T_{00}\) 或 \(Y=T_{00}-\Theta/4\)。若使用固定整数 \(k\ge0\) 阶质量导数 \(S^k O\)，两点谱在每个类时壳乘以 \(s^{2k}\)，其中 \(s=m^2\)。时间缓冲为 \(b/2\)，一次差为 \(1-e^{-bH}\)。定义

原稿小节　可从原场两点界得到相间余量 · 点能量的质量矩可以只用时间轴读取

已有工具　uv-point-anchor。原稿直接引用相关工具的材料　phase-test、rest-diagonal-anchor、uv-variance-floor

原稿引用　[零级 OPE 的公开条款](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L19-L38) · [原物理导数标签](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L117-L121) · [各相读者的导数识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Eye/Views.lean#L25-L38)

引用本稿的研究稿　[README.md](../README.md) · [uv_variance_floor.md](../scalar/uv_variance_floor.md)

### [静止谱区间可以在两个端点独立选中心](../scalar/rest_variance_endpoints.md)

2026-12-02 16:43 UTC · 三百二十六

固定同一静止正谱 \(C(s)=\int e^{-sm}d\nu(m)>0\)。其缓冲、时间差阶数、空间投影和相均已固定。用户给出的 \(Q_\delta=C(s-\delta)C(s+\delta)-C(s)^2\) 是正双副本 Laplace 配对，成对乘子为 \(\cosh[\delta(m_1-m_2)]-1\)。还可直接用它的无穷小极限

原稿小节　两条有理线性行

已有工具　rest-variance-endpoints。原稿直接引用相关工具的材料　rest-diagonal-anchor

关联代码　[rest_variance_endpoints.py](../scalar/rest_variance_endpoints.py)

原稿引用　[已发布的共同 Casimir 中心编译器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/db072da23f5a6f6f85854d0715cef3648ddac25f)

引用本稿的研究稿　[README.md](../README.md) · [WARD_OVERLAP_RETURN.md](../WARD_OVERLAP_RETURN.md) · [ward_overlap_tail.md](../scalar/ward_overlap_tail.md)

### [普通各向同性 Wilson 强耦合盒的全深度重叠行](../scalar/rest_overlap_strong_box.md)

2026-12-02 16:43 UTC · 三百二十七

固定空间立方三维周期盒，边长 \(L\ge5\) 格。取普通四维各向同性 \(SU(2)\) Wilson 作用，时间先取真空极限。所用格上读者是全空间平均的裸时空对角方环差，时间面横跨一格，纯空间面在两个端片等权平均。下面的 \(\beta_0(L)>0\) 是存在常数。对每个 \(0<\beta<\beta_0\)，固定格步 \(b,n,t_0\)（若改变这三者允许缩小 \(\beta_0\)），这个真实裸 Wilson 源的长距重叠满足

原稿小节　低能支撑的两个立方群分量 · 一个显式的正耦合区间 · 可实际枚举的有理尺规

已有工具　ward-overlap-tail

关联代码　[rest_diagonal_archive.py](../scalar/rest_diagonal_archive.py)

原稿引用　[Wilson 正转移的原始构造](https://doi.org/10.1007/BF01614090)

引用本稿的研究稿　[README.md](../README.md) · [WARD_OVERLAP_RETURN.md](../WARD_OVERLAP_RETURN.md) · [REPORT.md](../scalar/ward_overlap_attack/REPORT.md)

## 需要回读的工具卡

- spatial-prefix-purity　[mixed_paired_spatial_affinity.md](../scalar/mixed_paired_spatial_affinity.md) · [mixed_paired_spatial_clone_bound.md](../scalar/mixed_paired_spatial_clone_bound.md) · [mixed_paired_spatial_dirichlet.md](../scalar/mixed_paired_spatial_dirichlet.md) · [mixed_paired_spatial_coupled_probe.md](../scalar/mixed_paired_spatial_coupled_probe.md) · [mixed_paired_spatial_boundary_covariance.md](../scalar/mixed_paired_spatial_boundary_covariance.md) · [mixed_paired_spatial_clipped_covariance.md](../scalar/mixed_paired_spatial_clipped_covariance.md) · [mixed_paired_spatial_clipped_probe.md](../scalar/mixed_paired_spatial_clipped_probe.md) · [mixed_paired_spatial_purity_observations.md](../scalar/mixed_paired_spatial_purity_observations.md) · [mixed_paired_spatial_block_entropy.md](../scalar/mixed_paired_spatial_block_entropy.md) · [mixed_paired_spatial_harmonics.md](../scalar/mixed_paired_spatial_harmonics.md) · [mixed_paired_spatial_pin_entropy.md](../scalar/mixed_paired_spatial_pin_entropy.md) · [mixed_paired_last_plaquette.md](../scalar/mixed_paired_last_plaquette.md) · [mixed_paired_spatial_force_probe.md](../scalar/mixed_paired_spatial_force_probe.md) · [mixed_paired_spatial_force_calibration.md](../scalar/mixed_paired_spatial_force_calibration.md) · [mixed_paired_spatial_information_probe.md](../scalar/mixed_paired_spatial_information_probe.md) · [mixed_paired_spatial_affinity_control.py](../scalar/mixed_paired_spatial_affinity_control.py) · [mixed_paired_spatial_affinity.py](../scalar/mixed_paired_spatial_affinity.py) · [mixed_paired_spatial_clone_bound.py](../scalar/mixed_paired_spatial_clone_bound.py) · [mixed_paired_spatial_dirichlet.py](../scalar/mixed_paired_spatial_dirichlet.py) · [mixed_paired_spatial_coupled_probe.cpp](../scalar/mixed_paired_spatial_coupled_probe.cpp) · [mixed_paired_spatial_coupled_probe.py](../scalar/mixed_paired_spatial_coupled_probe.py) · [mixed_paired_spatial_clipped_covariance.py](../scalar/mixed_paired_spatial_clipped_covariance.py) · [mixed_paired_spatial_clipped_probe.py](../scalar/mixed_paired_spatial_clipped_probe.py) · [mixed_paired_spatial_purity_observations.py](../scalar/mixed_paired_spatial_purity_observations.py) · [mixed_paired_spatial_block_entropy.py](../scalar/mixed_paired_spatial_block_entropy.py) · [mixed_paired_spatial_harmonics.py](../scalar/mixed_paired_spatial_harmonics.py) · [mixed_paired_last_plaquette.cpp](../scalar/mixed_paired_last_plaquette.cpp) · [mixed_paired_last_plaquette.py](../scalar/mixed_paired_last_plaquette.py) · [mixed_paired_spatial_force_probe.cpp](../scalar/mixed_paired_spatial_force_probe.cpp) · [mixed_paired_spatial_force_probe.py](../scalar/mixed_paired_spatial_force_probe.py) · [mixed_paired_spatial_force_calibration.py](../scalar/mixed_paired_spatial_force_calibration.py) · [mixed_paired_spatial_pin_entropy.py](../scalar/mixed_paired_spatial_pin_entropy.py) · [mixed_paired_spatial_information_probe.py](../scalar/mixed_paired_spatial_information_probe.py)
- opposite-slice-entropy　[mixed_paired_fixed_anchor_entropy.md](../scalar/mixed_paired_fixed_anchor_entropy.md) · [mixed_paired_fixed_anchor_probe.md](../scalar/mixed_paired_fixed_anchor_probe.md) · [mixed_paired_reflected_anchors.md](../scalar/mixed_paired_reflected_anchors.md) · [mixed_paired_fixed_anchor_entropy.py](../scalar/mixed_paired_fixed_anchor_entropy.py) · [mixed_paired_fixed_anchor_probe.cpp](../scalar/mixed_paired_fixed_anchor_probe.cpp) · [mixed_paired_fixed_anchor_probe.py](../scalar/mixed_paired_fixed_anchor_probe.py) · [mixed_paired_fixed_anchor_winding.py](../scalar/mixed_paired_fixed_anchor_winding.py) · [mixed_paired_reflected_anchors.py](../scalar/mixed_paired_reflected_anchors.py)
- reflected-seam-purity　[mixed_paired_reflected_path.md](../scalar/mixed_paired_reflected_path.md) · [mixed_paired_reflected_seams.md](../scalar/mixed_paired_reflected_seams.md) · [mixed_paired_internal_bridges.md](../scalar/mixed_paired_internal_bridges.md) · [mixed_paired_internal_decay.md](../scalar/mixed_paired_internal_decay.md) · [mixed_paired_reflected_path.py](../scalar/mixed_paired_reflected_path.py) · [mixed_paired_reflected_seams.cpp](../scalar/mixed_paired_reflected_seams.cpp) · [mixed_paired_reflected_seams.py](../scalar/mixed_paired_reflected_seams.py) · [mixed_paired_internal_decay.py](../scalar/mixed_paired_internal_decay.py)
- finite-spectra　[Audit.lean](../math_tools/lean/Audit.lean)
- thermal-limit　[tool.py](../math_tools/tool.py)
- bridge　[tool.py](../math_tools/tool.py)
- phase-test　[energy_gap_square.md](../scalar/energy_gap_square.md) · [energy_range_affine.md](../scalar/energy_range_affine.md) · [tool.py](../math_tools/tool.py)
- limit-counterexample　[tool.py](../math_tools/tool.py)
- sampling　[mixed_odd_wilson.md](../scalar/mixed_odd_wilson.md) · [mixed_odd_translation.md](../scalar/mixed_odd_translation.md) · [mixed_odd_sign_transfer.md](../scalar/mixed_odd_sign_transfer.md) · [wilson_exchange_parity.md](../scalar/wilson_exchange_parity.md) · [Audit.lean](../math_tools/lean/Audit.lean) · [tool.py](../math_tools/tool.py)

## Lean 内核最近检查

2026-12-02 16:45 UTC，Lean 4.32.0 已编译 60 个公开定理并复核运用例。公理清单见 lean 命令。

## 公开材料的新增候选

公开源等待首次读取。

## 已编号阶段

以下标题和适用范围取自主控的阶段表。

- **三百二十八**　[单独委派的 117 行 Wilson 攻击](../scalar/ward_overlap_attack/REPORT.md) · [逐行结果](../scalar/ward_overlap_attack/rows.json) · [主控返回清单](../WARD_OVERLAP_RETURN.md)　三盒共 71 行具有严格分离的两个热圆弧，14 行有严格反号障碍。两档生产耦合的原静止场统一长程上界仍待证。
- **三百二十七**　[Ward 临界重叠的有理对数放宽](../scalar/ward_overlap_tail.md) · [热圆保护核验](../scalar/ward_overlap_checks.py) · [可明确取参的强耦合正对照](../scalar/rest_overlap_strong_box.md)　全局重叠预算可多容许一个调和因子；静止一次差在所有充分晚的段若有质量方差预算 5 就可定隙。有限立方空间盒的充分小正耦合、同一裸读者全深度 \(R,\kappa\le10/3\)。
- **三百二十六**　[独立端点中心的单副本 Wilson 目标](../scalar/rest_variance_endpoints.md) · [两条全有理行](../scalar/rest_variance_endpoints.py)　对正双副本行列式作整段覆盖，只在端点引入拟合中心。两端可独立选中心、差分宽度和尺规，然后各交一条单副本线性行。
- **三百二十五**　[固定缓冲剪切和逐尺度的真实方差](../scalar/rest_buffered_shear.md) · [同一起点的预算必要下端](../scalar/uv_variance_floor.md)　静止一次差读者在每个 \([t,t^\theta]\) 紫外窗必须出现至少 \(7-o(1)\) 的无量纲质量方差；原点能量一次差对应下端为 \(2-o(1)\)。
- **三百二十四**　[静止时空对角差的双通道与倍时锚点](../scalar/uv_rest_anchor.md) · [三盒裸量复核](../scalar/rest_diagonal_archive.md)　同一截面的静止谱同时含迹和剪切；\(b=t/32\) 时存在共同静止倍时比大于 104 的尺度。36 条旧链对 \(b=t=\ell\) 未确认正比值。
- **三百二十三**　[点能量的同相尺度选择与质量导数](../scalar/uv_point_anchor.md) · [有理比较](../scalar/uv_rest_anchor.py)　可预先固定 \(b=t/32\)，原点能量源在各相共用的某些任意短尺度上有 \(A>3.37\)。八维径向时间算子精确读出点能量的质量平方插入。
- **三百二十二**　[质量平方漂移的常数四条件](../scalar/casimir_dyadic_drift.md#常数预算至多四时任何非零锚点均已足够) · [无隙纯剪切对照](../scalar/casimir_dyadic_drift.py)　若点能量或纯剪切源的 Casimir 相对残差乘时间平方在整个尾部至多为 4，任何正锚点即给严格正隙。无隙幂律剪切对照的尾预算趋于 \(648/13\)。
- **三百二十一**　[固定物理尺长的不变质量读数](../scalar/casimir_fixed_ruler.md) · [直接编译实际格点单迹](../scalar/casimir_wilson_stencil.py)　用同一无迹读者，九点差分的长时比准确读出谱阈，可在无界子列检验有理线性目标。固定区间的 Casimir 导数路线可复用同一环展开。
- **三百二十**　[单时刻 Casimir 锚点与整段线性证书](../scalar/casimir_dyadic_drift.md) · [有理区间目标](../scalar/casimir_dyadic_drift.py) · [一个截面的局部纯自旋二点源](../scalar/ward_casimir_shear.md)　原点能量或此纯剪切源给 \(2\Delta\ge\sqrt{B/C}-(\gamma+\log L)/(2t)\)，条件为每个倍距段的 Casimir 尾预算。
- **三百一十九**　[十二格热圆的单链接条件积分](../scalar/dyadic_thermal_single_link.md) · [有理上端](../scalar/dyadic_thermal_single_link.py)　两个实际耦合的 \(12^4\) 裸磁面、\(h=a\) 未归一 \(V_hG_1\) 上端降到 0.418774459、0.428094820。
- **三百一十八**　[原构造无迹对角的固定截面](../scalar/ward_diagonal_stencil.md) · [时间无迹源与能量密度的谱底](../scalar/ward_diagonal_density.md)　在原格逐截断消去迹和单位混合。空间点的时间无迹源与能量密度有同一谱底，未知格点倍数在齐次证书中消去。
- **三百一十七**　[Ward 多源单迹矩阵](../scalar/energy_range_ward_pencil.py) · [有限热圆的跨阶符号和返回预算](../scalar/ward_cross_circle.md) · [有理复算](../scalar/ward_cross_circle.py)　容纳时距且周期步数在 \([8N+1,8N+3]\) 时跨阶热矩阵自动半正定。多施一次时间差使所有返回跃迁贡献非正。
- **三百一十六**　[跨阶符号、相邻差和正平方的谱密度误差](../scalar/energy_range_increment.md) · [多项式与无隙对照复算](../scalar/energy_range_increment.py) · [直接环系数](../scalar/energy_range_wilson_loops.py)　全部真实相、全部 \(h>0\) 的相邻差与 \(\pi w_h(1/2)\) 相差至多 \(22/N\)。另一正反射平方在 \(N\ge128\) 将密度误差压到 \(5/N^2\)；第 1600 项已能分辨通过前 3000 项旧检验的无隙 \(\nu_8\) 二点壳对照。
- **三百一十五**　[直接的带源原格目标与 Wilson 单边环方程](../scalar/energy_range_loop_bound.md) · [有理上证](../scalar/energy_range_loop_bound.py) · [单迹展开器](../scalar/energy_range_wilson_loops.py)　八条原格环方程在强耦合使目标上端降到 \(704\beta/3\)。在两个实际耦合，五时距热谱和原链接热浴给 \(12^4\) 裸方环的 \(V_hG_1\) 上端 1.346885739、1.373524049。
- **三百一十四**　[共同物理时距的 3000 个正向原场检验](../scalar/energy_range_affine.md#一个固定次数的短距交叉验证) · [有理外包](../scalar/energy_range_affine.py) · [同源真迹低窗的有限读数](../scalar/trace_range_minorant.md) · [插值证书](../scalar/trace_range_minorant.py)　原场各相可共用任意短的某个物理时距，使前 3000 个指定线性目标同时小于 1.064。\(F=1\) 对照在第 511、512 项均超过 1.09。同源迹低窗另有仅用 49 个原读数的有理下证。
- **三百一十三**　[Wilson 磁剪切的全片方差与分离带谱窗](../scalar/wilson_shear_force_range.md) · [确定性热浴及旧链核验](../scalar/wilson_shear_force_range.py)　两个实际耦合的单片磁剪切方差有空间体积一致的正下界。细格严格分离的裸磁电剪切低热跃迁窗份额有 63.09% 的统计工作上端。
- **三百一十二**　[剪切的空间与热圆形变响应](../scalar/shear_shape_response.md) · [原档及两种核的复算](../scalar/shear_shape_response.py)　固定时距的空间响应在 \(t_0>0\) 的 Taylor 半径为 \(t_0+m_2^2\)。粗格热圆的已知非负曲率出现样本反号，前后半链读数明显不同。
- **三百一十一**　[能量密度仿射层级的正向检验和短距负方向](../scalar/energy_range_affine.md) · [有理矩和时距系数](../scalar/energy_range_affine.py) · [SU(2) 单迹环展开](../scalar/energy_range_wilson_loops.py)　每个实际相、每个 \(h>0\) 的前 256 个指定方向均通过 \(1.066\) 预算。一个固定次数 14196 的方向在各相的任意短尺度中均可失败。逐级寻找单个时距的次线性上界，可推出物理全谱下端。
- **三百一十**　[范围方程的原场残差与对偶矩](../scalar/energy_range_dual.md) · [有理区间程序](../math_tools/tool.py)　预算 \(1.066\) 内存在次数 159 的原场平移词，使所有相、所有物理 \(h\) 的相对残差小于 \(0.00750\)。无隙参考的同预算最佳残差严格大于 \(0.00730\)。
- **三百零九**　[三盒 Wilson 对角剪切通道](../scalar/shear_wilson_archive.md) · [原种子重放及逐链复算](../scalar/shear_wilson_archive.py)　6144 份原构形读立方群的二维对角无迹通道。在中心距 \(2\ell\to3\ell\)，三盒的近远差均有正点估计，十二项联合统计下端均未超过零。
- **三百零八**　[单能量密度源的有界平移滤子与方程](../scalar/energy_transfer_range.md) · [阈壳区间和真实残差复算](../scalar/energy_transfer_range.py)　归一正平方 \(Z_n=o(n^{-1/2})\) 的任何无界子列足以给出全谱下端 \(\log 2/(2h)\)。在统一平方范数预算 1.066 内，现有真实试解相对残差低于 1.546%。
- **三百零七**　[一个局域能量密度平方的正隙检验](../scalar/energy_gap_square.md) · [有理读数](../scalar/energy_gap_square.py) · [Lean 的十三阶符号](../scalar/EnergyGapSquare.lean)　固定任意 \(h>0\) 和 \(a=3/4\)，单个 \(T_{00}\) 时间差准确判别全谱有无隙，所有相的前十三阶 \(Y_n<1\)。有限低能窗上端另有向一般楔词的定量传递。
- **三百零六**　[从守恒应力剪切阈传到整个真空谱](../scalar/shear_gap_transfer.md)　截断空间平移荷与有限场词的楔反射证明 \(m_2/2\le\Delta\le m_2\)。下界的因子二在自由有质量标量上取等。
- **三百零五**　[从无界的一列 Jacobi 窗口读取质量间隙](../scalar/lorentz_jacobi_tail.md) · [有理核验](../scalar/lorentz_jacobi_tail.py) · [Lean 窗口算术](../scalar/LorentzJacobiWindow.lean)　稠密聚合的深层系数极限由物理谱底唯一确定。真实时间差迹在全部空间模板上，首个二步乘积小于 0.030115，起点 0 至 10 均小于 0.894026。无界起始阶的同一余量待证。
- **三百零四**　[三盒零空间动量磁面的双步时间差](../scalar/trace_rest_archive.md) · [原链重放及整链读数](../scalar/trace_rest_archive.py)　同中心时距 \(3\ell\to4\ell\)，6144 份原构形的三个独立几何上，双步谱权在 \(\ell|\omega|>0.69600\) 的联合工作下端分别为 34.31%、59.71%、34.39%。
- **三百零三**　[应力剪切谱与局域平移荷](../scalar/stress_rest_channels.md) · [壳投影及 Ward 复算](../scalar/stress_rest_channels.py)　一次局域纯自旋二插入可实施全词平移交换子。每相的真实剪切谱有无界质量支撑。
- **三百零二**　[标量在任意物理尺度的静止化](../scalar/trace_rest_dynamics.md) · [有理矩阵和两壳反例](../scalar/trace_rest_dynamics.py)　无预置时间差的等步时间平移任意秩均由静止谱控制。真实迹的一个同时含无穷阶不变质量导数和任意空间涂抹的子空间在共同短距具有 \(1/31\) 收缩界。
- **三百零一**　[从真空时间矩两面检验质量间隙](../scalar/casimir_transfer_hardy.md) · [滤子及 Jacobi–Hardy 核验](../scalar/casimir_transfer_hardy.py)　32 个节点的固定滤子至多增加 0.75025% 的纯时间损失。稠密词聚合谱的 Schur 枢轴及局部乘积可给质量下界。
- **三百**　[真实应力迹在任意空间涂抹上的共同收缩](../scalar/trace_spatial_contraction.md) · [Fourier 与有理矩阵验证](../scalar/trace_spatial_contraction.py)　三个时间平移各任选空间形状，充分短的固定物理尺度上共同保留比小于 0.385。第四个平移给最坏极限 0.523734。单时刻的完整不变质量滤子在全部空间涂抹上的短距最小保留比趋于 \(365/429\)。
- **二百九十九**　[完整四维平移差在三个等边 Wilson 盒的原档检验](../scalar/casimir_word_archive.md) · [轨道数据与位置空间交叉验证](../scalar/casimir_word_archive.py)　6144 份等边构形在共同 \(6\ell\) 时距未分辨正值。十二格轴作时间的另一套旧档在最近合法时距四边积分后为 \(0.001606\pm0.000832\)。
- **二百九十八**　[32 个固定物理时距的不变质量判据](../scalar/casimir_finite_readout.md) · [实际差分和有理误差](../scalar/casimir_finite_readout.py) · [Lean 核验](../scalar/CasimirReadout.lean)　经 \(2\tau\) 平滑的完整滤子在所有词上的误差至多为平滑前平方范数的 0.006702。六个真实时间差方向的最坏剩余比短距上界为 0.1266。
- **二百九十七**　[从任意局域词的正平方读取不变质量](../scalar/casimir_word_budget.md) · [双曲面积分与物理迹的复算](../scalar/casimir_word_budget.py)　含光锥的低不变质量权由时空拉普拉斯积分的余量上控。实际点迹的短距第一项与整个正和分别保留 \(227/528\)、\(13/14\)。
- **二百九十六**　[原 Wilson 两壁的定向作用力](../scalar/wilson_source_force_window.md) · [完整原档及有理分母](../scalar/wilson_source_force_window.py)　两档裸耦合的力投影分母各有体积一致的严格减项。原场的联合投影样本值从 0.000187136 提至 0.000242297。
- **二百九十五**　[能量密度和迹的固定物理低能预算](../scalar/trace_low_band_budget.md) · [有理系数复核](../scalar/trace_low_band_budget.py)　空间点能量密度的两点配对在距离加倍时至多保留 \(1/64\)。点迹在 \(E\le1/r\) 的权至多为能量密度扣除最佳标量预测后剩余平方的 \(1/500\)。
- **二百九十四**　[固定短时距正拟合的误差传播](../scalar/short_time_strip_fit.md) · [三档物理匹配方环的窗权上界](../scalar/matched_low_window_fraction.md)　条带插值从拟合误差导出真实窗权预算。原先冻结的阈值对三个温标盒给单侧联合工作上端 0.43272、0.37434、0.99099。
- **二百九十三**　[真实应力迹十个时距矩的低窗](../scalar/trace_ten_time_window.md) · [精确矩与正谱模型](../scalar/short_window_fit.py)　十个时间差读数对短距迹给出低窗份额小于 \(9.17\,10^{-7}\) 的上界，同一读数精确容许五个全在窗外的能级。
- **二百九十二**　[用 17 条外弦认证单边热浴损失](../scalar/plaquette_tree_ball.md) · [局部图与有理数核验](../scalar/plaquette_tree_ball.py)　两档裸耦合的绝对损失分别大于 \(10^{-278}\)、\(7\cdot10^{-299}\)，对外部历史的非负加权及所有周期格数至少为 4 的盒有效。对任意多个分离裸磁面的联合扩区，下界按系数模平方相加。
- **二百九十一**　[近墙局部观测对时间差的响应](../scalar/wilson_collar_response.md) · [两壁配对与实格复算](../scalar/wilson_collar_response.py)　局部回归给一次时间平移响应的总体下界。六格圆单方向的样本比为 0.308659。全体短窗平移的统一下界可传到同一相的谱边。
- **二百九十**　[用正时间差读取固定能窗](../scalar/os_smoothed_word_bounds.md) · [有限谱和无质量对照](../scalar/os_smoothed_word_bounds.py)　归一扫描在原格距、体积次序下收敛到真实窗权。动力学须把同窗的扫描量从运动学上界再压低一个小 \(o\) 量级。
- **二百八十九**　[原匹配词的有限裸环清单与矩阵检验](../scalar/word_loop_gram.md) · [同一根原档复算](../scalar/word_loop_gram_archive.py)　六格普通圆上，同一裸方环及其平方的最大广义比样本值为 0.110789。针对全部支架，正则化矩阵给出了可在未知匹配系数下验证的充分条件。
- **二百八十八**　[真实应力迹的短物理时距矩阵](../scalar/trace_short_time_gram.md) · [有理算术的 Lean 核验](../scalar/TraceShortTimeGram.lean)　五个时间平移的最坏远近比趋于 0.480864，增加第六个后为 0.568637。五维的半数界在所有支撑相的短时距成立。
- **二百八十七**　[物理时距作差后的全周期窄管](../scalar/plaquette_column_time_difference.md) · [可逐状态求和的投影复核](../scalar/plaquette_column_time_difference.py)　对同一裸磁面的有限个相异物理时刻作差或线性组合，右边的完整时间列保留原四边预测方差的 84.41776%；四边的完整时间管保留 63.17682%。
- **二百八十六**　[Wilson 局部扩区的真实方差损失](../scalar/plaquette_response_patch.md) · [同一几何的热浴下界和弱耦合极限](../scalar/plaquette_neighbour_heatbath.md)　两档固定裸耦合在任意周期数均至少为四的格盒上，扩入未来一条邻边的损失大于 \(10^{-1835}\)。沿原格族细化，一条、正负两条、五条邻边的真损失占比分别趋于 7.48791%、15.12803%、38.75236%。
- **二百八十五**　[稠密局域词的半圆低能窗与稀疏壁](../scalar/local_word_midpoint.md)　原格族上单独搬移有限圆的正谱权，把对数增长物理距离上的局域时间差方差判据传到指定真空。六格热圆的直接中点差与同根上界量分别为 \(2.7233\,10^{-4}\)、\(2.9031\,10^{-4}\)。
- **二百八十四**　[四边条件方差及双副本交换](../scalar/wilson_exchange_parity.md) · [扩大到完整空间层的条件积分](../scalar/local_word_slab.md)　\(12^3\times6\) 上同一裸方环的四边外部预测方差样本值为 0.00456987。全空间带宽为两、三格，12 扫后预测方差上界量的样本值为 0.00034708、0.00018438。
- **二百八十三**　[半移奇扇区的块幂及原格强制二重](../scalar/half_period_block_power.md) · [块厚与整面换缝的有隙对照](../scalar/half_period_switch_scale.md)　同一扩盒在独立复测轴移与六步普通纯度的联合工作事件上，十六步奇偶热迹比至多 0.000243651。可解有隙对照显示，固定厚度的整面换缝可随空间体积指数失效。
- **二百八十二**　[两桥只平移中间切片](../scalar/half_period_two_faces.md) · [四桥共同改变总缝](../scalar/half_period_seam_flow.md)　扩盒的未筛选半周期正圆，两片相对平移的调和重叠下端为 0.0000442847。双向改变总缝后，不用整盒纯度得到半周期奇偶热迹比上端 0.784888。
- **二百八十一**　[真实双臂存活后的整段方差与两墙重叠](../scalar/survival_wall_variance.md)　两匹配小盒第三次合并后，即使给定完整中段和参考片，原签条件方差工作下端仍分别为 0.994703025、0.994502194。半周期支可用两张错时墙的真实相对平移重叠下估异号率。
- **二百八十**　[扩盒六阶平移四宏块实测](../scalar/cyclic_bridge_six_star.md) · [原格族上的半周期投影及其复算](../scalar/half_period_star.md)　\(6^3\times16\) 上六阶最坏平移的四块重叠损失下端为 0.870558%。取同一原档的半周期子群，奇、偶热迹比上端为 0.955419。两项各有独立平衡外链条件下的统计覆盖。
- **二百七十九**　[用多条活历史进行符号合并](../scalar/paired_survival_many_signs.md) · [局部场词的两副本协方差](../scalar/paired_survival_local_words.md)　多签合并解除固定两签的可辨谱率上限。对局部单方环，在两个物理标定耦合、任意足够大的周期盒上，前四步各有确定的正损失下界。
- **二百七十八**　[真实幸存律下短时间带中的剩余预测](../scalar/weighted_wilson_occupation.md) · [强耦合深度界与端面条件的体积检验](../scalar/paired_survival_orbit_overlap.md)　原格族在固定物理周期细化时，可把旧签的新增可预测性压缩到每层占比趋零的墙变量与原参考信息；墙外中央链接的预测增益小于任意固定次格距幂。
- **二百七十七**　[四个等厚块的三阶平移 Barker 切换](../scalar/cyclic_bridge_barker.md)　两小盒各取厚 \(1/(2T_c)\) 的四块，直接路径测得正圆四块乘积损失的工作下端为 72.4946%、13.5233%。
- **二百七十六**　[普通 Wilson 宏块的正核与三盒深度界](../scalar/paired_survival_orbit_kernel.md) · [保留正中段的第三段加强](../scalar/paired_survival_positive_middle.md)　原短圆工作事件给三盒共同的 \(h_J\le\min(1,38(0.656)^{2\lfloor(J-1)/2\rfloor})\)。粗、细两小盒的第三次条件损失下端提高到 74.9335678003%、74.9310403739%。
- **二百七十五**　[三个等物理厚度的真实 Wilson 时间块](../scalar/paired_survival_equal_third.md) · [两个实验的共同下界复算](../scalar/paired_survival_joint_coverage.py)　在 \(3^3\times16\) 与 \(6^3\times32\) 上，按前两段留存量加权的第三段损失工作下端为 5.1511%、0.015402%。另将此实验与短圆同时校准，在独立外链平衡条件下得到四个共同覆盖率至少 95% 的下界。
- **二百七十四**　[真实闭壳遗漏的条件方差](../scalar/weighted_local_residual.md) · [单方环系数的细化指数](../scalar/weighted_wilson_plaquette_channel.md)　\(12^4,\beta=2.299188\) 上固定两张壳、各留一个指定孔，跨两壳的条件最大相关平方小于 0.333111563。单方环最坏系数沿原裸轨迹每格的亏量为 \(a^{2.17626\ldots+o(1)}\)。
- **二百七十三**　[此前已两次筛选时的晚端证书](../scalar/paired_survival_third.md)　将原首段等分，晚段仍厚 \(1/(2T_c)\)，在同一真实边界工作事件上得粗、细格第三次条件损失下端分别为 3.2567%、0.0054106%。
- **二百七十二**　[完整闭壳之间的局域方差留存率](../scalar/radial_shell_retained.md) · [四边卷积的任意筛选界](../scalar/weighted_wilson_plaquette_channel.md) · [按距离的强耦合筛选](../scalar/weighted_local_wilson_block.md)　在一个 \(12^4\) 盒上，同时测得半径一和三格的局域场方差预算，留存比工作上端 0.07357；任意有限裸耦合单方环另有严格的两侧重加权收缩。
- **二百七十一**　[物理标定格上的真实双臂边界](../scalar/paired_survival_orbit.md) · [短圆配分的独立夹逼](../scalar/paired_survival_matched_bounds.md)　\(3^3\times12\) 和 \(6^3\times24\) 上的 48 条链，不用整盒纯度给出第二块的正条件损失下端；短圆配分给同一目标的另一组工作区间。
- **二百七十**　[两次合并的直接独立抽样](../scalar/paired_survival_direct.md) · [单路径变分与有限内扫上界](../scalar/paired_survival_variational.md)　\(2^3\times8\) 的两档正耦合记录了 49,152 个独立根的两个嵌套存活事件；单路径公式给原正圆的真分母下界。
- **二百六十九**　[低能谱带与指定相](../scalar/thermal_local_spectral_window.md) · [两时距起点的工作上端](../scalar/wilson_weighted_recovery_checkpoint.md) · [八库直接预算复核](../scalar/mixed_paired_spatial_resumed_checkpoint.md)　16 份原构型的闭能带 \(p_0\|\mathbf1_I O\Omega\|^2\) 工作上端为 0.002303；独立的第 265 阶段八库检验仍未分辨真实单弦预算。
- **二百六十八**　[薄 Wilson 源的细化](../scalar/radial_shell_source_limit.md) · [空间流的三盒实测](../scalar/radial_shell_flow_time.md) · [无质量 Maxwell 对照](../scalar/radial_shell_flow_maxwell.md)　已收齐 36 条空间流链。物理标定的两盒在宽流时的长时距比值工作区间均含 1，细格短距曲率有可分辨的冷热启动差。
- **二百六十七**　[完整壳到指定相的反射配对](../scalar/radial_shell_spectral_bridge.md) · [条件期望谱矩](../scalar/radial_shell_refresh_spectrum.md)　给出了曲壳屏蔽接回物理时间的极限次序，以及有界代理在反射范数中逼近稠密场词的条件。
- **二百六十六**　[整球面交换的精确阈值](../scalar/radial_shell_threshold.md) · [Wilson 整面与壳面积](../scalar/radial_shell_wilson_area.md) · [强耦合最大相关](../scalar/radial_shell_wilson_contraction.md)　控制每个角模时仍须计入模式数；强耦合 Wilson 的整面交换和最大相关分别检验了这两种效应。
- **二百六十五**　[真实远片的协方差和低密度部分](../scalar/mixed_paired_spatial_clipped_covariance.md) · [原粗格全部八库的检验](../scalar/mixed_paired_spatial_clipped_probe.md)　已知磁面的三球参考密度使协方差项有显式 Bessel 核。在预定阈值 \(\lambda=0.1\)，四次尾判据给每弦损失工作上端 \(0.00314\)。两种远片间的密度差及其抽样误差仍决定此界。
- **二百六十四**　[将已测空间标量直接换算成纯度上端和亲和损失下端](../scalar/mixed_paired_spatial_purity_observations.md)　对同圆与独立切片的任意得分，若均值差为 \(d\)，两律二阶矩之和为 \(S\)，则 \(1-p_m\ge d^2/(2S)\)。粗格每弦损失的工作下端为 \(7.40\times10^{-7}\)。
- **二百六十三**　[同一真实空间前缀上的配对热浴](../scalar/mixed_paired_spatial_coupled_probe.md)　\(12^3\times6,\beta=2.299188\) 上，沿树对齐远片，保持两套条件热浴各自的边缘。配对四库、旧新合并八库的每弦亲和损失单侧95%工作上端分别为 \(0.00015585,0.00023015\)，对应充分预算 \(0.0000078651\)。
- **二百六十二**　[整片条件响应的 Dirichlet 二次型](../scalar/mixed_paired_spatial_dirichlet.md) · [有质量四维场的真实和固定端片](../scalar/mixed_paired_spatial_boundary_covariance.md)　对强耦合原 Wilson 盒，逐边响应平方的和由同一二次型的总下降控制。\(12^3\times6,\beta=0.0775\) 时严格 \(p_6>0.94992\)。在有隙的高斯场中固定最坏远片仍可使真条件 KL 按 \(a^{-2}\) 增长。
- **二百六十一**　[直接对热纯度作空间亲和度递推](../scalar/mixed_paired_spatial_affinity.md) · [独立密度库的两侧界](../scalar/mixed_paired_spatial_clone_bound.md)　24个普通根、393216个真实六面源给完整空间和的随机弦边读数。初次独立库的亲和损失工作上端约为本格预算的74倍。有质量连续自由场含均匀模的同一普通前缀判据严格过线。
- **二百六十**　[整片随机弦边的远端条件均力](../scalar/mixed_paired_spatial_force_probe.md) · [二维纯 Wilson 连续极限的反向校准](../scalar/mixed_paired_spatial_force_calibration.md)　粗格交叉均力平方 \(0.02602\pm0.04678\)。二维固定物理圆上通用单边帽随细化发散，实际条件密度给全序列严格 \(\mu<0.09250\)。
- **二百五十九**　[两档完整热圆的物理空间方环与空间模](../scalar/mixed_paired_spatial_information_probe.md)　每档24条独立链，训练和验证按整链分开。对片双向熵的单侧95%工作下端粗格约 \(0.0213\)，细格约 \(0.00191\)。
- **二百五十八**　[首先闭合的一、两个空间环](../scalar/mixed_paired_spatial_pin_entropy.md) · [最后四条共享面的空间边](../scalar/mixed_paired_last_plaquette.md)　真实 \(12^3\times6\) 上首环条件熵的单侧工作上端为 \(0.01423\)，联合双环为 \(0.03706\)。固定全片其余边后的最后方环增量为 \(0.03390\pm0.03818\)。
- **二百五十七**　[真实四维的逐边条件熵](../scalar/mixed_paired_spatial_block_entropy.md) · [所有裸耦合下的正多项式约化](../scalar/mixed_paired_spatial_harmonics.md)　树边的增量精确为零。\(9\beta<1\) 时两向局部熵按半周首达权的平方下降。两档物理标定格的空间角向截断对整片熵的误差均小于 \(10^{-6}\)。
- **二百五十六**　[普通相对切片的对称相对熵与纯度](../scalar/mixed_paired_fixed_anchor_entropy.md) · [固定普通锚的随机半臂积分实测](../scalar/mixed_paired_fixed_anchor_probe.md)　\(12^3\times6\) 上 24 组普通外锚、96 个随机参数给整段熵 \(0.94615\pm0.52469\)，单侧热纯度工作下端 \(0.28552\)。含均匀模的有质量连续对照严格越过充分门槛。
- **二百五十五**　[真实四维粗格上的正路径必要条件](../scalar/mixed_paired_reflected_anchors.md)　从普通几何走向半强度中点，四张锚片已经给出亲和度工作上端 \(0.27717\)，远低于正长度判据所需的 \(0.97330\)。
- **二百五十四**　[相隔半周的两层直接控制普通热纯度](../scalar/mixed_paired_reflected_path.md) · [原四维反射缝的实测](../scalar/mixed_paired_reflected_seams.md)　两次副本互换精确复原短圆。交换奇分量给出非负长度判据，并在有质量的高维自由模对照中定量越过门槛。
- **二百五十三**　[四维原始开桥对所有端面的一致衰减](../scalar/mixed_paired_internal_decay.md)　\(9\beta<1\) 时，带原电磁面的两端响应为 \(O_\beta(L^3 r^{h-2})\)，\(r<1\)。在 \(24^3,\beta=1/12\) 得十二步普通圆纯度严格大于 \(0.99626\)。
- **二百五十二**　[多副本联合换接的有限体积代价](../scalar/mixed_paired_internal_replica.md)　任意裸耦合下，给定独立平衡窗，真实热浴距理想标签概率至多 \(12\beta L^3/(8K)\)。相对方差可由两个原端点测量。
- **二百五十一**　[用三个不等长的普通热圆比重建纯度](../scalar/mixed_paired_buffered_overlap.md)　真实 \(2^3\) 空间上独立重建得 \(0.04382\)，直接缝合得 \(0.04301\)。另有与体积无关的冷圆矩截断误差。
- **二百五十**　[粗格双切口的绝对配分与正多项式](../scalar/mixed_paired_internal_sewing.md)　97 个插值点、64 梯估得普通圆与自由弧试探比 \(q\) 的工作区间 \([0.188,1]\)，两档预热的结果仍有分离。
- **二百四十九**　[在内部重接两段等厚时间桥](../scalar/mixed_paired_internal_bridges.md) · [真实内桥的混合协方差](../scalar/mixed_paired_internal_response.md)　自由端留在原位，所有单端核因子精确抵消。真四维三格厚桥在插值中点读得两端的连通相关。
- **二百四十八**　[自由端与普通片的弱耦合能量分离](../scalar/mixed_paired_free_surface.md) · [两档真实端面读数](../scalar/mixed_paired_free_arc_boundary.md)　原圆的一片变成全磁权自由端时，即使更新任意厚，只要仍保留这片磁能，换接率就趋零。粗细两格的独立端片分类复现了分离。
- **二百四十七**　[直接换接的真实四维障碍与固定厚度对照](../scalar/mixed_paired_free_arc_switch_bound.md) · [八对普通热圆与自由弧](../scalar/mixed_paired_free_arc_switch.md)　一张共享接缝的直接或单色更新在连续细化中翻转率趋零，原四维普通格实测了三种端面配准。二维固定物理厚度的完整桥已在两档格上严格过线。
- **二百四十六**　[普通热圆与自由弧的重叠判据和零点曲率](../scalar/mixed_paired_free_arc_overlap.md)　零点曲率的负部沿细化比任何逆幂更小，正向变化由自由端弧的二阶表示控制。整张普通层可用同一试探方向的权重 \(q\) 给出 \(p\ge q^2\)。
- **二百四十五**　[实际测量将同一层恢复为普通 Wilson 圆的代价](../scalar/mixed_paired_winding_seam_probe.md)　在 \(12^3\) 目标盒上，三个实际缝面强度各取独立短长圆，中点的有符号熵导数为 \(1.127\pm1.079\)。在零点对绕圈的中心符号精确平均，曲率为 \(-5.64\pm6.29\)。
- **二百四十四**　[原四维裸耦合上的正接缝参考](../scalar/mixed_paired_winding_seam.md)　保留 \(L^3\) 个原强度电面。真实有限格的全正参考均严格超过 0.9606，沿对数裸轨迹给出继续开启缝面的统一下界。
- **二百四十三**　[开孔的电表示投影](../scalar/mixed_paired_seam_projection.md) · [恢复第一条真实闭圈](../scalar/mixed_paired_cold_final_star.md)　仅余森林时严格纯。首个基本方环在真实四维自由端弧上的纯度亏量为 \((3.12\pm9.42)\times10^{-6}\)。
- **二百四十二**　[保持 Haar 测度的端面对齐与真实缝面更新](../scalar/mixed_paired_seam_alignment.md)　在 48 个接缝上积分一整色时间边，主要更新的最大观测翻转率从约 \(10^{-6063}\) 提到 \(10^{-542}\)。
- **二百四十一**　[用中心扭曲补回第一根轴的几何代价](../scalar/mixed_paired_shape_bootstrap.md)　单平面扭曲给真实可行的门槛改善。增加同空间第四倍时间热圆可检验部分普通纯度低于一半的输入。
- **二百四十**　[从普通热圆读取 64 种空间对称操作](../scalar/mixed_paired_endpoint_symmetries.md)　以终片空间图样和绕圈给完整热纯度的上端。较暖盒可以排除高纯种子。两条有限谱引理经 Lean 核验。
- **二百三十九**　[中央标量的有符号压力与独立细格确认](../scalar/mixed_paired_endpoint_measure.md)　单一平滑方环给细格归一化反射方差约 95% 工作下限 0.15019。全原点长短圆复核未确定该分量的压力符号。
- **二百三十八**　[真正 \(12^3\times6\) 冷盒的绝对配分](../scalar/mixed_paired_cold_absolute.md)　97 节点正权缝合给全纯度工作区间 \([0.2055,1]\)。逐站、相邻双站和半盒双站独立核查了局部代价。
- **二百三十七**　[目标短圆的端面交换与有限厚度翻转](../scalar/mixed_paired_scale_response.md)　有限偶数次可逆更新给绝对纯度下界。在强耦合四维格和两档可解二维格上得到正证书。
- **二百三十六**　[三个热圆给未见端面涨落的两侧限制](../scalar/mixed_paired_cover_remainder.md)　单个端面箱可夹住三圆迹比，热谱三阶矩给高纯分支首次过线的必要条件。
- **二百三十五**　[对可辨识端面保留热压力的符号](../scalar/mixed_paired_signed_endpoints.md)　两类残差给导数双侧界。用真实四维中心标签单独排除过热的三步参考盒；在二维紧群模型按两端角度可直接确定压力漂移方向。
- **二百三十四**　[同一细格十二条链的有符号时间权复核](../scalar/mixed_paired_time_filter_fine.md)　独立确认分辨了边缘两层相对中央的方差增量，预设训练未选出能够验证其收益的负权。
- **二百三十三**　[中央层的最优非负权和严格可改善的负权](../scalar/mixed_paired_time_filter.md)　谱分解逐模决定最优非负时间权。真实四维 Wilson 转移与其导数不对易，保证每个所考察的有限偶空间存在严格改善端面方差的小负权。
- **二百三十二**　[物理盒不变的格距减半](../scalar/mixed_paired_refined_reflection.md)　在固定 \(\ell T_c=1.5\) 的两个格距上直接测 \(m^8 C_m\)，同时比较单点、相同物理范围的空间块和整片零动量。
- **二百三十一**　[同一真实短圆的切片力、散度与交叉相关](../scalar/mixed_paired_transport_probe.md)　可消去大散度，降低单臂噪声；端点方差须用反射交乘并检查分臂中心化。
- **二百三十**　[从四片投影到两个中央条带](../scalar/mixed_paired_kernel_midpoint.md)　中央条带的反射关联控制压力，热谱本征值的斜率给出坐标流无法移除的部分。在二维紧群检验中上界距实际导数不足0.5%。
- **二百二十九**　[八类链接的全盒方差恒等式](../scalar/mixed_paired_plaquette_projection.md)　在真实匹配半段内积分整类链接，局域目标的静态方差可用同一构型给出明确减益。
- **二百二十八**　[真实四片上独立开桥核查](../scalar/mixed_paired_kernel_bridge.md)　16份大空间短圆快照上直接测开段作用与树弦的径向导数，按独立外链检查内桥涨落及中心差分。
- **二百二十七**　[真实短圆两个反射半段保留的关联](../scalar/mixed_paired_cover_probe.md)　粗格单点中央面能由端面可预测的方差为 \(2.700(154)\times10^{-5}\)。八次读数降低单臂方差，整片信号尚小于误差。
- **二百二十六**　[四片匹配传播核与切片坐标流](../scalar/mixed_paired_kernel_response.md)　真空波函数逐端点消去。四维强耦合证明匹配核方差小；自由横向场及二维紧群直接核验不同的压力响应。
- **二百二十五**　[从普通短圆估绝对纯度的规范坐标与极大树](../scalar/mixed_paired_cold_sewing.md)　给出有限库正下界及真实四维原始规范帧的效率禁阻。固定极大树可精确去掉每片的公共规范自由度。
- **二百二十四**　[四个连续裸耦合区间的真实自由能](../scalar/mixed_paired_pressure_ladder.md)　在四种匹配空间和一个绝对起点上运行108条热梯。起点纯度约0.10425，四段压力误差大于相应逐步余量。
- **二百二十三**　[共同半圆的精确密度比及单圆预测方差](../scalar/mixed_paired_cover_locality.md)　两时间覆盖的差由短圆两端所能预测的中央面能控制，等于可在同一热圆测量的反射关联。
- **二百二十二**　[实际压力的有符号累计与浮动起始尺度](../scalar/mixed_paired_pressure_flow.md)　保留不同窗口间的抵消；由低耦合锚得到可选有限物理尺度及临界余量的充分条件。
- **二百二十一**　[把沿格距细化所需的种子余量写成局域面响应](../scalar/mixed_paired_seed_pressure.md)　每个裸耦合窗口保留同一链接周围的六条侧路径，展开可截在有限个有界的环矩，余项沿细化可求和。
- **二百二十**　[六类实际 Wilson 扭转重建电磁通量热迹](../scalar/mixed_paired_flux_temper.md)　通过同一组正权样本的无扭转概率与交配对符号，测量轴置换不变的直和纯度及额外磁通量的热权。
- **二百一十九**　[连续 SU(2) 电核的有限确定性证书](../scalar/mixed_paired_electric_seed.md)　逐顶点积分给 \(4^3\) 空间上的两步热纯度严格下界。对 \(0<\beta\le0.41\)，由此得到大空间 \(\liminf a\Delta\ge0.07854\)。
- **二百一十八**　[非二阶 Rényi 热矩与较小的参考空间](../scalar/mixed_paired_renyi_aspect.md)　\(3/2\) 阶在同一短时长只需原先 42.19% 的空间格点。由三步及六步原始纯度可夹住真正四步热矩。
- **二百一十七**　[用三个独立 Wilson 圆夹住最低标量能级](../scalar/mixed_paired_rank.md)　时片内排序的符号给第一能级设上界，三个副本的排列奇偶可限制前两个标量能量之和。
- **二百一十六**　[固定时间厚度的实际扩盒与同一空间的两次热矩](../scalar/mixed_paired_half_box.md)　粗格 \(3^3\) 与 \(6^3\) 使用同一三步短圆，并在 \(6^3\) 上独立测三个圆长以检验时间延长的作用。
- **二百一十五**　[保持轴交换与谱正性的电磁通量和](../scalar/mixed_paired_flux_gluing.md)　对六类扭转用交配对的符号求和，得到每条轴上的正迹直和；周期零磁通、零电通量的目标扇区是其中一块。
- **二百一十四**　[逐格扩大时的锐冷却界](../scalar/mixed_paired_fractional_scale.md)　固定初始纯度的二态谱在任意比例的时间延长下冷却最慢。细格极限的充分阈值降至约 0.942306。
- **二百一十三**　[由一个有限盒的纯度沿三条空间轴扩大](../scalar/mixed_paired_spatial_gluing.md)　通过逐轴互换与时间冷却，固定尺度上普通纯度一致超过 0.977039 足以推出大盒物理谱隙。
- **二百一十二**　[真实四维格上的局域冷热符号](../scalar/mixed_paired_local_hypercube.md)　对一个空间立方体六面的平均，在各向同性强耦合上用有理余项控制多种时间圆的差分符号及端点的响应。
- **二百一十一**　[用双倍圆读取原热端落在八个扇区首态以外的权重](../scalar/mixed_paired_thermal_profile.md)　普通纯度和双倍圆的通量权给出一个由零到一的亏量。在中性隙一致时，它与原热圆高能权之差按周长指数变小。
- **二百一十**　[用正权有限求和比较原热圆与真空对同一局域场的响应](../scalar/mixed_paired_finite_shell.md)　两个充分冷的四维有限参考圆及群离散误差都有显式有理预算。连续 \(SU(2)\) 磁方环上的同一差分在七步与八步圆符号改变，提供局域壳条件的独立检验。
- **二百零九**　[用独立单圆重新测量中心通量和中性纯度](../scalar/mixed_paired_center_temper.md)　在两个格距分别开闭三张扭转面，测短、长圆未扭转概率，和旧普通纯度重建中性谱。64 条独立温度梯用于核验两副本细格读数的冷热启动偏差。
- **二百零八**　[在两种真实 Wilson 空间上给全谱隙以有理证书](../scalar/mixed_paired_center_tree.md)　对所有端片的 Gauss 电核先积分邻点、再用空间闭路控制上端。在 \(3^3,6^3\) 得 \(a\Delta>7.35\,10^{-34},1.44\,10^{-257}\)，含全部动量与中心通量；扩盒损失仍随体积指数增长。
- **二百零七**　[用原等边热圆与足冷圆上的局域源比较传递真空隙](../scalar/mixed_paired_local_spectrum.md)　同壳两份独立内部给出一侧误差。另构造严格四维局域、超立方对称、每格有一致真空隙而等边热圆的局域标量趋于无质量场的反例；其耦合可随格距和体积调节。
- **二百零六**　[用同一扇区的两个热矩给每个有序能级设界](../scalar/mixed_paired_center_extremal.md)　带电谱能反向校准中性真空，即使中性纯度低于 \(1/2\) 也可能给出正隙。对正 Wilson 核，近真空通量的加法闭合需要中性隙。独立核与 924 组有限谱已验。
- **二百零五**　[按真空所在的中心电通量扇区测量两格距的全谱隙](../scalar/mixed_paired_center_sewn.md)　两格各十六条正权缝合梯，在固定物理盒上测中性纯度和其余七个通量扇区的热迹。用旧普通热圈的独立结果校验归一，有质量和无质量的对照另核查大盒行为。
- **二百零四**　[有限链接值上的正 Haar 求积和全谱误差](../scalar/mixed_paired_positive_cubature.md)　双端各自平均顶点规范框架，可逐项保留正多项式模型各中心通量的非零谱。改用原 Wilson 指数面权，\(6^3,\beta=2.510363\) 上全部归一谱比误差小于 \(4.08\times10^{-12}\)。
- **二百零三**　[同一时间圆上相距两片的最大相关](../scalar/mixed_paired_maximal_correlation.md)　对面相关给同圆所有较小时距的上界，常数不含空间体积。在指定的有限组热圆上相关可以很小而真空无隙，传递到无限时间需要动力学输入。
- **二百零二**　[用正的有限多项式面权控制局域 Wilson 转移](../scalar/mixed_paired_operator_blocks.md)　沿原裸耦合标度取每面最高权 \(\lceil12\beta\rceil\)，固定物理盒的有序低能级误差趋零。四端反对称算子范数可绕开热态数，纯电模型中粗直边遗漏的最慢模由局域方环恢复。
- **二百零一**　[把完整纯度亏量分解为各空间尺度的交换残差](../scalar/mixed_paired_swap_residual.md)　由四端独立 Haar 读数得精确凸组合，末层可收缩为单点。它直接瞄准原半长圆的全谱条件，所需上界没有额外粗化层数因子。已用嵌套读数与非齐次核逐项检验。
- **二百**　[从普通热纯度直接给全谱隙工作下界](../scalar/mixed_paired_full_gap.md)　扩盒主事件给 \(\Delta_{\rm box}/T_c\ge0.95371\)，三盒共同事件给 0.87528。推断包含零动量及全部 Gauss 物理态，与平移接缝无关。附锐界的有限谱代数验证及四维 Wilson 强耦合对照。
- **一百九十九**　[用零质量的高维场实测同一套判据](../scalar/mixed_paired_massless_control.md)　三个完全相同的有限几何都能通过。对固定物理移距，半长圆的 \(V\) 在有质量自由场按 \(P^{1/2}e^{-mP/2}\) 衰减，在无质量例中按 \(P^{-2}\) 衰减。
- **一百九十八**　[固定粗格距把物理空间边长加倍](../scalar/mixed_paired_expansion.md)　三盒共同统计事件上，物理空间体积乘八后，混合扇区能量下端为 \(2.09124T_c\)，全层异号率下端为 39.58%。原轴移异常用十二条更长、独立的温度梯复测。
- **一百九十七**　[六格空间混合能隙的裸耦合稳定区间](../scalar/mixed_paired_coupling_interval.md)　对十步校准、两格轴移，原工作事件覆盖临界耦合所报的一倍标准误。已保存的两类接缝作用量另给出 \(\lvert\beta-2.510363\rvert\le0.0025\) 上 \(aE_{\rm mix}\ge0.24805\) 的工作界。
- **一百九十六**　[普通粗化、平移接缝与开段的条件方差](../scalar/mixed_paired_block_map.md)　两个正转移可以有完全相同的普通配分、粗场律与纯度，同时有相差近百倍的混合谱隙。对真实 Wilson 开段，推导出可检验的端片条件方差和单段参考热迹不等式。
- **一百九十五**　[实际存在性格族需要哪一个短圆动力学估计](../scalar/mixed_paired_schedule.md)　在原立方 \(P=aL\) 上取同空间的半长热圆，显式给出一个对每个网格有定义的非负量 \(V\)。其大盒物理指数可传至所构造的支撑纯相。上述经验格距对照在该格族之外。
- **一百九十四**　[同一物理盒的两格距检验](../scalar/mixed_paired_matched.md)　保持空间边长 \(3/(4T_c)\)、校准圆周、空间移距与块厚度，格距从 \(1/(4T_c)\) 减半。\(3^3,6^3\) 的全层异号率工作下端为 40.61%、40.67%，混合动量扇区的 \(E/T_c\) 工作下端为 3.0409、3.0504。
- **一百九十三**　[粗细格上的同一物理短臂与合并厚度](../scalar/mixed_paired_scales.md)　固定移距和初始臂长 \(1/(4T_c)\)，每块厚 \(1/(2T_c)\)。空间 \(2^3,6^3\) 上所有块的异号率工作下端分别为 44.13%、28.71%，两行使用同一个工作事件。
- **一百九十二**　[六格空间的普通十步与二十步圆缝合](../scalar/mixed_paired_sewn.md)　两复制界面给普通热纯度 \(Z(20)/Z(10)^2=0.2723\)，约 95% 工作区间为 \([0.1760,0.4213]\)。这使六格空间上的混合扇区谱比较能够跨任意时间长度。
- **一百九十一**　[从三轴立方动量轨道约束最轻混合能级](../scalar/mixed_paired_character_cost.md)　六格空间中，十步普通圆的一个轴移接缝即给每个完整混合动量字符 0.014957 的热权工作上端；分母中的真空权再由普通热纯度约束。
- **一百九十**　[临界对数厚度附近的逐字符窗口](../scalar/mixed_paired_log_window.md)　将自由场正积分的值与它的物理指数分别检验。对于固定的次级系数，\(\log\log P\) 项可区分零速率、正速率及高动量字符仍可见的区域。
- **一百八十九**　[高维自由场在什么厚度失去整片配准](../scalar/mixed_paired_log_blocks.md)　空间边长 \(P\) 增大时，逐段取模在 \(t/\log P<3/(2m)\) 的严格次临界范围趋向 1，超对数且 \(o(P)\) 的厚度恢复最低动量字符的完整质量指数。
- **一百八十八**　[用四步与八步热圆约束任意长圆](../scalar/mixed_paired_short_circles.md)　真实 \(2^3\) 空间的指定动量扇区满足工作界 \(aE_\chi\ge0.71437\)。同空间所有足长偶数圆、每个一格块的异号率共同至少为 38.01%。[图](scalar/mixed_paired_bounds.png) · [有限谱代数的 Lean 验证](scalar/PairedShortCircles.lean)
- **一百八十七**　[四条长弧、三个热圆和空间热重数](../scalar/mixed_paired_entropy.md)　推导消去公共能量零点的热曲率条件，并构造真空隙固定、所有非中心失配之和仍趋零的变场种数模型。
- **一百八十六**　[用普通短臂的有符号读数控制前史](../scalar/mixed_paired_conditional.md)　有界递推和固定端点残差给非中心失配单侧证书。在可完全求和的有限规范图上，12 次条件更新给 0.48978，真值为 0.49862。
- **一百八十五**　[两个非中心切口的真实条件短桥](../scalar/mixed_paired_mirror_wilson.md)　\(2^3\times8\) 上保留前层符号的两次真实加权异号率，工作下端分别为 49.58% 和 49.20%。
- **一百八十四**　[在真实长圆上约束保留前层符号的连续失配](../scalar/mixed_odd_paired_terminal.md)　\(6^3\) 上两次连续合并后的末块，八步和十步圆的真实加权异号率工作下端为 29.28% 和 38.55%。\(2^3\times8\) 的同一条三步递推覆盖两个非中心步，三步平均的工作下端为 18.99%。
- **一百八十三**　[相对论有质量自由场的同一体积检验](../scalar/mixed_character_free_field.md)　在固定物理带宽内，空间 Fourier 模已足以确定相邻片的相对原点。先细化再扩盒时，逐块取模失去有符号热指数。
- **一百八十二**　[扩盒时集体判向造成的符号记忆](../scalar/mixed_character_memory.md)　在质量已知的独立两态链阵列上，整片识别相对平移的错误率随体积指数变小。逐块取模给零物理指数，继承前层符号的递推保留截断后的真实指数。
- **一百八十一**　[两种真实时间圆上的相邻片重叠](../scalar/mixed_character_overlap.md)　\(2^3\) 空间、四步和八步圆均直接读全圈正乘积。32 条新链给出的每格有限热指数工作下端约 0.143 和 0.141。
- **一百八十**　[每段重新判读相对空间平移](../scalar/mixed_character_blocks.md)　相邻块有精确动量投影公式。全圈正倾斜的一阶均值可给有限热指数下界，保留了难辨和易辨路径各自的权重。
- **一百七十九**　[真实四维时间圆中一个完整步的绝对损失](../scalar/mixed_odd_absolute_floor.md)　对每个 \(N\ge4\)，固定短移位的 \((H_1-H_2)/W\) 有全有理数校验的正下界。五格与六格空间分别为 \(10^{-752}\)、\(10^{-1437}\)。活动磁链接的局部方差与空间体积无关，整片电核比仍付出指数体积代价。[整数与有理数证书](scalar/mixed_odd_absolute_certificate.py)
- **一百七十八**　[逐物理块比较两个仍带符号的短臂](../scalar/mixed_odd_paired_blocks.md)　得到可迭代的正振幅，固定空间长圆指数精确为 \(\min(E_*,\log 2/t)\)。在原细化、扩盒极限中，正的平均异号率足以给质量隙下界。
- **一百七十七**　[物理裸耦合下连续 \(SU(2)\) 短桥的独立抽取](../scalar/mixed_odd_forest_bridge.md)　\(2^3\) 空间的两片固定端点及开邻域可精确重抽平移签和 8 条连续时间链接。用 393216 个完整提议和独立分层积分复核。
- **一百七十六**　[固定端点短臂的多数与平票](../scalar/mixed_odd_majority.md)　联合独立的短臂签名可上下夹住完整振幅，差值等于平票概率。精确规范模型的某个深层已有 99% 以上真损失，仍需 524288 对签才能用这种夹逼得到正下端。
- **一百七十五**　[回路零面的积分与可重复读取的边界符号](../scalar/mixed_odd_heat_boundary.md)　四链接回路的解析耗散与高维截面数值积分相合。越来越多互不共边的基本面可保存人为指定的奇平移符号，显示真实热圆边界权重的重要性。
- **一百七十四**　[全部活动链接的四维 Wilson 时间步零面流](../scalar/mixed_odd_heat_flux.md)　精确的非负零面流累积为 \(\log(H_b/H_{b+1})\)。各链接贡献由在同一时间规范框中的短臂签名协方差决定。
- **一百七十三**　[相同中心带移到更深的时间片](../scalar/mixed_odd_deeper_slice.md)　\(6^3\) 空间上新做八、十步两圆和 96 条切片链，轴移、面对角移的原方环签名辨识力显著衰减，完整中心带损失的统计下端均为零。[两个时间长度独立正配分的 32 梯](scalar/mixed_deep_circle_calibration.md)
- **一百七十二**　[五格首箱和原热圆的完整损失](../scalar/mixed_odd_cross_witness.md)　在旧数据上选定单侧目标，再揭盲新交叉配分。首片到圆心的相对损失工作下端约 12.06%，换一批独立轴移校准为 1.93%，两者共享箱观测。
- **一百七十一**　[五格交叉接缝的独立正配分](../scalar/mixed_odd_cross_calibration.md)　16 条独立梯给 \(Z_{21}/Z_{10}=0.98998\pm0.01264\)，为条件箱提供独立校准。
- **一百七十**　[在较大物理盒上联合读取五个真实接缝](../scalar/mixed_odd_volume_last.md)　\(5^4\) 上 60 条独立链同步读取两层，整段符号衰减的统计下端为零。即使固定五类事件概率，已有配分的不确定性也足以使符号箱质量过零。[联合误差分解](scalar/mixed_odd_volume_last_bounds.md)
- **一百六十九**　[单链接转动穿过有符号核的零面](../scalar/mixed_odd_local_flux.md)　四维 Wilson 的局部作用代价可取格距和体积一致的常数，仍需控制符号翻转的带权概率。有限 \(\mathbb Z_2\) Wilson 盒可用整数转移逐项验证
- **一百六十八**　[较大五格盒的两格轴向移位配分](../scalar/mixed_odd_axis_two.md)　两批共 12 条独立温变链给 \(R_{20}=1.00511\pm0.01678\)，新增约束把单轴非零动量概率的联合工作上端收紧到 3.83%
- **一百六十七**　[两端都能辨认时的末段方环检验](../scalar/mixed_odd_pair_witness.md)　两格上预定的保守同时区间都含零，粗格高阈值事件在使用共同配分协方差的补充方法中检出正抵消
- **一百六十六**　[同一细格时间圆连续两层的符号辨认](../scalar/mixed_odd_last_disagreement.md)　在 \(6^4\) 盒中，完整两格带的符号衰减在两批各 48 条链中分别给出 23.18% 与 31.33% 的约 95% 工作下端
- **一百六十五**　[真实时间圆末段的方环符号](../scalar/mixed_odd_endpoint_sign.md)　单臂符号含信息，72 条新长链中两端的方环符号乘积仍未给末段的抵消增量作正的统计下界
- **一百六十四**　[固定物理短移位与五格动量律](../scalar/mixed_odd_local_shift.md)　重复第一方向的固定位移保留原热信号的物理指数，五格已有接缝的误差允许新签配分比低至零
- **一百六十三**　[从独立正桥取得符号共同质量的下界](../scalar/mixed_odd_replica.md)　两至三份独立桥的签名乘积可直接用于见证，在有限 \(2+1\) 维 \(\mathbb Z_2\) Wilson 模型逐项给出严格数值区间
- **一百六十二**　[固定全圆的有符号核绝对值乘积](../scalar/mixed_odd_sign_transfer.md)　在同一圆累积两种符号的抵消，固定有限空间的长距离符号相关恢复所选动量扇区的能量
- **一百六十一**　[两格之间匹配八标签 Wilson 读数](../scalar/mixed_odd_wilson.md)　144 条独立复测链在相同物理厚度给出粗、细格中心前损失逐盒约 95% 工作下端 25.98% 和 1.22%
- **一百六十**　[三个平移标签精确消去中心条件均值](../scalar/mixed_odd_translation.md)　在每张参考片和中心空间平移轨道上成立，同时保留原热动量信号二阶矩至少一半
- **一百五十九**　[更换时间圆周的有符号代价](../scalar/mixed_signed_circle_penalty.md)　短、长正圆各自的单侧变分界给出补偿估计，独立旁观场可严格约去，固定整张内片会限制估计的精度
- **一百五十八**　[三个 Wilson 盒上的端点标量联合检验](../scalar/mixed_endpoint_dictionary.md)　108 条独立链在匹配的粗细格上区分了四项标量与单方环，粗格取得的四个系数原样移植到细格会降低收益
- **一百五十七**　[五个中心环的独立性与理想增益](../scalar/mixed_band_dictionary.md)　在 \(6^4\) 独立批上，五维中心方向给原早端项增加的最佳绝对贡献的工作范围为 \(3.14\times10^{-7}\) 至 \(3.18\times10^{-5}\)
- **一百五十六**　[在完整两格时间带内条件更新全部 2160 条原链接](../scalar/mixed_band_bridge_relax.md)　24 条独立链中，八次更新使同一中心方环的作用力分母降低 \(4.00\%\pm0.06\%\)。结合中心分部积分，完全积分所余份额的联合工作范围为 72.58% 至 96.03%
- **一百五十五**　[在同一组 Wilson 构型上积分相邻两张空间片](../scalar/mixed_band_spatial_hit.md)　六类条件力等权平均使分母降低 \(0.759\%\)，将每条邻片链接在力中的线性项都作条件替换，实测降低约 \(2.30\%\)
- **一百五十四**　[相邻空间片的条件积分与弱耦合尺度](../scalar/mixed_band_spatial_bound.md)　同时控制六张局部基本面的排列，在幅度不过度集中的中心方向上，以体积一致的方式从分母删去至少 \((1/18-o(1))\beta\,\mathbb E\|v\|^2\)
- **一百五十三**　[在真实 Wilson 格上积分两层时间链接](../scalar/mixed_band_checkerboard.md)　在 24 条链的同一中心方环上，两种棋色的条件均值合用使变分分母降低 \(1.510\%\pm0.012\%\)
- **一百五十二**　[两张时间链接层的体积一致下降量](../scalar/mixed_band_checkerboard_bound.md)　对任意光滑中心方向，两侧各积分一种棋色，所得方差降幅除以扰动平方范数的系数在弱裸耦合趋于 \(1/432\)
- **一百五十一**　[积分掉内部链接后整带作用力的最小分母](../scalar/mixed_band_mean_force.md)　固定真实圆上，增厚动态带逐层降低两端的 Fisher 信息。单转子基准精确取回最低能量，纯电真空的固定厚度正下界对空间边数一致
- **一百五十**　[真实五格盒上的空间动量滤波](../scalar/mixed_volume_filter.md)　36 条独立链的同场配对给出预设滤波单独捕获原方环下界的 43.0%。两种方环合用的增益尚待独立确认
- **一百四十九**　[平滑中心方环的整带作用力](../scalar/mixed_band_smooth.md)　48 条独立链中，平滑并选择四个最低混合动量后，两格带仍有已固定早端方环以外的正贡献
- **一百四十八**　[传播时间如何选择空间动量宽度](../scalar/mixed_volume_filter_free.md)　三维有质量自由标量中，固定宽度探针的份额按 \(P^{-7/2}\) 消失。将动量宽度取为早臂传播时间的负二分之一次方能保留正份额
- **一百四十七**　[磁等值面扰动与普通扰动的同场比较](../scalar/mixed_magnetic_current.md)　预定方环的作用力分母降低约 0.16%。总下界的变化仍小于本批误差
- **一百四十六**　[保持每张空间片磁作用的扰动](../scalar/mixed_magnetic_tangent.md)　固定有限格上仍有可读出两轴平移差最低激发能的规范不变扰动，给出投影后散度的精确式
- **一百四十五**　[扩大物理盒后的同一空间方环](../scalar/mixed_volume_witness.md)　五格的单探针相对损失下端约 0.463%。消去端点归一后，它捕获的投影量约为三格的 1.43% 至 1.48%
- **一百四十四**　[扩大物理周期后的五格配分校准](../scalar/mixed_volume_partition.md)　在 \(5^4\) 的四角接缝上沿两条路径、两个主批次求端点方差，并增加独立链核对轴移配分的波动
- **一百四十三**　[逐链接局部方差在时间连续化中的份额](../scalar/mixed_hermite_scaling.md)　固定有限空间格并含磁势，带内的一阶 Hermite 项取得实际损失的四分之一。纯电真空的固定低能窗还可对空间格大小一致
- **一百四十二**　[从整段时间带的作用力给方差损失作下界](../scalar/mixed_band_current.md)　左右两臂消去了未知后验。独立 48 链的两格相对损失下端为 54.61%，已有早端方环以外的作用力项也取得正的统计下端
- **一百四十一**　[由三种时间长度的普通 Wilson 面均值直接积分热配分曲率](../scalar/mixed_center_integration.md)　在同一 \(6^3\) 空间格上用 768 条独立正则链核对换圆量。两个无偏平衡估计量间的配对差限制当前积分精度
- **一百四十**　[原 Wilson 电作用的正高斯中点及局部链接协方差](../scalar/mixed_gaussian_midpoint.md)　将时间步精确分半后，逐空间边求和的一阶方差下界严格为正。固定有限空间加长时间圆，它的衰减率精确读出两方向平移差所选的最低激发能
- **一百三十九**　[用四步圆的两签和六步圆的早片测量换圆偏差](../scalar/mixed_center_score.md)　同空间、同耦合，在物理平滑方环的平方这一个方向，测得归一化协方差贡献为负，能减少中心迭代的不确定量
- **一百三十八**　[在完整四维 Wilson 格上重接两对时间圆并量取曲率](../scalar/mixed_center_curvature.md)　\(6^3\)、\(\beta=2.510363\) 的普通 \(4+8\) 步与 \(6+6\) 步几何，另用三个平移动量类别的概率给曲率作独立下界
- **一百三十七**　[有质量与无质量的连续自由场对同一中心读数的响应](../scalar/mixed_center_free.md)　三维周期空间、相同物理步长 \(t\)。无质量标量的真实中心损失按 \(1/P\) 消失，有质量标量趋于 \(1-e^{-2mt}\)
- **一百三十六**　[把不同圆长的中心损失接成支撑纯相的质量下界](../scalar/mixed_center_iteration.md)　更换圆长的累计代价由四个正配分的交比和后验四阶矩控制。两个正定有限模型对换测度给出相反方向的偏移
- **一百三十五**　[同场比较固定物理平滑尺度下的方环](../scalar/mixed_slice_smearing.md)　预注册的三维空间 APE 方环给出粗格 39.05%、细格 6.11% 的逐格相对损失下界，独立冷热链和配对误差均归档
- **一百三十四**　[正物理厚度整块的配对与原时间圆的外侧路径](../scalar/mixed_physical_registration.md)　两份独立短圆的配对误差由热纯度控制。原四角长圆需要不同的外侧路径，并给出局部物理读数的充分条件
- **一百三十三**　[原弱裸轨迹上整张细切片交换的障碍](../scalar/mixed_slice_exchange.md)　远离中心时，保留原始时间链接所能认证的比例趋零。另对两个固定物理格构型独立估算完整单步规范积分
- **一百三十二**　[临界强耦合体积窗中的高斯四标签极限](../scalar/mixed_slice_window.md)　\(V_s(I_2/I_1)^8\to\lambda\in(0,\infty)\)、\(\beta\downarrow0\)。第一步保留有限的标记信息，第二步相对损失趋于一
- **一百三十一**　[两档物理匹配格距上，指定内部切片至中心的实际损失](../scalar/mixed_slice_measure.md)　\(3^4\)、\(6^4\) 的独立四维 Wilson 路径，按三个正配分加权，从原始方环取得约 36.55%、0.342% 的逐格相对损失下界
- **一百三十**　[真实时间圆两臂和给定端面的条件热浴](../scalar/mixed_slice_observation.md)　给任意内部时间段作单侧估计，允许实际条件链只更新有限次。另以非可逆全扫和原 \(SU(2)\) 两步弧核对
- **一百二十九**　[真实基本面见证的第一段损失及首个遗漏的环](../scalar/mixed_plaquette_witness.md)　固定时间圆与空间、在强耦合展开中，全片基本面乘积的一个线性组合捕获第一段损失的全部首项。单个基本面能捕获的首项份额至多为 \(1/(3V_s)\)
- **一百二十八**　[按退禁闭温度匹配的两个空间格距](../scalar/mixed_wilson_refinement.md)　让空间和时间格数、移距同时加倍，比较相同物理尺度的 \(3^3\) 与 \(6^3\) Wilson 盒。原始链保留三种配分的协方差和两批独立细格复测
- **一百二十七**　[长短时间圆上三接缝比的有效质量](../scalar/mixed_time_ratio.md)　在真正四维小 \(\beta\) 区，固定短格步时，增大空间可使相邻比趋于一。在长于空间体积对数的时间圆上，同一比的每格步有效质量却有统一首项 \(4\log(1/\beta)\)
- **一百二十六**　[固定一个长圆并逐段读取两份动态中点的条件方差](../scalar/mixed_fixed_circle.md)　四种移位的正桥上，一个初值为 \(\pm1\) 的读数给出三接缝混合亏量的精确乘积。具有固定相对方差损失的正物理厚度时间段若占正比例，就能给每个支撑纯相的质量下界
- **一百二十五**　[直接测量同一四维 Wilson 空间格的两个时间长度](../scalar/mixed_wilson_measure.md)　\(3^3\) 空间、\(\beta=2.30\) 的三接缝混合亏量，从时间两步的 \(0.69234(305)\) 降至三步的 \(0.04244(876)\)。同一组配分还能以双零动量作参考，限制两步热圆的低能条件权重
- **一百二十四**　[保留符号的固定物理时间块和有限谱比较](../scalar/mixed_doubling.md)　用两份动态中点量化加倍消去的涨落。只在块边界截断电表示可给显式热权误差。真正强耦合立方盒里，过短的弧逐段取模所得上界在典型端面趋于一
- **一百二十三**　[同一条四维绕时管可以同时携带两向动量](../scalar/mixed_wilson_tubes.md)　在充分小的固定正裸耦合，混合亏量与单向亏量的任何 \(1+\delta\) 次幂之比可随等边周期指数增长。七张配分的推广允许十三类一维动量背景
- **一百二十二**　[三张移位配分给完整纯相质量隙的条件](../scalar/thermal_momentum_transport.md)　固定物理移距的混合亏量若沿物理周期以速率 \(m>0\) 衰减，所有支撑纯相质量至少为 \(m\)。两个宏观半移还给八个奇偶标签的互补配对判据
- **一百二十一**　[一个格步的斜接缝与全部细格动量](../scalar/screw_momentum_pressure.md)　在受控的原弱耦合短时间范围，所有精确动量标签等权到相对误差趋零。一个移位格步的配分对数代价首项为 \((2\pi^2/15)V_s/n^5\)，物理时间 \(an\to0\)
- **一百二十**　[同一局域源的两个动量窗](../scalar/dressed_phase_spectrum.md)　一个由固定小盒中场词作范数极限得到的源可读取每个支撑相的完整质量阈值。应力迹单通道另有固定时距的全阶判据
- **一百一十九**　[随机端面与局域回路的预测误差](../scalar/dressed_slice_cost.md)　原热端条件给精确的奇偶热权比，并以实际相谱底限制固定正物理厚度上预测残差和已读传播量可以同时达到的精度
- **一百一十八**　[开放时间背景能捕获的实际长圆热权](../scalar/open_background_pressure.md)　在原弱裸耦合轨迹，将所有足够薄的开放弧、基本面、位置及其线性组合纳入，捕获的半移奇动量热权比例仍随格距趋零
- **一百一十七**　[原物理时间圆的逐段移位转移与中点抵消](../scalar/shift_block_transfer.md)　普通圆上动态段的非负乘积可上界非零动量扇区热权。完整四维格的强耦合首项显示，四段各自取绝对值的损失渐近为 \(4d/\pi^2\) 倍，\(d=3V_s/2\)
- **一百一十六**　[在非线性 Wilson 积分中分辨短圆热压](../scalar/weak_thermal_pressure.md)　在扩大空间、缓慢增长的 \(n\) 上得到 \(n^3S_2(n)/V_s\to\pi^2/8\) 和半移代价，并在更短的圆上得到首个 \(n^{-2}\) 修正。物理时间 \(an\to0\)
- **一百一十五**　[沿两个方向读取同一张斜环面](../scalar/thermal_spatial_seams.md)　全耦合下用半移的动量奇偶与横向长圆共同上界热熵。固定四维格上，弱裸耦合平坦环周能贡献增长的热熵
- **一百一十四**　[用原热圆的三个时距分辨正能差窗](../scalar/thermal_ward_pressure.md)　对 \(k\) 个分离的局域簇，若能量上限 \(E>k\Delta_i\)，原弱耦合轨迹有一个固定正能差窗承载阶为 \(P^{3k}\) 的独立传播方向
- **一百一十三**　[空间移位的热响应与纯相质量隙](../scalar/local_thermal_curvature.md)　在原物理立方体平移时间接缝，若 \(1-(Z_s/Z)^2\) 以速率 \(\alpha\) 指数消失，全部所选纯相有 \(\Delta_i\ge\alpha\)。固定物理移距和空间半周均可用
- **一百一十二**　[多个独立位置的探针与对数时间圆的多项式热迹](../scalar/thermal_multicluster_rank.md)　允许任意有限的热熵对数增长系数。真实反射、\(3k\) 维平移计数及夹在中间的场词的差分把质量下界提高到 \(3/(C\ell)\)。原弱耦合轨迹的亚对数时间圆上，热熵必超对数增长
- **一百一十一**　[单探针的空间平移、低能态数与两种时间圆的基本面](../scalar/thermal_translate_rank.md)　三向物理平移差给一致可和的 Gram 行和。短圆二阶热熵增长系数若小于 \(3/2\)，单探针即排除一段正能谱
- **一百一十**　[固定一个非零动量和一个有限物理能量差窗](../scalar/neutral_momentum_transfer.md)　原弱裸耦合轨迹的应力迹可在一个有体积的动量区域分辨 \(\Theta(P^3)\) 个动量转移。双簇在固定总动量的谱边也给全质量隙的判据
- **一百零九**　[运动立方标量与两个相距很远的局域场词](../scalar/phase_ir_transfer.md)　在指定相内，开动量球壳中的立方不变态保留完整质量阈值。两端分别平均前，用横向反射可在原格给出未中心化两簇传播的下界
- **一百零八**　[四维强耦合热管与真实墙信息的衰减率](../scalar/thermal_tube_cost.md)　完整空间时间格上每个绕时管每步至少用四张面。给出随体积线性增长的二阶热熵上界，并由局部标量的真空返回量对照领先衰减率
- **一百零七**　[短时间圆上的热熵控制两侧全部墙的条件距离](../scalar/wall_entropy_iteration.md)　对相同空间和原作用，全部墙块对的条件平方距离之和有无块数因子的上界。热纯度已有良好估计时可沿时间加倍迭代
- **一百零六**　[两墙条件距离的正积分与弱裸耦合的完整微观立方](../scalar/wall_replica_cost.md)　利用四个未归一化 Wilson 积分比较真实墙与条件积律。对边长 \(b=\lfloor\beta^\eta\rfloor\)、\(\eta<1/320\) 的立方可控制全部链接。其物理边长仍趋零
- **一百零五**　[从零通量的墙数据到指定相的质量下界](../scalar/neutral_wall_transfer.md)　同时重抽两端后，只需逐个比较近、远两块新增的墙轨道，条件中只含双方已读的墙。若这些条件距离按物理时空距离指数衰减，能给原相同一质量下界。原弱耦合轨迹的这一衰减率仍待证明
- **一百零四**　[电表示截止对物理能谱和热迹的误差](../scalar/physical_spin_cutoff.md)　在原各向同性轨迹保留单边最高权 \(j<\lceil16\beta\rceil\)，固定物理盒的低能谱误差为 \(o(1)\)，完整热迹的相对误差也趋零。有限矩阵仍随边数增长
- **一百零三**　[局部交换被界面电表示压低](../scalar/gauge_swap_boundary.md)　在真实弱耦合格的空间切口选 \(k\) 个相隔的角，任意对面接线的部分交换权至多为 \((C/\beta)^k\)。这个面积效应单凭高能边界自由度即可出现
- **一百零二**　[指定纯相的双簇能动量谱](../scalar/physical_phase_pressure.md)　分开两个局部场词得到能动量测度卷积。对稠密场族构造的正量 \(J(M)\)，精确的 \(J(M)=0\) 等价于质量下界 \(M/2\)。应力迹的已知矩只给低能权重的上界
- **一百零一**　[局域场与中心电通量](../scalar/local_flux_purity.md)　中性扇区的热纯度足以检验原相的质量隙。同一带电扇区若有一个趋零能态，其余同扇区态仍受中性隙约束。真实强耦合格另给绕行通量的空间线性能量下界
- **一百**　[积分物理块内部的细链接](../scalar/block_uv_disclosure.md)　在原四维格上保留每层密度趋于零的空间墙及其短时间历史。给定这些数据和原先的近片前缀后，块内部新增的对远片条件互信息为 \(o(a^p)\)，对每个固定 \(p>0\) 成立
- **九十九**　[介观能窗的态数与短时间圆的热熵](../scalar/mesoscopic_thermal_count.md)　在完整各向同性弱耦合格上，取 \(n=\lfloor\beta^\alpha\rfloor,\ 0<\alpha<1/20\)。任意固定 \(0<A<B\) 的格点能窗 \([A/n,B/n]\) 均至少含 \(c\beta^d\) 个规范不变态，其中 \(0<d<3(1-20\alpha)/26\)。因此在 \(O(n)\) 格步内热纯度趋于零。这些能窗对应的物理能量趋于无穷
- **九十八**　[用对数长度的时间圆启动质量估计](../scalar/opposite_slice_purity.md#用对数长度的时间圆启动迭代) · [容许多个近简并能级](../scalar/thermal_phase_multiplicity.md)　在同一空间格上，令时间周期为 \(C\ell\log L,\ L=1+P/\ell\)。若热纯度误差按 \(L^{-s+o(1)}\) 减小，精确时间迭代给原连续相的物理质量下界 \(s/(C\ell)\)。只控制单块对整张对面切片的平方 Hellinger 距离时，总误差按块数相加。已在非零磁作用的连续时间区间核验
- **九十七**　[同裸耦合四维压力的体积差与实际局部源](../scalar/cubic_pressure_response.md)　对全 \(\beta\) 和正磁权，用空间 Gauss 积分将两个等边盒的总压力差上界降到 \(O(N^3\log(1+\beta))\)。真实局部曲率标签与裸作用的匹配还受到中心号和周期依赖的限制
- **九十六**　[多个低能级趋于简并时的质量检验](../scalar/thermal_phase_multiplicity.md)　以任意固定 \(r\) 个低能级为一组，用两项非负行列式积分与真场时间差区分组内劈裂和组外激发。充分条件仍可传到指定纯相
- **九十五**　[从两个相对切片的分布直接读物理质量下界](../scalar/opposite_slice_purity.md)　两个真实半周期传输核的平方给完整两片律。其配对误差若按 \(e^{-mP+o(P)}\) 消失便直接排除 \((0,m)\) 的谱。另有逐空间块的有界 Hellinger 估计，仅钉相对两片
- **九十四**　[从热纯度和分离四词传递有限空间真空隙](../scalar/thermal_purity_transfer.md)　只将同一空间的时间周期加倍，可用无源配分函数比同时控制全部场词的热迹误差。在已知的非零磁作用连续时间区间，证明物理热纯度趋于一，原 \(0.8656/\tau\) 真空下界也传到相应周期极限的局域场空间
- **九十三**　[真正重整化场的横向反射与可测时间窗](../scalar/physical_field_buffer.md)　分离的空间反射配对直接控制时间窗内条件均值的普通方差。原应力迹经单片空间涂抹仍有发散的普通方差。其正能谱的高能累积首项可从原 OPE 确定
- **九十二**　[逐细链接交换、局部配准与有符号磁面关联](../scalar/link_swap_clusters.md)　在各向同性原始链接的两份副本上，物理时间相隔的两边可以趋于一的概率沿基本面配准。另取树规范后，一条任意长单面宽条带的交换约束全消，两端磁面协方差由条带外部的有符号期望给出
- **九十一**　[介观磁曲率的能谱与真实四维热浴的局部判据](../scalar/replica_block_transfer.md)　对每个 \(0<\alpha<1/20\)，在 \(n=\lfloor\beta^\alpha\rfloor\) 上有界规范不变量的任意正能窗 \([A/n,B/n]\) 保留正谱权。厚度 \(b=o(n)\) 的桥不能获得统一的 \(1/2\) 以下余量。另有可在固定物理盒内核对的充分条件
- **九十**　[磁面星接回完整四维格后的外侧方差](../scalar/star_exterior_transfer.md)　积分十顶点所接的 67 条时空链接，保留全部 Gauss 积分。共边四面裸能量和的等时方差中，外部可预测份额在弱裸耦合极限为 \(0.34918\%\) 左右。相隔至少两格的两星可同时替换而精确保留关联
- **八十九**　[两个共享一条空间边的磁面及四维外界反例](../scalar/two_loop_pinned.md) · [一条边周围二至四张磁面的精确电核](../scalar/parallel_loop_pinned.md)　两面开图在 \(0\le\beta_t\le2.47\) 上一格步已过阈值。在 \(\beta_t=2.299188\) 取足一条边周围四张单位空间磁面，两个格步给 \(c_2<0.430642\)。钉住完整格的额外细链接可提高局部磁面相关
- **八十八**　[保留磁作用的开单方格整片钉端证明](../scalar/one_loop_pinned.md)　对完整 \(SU(2)\) 共轭类空间作确定性积分和有理截断，可检验强磁作用抵消对实际块厚度的影响；空间结构限于一个方格
- **八十七**　[热圆谱隙怎样传到原有的两次极限](../scalar/bridge_phase_transfer.md)　构造各有限空间真空均有隙且桥一致收缩的正转移例子，先格距、后物理体积时仍得到软谱。重整化场词需要额外控制
- **八十六**　[用一个端面平均的非负积分读取最坏的真实桥](../scalar/annealed_bridge_trace.md)　对原各向同性耦合、任意物理厚度给出全切片、全端面的上下误差界。矩阶充分大后，积分的根逼近最坏最大相关
- **八十五**　[一次局部应力插入与固定物理时窗的谱矩阵](../scalar/stress_spectral_transfer.md)　复局域场词的变分可读完整谱底。时间窗可以固定，需让矩阵阶数增长；无隙对照模型在第 31 阶仍给出正的表观阈值
- **八十四**　[整片交换与逐段交换的实际代价](../scalar/replica_exchange.md)　在真实各向同性介观格上，两种复制配对可由规范不变磁面区分。整片的总变差与最大相关所需的空间一致界具有不同的体积行为
- **八十三**　[两步相继传播的四维 Wilson 实测和独立复测](../scalar/iterated_measurement.md)　\(6^3\times24\) 上 32 条链直接测同一方环时间差被两个块削弱的程度。两组通过预登记检验，换用此前远端估计后第二步只在一组分辨
- **八十二**　[固定物理厚度、非零磁耦合的时间块](../scalar/physical_bridge_seed.md) · [两类变量消元与独立核验](../scalar/blocked_bridge_audit.md)　时间格距趋零时，全部端面和所有空间体积的上界可同时成立；\(b/\beta_t\to4,\ \lambda\tau\le1/4000\) 时物理真空隙下极限至少为 \(0.8656/\tau\)
- **八十一**　[全部细链接的四维 \(SU(2)\) Wilson 比较](../scalar/su2_bridge_seed.md)　对各向同性 \(0<\beta<2/9\) 严格建立三段桥上界；\(\beta=1/5\) 时 \(c_1\le13/44\)
- **八十**　[任意端面的三段时间桥与完整真空谱](../scalar/bridge_recursion.md)　同一厚度的两内切片最大相关若一致小于 \(1/2\)，经任意次拼接有显式双曲余弦上界；有限空间质量隙获与体积一致的下界
- **七十九**　[只针对指定相的有限格单时距判据](../scalar/selected_diagonal.md)　每行可使用不同的选相源，源只须在每个固定时距逐步读对指定相。若远端真实反射配对有指数上界，即得该相的完整物理阈值
- **七十八**　[两组实测方环对可见热谱权的限制](../scalar/reflected_spectrum.md)　计入反向热弧，利用近端信号与谱正性分别限制远端振幅，并给出方环所见跃迁能量的范围。数据只覆盖一个格距
- **七十七**　[由混合 Wilson 表恢复指定相](../scalar/phase_conditioning.md)　给定选定相的短时间带坐标，可用远处分离的场词、混合矩和正反射配对恢复该相的有限时间谱读数；极限次序影响谱底
- **七十六**　[同一固定小盒中的逐相稠密性](../scalar/local_word_density.md) · [局部词的归一化谱测度](../scalar/local_spectral_measure.md)　每个大盒只需一个远时距的绝对上界。每次加入的词数可以任意慢地增至无穷，足以检验所有相的共同物理阈值
- **七十五**　[从分离热圆读出的非负高阶时间矩](../scalar/thermal_spectral.md)　允许非自伴多时刻词。全部固定阶可以复用同一基本时间差，反向热弧误差随周期减小。无限阶的矩比决定该词可见的正谱边
- **七十四**　[真实平衡场的联合能量动量窗口](../scalar/equilibrium_momentum_window.md) · [四维谱的径向图](../scalar/equilibrium-momentum.png)　对局部空间曲率立方标量，放大的联合谱有显式光锥内密度。任一正能带中，\(\lvert\mathbf P\rvert\le E/2\) 所占的极限权重是 \(415/2048\)
- **七十三**　[周期热跃迁与有限空间真空的能谱窗口](../scalar/equilibrium_spectral_window.md)　在同一窗口内，\(n^8\mu_\beta([0,v/n])\to Av^8/8!\)，任意固定阶时间差也保有相应的首项；真空和热圆分别处理
- **七十二**　[真实立方标量连通关联及其系数](../scalar/equilibrium_curvature.md)　从条件曲率的不可预测能量与总能量之差控制远处边界。裸能和有界局部函数都有 \(C_\beta(n)\sim A/n^8\)，窗口为 \(n^8=o(\beta^{1/100})\)
- **七十一**　[平衡场对壳外条件可预测的完整方差](../scalar/equilibrium_upper.md)　对 \(w\to\infty,\ w\le(\log\beta)^K\)、固定差分阶数，中心面壳外可预测方差具有 Maxwell 首项。原量为 \(w^{-8}\) 阶，时间差为 \(h^{2k}w^{-8-2k}\) 阶
- **七十**　[任意奇偶周期的面能指数矩](../scalar/plaquette_spreading.md)　沿四轴推广一个取向的非均匀耦合，给出真实单面和任意稀疏面集的指数尾，以及裸面固定阶联合矩的 Maxwell 极限
- **六十九**　[真实周期格的单位格点能量](../scalar/equilibrium_energy.md)　对固定忠实表示的紧连通矩阵群，在 \(N_{\min}\ge\beta^{1/20}\) 的长方周期格上得 \(3\dim G/2+O_G(\beta^{-1/80}\sqrt{\log\beta})\)
- **六十八**　[两个独立半圆内的条件测量及盲复测](../scalar/reflected_sampling.md)　在 \(6^3\times24\) 的同一四维 Wilson 律上，48 条独立链、11,520 个外构型。两组 \(B_4/B_2\) 为 0.182、0.091，均支持小于 \(1/2\) 的有限格收缩
- **六十七**　[六组真实 Wilson 链上的反射配对比](../scalar/thermal_ratio_data.md)　固定物理方环在粗格独立复测的近时距比值为 0.117，逐项 95% 区间 [0.047, 0.197]。当时长时间圆的 8 条链未给出有限远时距比值区间
- **六十六**　[每个周期盒中的一对时距与连续正能谱边](../scalar/thermal_ratio.md)　对多时刻场词，利用奇偶周期均成立的反射迹和对数凸性，可用各大盒中一对逐渐远移的物理时距检验共同谱隙；三能级例子给出时距取得过快造成的热谱污染
- **六十五**　[真实周期 Wilson 平衡场中两层壳之间的方差下界](../scalar/shell_equilibrium.md)　对固定紧连通群和固定忠实表示，\(3w+5\le R\le\beta^\gamma,\ \gamma<1/(136+4k)\) 时，随外部一同平均，两种壳的可预测方差之差至少为 \(c_{G,k} h^{2k}w^{-8-2k}\)
- **六十四**　[非线性 Wilson 盒与 Maxwell 盒的联合尺度比较](../scalar/shell_weak_growth.md)　在相同内外条件坐标上比较归一律；固定 \(k\)、\(R\le\beta^\gamma\)、\(\gamma<1/(80+4k)\) 时，平外盒保留上述两侧界
- **六十三**　[随机壳可预测的方差](../scalar/shell_variance.md) · [高阶时间差](../scalar/shell_differences.md) · [四维截面](../scalar/shell-response.png)　平外大盒弱耦合极限中，中心面标量的壳方差为 \(\Theta(w^{-8})\)；对步长 \(h\) 作 \(k\) 阶时间差后为 \(\Theta_k(h^{2k}w^{-8-2k})\)
- **六十二**　[由有界壳产生的确定通量和最坏响应](../scalar/shell_flux.md)　四维 \(SU(2)\) 动态盒，固定 \(w\) 后取弱耦合。交换的恒定曲率可达中心；对所有幅度 \(M\) 的壳取最大值，在一段宽度上平均为 \(\Theta(M^2/w^2)\)
- **六十一**　[把构造中的正时间场词放到稀疏壳上](../scalar/straight_field_limit.md)　舍弃粗顶点盒内链接后，所用局域插入的全部负时间配对在有限截断上精确保留。在细格上将词移至粗顶点另花 \(O(ab)\) 反射范数误差
- **六十**　[有限轮 APE 空间涂抹后的绕线](../scalar/winding_tube.md)　理想实数归一化、固定涂抹轮数、横向周期足够大时有条件 Haar 混合。另给源码阈值按精确实数执行的一轮界
- **五十九**　[真空低能子空间在直绕线上的投影](../scalar/winding_spectrum.md)　相邻时间片同时积分，所有中心化绕线函数对有界物理能的谱权一致消失。移去绕线函数后的切片转移仍可含任意慢的模式
- **五十八**　[裸直绕线、整张粗网的条件 Haar 混合](../scalar/winding_haar.md) · [临界窗](../scalar/winding_window.md)　完整四维 Wilson 测度中，固定紧连通群的裸直边可在物理网格趋密时共同趋向 Haar。对 \(SU(2)\) 给出最坏外部下总变差和一致密度的分辨尺度及临界分布
- **五十七**　[周期大盒中全部带电横向二次频率和去掉软模后的谷势](../scalar/periodic_valley.md)　对任意 \(L\ge2\) 的平坦背景，全二次零点能差与到中心的角距除以 \(L\) 同阶。去掉留给九个零模的频率后，对每个 \(L\ge3\) 中心二次系数均为负
- **五十六**　[完整 Wilson 作用的粗细方环比较、空间绕线和各向异性转移](../scalar/wilson_block_action.md) · [平方余项、主对数与反射正性](../scalar/wilson_block_refinement.md)　四维任意构型在直线阻塞下有非负平方损失，最优一致系数为 1。只缩空间得到 \((\beta L,\beta/L)\) 的单点未归一比较；该比较模型的格点能隙为 \((\delta+o(1))\beta^{-1/3}/L\)
- **五十五**　[真正单空间格点的全部固定低能级、范数预解及标量隙](../scalar/periodic_zero_limit.md) · [九维势能形状和谱界](../scalar/periodic-zero-shape.png)　逐方向中心偶、含反射的立方标量满足 \(\beta^{1/3}[-\log(\lambda_1/\lambda_0)]\to\delta\)，解析界为 \(0.38649<\delta<5.28017\)
- **五十四**　[平行传输的磁曲率与独立检验](../scalar/transported_curvature.md)　另 96 条链中，连接相隔一格的曲率在两格时间间距有可重复的正投影。两种连接共增加侧面方差的 0.03148%，四格间距的区间仍含零
- **五十三**　[中央切片的前两组非零动量和独立复测](../scalar/midpoint_modes.md)　在 \(6^3\) 盒的 96 条独立链上，扣除基本面、平滑方环、绕线对后，两种面强度的新增投影都低于分辨率。间距四格给出前后半链敏感性
- **五十二**　[在真实边缘上证明整张切片的收缩，并恢复随体积加深的缓冲层](../scalar/marginal_contraction.md)　四维完整 Wilson 作用在 \(18\beta<1\) 时，对开放与周期时间盒给体积一致的最大相关界。同一参数区固定缓冲的共同归一会放大
- **五十一**　[四维连续局域场的阈值、迹形状因子与谱矩](../scalar/local_threshold.md)　纯自由场、带局域应力张量的混合真空、以及需要额外散射和解析条件的相互作用纯相估计
- **五十**　[四维强耦合胶球的动量集中与局域谱边](../scalar/glueball_band.md)　控制动量集中代价，给出零动量有孤立谱线、局域倍增仍超多项式的反射正模型
- **四十九**　[周期单空间格点的四次交换子势与能隙上界](../scalar/periodic_zero_modes.md) · [原周期盒的热跃迁与有限空间真空比较](../scalar/thermal_transfer.md)　真实周期零模的有限耦合有理证书，真实强耦合区的体积一致屏蔽，以及周期低能差的局域反例
- **四十八**　[三维空间开放立方体中全部 Wilson 面的最低标量谱](../scalar/cube_discrete_limit.md) · [固定紧连通单李群、忠实表示与全部传播时间](../scalar/compact_patch_growth.md)　在 \(R^3\le c\log\beta\) 的联合窗口，第一颜色单态簇有六个态、一个立方标量可由总磁面观测。区域的物理边长趋零
- **四十七**　[单方环所有传播时间的精确弱耦合极限](../scalar/ring_doubling.md) · [共边的完整离散时间转移](../scalar/coupled_patch_limit.md) · [面片和耦合一起增大的双侧估计](../scalar/coupled_patch_growth.md)　同系数的非阿贝尔时间面和空间磁面、两共边面的谱权与可增长平面区域
- **四十六**　[三个格距的独立热浴和中央切片条件投影](../scalar/open_gram_measurements.md) · [配分函数的独立 Bennett 测量](../scalar/slab_partition.md) · [完整范数的独立定向检验](../scalar/open_norm_check.md)　在真实周期空间、恒等时间端面上，计算传播后的方环越出三个探针的比例。单独记录所有未分辨的几何及原始链
- **四十五**　[开放时间盒的精确算子倍增、探针以外的平方范数及有限自旋尾界](../scalar/open_transfer.md) · [真实四维强耦合的体积放大定理](../scalar/open_volume_obstruction.md)　对每个固定缓冲厚度和传播步数，共同参考边缘的归一可以在已有指数聚类的区域随空间体积指数放大
- **四十四**　[与一项已发表的质量隙主张逐式对照](../scalar/weak_entry_audit.md)　检查高斯极限、转移算子不等式方向以及连通集合的计数。保留在实际 Wilson 作用上仍须证明的估计
- **四十三**　[固定物理间距读出每个场词的完整低能投影](../scalar/cone_sampling.md) · [谱锥与倍时时间图](../scalar/cone-sampling.png)　空间取样增加的动量副本有明确的最低能量。倍时反射矩把谱下界归约为一个有限时间读数与随后每个尺度的夹角代价
- **四十二**　[一般紧矩阵规范群的完整盒消元](../scalar/compact_wall.md)　对固定忠实酉表示，局部对数和内部规范投影给 \(0<\gamma<1/16\)。附 \(SU(3)\) 的非对易算例与 \(SO(3)\) 的主对数割面检验
- **四十一**　[十月应力迹与固定正时间场词的墙表示](../scalar/wall_fields.md) · [墙面旋度的精确高斯核与 Wilson 动量分解](../scalar/wall_maxwell.md) · [三个格距的墙面标量实测](../scalar/wall_measurements.md)　原场词的反射内积可沿同一构造逼近。等距墙的切向基本面包含完整零动量磁标量和额外动量的正谱权
- **四十**　[把原标度族的正时间关联约化到空间盒的墙链接](../scalar/finite_column_patches.md) · [完整立方体的 \(O(R^2)\) 代价、锐性与临界反例](../scalar/flat_patch_cost.md)　同时积分盒中空间及时间链接。可取 \(R=\lfloor\beta^\gamma\rfloor,\ 0<\gamma<1/6\)，墙占比趋零，其上仍需证明正的物理谱阈值
- **三十九**　[正时间滤波后测量方环的桥内方差](../scalar/bridge_projection.md) · [单路径虚拟链接的独立证书](../scalar/filtered_bridge.md) · [连续质量谱与增长的等时代理](../scalar/adaptive_scalar.md)　含反射范数、固定对比的独立复测和无隙基准；无限传播时间尚待控制
- **三十八**　[双端条件方差的转移谱判据](../scalar/infrared_identity.md) · [六组完整 Wilson 格的独立双副本复测](../scalar/bridge_measurements.md)　固定物理半宽 \(\ell,2\ell\)，实测三个规范不变探针及其任意线性组合；有限周期与真空谱的区别有精确公式
- **三十七**　[消去四分之一空间链接的完整时间列](../scalar/column_elimination.md) · [相邻双列的真实平衡背景](../scalar/column_pair.md)　十月 \(SU(2)\) 裸耦合、作用与边长已对齐；第一次消元产生可证明的跨时间有效相互作用
- **三十六**　[双层真实真空中的局域中心通量](../scalar/flux_semigroup.md) · [四组磁作用打开后的谱权和伴随环](../scalar/broken_flux.md)　双层的所有未选基本环有真实时间指数界；均匀模型恢复耦合后的估计容许任意低能的小谱权
- **三十五**　[有限 Wilson 时间步的强方环全谱与缝面耦合](../scalar/discrete_strong_time.md)　单环中性有序谱在任意实磁系数下受自由环谱控制；体积一致的正缝面条件仍随时间系数缩小
- **三十四**　[在均匀作用中加入密度为 \(1/8\) 的缺面通量](../scalar/uniform_flux.md) · [首个通量激发的矩阵元](../scalar/flux_energy.md) · [双面局部波函数的变分改进](../scalar/surface_dressing.md)　固定空间格距，可严格改进均匀 Wilson 哈密顿量的真空能量密度上界；激发谱仍待下界
- **三十三**　[缺面上的中心通量与双组态的动力学残差](../scalar/surface_classes.md) · [单组子空间及四种基态叠加的泄漏](../scalar/surface_residual.md)　在均匀磁项真实打开时给出随体积增长的残差，仍须控制随时间演化的局部激发
- **三十二**　[两组磁面形成高亏格曲面，基态重叠可精确积分](../scalar/plaquette_surface.md) · [乘积波函数的能量及涨落](../scalar/surface_energy.md)　有限周期盒的角色恒等式及其热力学极限，保留共同边的两个非线性磁作用
- **三十一**　[四分之一的磁面可任意强，其他磁面充分弱时有共同隙](../scalar/strong_layers.md)　固定空间格距、连续时间、规范群 \(SU(2)\)，估计包括跨块带色态和无限体积真空
- **三十**　[双副本取绝对值的体积损失与有符号空间分块](../scalar/wilson_gain.md)　真实的强耦合四维 Wilson 核及可解环模型；局部奇偶扇区判据可以按时间迭代
- **二十九**　[跨空间与时间的局域制备及精确 Gram 反例](../scalar/local_cost.md)　自由迹中，二十个单独软谱权小于 5.3% 的光滑块，组合后可超过 50.36%
- **二十八**　[完整应力张量光锥谱、剪切检验与点迹径向矩](../scalar/ward_audit.md)　给出每个固定相的 \(o(r^{-6})\)；有无隙二点谱可同时匹配已知紫外首项
- **二十七**　[低能概率和实时间制备直径的定量关系](../scalar/local_scale.md)　对厄米局域场词，半数谱权位于 \((0,u]\) 要求 \(uD>3/4\)，自由场给同一二次幂
- **二十六**　[原有逐相低能估计的常数与稠密场词的谱传递](../scalar/phase_words.md)　原构造对每个紧支撑场词已有 \(t^{-2}\) 界；单位态的一致常数将足以推出全谱隙
- **二十五**　[逐层误差的正 Green 核和无隙反例的区间算术](../scalar/layer_residual.md)　给出真实 Wilson 动力学所需的局部下界，已重构的理论在光锥处有可控的加权和
- **二十四**　[有限 Wilson 格距的光锥与物理层数的联合极限](../scalar/lattice_cone.md)　精确树级色散和对非负数据通用的有限求和权重比较
- **二十三**　[对每一构型精确消去动态层取样的常数噪声](../scalar/balanced.md)　同种子逐样本对照，保留中远时滞和算符识别的误差
- **二十二**　[用零动量守恒量标定非零动量双比](../scalar/ward_pair.md)，以秩一条件检验残差　实测近时粗格的秩一条件有可见偏离，连续匹配仍须证明
- **二十一**　[三个格距上的电磁作用密度与非零动量交叉关联](../scalar/momentum.md)　全动态四维 Wilson 裸算符，含独立加长时间盒的对照
- **二十**　[应力张量的非零动量交叉项给出逆质量平方谱权](../scalar/ward.md)，并控制固定物理块的两重正和　连续真空迹通道，光锥以上的正裕量待证
- **十九**　[用满支撑与字符连续性将混合迹谱的精确空窗传到所选相](../scalar/phase_support.md)　对原构造中的应力张量迹成立，应用仍需混合极限的红外估计
- **十八**　[按退禁闭温度匹配三个格距](../scalar/matched.md)，量取固定物理尺寸的方环及空间绕线对　三个格距的方环在首个正时间步有收缩，后续层与二维共同界仍未分辨
- **十七**　[固定空间切片的独立分层复测](../scalar/conditional.md)，对两维标量空间检验共同的收缩因子　\(6^3\times16,\ \beta=2.6\) 的全动态测度，最早一步有统计支持，后续迭代及物理标度仍待控制
- **十六**　[全周期四维 Wilson 热浴的正时间差分](../scalar/periodic.md)，四组参数与独立长链复测，另给有限时间环的精确绕回界　原始和平滑两种标量，固定格距，统计区间
- **十五**　[正物理时间差分消去混合真空常数](../scalar/positive_time.md)，给出可接入工作组极限的矩阵不等式与识别慢模的有理数检验　在固定物理块厚上需证明 Wilson 真空平均的条件矩下界，现有证书覆盖强耦合区与弱耦合对照模型
- **十四**　[开放立方盒的最慢标量能量和谱权](../scalar/box_modes.md)，分别按 \(N^{-1}\)、\(N^{-5}\) 下降，无限谐振子盒的标量关联按 \(u^{-5}\) 衰减　每个固定三维盒先取弱耦合极限，再取大盒和长时间。物理标度轨迹上的联合极限仍开着
- **十三**　[单个动态空间方格对磁耦合完整求和](../scalar/rotor.md)，同时追踪能隙、真空方差及谱权　固定空间图，从强耦合到 \(\lambda=1024\) 的全谱证书及弱耦合极限
- **十二**　[真空归一化的标量传播对空间耦合的响应](../scalar/vacuum.md)，一阶一致有界，二阶可随 \(\beta_t\) 线性增长　全三维切片动态，在 \(\beta_s=0\) 求导
- **十一**　[平坦界面上的 \(O(4)\) 扭转检验](../scalar/flat_interface.md)，把三个中心方向全部投影后仍有空间长程响应　对指定平坦边界的核取混合差，结论涉及最坏边界的空间局域性
- **十**　[全四维 Wilson 格点上的逐时间层衰减](../scalar/interface.md)，各向同性 \(\beta=1/32\) 时每层因子小于 0.004155　对所有时间厚度、空间体积一致，弱裸耦合区域仍待估计
- **九**　[整层时间链接的色表示收缩、闭路与共边融合](../scalar/colour.md)　带静态边界色指标的界允许任意磁耦合，中性闭路另算
- **八**　[两个带色块由一个 Wilson 面接成单态](../scalar/seam.md)，给中心面真空连通关联的双侧指数界　五面十六边的动态空间图，连续时间
- **七**　[两个共边方格的完整谱区间与边界色通量](../scalar/two_faces.md)，认证一次拼接的能隙变化并控制进入通量扇区再返回的矩阵元　七边开放块，连续时间，显式计算中磁耦合乘时间惯量为 1
- **六**　[两次共边面插入与高自旋截断误差](../scalar/spin_bounds.md)，给整个低能子空间和有限空间块以有理数界　任意有限 Hamilton 耦合，尚须控制压缩后转移算子的范数
- **五**　[固定空间格距的连续时间能隙](../columns/hamiltonian.md)，用两种算法核对标量能量系数，并推导传给连续纯相的充分条件　体积一致的强耦合 Hamilton 下界，空间格距仍固定
- **四**　[固定面与零动量立方标量的二阶连通展开](../scalar/README.md)，精确求和所有插入时刻　先在零空间耦合处求导，再移去时间端面和增大探针间距
- **三**　[时间列分块和体积一致的指数衰减](../columns/README.md)，附有理数证书　任意有限时间耦合，空间耦合充分小
- **二**　[中心与上下端面间有完整动态层](../slabs/README.md)，经典极小、强耦合路径界、直接热浴与独立复测　空间周期、时间端面固定，测中心标量对边界绕圈的响应
- **一**　下文给出两条与四条动态边的精确条件积分、窄条带上的抵消和坏胞元概率界　各向同性局部块和特定边界

# ETD45-SB · 障碍、证据与去重账

基线 [539aeb5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/539aeb5cf4480bf82a47393fb4cbb0ee3328f478)，2027-01-01，主门 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`，同一各向同性四维纯 SU(2) Wilson 律。原始扇区、时钟和极限合同见[主文](README.md)。表中标题为回攻编号，合并相同障碍的修复、分支和对照。初始问题与返回按数学内容整理，非逐字检索记录。操作、假设、反例和证明段在对应正文，脚本输出及范围在 [REPLAY](REPLAY.json)。解析项均为 PROVED-DRAFT，物理推断为 CONDITIONAL，反例只否定所列路线。全体实测门保持 OPEN。

## 六篇来源及并行回攻

四个系列六份稿件固定在 [OpenAI/math a2bbc6f](https://github.com/openai/math/commit/a2bbc6fd79ca59f967fa6599169d1e688ca75185)。作者、原始日期、版本以该提交各源码题页为准。各篇到具体源码行、精度和推导的链接见表中三份正文。核读证明选段和依赖边界，未逐行审计六稿。共享筛查包括三份正文末列的 Anthropic、DeepMind、数学社区与公开题面。未将其当作 Wilson 原律估计或独立审稿。形式化范围核对入口为 [388](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/388.md)、[389](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/389.md)、[390](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/390.md)、[391](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/391.md)。本轮没有运行 Lean 内核。

|号与证明|卡住的估计|读入机制、回攻结果与未付项|
|---|---|---|
|01 [PDE-A](ym_pde.md)|逐条件层相加|NS IV 联合读数、Hermite 对照。逐层损失 1/2 而联合损失指数小，REFUTED。须看交叉项。|
|02 PDE-B|上三角单次放大|NS IV 延迟闭合。固定幂返回的左逆。仍需实际短反馈裕量。|
|03 PDE-C|秩一慢模躲开所有固定窗|局部下范数与正弦权。以非对角衰减核算重叠，长带待付。|
|04 PDE-DE|长幂正则损失，标量幂不能保算子序|坍缩 IV 分带停止与 Jensen。反解单步代价，须控双交换子。|
|05 PDE-F|后验能用补集重建前缀|擦除混合与 PCV。对前缀全范数给出原律下界，指数过贵。|
|06 [L1](ym_limits.md)|移动谱带的边缘原子|半经典固定窗、分离投影。先证含端点上界再用开集，待场匹配。|
|07 L2–3|长块误差乘 N，交叉 Gram 失配|坍缩 I 长块端点及 Abel。得到两个相对型预算，慢方向仍付精度。|
|08 L4|试探真空不能使行和严格为一|基态变换。直接积分梯度时保留有符号势，须逐向量控制。|
|09 L5|试探外慢模离开又返回|相继观测及可观性。二阶漏量检验，须同源同律。|
|10 [AS1–2](ym_spectral.md)|只看单点会漏重数，首返逆表面指数放大|算术 II、VII 与非交换首返分解。完整正惯性与联合误差，须全块。|
|11 AS3–4|压缩真空根有系统偏差|VII 残谱、双验号。末矩定标并证明检测裕量，尚缺真实矩算子误差。|

## 补充回攻与交叉核查

|号与证明|卡点与读入的机制|数学返回，余项|
|---|---|---|
|12 [W1–3](LOCAL.md)|稀有慢模和单宽核污染。[谱测度核](https://arxiv.org/abs/2006.01766)及[外投影残差，命题 4.2.1](https://www.damtp.cam.ac.uk/user/mjc249/pdfs/colbrook_inf_spec_course.pdf#page=55)|闭区间试探覆盖，固定窗数后取极限。反向见证仅为诊断。|
|13 W4|裸保留源可为零。[Schur 提升，定理 1.2](https://arxiv.org/pdf/2105.02058#page=4)|用零能图带回源及质量矩阵，导出高荷残差项，不默认与谱投影交换。|
|14 W5|线性尾乘 N。[边界消元](https://arxiv.org/pdf/1102.2950#page=3)与 [Chebyshev 误差](https://www.tau.ac.il/~stoledo/Support/chapter2.pdf#page=14)|同一个图计算能量，得到二次尾，线性源项和字误差仍在。|
|15 W7|独立绝对误差乘 N²。[可逆网络的梯度与流](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/lyons_peres.pdf#page=48)及[负范数](https://ocw.kyoto-u.ac.jp/wp-content/uploads/2021/04/2017_Fluctuation-dissipation_relations.pdf#page=3)|对偶流量按低窗支付，直接用全梯度不足。须构造同律流。|
|16 [T1–3](THERMAL.md)|未知真空、未知精确首根。[谱端点](https://www.math.dartmouth.edu/~dana/bookspapers/ln-spec-thm.pdf#page=19)、[迹权](https://math.berkeley.edu/~linlin/qasc/live_notes_0121.pdf#page=74)、[热双态](https://mcgreevy.physics.ucsd.edu/s18/2018-239-lectures.pdf#page=70)|两迹包络与真空列支配。联合谱楔是同一返回的修正，仍有近简并列。|
|17 T4–5|旁观自由度压低真空权。[有效维数](https://arxiv.org/abs/0812.2385)及[Schatten 范数 `2.15](https://math.bme.hu/~mosonyi/Kvantum_matalapok/Math_fond_qphys200507.pdf#page=77)|直积有隙反例，改为算子试探和高阶迹。需付制备与倍增步长。|
|18 [BR1–3](TUBE.md)|单边刷新损失随体积，近左端泄漏。[条件链传播和独立对张量化](TUBE.md)|直接在真实路径积分，向两侧推远端点。仍缺跨颜色集体方差。|
|19 [R2](WALL.md)|旧 K22 的第 k 根不可直接测。[两块扫描迹，定理 2 附录 A](https://arxiv.org/pdf/1704.00850#page=27)|条件幂迹化为非负回程密度，暴露稀有起点障碍，仍依赖上游斜率。|
|20 R3–4|平均迹不能读出典型起点。旧 K5、K13、K24 与[截断似然检验](https://arxiv.org/pdf/1508.00335#page=11)|真实整墙往返上得到逐起点与有界子质量判据。仍缺物理缓冲带下界。|

合并口径为 5 + 4 + 2 + 4 + 2 + 1 + 2 = **20 个研究返回**。这是本次一组工作的内部分类，非 20 次独立外审，也非 20 条已证物理定理。各组共享文献筛查，没有为每行重新查遍各机构。未另计 W6（与 L1 同一极限问题）、T3 联合投影修订、PCV-R2 的单链接下界、BR2 的端点修订、R1（旧交换恒等式与[二阶行列式展开](https://aimath.org/~kaur/publications/u6.pdf#page=17)）、R4 的直接推论、校字、重放和发布。历史重复若经外审发现，应回退计数，不更改原数学状态。

**核查记录。** 同模型并行分读三组源码和回攻，交叉检查 AS、L、W、BR、T 的部分推导。已修正闭窗等号、原始矩记号与有理除法，保留单边时间冻结的反例。程序为小规模代数对照，未对真实四维采样、连续极限或全部先行文献进行独立复核。

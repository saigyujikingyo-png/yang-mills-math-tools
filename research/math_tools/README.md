# 主控数学工具

[实时进度与新材料](LIVE.md) · [定理、反例与组合条件](TOOLS.md) · [Lean 接口](lean/YMTools.lean) · [可运行的 Lean 用例](lean/Audit.lean)

主控的点能量密度与无迹对角源现在可使用物理倍距工具。真实迹的短距展开给出任意 \(c<4\) 的修正锚点。每个后续区间用两端和中点的配对生成两条低阶原场目标。程序可由原矩估计选取有理的质量平方中心与两把尺规，给出可送入 Wilson 环方程的单副本带符号系数。三时距控制还能供给主控的单时刻 Casimir 漂移判据。无界物理尺度的实际 Wilson 预算仍待取得。[完整推导与格点实数值](../scalar/energy_casimir_doubling.md) · [主控的单时刻锚点](../scalar/casimir_dyadic_drift.md)

~~~bash
python3 -B math_tools/tool.py energy-casimir-slab --left 4 --right 8 --gamma 3/2 --center 1 --rulers 2/3 4/5 --spacing 1/2 --buffer 1
python3 -B math_tools/tool.py energy-casimir-propagation --source diagonal --time 4 --buffer 1 --center 1 --gamma 0 --ratio-lower 373
python3 -B math_tools/tool.py wilson-dyadic-anchor --beta 2.299188
~~~

第 261 阶段的球壳对照给出了有质量场整面交换亲和度的反例、对数增厚的充分条件，以及原 Wilson 快照的首个同半径方向比较。[球壳结果与复算](../scalar/radial_shell_pilot.md) · [Lean 有限乘积引理](../scalar/RadialShellAudit.lean)

比较边界和真空谱时，先用 `thermal-geometry` 核对时间圆是否容许前向谱窗出现正信号。`spectral-window --midpoint` 可利用热圆反射和同扇区纯度，从中点附近三个时距检出低能真空权重。`phase-coverage` 可用同相二阶矩估计哪些真空相贡献了信号。已有 16 份 SU(2) 快照复算、四维标量反例和纯 SU(3) 边界对照见[谱窗与纯相选择](../scalar/thermal_local_spectral_window.md)。

主控从一个研究问题进入，查所需假设、读出结论，再选择能消费这个结论的下一个工具。已编号阶段来自项目主索引。尚未编号的稿件也按内容、关联代码和直接引用进入索引。卡片注明项目推导、外部定理、统计证据或 Lean 已核验的范围。

## 查询和组合

普通 Wilson 圆中，带内单个基本面的初始留存可用四条边以外的信息来控制。公开命令 `wilson-face-moments` 使用实际四个外场认证条件均值和二阶矩。`exchange-parity` 判断两副本的有符号插入能否通过活动方程。已有 16 份四维构型上的对照同时给出两条方法的实际分辨能力。[方差界、闭立方体对照与实格读数](../scalar/wilson_exchange_parity.md)

对于主控的等厚双臂，`orbit-merge` 使用同一短桥全部循环移位权，给出可沿普通轨道桥迭代的单臂留存上端。第三次合并还可用已有短圆纯度和真实中段直接下控损失。[原推导、两个物理盒的复算及两段桥条件](../scalar/paired_survival_orbit_kernel.md)

对带历史筛选的 Wilson 局部探针，`local-block-contraction` 从共面图距离和链接数计算最大相关平方上界。也可输入逐边界的未来局部接受率下界，并用擦除信道检验其精确代价。[强耦合推导、可复算命令和整层反例](../scalar/weighted_local_wilson_block.md)

单个基本方环也可先提出其面权，精确积分四条条件独立的边。这给任意有限裸耦合、任意可积的两端筛选一个局部上界。要由局部读数进入完整边界，还可逐条核算未观察链接所解释的剩余方差。[任意耦合的方环积分](../scalar/weighted_wilson_plaquette_channel.md) · [真实分隔壳的残余相关](../scalar/weighted_local_residual.md)

同一批时间关联也能用于正向证明。`spectral-band-upper` 用二阶差分上控一个闭低能带的真空权重乘以热真空概率。若在真空极限对稠密局部词证明相同的指数上界，就能逐个排除同一阈值以下的紧能带。[推导、相选择与 Wilson 复算](../scalar/thermal_local_spectral_window.md#用同三个时距上控低能谱权) · [有理数示例](publication/README.md#bound-weight-in-a-positive-energy-band)

在项目根目录运行以下命令。查询结果为 JSON，包含可直接打开的源码路径和外部原始材料。

本地谱带命令另支持 `spectral-band-upper --sharp`，取整数时间步的配对核在闭带两端的较小值。对原六格热圆的 \(n=1\)、\(x\in[2/3,3/4]\)，精确分母为 \(75/1024\)。[端点定理及原样本的两时距核对](../scalar/wilson_weighted_recovery_checkpoint.md)

~~~bash
python3 -B math_tools/tool.py stage
python3 -B math_tools/tool.py stage 156
python3 -B math_tools/tool.py route endpoint-to-spectrum
python3 -B math_tools/tool.py route sign-replicas
python3 -B math_tools/tool.py list
python3 -B math_tools/tool.py route neutral-cutoff
python3 -B math_tools/tool.py show spin-cutoff
python3 -B math_tools/tool.py find 中性
python3 -B math_tools/tool.py note scalar/neutral_wall_transfer.md
~~~

阶段查询的 `cards` 列出已登记的工具及其待证输入，`changed_sources` 指出整理后又有修改的源文件。`cited_cards` 依据研究稿的直接引用列出相关工具。`awaiting_card` 列出仍待整理的稿件。`workspace_lean` 给出本地模块的定理行号、公理查询名和编译命令。第 113 至 184 阶段还可按研究主题查阅，`routes` 标明每条匹配来自已登记的卡片、阶段摘要或稿件引用。实时页随主控的阶段表更新。

符号路线中，两至三份正桥的共同条件为 `(Y,z,r)`。复制法给按中心平方加权的 Bayes 错误率下界，等先验端点分布的共同质量为该错误率的两倍。固定全圆的符号乘积有自己的两臂权重，若要跨这两种读数使用同一个下界，须先建立测度比较。[复制界与控制模型](../scalar/mixed_odd_replica.md) · [同圆乘积及其端点律](../scalar/mixed_odd_sign_transfer.md)

专查第 163 阶段可运行 `python3 -B math_tools/tool.py stage 163`。对于同一个 H，主控的 `OddSignTransfer.telescope` 给真实留存率的精确乘积，共享库的 `YMTools.circle_loss_product` 可把各段损失的下界传为末端上界。二者可用 `explore --with-module scalar/OddSignTransfer.lean` 在同一内核中导入。[主控有限乘积定理](../scalar/OddSignTransfer.lean)

双端点路线把同一圆上的绝对损失转为相对损失，再支付改变圆周时的分布代价。固定短圆和长圆使用同一空间格与裸耦合。八次内扫对一个六格试场的分母降幅约为 4%，其作为变分下界输入时，还须给残余协方差及相同归一的分母上界。[实际带内热浴](../scalar/mixed_band_bridge_relax.md) · [独立留出的端点字典](../scalar/mixed_endpoint_dictionary.md) · [换圆的推导](../scalar/mixed_center_iteration.md)

下面的实例直接编译主控的 `CenterCurvature`，用其中的残余力定理取得不等式，再由共享库推出可加到已知探针上的收益。临时编译使用源文件的当前内容。

~~~bash
python3 -B math_tools/tool.py explore --with-module scalar/CenterCurvature.lean - <<'LEAN'
import YMTools
import CenterCurvature

example (loss probe cost post cross cap gain : Rat) (hc : 0 < cost)
    (hcap : cost ≤ cap) (hg : 0 ≤ gain) (hb : cap*gain ≤ cross^2)
    (hp : 0 ≤ loss-probe-post) (hx : cross^2 ≤ cost*post) : probe+gain ≤ loss := by
  have hr := CenterCurvature.residualCurrent loss probe cost post cross (Rat.le_of_lt hc) hp hx
  exact YMTools.band_witness_gain loss probe cross cost cap gain hc hcap hg hb hr
LEAN
~~~

零通量路线有两种独立入口。一个在原中性正路径律上估计近端块与远片墙之间的条件依赖。另一个直接在同一中性扇区估计有限电表示转移的纯度，再加回截断误差。短圆和倍长圆须共用同一空间、格距和裸耦合。固定物理盒先细化，再增加物理体积。[主控的中性墙归约](../scalar/neutral_wall_transfer.md) · [截断及热迹误差](../scalar/physical_spin_cutoff.md)

## 固定重抽次数下的双臂留存率

第 178 阶段定义了正振幅的逐段留存率。输入取原正时间圆上的端点对，保持同一参考切片与平移分支。每个端点各自重抽完整的前驱历史，得到正、负、零三值标记。两臂在共同端点条件下独立，前层标记须服从原来定义的精确律。本工具将重抽上限施加在当前被测的一层。把近似标记递归传入下一层另需传播其误差。[主控双短臂推导](../scalar/mixed_odd_paired_blocks.md) · [公开版的公式与数据格式](publication/README.md#measure-survival-on-a-signed-time-block)

~~~bash
python3 -B math_tools/tool.py route paired-blocks
python3 -B math_tools/tool.py paired-block --exact-draws 2 - <<'JSON'
[{"weight":1,"left":["1/4","1/4"],"right":["1/4","1/4"]}]
JSON
python3 -B math_tools/tool.py paired-block --iid-risk 1/20 endpoints.json
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/check_paired_wilson.py
~~~

精确律输入的两项是正负概率，余量给零签。示例留存比为 1/4，两份提议的区间为 [1/4,9/16]。样本输入是端点对数组，每行如 `{"left":[3,1,4],"right":[1,4,3]}`，列为正、负、零计数。保留全部端点对，提议数在见到标记前给定。抽样误差以独立外层端点对为单位。跨阶段使用时预先分配总失败概率。

令 p 为指定端点的标记活率，π 为两份独立活签异号的条件概率。n 份标记中 k 份活跃。交换平均后，活动分数为 A=k/n，已辨认的冲突分数为 B=2k₊k₋/[n(k−1)]（k≤1 时取零）。仅一份活跃时未辨认分数 T=1/n，其他情况为零。这三项的条件均值依次为 p、[p−p(1−p)ⁿ⁻¹]π 和 p(1−p)ⁿ⁻¹。每条臂以 L=A−B−T/2 和 U=A−B 夹住真实留存质量的条件均值。双侧各自相乘，再除以同一原端点律上的 E[A左 A右]，即得到正确幸存权重下的区间。重复使用同一条前驱轨迹会改变这些恒等式。[固定端点的分层积分](https://arxiv.org/abs/hep-lat/0108014)

两端区间的宽度至多为幸存律下两个 (1−p)ⁿ⁻¹ 平均值之和的一半。若每一臂在幸存律下 p<η 的概率至多 δ，宽度就至多为 δ+(1−δ)(1−η)ⁿ⁻¹。这个条件只约束实际落到低活率端点的质量。反例中两臂始终是公平活签，p=1/100，真实留存比仍为 1/4。每臂只取两份时，上界却是 39601/40000。固定 n 后令 p 趋零，上界趋近 1。[区间宽度和有限端点律的 Lean 定理](lean/YMTools.lean)

逐项枚举主控 2+1 维整数转移模型上的三值结果，并和八步圆的直接转移交叉检查。最深段的参考留存比为 0.25000000036。每臂 2、4、8 份时，上界向上显示为 0.76563、0.50543、0.32120。这一项是浮点矩阵对照。独立的有理数回归穷举小样本的全部标记序列。[本机交叉检验](check_paired_wilson.py) · [主控转移计算](../scalar/mixed_odd_paired_blocks.py)

四维短桥提供一个独立的条件校准。在第 177 阶段指定的 2³ 空间开邻域，两种裸耦合的单桥平均签绝对值至多为 0.34982、0.35809。两份独立已接受签的异号概率 (1−g²)/2 分别至少为 0.4388129838、0.43588577595。将这些数用于整圆仍需证明真实幸存端点访问该邻域的概率。森林提议的算法接受率与本工具的三值标记活率分别计量。[短桥的符号和端点邻域](../scalar/mixed_odd_forest_bridge.md#一个非中心开邻域与接受率)

### 非中心两端的平方差

在第 j 段推进后，给定稍后两张片及共同参考量。记条件活签偏差为 q(x)=d(x)/C(x)，C=0 的端点在幸存律 Γ 中质量为零。令 v=EΓ[q(x)q(x′)]，D=EΓ[(q(x)−q(x′))²]。Γ 在镜像两端可交换，故 EΓ q(x)²=v+D/2。利用 π(x)=(1−q(x)²)/2 得到

\[
\bar\pi=(1-v)/2-D/4 .
\]

中间核为 T 的剩余偶数次幂，因此 v 等于终端有符号平方范数除以该步开始时的幸存质量。真正中心处 x=x′，D=0，恢复主控的末块公式。一般位置可在固定同一端点对后抽两组独立活签 (L₁,R₁)、(L₂,R₂)，保持每组内两侧边缘正确，两侧允许共用随机数，估计 (L₁−R₁)(L₂−R₂)。其条件期望为 (q(x)−q(x′))²，样本值可为负。外层仍取 Γ。反例取独立公平的端点标签且内部符号由标签完全确定，正中段核可取独立乘积，v=0、D=2、异号率为零。[末块原始恒等式](../scalar/mixed_odd_paired_terminal.md) · [均方修正的 Lean 预算](lean/YMTools.lean)

~~~bash
python3 -B math_tools/tool.py offcenter-block --signed-upper 0.103576 --target-mismatch 1/10
python3 -B math_tools/tool.py offcenter-block --signed-upper 0.057216 --target-mismatch 1/10
python3 -B math_tools/tool.py offcenter-block --signed-upper 1/5 --drift-upper 2/5
~~~

第 184 阶段的 6³ 八步和十步圆各有两次合并。第一段之前 F₀=S，所以其 Γ 等于原正圆在该端点对上的边缘律，且 v=u′。将已报终端工作上端向上取至六位小数，给第一段设 10% 异号率目标，所需 D 上端依次为 1.392848 和 1.485568。这两个六格 D 需要另行估计，并与各自原数据的误差合并。主控已另用实字符接缝比较，在同一 2³×8 时间圆上，实测接缝和终端有符号比已给连续三步共同的正工作下端。最新数值见阶段原表和下列本机复算。其非中心估计随已筛选的段数付出 4⁻ʲ 因子。这些阈值是可预先登记的实验条件。[四组真实中心数据与工作区间](../scalar/mixed_odd_paired_terminal.json)

## 相邻片字符投影的整圆倾斜

主控将字符扇区的热迹比控制在整圆期望 E₀ exp(−sA) 之下，其中 A 是 J 个物理段的局域接缝重叠之和，0≤A≤J，0<s≤1/2。取 Y=A/J 和倾斜律 dPₛ∝exp(−sA)dP₀。对一个宽 h=JΔs 的层，配分比精确等于 Eₛ exp(−hY)。设 c=(2h+h²)/(2+2h+h²)。由 exp(x)≥1+x+x²/2 和代数弦界，exp(−hY)≤1−cY。若每层能同时认证 EₛY≥m，则整圆比值至多为各个 1−cm 的乘积，逐物理段的负对数下界为 Σcm/J。相邻层的权重在 [exp(−h),1] 内。每层仍需要所标定倾斜律的总体估计。[主控的相邻片投影](../scalar/mixed_character_blocks.md) · [实指数的二次下界](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Complex/Exponential.html#Real.quadratic_le_exp_of_nonneg) · [中间分布与配分比较](https://glizen.com/radfordneal/ais-pub.abstract.html)

~~~bash
python3 -B math_tools/tool.py route character-tilt
python3 -B math_tools/tool.py tilt-blocks --blocks 2 - <<'JSON'
[{"s":0,"h":"1/2","mean_lower":"1/2"},{"s":"1/4","h":"1/2","mean_lower":"1/4"}]
JSON
~~~

这里的两项均值是假设输入，示例给整圆比值上界 (21/26)(47/52)，每段速率至少 15/104。程序逐层核对 s 是否等于上一个终点。反例取整圈 Y 同时为 0 或 1，各占一半，则普通均值为 1/2，而 E₀ exp(−A/2)=(1+exp(−J/2))/2，逐段指数趋零。实际有限规范模型的四个对照里，k=1、J=6 时，直接热迹得到 E₀ exp(−A/2)≈0.05308780，分级倾斜界约为 0.05865798。这次模型对照按浮点矩阵计算。[两条路线的本机对照](check_paired_wilson.py)

在主控的 2³ 空间、β=2.299188 的真实四维 SU(2) 测量上，N=4、8 的终端倾斜均值分别给每格步衰减率的工作下界 0.03831、0.03799（向下显示）。两个周期使用同一空间大小。工作区间包含链平衡和 Student 误差模型的假设。本机脚本也把两组普通均值的工作下界送入一次宽步的证书，并逐项列出直接测得的 Laplace 变换区间。[真实热圆测量](../scalar/mixed_character_overlap.md) · [汇总数据](../scalar/mixed_character_overlap_data/summary.json)

另一个有严格质量隙 μ 的独立站模型给出了选线依据。若空间体积按 P³ 增长，每段重新辨认整片平移再取模，其整圈代理的物理指数为 0。保留前层符号的双臂递推在同一模型中保留 min(μ,(1−θ)log 2/t)。因此应分别监测普通正圆上的重叠和双臂幸存律上的活率。第 183 阶段在正质量的自由相对论标量场上，按先细化后扩盒的顺序得到了相同对照。[独立站推导](../scalar/mixed_character_memory.md) · [自由标量场推导](../scalar/mixed_character_free_field.md)

## Lean 与精确数值

本包只导入 Lean 标准库，锁定十月上游的 Lean 4.32.0。命令 `lean` 编译包、执行示例并核对每个公开定理的公理清单。命令 `explore` 可从文件或标准输入编译以 `import YMTools` 开头的尝试。公开接口的声明见源文件。[上游固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/lean-toolchain)

与十月源码对接时，格点律与轨迹入口是 `YangMills.wilsonLaw` 和 `YangMills.WilsonFamily`，分离场矩的前提是 `YM.FullVolume.FixedBounds`，提取次序见 `YM.Nonperturbative.continuum_with_position_tests`。这些符号已在固定提交中定位。本包目前形式化的是下游算术与逻辑，向上游实例化真实热迹和取限的部分仍由研究稿列出前提。[Wilson 家族](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L29-L48) · [分离矩](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)

~~~bash
python3 -B math_tools/tool.py lean
python3 -B -m unittest discover -s math_tools -p test_math_tools.py -q
python3 -B math_tools/tool.py bound --blocks 10 --per-block 1/2240 --k 3
python3 -B math_tools/tool.py bound --delta 1/10 --cut-error 1/100 --k 4 --emit-lean \
  | python3 -B math_tools/tool.py explore -
~~~

第一个预算例假设 10 个块对整张对面片的条件平方 Hellinger 距离各至多为 1/2240。系数 28 给出短圆纯度误差 1/8。对有限有理激发权，三倍时间圆的误差随即至多为 **2/343**。这些分数是调用示例；Wilson 路径律上的块误差要由独立的解析上界提供。

截断例假设有限表示的纯度误差至多为 1/10，原短圆的相对热迹损失至多为 1/100，倍长圆的截断迹小于等于原迹。由四个迹的恒等式，原纯度误差至多为 **3/25**。这个比较和系数 28 的合成在一般线性有序交换环上形式化；有限谱的整数时间倍增以有理列表实现。主控稿中无限谱、逐相提取和实际四维输入的证明状态各自列在卡片上。

本机在 `.runtime/elan` 有项目私有的固定工具链。另一节点可复用已有的同版本，或在项目根目录用 elan 安装项目副本。

~~~bash
env ELAN_HOME="$PWD/math_tools/.runtime/elan" elan toolchain install leanprover/lean4:v4.32.0
~~~

## 持续更新

独立版本已按 MIT 许可发布。每份变更在临时目录中编译 Lean、运行回归测试并复算四个数值脚本。监视进程把通过核验的版本以快进方式推送到公开仓，并核对远端提交号。实时页链接到最近核对的版本。[GitHub 公开仓](https://github.com/saigyujikingyo-png/yang-mills-math-tools) · [本地逐文件清单](open_source/release-manifest.json) · [本地源码 ZIP](yang-mills-math-tools.zip)

这台研究机使用首版提交登记的 42 个路径。新卡片在本地索引中继续积累，`status` 的 `public.pending_paths` 列出尚未纳入公开路径的卡片。依赖这些卡片的新路线同时保留在本地。若贡献者的提交使远端分支与全部受测的本地提交分叉，`public.error` 记录原因，须先合并并复核贡献。

~~~bash
python3 -B math_tools/tool.py status
python3 -B math_tools/tool.py follow
python3 -B math_tools/tool.py feeds
python3 -B math_tools/tool.py stop
~~~

- 本机运行期间每 60 秒重读研究稿。工具包内的 Lean 源码变化会触发一次内核复核并保存结果。监视进程通过文件锁保持单实例。停机后可用 `follow` 恢复。
- 公开候选缓存按 48 小时间隔刷新，覆盖核验仓与独立工具仓、公司数学公开仓、INSPIRE 和 arXiv 的 math-ph、hep-lat 公告。每轮研究复读缓存并择项查原文。网络读取失败会显示状态并保留上次候选。
- [catalog.json](catalog.json) 收录已整理命题及组合条件。原稿与关联代码的内容指纹保存在 [revisions.json](revisions.json)。原稿变化时，实时页会列出需要回读的卡片。新发现先带着原文、代码与引用进入实时页。跨定理组合经过数学复核后再更新卡片与对应指纹。
- 复核记录、公开源缓存和进程锁位于本目录的 `.runtime/`。机器重启后的第一次 `refresh` 可以仅凭本地文件重建索引。

复读变更稿并补正相关卡片后，可用 `record-revision 路径 SHA256` 登记实际读过的版本。稿件的当前摘要由 `note` 给出。已经继续变动的源文件会保留在待回读列表。

编号阶段按[研究轮次交接标准](RESEARCH_CYCLE.md)同步登记正向衔接、怀疑派核查、可构造的反例与复算入口。从项目根运行 `python3 -B math_tools/tool.py cards 323 328` 重建[首批六张卡](CARDS-323-328.md)。组合路径可用 `python3 -B math_tools/tool.py route rest-ward-tail` 阅读。

## 从两端检验固定物理时距的质量隙

\(\delta=1-\|e^{-hH}\|_{\Omega^\perp}\) 可以用同一相的真空时间矩测量。可直接核验 32 项不变质量读数的最佳相对上界、Jacobi 递推窗口、带误差的有限空间收缩或低能试词，以及无界子列的 Chebyshev 正平方。能量密度的两个专用入口另给至第 42 阶的严格符号及线性增加时间差时的无隙门槛。它们接受有理数。有限盒热跃迁要另行识别其中的真空贡献。[推导、真实应力迹和五档实格复核](../scalar/casimir_transfer_hardy.md) · [主控的 Lorentz–Jacobi 尾部](../scalar/lorentz_jacobi_tail.md)

~~~bash
python3 -B math_tools/tool.py casimir-coercivity --uniform-margin 1/10
python3 -B math_tools/tool.py transfer-hardy 1 1/2 5/16 7/32 21/128 --block-length 2
echo '[[1,1],["1/2","1/2"],["5/16","5/16"],["7/32","7/32"]]' | python3 -B math_tools/tool.py transfer-strip - --threshold 1/2 --probe 0 1
python3 -B math_tools/tool.py transfer-chebyshev 8 --edge 3/4 --compare 7/8 --missing-mass 1/4294967296
python3 -B math_tools/tool.py energy-square-depth 12 43
python3 -B math_tools/tool.py energy-depth-rate --slope 1/4 --radius 12/5 --rate-upper 4/3
python3 -B -m scalar.casimir_transfer_hardy
~~~

在同一真空相固定物理时距 \(h\)，单点能量密度方程现可直接检验。下列三个命令分别给出同一预算内的有限平移试解和无隙对照、由带误差真空时间矩取得的对偶证书、由两次真实应力迹配对排除候选时距的定量结论。第二、第三行的输入是测试示例。用原场真空相关时，应保留同一批读数的联合误差。[完整推导与低能窗归一](../scalar/energy_range_dual.md) · [主控的有界方程和质量阈](../scalar/energy_transfer_range.md)

~~~bash
python3 -B math_tools/tool.py energy-range-trial
echo '[[1,1],["1/2","1/2"],["1/4","1/4"],["1/8","1/8"],["1/16","1/16"]]' | python3 -B math_tools/tool.py energy-range-test - --probe 1 6
python3 -B math_tools/tool.py energy-range-trace --energy-norm-upper 2 --trace-readings 1 1/256
~~~

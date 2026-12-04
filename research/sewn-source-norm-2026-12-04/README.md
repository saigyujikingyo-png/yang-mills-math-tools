# 第 47 轮工具侧　同一剪切弱波的独立分母与两种旧面残余

普通 \(4^3\times288\) 周期 \(SU(2)\) Wilson，\(\beta=2.299188\)。全波 \(f_\star=(P-44P^2+256P^3)M/256\) 的独立平方范数工作上端为 \(9.656613\times10^{-6}\)。另一批 32 条独立链把原 \(Q(1,2)-h/16\) 的旧平面预测平方上端从 .005646141 压到 **.002378918**。因此用带符号分解认证 \(U_1\le .000020\) 所需的分母上端放宽到 **\(1.5144049\times10^{-6}\)**。本轮实测分母仍是该值的 6.38 倍。[分母原表](math_tools/handoffs/2026-12-04/sewn-source-norm/report.json) · [三分支原表](math_tools/handoffs/2026-12-04/sewn-source-norm/residual-report.json)

这里 \(h\) 是已给定有向旧平面内的绕圈乘积差，\(\Pi\) 为给定该面的真空条件期望，\(U_i=\langle\Pi f_\star,\Pi(Q_i-h/2)\rangle\)。两个切面共享母波和带符号的 \(H=\langle f_\star,h\rangle\)，各自使用原位置上的残余成本。以下不等号均为单侧统计工作端点，已给出向外舍入；“所需分母”一栏向下舍入。

| 单切面 | 三分支残余平方上端 | 支付 .000020 所需的 \(A_f\) 上端 | 与本轮分母合用所得 \(U_i\) 上端 | 该行并集风险 |
|---|---:|---:|---:|---:|
| \(Q(1,2)-h/2\)，残余 \(Q(1,2)-h/16\) | .002378918 | \(1.5144049\times10^{-6}\) | .000111545 | .043 |
| \(Q(0,1)-h/2\)，残余 \(Q(0,1)-h/4\) | .024020357 | \(7.6510697\times10^{-8}\) | .000458748 | .038 |

沿用此前另一批独立 \(32\times48\) 帧给出的分母上端 \(5.10167343\times10^{-6}\)，与本轮 \(Q(1,2)\) 成本合用得 \(U_1<.000070144\)，该计算的名义并集风险为 .053。这里共用原纯度 .015，另付历史分母 .025、\(H\) 的 .005 和新成本 .008。历史回溯分母 \(3.011\times10^{-7}\) 没有进入验收。第 47 轮旧面已能解释的 .00200154 全波份额和 \(x>11/64\) 带内波的 .00025103 仍各用原分母、原事件。[第 47 轮原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/bc4eca8a41cca57acf4e9f939fb79034199f2051/research/mirror-response-2026-12-04)

## 分母验收

每个母场有 24 个宽十二的时间块。所有十四个等时距配对从同一母场的相邻块读取，五组时距内用九个期望为零的差减小方差。16 条训练链确定系数，再冻结，另外 40 条确认链各取 32 帧。六项原配对的均值和整链标准误为 \((2.47194\pm14.19878)\times10^{-6}\)，冻定系数后为 \((-4.53335\pm6.29626)\times10^{-6}\)。冷热起步均值依次为 \(-16.6212,\ 7.5545\) 个 \(10^{-6}\)。同批标准误缩小 2.255 倍，上端仍宽于此前的独立确认。负的有符号点估计不改变平方范数的非负性。[采样前合同](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/138cc69fcb51bc3bbab9157bc7ea2dcc83aaa45d) · [验收前冻结的九个系数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/194e1801595a414a68330383c88d906f8cca1f7b)

这条分母行使用单侧整链 Student 预算 .015 和原四格短圆纯度 .015。真实全圆规范化迹可将六个带符号配对写成非负的逐谱平方和，保留真空项即得 \(A_f\) 上界。各块按真实条件平稳起点分支，壁上零深度用裸的固定空间链接。[等时距与热迹证明](math_tools/handoffs/2026-12-04/sewn-source-norm/MATH.md) · [确认原数](math_tools/handoffs/2026-12-04/sewn-source-norm/confirmation.npz)

## 两种绕圈和一个局域立方体

读完分母后，单独公开冻结第二份合同。32 条新外链各取 24 帧，共 12,288 个切口，每个切口从同一真实父场开三条独立分支。每支做 96 扫，保留全部臂间交叉。相邻自由绕圈在每个纵坐标从两圈中挑一条链接作条件积分，合法的十六种选择全部平均。原新层残余平方的有限扫估计为 \(.002160886\pm.000085561\)，冷热起步为 .00220850、.00211327。端点比上一批上端小 2.3734 倍。真旧层的残余预测还可能更小。[分支前公开合同及已留档的分母结果](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/9542ca824537fab3ba6b6524ab3eb2a159130014) · [原切口及三臂](math_tools/handoffs/2026-12-04/sewn-source-norm/residual.npz)

另取 \(z=1\) 的一个实际单位立方体 \(G\)，按同一 \(f_\star\) 做两种符号的完整平方。真有向旧面的配对 \(\langle\Pi f_\star,\Pi G\rangle\) 工作区间为 \([-.000838776,.000821780]\)，合计 .020，符号未定。异支 \(FG\) 裸交乘为 \((-13.49\pm21.82)\times10^{-6}\)。给定父场的有限扫会保留额外信息，因此该裸交乘单独不能识别真实旧面上的符号。[立方体位置与极化证明](math_tools/handoffs/2026-12-04/sewn-source-norm/MATH.md)

这些工作端点依赖四格热化、整条外链的误差模型和旧短梯的平衡。前后两份合同、三个独立批以及各布局的风险已经逐项留存。原格距、有限盒和这个三时距组合限定了结论。连续真空的物理质量隙仍需跨格距、扩盒及无界物理时距的动力学下端。

## 复算

在解包根目录执行。Python 需 NumPy、SciPy，种子重放另需 C++17，Lean 使用 4.32.0。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/sewn-source-norm/verify.py --lean --upstream --fixture
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/sewn-source-norm/verify.py --seeds --jobs 12
~~~

前一入口从原帧重建端点，另用独立线性系数表和三分支求和恒等式复核符号。504 个真热圆等时距分数等式、36 个真空上界、4,096 项合法掩码求和与 10 条 Lean 有理算术另列。后一入口重放全部 88 条链。四维 Wilson 的测度论推导见正文，Lean 文件覆盖其中的标量运算。[有理热圆](math_tools/handoffs/2026-12-04/sewn-source-norm/exact.py) · [掩码反查](math_tools/handoffs/2026-12-04/sewn-source-norm/masks.py) · [Lean 标量](math_tools/handoffs/2026-12-04/sewn-source-norm/SewnSourceNorm.lean)

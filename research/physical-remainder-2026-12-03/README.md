# 同一剪切波的场刷新与四时距界

**2026 年 12 月 3 日，工具侧。** 在各向同性 SU(2) 纯 Wilson 的两个独立新样本上，外场加权降低了约四成的得分成本，早阶 \(Pv\) 的响应均可检出。目标 \(Pz_2\) 的响应两盒仍跨零。测量给完整场刷新 \(D\) 的下界，实际 \(D(Pz_2)\) 尚未测定。

- [双端重抽与误差证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/physical-remainder-2026-12-03/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder/TUBE.md) 给出一对可测的有限时间列方差，前后各四步即可上下夹住整列 \(D\)。另给随格距细化的截断误差界与短波转移判据。
- [四时距矩界与同源齐次推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/physical-remainder-2026-12-03/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder/MOMENTS.md) 分开普通墙、完整场刷新与时间余项，给出给定精确四矩的锐界。
- [抽样前冻结的方案及输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f7a7b33ff2d11f09cf0226b90f752db2be16c5ea/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder) · [原始逐帧档与全部复算](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/physical-remainder-2026-12-03) · [本轮结果](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/physical-remainder-2026-12-03/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder/results.json) · [独立复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/physical-remainder-2026-12-03/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder/audit.json)

## 1. 两个独立新样本

两盒 \(\beta_s=\beta_t=2.299188,\ h=4a,\ d=1\)，时间长度 288，空间边长 4 和 6。每盒 36 条外链，各 64 帧，冷热交替，预热 432 扫，间隔 6 扫。原链所有时间原点占 \(7/8\)，固定每隔 16 层空间切片的分层观测占 \(1/8\)。每帧偏移为链号加帧号模 16。每内区间用独立随机流，含原平衡抽样在内共四次，允许区间内部的四次抽取相关。只在不同区间间乘条件均值。方法背景见 [Lüscher 与 Weisz 的多层积分](https://arxiv.org/abs/hep-lat/0108014)。两盒总计 4608 帧，整链为统计单位。

| 同盒工作量 | \(4^3\) | \(6^3\) |
|---|---:|---:|
| \(r_1\) 区间 | [.00494829, .01004332] | [.00549029, .01094676] |
| \(r_1\) 冷、热起点均值 | .0079676、.0070241 | .0074015、.0090355 |
| 加权成本 \(C\) 上端 | 20.034348 | 20.002380 |
| 相对固定概率的成本节省下端 | 40.6002% | 40.3887% |
| \(D(Pv)\) 工作下端 | \(1.22218\,10^{-6}\) | \(1.50698\,10^{-6}\) |
| \(Pz_2\) 的得分响应区间 | [−.00164578, .00275427] | [−.00260175, .00226672] |
| 该得分能证明的 \(D(Pz_2)\) 下端 | 0 | 0 |

每盒独立的一组名义 95% 工作区间。沿用[同盒普通热纯度](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/71e6c195e5b9b69e5241a0983438ddfb4f1ddecd/research/propagated-inner-arms-2026-12-03/scalar/shear_two_arm_retention.md)单侧 .015 一次。其余为 12 个矩各双侧 .0015、三个响应各双侧 .004、成本单侧 .003、节省单侧 .002。原梯与新 36 条整链仍依赖平衡、独立链和 Student 近似。旧梯有标签未完成往返，六层对数纯度前后半差异明显。没有重抽这 32 梯。两盒的 95% 不作共同 95% 使用。

设 \(\operatorname{Tr}P^n-1\le s\)。两盒分别取 \((n,s)=(8,.43),(6,.27)\)。由普通纯度大于一半先得真空权大于一半，继以 \(p_n\le(1+S_n^2)/(1+S_n)^2\) 得此界。支撑跨度至多 26 的有界插入，用正转移的热迹余项给每个原量加
\(K(s^{\lfloor262/n\rfloor}+s^{\lfloor288/n\rfloor})+10^{-10}\)。
矩、响应、成本及其节省分别取
\(K=36V, 6V(3+6\beta), 2(3+6\beta)^2/.2402907280\)，\(V\) 为空间体积。插入核逐点由原转移核的 \(K\) 倍控制，故其算子范数也至多 \(K\)。末项为数值余量。整链区间和热迹端点均为工作假设下的推断。

## 2. 同一波函数与真正的得分成本

\(P\) 为无限时间的真空归一传递。令 \(E_t\) 为两方向电面半迹之差的空间平均，\(M_t\) 为 \(ik,jk\) 磁面之差的空间平均。定义
\[
 F_t=\sqrt V\,[E_t-E_{t+1}+(M_t-M_{t+2})/2],\quad
 v=E[F_0\mid X_0],\quad W_j=\langle v,P^jv\rangle .
\]
反射后左端为 \(-F_{-j-2}\)，故 \(W_{2j}=-E[F_{-j-2}F_j]\)，\(j=0,\ldots,11\)。取
\[
 w=(I-P^4)v,\quad u=\frac{W_8-W_{12}}{W_0-2W_4+W_8},\quad
 z_2=P^8v-u w,\quad f=Pz_2,\quad N=\|z_2\|^2.
\]
这里投影与两步损失都使用同一个真空下的 \(v\)。有限圆上先读有界乘积，再加热迹余项。未经条件化的半边平方会混入接触方差。

固定剪切第一方向 \(i\) 和横向奇偶色 \(c\)。每个面至多含该色的一条边。两种平移和三次循环换轴按对称性平均。对该色每条中央边 \(e\)，令 \(U_e\) 为单位四元数，\(g_e\) 为两个 \(ik\) 钉之和，\(H_e\) 为全部六钉之和。取分部积分得分
\[
 S_e=\frac{3U_e\cdot g_e+
 \beta[(U_e\cdot g_e)(U_e\cdot H_e)-g_e\cdot H_e]}{\sqrt V}.
\]
固定该边以外所有链接，球面切向量场的加权散度积分为零，故条件均值为零。将 \(S=\sum_{e\in c}S_e\) 分成纯空间和两个时间钉，写为 \(S^0+S^-+S^+\)。给定中央切片后正负时间臂独立且互为反射，因此 \(j=1,5,9\) 时
\[
 r_j=E[S(P^jv)]=\tfrac12 E\{F_j(S^0+2S^-)-F_{-j-2}(S^0+2S^+)\}.
\]
正臂与过去的力配对，负臂与未来的力配对。成本单独使用原帧的两侧力。

对整组列共用一个方向 \(\sigma\)。仅在本次耦合取
\(p_e^\sigma=.2402907280+.019(|H^{sp}_{e,\sigma}|^2-1/64-10^{-9})_+\)，由[外场下概率证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03)逐点不超过真实 \(1-q_e^\sigma\)。令 \(I_e\) 表示以此概率独立刷新该列。对任意中央函数 \(g\)，随机得分 \(\sum I_e S_e/p_e^\sigma\) 与 \(g\) 的配对是 \(E[gS]\)。给定墙、方向、选择集和未命中的中央值，它的条件均值为零。不同边的交叉在进一步固定其余场后由同色条件独立与零均值消失，得到
\[
 C=E\sum_{e\in c} S_e^2[(p_e^+)^{-1}+(p_e^-)^{-1}]/2,\qquad
 D(g)\ge |E[gS]|^2/C .
\]
特别 \(D(f)\ge[r_9-u(r_1-r_5)]^2/C\)。冻结报告使用 \(u,r_1,r_5,r_9\) 的共同区间顶点。成本下降只提高该得分的效率。没有把成本下降比例当作 \(D\) 的增长比例。

## 3. 原分母上的判定

下面是同一组区间的确定性推论。所有数值均保留投影分母，不把早阶下端移作目标态贡献。

| \(d=1,\ \kappa=1/4\) | \(4^3\) | \(6^3\) |
|---|---:|---:|
| 投影 \(u\) 上端 | .003255761 | .002505481 |
| \(N\) 上端 | \(5.185566\,10^{-5}\) | \(9.717688\,10^{-6}\) |
| \(\|Pz_2\|^2\) 上端 | \(3.349771\,10^{-5}\) | \(4.745903\,10^{-6}\) |
| \(\gamma_1 B_{\mathcal W}(Pz_2)-N/4\) 上端 | \(3.134465\,10^{-6}\) | 0 |
| \(2D(Pz_2)-N/4\) 上端 | \(1.296392\,10^{-5}\) | \(2.426797\,10^{-6}\) |
| \(2D(Pz_2)+\|(I-P^2)z_2\|^2-N/4\)，单位 \(10^{-6}\) | [−6.46484, 17.89235] | [0, 5.40578] |

在 \(6^3\) 若 \(N>0\)，最后一行除以 \(N\) 至少 .011757297142，完全来自时间平方。单独普通墙则比四分之一至少少 .015294695。\(4^3\) 的普通墙上端与旧值 .000163098727 来自不同观测事件。此处未并用两者。由独立的两步损失上界，完整场刷新单项从 \(4^3\) 的 \(d=7\)、\(6^3\) 的 \(d=4\) 起达不到四分之一。这只适用于当前固定格子，不能沿固定物理 \(h\) 直接外推。

## 4. 用相同观测检验可识别性

[162 态对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/physical-remainder-2026-12-03/research/physical-remainder-2026-12-03/math_tools/handoffs/2026-12-03/physical-remainder/blind.json) 取五个独立均匀坐标，大小为 \(3,3,3,3,2\)。转移为 \(\lambda I+(1-\lambda)\Pi\) 的乘积，五个 \(\lambda\) 为 .1、.76 或 .68、.03、.02、.01。前三态坐标的共同置换给出剪切双重态。令 \(e_i\) 为相应坐标的单位中心化方向，\(v=\sqrt{.99W_0}e_1+\sqrt{.01W_0}e_2\)。得分只读 \(e_1,e_3\)，用 \(r_1\) 固定第一项，用 \(.2402907280(C+\text{节省})\) 固定总平方。最后一个二态邻片坐标使刷新概率的倒数取 \(C/E[S^2]\pm1/25\)。两种墙分别释放 \(\{1,3,4\}\) 与 \(\{1,3,2\}\)，其余不动。两边每个条件乘积分量均满足 \(D\le I-P^2\)。

两边的转移、真空、源、投影波函数、所有时距源矩、得分与成本完全相同，只有未观测的释放坐标不同。17 个观测均在相应工作区间，按原链协方差回溯的 17 维 Hotelling 尾概率下界为 .486 和 .684。参数是见过数据后选择的。对照只检验这组矩能否决定刷新量，未拟合 Wilson 的条件核及几何。

| 对照 | 隐去慢坐标的 \(2D(f)/N\) | 释放慢坐标的 \(2D(f)/N\) | 时间平方除以 \(N\) | 同一真实损失除以 \(N\) |
|---|---:|---:|---:|---:|
| 小盒参数 | .00003616 | .465595 | .182002 | .667868 |
| 大盒参数 | .00005006 | .370715 | .293303 | .787513 |

下一次最有区分力的候选是双端重抽下的 \(D(P^3v)\) 或与 \(Pz_2\) 的交叉。对照中短波足以区分两种墙，Wilson 真数据中仍要联合约束短波与目标波在 \(I-P^2\) 下的夹角。当前缺口是固定物理步、同一指定真空、无界传播阶的相对下界，以及扩盒、去格距和通道覆盖。

## 5. 复算

解开公开 ZIP 后在根目录执行。需 Python、NumPy、SciPy、SymPy、C++17 和 Lean 4。默认短回放每盒四条链，完整回放用 replay-all。逐位复现依赖编译器和数值库环境。独立复算按二进制原数转有理数核对 302 项，最大差小于 \(7.2\,10^{-15}\)。复矩阵对照共 53760 个方向链接，最大钉差小于 \(1.6\,10^{-15}\)，最大整行差小于 \(6.1\,10^{-14}\)。Lean 文件只核对 20 条代数与有理端点，概率、谱定理与统计前提仍由正文说明。

~~~sh
sha256sum -c SHA256SUMS
python3 -B -m scalar.shear_physical_refresh fixture
python3 -B -m scalar.shear_physical_refresh report
python3 -B -m scalar.shear_refresh_audit
python3 -B -m scalar.shear_refresh_blind
python3 -B -m scalar.shear_remainder_envelope
python3 -B -m scalar.shear_mask_tube
python3 -B -m scalar.shear_time_remainder
python3 -B -m scalar.shear_two_arm_retention
python3 -B math_tools/handoffs/2026-12-03/masked-r0-response/pin_bounds.py certify
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/physical-remainder/Physical.lean
python3 -B -m scalar.shear_physical_refresh replay --jobs 8
python3 -B -m scalar.shear_physical_refresh replay-all --jobs 12
~~~

逐帧档 SHA256 为 2ce6887f5d2193b230b7daffc0579e9914b653dbc9667725fc2b74fb6ae78a11。已在当前环境用全部链号逐位回放。

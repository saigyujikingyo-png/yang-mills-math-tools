# 同源传播余项的联合检验与固定物理全片桥

**三条事前冻结的下界都跨零。** 一格的两项遗漏已在同一批 192 条独立外链联合结算。固定 \(h=4a\) 的两盒各有 48 条新链，三种非线性试词仍未检出同一 \(r_1\) 的正桥份额。两批共 24,576 个验收帧。下表数值统一乘 \(10^{-6}\)，按独立外链计标准误，区间向外舍入。

| 目标与格点 | 均值 | 标准误 | 冻结工作区间 | 冷起步、热起步均值 |
|---|---:|---:|---:|---:|
| \(h=a\)，\(4^3\times224\)，二阶合成下界 | 2.206057 | 1.742826 | [−1.839893, 6.252008] | 1.989293、2.422822 |
| \(h=4a\)，\(4^3\times288\)，\(r_1\) 的桥下界 | −.611536 | .270319 | [−1.237490, .014418] | −.726183、−.496889 |
| \(h=4a\)，\(6^3\times288\)，\(r_1\) 的桥下界 | −.190086 | .224998 | [−.711174, .331001] | −.019518、−.360655 |

在一格合成行中，时间投影均值为 \(+.607547\)，单侧下端 \(−.755104\)，外场得分均值为 \(−.126810\)，单侧下端 \(−.179633\)，单位同表。两项原本的平方都有结构下端零。场依赖成本是常率成本的 59.7525%，但验收响应从训练的 \(+.00224020\) 变为 \(−.00023478\pm.00021628\)。合成行同帧标准误由 \(21.9315\) 降至 \(1.74283\)，约为原来的 \(1/12.58\)。\(W_4\) 估计为 \(−5.52\pm23.10\)，保留其符号及与其他项的协方差。原始逐帧恒等式误差至多 \(3.61\,10^{-16}\)。

两盒 \(r_1\) 真范数平方的工作上端为 .000320513 和 .000308971，桥相对下端均为零。两倍响应均值为 \(−.388171\)、\(+.010510\)，得分平方成本为 \(.223365\)、\(.200596\)，单位同表。成本标准误分别约 .000234、.000172，主要不确定性来自传播响应。两条上端约束指定试向量，真实完整桥仍允许更大的份额。

## 直接接续的三个结果

1. **原定向矩形有一个可解析扣除的分量。** 三个循环方向配对再平均会保留一维交替表示。对冻结 \(J\) 本身，只替换时间试向量中的这一分量，合成下界就能增加 \((9/8)\bar A_2+(3/2)\bar A_3+\bar A_4/2\)，其中 \(\bar A_i=\langle\bar J,P^i\bar J\rangle\)，\(\bar J\) 是三个方向 \(J\) 的均值。三个系数和三项真值皆非负。现有验收档还需补三向交叉观测。[逐点反例、推导和四阶矩判据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/research/joint-omission-2026-12-03/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/PURITY_BRIDGE.md)
2. **完整双端桥有一条只需再控四阶矩的充分条件。** 在同盒原纯度工作事件上，对 \(6^3\) 任意非零中心化 \(f\) 包括 \(r_1\)，若 \(E[f(X_0)^2f(X_8)^2]/\|f\|^4\le7.81\) 或 \(E f^4/\|f\|^4\le43\)，则完整桥份额严格大于 \(1/4\)。\(4^3\) 上的一般态条件给 \(1/10\)，纯双重态上两盒另有较宽的 \(1/4\) 条件。所需真实四阶矩仍待测。另可用原切片词的平方配对与四个有符号响应替代未知四阶矩，见同稿式 (4)。
3. **扩词时可以预先约束代价。** 固定空间得分向两侧平移，七层最优组合要达到 \(1/4\)，中央层最优份额至少须为 6.376656%。改用可读整带的多项式，有限盒上可穷尽真实条件方差。按同色总次数结算，每单位梯度的成本上界与空间体积无关。邻层控制项还可保留响应并严格降低非零中央得分的成本。[平移极限与多尺度行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/research/joint-omission-2026-12-03/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/TIME_CAP.md) · [同色多项式、邻层控制与完备性](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/research/joint-omission-2026-12-03/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/LOCAL_COST.md)

## 固定输入与订正

原基线采用 7b62ed154d93aa3464bf8e84830f5ee7915dfac5 发布的确认档，SHA256 为 8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476。已逐字节核对本机版本与公开包。开发档 9106755e 的高度二矩形切向导数在 GCC 13.3 原生优化下未通过复核，旧端点撤下。固定 \(z_2\) 的 \(h=4a\) 普通整墙两盒原区间为 \([-.001141391,.000525507]\)、\([-.001460422,.000672391]\)，原 \(\kappa=.25\) 行均跨零。同期 \(r_0\) 的 Dirichlet 工作下端为 \(6.09881\,10^{-6}\)、\(5.29911\,10^{-6}\)。四个补矩维持 f2a62233 的来源，四分之一列的 \(e^{-18\beta V_{\rm box}}/4\) 和 \(x\) 色分别适用。[正式确认档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/z2-column-wall-2026-12-03) · [四个补矩](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2a6223398f5ac0e0e7c8f19bba80a4705204a29/research/microstep-same-source-2026-12-03/README.md)

同一 \(6^3\) 盒另有使用普通纯度与双重态的较新结算。仅对相应纯剪切态如 \(z_2\)，普通整墙给出的份额上端为 .234705304077，低于 .25。本文的 \(r_1\) 目标固定两个完整空间端片，且 \(J\) 的定向矩形可含一维交替表示。[额外纯度输入和明确适用范围](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/71e6c195e5b9b69e5241a0983438ddfb4f1ddecd/research/propagated-inner-arms-2026-12-03/scalar/shear_two_arm_retention.md)

本批使用各向同性 SU(2) Wilson 原作用，\(\beta=2.299188\)。\(P\) 为固定盒的真空归一一步转移。对三个循环取向分别配对，再平均。令 \(M\) 为 \(xz-yz\) 方向的磁面差，\(R\) 为沿共同 \(z\) 方向走两步的相应矩形差，\(E\) 为 \(0x-0y\) 电面差。均用半迹的空间平均乘 \(\sqrt{V_{\rm box}}\)。固定
\[
 F_t=E_t-E_{t+1}+(M_t-M_{t+2})/2,\quad
 v=E[F_0\mid X_0],\quad J=(M+R)/64,\quad W_i=\langle v,P^iv\rangle .
\]
键心电面反射带负号。两批都保留原始同帧对照。用原场作为各内臂链的第一个样本，在给定完整切片的不同时间带中独立更新，内部多次抽样仅用于条件平均。误差按独立外链计算。

## 同一格的两个遗漏项

记 \(U=(M,R)\)，\(j=(1,1)^\top/64\)，\(G_i=\langle U,P^iU^\top\rangle,\ B_i=\langle U,P^i v\rangle\)。本批一格行取 \(y=P(Pv-J)\)，有
\[
 \begin{split}
 D_2&=2j^\top(B_3-B_4)-j^\top(G_2-G_3)j-W_4/16,\\
 15W_4/16-W_5&=D_2+\tfrac12\langle y,(I-P^2)y\rangle
                         +\tfrac12\|(I-P)y\|^2.
 \end{split}
\]
令 \(H_i=W_{4+i}-2j^\top B_{3+i}+j^\top G_{2+i}j\)。直接读数逐帧核对 \(D_2+H_0-H_1=15W_4/16-W_5\)。\(H_2,W_5\) 所用的远腿只用于同帧核验及描述。用 \(\phi=P(t^\top U)\) 完成平方，第二项的下界为
\[
 L(t)=t^\top[B_3-B_4-(G_2-G_3)j]-t^\top G_2t/2 .
\]
旧 128 条链仅参与选择 \(t=(1/8,-5/128)\)。旧二阶独立验收区间为 \([-1.435535,8.406047]10^{-6}\)，沿用原预算。[同源旧批及遗漏投影](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/common-k2-2026-12-03)

对第一项，取共同方向上横向坐标和为偶的链接。给定整列墙，按相邻片空间四钉的强度独立选择要重抽的列，作用给出的半差平方为 \(\mathcal D(y)\le\langle y,(I-P^2)y\rangle\)。固定掩码后，再给定中央所选边以外的全部变量，条件方差期望只能下降。选中的中央边服从独立六钉热浴。仅保留每条边的单变量中心化分量，按选中概率下界 \(r_e\) 加权。[原作用整列定理与场权](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md)

对边 \(e\) 令 \(u\) 为单位四元数，\(g\) 是两正两负空间钉之和，\(H\) 为六钉之和，\(p=u\cdot g\)。得分
\[
 S_e=[3p+\beta(p\,u\cdot H-g\cdot H)]/\sqrt{V_{\rm box}}
\]
在该边的热浴下中心化。相同颜色内没有共面边，故 \(S_e\) 只读相应单边分量。由带权完成平方，
\[
 \mathcal D(y)/2\ge \lambda R_y-\lambda^2 C/2,\quad
 R_y=E[y\sum_e S_e],\quad C=E\sum_e S_e^2/r_e .
\]
在空间四钉强度除以 \(\beta\) 后的区间 \([0,2),[2,3),[3,4]\) 依次用 \(r_e=.2402907280,.3632769314,.4676306862\)。数值分档有向低档回退的保护。两个方向的倒率成本按反射平均。这里测的是单变量得分给出的下界，完整随机掩码的双终点半差平方仍可能更大。

写 \(\sum S_e=S^0+S^-+S^+\) 为本层、过去和未来力，真空反射给
\[
 R_y=\tfrac12E[(F_2-J_1)(S^0+2S^-)+(-F_{-4}-J_{-1})(S^0+2S^+)] .
\]
场权只出现在成本，避免把同一侧源与同侧随机权直接相乘。另用 16 条各 48 帧的训练批选择 \(\lambda=49/524288\)。总行按帧合成 \(D_2+L(t)+\lambda R_y-\lambda^2 C/2\)，保留跨项协方差与两种带符号混合成本。每条新外链 96 帧，宽四的四个错位各用 32 次内臂观测。联合工作事件给总行双侧 .025、两个分项各单侧 .005、同盒原 \(S_8<.43\) 的 .015 各计一次。每个主行原始项跨度至多八步，真空修正按各绝对系数乘 \(.43^{27}+.43^{28}\) 及相应幅度上界。总行的统计上端只针对冻结下界。[事前公开的一格方案](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/0e432b37d584fe85223a7144b49655a3cce1e32a/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field)

## 同一 \(r_1\) 的物理全片桥

取 \(h=4a,\ r_0=P^4v-J,\ r_1=P^4r_0\)。目标
\[
 \mathcal V_{4a}(r_1)=E\operatorname{Var}(r_1\mid X_{-4},X_4).
\]
本轮只在一个格距实现该物理步。给定两张完整空间端片，内部七层的每个单边 Haar 得分与端点函数正交。共同方向的两色全取。对前述 \(p\)，令 \(b\) 为四个无符号空间钉的平均，\(z=u\cdot b\)。对 \(A=1,z,2z^2-1\) 的三种试词 \(p A(z)\) 取原六钉负扩散生成元，球面负 Laplacian 的部分为
\[
 3p A+(5pz-2g\cdot b)A'-p(|b|^2-z^2)A'' .
\]
漂移项为 \(-\beta\nabla(pA)\cdot\nabla(u\cdot H)\)。对空间求和除以 \(\sqrt{V_{\rm box}}\)，得到三维得分 \(S_t\)。令 \(\Psi=\sum_{i=-3}^3 c_{|i|}^{\top} S_i\)。给定除中央作用边之外的场后进行分部积分，得
\[
 \mathcal V_{4a}(r_1)\ge 2E r_1\Psi-E\Psi^2,\qquad
 E r_1\Psi=c_0^\top E r_1 S_0 .
\]
成本中所有同层空间交叉项及相邻层项带符号保留。相隔至少两层的项由条件中心化消去。响应使用上式的两臂形式，换成 \(Y^+=F_8-J_4,\ Y^-=-F_{-10}-J_{-4}\)。同一波函数范数用 \(E Y^+Y^-\) 读取。宽十二的条件带只服务于估计这三个原真空读数。

每盒独立训练 12 条各 48 帧，使用七层的 12 个实系数。两盒经预设收缩舍入后，非中央层的九个系数都为零。验收保持这个选择。每盒 48 条新链各 64 帧，两个错位，每带 12 次内臂观测。每盒给定行双侧 .025、同波范数上端 .010、原纯度单侧 .015，名义联合覆盖 95%，两盒并用按并集界至少 90%。最大跨度 20，热修正系数用 \(.43^{33}+.43^{36}\)。所有工作区间依赖平衡、整链 Student 近似及数值余量。两批实验各按预先指定的事件解释。[事前公开的完整桥方案](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8c826534f127eb9eb50bd9cded74ea7093c4d90f/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field)

## 查验与复算

两个主程序在此主机上用 GCC 的保守浮点选项编译。重建旧十二列同帧与内臂读数的最大误差小于 \(9.7\,10^{-16}\)。独立复矩阵核对一格的七个附加读数，最大误差小于 \(5.0\,10^{-14}\)。两盒三生成元独立检查十六列，最大误差小于 \(2.14\,10^{-14}\)。独立实现用整数和有理数从存储的双精度帧重建权重、链均值、标准误平方和修正，分位点另用 Student 逆分布。重编译后从原种子重跑每组首尾各一链，六链共 448 帧逐位核对。

从发行根目录调用以下入口。需 Python、NumPy、SciPy、C++17 和 Lean 4 标准库。按原档验收只需 report、audit、controls 和 Lean，fixture 独立重编译。Joint.lean 的十七项为有理恒等式及符号核对，条件积分、算子界与概率解释使用上述数学证明。

~~~sh
python3 -B -m scalar.shear_joint_field fixture
python3 -B -m scalar.shear_joint_field train
python3 -B -m scalar.shear_joint_field report
python3 -B -m scalar.shear_joint_audit micro
python3 -B -m scalar.shear_r1_bridge fixture
python3 -B -m scalar.shear_r1_bridge train
python3 -B -m scalar.shear_r1_bridge report
python3 -B -m scalar.shear_joint_audit physical
python3 -B -m scalar.shear_bridge_time_cap controls
python3 -B -m scalar.shear_local_score_cost controls
python3 -B -m scalar.shear_bridge_neighbor fixture
python3 -B -m scalar.shear_bridge_purity controls
python3 -B -m scalar.shear_cyclic_gain
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/joint-field/Joint.lean
~~~

另从种子重建固定抽查的六条外链时，给第一条命令一个尚未使用的文件名。全量重新生成时，在单独副本中为两个验收档留出相应输出路径，运行两个主程序的 validation 入口。原档均保存在 math_tools/handoffs/2026-12-03/joint-field 下。

~~~sh
python3 -B -m scalar.shear_joint_audit rebuild --file cold-sample.npz
python3 -B -m scalar.shear_joint_audit replay --file cold-sample.npz
~~~

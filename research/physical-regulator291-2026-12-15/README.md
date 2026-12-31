# 第 291 轮　原盒、长线和整圈可抹掉多少同号信息

2026-12-30。普通周期四维 \(SU(2)\) Wilson 圆。正边取概率 Haar，每个正面权 \(e^{-\beta(1-\operatorname{ReTr}U_p/2)}\) 计一次。保留原时键、完整 Gauss 表、动量通量整数和全部计重、指定支撑相、换轴及物理层上升前件。先列有限物理前缀、位置、二进分母和余量，沿同一原史相容加细、扩外盒，最后升物理层。每个切口都取真实整步。

## 首要结果

[开盒 D1](math_tools/handoffs/2026-12-15/physical-regulator291/Log.md) 和 [长线 LP40](math_tools/handoffs/2026-12-15/physical-regulator291/Adaptive.md) 不需热谱前件。在同一原作用上分别给出整盒对远方的条件相对熵，和依实际回答自适应选择原段时的双向费用。[IQ2–11](math_tools/handoffs/2026-12-15/physical-regulator291/Dialog.md) 把这两种代价统一成逐组预算，允许看过前一张片的记录再决定向哪一张片提问。对一次完整询问，任意一对预定组的条件互信息变化不超过预算，绝对信息密度差有相应均值上端。只报联合摘要时该双向说法不成立。IQ50 在真实原圆上给出反例。

以下专用 [#277 A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 和 [#290 的同一峰列](math_tools/handoffs/2026-12-15/physical-relay290/README.md)。仍以标准空间 \((4,8,32)\) 上普通全尾 \(X_j J_j=O(1)\) 为前件，未证此输入。若固定紧形状窗中三维零动量趋零根计重无界，可沿任意晚的立方峰圆检验。空间周长归一，\(K\) 为首根校准全迹，
\[
 X=K(1)^2/K(2),\quad L=\log X\ge e^{5m},\quad
 c=\log[K(1)/K(2)]\sim1/m,\quad T\sim mL,\quad m\to\infty .
\]
参数和字母表均按 [SR4–10](math_tools/handoffs/2026-12-15/physical-relay290/Time.md)，细距 \(a=s/q,\ s\in[1/2,1)\)，\(q\) 足够大且固定为二幂，\(n=T/a\)。\(E\) 表示整圈没有一直保持一个保留号，\(P=\mu_T(\cdot\mid E)\)。在 \(P\) 下每个长度至少 \(l=12\) 的极大同号段只在起点报一次色，合成字 \(J\)，\(H_P(J)=L\mathcal H+o(L^2)\)。\(\mathcal H\) 是 SR10 的截断熵。沿 \(\mathcal H/L\to v\) 的任一子列，有 \(0\le v\le1\)。\(E\) 与其补集各占 \(1/2+o(1)\)。

**一份摘要同时服务多种时距。** 取任意摘要 \(D\)，条件为 \(I_P(J;D)\le CL^2+o(L^2)\)。每个时间格点取一张完整片 \(A_j\)，另一端 \(B_j\) 可有一张或两张片。各片只留四步、六步环亦成立。令 \(d=\log(v/C)\)，约定 \(C\ge v\) 取零，\(C=0<v\) 取无穷。则以 \(nL\) 归一后的最小平均条件互信息是
\[
 \boxed{\quad
 \frac1{nL}\sum_j I_P(A_j:B_j\mid D)
    \ \ge\ v\int_0^d\varphi(y)e^{-y}\,dy-o(1).
 \quad}                                                        \tag{IQ34}
\]

|目标 \(B_j\) 与 \(A_j\) 的时差|权 \(\varphi(y)\)|可抹掉的最大主项|
|---|---|---|
|固定 \(3/32\)|\(y\)|\(C(1+\log(v/C))\)|
|单侧 \(ra,\ car\to h>0\)|\((y-h)_+\)|\(f_h(C)\)|
|两侧 \(\pm ra\) 同时读|\(2(y-h)_+-(y-2h)_+\)|\(2f_h(C)-f_{2h}(C)\)|

表中 \(C\) 截到 \([0,v]\)，零预算按连续延拓，\(f_h(C)=b[1+\log(v/b)-h],\ b=\min(C,v e^{-h})\)。在 \(P\) 上只报 \((1-e^{-ca})\) 乘段长至少 \(d\) 的起点、长度与号值，三项同时达到最小值，摘要熵为 \(CL^2+o(L^2)\)。这是完整细弧色可读时的最优值。用截断或未截断真信息密度求**逐样本正亏损再平均**，同一张表仍精确。证明按 [IQ12–23](math_tools/handoffs/2026-12-15/physical-regulator291/Mask.md)、[IQ24–33](math_tools/handoffs/2026-12-15/physical-regulator291/Budget.md)、[IQ34–42](math_tools/handoffs/2026-12-15/physical-regulator291/Ordinary.md) 顺读。两道事后选择的四弧失败窗在 IQ36–37 用 Schur 归一，一次长补弧支付最后的 HS 范数。

**不用先筛选。** 每个预定 \(j\) 另留一张异时完整片，合为 \(R\)。在原圆 \(\mu_T\) 以 \(I_{\mu_T}(R;D)\) 或离散熵 \(H_{\mu_T}(D)\) 约束为 \((C/2+o(1))L^2\)，未筛选的最小值是 IQ34 右侧的一半。多报非空整号只付 \(O(L)\)。若要求 \(I_{\mu_T}(R;D)=o(L)\)，非空支那半也不能抹掉。IQ23 只用同一未筛选圆的真分数识别空号代价。满足 LP44 厚度、相容性和时间留白的协议，若抹掉空号支定比例分数，则总相邻同名重复期望至少 \(c_\delta L^2 A_2^{-2}\)。这排除了预算不足的相位读取方案。没有证明原 Wilson 上实际存在抹掉这些分数的低费读取。

**固定码本。** 若每份输出至多 \(CL^2+o(L^2)\) 个自然对数单位，令 \(V_L=-\log P(J)/L^2\)。上表最优亏损须用
\(E_P\int_0^\infty\min(C,V_L e^{-z})\,d\varphi(z)\)。
[逐样本 IQ43–49](math_tools/handoffs/2026-12-15/physical-regulator291/Fixed.md) 给出达到该界的最长前缀码。\(V_L\) 可换成同一峰圆短距环片分数的整圈平均。两个预算没有假定同价。IQ48 只给实测熵的替身，最优编码本身仍需原细弧色。

## 真实可查询数据和边界

* [Open](math_tools/handoffs/2026-12-15/physical-regulator291/Open.md)、[Verify](math_tools/handoffs/2026-12-15/physical-regulator291/Verify.md) 列出 [初始估计](math_tools/handoffs/2026-12-15/physical-regulator291/Regulator.md)、[树搬运](math_tools/handoffs/2026-12-15/physical-regulator291/Stretch.md)、[库仑投影](math_tools/handoffs/2026-12-15/physical-regulator291/Coulomb.md) 至 [对数修正](math_tools/handoffs/2026-12-15/physical-regulator291/Log.md) 的原盒证明。在真外部支撑距离 \(D_*\) 足够时，半边 \(b=o(\min(D_*,N_{\min},(\beta/\log(2\beta))^{1/4}))\) 的四维盒对该外部平均 KL 趋零。多个可适应选址的盒按 IQ10 计，不能按无条件费用乘本次使用盒数。
* [Tariff](math_tools/handoffs/2026-12-15/physical-regulator291/Tariff.md) 汇总 [Rods](math_tools/handoffs/2026-12-15/physical-regulator291/Rods.md)、[Color](math_tools/handoffs/2026-12-15/physical-regulator291/Color.md)、[Dense](math_tools/handoffs/2026-12-15/physical-regulator291/Dense.md)、[Lines](math_tools/handoffs/2026-12-15/physical-regulator291/Lines.md)、[Stacks](math_tools/handoffs/2026-12-15/physical-regulator291/Stacks.md)、[Cross](math_tools/handoffs/2026-12-15/physical-regulator291/Cross.md) 和 [Peak](math_tools/handoffs/2026-12-15/physical-regulator291/Peak.md)。允许整方向原边与实际相位，切分时要保留历史中相邻同名对。全相位互素原段的反解见 [Limits](math_tools/handoffs/2026-12-15/physical-regulator291/Limits.md)。
* [物理对照](math_tools/handoffs/2026-12-15/physical-regulator291/Limits.md) 和 [#277 限序](math_tools/handoffs/2026-12-15/physical-peakrelay277/REDTEAM.md)。第 117 轮 T5 单独未在这里提供小带宽。用 A277.14 的 \(o(1/T)\) 窗、短时真正核及同一颜色复合，不能换成仅同谱的矩阵。紧 \(U(1)\) 和三色 Maxwell 的方盒 \(x=Y\) 读数不代替固定 \(Y\) 后 \(x\to\infty\) 的 \(2\pi/x\) 纵模。D1 用纯 Wilson 单边力和基本表示的局部换元，未给物质作用的 Banks–Zaks 或热边界 \(\mathcal N=4\) 加入相同力界。保持固定非退化形状热表时，共形模型没有本文所需的发散峰列。固定 \(Z_c=1/T_c\) 伸其余方向的三维 Ising 型临界不在四边同比提取内。本轮没有排除这些模型自身的无隙行为，亦未推出 \(Y e_*\ge32\)、低温条件或正隙。

## 复算

在本目录执行

    OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean

脚本以 Python、NumPy、SciPy 和 Lean 4.32 为依赖。前七程序见 Open、Tariff 及 Verify。[交互与优化](math_tools/handoffs/2026-12-15/physical-regulator291/interactive.py) 检查 912 个带输入的真路径终点、3200 张旗表、23524 组绕回、491 份失败桥、32973 个有理分配顶点和 36 组几何和。[双切口](math_tools/handoffs/2026-12-15/physical-regulator291/bridges.py) 复核 20668 组位置、2110 组后选桥含 644 组零行、3700 份固定码本解码和 768 组实际总相关分解。固定与平均容量的两质量对照仅是标量压力测试。

[Audit.lean](math_tools/handoffs/2026-12-15/physical-regulator291/Audit.lean) 核对 52 条标量与有限和，包括单次 KL 振幅、四项交替、阈值截取和取等、重合计数和 Schur 的加权平方。没有把连续条件核、Wilson 极限或整套归约交给 Lean。所有复算为独立有限核查，不新增生产链。第 291 轮沿用 数学工具卡与来源跟踪 所述流程。外部追踪未发现需换入本轮证明的新增输入。

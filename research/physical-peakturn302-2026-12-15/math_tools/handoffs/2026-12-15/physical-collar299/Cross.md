# 半侧壁　两份实得半侧壁和短闭路的 Perron 补偿

2026-12-30。沿 [CF7](Transfer.md)、[CA1–10](Pairing.md)、[CF1–6](Rectangle.md) 和 [FX12](../physical-flux297/Collar.md)。本稿限于有限格恒等式和条件归约。

- P3–P9 给原测度上 Perron 根除以迹的平均上端。P5 用同一份实得场的两段相对权，P8 用普通热迹去掉远墙。
- [短闭路反查](Rare.md) 保留反射独立两半、严格正权和未给侧壁时的秩一核。全部真实信息趋零，Perron 补偿仍可在正概率上增长。
- [R1–6 单臂低秩检验](Rank.md) 避开 Perron 补偿，允许有符号试核。R2 只收一次真实绝对比的一阶矩归一。R6 只再收给中墙和远墙后的条件均值二阶矩。
- [G1–3 谱界](Spectrum.md) 把半侧壁并入端点，用实得合并边缘的一只 Gram 谱控制 CA4 亲和度损失。P10–13 则将中央墙补全，直接改成单侧条件信息检验。

没有从一般随机侧壁条件下的三对小信息单独推出联合小信息。固定不同臂的外部正定嵌入见 [反查末节](Rare.md)。

## 1　原测度直接给的平均上端

在 CF7 的短矩形中，给两张短侧壁在中央截墙上的公共边 \(c\)，其余分成负半 \(s\) 与反射后的正半 \(t\)。\(A\) 是中央内私墙，\(E=(F,D)\) 包含同一中央截墙的外余部 \(F\) 和 \(y=1/2\) 的完整远墙 \(D\)。全部边按支架去重，长时间绕满。先把 \(c\) 固定。取概率 Haar 底，记
\[
 H_s(a,e)=\int K_s(a,x)U_s(e,x)\,dx,\qquad
 H(a,e)=\int H_s(a,e)\,ds .                                      \tag{P1}
\]
\(K_s\) 是从中间到负端 \(x=B_-\) 的 CF7 真核，\(U_s\) 是该半圆内所余外部的真积分，含远墙。每面一次，两道反射墙各半磁权，端 \(x\) 的两半磁权分配同 CF7。纯侧壁项须保留，可吸入 \(U_s\)。给 \((c,A,E)\) 后，两半圆独立同律。尤其
\[
 W_{st}(x,y)=\int U_s(e,x)U_t(e,y)\,de,\qquad
 M_{st}=K_s W_{st}K_t^*=H_s H_t^*,\quad
 Z_{st}=\operatorname{Tr}M_{st}=\int H_sH_t .                       \tag{P2}
\]
\(W\) 在合并字母 \((s,x),(t,y)\) 上有非负 Gram 分解。通常固定不同的 \(s,t\) 后没有自伴性。普通圆给 \(c\) 后 \((s,t)\) 的密度是 \(Z_{st}/\|H\|_{\rm HS}^2\)，\((A,E)\) 的密度是 \(H^2/\|H\|_{\rm HS}^2\)，一份半侧壁的条件密度是 \(p_s(a,e)=H_s(a,e)/H(a,e)\)。

任取正函数 \(l_s(a),r_s(e)\)，按 \(s\) 归一成
\[
 q_s(a,e)=\frac{l_s(a)r_s(e)}{\int l_u(a)r_u(e)\,du} .
\]
可使用公共 \(c\)。以下光滑正核及试函数先取依格有上下正界，有限表相同。令 \(\rho_{st}=\lambda_{\rm PF}(M_{st})/Z_{st}\)，\(\chi^2(p\Vert q)=\int p^2/q-1\)。有
\[
 \boxed{\quad E_{s,t\mid c}\rho_{st}
 \le E_{A,E\mid c}\big[1+\chi^2(p_\cdot(A,E)\Vert q_\cdot(A,E))\big].\quad}       \tag{P3}
\]
记右端为 \(J(c)\)。于是 \(E[(\log\rho_{st})_+\mid c]\le\log(1+J(c))\)，\(\Pr(\log\rho_{st}>\log J(c)+v\mid c)\le e^{-v}\)。\(c\) 可最后按原律平均。截断时只需 \(\log J(c)=o_{\Pr}(b)\)，无需对所有 \(c\) 一致。若所有 \(H_s(a,e)=J_0(a,e)l_s(a)r_s(e)\)，则 \(\rho_{st}\le1\) 逐对成立，公共 \(J_0\) 可任意高秩。

**证明。** 设 \(R_s=p_s/q_s\)，则
\[
 X=H_s\sqrt{q_t/q_s},\qquad Y=H_t\sqrt{q_s/q_t}
\]
为逐点乘。因 \(q_t/q_s=(l_t/l_s)(r_t/r_s)\)，\(XY^*\) 与 \(M_{st}\) 仅差中央乘子相似变换。谱半径用两只算子范数再用 HS 范数上控，得
\[
 \rho_{st}\le\sqrt{V_{st}V_{ts}},\qquad
 V_{st}=E_{A,E\mid c,s,t}\frac{R_s(A,E)}{R_t(A,E)} .                \tag{P4}
\]
取算几平均，再按真 \((s,t)\) 平均。给 \((c,A,E)\) 后，\(E_t(1/R_t)=1\)，\(E_s R_s=\int p_s^2/q_s\)。这也解释为何只出现一份正向二阶矩。P4 两只 HS 范数可各自保留 \(\|X\|_{\rm op}/\|X\|_{\rm HS}\) 与 \(\|Y\|_{\rm op}/\|Y\|_{\rm HS}\) 的折扣。取 \(q=p\) 时两只 \(V\) 均为一。

## 2　只碰本臂任意一个整步子段

在每份单侧 \((c,s)\) 内预选正长整步子段 \(I_s\)，真实开核 \(K_{I_s}(u,v)\)，试函数 \(D_{I_s}=f_s(u)g_s(v)>0\)。记真样本上的
\[
 L_s=\log\frac{K_{I_s}(X_{\rm in},X_{\rm out})}{D_{I_s}(X_{\rm in},X_{\rm out})}.
\]
负半和正半按同一反射规则，彼此可选不同段。则
\[
 E_{s,t\mid c}\rho_{st}\le E_\mu[e^{L_s-L_t}\mid c]
 =E_{A,E\mid c}\big[E(e^{L_s}\mid A,E,c)E(e^{-L_s}\mid A,E,c)\big]. \tag{P5}
\]
这里无最坏密度比，无独立生成新全场。两只 \(L\) 取自**同一份普通圆**。给 \((A,E,c)\) 后取任意共同中心 \(m(A,E,c)\)，将 \(L_s,L_t\) 同减 \(m\) 不变。P5 可按正负二阶指数矩再用 Cauchy，上端为 \(\sqrt{E e^{2(L_s-m)} E e^{-2(L_s-m)}}\)。

**证明。** 在 \(H_s\) 中以 \(D_{I_s}\) 代替本段真核。由 [CF20](Transfer.md) 同一条件桥，所得 \(G_s=H_s E(e^{-L_s}\mid A,E,c,s)\)。切断的秩一核使 \(G_s(a,e)=l_s(a)r_s(e)\)，段端若在中墙或私端，空段取恒等。P4 中 \(R_s/R_t=(H_s/G_s)/(H_t/G_t)\)。给两反射墙和两记录后，\(H_s/G_s\le E(e^{L_s}\mid A,E,c,s)\)，反向项精确。用两半独立及反射即得 P5。只要所选段和函数可测，段数无并集费用。点态秩一上界亦可直接用正核单调性，若 \(G_s\ge H_s\) 则 \(\rho_{st}\le E(G_s/H_s\mid c,s,t)\)，此时一边就够。

**保留长尾时的另一读法。** 即使不采用 P1，给任意两臂和正外部，在两端联合字母 \((x,y)\) 上取因子 \(K_s(a,x)\sqrt{W_{st}(x,y)}\) 与 \(K_t(a,y)\sqrt{W_{st}(x,y)}\)。按 \(\sqrt{D_t(a,y)/D_s(a,x)}\) 和倒数相反缩放，P4 同样给
\[
 \rho_{st}\le\sqrt{E(e^{L_s-L_t}\mid c,s,t)E(e^{L_t-L_s}\mid c,s,t)} .   \tag{P6}
\]
此处先取整臂 \(D_s,D_t\)，也可用刚才的条件桥换成子段。按两侧壁条件保留两项乘积允许消掉任意只依赖 \((c,s,t)\) 的常数。P5 用真实平均，不允许把 P6 两期望改为无外部的臂律。

## 3　去掉完整远墙的费用

令 \(g=1/2-r>0\)，\(R_d\) 为沿 \(y\) 的普通真转移，\(d_g(u)=\sqrt{R_g(u,u)}\)。记整中央墙 \(U=(c,A,F)\)。令 \(J_s(U;u)\) 为给本侧短壁的长 \(r\) 整截面开积分，\(u\) 是该端整截面。\(s\) 含端点公共边时，\(u\) 只再积分未给部分，下面 \(\int ds\int du\) 每边恰一次。于是真核及其上端为
\[
 H_s(A,F,D)=\int J_s(U;u)R_g(u,D)du
 \le d_g(D)\widehat H_s(A,F),\qquad
 \widehat H_s=\int J_s(U;u)d_g(u)du .                              \tag{P7}
\]
只用原真转移正半定。\(\int\widehat H_s ds=(R_r d_g)(U)\)。令 \(\widehat M_{st}=\widehat H_s\widehat H_t^*\) 在 \(F\) 上收缩，\(\widehat Z_{st}=\operatorname{Tr}\widehat M_{st}\)。\(\widehat\mu\) 取 \((c,s,t)\) 密度正比于 \(\widehat Z_{st}\)，给整中央墙后两边按 \(\widehat H_s/(R_r d_g)\) 独立抽。记 \(\widehat J(c)\) 为 P3 对该律的同一上端。由正核单调性，
\[
 \lambda_{\rm PF}(M_{st})\le(\operatorname{Tr}R_g)\lambda_{\rm PF}(\widehat M_{st}),\quad
 E_\mu\frac{\rho_{st}}{\widehat J(c)}
 \le \frac{\operatorname{Tr}R_g\,\|R_r d_g\|^2}{\operatorname{Tr}R_1}
 \le e^{C(g)},\quad
 C(g)=\log\frac{\|R_1\|^{2r}(\operatorname{Tr}R_g)^2}{\operatorname{Tr}R_1}.       \tag{P8}
\]
中间一步先用 \(Z_{st}\) 消去原分母，再对 \(\widehat\mu\) 用 P3。末步用 \(\|R_r\|=\|R_1\|^r\)。两份 \(\operatorname{Tr}R_g\) 仅一份来自远墙积分，另一份来自 \(\|d_g\|^2\)。故
\[
 \Pr_\mu\{\log\rho_{st}>C(g)+\log\widehat J(c)+v\}\le e^{-v},\qquad
 E_\mu[\log\rho_{st}]_0^b\le C(g)+E_\mu\min(b,\log\widehat J(c))+1 .  \tag{P9}
\]
保留原 \(c\) 边缘。\(\widehat\mu\) 的半段重权是指定的 \(d_g\)，没有直接套用原端点边缘。这一步已把远墙影响限定为普通圆留缝费用，局部 \(\widehat J(c)\) 仍待估计。特别，\(d_g(u)\) 在给端点公共边后也可能耦合内外两组，不能当成秩一。

## 4　直接省去一臂的同史上端

令 \(Z=(c,s,t)\)，负端 \(B\)，正端 \(C\)。记 \(S=(A,F,D)\)，\(U_0=(A,F)\)。用无条件记号书写条件密度，已给的 \(c\) 总是显式列出。两半给 \((S,c)\) 后独立，故逐样本有
\[
\begin{aligned}
 i(A:BC\mid Z)={}&i(A:C\mid Z)+i(U_0:B\mid c,s)+i(D:B\mid U_0,c,s)\\
 &-i(B:t,C\mid c,s)-i(F,D:B\mid A,C,Z).                         \tag{P10}
\end{aligned}
\]
先在 \(i(S:B\mid c,s)\) 中给对侧 \((t,C)\)，再分出 \(A\) 即得。反射后一项一项交换两端。按两端展开也有
\[
\begin{aligned}
 i(A:BC\mid Z)={}&i(S:B\mid c,s)+i(S:C\mid c,t)\\
 &-i(B:t\mid c,s)-i(C:s\mid c,t)-i(B:C\mid Z)-i(F,D:BC\mid A,Z). \tag{P11}
\end{aligned}
\]
其中 \(i(F,D:BC\mid A,Z)\) 必须以中央内墙 \(A\) 为已给条件。远墙项满足
\[
 I(D:B\mid U_0,c,s)\le I(D:B,U_0,c,s)\le C(g).
\]
第二步可把 \([-r,r]\) 的整带与远墙作 [FX12](../physical-flux297/Collar.md)，余缝两根均为 \(g\)。于是
\[
 I(A:BC\mid Z)\le I(A:C\mid Z)+I(U_0:B\mid c,s)+C(g),\qquad
 I(A:BC\mid Z)\le2I(U_0:B\mid c,s)+2C(g).                           \tag{P12}
\]
单侧只给 \(c,s\)，中墙须保留外余部 \(F\)。若用 [CF1–4](Rectangle.md) 的截断交换均值 \(\mathcal S\)，有
\[
 \mathcal S(A:BC\mid Z)\le 2\mathcal S(U_0:B\mid c,s)+2 C(g)+12.    \tag{P13}
\]
确实 P11 四个舍项的负部各至多一。每份远墙项的正部均值至多 \(C(g)+1\)，由该条件 KL 及密度负部上界。每份保留项用 [SR14 后](../physical-relay290/Grid.md) 的联合重抽界再加三，总计十二。P10 同理给一份双壁条件单端和一份半侧壁条件单端，各一次，余量 \(C(g)+9\)。

**边界。** P3、P5、P8 控制的是短回路的 Perron 补偿。P12–13 独立控制联合费用。固定正几何下，按 [#299 原史、限序和输入](RectangleMain.md) 的四维各向同性基本表示纯 \(SU(2)\) Wilson、同一裸史、指定相、普通全尾 S1、完整 Gauss 迹、动量通量整数及全重数、共同四体积减法、真换轴和平移与原格正核，\(C(g)=O(T+L)=o(b)\)，\(b=L^2,\ T\sim mL,\ L\ge e^{5m}\)。先固定有限物理前缀、位置和分母，在各原外盒走相容整步细限，同提取扩外盒后增物理层。未验证 \(\log J(c),\log\widehat J(c)\) 或 P13 单侧试验在该史上的小量，亦未证明生产 S1、单尺度 32 或指定相质量隙。


## 5　复算

本目录运行 `python3 -IB cross.py`，只用 Python 标准库，不写文件。[脚本](cross.py) 检查同一个有限正表。

1. 用两只二阶正定转移的张量积作整步，十六步一圈。两侧各有四种记录，分解因子可不自伴，合并后恢复普通正转移。共 1,024 个正原子、16 对有序侧壁。整数及有理数核验 P1–P5 的分母、二阶式、两阶 Perron 根不等式，P7–P8 的远墙上端，逐原子的 P10–11，以及 R4 的整臂有符号秩一等式和 R5 的两种平均。
2. 打印 Perron 根和熵的小数只作读数。G1–2 的双边缩放和二阶谱计算使用浮点，缩放边缘残差门槛 `1e-13`，信息恒等式门槛 `1e-12`。R2、R6 检查未截断 KL 版。没有用有限试验代替任意秩证明。
3. [短闭路表](Rare.md) 穷举每个四位块的 32 组约束，偶数参数从 2 到 64 复算有理数上端。没有构造指数大的全表，也没有抽样测量 Wilson 期望。

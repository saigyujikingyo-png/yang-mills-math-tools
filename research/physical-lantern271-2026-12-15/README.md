# 第 271 轮　斜镜检验与短时约束的代价

2026-12-29，式号 LNR。 [交面与分散行](math_tools/handoffs/2026-12-15/physical-lantern271/Point.md) · [型域](math_tools/handoffs/2026-12-15/physical-lantern271/Capacity.md) · [复算](math_tools/handoffs/2026-12-15/physical-lantern271/check.py) · [标量核](math_tools/handoffs/2026-12-15/physical-lantern271/Audit.lean) · [输入范围](math_tools/handoffs/2026-12-15/physical-lantern271/INPUT.md)

固定一条横首参考。把横段缩到一点，每次只抽固定张数的原行，能选出一些热分量。若允许在小框中任选有限多张行，连张数也没有上限，能通过的分量还要额外满足一条**单方向有限能量条件**。本文证明这条条件也充分。判断某个横分量能否承受任意多行，只需在同一只分量中找一个支在指定单行事件上的非零有限能量向量。为此先要消掉一种可能的歧义，即换轴时是否容许同时置换不同的分量。

## 1　输入和次序

沿 [MQR §1](math_tools/handoffs/2026-12-15/physical-marquetry270/README.md) 的同一四维各向同性基本表示 \(SU(2)\) Wilson 圆。每根正键用概率 Haar，每张正面用 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)，时间键真积分，普通 Gauss 迹包含所有动量、中心扇区及重数。沿原提取和指定相，单位 \(2^j u_0\)。在标准空间 \(4,8,32\) 用普通全尾 S1 有界支，即单位热概率 \(p\) 满足 \(X=(\sum p_i^2)^{-1}=O(1)\) 和 \(X\sum p_i(Xp_i-1)^2=O(1)\)。采用 [GLR](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的正峰 DAP10 及横首列 BU28。固定横首参考 \(i\)，不预设单底泄漏。每批有限菜单、布局和相容整步先定，沿共同晚外盒各取充分细格，再升物理层取共同保尾星限。其余缩框、稠密时间和张数极限均在之后。

物理四边为 \((t,x,y,z)=(4,T,8,32)\)。按 [LPT1–10](math_tools/handoffs/2026-12-15/physical-lantern271/Point.md)，沿 \(x\) 的归首热步 \(B_b=e^{-bH}\) 在 \(\mathcal H_4\)，分母 \(Z_T^x=\operatorname{Tr} B_T\)，热理想为 \(H_j\)，单位首列为 \(\xi_j\)，能量 \(a_j\)，投影 \(\Pi_j\)。沿 \(t\) 的归首热步 \(T_s=e^{-sH_T}\) 在 \(\mathcal H_T\)，分母 \(K_T=\operatorname{Tr} T_4\)。\(T=4\) 时依原格同向换轴识别两份空间。横段 \(I_b(y)\) 全宽 \(b\)，中心坐标 \(y\) 在本节以下亦作横向位置用，旁向两轴仍始终完整。\(E_b(y)\) 为该段内所有严格内置的单行乘子取指定值 \(q_i\) 的共同本征投影。\(Q_{i,b}\) 在相异时刻按行独立。横开核 \(V_G\) 内读完整联合行词 \(G\)。核间的序指对非负输入输出比较，型域限制的约定见 [ALV](math_tools/handoffs/2026-12-15/physical-alcove269/README.md)。

## 2　斜镜不许换标签

给定一列 \(0\le W_n\le1\) 的原格小框读数，两个活动边长趋零，旁轴完整，框内可用时间键。这里只换坐标和键的定向，**所有函数和参数保持原值**。沿同一提取把两轴弱热极限分别写为 \(M(W),N_T(W)\)。按 LPT7，它们分别在每只热理想上为标量。对有符号差也如此。记 \(\sigma\) 交换 \(t,x\)，有
\[
   N_T(W)=N_T(\sigma W),\qquad M(W)=M(\sigma W),\qquad
   M(W)=N_4(W).                                                    \tag{LNR1}
\]
最后的识别按同一实际步列。等式在每个共同聚点成立。它不主张两份小框的原格读数在二范趋同。

**切缝。** 只需另选一只辅助横周长 \(T_*=2\ell\)，\(\ell\) 用 \(128\) 的整倍步，\(d=\ell/2,\ a=d/4\)。在 \(u=t+x,\ v=x-t\) 中取斜带 \(0<u<d\)，切向周长 \(2\ell\)。把原框内置在 \((t,x)=(0,a)\) 附近，需要时在外侧补足空步，令
\[
 r_c(t,x)=(c-x,c-t),\quad D=W-r_aW,\qquad
 r_dD=-\tau_{(d-a,d-a)}D .                                       \tag{LNR2}
\]
这是实格恒等式，中心锚点在格上。两镜像均在可用带内。每个 \(tx\) 切面按 [RFL8–11](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 用真实两半路高斯分解。把带内放 \(D\) 的开核与其镜像相乘取迹，所得平方非负。双带真实周期为
\[
          (d,d),(-\ell,\ell)\ \sim\ (d,d),(0,2\ell).
                                                                    \tag{LNR3}
\]
故沿 \(t\) 读，两个插入间的空程趋 \(d-a,a\)，末尾有平移 \(X_{\pm d}\)，不得换成无移迹。两段距离均为正，插入有界，截热尾后取共同弱极限。共同体积和归首因子只乘正数。横移不置换理想，故用 \(D_l\) 表示 \(N_{T_*}(D)\) 在理想 \(l\) 上的标量，有
\[
     0\ \le\ -\sum_l D_l^2 w_l,\qquad
     w_l=\operatorname{Tr}_{l}(X_{\pm d} T_d)>0 .                 \tag{LNR4}
\]

**逐分量正号。** 写 \(w_l=\langle T_{d/2}|_l,X_{\pm d}T_{d/2}|_l\rangle_{\rm HS}\)。每一非零理想上半程核几乎处处严格正，见 [JRT3 前](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md)。平移是该理想的序同构，保持非负锥与准内点。对几乎每一列，原列与移后列的内积严格正。各项绝对值又受未移迹控制。这一步即使简并热层上的平移迹本身有负号也成立。LNR4 给 \(N_{T_*}(D)=0\)。由 LPT8 二次矩，先有 \(M(D)=0\)，再有任意 \(N_T(D)=0\)，所以不需要 \(T\) 的实际步数满足辅助整除。普通两次镜像由 LPT2–3 前的伴随论证消去，得到纯换轴不变。最后 \(M(W)=N_4(\sigma W)\) 是原作用和同向坐标识别。证毕。

**两套单点读数。** 第一套在普通时间取 \(E_T^0=\sup_{b\downarrow0}E_b\)。由 LPT10 和 LNR1
\[
                           \Lambda_i=E_4^0 .                       \tag{LNR5}
\]
不同参考若在某正宽内所有单行取值相同，则同点的极限投影相同。若每个正宽都有一只读数不同，则各宽的两套共同本征投影彼此正交，嵌套后极限仍正交。两个横首列通过同一单点标记，当且仅当它们在某个正宽有完全相同的行律。这里用到 LPT10 中每个参考都选中自身。

## 3　短时间窗内可以任意加密

第二套读数先取有限能量。记
\[
 \begin{split}
 \mathcal V_b(y)&=\operatorname{Dom}\sqrt{H_T}\cap
                         \operatorname{ran} E_b(y),\\
 P_b(y)&=\operatorname{proj}\overline{\mathcal V_b(y)}^{\,2},\qquad
 P_T^0(y)=\sup_{b\downarrow0}P_b(y),\\
 S_b(h)&=e^{-hH_T[\mathcal V_b(y)]}P_b(y).
 \end{split}                                                       \tag{LNR6}
\]
上标 \(2\) 为 Hilbert 闭包。此处 \(P_b\) 与前轮的单底信息投影无关。用闭型限制，空域给零。省去 \(y\) 时中心固定。由正热步夹共同本征的支集投影，任意 \(h>0\)，
\[
        S_b(h)=\operatorname*{s-lim}_{n\to\infty}
                  (E_b T_{h/n} E_b)^n,\quad 0\le S_b(h)\le T_h,
        \qquad S_b(h)\longrightarrow P_b\quad(h\downarrow0).
                                                                    \tag{LNR7}
\]
这里的乘积公式也可直接在 \(\operatorname{ran}E_b\) 上对
\(E_b(1-T_v)E_b/v\) 用单增型极限，所得极限型恰为 LNR6。标量上 \((1-x/n)^n\) 在 \(0\le x\le n\) 一致逼近 \(e^{-x}\)。逐格限制也给出核序，并说明 \(P_b\) 是支集投影。无须 \(E_b\) 的像空间本身有稠密的有限能量向量。

对固定 \(b,h\)，取 LPT12 的有限簇，中心按 LNR7 取样，再送 \(h\downarrow0\) 和 \(b\downarrow0\)。每次有限逼近可把各簇布在互异原行，参考 \(Q_{i,b}\) 下总通过率趋一。对任意给定有限批热表取共同对角线。所得小框在普通时间实现 \(P_T^0\)，故 LPT7–8 和 LNR1 同时给
\[
  P_T^0(y)=P_T^0=\sum_{l\in\mathcal C_T}\Pi_l^T\le E_T^0,\qquad
  P_4^0=\sum_{j\in\mathcal C_4}\Pi_j,\qquad
  p(T):=\frac{\operatorname{Tr}P_T^0T_4}{K_T}
       =\frac{\operatorname{Tr}P_4^0 B_T}{Z_T^x}.
                                                                    \tag{LNR8}
\]
两边均与各自的 \(R\) 对易，因每只原行词留开隙，行簇及热极限保持对易。参考 \(i\) 通过。以下 \(P^0\) 的宽度极限只依赖行律的上述局部等价类。每套读数各自给出标签，尚未把两套等同。

对横理想 \(j\)，定义
\[
 c_j(b,h)=\inf_{G}
      \frac{e^{a_j b}\langle\xi_j,V_G\xi_j\rangle}{Q_{i,b}(G)} .
                                                                    \tag{LNR9}
\]
沿用 LPT20 的全部条件，时刻在高 \(0<h<4\) 的开窗内，允许**任意有限张数**。热首列对平移不变，故位置不计。缩小任一边只会提高此数，横向补空程的首能因子精确相消。恒一词给上端一。结论是
\[
\boxed{\begin{aligned}
  c_j(b,h)>0\text{ 对某对正宽高成立}
   &\ \Longleftrightarrow\ 
       H_j\cap\mathcal V_b\ne\{0\}\text{ 对某 } b>0
                           \quad(\mathcal H_T=\mathcal H_4)\\
   &\ \Longleftrightarrow\ j\in\mathcal C_4
      \ \Longleftrightarrow\
                \lim_{\max(b,h)\downarrow0}c_j(b,h)=1 .
\end{aligned}}                                                     \tag{LNR10}
\]
条件中横向位置任取。允许 \(b\) 在各存在式间缩短。等价的中间一步用到理想投影同时约化热步和所有行乘子。以下给出定量证明。

**必要。** 若 \(j\notin\mathcal C_4\)，把实现 LNR8 的小框直接放进任意一只正框内，保持全套参数，给首列只补空程。分子趋零且参考分母趋一。故每个 \(c_j(b,h)\) 都为零。

**充分。** 令 \(S\) 为该窗内任意非空有限时间集。在横补段和时间补段的交部另放一份 LNR8 的小框。两向正隙分别压热尾，再按 LPT12 过限。给定 \(0<b<T\)，有
\[
 \frac{\operatorname{Tr}(P_4^0 D_b[S] B_{T-b})}{Z_T^x}
  =\frac{\operatorname{Tr}(P_T^0\prod_{s\in S}E_b T_{d_s})}{K_T}
  \ \ge\ \frac{\operatorname{Tr}(S_b(h)T_{4-h})}{K_T}.
                                                                    \tag{LNR11}
\]
细化可使右式的筛选更严。具体地，先补两端，再对被 \(S\) 分出的每一段各作 LNR7。正补程保迹收敛，限制热步按半群相乘。\(P_T^0\) 在此步消去，因为其像含 \(\mathcal V_b\)，且约化热步。定义
\[
   d_T(b,h)=p(T)-\frac{\operatorname{Tr}(S_b(h)T_{4-h})}{K_T}
   \ \ge 0,\qquad \lim_{\max(b,h)\downarrow0} d_T(b,h)=0 .
                                                                    \tag{LNR12}
\]
对固定较宽的 \(b_0\) 用核序比较 \(S_{b_0}(h)\le S_b(h)\)。先送 \(h\) 到零，所得下端为 \(\operatorname{Tr}(P_{b_0}T_4)/K_T\)，再送 \(b_0\) 到零。这里允许框的两边以任意相对速度趋零。

沿用 LPT19 的 \(\omega\)，任取 \(b<\ell<T\)，对 \(j\in\mathcal C_4\) 用差核 \(P_4^0(B_b-D_b[S])\)，开核保各理想，LNR11–12 和 LPT14 给
\[
           c_j(b,h)\ \ge\ 1-\omega_{j,T,\ell}(d_T(b,h)).
                                                                    \tag{LNR13}
\]
右式不依赖 \(S\) 的基数，也没有除以罕见事件的概率。这里用 \(P_4^0\) 先选分量很重要，未选中的分量不需要承担同样的代价。

## 4　还差哪一次限序

[型域 LNC1–13](math_tools/handoffs/2026-12-15/physical-lantern271/Capacity.md) 把一段正时间窗的加密极限 \(L_U\) 证明为真正支集投影，并把相接窗化为投影相乘。在全部正热列上有
\[
        J=L_{\rm circ}\le L_U\le P_4^0\le E_4^0=\Lambda_i .
                                                                    \tag{LNR14}
\]
\(J\) 为 MQR3 局部热步的零时投影。第一套短框标签 \(E_4^0\) 解决固定张数的联合检验，第二套 \(P_4^0\) 解决短时间窗内任意有限张数。欲从短窗推到整圈，LNC10 第一式给出一条等价检验，只要存在趋零窗长上差额除以窗长有界，就能同时消掉前三项间的差距。仅想排除同一热理想上一部分通过 \(J\)、另一部分失败时，可改用 LNC10 第二式。后者只检查一对位置。一个正宽开段与其局部细分间还留着 [MQR15](math_tools/handoffs/2026-12-15/physical-marquetry270/README.md) 的接缝。

这里没有获得真实有界斜率，没有从正热提取推出原史正峰，也没有排除全部活动分量。斜镜比较只需本来就有的正核结构，独立于非阿贝尔强度，不能据此分离紧致 \(U(1)\)、三色 Maxwell 或共形热谱。固定有限两边的迹与沿固定横宽送纵长无穷的谱不可互换，未把解禁闭临界盒当成已排除情形。三座 Lean 底座均未动。

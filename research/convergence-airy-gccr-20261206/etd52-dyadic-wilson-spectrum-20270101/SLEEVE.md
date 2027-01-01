# SL · 真 Wilson 条件管、对径记录与低能全重数

**PROVED-DRAFT / CONDITIONAL。** 证明有限格的夹逼。在一组明示的裸耦合范围内，能从两张对径片分别隐藏正密度的键，误差趋零。代价是保留周围一段历史。剩余记录的总关联、物理尺度的热迹上界均 OPEN。

## SL1 · 记号和结论

普通四维周期 SU(2) Wilson 场，概率 Haar，空间各边至少 4，空间点数 V。把有完整 Gauss 投影的对称传递除以首根得到 T，非零谱为 $e^{-E_i}$，包括单根 1。设
$$
 Z_m=\operatorname{Tr}T^m,\quad F(m)=\log Z_m,\quad \mathcal D(j)=2F(j)-F(2j),\quad N_j(r)=\#\{i:jE_i\le r\}.
$$
把空间键集合 I 分成簇 $I_c$，不同簇之间不共空间面，$q_c=|I_c|$。取 $j=2b$，以 0、b 为中心各取半宽 t 的时间带，$1\le t<j/4$，$g=b-2t$。以各带中心为原点，记录 A、B 含各自从 $-t$ 到 t 的全部场，**隐藏闭区间 $[-t,t]$ 内所有 I 空间键**，保留带内全部时间键。还可删去除中心片以外所有不参与开区间内隐藏键条件律的记录。本页始终至少保留中心片的非 I 键。

在普通 j 圆上，以 $\operatorname{aff}(p,q)=\int\sqrt{pq}$，定义
$$
 H_t=\operatorname{aff}(P_{AB},P_A\otimes P_B),\quad L_t=-\log H_t,\quad
 \eta_c(t)=4\beta q_c\tanh(\beta q_c)^{t-1},\quad \delta_t=2\sum_c\eta_c(t).
$$
则有
$$
 \boxed{F(j)\le 2L_t+2\delta_t,\qquad L_t\le 2F(j)+4F(j-4t).}\tag{SL1}
$$
特别地
$$
 N_j(r)\le e^{r+2\delta_t}H_t^{-2},\qquad \mathcal D(j)\le 4L_t+4\delta_t.
$$
计数含全部简并度。若 $\delta_t=O(1)$，$H_t$ 一致离零足以控制热迹。若对稍短周长也有热迹界，它就是必要的。常数不足以保留 $1/8$ 逐档缩放。SL3 的误差本身可以逐档求和。

## SL2 · 从局域性到逐场乘性误差

先补回端片 I 键并条件于两带外部场。各管内部的积分彼此独立，只依赖本带记录与端值。时间键给定后，每步核和内部片磁权分别为
$$
 K_s(x,y)=\exp\left[\beta\sum_{e\in I_c}x_e\cdot R_{s,e} y_e\right],\quad
 W_s(x)>0,\qquad x,y\in (S^3)^{q_c}.
$$
左右 SU(2) 乘法给实正交 $R_{s,e}$。磁权可含管内任意空间相互作用。不线性化，也不要求带外场小。使用 $\exp[-\beta(1-f)]$ 时省去的常数不影响条件律。

写 $d(u,v)=\operatorname{osc}\log(u/v)$。端点两取值给第一步传到内部的两个正函数，距离至多 $4\beta q_c$。后续每乘同一正磁权距离不变，每作一次 K 积分距离至多缩为原来的 $\tanh(\beta q_c)$ 倍。证明如下。令 $h=\log(u/v)$，沿 $v e^{s h}$，$0\le s\le1$ 插值。输出对数在两点的导数之差为 h 对两种条件概率的均值差。两概率密度比的最大最小之比至多 $R=\exp(4\beta q_c)$，因为核的四点交叉比满足此界。若密度比落在 $[a,b]$，期望为 1，凸弦给总变差至多 $(1-a)(b-1)/(b-a)$，在 $b/a\le R$ 下至多 $(\sqrt R-1)/(\sqrt R+1)$。相等端点情形按连续延拓。乘 $\operatorname{osc}h$ 并积分得证。转置核同理。这就是正核的射影收缩，本页直接给出常数。

两端各付一个 $\eta_c(t)$，相乘时振幅相加。两个归一化后密度的比跨过 1。于是把两端片的 I 键各固定为某组参照值，中心条件律的对数密度之差绝对值至多 $\delta_t$。给定记录 A、B，分别用本带记录和参照端点，独立模拟两中心片的 I 键。中心共同律 $\widetilde P$ 与真实对径律 $P$ 有
$$
 e^{-2\delta_t}\widetilde P\le P\le e^{2\delta_t}\widetilde P .
$$
这是在每组实际端值上先比较，再积分。无须假定两带实际端点独立。若记录中额外保留端值，可直接使用实际端点，$\delta_t$ 可取零。

设 Q 为 $P_A\otimes P_B$ 经两次独立模拟产生的中心乘积律。由 Cauchy，亲和在共同随机映射下不减，故 $\operatorname{aff}(P,Q)\ge e^{-\delta_t}H_t$。另一方面，真实中心边缘密度的平方根核为 $T^b/\sqrt{Z_j}$，见 [TH1](../etd49-seam-response-20270101/THERM.md)。与任何乘积律的亲和至多为其算子范数 $1/\sqrt{Z_j}$。这证明 SL1 左界。无需读出首根波函数。

若误差可取为依赖记录的 $d(A),d(B)$，在**带有记录的联合空间上**比较，再投影至中心即可得
$$
 e^{-F(j)/2}\ge \int e^{-(d(A)+d(B))/2}\sqrt{dP_{AB}\,d(P_A\otimes P_B)}.
$$
这里 d 须对任意端值成立，不能有隐藏变量依赖。

## SL3 · 在哪些档上能去掉端点

对 $q_c\le q$，用 $\tanh x\le\exp(-2e^{-2x})$ 得
$$
 \delta_t\le 24\beta V\exp[-2(t-1)e^{-2\beta q}].
$$
固定 $u>0$，可取 $t=1+\lceil e^{2\beta q}[u+\log(1+24\beta V)]/2\rceil$，即得 $\delta_t\le e^{-u}$。例如 V 与 $n^3$ 同阶，若 $2\beta q\le (1-\epsilon)\log n$，选 $u=p\log n$ 给 $t=O(n^{1-\epsilon}\log n)=o(n)$。该条件限制裸耦合前因子，**不能由 $\beta\asymp\log n$ 自动推出**。可在每个 $4t<j\le Cn$ 的加倍档用同一 t，故 $\sum_j(j^3/V)\delta_t=O(n^{-p})$。不包括 $j\le4t$，更未控制 $L_t$ 的加倍偏差。

在偶数空间周期上，只选一个方向 i，取其余两坐标之和为偶数的起点，就有 $|I|=V/2$，$q=1$。每个空间面最多一条选键。删去端点与管内键仍留下相邻磁场的时间历史，不能按色反复删除并假定剩下的边缘律仍是原 Wilson 律。

## SL4 · 反向界支付的周长

这里可以放回全部带内记录，因删记录只会增大 $H_t$。令 $\phi>0$ 为 T 的归一首根，$d\pi=\phi^2dX$，$R_m(x,y)=T^m(x,y)/(\phi(x)\phi(y))$ 是 $L^2(\pi)$ 上的正 Markov 算子。用真空平稳链产生一条完整时间带，内部时间键照常按条件律补齐，记所得概率为 $\nu$。两带端点依次为 $x,x',y,y'$。普通圆相对 $\nu\otimes\nu$ 的密度为
$$
 Z_j^{-1}R_g(x',y)R_g(y',x).
$$
令 C 为 $R_{2t}$，B 为核 $\sqrt{R_g(x,y)}$ 的积分算子（逐点开方）。于是
$$
 \operatorname{aff}(P_{AB}^{\rm full},\nu\otimes\nu)
 =Z_j^{-1/2}\operatorname{Tr}(CBCB)
 \ge Z_j^{-1/2}\langle1,B1\rangle^2
 \ge Z_j^{-1/2}Z_{2g}^{-1}.
$$
中间式把 C 对角化，得到一组非负实数之和，保留首根。末式用 $\int R_g\,d\pi^2=1$、$\int R_g^2d\pi^2=Z_{2g}$ 与 Hölder。

对任意联合概率，写 J 为密度平方根核，$r,s$ 为两边缘密度的平方根。逐点有 $(JJ^*J)(x,y)\le r(x)s(y)$，用 J 的一行、一列与 $\|J\|\le\|J\|_{HS}=1$ 即得。因此
$$
 \langle r,Js\rangle\ge\operatorname{Tr}((JJ^*)^2)\ge\|J\|^4
 \ge \operatorname{aff}(P_{AB}^{\rm full},\nu\otimes\nu)^4
$$
（最后一步取完整带的 J）。这给出 SL1 右界。若希望稍好常数，取最大奇异值 $a=\|J\|$ 的非负单位奇异向量 $u,v$，有 $au\le r,av\le s$，于是 $\langle r,Js\rangle\ge a^3$，右界可换成 $\tfrac32 F(j)+3F(j-4t)$。这些都是单向界。若 $L_t$ 很小，不能用它倒推出任意更短周长的热迹界。

# 附录 VT　固定空间的时间低频、近中心环绕与三分之一次幂

这里固定三个空间周期，格型常数可以依赖 $V=N_1N_2N_3$。第 1–2 节是原后验、非冻结场上的结论。第 3–4 节处理小柱投影和正份额。第 5 节计算 [VE](Vertex_equation.md) 完成方程在常平坦 toron 背景的符号，给出不同机制下相同临界幂的原因。第 6 节将混合块的增长时间窗检验带回真实场。

## VT.1　用链路偏差的平方控制负曲率

采用 [WS470](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 及 [HF](../wilson-filling-2026-12-21/Schur_Hessian.md) 的原边归一化，$N=E\sum_e|h_e|^2>0$，$T_{ef}=\nabla_f h_e$，$\mathcal A=K+D_AD_A^*$。$n_e$ 是未折回两臂的起点时间坐标。$h$ 满足短臂源外方程并内部规范水平。设 $I\Subset I'\Subset I''\Subset(a,1)$，分别以这些内区限制时间 $j_e/m$，所有求和均含两臂。记

$$
 a_t=d(x_t,\mathscr Z)+d(x_{t+1},\mathscr Z)
       +\max_{p\ {\rm electric},\ t\to t+1}|1-P_p|,
 \qquad A_t=\max_{|s-t|\le 4}a_s ,
 \tag{VT1}
$$

其中 $x_t$ 为原时间 $t$ 的整张空间片，$\mathscr Z$ 为 [WT](../wilson-ward-2026-12-21/Ward_toron.md) 的全中心平坦片集合。只用内部时间。定义同一权下的矩

$$
 \begin{aligned}
 \rho^2&=N^{-1} E\sum_{e\in I''}|h_e|^2 A_{n_e}^2,\\
 \rho_R^2&=N^{-1}E\sum_{e\in I}|h_e|^2
          \frac1{2R+1}\sum_{|s|\le R}A_{n_e+s}^2,\\
 U&=N^{-1} E\sum_{e\in I',\ f\ {\rm all}}\|T_{ef}\|_{\rm HS}^2.
 \end{aligned}
 \tag{VT2}
$$

**局部二次型估计。** 对每个构型可选一套标架，使支撑于内区的任意物理边场 $v$ 满足

$$
 \langle v,\mathcal A v\rangle
 \ge c\sum_{x,i,j}|v_{x+\hat j,i}-v_{x,i}|^2
       -C\sum_e A_{n_e}^2 |v_e|^2 .
 \tag{VT3}
$$

差分在该标架中计算，支撑外延零。常数允许依赖固定格型，与柱长无关。

**证明。** 每层用同一空间生成树规。若该层距中心片集为 $d_t$，全部非树边到某个中心号的距离至多 $C d_t$，因为定树后的边映射为固定长度的光滑乘积且把中心平坦片送入中心。逐层选剩余共同旋转，使同一树根处各时间边为单位元。沿树由电面递推可知本带所有时间边距单位元至多本带最大电面环距乘固定常数。这里可取原构型的局部规范代表，或等价地在内区做这个换标架。

将每条边乘以就近中心号，写成 $\bar U_e=\exp X_e$，$|X_e|\le C a_{n_e}$。$D_A$ 不变。若某个面上的四个号相乘为负，则该面附近至少一个 $a_t\ge c>0$。确实否则 $\bar P_p$ 和 $P_p$ 都接近单位元，磁面用该层到中心片集的距离控制。将所有负号面改成正号面给二次型的误差因而至多 $C\sum A_{n_e}^2|v_e|^2$，有限阶局部系数有一致界。

对新连接在 $X=0$ 处 Taylor 展开。无扭背景的 $K_0+D_0D_0^*$ 二次型即全部平移差分的平方和。散度平方项的误差由 $|D_A^*v-D_0^*v|$ 逐点至多为邻边 $C|X_e||v_e|$ 之和，用 Young 不等式即可。磁、电面 Hessian 的二阶及更高误差至多 $C\sum A_{n_e}^2|v_e|^2$。在线性项中，将同一 $ij$ 面的两条反向计入边的正向速度替换成起点的 $v_{x,i},v_{x,j}$。由于 Hessian 块的一阶系数有界，替换误差至多
$$
 \varepsilon\|\partial_0v\|_2^2+C_\varepsilon\sum_e A_{n_e}^2 |v_e|^2 ,
$$
其中 $\partial_0$ 指（VT3）中的全部普通差分。替换后的该面一阶项恰为
$$
 2\langle X_{x,i}+X_{x+\hat i,j}-X_{x+\hat j,i}-X_{x,j},
               [v_{x,i},v_{x,j}]\rangle .
$$
事实上用 $U_e(s,t)=\exp(t v_e)\exp(sX_e)$，在 $s=0$ 的有向面为群交换子，$P_p(0,t)=1+t^2[v_{x,i},v_{x,j}]+O(t^3)$。用 $1-\Re P=|1-P|^2/2$ 计算 $\partial_s\partial_t^2$ 得所述项。将 $X$ 上的差分在全格求和分部到括号上，离散乘积法则和 Young 不等式重新给出上述误差界。支撑内不遇端片。取 $\varepsilon$ 小即得（VT3）。全程没有把 $|1-P_p|$ 直接当成链路偏差的平方。

取确定性截断 $\chi$ 在 $I'$ 为一并紧支于 $I''$，令 $v=\chi h$，共面差 $O(m^{-1})$。由内部水平性，$\|D_A^*v\|^2\le C N/m^2$。按（HF1）用源外方程及 Bochner 公式，
$$
 \|\nabla v\|^2+(2+\sigma)\|v\|^2+\beta E\langle v,Kv\rangle
 \le C\beta N/m^2.
$$
（VT3）只在物理格二次型中使用，无须对所选标架作构型微分。故

$$
 \boxed{\qquad U\le C\beta(\rho^2+m^{-2}),\qquad
 E\|\partial_0(\chi h)\|_2^2/N\le C(\rho^2+m^{-2}).\qquad}
 \tag{VT4}
$$

## VT.2　带根时间平均的必要尺度

令 $p_I=N^{-1}E\sum_{e\in I}|h_e|^2$。对 $1\ll R\ll m$，有

$$
 \boxed{\quad
 p_I\le C\sqrt{V\beta/R^3}
    +C\sqrt{VR}\,\rho_R\sqrt U + C\rho.
 \quad}
 \tag{VT5}
$$

**证明。** 在（VT3）的标架中，每个 $e$ 分别选复制到整层的顶点颜色 $\xi_z=b\,\chi_R(n_z-n_e)$，$b$ 遍历正交单位色，时间帽在内半柱为一，$|s|\ge R$ 为零，差分 $O(1/R)$。对（HF9）后的真 Ward 式
$$
 \sum_f T_{ef}(D_A\xi)_f=[(M_A\xi)_e,h_e]
$$
与 $[b,h_e]$ 配对并求和，右侧为 $8|h_e|^2+O(A_{n_e}|h_e|^2)$。时间帽的普通差分只落在距根可比 $R$ 的时间边，逐根长度平方和至多 $CV/R$。因此按（HF8）及 Cauchy，除以 $N$ 后其贡献至多 $C\sqrt{V\beta/R^3}$。另有 $(1-\operatorname{Ad}_{U_f})b$ 乘帽，长度至多 $C A_{n_f}$。逐根先对 $f$ 求 Cauchy，再对 $e$ 和后验求 Cauchy，得到 $C\sqrt{VR}\rho_R\sqrt U$。右端换标架误差由 $\rho$ 控制，证明（VT5）。

若 $m/\beta^{1/3}\to\infty$，$p_I$ 有固定正下界，取 $R=\lceil L\beta^{1/3}\rceil$，固定 $L$ 足够大。若 $\rho\to0$，由（VT4）–（VT5）得

$$
 \rho_R(\rho^2+m^{-2})^{1/2}\ge c\beta^{-2/3}.
 \tag{VT6}
$$

所以 $\max(\rho,\rho_R)\ge c'\beta^{-1/3}$，后一结论亦可直接按 $\rho$ 大小分情形。此处要求的是同一响应权下的矩，量级恰是时间窗 $\beta^{1/3}$ 的倒数。它排除了两个矩都为 $o(\beta^{-1/3})$ 的方案，比逐点控制整套标架有更宽的适用域。它并没有证明磁环绕本身达到这一量级，因为（VT1）亦含电面误差。若另证电面误差的同权两种均方根都是 $o(\beta^{-1/3})$，才可把这一结论归给空间片距中心集的偏差。前稿 WR 的 $\beta^{-1/49}$ 上界远大于 $\beta^{-1/3}$，不与（VT6）冲突。

## VT.3　从真实后验的链路矩转到空间整圈

本节加上 [WT.1](../wilson-ward-2026-12-21/Ward_toron.md) 的同端片条件。即固定空间、两端为同一平坦片或规范等价代表，$m/\sqrt\beta\to\infty$，$\log m=o(\sqrt\beta)$，以及（470）的指定源和费用假设、前稿（V1）、（V3）、（V11）。只用（WT1）的固定角结论。设 $b_t$ 为第 $t$ 片所有坐标方向直整圈的 holonomy 到 $\{\pm1\}$ 的最大距离，$w_t$ 为全部起点在该层的原边 Wilson 力 $dW$ 的欧氏范数。这里 $b_t$ 不是短臂长度。

**小柱上的确定性估计。** 在任意内柱 $J$ 上若 $a_t\le\epsilon_0$（固定充分小），则有常数 $c,C>0$ 使距柱端至少 6 的每个 $t$ 满足
$$
 A_t\le C e^{-c\,\operatorname{dist}(t,J^c)}
     +C\sum_{s\in J}e^{-c|t-s|}(b_s+w_s).
 \tag{VT7}
$$

证明用（VT3）的树规并对齐时间根。去掉就近中心号，柱内所有基本面因足够小而四个号之积为正，故不改这些面的力。在内部层把三个空间方向的小对数场写成 $X_t$，时间方向写成 $Y_t$，均为整片向量。树上 $X_t=0$，且 $Y_t$ 在一处固定点为零。令 $d_s$ 为普通空间前向差分，$K_s=d_{s,1}^*d_{s,1}$ 是空间磁旋度的平方。$P_s$ 表示到空间零均值且散度为零的边场的正交投影。$P_s d_s=0$，$P_s K_s=K_s P_s$，并且 $K_s$ 在该空间有固定正下界，由有限环面 Fourier 分解即可验证。

写 $Z_t=P_s X_t$，$\Delta_t Z_t=2Z_t-Z_{t-1}-Z_{t+1}$。在每一内层，用单位背景上各面的一阶力为其线性旋度平方的负梯度，Taylor 余项由二阶导数有界性控制。具体地，电面线性旋度取 $X_{t+1}-X_t-d_s Y_t$，反向取负亦可。对 $X_t$ 的电面力取两带之差后，$d_s Y$ 被 $P_s$ 消去。对 $Y_t$ 的力保留 $d_s^*$。于是
$$
 \begin{aligned}
 |(\Delta_t+K_s) Z_t|&\le C(w_t+a_{t-1}^2+a_t^2+a_{t+1}^2),\\
 |d_s^*d_sY_t|&\le C(w_t+|X_t|+|X_{t+1}|+a_t^2+a_{t+1}^2).
 \end{aligned}
$$
这里 $w_t$ 只在固定构型变换到该标架，未对树规的选取求导。$d_s^*d_s$ 仅有常向量核，故第二式也界住 $|Y_t|$。另一方面，
$$
 |X_t|\le C(|Z_t|+|\overline X_t|),\qquad
 |\overline X_t|\le C(b_t+a_t^2),
$$
其中 $\overline X_t$ 是逐轴空间均值。第一式由有限维单射给出，因为零均值、无横向部分时 $X_t$ 为梯度，而生成树上为零的梯度处处为零。第二式把沿每条直整圈的小对数相加，非交换乘积的二阶余项至多 $C a_t^2$，再沿各平行圈求和。故 $a_t\le C(|X_t|+|X_{t+1}|+|Y_t|)$ 也由上述量控制。这个逆向比较中，去掉中心号后的单位空间片对应去号前的中心平坦片，电面仍在正号分支。

在 $P_s$ 空间对 $K_s$ 对角化，每个本征值 $\ell>0$ 的一维逆核为 $e^{-\gamma|t|}/(2\sinh\gamma)$，$2\cosh\gamma=2+\ell$。对 $Z$ 在 $J$ 内部截断后延零，靠柱端的有界项只贡献指数尾。由此
$$
 a_t\le C e^{-c_0\operatorname{dist}(t,J^c)}
   + C\sum_{s\in J}e^{-c_0|t-s|}(b_s+w_s+a_s^2).
$$
有限个端层可扩大第一项的常数。在核 $k(u)=Ce^{-c_0|u|}$ 下取 $0<c<c_0$，选 $\epsilon_0$ 使 $\epsilon_0\sum k(u)e^{c|u|}<1/2$。用 $a_s^2\le\epsilon_0 a_s$，几何级数的卷积核在此指数权下可和，得到（VT7）。

**小柱的资格。** 取两条臂上各一个比 $I''$ 两端更宽固定正比例的内柱。空间片距离的固定阈值例外由（WT1）和并集界控制。对电面可在完整时间规转移链中只替换该带的核，限制任一面环距超过固定阈值。其 $L^2$ 算子范数至多 $C\beta^{D/2} e^{-c\beta}$，因为单带电作用已付固定正量，规范平均为收缩，$D=9V$。其余带用（WT3）算子范数 $\lambda$，首尾一带的向量范数至多 $C\beta^{D/4}$。除以 $K_n(B,B)\ge\lambda^n\phi(B)^2$ 再用（WT9），单带例外概率至多 $C\beta^C e^{-c\beta+C\sqrt\beta}$。阈值减半后再作并集仍可用同一型上界。用这些柱上最大 $a_t$ 的固定宽度 Lipschitz 截断和（WT.5）的 Caccioppoli 估计，把例外转成 $E\sum|h_e|^2/N$ 的权。由 $N\asymp M_m$ 和 $\log m=o(\sqrt\beta)$，例外总质量比任意固定负幂都小。

**力的均方。** 任意确定整数位移 $l$ 只要 $n_e+l$ 在自由区，有
$$
 N^{-1}E\sum_{e\in I''}|h_e|^2 w_{n_e+l}^2\le C/\beta .
 \tag{VT8}
$$
可只求和于满足此限制的 $e$。这由 [HX4](../wilson-ward-2026-12-21/Ward_transverse.md) 相同的分部得到。每根 $e$ 只对应一层 $O(V)$ 个方向，$\beta E[w_i^2 |h_e|^2]\le C E|h_e|^2+2E|w_i||h_e||\nabla_i h_e|$，求和后 $\|\nabla h\|_{I''}^2\le C\beta N$。此处只用源外的粗界，不需要（VT4）。每个固定偏移的常数与偏移无关。

令 $\widetilde b_t^2=\sum_{|l|\le R}e^{-c|l|}b_{t+l}^2$，取（VT7）的 $c$。在（VT2）中以 $\widetilde b_t$ 取代 $A_t$ 的两种均方根分别记 $\rho_b,\rho_{b,R}$。由于 $R=\lceil L\beta^{1/3}\rceil$，内柱的固定比例缓冲大于 $2R$。由（VT7）平方后的加权 Cauchy 不等式、（VT8）和例外估计，
$$
 \rho\le C(\rho_b+\beta^{-1/2}),\qquad
 \rho_R\le C(\rho_{b,R}+\beta^{-1/2}).
$$
舍去的指数尾 $O(e^{-cR})$ 无影响。因此只要 $p_I$ 有固定正下界，
$$
 \boxed{\quad
 \max(\rho_b,\rho_{b,R})\ge c'\beta^{-1/3},\qquad
 \frac1N E\sum_{e\in I''}|h_e|^2\max_{|s|\le 2R}b_{n_e+s}^2
     \ge c''\beta^{-2/3}.
 \quad}
 \tag{VT9}
$$
这是带根二阶矩结论。窗口最大值的平方期望有下界，不等于有固定比例的根越过 $c\beta^{-1/3}$。不能把权重换成无权的单片 Gibbs 边际。

## VT.4　块截断迫使正份额的根达到临界尺度

（VT9）本身允许稀有事件抬高均方。这里用局部化的二次型去掉这个可能性。先回到 VT.1–2 的假设，$m/\beta^{1/3}\to\infty$，$\liminf p_I>0$。令 $R=\lceil L\beta^{1/3}\rceil$，固定 $L$ 充分大。对固定小 $d>0$，定义
$$
 P_R=N^{-1} E\sum_{e\in I'}|h_e|^2
 \mathbf1\left\{\sum_{|l|\le 10R} A_{n_e+l}^2\ge d/(2R)\right\}.
$$
下文证明 $\liminf P_R>0$。常数可依赖格型，$L,d$ 先选定再取极限。

用原时间上不交的 $R$ 层块 $B$ 覆盖 $I$ 所涉层，只取交到 $I$ 的块。记 $B^+$ 为两侧各扩 $2R$ 层，$B^{++}$ 为两侧各扩 $3R$ 层。充分大格上这些块都在 $I'$，重叠度一致有界。取时间帽 $\chi_B$ 在 $B$ 为一，支撑于 $B^+$，差分不超过 $C/R$。再取构型乘子
$$
 F_B=\left(\sum_{t\in B^{++}}A_t^2\right)^{1/2},\qquad
 q_B=\operatorname{clip}_{[0,1]}\left(
      \frac{\sqrt{d/R}-F_B}{\sqrt{d/R}-\sqrt{d/(2R)}}\right).
$$
每个 $A_t$ 是一致 Lipschitz 局部函数，固定空间下输入重数有界，故 $\|d F_B\|_\infty\le C$，$|d q_B|^2\le CR/d$，后一导数仅在 $F_B^2\ge d/(2R)$ 的层集上支付。这里 $d$ 在阈值中是常数，在微分符号中表示外微分。可用一阶 Sobolev 分部。

令 $v_B=q_B\chi_B h$。支撑上若 $q_B\ne0$，对每个构型有
$$
 \sum_e A_{n_e}^2 |(v_B)_e|^2
 \le (d/R)\max_t\sum_{e:n_e=t}|(v_B)_e|^2
 \le Cd\left(R^{-2}\|v_B\|_{\rm lat}^2+
            \|\partial_0 v_B\|_{\rm lat}^2\right).
$$
最后一步将同一层的边组成一个向量，先取一个平方范数不超过时间均值的层，再沿时间望远镜和 Cauchy。向量均用（VT3）的标架表示。取 $d$ 小使导数项可被（VT3）的正项吸收。用源外方程测 $q_B^2\chi_B^2h$，跨槽的 $q_B$ 是公共标量，水平散度和 Hessian 差分只付 $O(1/R)$。构型粗糙 Laplacian 只额外付 $E|d q_B|^2|\chi_B h|^2$。因此
$$
 \|\nabla v_B\|^2\le
 C\beta R^{-2} E\sum_{n_e\in B^{++}} |h_e|^2+
 C(R/d) E\mathbf1_{\{F_B^2\ge d/(2R)\}}\sum_{n_e\in B^+}|h_e|^2 .
$$
取 $B$ 内且 $F_B^2<d/(2R)$ 的行为好行。其上 $\nabla_f(v_B)_e=T_{ef}$。坏块导数项涉及的所有根都在 $P_R$ 的事件内。按块求和得到
$$
 U_{\rm good}:=N^{-1} E\sum_{e\in I,\ {\rm good}}\sum_f \|T_{ef}\|_{\rm HS}^2
 \le C\beta/R^2+C(R/d)P_R .
 \tag{VT10}
$$
重复（VT5）的逐行 Ward 试验，只在好行求和，不对好行指示作微分。其时间帽支撑内的 $A_t^2$ 和至多 $d/(2R)$，故
$$
 p_I\le P_R+C\sqrt{V\beta/R^3}
      +C\sqrt{Vd/R}\sqrt{U_{\rm good}}+C\sqrt{d/R}.
$$
代入（VT10），先固定 $d$ 再选 $L$ 充分大，迫使
$$
 \boxed{\qquad \liminf P_R>0 .\qquad}\tag{VT11}
$$

再加 VT.3 的同端片及源条件。对 $e\in I'$ 的 $10R$ 窗，把（VT7）平方求和并舍去距离大于 $R$ 的指数尾，得到
$$
 \sum_{|l|\le10R} A_{n_e+l}^2
 \le C\sum_{|l|\le11R}(b_{n_e+l}^2+w_{n_e+l}^2)
     +C R e^{-cR}.
$$
固定角例外已付。按（VT8），$R$ 倍的力平方和在此根权下的期望至多 $CR^2/\beta=o(1)$。用 Markov 不等式移除后，存在 $c_1,c_2>0$ 使
$$
 \boxed{\quad
 \liminf_m\frac1N E\sum_{e\in I'}|h_e|^2
 \mathbf1\left\{
    \frac1{22R+1}\sum_{|l|\le11R} b_{n_e+l}^2
          \ge c_1\beta^{-2/3}
 \right\}\ge c_2 .
 \quad}\tag{VT12}
$$
此处只有（VT12）要求同端片及 WT 假设。（VT11）适用任意端片，事件允许电面和空间非平坦涨落。$I'$ 可从一开始任取略宽的内区。这是增长时间窗内三条空间方向环绕的合计要求，没有指定某个方向承担下界，也没有迫使窗中每一层都大。

## VT.5　时间轴低频的冻结比较

这一节另设背景为常平坦 $U_i=\exp(X_i I)$，$i=1,2,3$，$U_4=1$，$I$ 是单位虚四元数。$h_i=v_i I$，$h_4=0$，$v_i$ 实常数，$X_i$ 是**单边**角。取时间无限、空间周期，傅里叶约定同 [VS](Vertex_symbol.md)。在复化颜色中取 $\operatorname{ad}_I=-2\mathrm i$ 的带荷方向，空间只取普通零频，时间动量为 $k$。带荷的空间边输入基底另乘 $e^{-\mathrm i X_i}$，这恰沿角变化平行移动。记
$$
 s_i=2\sin X_i,\quad q_i=2v_i\cos X_i,\quad
 p=(s,2\sin(k/2)),\quad q=(q_1,q_2,q_3,0),\quad
 \mu=|s|,\quad \nu=|p|^2,\quad c=p\cdot q .
$$
则 $D_A=\mathrm i p$，$J_h M=\mathrm i q$。$K=\nu I_4-pp^\top$，这是常平坦背景的旋度平方。以 $X_i+t v_i$ 替代 $X_i$ 保持平坦，$\dot p=q$，所以 $\nabla_hH=pq^\top+qp^\top-2cI_4$。在（VE2）完成后 $\mathcal A=\nu I_4$，顶角成为 $2(pq^\top+qp^\top-c I_4)$。若另丢弃构型算子和低阶余项，所得常系数解为
$$
 \widehat T^{\rm fr}=\frac{pq^\top+qp^\top-c I_4}{\nu},\quad
 \widehat T^{\rm fr}p=q,\qquad
 P\widehat T^{\rm fr}P=-\frac c\nu P,\qquad
 P=I_4-pp^\top/\nu .
 \tag{VT13}
$$
要求 $\nu>0$。严格中心 $s=0$ 时双横向块为零，只有空间与时间混合块有 $1/k$ 极点。非中心时若 $s\cdot q=0$，双横向块仍为零，但**空间子矩阵**为 $M/\nu$，其中 $M=sq_{\rm sp}^\top+q_{\rm sp}s^\top-cI_3$、$\|M\|_{\rm HS}^2=2\mu^2|q|^2+c^2$。所以切向变化也有空间贡献，不能把空间子矩阵一概称为双横向。

当 $\mu>0$，$\nu^{-1}$ 的时间核为 $G_t=e^{-\gamma|t|}/(2\sinh\gamma)$，$2\cosh\gamma=2+\mu^2$。由几何和，
$$
 \sum_{t\in\mathbb Z} t^2\|M G_t\|_{\rm HS}^2
 = (2\mu^2|q|^2+c^2)\frac{\cosh\gamma}{8\sinh^5\gamma}
 \asymp |q|^2/\mu^3\qquad(0<\mu\le1).
 \tag{VT14}
$$
这是单一带荷颜色、归一化空间零频的量。还原为实颜色并逐空间点平均时，此零频贡献乘 $2/V$。其他动量未计。它说明为何 $\mu\asymp\beta^{-1/3}$ 恰可与 $O(\beta)$ 的时间加权预算同阶。未把（VT13）的冻结解当成真实后验解。

## VT.6　真实场必须支付的时间混合余项

这里没有移除构型微分。固定 $e=(x,i)$，$i$ 为空间轴。对每个时间边 $f=(y,4)$，令 $P_{y\leftarrow x}$ 是从根先沿时间再沿固定短空间路的伴随运输。$r=n_f+1/2-n_e$。对任意二槽张量 $B$ 定义
$$
 B^e(r)=\sum_{y:n_f=n_e+r-1/2} B_{ef}P_{y\leftarrow x},
 \qquad C(z)b=[b,z].
$$
在中心平坦的伴随标架，沿协变常 $h$ 的完成顶角 $\mathcal V$ 满足
$$
 \mathcal V^e(1/2)=2C(h_e),\qquad
 \mathcal V^e(-1/2)=-2C(h_e).
 \tag{VT15}
$$
由（VS2）加两项 Ward 补全，$i4$ 块符号在空间零频为 $-2\mathrm i C(h_e)\,2\sin(k/2)$，取半格反演即得。这个计算允许 $h_4\ne0$，因为该分量在 $i4$ 块中乘 $p_i=0$。其他 $r$ 在任意背景上都无源，因为空间与时间边只在共点或共面时出现。

对真实构型令正的时间差分为 $\Delta_r$，定义
$$
 \mathcal E^e(r)= 2\Delta_r T^e(r)
       -(\mathcal A T+T\mathcal A)^e(r)
       -\beta^{-1}[(\mathscr L+4+\sigma)T]^e(r).
$$
构型微分先作用原张量再作投影。不同轴无同边曲率项。由（VE2）有 $2\Delta_rT^e=\mathcal V^e+\mathcal E^e$。取 $g_R(r)=r\xi(r/R)$，光滑偶截断 $\xi$ 在 $[-1/2,1/2]$ 为一，在 $[-1,1]$ 外为零。任取确定性 $0\le l_e\le1$ 只读轴与所在时间，支撑于 $I$ 的空间根，记
$$
 \mathscr B_R(B)=\frac1N E\sum_e l_e\sum_r g_R(r)
       \langle C(h_e), B^e(r)\rangle_{\rm HS}.
$$
这里 $B^e$ 也可以直接是已投影的数组。对 $1\ll R\ll m$，有
$$
 |\mathscr B_R(\mathcal V)+\mathscr B_R(\mathcal E)|
 \le C\sqrt{V\beta/R^3}.
 \tag{VT16}
$$
事实上分部后 $|\Delta_r g_R|\le C/R$，只在 $|r|\asymp R$ 非零。先对同层 $V$ 条时间边 Cauchy，再用（HF8），得所述界。这一行没有假设行方向可以用列方向的时间平移代替。

取 $l_e$ 为内区连续时间帽乘空间轴指示。若根支撑上（436）的背景全为中心平坦且 $Y$ 协变平行，则
$$
 \mathscr B_R(\mathcal V)=\frac{16}{N}E\sum_e l_e|h_e|^2+o(1).
$$
因为（VT15）只读固定邻域，$|C(h_e)|_{\rm HS}^2=8|h_e|^2$，原顶角在每个根上是有界系数乘邻槽标记的一次式，固定 $V$ 下可按二阶矩截断通过极限。VT.3 的条件通过 WT1 和电面固定角例外界确保全中心平坦背景，此处使用前稿平坦支的标记平行性。于是若 $R/\beta^{1/3}\to\infty$，则 $\mathscr B_R(\mathcal E)$ 必以相反符号抵消该量。这是**合并**余项必须支付的量，没有逐项断言哪个机制承担它。它明确指出沿时间轴把真实式径直换成冻结方程会漏掉的配对。前稿 HX10 的 $1/\beta$ 横向质量下界仍可并存。没有由上述临界尺度推断最后的平行分量已不存在。

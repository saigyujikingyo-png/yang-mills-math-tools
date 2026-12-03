# 真实 Wilson 律下的单边修正、条件积分与负一步谱矩

四维各向同性 SU(2) Wilson，四个周期均偶且至少四，面变量 p 是半迹。沿用[第十六轮单边构造](seed16-sources.md)和[电面谱矩的定义](seed16-proof.md)。以下常数与四个周期无关，\(\asymp\) 指充分大的 \(\beta\) 上下两个正数倍。记 \(Y=R^-R^+\) 为镜面上同一根 z 边的两臂修正之积，\({\cal E}\) 为除这根边之外的场，令
\[
       J=E(Y\mid{\cal E}),\qquad T=E(|Y|\mid{\cal E}).
\]
本稿的结果为
\[
 \boxed{\,G_\beta=EY=EJ\asymp ET\asymp e^{4\beta},\quad
               ET^2=O(e^{8\beta}),\quad EY^2\asymp e^{20\beta}.\,}       \tag{1}
\]
因而直接测 Y 的相对方差为 \(\Theta(e^{12\beta})\)。先对一根边积分，J 的相对方差有一致上端。若只要原场对角代价的非负上估计，可读 \(J_+\) 或 T，二者也有此性质。结论针对独立样本的一次读数，不控制生成构型的相关时间和数值积分的偏差。

在第十六轮式 (5) 中取 \(B_i=E[\Delta_i^2+J_+]\) 仍给上端。又因 \(E\Delta_i^2=O(\beta^{-2})\)，原单边修正的成本本身确有指数。第 5 节说明同一成本出现在真实 y 转移的负一步谱矩中，用传播权重后单边降至 \(O(\beta^{-2})\)。这并未给原始整行面差的方差作指数下界。

## 1　只读三向量的局部公式

将上一轮的 h 写成 \(\beta k\)，其中 \(k=c_1+\cdots+c_4\) 是镜面内四条 \(xz,tz\) 补路的和，\(a,b\) 分属相邻的两张 \(yz\) 面，六条补路均为单位四元数。在本稿令
\[
 z_a=k+a,\quad z_b=k+b,\quad s=k+a+b,\quad r=|k|,\qquad
 Z(t)=\int_{S^3} e^{t u_1}du=2I_1(t)/t,\quad Z(0)=1 .
\]
球面积 du 已归一。\(Z(t)\asymp e^t(1+t)^{-3/2}\) 对 \(t\ge0\) 成立，直接积分首坐标的密度 \((2/\pi)\sqrt{1-p^2}\) 即得。中心边 u 的条件密度为 \(e^{\beta s\cdot u}/Z(\beta |s|)\)。在单位四球上解 \((\Delta-\beta^2)w=0\)，边值为 g，记 \(Dg=\partial_nw/\beta\)，外法向取正。置
\[
 g_z(u)=e^{\beta z\cdot u},\quad
 L_a=Dg_{z_a}-(a\cdot u)g_{z_a},\quad R^-=L_a/g_{z_a}.
\]
将 a 换成 b 得 \(L_b,R^+\)。因 \(Dg_b=(b\cdot u)g_b\) 且 D 自伴，两修正的条件均值依次为 \(E_u[(b-a)\cdot u]\) 及其相反数。相乘后有
\[
 J=\frac{\int e^{-\beta k\cdot u}L_a L_b\,du}{Z(\beta|s|)},\qquad
 T=\frac{\int e^{-\beta k\cdot u}|L_a L_b|\,du}{Z(\beta|s|)} .       \tag{2}
\]
两者只依赖 k、a、b 的 Gram 矩阵。反射正性给 \(EJ\ge0\)，不先设每一组补路都给 \(J\ge0\)。

若限定一臂函数 \(R(k,a,u)\) 对所有另一臂补路 b 都要满足上述条件均值，则它在这个类别中唯一。两解之差乘 \(g_{z_a}\) 后与所有 \(g_b\) 正交。单边中心卷积在每个球谐上本征值为 \(2I_{l+1}(\beta)/\beta>0\)，故差为零。对可积差，用球谐多项式在连续函数中的稠密性即可。允许多根边、整体抵消或近似搬运时，此唯一性不再提供障碍。

## 2　转到 z 轴，同时减弱六张面

将 z 作为转移方向。固定一个 z 间隔，选其上的 m 张不同电面，每张作用系数从 \(\beta\) 改成 \(\eta\beta\)，余处不动，\(0<\eta\le1\)。采用 \(e^{\beta p}\) 权，记改前改后的配分为 \({\cal Z},{\cal Z}_\eta\)。则
\[
 \frac{{\cal Z}_\eta}{{\cal Z}}
 = E\exp\left(-(1-\eta)\beta\sum_{j=1}^m p_j\right)
 \le \left[\frac{Z(\eta\beta)}{Z(\beta)}\right]^m.                  \tag{3}
\]
事实上，除掉 Z 的单边卷积在 l 阶表示上的本征值为 \(I_{l+1}/I_1\)。它是相邻比 \(I_{n+1}/I_n\) 的积。每个相邻比是密度正比于 \(e^{t x}(1-x^2)^{n-1/2}\) 的均值，导数非负。于是归一化的弱核在正算子序下不超过原核。对不同电边取张量积，施加同一规范投影，用两侧同一磁权作合同，再与其余 \(L_z-1\) 个相同步的正转移之积取迹，得 (3)。若把修改分散到多个间隔，此处的单次迹比较需要重证。

三项直接用途如下。

* 从左侧在 \(\eta=1\) 取单面导数得 \(Ep\ge I_2(\beta)/I_1(\beta)\ge1-3/(2\beta)\)。后一不等式用 \(1-x\) 对形状 \(3/2\)、速率 \(\beta\) 的 Gamma 律再乘递减权 \((2-(1-x))_+^{1/2}\)。
* 对单面取 \(\eta=1/2\)，得 \(E\exp[\beta(1-p)/2]\le C\)。特别地 \(E(1-p)^j\le C_j\beta^{-j}\)。
* 中心 z 边的六张面恰跨同一 z 间隔。先积掉 u 后，(3) 给出
\[
 E\frac{Z(\eta\beta |s|)}{Z(\beta |s|)}
 \le [Z(\eta\beta)/Z(\beta)]^6\le C_\eta e^{-6(1-\eta)\beta}.          \tag{4}
\]
仅把这六张面删光会多付 \(\beta^9\)。保留固定正比例的耦合是去掉这笔幂损的关键。

## 3　两次条件积分仍只需一次切口

取 \(\gamma=11/20\)。先证一个逐环境的界
\[
        T\le C e^{(10-6\gamma)\beta}
                   \frac{Z(\gamma\beta |s|)}{Z(\beta |s|)} .         \tag{5}
\]
用[同组球面屏障式 (9)](seed17-explore.md)，对任意单位向量 e，
\[
       |L_a(u)|\le C e^{\beta(e\cdot u+|z_a-e|)} .
\]
为便于独立核验，令 \(M=e^{\beta(e\cdot u+|z_a-e|)}\)。整球的平面解支配边值，故在以 u 为心、半径 \(\beta^{-1}\) 的球内，延拓 w 和原指数 \(g_{z_a}(X)\) 都至多为 \(\exp(1)M\)。令 \(d=1-u\cdot X\)，则
\(V=12\beta d-6\beta^2d^2+\beta^2|X-u|^2\)
在交域非负，在小球边界至少一，且 \((\Delta-\beta^2)V\le-4\beta^2\)。比较 \(\pm(w-g_{z_a})\) 与 \(6\exp(1)MV\)，在 u 取内法向差商即得所需上端。

取 \(e=k/r\)，r 为零时任取，记 \(\rho_a=|(r-1)e+a|\)。式 (2) 分子至多为
\[
       C e^{\beta(\rho_a+\rho_b)} Z(\beta |r-2|).
\]
若 \(r\le1\)，总指数率至多 \(6-3r\)。若 \(1\le r\le2\)，至多 \(r+2\)。若 \(2\le r\le3\)，至多 \(3r-2\)。这些上端与 \(10-6\gamma+\gamma |s|\) 之间都有至少 \(1/4\) 的余量，最后一区间用 \(|s|\ge r-2\)。若 \(r\ge3\)，则
\[
 r-\rho_a=\frac{2(r-1)(1-a\cdot e)}{r+\rho_a}
      \ge\tfrac23(1-a\cdot e),\qquad
 6-|s|\le 4-r+(1-a\cdot e)+(1-b\cdot e).
\]
因此 \(\rho_a+\rho_b+r-2\le10-\gamma(6-|s|)\)。此时 \(r-2\ge1\)，从 Z 得到 \(\beta^{-3/2}\) 因子。前三个区间可由指数余量支付同一因子。再用 \(Z(\gamma\beta|s|)\ge c\beta^{-3/2}e^{\gamma\beta|s|}\) 即为 (5)。

对 \(1\le q<20/9\)，置 \(\eta=1-q(1-\gamma)>0\)。由 Z 的对数凸性
\[
 \left[\frac{Z(\gamma v)}{Z(v)}\right]^q
       \le\frac{Z(\eta v)}{Z(v)} .
\]
代入 (4)–(5) 得 \(ET^q\le C_q e^{4q\beta}\)。特别是 q=2 只需将六面减弱到 \(\beta/10\)，从头至尾取的是同一原 Wilson 律。另在球面屏障中取 \(e=z_a/|z_a|\) 得 \(|R^-|\le Ce^{8\beta}\)，因为 \(|z_a-e|+(e-z_a)\cdot u\le2||z_a|-1|\le8\)。零向量任取 e。故对任意 \(q\ge1\)，
\[
 E|Y|^q\le \|Y\|_\infty^{q-1}ET\le C_q e^{(16q-12)\beta}.             \tag{6}
\]

## 4　反向检验在原 Wilson 律上成立

### 球内到近对径点的正核

记 \(P_\beta(X,u)\) 为单位四球内 \(-\Delta+\beta^2\) 的 Poisson 核，本小节对边界使用普通面积 dS。过 u 的切半空间中，对应的核由热核镜像法给出，令 \(d=|X-u|\)，则
\[
 Q_u(X)=\frac{1-X\cdot u}{(4\pi)^2}
       \int_0^\infty t^{-3}e^{-\beta^2t-d^2/(4t)}\,dt
 \asymp (1-X\cdot u)d^{-4}(1+\beta d)^{3/2}e^{-\beta d}.             \tag{7}
\]
这里用 [Bessel K 积分](https://dlmf.nist.gov/10.32#E10)、[零端](https://dlmf.nist.gov/10.30#E2)与[无穷端](https://dlmf.nist.gov/10.40#E2)，中间紧区间用连续正性。比较两域的 Green 函数有
\[
 0\le P_\beta(X,u)=Q_u(X)-
                 \int_{S^3} P_\beta(X,v)Q_u(v)\,dS(v)\le Q_u(X).
\]
具体地，先把极点放在 \(Y=(1-\epsilon)u\)，两 Green 函数之差为半空间核边值的球内延拓。除以 \(\epsilon\) 后取极限。在球面上
\(|v-Y|^2=(1-\epsilon)|v-u|^2+\epsilon^2\)，镜像距离平方再多 \(2\epsilon |v-u|^2\)。对热核差用 \(1-e^{-x}\le x\)，得半空间 Green 函数除以 \(\epsilon\) 至多 \(C|v-u|^{-2}\)，在三维球面可积。这证明了极限交换。

固定充分大的 A，设 \(X=(1-\tau/\beta)v_0\)，\(\tau\in[A,A+1]\)，\(|v_0+u|\le2/\sqrt\beta\)。则对充分大的 \(\beta\)，
\[
                 P_\beta(X,u)\ge Q_u(X)/2
                     \ge c\beta^{3/2}e^{-2\beta}.                   \tag{8}
\]
要核实第一步，令 \(d_1=|v-X|,d_2=|v-u|,D=|X-u|\)。在上述范围内
\(d_1+d_2-D\ge c\min(d_1,d_2)\)。
在 X 附近，用距离函数的切平面，
\(d_2-D\ge ((X-u)/D)\cdot(v-X)\)。
单位方向与 \(v_0\) 之差为 \(O(\beta^{-1/2})\)，且
\(v_0\cdot(v-X)=(1-|X|^2-d_1^2)/(2|X|)\)。
在 u 附近同理，用 \(u\cdot(v-u)=-d_2^2/2\)。远离两端由极限对径线段内部不碰球面及紧性得到。这里可先令 \(|X|\) 接近一并令 \(|v_0+u|\) 小于固定常数，故 c 可先于 A 选择。

在 \(d_1\le d_2\) 上，\(d_2\) 有固定正下界。用 \(P_\beta(X,v)\le Q_v(X)\)、\(1-X\cdot v\le d_1\)，以及按 \(d_1\) 积分的球面积元至多 \(C d_1^2\,dd_1\)，把修正项除以 \(Q_u(X)\) 后至多得
\(C\int_A^\infty (1+w)^{3/2}e^{-cw}\,dw/w\)。
在 \(d_2\le d_1\) 上改用 \(1-v\cdot u=d_2^2/2\)，同样的商至多
\(C\int_0^2(1+\beta d_2)^{3/2}e^{-c\beta d_2}\,dd_2=O(\beta^{-1})\)。
先定 A 再增大 \(\beta\)，两项之和至多一半。第二步由 (7) 和 \(D\le2\) 得到。

### 六条补路对齐与稀有反帽

Green 表示给
\[
 R^-=k\cdot u-W_a,\qquad
 W_a=\frac{\beta(|z_a|^2-1)}{g_{z_a}(u)}
               \int_{B^4}P_\beta(X,u)e^{\beta z_a\cdot X}\,dX .      \tag{9}
\]
这是对 \(g_{z_a}-w\) 用零边值 Green 核再取外法向导数，导数为负 Poisson 核。对 b 亦然。当 \(r\ge2\) 时两项 \(W_a,W_b\ge0\)，且由第 1 节，
\(E_u(W_a+W_b)=2E_u(k\cdot u)\)。故
\[
 E_u Y\ge E_u W_aW_b-2r^2\ge E_u W_aW_b-32 .
\]
当 \(r<2\) 时无须判断条件符号。该事件在 y 镜面内可测，将它乘入一臂后作反射平方，得 \(E[{\bf1}_{r<2}Y]\ge0\)。这一步排除了原场平均中的负抵消。

六面亏量 \(\sum(1-p)\) 的期望至多 \(9/\beta\)。所以有概率至少一半，六条补路收在某个单位 e 的帽 \(v\cdot e\ge1-18/\beta\) 内。确实在亏量不超过 \(18/\beta\) 的原场上可取旧的中心边作 e，存在这样的 e 只由补路决定。此时 \(r\ge2\)。重新对 u 积分，限制 \(|u+e|\le1/\sqrt\beta\)，并在 (9) 限制 \(|v_0-e|\le1/\sqrt\beta\) 及 (8) 的径向壳层。球面积与球壳体积依次为 \(\asymp\beta^{-3/2},\asymp\beta^{-5/2}\)。由单位向量的弦长公式，
\(z_a\cdot X\ge5-C_A/\beta\)，\(z_a\cdot u\le-5+C/\beta\)，b 同样。故由 (8)–(9)，
\[
 W_a,W_b\ \ge\
 c\beta\,e^{5\beta}\beta^{-5/2}\beta^{3/2}e^{-2\beta}e^{5\beta}
 \ge c'e^{8\beta}.
\]
该反帽的条件概率至少
\(c\beta^{-3/2}e^{-6\beta}/Z(6\beta)\ge c'e^{-12\beta}\)。
由以上非负性及常数损失得到 \(EY\ge c e^{4\beta}-32\)。在反帽上两项 \(R^\pm\le-c e^{8\beta}\)，故对 \(q\ge1\)，
\(E|Y|^q\ge c_q e^{(16q-12)\beta}\)。结合 (5)–(6) 得 (1)。全对齐的确定背景只是下节程序的对照，真实下端用到了对齐帽的原场概率。

## 5　实谱矩、两轴和空间带

沿 y 传递，写 \({\sf T}=M K M\)，在物理子空间取迹，\({\sf B}\) 是一步乘 p 的插入，\({\sf A}=M^{-1}DM\)。按[光滑核心及谱矩](seed16-proof.md)的记号，\({\sf T}{\sf A}={\sf A}^*{\sf T}={\sf B}\)。在起片插入 \(R^+\) 的核正是 \({\sf A}{\sf T}-{\sf B}\)，因为两份 M 给了中心边完整的磁权。规范投影可在乘子外作，D 与左右作用交换。于是
\[
 G_\beta=\frac{\|({\sf A}{\sf T}-{\sf B}){\sf T}^{(L_y-2)/2}\|_{\rm HS}^2}
                 {\operatorname{Tr}{\sf T}^{L_y}}
   =\widetilde C(-1)-2\widetilde C(0)+\widetilde C(1),\qquad
 W_{ii}(\mathbb R_+)=G_\beta+2[\widetilde C(0)-\widetilde C(1)].        \tag{10}
\]
第二个等号可按输入本征值 \(t_j\)、输出 \(t_i\) 逐项核验，权为 \(t_j^{L_y-2}(t_j/t_i-1)^2|{\sf B}_{ij}|^2\) 除以热迹。虚拟的零距 \(\widetilde C(0)\) 与同一张实面读两次有接触差。

这里给传播加权上端的另一个推法。对选定电面，将该电边的卷积按球谐次数 l 分拆，每项与其余正核取张量积、作合同并与其余原转移幂取迹，归一得概率 \(q_l\)。令
\[
 d_l=l/\beta+I_{l+2}(\beta)/I_{l+1}(\beta),\qquad
 H(p)=3\beta p-\beta^2(1-p^2).
\]
有 \(E_q d_l=Ep,\ E_q d_l^2=\widetilde C(0)\)。将 \(-\Delta_{S^3}\) 作用两次于单边电核，其本征值乘 \([l(l+2)]^2\)。从另一面直接求导，得
\[
 E_q\!\left\{[l(l+2)]^2\right\}=
 E\{H^2+3pH'-(1-p^2)(H''+2\beta H')\}=O(\beta^2).
\]
右端用第 2 节单面矩界。相邻比的 Gamma 比较给下端，令 \(v=I_{l+2}/I_{l+1}\)，用 \(0\le v'=1-v^2-(2l+3)v/\beta\) 给上端，故
\[
 1-\frac{3}{2\beta}\le d_l\le
       \sqrt{1+((l+3/2)/\beta)^2}-\frac{3}{2\beta}.
\]
所以 \(E_q(d_l-1)^2\le C/\beta^2\)。特别地
\[
 |N_{ii}|=|E(1-p)^2-E_q(1-d_l)^2|\le C/\beta^2,\quad
 0\le\int\frac{dW_{ii}(s)}{s+4}
 \le\widetilde C(0)-\widetilde C(1)
 \le E_q(1-d_l)^2\le C/\beta^2 .                                    \tag{11}
\]
最后一个比较使用 \(E[(1-p_0)(1-p_1)]\ge0\)。中间比较对每对本征值成立，令 \(x\in(0,1)\) 是小与大之比，则两侧配对权之比为
\((1-x^{L_y})/[(1+x)(1-x^{L_y-1})]\le1\)，简并项相消。由 (1)、(10)–(11)，\(W_{ii}\) 的总质量为 \(\Theta(e^{4\beta})\)。再接[同组第 5 节不同边的交乘](seed17-explore.md)，每行最多四项 \(O(\beta^{21/2}e^{2\beta})\)。故在平行 z 边的整张系数空间上
\[
                   c e^{4\beta} I\preceq W_{\rm tot}
                              \preceq C e^{4\beta} I.               \tag{12}
\]

例如只在 x 线上做单位 Fourier 变换，对任意一组频率 B，\(\rho=|B|/L_x\)，任意 \(R\ge0\)，由非负性、归一迹与 (11)–(12)，
\[
 \frac1{L_x}\sum_{\theta\in B} W_\theta([0,R])
     \le \min\{C\rho e^{4\beta},\,C(R+4)/\beta^2\},\quad
 \frac1{L_x}\sum_{\theta\in B} W_\theta((R,\infty))
     \ge c\rho e^{4\beta}-C(R+4)/\beta^2 .
\]
固定正宽度频带上的裸质量集中到大谱比。把归一迹界直接套给每个离散频点会漏掉带宽。若 \(\theta\ne0\)，另由 x 磁转移的正谱几何和对 \(\Delta=p_0-p_{-1}\) 得
\[
 \int\frac{dW_\theta(s)}{s+4}
   \le \tfrac12 E|\Delta_\theta|^2-N_{ii}
   \le \frac{C}{\beta^2|\sin(\theta/2)|}.
\]
第一步为 (11) 的逐谱对比较经合同，接触项只在同一边。第二步用每对 x 本征值的非零频与等位读数之比不超过
\((1-x^2)/(1-2x\cos\theta+x^2)\le1/|\sin(\theta/2)|\)。
此处 x 表示本征值比。零频不能使用这个磁轴分母。以上各式在原有限热圆成立，格上时间真空所需的有界局域读数和一致二次型界可先固定空间盒再令普通时间圆增长。

## 6　指定格族和原始来源

核对固定提交 3456e5e 的[存在性见证](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L17-L25)，其中采用 fundedRun 的 family 和 Makes。[格族日程](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L79)与[格距、对数尺度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L117)给 \(a_m=D_m^{-1}\)，\(L_x=P_pD_m\ge4/a_m\)。[原裸端点](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L33-L45)为 \(C.\mathrm{path}.\beta(N,p,N)\)，[接口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L19-L30)采用同一组参数。[zeroUp_bound](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L29)给每个充分大的 m 上对全部 \(N\ge m,p\) 一致的斜率，取 \(N=m\)。[颜色内积](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L71-L75)、[三个括号](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Examples/SU2.lean#L48-L52)和[Casimir 定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184)在基本表示给 \(C_A=8\)，因此
\[
 \frac{\beta_{m,p}}{\log(1/a_m)}\longrightarrow\frac{11}{3\pi^2},\qquad
 \frac{e^{4\beta_{m,p}}}{L_x^2}\le
     a_m^{\,2-44/(3\pi^2)+o(1)},\quad
 2-44/(3\pi^2)=0.5139559732\ldots
\]
该结论适用于此格族和子列，也允许固定次 \(\beta\) 幂的额外因子。单个 \(L_x^{-1}\) 在固定物理周期时付不起这一指数。没有用对数首项替代有界加性误差，也没有将任意实验温标视作指定运行。

其他外部材料的实际用途如下。公开方法的两家公司材料复用本轮日期内的原文缓存。

* [Lüscher 正转移命题 1](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7)与 [Meyer 式 (7)–(8)](https://bib-pubdb1.desy.de/record/80608/files/hmeyer1.pdf#page=3)分别提供规范投影下的正转移和磁、电两种插入位置。本文用 z 切口减弱作用，y 轴表示谱矩，x 轴比较非零频。在同一有限周期积分中改变切法，无须先把一个方向的真空等同于另一个方向的真空。
* [Disertori、Spencer、Zirnbauer §5.1 的 (5.1)–(5.4)](https://arxiv.org/pdf/0901.1652#page=15)在超对称双曲模型中先保持完整归一，再积掉辅助场以控制带修正的矩。该模型的 Q 对称给配分为一，Wilson 作用没有这里使用的 Q 对称。最小反向检验是单面独立 Haar 积分 \(Z(\beta)=2I_1(\beta)/\beta>1\)。本文 (3)–(5) 用正算子序记录修改后的真实归一，不能把 (4) 的期望随手置一。
* [OpenAI 公开 O(4) 原稿的转移核与迹](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L12-L35)先分离两侧乘子和球面正核，再比较迹。此处对每个球谐本征值单独比较后作规范合同。普通幂级数正性本身不给除以 Z 后的单调性，需补第 2 节的相邻比论证。二维模型的质量结论未移用。
* [Anthropic 对公开求解过程的说明](https://www.anthropic.com/research/claude-black-hole-physics)及[无自旋模自举原稿](https://hexagonmath.org/pdf/2611.00174v1#page=2)把可证界和所用方法本身的最优性分开。这里用正上界、确定背景反向试验、真律下对齐事件三个层次，最后只判定特定单边修正和裸负一步矩的成本。第 1 节的唯一性也只限逐环境、逐另一臂精确配对的类别。

## 7　最小离线复算

[独立程序](seed17-sources.py)用 Python 和 mpmath，在 \(k=4e,\ a=b=e\) 上计算，令 \(x=e\cdot u\)。按第二类 Chebyshev 多项式展开
\[
 c_l=2(l+1)I_{l+1}(5\beta)/(5\beta),\qquad
 L_l=d_l c_l-(c_{l-1}+c_{l+1})/2,\quad c_{-1}=0.
\]
以 Clenshaw 递推求 \(L(x)\)，归一球面积作 Gauss 求积。对 \(j=0,1,2,4\) 的矩，积函数为
\(e^{(6-5j)\beta x}L(x)^j/Z(6\beta)\)。
前两项检验质量一和修正均值零。独立增加精度、截断阶及节点数，七档的相对复算差均低于 \(10^{-24}\)。

| \(\beta\) | \(e^{-4\beta}E_uR^2\) | \(e^{-20\beta}E_u R^4\) | \(e^{-12\beta}\operatorname{Var}_u(R^2)/(E_uR^2)^2\) |
|---:|---:|---:|---:|
| 2.299188 | .006309126 | .000001236537 | .03106481 |
| 2.510363 | .005876344 | .000001206439 | .03493741 |
| 4 | .006226938 | .000001703839 | .04394196 |
| 8 | .009977292 | .000004399175 | .04419222 |
| 16 | .01321937 | .000007348730 | .04205243 |

在此背景 \(\Delta=0\)，同时 \(E_u R^2\) 快速增长。这一反向对照直接排除用同点面差方差按固定倍数逐环境控制该修正。表中数值是条件积分的高精度诊断，解析的体积一致陈述由第 2–5 节给出。

# 第 235 轮　原片缺口的每键信息、外壳厚度和接缝代价

2026-12-27，主稿 ANC。[全轮入口](math_tools/handoffs/2026-12-15/physical-anchor235/INPUT.md) · [原律换边 NSH](math_tools/handoffs/2026-12-15/physical-scaleheat235/README.md) · [稀疏读数 DOB](math_tools/handoffs/2026-12-15/physical-observable235/README.md) · [缺口 MTX](math_tools/handoffs/2026-12-15/physical-mouth234/README.md)

给定原片上缺口的两肩，再给外围一圈原键，平均能多知道多少？先求原四维基本表示 \(SU(2)\) Wilson 律下的**每键**答案。下文的主等式不要求质量隙，不要求真实高斯场，也不用 S1 支的谱假设。

取 \(h=d+1\)，\(d\) 是小框法向的裸格半宽。令
\[
 \langle f\rangle_\theta=\pi^{-3}\int_{[0,\pi]^3} f(\theta)\,d^3\theta,\quad
 s=\sum_{i=1}^3(2-2\cos\theta_i),\quad
 \kappa=2\operatorname{arsinh}(\sqrt{s}/2).
\]
定义
\[
 c_*=\tfrac23\log(2\pi^2)-\log(2\pi {\rm e})
                  +\tfrac12\langle\log(s+4)\rangle_\theta,\qquad
 J(h)=\langle\log\coth(h\kappa)\rangle_\theta,\quad J(\infty)=0.   \tag{ANC1}
\]
按概率 Haar 的对数密度，记 \(n=|G|\)。对任意整数 \(d\ge1\) 一致有
\[
 \boxed{\quad
 n^{-1}E\log p(G\mid A,S)=\log\beta+c_*+J(h)+O(\beta^{-1/520}),\qquad
 n^{-1}I(G:S\mid A)=J(h)+O(\beta^{-1/520}).
 \quad}                                                       \tag{ANC2}
\]
两项中各自的随机读数 \(n^{-1}\log p(G\mid A,S)\)、\(n^{-1}i(G:S\mid A)\) 与右侧主项的**一范**差为 \(O(\beta^{-1/1040})\)。不读 \(S\) 即取 \(h=\infty\)。特别
\[
 h^3 J(h)\longrightarrow\pi^2/384 .
                                                                    \tag{ANC3}
\]
由此在 \(1\ll h\ll\beta^{1/1560}\) 有 \(I(G:S\mid A)\sim n\pi^2/(384h^3)\)。固定 \(h\) 的正损失与任意 \(h\to\infty\) 的每键趋零严格分开。误差不能乘 \(n\) 后当作有界，尤其不能将 ANC3 延推到 \(h\asymp k\)。第 234 轮检验的正是后一宽度上**整段**原量的上尾。

## 1　原场、壳与块

沿 [MTX §1](math_tools/handoffs/2026-12-15/physical-mouth234/README.md)。普通四周期 \((t,x,y,z)=(4,4,8,32)k\)，各正键独立概率 Haar 作底，反向取逆，每个正面权 \(\exp[-\beta(1-\Re U_p)]\)，\(\Re\) 是实半迹。全时间键、点规、Gauss 普通迹和重数不动。取 \(\beta\to\infty,\ \beta=O(\log k)\)。在 \(t=0,\ 0<a<b<2k\) 三段格长各与 \(k\) 同阶。令 \(\ell=b-a,\ M=(8k)(32k)\)。

* \(G\) 读 \(a\le x<b\) 的 \(x\) 正键与 \(a<x<b\) 的 \(y,z\) 正键，\(n=(3\ell-2)M\)。
* \(K\) 取起点在 \(a-d\le x\le b+d,\ |t|\le d\) 的全部正键，\(d\) 可随格变，离两头 \(0,2k\) 留至少两格。\(A\) 取 \(K\) 内 \(t=0\) 这行的 \(x,y,z\) 正键扣 \(G\)。\(S\) 是在 \(K\) 外与 \(K\) 共面的全部正键。各处绕满 \(y,z\)。
* 两张外片在 \(t=\pm h\)，其正对缺口的切向面可由 \(S\) 读出。负侧还给了从 \(-h\) 起的时间键。构造位移时只用起点为 \(t=-1,0\) 的时间键。这两排在 \(d\ge1\) 时均未给出，所有缺口内顶点可自由规变。若 \(d=0\)，负侧时间键直接读到中央片，见 §6。

以下各均值都在这张真圆上取。增给的资料须在同一联合律下积分。没有固定任意边界后的逐配置弱耦合结论。若接物理分支，先定有限物理菜单、余量、阈值及取整，再取共同晚外盒和各盒自己的细格，随后增物理层 \(u_j=2^ju_0,\ k=u_j d_N\)，管长最后，标记截断按 [WLV3](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 后送。这里另验的薄框允许 \(d/k\to0\)，不改变 MTX1 的假设。

### 1.1　实际读序

为便于复核，取
\[
 R=\lfloor\beta^{1/130}\rfloor,\qquad H_0=\lceil\sqrt R\rceil,
 \quad H=\min(h,H_0),\qquad \varepsilon=R^{-1/2}.                \tag{ANC4}
\]
不读外壳时 \(H=H_0\)。这些选取只用于给出一个统一误差。先读全部 \(x\) 键。前 \(\ell-1\) 层在已知资料下独立 Haar，沿 \(x\) 用缺口内部点规从固定左端逐点消去即可。最后 \(M\) 根逐键密度上限 \(C(1+\beta)^{3/2}\)，因为它们是 [DLG6](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md) 的条件混合。再按 \(x\) 递增，每段 \(R\) 层，横向两圈各切成不回绕的 \(R\) 点组，仅用每个 \(R\times R\) 开方上的内横键，块底的横键已知。正好有
\[
 D_0=\lfloor(\ell-1)/R\rfloor\lfloor8k/R\rfloor\lfloor32k/R\rfloor
\]
个整块，每块实维 \(m=6R^2(R-1)\)，\(D_0m/(2n)=1+O(R^{-1}+R/k)\)。余下横键给在最后，数目 \(O(n/R+nR/k)\)，逐键仍用 DLG6。

### 1.2　切向坐标

在一块上沿 [DLG7–16](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md) 取法向 \(t\)、纵向 \(x\)。从块底一角沿两横轴到横址，再沿实得 \(x\) 键到纵址，从那里沿时间直线到各层。记从根走到顶点 \(j\) 的积为 \(g_j\)，\(\widetilde U_{jl}=g_jU_{jl}g_l^{-1}\)。中央层的标架给定前缀后已知。每根待测横边用搬回值右乘同址底边的搬回逆得 \(q\)，取
\[
 Y=2\sqrt\beta\,\Im q/(1+\Re q),\qquad
 J_{\rm Haar}(Y)=\frac{(1+|Y|^2/(4\beta))^{-3}}{2\pi^2\beta^{3/2}} .
                                                                    \tag{ANC5}
\]
下文 \(Y\) 也指整块向量。底层为零。由 DLG7–8，\(E|Y_{\rm edge}|^2\le CR^2\)，立体图极点截断的二阶余量超多项式小。

取带零底的纵差 \(T\)，横向开方外导数 \(d_\Gamma\)，置 \(\mathcal D=(T,d_\Gamma)\)，\(f\) 在纵横面为零，在各层横面重复 \(\sqrt\beta\) 乘搬回底面虚部，\(\mu=-(\mathcal D^*\mathcal D)^{-1}\mathcal D^*f\)。用 \(v_i\) 表 DLG16 的实正交基，\(X_i=\langle v_i,Y-\mu\rangle\)。令 \(w=2-2\cos((2j+1)\pi/(2R+1))\)，\(0\le j<R\)，横向两频为 \(\pi k_1/R,\pi k_2/R\)，\(q_\perp=4-2\cos(\pi k_1/R)-2\cos(\pi k_2/R)\)，\(s=w+q_\perp\)。两族各三色，
\[
 a_i=\|\mathcal D v_i\|^2=
 \begin{cases}
 w,&0\le k_1,k_2<R,\ (k_1,k_2)\ne(0,0),\\
 s,&1\le k_1,k_2<R .
 \end{cases}
\]
给 \(v_i\) 添零纵分量成切向一形式 \(V\)，分为梯度 \(V_\parallel=d_{\rm tan}\psi\) 与 \(V_\perp\)。第一族的 \(\psi=\sqrt{q_\perp}\,u\phi/s\)，\(u,\phi\) 为纵、横点单位列，底行零。第二族 \(\psi=0\)。有
\[
 \|V_\perp\|^2=a_i/s,\quad \|d_{\rm tan}V_\perp\|^2=a_i,\qquad
 \|V_\parallel\|_\infty+\|V_\perp\|_\infty+
       \sqrt s\|\psi\|_\infty\le C R^{-3/2}.                      \tag{ANC6}
\]
一形式内边从底到顶作纵差，切向面包括起于块底的纵横面，横面只计 \(1,\ldots,R\)。

## 2　真实条件熵的上端

此节上控的是对数密度均值，亦即相对于概率 Haar 的相对熵。记
\[
 \rho=\sqrt{s(s+4)},\quad z_l=\frac{\sinh((H-|l|)\kappa)}{\sinh(H\kappa)}
       \quad(|l|\le H),\qquad
 b_{i,H}=\frac{a_i}{s}\rho\coth(H\kappa).
\]
取搬回架上的实四维一形式 \(B\)，其切向部为
\[
 B_l^{\rm tan}= z_l V_\perp+{\bf1}_{l=0}d_{\rm tan}\psi,\qquad
 B^{\rm time}=d_{\rm time}({\bf1}_{l=0}\psi).                   \tag{ANC7}
\]
零延到盒外。时间差取终点减起点。切向部在中央层恰为 \(V\)，所有已读键不动。时间键只用起于 \(-1,0\) 的两排，\(H\ge2\)。对每个单色基，时间两排都只用这一颜色的倍数。在开方内梯度整项的旋度为零，横向剩项由
\[
 \sum_{l=-H}^{H-1}(z_{l+1}-z_l)^2+s\sum_{l=-H}^{H}z_l^2
   =s+2-2z_1=\rho\coth(H\kappa)
\]
给出，因为在 \(l\ne0,\pm H\) 满足二阶递推。横向与纵向的外沿每层至多 \(CR^2\) 张面，时间分量只落两层。由 ANC6
\[
 \|dB\|^2\le b_{i,H}+C(H/R+1/(Rs)),\quad
 \|B\|^2\le C(H+1/s),\quad \|B\|_\infty\le C R^{-1/2}.             \tag{ANC8}
\]
外沿的费用必须包含 \(\psi\) 自身，不能只取其一阶差。

### 2.1　时间键带动标架

令 \(V_B U_e=\beta^{-1/2}\operatorname{Ad}(g_{\rm start}^{-1})B_e U_e\)。正时间侧第一根的左乘轴由中央标架给定，负侧第一根等价为以中央标架给定轴右乘。其余活动键的轴只依赖未动的底层、中央纵键和时间路径，故总散度为零。沿此流各离层标架至多经过一根活动时间键。对数速度不超过 \(C\|B\|_\infty/\sqrt\beta\)。令 \(\mathcal S\) 为含 \(\beta\) 的完整作用，则
\[
 E(V_B\mathcal S)^2=E V_B^2\mathcal S
 \le\|dB\|^2+\frac{C}{\sqrt\beta}
       (R^2\|B\|^2+\|B\|_\infty\|B\|_1).                         \tag{ANC9}
\]
具体地，在给定构形先按冻结的轴求二阶项，以 [DLG12](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md) 逐面替单位元。实际二阶导再加一次轴变化与一阶力配对。每根轴的额外导数是标架速度与该轴的李括号，含两份缩放后至多 \(C\|B\|_\infty|B_e|/\beta\)。六面原力的一阶绝对矩至多 \(C\sqrt\beta\)，给第二项。负侧用固定右轴时这根边本身没有额外导数。对本稿选用的单色列，\(\psi\) 和 \(B_e\) 共一色轴，两边标架从中央角出发的左速度都等于 \(-\psi/\sqrt\beta\)。这时交换子逐根为零，可将 ANC9 的末项删去。这里没有条件化替面矩。

给当前资料 \(D\)（含前缀及所选壳），沿中央块按 \(v_i\) 取缩放左导，原 Haar 条件得分为 \(-E[V_B\mathcal S\mid D,U_{\rm block}]\)。这是对所有未读边分部，含两排时间键。转欧氏得分按 DLG14–15 至多多付二范 \(CR^{5/2}/\sqrt\beta\)。因为 \(s\gtrsim R^{-2}\)，ANC8–9 的全部额外代价可用同一个绝对 \(C\) 写成
\[
 E|\partial_{v_i}\log p(Y\mid D)|^2\le
       U_i=b_{i,H}+C(R^{-1/2}+1/(Rs)).                           \tag{ANC10}
\]
取格上真实联合均值，\(D\) 在两种传递中一致。逐 \(i\) 合用高斯熵式 DLG24 得
\[
 -E\log p(Y\mid D)\ge \tfrac m2\log(2\pi {\rm e})
                           -\tfrac12\sum_i\log U_i .             \tag{ANC11}
\]

### 2.2　频率平均与常数

对每族用 \(w_j\gtrsim((j+1)/R)^2\) 及 \(b_{i,H}\ge a_i\ge w_j\)，有
\[
 \frac1m\sum_i\log\frac{U_i}{b_{i,H}}\le
 R^{-1}\sum_{j<R} \log(1+C R^{-1/2}/w_j+C R^{-1}/w_j^2)
 \le C R^{-1/4}.                                              \tag{ANC12}
\]
最后可在 \(j+1\asymp R^{3/4}\) 分段，用 \(\int_0^\infty\log(1+u^{-2})du<\infty\)。两族共用频率上
\[
 b_{1,H}b_{2,H}=w_j(s+4)\coth^2(H\kappa),\qquad
 \prod_{j<R} w_j=\det(T^*T)=1 .
\]
轴边缘只有 \(O(R)\) 条纵频列，每列对数绝对和 \(O(R)\)，用 \(w_j\le b_{i,H}\le s+2\)。对三维积分，\(|\partial_\kappa\log\coth(H\kappa)|=2H/\sinh(2H\kappa)\le1/\kappa\)。原点一格单独直接积，余下的 \(C/|\theta|\) 导数可和，网格误差 \(O(1/R)\)，对 \(H\) 一致。可得
\[
 m^{-1}\sum_i\log b_{i,H}
       =\tfrac12\langle\log(s+4)\rangle_\theta+J(H)+O(1/R).      \tag{ANC13}
\]
因 \(\kappa\gtrsim|\theta|\)，换尺度 \(\theta\mapsto h\theta\) 用控制收敛，
\[
 h^3J(h)\to (2\pi^2)^{-1}\int_0^\infty r^2\log\coth r\,dr
       =(4\pi^2)^{-1}\sum_{j\ge1,\ j\ {\rm odd}}j^{-4}=\pi^2/384.
\]
第二步按奇幂正项展开。由此 \(J(H)=J(h)+O(R^{-3/2})\)。ANC5 的负对数平均为 \(\tfrac32\log\beta+\log(2\pi^2)+O(R^2/\beta)\)。结合各块维数、余键的密度界，ANC11 给
\[
 n^{-1}E\log p(G\mid A,S)\le\log\beta+c_*+J(h)+C R^{-1/4}.      \tag{ANC14}
\]
若只给 \(A\)，同理得 \(J(\infty)=0\) 的版本。块间可任意相关，以上按链式相加。

## 3　两张外片能达到同一上端

这里构造一张实际可归一的比较律。先核在真实原场上计算预测二次损失所需的矩，不对高维真分布作高斯假设。

### 3.1　同一局部架上的协方差

仅当给 \(S\) 且 \(h\le H_0\) 时取 \(l,l'\in\{0,\pm h\}\)，使用中心块和 \(t=\pm h\) 的平移块，其余情形只用 \(l=l'=0\)。将所有切向正面按块内路线共根，记 \(B_l=\sqrt\beta\Im\widetilde U_p\) 的三色列，\(l=0,\pm h\)。在外片从中央块底角沿 \(t\) 走到对应角，再走该层同式切向路。将同一面的两种 \(O(R)\) 长坐标搬法互换，二范代价 \(O(R^2/\sqrt\beta)\)，由 DLG5 及换路填面。对给定实色，任两坐标协方差满足
\[
 E B_l(p)B_{l'}(p') =
   [d_1 d_1^*\Delta^{-1}]_{(l,p),(l',p')}+O(\beta^{-1/40}),       \tag{ANC15}
\]
右侧为无限四维格的二形式投影乘子，零频值任取。单色均值零，由共同根 Haar 共轭。说明 [NT44](math_tools/handoffs/2026-12-15/physical-torsion223/README.md) 的用法，因原式写同向面。以第一张面 \(f\) 的轴作最后直行方向，取 \(D=\lfloor\beta^{1/10}\rfloor\)，\(L_D=\sum_{j<D}(1-\Delta/16)^j/16,\ v=d_1^*L_D e_f\)。由该节第一步的立方恒等式和 [DX8–11](math_tools/handoffs/2026-12-15/physical-defect159/README.md) 同轴反射，
\[
 \|B(f)-\langle B,d_1 v\rangle\|_2
       \le C(D^{-1/4}+D^3/\sqrt\beta).
\]
这一步完全不读第二张面。第二步把 \(v/\sqrt\beta\) 搬回逐根分部，试函数可取任意另一张面 \(B(p')\)。四边的一阶导给有向和 \((d_1v)_{p'}\)；搬路导数、换角、散度及替面误差分别至多 \(C(D+D^2)\|v\|_1/\sqrt\beta\)，\(\|v\|_1\le CD\)。只要两面在 \(O(D)\) 内，费用与第二个方向无关。该处原根移至本块共同根用上述换路和共同三色旋转，单色期望等于点积期望的三分之一。剩下的投影乘懒步 \(D\) 次，每一矩阵元绝对值至多懒步返原点概率 \(O(D^{-2})\)，由逐频算子范数即可。此即 ANC15。凡两面权的二范均为一，双和误差至多 \(C R^3\beta^{-1/40}=O(R^{-1/4})\)。

对切向面，积分时间频率后投影在间距 \(l\) 的乘子为
\[
 \frac{\exp(-|l|\kappa)}{\rho}\,D_\theta D_\theta^*,             \tag{ANC16}
\]
其中 \(D_\theta\) 为三维从边到面的旋度。此式来自 \(s+2-2\cos p\) 的一维逆，\(s=0\) 处乘子整体连续取零，时间递推与源强一给出系数 \(1/\rho\)。

令 \(z_i=\mathcal Dv_i/\sqrt{a_i}\)，在三维格零延，\(C_{i,l}=\langle z_i,B_l\rangle\)，\(z_i\) 在其切向面实正交。它满足
\[
 \|(\Delta_3-s_i)z_i\|^2+\|d_{2,3}z_i\|^2\le C/R .              \tag{ANC17}
\]
纵差第 \(j\) 行对应起点在块底加 \(j-1\) 的纵横面，横差第 \(j\) 行对应块底加 \(j\) 的横面。内点由 \(d^2=0\) 与驻波方程。边缘有 \(O(R^2)\) 项，纵差带 \(\sqrt{w}\)，横旋度在第一族为零、在第二族带 \(\sqrt{q_\perp}\)，除 \(\sqrt{a_i}\) 后各项仍为 \(O(R^{-3/2})\)。这里 \(d_{2,3}\) 从三维面到立方。

由 \(D_\theta D_\theta^*=sI-d_{2,3}^*d_{2,3}\)，非闭部分的二次型误差不超过 \(\tfrac12\|d_{2,3}z_i\|\,\|z_i\|\)。函数 \(\sqrt{s/(s+4)}\exp(-|l|\kappa)\) 对 \(\sqrt{s}\) 一致 Lipschitz，因 \((1+|l|\sqrt s)e^{-c|l|\sqrt s}\) 有界。用 \(|\sqrt s-\sqrt{s_i}|\le\sqrt{|s-s_i|}\) 得
\[
 E C_{i,l} C_{i,l'} =
     (s_i/\rho_i)\exp(-|l-l'|\kappa_i)+O(R^{-1/4}).             \tag{ANC18}
\]
这一步未用各模的独立性或条件版本的 NT44。

### 3.2　有限组标架和正预测律

由 DLG8–10 的逐面线性化，
\[
 \|C_{i,0}-\sqrt{a_i}X_i\|_2
    \le C R^{9/2}/\sqrt\beta .                                 \tag{ANC19}
\]
这里用了 \(\mathcal D^*(\mathcal D\mu+f)=0\)。每个外片只差从中央角出发的一个时间柱积。选 \(S^3\) 上网径 \(R^{-2}\) 的预定网，每层至多 \(C R^6\) 个，逐块独立均匀选两份。给出网点时只读外片切向键便可算 \(\widehat C_{i,\pm h}\)。若选距真实柱积最近的点，二范误差至多 \(C R^{3/2}R^{-2}\)，用伴随 Lipschitz 和 DLG5。最近点只供证明，不参与盲选的采样。

对 \(h\le H_0\)，每块在 ANC5 中取独立一维高斯，精度 \(b_{i,h}\)，各 \(X_i\) 的均值定为
\[
 \xi_i=\frac{\widehat C_{i,h}+\widehat C_{i,-h}}
                  {2\sqrt{a_i}\cosh(h\kappa_i)} .              \tag{ANC20}
\]
若 \(h>H_0\) 或不给 \(S\)，取均值零和 \(b_{i,\infty}=a_i\rho_i/s_i\)。每次仍使用该次读到的底和全部纵键。余边包括全部 \(x\) 键用独立 Haar。记全网点向量为 \(j\)，所得正密度为 \(q_j\)（忽略零测极点），平均为 \(q_{\rm mix}\)。对固定前缀，立体坐标是逐键保定向或反定向正交变换后再投影；只取绝对 Jacobian。按读序构造保证全密度精确归一。

取最近点 \(j_*\) 时，令 \(r_i=e^{-h\kappa_i}\)。ANC18 中三个时刻的主项依次用 \(1,r_i,r_i^2\)，故预测残差
\[
 E\left(\sqrt{a_i}X_i-\sqrt{a_i}\xi_i\right)^2
  =\frac{s_i}{\rho_i}\frac{1-r_i^2}{1+r_i^2}+O(R^{-1/4}) .      \tag{ANC21}
\]
因为 \(1/(2\cosh(h\kappa_i))=r_i/(1+r_i^2)\)。不看外片取 \(r_i=0\)。注意 \(b_{i,h}/a_i\le(s_i+2)/s_i\)，而三维网格上 \(m^{-1}\sum_i s_i^{-1}\le C\)，按 \(s_i\lesssim z^2\) 点数比例至多 \(Cz^3\) 积尾即可。包括低频在内，故
\[
 E\sum_i b_{i,h}(X_i-\xi_i)^2=m(1+O(R^{-1/4}))                 \tag{ANC22}
\]
（不读外片时精度换成无穷距）。把 ANC13、22 和 ANC5 的对数体积合起来，
\[
 n^{-1}E\log q_{j_*}(G)=\log\beta+c_*+J(h)+O(R^{-1/4}) .
\]
因 \(\#\{j\}\le(C R^6)^{2D_0}\)，平均网点表 \(q_{\rm mix}\) 只需再付 \(O(D_0\log R)\)。相对熵非负与 ANC14 给 ANC2。还得到一个**不用内区配分函数**的逐块预测上界
\[
 E D(P(G\mid A,S)\Vert q_{\rm mix})\le C n R^{-1/4}.             \tag{ANC23}
\]
它只在给 \(S\) 时读两张平移片。用于 MTX2 的 \(b\) 必须取不给 \(S\) 的版本。两种用途不能混同。

### 3.3　对数密度的一范

给真条件律再附 \(j_*\)，所得联合与先均匀选 \(j\) 再按 \(q_j\) 生成的联合比较。因为 \(j_*\) 可能读到未报告的时间柱，对数密度比在平均上至多多付 \(\log\#\{j\}\)，故总 KL 为 \(O(nR^{-1/4})\)。参考联合下，所有块 ANC22 左侧不取期望的总和 \(Z\) 恰是自由度 \(mD_0\) 的卡方，记 \(mD_0=m_0\)。各步在自身的条件均值处中心化再缩放，因此该断言不要求底层彼此独立。对 \(0<t\le1/4\) 有
\[
 E_{\rm true}|Z-m_0|
 \le t^{-1}\big[D+\log2+C m_0 t^2\big]                         \tag{ANC24}
\]
由两侧指数矩和熵变分，\(D\) 为上述联合 KL。取 \(t=R^{-1/8}/4\)。对数密度比负部期望至多 \(1/{\rm e}\)，把 \(j_*\) 的后验对数取回时再付离散熵至多 \(\log\#\{j\}\)。用 ANC5、13 即得一范结论；两次分别取 \(A,S\) 和只取 \(A\)，再在同一构形相减。并未由两个期望主项相等推逐样本相消。

## 4　反向热路该付什么

在不读 \(S\) 的方案记 \(Q_A=q_\infty\)，可混入 \(e^{-n}\) 份整行 Haar 防止极点处密度为零。因高斯精度正，立体坐标发散处的零延拓光滑，混入后可在每一固定格上用热方程。只给 \(A\) 的上端可另用较大的 \(R=\lfloor\beta^{1/10}\rfloor\) 及 [DLG23–26](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md) 截低频精度表 \(Q_A^0\)。纵键和余边与 §1 相同。所有前缀符合 DLG4，给壳时另要求 \(d+1\ge\lceil\sqrt R\rceil\)。于是
\[
 E D(P(G\mid A)\Vert Q_A^0)\le Cn\beta^{-3/160},\qquad
 E D(P(G\mid A,S)\Vert Q_A^0)\le Cn\beta^{-3/160}                \tag{ANC25}
\]
第二式仅在该厚度下使用。热化前同样混入 \(e^{-n}\) 份整行 Haar，KL 增量至多 \(-\log(1-e^{-n})\)。此处和 ANC4 是两套独立的选参。

给任意只看 \(A\) 的光滑正试律 \(Q\)，令 \(q_s=e^{s\Delta}Q\)，\(b_s=\nabla\log q_s\)，\(p_s^+\) 从给 \(A,S\) 的真口律起热。用 [MTX20](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 的精确内校正，两者共用同一球面乘积热半群，真反向路径残差 \(W_Q\) 满足
\[
 \begin{aligned}
 E W_Q
 &=E\int_0^T\!\int p_s^+|\nabla\log p_s^+-b_s|^2\\
 &= I(G:S\mid A)+ E D(P(G\mid A)\Vert Q)- E D(p_T^+\Vert q_T),\\
 0&\le D(p_T^+\Vert q_T)\le Cne^{-6T},\quad T=\log(2+k).
 \end{aligned}                                                  \tag{ANC26}
\]
最后用两组任意起点平移热核的混合，联合凸性和单键 \(1+O(e^{-3T})\)。故给定 \(d\ge1\)，ANC25 第一式已经把 MTX29 的 \(n\log\beta\) 主价压到 \(n[J(d+1)+O(\beta^{-1/520})]\)。在正物理宽上用 ANC25 第二式甚至只付 \(Cn\beta^{-3/160}\)。这是读数侧 \(b_s\) 与精确校正的结果，尚未控制求精确内校正的运算量。在同一历史可调用 [DAL14–22](math_tools/handoffs/2026-12-15/physical-arealaw231/README.md) 时，真互信息本身另有交面上端，见 §6。

## 5　相邻段独立生成的必要共享量

即使允许读 \(A\)，还须防止试律本身引入大量接缝。下列结果允许任意 \(1\le c<\ell\) 个预定内切点，\(d\ge1\)。单元 \(j=a,\ldots,b-1\) 含起点在 \(x=j\) 的全部 \(G\) 边。把单元按顺序分成 \(c+1\) 个非空段，奇数段合在一栏，偶数段合在另一栏。记
\[
 \mathfrak m=c(M-1),\qquad D_{\rm cut}=\tfrac32\mathfrak m\log\beta .
\]
对每个 \(A\) 允许任意归一密度 \(Q\) 的两栏普通实秩至多 \(r\)，或允许 \(Q=\|W\|_{\rm aux}^2\)，其中 \(W\) 在两栏分别带任意局部辅助 Hilbert 空间，跨栏 Schmidt 秩至多 \(r\)。第一类允许有符号分解，输出本身须为概率密度。第二类不能在取模之前跨栏联合后选。记 \(p_+=p(G\mid A,S)\) 或 \(p(G\mid A)\)，结论为
\[
 \boxed{\quad
 \inf_Q E\log(p_+/Q)= [D_{\rm cut}-\log r]_+ + O(n+\log(2+\beta)).
 \quad}                                                       \tag{ANC27}
\]
下端误差只需 \(O(\mathfrak m)\)，若分子是 \(p(G\mid A,S)\)，则下端允许 \(Q\) 额外读 \(S\)。分子只给 \(A\) 时，试律也只给 \(A\)。否则同一构形上的对数比还须扣去 \(i(G:S\mid A)\)。上端用真正的**全部段**乘积混合，非负项不超过 \(r\)。所以平均段长 \(\ell/(c+1)=o(\log\beta)\) 时，对任意 \(r\) 都确定到 \(o(D_{\rm cut})\) 加性误差。长段仍有同一下端。上端构造可用真实单段律，不断言低计算量。

### 5.1　每个共享顶点的一个框架

每个切点 \(j\) 在 \(y,z\) 环面选同一棵顶点生成树。对于正树边 \(e\)，取新段的 \(R_e=U_e(j)\) 和旧段同向三边绕路 \(L_e\)（沿 \(-x\) 到 \(j-1\)，横走一边，再沿 \(+x\) 回来）。仅在 \(j=a+1\) 时，缺的底边从 \(A\) 读。故 \(1-\Re L_e R_e^{-1}\) 是一张真实 \(xy\) 或 \(xz\) 面损失。

每个切点的逐点规变在两栏均只将各自的路积作树边变换。其余切点的路径即便经过这里，也只在路径内部经过，规变恰相消。给 \(A\) 或 \(A,S\)，这些变换全自由。因此在每栏真边缘上，该栏的 \(\mathfrak m\) 个路积恰为独立 Haar。固定树根规变，向外解其余各点即可。同一断言适用于**每段**两头收到的全部树边。只在各自边缘上作此陈述，同一原场的两栏并不独立。

取 \(R_0\) 为两栏真边缘的乘积，\(D_p=\sum_e(1-\Re L_e R_e^{-1})\)，\(z_\beta=\int e^{-\beta(1-\Re u)}du\)。则
\[
 E_{R_0}e^{-\beta D_p}=z_\beta^{\mathfrak m},\qquad
 E_P e^{\beta D_p/2}\le 2^{3\mathfrak m/2},\qquad
 -\log z_\beta=\tfrac32\log\beta+O(1).                           \tag{ANC28}
\]
中式用 [DX6](math_tools/handoffs/2026-12-15/physical-defect159/README.md) 在原普通圆上同时减这批面的权。末式可在单位元附近用三球径向积分。给定 \(A,S\)（或只给 \(A\)）后 \(e^{-\beta D_p}/z_\beta^{\mathfrak m}\) 是 \(R_0\) 上归一的密度，故 \(E_P\log(p_+/R_0)\ge D_{\rm cut}-C\mathfrak m\)。下尾亦有指数界。

### 5.2　不需平方秩的下端

两类试律都有概率密度 \(q_1,q_2\) 使 \(Q\le r q_1 q_2\)。对普通秩情形按第一栏边缘归一各行。其余条件行在 \(L^1\) 中的本质值域闭包是至多 \(r\) 维空间的紧子集。于其线性包的某基底下取绝对行列式最大的一组行 \(v_i\)。逐列替换表明每个坐标绝对值至多一，故每行逐点至多 \(\sum_i v_i\)（按 \(L^1\) 等价类）。这些行都是概率密度。可直接逐给值用此结论积分，以下常数与选基无关。对带辅助情形，把右 Schmidt 单位列记 \(b_i(y)\)。逐点 Cauchy 给 \(Q(x,y)\le Q_1(x)\sum_i\|b_i(y)\|^2\)，\(Q_1\) 为第一栏边缘。这也涵盖任意 \(r\) 项非负乘积混合。对 \(\sum_i \alpha_i f_i g_i\) 可取 \(W=\sum_i\sqrt{\alpha_i}(\sqrt{f_i}\otimes|i\rangle)\otimes(\sqrt{g_i}\otimes|i\rangle)\)，辅助列取标准正交基。

在真两栏联合上取 Cauchy，
\[
 E_P\sqrt{Q/R_0}\le\sqrt r,\qquad
 E_P\log(Q/R_0)\le\log r .
\]
合 ANC28 得 ANC27 下端，并对任何 \(v>0\) 有
\[
 P\{\log(p_+/Q)<D_{\rm cut}-C\mathfrak m-\log r-5v\}\le3e^{-v}.  \tag{ANC29}
\]
分母所读资料始终包含于分子所给资料。三次用 Markov，分别控制 \(\beta D_p\)、归一倾斜密度相对真律的正尾和 \(\sqrt{Q/R_0}\)。其中只有面矩需要退回普通圆。若 \(Q\) 为从 Haar 读数起步、漂移 \(2b\) 的反向热路末律，且只用 \(A\)，则 [MTX14–17](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 换末值 \(p_+/Q\) 仍成立（取真给壳分子）。在给定 \(A,S\) 的参考起点上直接积分得到一。因而在 \(D_{\rm cut}\to\infty,\ \log r/D_{\rm cut}\le1-\eta\) 时，即使任意内校正也有
\[
 W\ge D_{\rm cut}-\log r-o_P(D_{\rm cut}).                      \tag{ANC30}
\]
这里 \(Q\) 指试漂移自己的末律，条件真路径上的实际末律仍为 \(p_+\)。若从原试表 \(Q_0\) 计算 \(b_s=\nabla\log(e^{s\Delta}Q_0)\) 而参考起点用 Haar，按热核反向条件律，\(Q=Q_0 e^{T\Delta}[(e^{T\Delta}Q_0)^{-1}]\)。两末律对数比一致 \(O(ne^{-3T})=O(1)\)，可在 ANC29 中直接对 \(Q_0\) 用秩界，再付此常数。只在某个中间层低秩不足以作这一步。

还有可累加的改进。只读 \(A\) 时，逐 \(Q\) 有 \(E\log[p(G\mid A,S)/Q]=I(G:S\mid A)+E\log[p(G\mid A)/Q]\)。于是给壳分子对应的最小期望至少为 \(I(G:S\mid A)+[D_{\rm cut}-C\mathfrak m-\log r]_+\)，其中外壳信息与生成器自身的接缝代价分别保留。更具体，令 \(D_+=[D_{\rm cut}-C\mathfrak m-\log r]_+\)。以 \(Q\) 为从 Haar 起步的实际试漂移末律，按不给壳的 ANC29 或负尾界得 \(\log[p(G\mid A)/Q]\ge D_+-5v\)（失败率至多 \(3e^{-v}\)）。再把 MTX16 的幂取 \(\delta\in(0,1)\)，\(\lambda=\delta/(1-\delta)\)。由 Markov，同一条路径上以至少 \(1-4e^{-v}\) 的概率有
\[
 W\ge (1-\delta)\big[i(G:S\mid A)+D_+-(5+\delta^{-1})v\big]
           -\varepsilon_T,\quad\varepsilon_T=O(ne^{-6T}).          \tag{ANC30a}
\]
没有要求两次误差事件独立。

**条件不配的反例。** 若 \(d=1,c=1\)，分子只给 \(A\) 而 \(Q\) 用给 \(A,S\) 的两段真边缘积，其秩为一。给 \(A,S\) 后，切点处在 \(K\) 内同一 \(x\) 层的所有未给键分隔两段，至多 \(CM\) 根，可用 DLG6 和链式逐根上控它们同左段的互信息为 \(O(M\log\beta)\)。两段条件互信息至多此值，而不配的对数比期望还须减 \(I(G:S\mid A)\)，由 ANC2 得 \(-nJ(2)+o(n)\)。这也说明先用外壳预测，再把分子改为未给外壳会颠倒结论。

### 5.3　覆盖同一首项的显式非负混合

令 \(P_0\) 取每段真实的给 \(A\) 边缘之积。先证
\[
 E\log(p_+/P_0)\le D_{\rm cut}+C n.                            \tag{ANC31}
\]
分子用 [MTX30 后](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 的 \((2\ell-1)M\) 根上端。分母每段挑下列一组有向面，在本段积 Haar 底上独立 Haar，可用 ANC28 的倾斜变分下控该段平均对数密度。每张至少贡献 \((3/2)\log\beta-C\)。

* 首段长 \(l_0\)，从给定底层 \(a\) 向右揭 \(l_0-1\) 层横键，先给纵键，取 \(2(l_0-1)M\) 张纵横面。
* 末段长 \(l_c\)，从给定的 \(b\) 反向揭至该段首层，得 \(2l_cM\) 张。两端只用 \(A\) 已存的横键。
* 各中段长 \(l_i\)，先在首层揭一横向圈的全部平行键族和另一方向的第一行，从该行逐行引入另一方向的键。具体取全部 \(y\) 键及 \(y=0\) 的 \(z\) 键，以 \(y=0,\ldots,8k-2\) 的 \(yz\) 面依次引进 \(y+1\) 的各 \(z\) 键，得 \(M-32k\) 张。还可补 \(32k-1\) 张剩余首层面至 \(M-1\)。为此改用对偶图的一棵生成树，以未选的一面为根，先揭所有非树对应的原边。自叶向根每张新面只缺唯一一根指向父面的原边，逐次揭得。随后按首段同法得 \(2(l_i-1)M\) 张。

各段总共 \((2\ell-c-1)M-(c-1)\) 张，与分子之差 \(cM+c-1\)。相对 \(\mathfrak m\) 多出不足 \(2c\)，因 \(\log\beta\ll M\) 已含于 \(O(n)\)。这一计数不要求两段之间条件独立。

取半径 \(\beta^{-1/2}\) 的三球网 \(\{z_j\}_{1\le j\le m_\beta}\)，\(m_\beta\asymp\beta^{3/2}\)。在一对树路上用
\[
 k_\beta(v,z)=z_\beta^{-1}\exp[-\beta|v-z|^2/2],\qquad
 T_\beta(L,R)=m_\beta^{-1}\sum_j k_\beta(L,z_j) k_\beta(R,z_j).
\]
用距离 \(L\) 最近的一项给
\[
 \log T_\beta(L,R)\ge \tfrac32\log\beta-C-\beta|L-R|^2.          \tag{ANC32}
\]
取 \(j_0=\min(\mathfrak m,\lfloor\log r/\log m_\beta\rfloor)\) 对，试律取 \(P_0\) 乘这些 \(T_\beta\) 的积。给定各网点后，每段上所乘因子是各自归一的密度，因该段的树路在原边缘上独立 Haar。故整律至多 \(m_\beta^{j_0}\le r\) 项，网点全为独立公用选择。由 ANC28、31–32 得 ANC27 的另一边，最后不足一个网点的余量至多 \(O(\log(2+\beta))\)。

**含义。** 独立分段失败的主价可以在没有任何远距信息的情形出现。这里用共同网点收回的是**短接缝**，控制的是原坐标生成的必要资源。相邻段取规范轨道之后未必再要同一份标架。ANC27 在整段费用 \(O(1)\) 的目标上仍差 \(O(n)\)，也不给正隙。

## 6　厚度和物理边界

* **零厚度。** 若形式取 \(d=0\)，每根缺口键都有一张从 \(t=-1\) 开始的面，另三键全在 \(S\)。把每根与此三边路匹配，给 \(A,S\) 后在积 Haar 底上用这些独立归一的单面倾斜。ANC28 给 \(E\log p(G\mid A,S)\ge\tfrac32 n\log\beta-Cn\)。DLG6 给反向界。用倾斜的负尾与面矩，亦有 \(n^{-1}\log p(G\mid A,S)=\tfrac32\log\beta+O_{L^1}(1)\)。这里 \(A\) 只有两头，仍给足底层，故 \(I(G:S\mid A)/n=\tfrac12\log\beta+O(1)\)。若将负侧的入边私有化则须重算，不能直接用此值。\(d=0\) 下 \(S\) 与 \(G\) 的顶点相交，正是规自由度的变化。
* **同史正宽。** 保留 [DAL §1](math_tools/handoffs/2026-12-15/physical-arealaw231/README.md) 的 Selected、Poetry、RG83 和原历史限序，固定 \(d/k>0\)。有 \(I(G:S\mid A)\le I(G:A,S)\le C k^2(1+\log(2+k))^C\)。解释最后一步。\(S\) 的每根起点都离四张侧面之一至多两格，法向薄带整体作为一组。以 \(t=0,\pm d\) 和 \(x=a-d,a,b,b+d\) 切开各三维片，交界键指定唯一归属。再如 DAL §5 切 \(y,z\) 和长边，\(G,A\) 各自只用本栏小片，\(S\) 的薄带按投影归片，拐角余键可另删 \(O(k^2)\) 根，用 DAL20 的顶层单键界。DAL18 的顶层厚度从零改为 \(O(1/d_N)\)，小于 \(w_N\)。保留内片的距离仍足 DAL14，删带计数 DAL19 不变。分片总相关扣去 \(G\) 本栏与 \((A,S)\) 本栏各自的非负总相关即得最后一步。也可沿 DAL22 保留改律代价。这里未去掉二维交面，不能由 \(k^2\) 乘对数幂推出 MTX2 所需的紧性。
* **三项对照。** ANC15–18 的单色局部主项也见于自由 Maxwell，三色时同样有 ANC3 的衰减机制。紧致 \(U(1)\) 需另算 Haar、绕数与零模。自由横极化取第一非零纵动量，方盒 \(x_b=Y_b\) 先细化得 \(Y_b E\to2\pi\)，固定 \(Y_b\) 后送 \(x_b\to\infty\) 得零。Banks–Zaks 与热边界 \(\mathcal N=4\) 的物质权、热边界及原六面分部均须另核，紫外主项不能分辨是否落入共形窗口。所有固定正物理宽随 \(u_j\) 增长，固定 Ising 临界厚 \(Z_c=1/T_c\) 不能保有正的 \(Z_c/u_j\)。本轮也未利用薄框结果排除有限物理厚度的临界性。
* **实际缺口。** 在 [WLV3](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 的普通 S1 有界支、正压峰和 BU28 开窗消失等同一历史物理合取下，[MTX6](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 迫使固定正宽时整段信息在同根标记上越过任意常数。本轮排除零厚度、固定裸厚度及过低共享量的独立分段三种办法。两份同阶的局部对数密度已分辨至每键 \(o(1)\)。仍缺给固定物理宽的共用参考律或可控制的真校正，使整段尾部严格低于 \(p_{\rm vis}(4)\)。没有新增生产链或证明四维质量隙。

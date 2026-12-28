# 第 160 轮　两种闭合的有符号响应与切口附近的真实热浴

2026-12-17，式号 RP。接 [DX1–17、23–32、48](../physical-defect159/README.md)。四维纯基本表示 \(SU(2)\)，单面 Wilson，概率 Haar。以下保留 DX48 的几何、两个积分和端点。各阶数是在固定物理层取原限时的估计。

* **原始的两圆均值差。** 得到未截断差的总变差上端和带精确因子的平方上端。把普通步切在两标记层之间，曲率可用两对开弧的夹角之差表示。起端两角相等，终端其中一角恰好消失。所得角差与热秩读数的导数平方积分为 \(O(V\beta^{-1/456})\)，见 RP4、RP12–13、RP16。原始对数差的平方上端带权重，RP42 展示为何要保留。
* **分部与真实更新。** 在 \(b\) 接近 \(\beta\) 的部分，把时间键以外的原边也纳入分部，按弱层投影的有限程截断给出一个局部、严格零均值的可计算函数。它消去了 [DX31](../physical-defect159/README.md) 中的 \(3\int u_t^2\) 项。另证只在薄带作单边条件热浴，每边平均 \(\beta^{1/30}\) 次，能使原改权得分的剩余平方积分降到同阶，见 RP34–37。这是对一个指定方向的实际动力学结论。
* **直接估计 DX48。** 真实两种闭合各自能独立平衡取样时，不需要在变换后场上作任何流或算其 Jacobian。对 \(-\log r\) 无偏，均方根误差至多 \(\varepsilon\) 所需的独立场数为 \(O(V\beta^{-1/456}/\varepsilon^2+\log\beta)\)，见 RP38–41。每个参数处各读一份场和切口附近的分部项，未解出任一配分。RP43–48 另保留正反路径的接受位和逐起点下端，分别计独立平衡重抽数及新增单边热浴数。
* **仍缺物理上端。** \(V\beta^{-1/456}\) 依然随格加细发散。没有得到随物理层增长的 \(X_nJ_n\) 上端、整场混合时间或指定相共同正隙。

## 1　原限与上端的精确形式

固定同一 [原历史和逐相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)、[第 102 轮 (2)、(4)–(5)](../../2026-12-14/physical-affine102/README.md)、[AC1–2](../physical-arc156/README.md) 及 [DX1–2](../physical-defect159/README.md) 的前提。先固定 \(u_n=2^n u_0\) 的有限物理前缀、形状和格步对齐，在充分晚的同史参考外盒上取充分细的原格，再作共同外盒提取，合称 \({\rm orig}\)，最后才放开 \(n\)。用 \(4\mid k\) 步逼近 \(u_n\)，空间周期 \((4k,8k,32k)\)，\(V=1024k^3\)，沿原裸轨道 \(\beta\asymp\log k\)。不改参考裸值、Gauss 空间、中心扇区、平移标记、重数、共同四体积减法或各指定相的回传条件。同截面两种配对的总时间相同。

令 \(T=vK_\beta v\) 为含全点规投影的原一步，\(v\) 为半磁权，\(Z_i=\operatorname{Tr}T^i\)。记一层的改动后一步为 \(C\)，两端仍有 \(v\)。只用以下顺序的两段，每一段的坐标都记为 \(\lambda\)，撇号表示在该段求导。

1. \(B=\beta^{1/12}, R_0=\lfloor B^2\rfloor\)。用 DX15–16 的同一批空间盒和树路，每根标记时间键积 Haar，\(\lambda=s\in[0,1]\)，标记层因子 \(e^{-(1-s)H^\circ-sH_B}\)。在这一步 \(H^\circ\) 只给盒内的平坦自旋边付 \(B\)。
2. \(\lambda=\log b,\ B\le b\le\beta\)。标记层用 \(e^{-H_b}\)，\(H_b=\sum bE(U_p),\ E(g)=1-\operatorname{ReTr}(g)/2\)。不除 \(c_b\)。普通各层沿用 DX 的电核归一。

下面 \(H\) 是**未归一密度的负对数导数**，在两段依次等于 \(H_B-H^\circ,\ H_b\)，并对本几何全部标记层求和。对同一层几何也写 \(H_p=bE(U_p)\) 表一张面。用起、终记参数两端。令 \(a=k/2,\ d=16k,\ c_0=(a+d)/2\)，写
\[
 D_{ij}=\operatorname{Tr}(T^{i-1}C T^{j-1}C),\qquad
 L_k=\operatorname{Tr}(T^{k-1} C),\qquad
 r_J=\frac{D_{ad}^2}{D_{aa}D_{dd}},\qquad r_X=\frac{D_{kk}}{L_k^2}.
 \tag{RP1}
\]
单圆 \(D_{ij}\) 两标记步之间的普通步数为 \(i-1,j-1\)。这里及后文对 \(D_{ij}\) 一律取 \(i,j\asymp k\)。起端 \(C\) 为 \(v\otimes v\) 乘盒自旋积分，终端 \(C=c_\beta^{3V}T\)，两种 \(r\) 均从一开始，终值分别是 \(e^{-2J^{\rm lat}}\) 和 \(1/X^{\rm lat}\)。前者的 \(J^{\rm lat}=\tfrac12(\log Z_k+\log Z_{32k})-\log Z_{33k/2}\)。写 \(P,Q\) 为 RP1 分母、分子的实际圆乘积几何。两者的标记层数 \(m\) 一致。记
\[
 \Delta=-(\log r)'=E_Q H-E_P H,\qquad
 \int\Delta\,d\lambda=-\log r_{\rm 终},\qquad
     {\cal B}=V\beta^{-1/456}.
 \tag{RP2}
\]
第一段左边是 DX48 中的 \(E_PS_P-E_QS_Q\)，符号随定义的 \(H\) 已翻转。跨段积分表示分别积分后相加。

以下主估计适用于上列任一固定单圆和圆乘积。把第二段在 \(t=b/\beta=\beta^{-1/32}\) 处分开，两侧分别切成比值至多二的连续倍区间（从高向低对半，末段截短）。第一段整个作一段。每小段 \(I\) 的长度至多一，设
\[
 e_I=\begin{cases}
 \beta^{-1/12}, & \lambda=s,\\
 l^{-1/38}+(h/\beta)^{1/10}+\beta^{-1/400},&
          b\in[l,h],\ h/\beta\le\beta^{-1/32},\\
 \beta^{-3/800},& b\in[l,h],\ l/\beta\ge\beta^{-1/32}.
 \end{cases}
 \quad
 \sum_I\sqrt{e_I}\le C_1\beta^{-1/912}.
 \tag{RP3}
\]
同名常数 \(C_j\) 均与格步数无关。末式在低段用两项几何级数，另两项即使乘 \(O(\log\beta)\) 也够。

存在局部函数 \(D_0\)，在每一单圆的真实律下 \(E D_0=0\)，只须读每张标记面周围 \(O(\beta^{1/400}+1)\) 格的原边。第一段直接取 \(D_0=0\)。在第二段它逐项为单边分部，因而在包含这些受动边的薄时间带外给定所有原边时条件均值仍为零。下述各式先在有限原格成立，证明见 §§3–6。
\[
 \boxed{\begin{aligned}
 \int_I \operatorname{Var}(H+D_0)\,d\lambda&\le C_2mV e_I,\\
 \int_I\operatorname{Var}\big(E[H\mid\text{薄带外}]\big)\,d\lambda
       &\le C_2mV e_I,\\
 \sup_I|\Delta|+\int_I|\Delta'|\,d\lambda&\le C_3mV e_I.
 \end{aligned}}\tag{RP4}
\]
第三行只比较有相同 \(m\) 的几何。尤其 \(\sum_I\int_I|\Delta'|\le C_4{\cal B}\)。若把两个参数段的导数值拼接，总变差还加一个跳跃，由两端的 \(\sup_I|\Delta|\) 控制。分部不改这两个真实均值。

## 2　把原始差送到中长距

### 2.1　核的正性与一张共同的半步表

需要第一段的 \(C\succeq0\)。按 DX15，在每盒作树规 \(X\mapsto X',Y\mapsto Y'\)，跨盒边的两端也各用所属盒的树路。给两片后令 \(h_u=P_u g_u Q_u^{-1}\)。电项为
\[
 \prod_{e=(u,w)}\exp[-sB|X'_e-h_uY'_e h_w^{-1}|^2/2] .
 \tag{RP5}
\]
这是关于整片的高斯正核 \(K_s(X',hY')\)，\(hY'\) 表点规作用。写为
\(\langle F(X'),U(h)F(Y')\rangle\)，可由指数的实张量幂展开，\(U\) 正交。自旋权 \(e^{-(1-s)H^\circ}\) 也形如 \(\langle\eta,R(h)\eta\rangle\)。确实每根内边的 \(1\cdot h_u1 h_w^{-1}\) 是四元数空间上正交表示的同向量矩阵元，取其指数用非负系数幂级数，乘积取张量积即可。积 \(h\) 是 \(U\otimes R\) 的不变投影，故 \(C\) 为 Gram 核。树规映射可以非单射。第二段同证，自旋权取一。于是 \(D_{ad}^2\le D_{aa}D_{dd}\) 用 \(C^{1/2}T^{i-1}C^{1/2}\) 的 Cauchy，\(D_{kk}\le L_k^2\) 用同一正算子的非负根。

取一个逐点非负的 \(U_0\)，使 \(T=U_0 U_0^*\)。例如每根空间边引进 \(z\in\mathbb R^4\) 积 Lebesgue，用
\[
 G(x,z)=c_\beta^{-1/2}(2\beta/\pi)
             \exp(-\beta|x-z|^2),\qquad
 \int G(x,z)G(y,z)dz=e^{-\beta|x-y|^2/2}/c_\beta .
 \tag{RP6}
\]
所有边取积，再在片侧作全点规平均及乘 \(v\)。这是证明中把普通一步从中间断开，未将 \(T^{1/2}\) 假为逐点正核。

在同一两片积分空间中把 \(T^{(i-1)/2}\) 的半段取为 \(R_i=T^{(i-2)/2}U_0\)（\(i\) 偶），于是 \(R_iR_i^*=T^{i-1}\)。仅需 \(i=a,d,k\)。定义
\[
 A_{ij}=R_i^* C R_j,\qquad N_{ij}=A_{ij}/\sqrt{D_{ij}},
 \quad \|N_{ij}\|_2=1.
 \tag{RP7}
\]
此处二范数为 Hilbert–Schmidt 范数。给两张普通步中点后，\(D_{ij}\) 的两份弧条件独立，反向后同律。核 \(A_{ij}\) 给一弧的全部未归一积分，正的中点密度为 \(N_{ij}^2\)（逐点平方）。给这两片后整圆 \(H\) 的条件均值为 \(-2A'_{ij}/A_{ij}\)。因而
\[
 4\|N_{ij}'\|_2^2=\operatorname{Var}_{ij}(E[H\mid\text{两中点}]),\qquad
 \int_I\|N_{ij}'\|_2^2 d\lambda\le C_5 V e_I .
 \tag{RP8}
\]
RP4 的分部在给中点后仍然成立，因受动边及其入射面皆远离断开的普通步。第一段只用方差收缩。相同结论也适用于对任意两条普通步各自完整读出更长的外部弧，只须它们离开所有受动边，估计用 RP4 第二行。


### 2.2　原来的曲率差，无需多加一对弱层

有两种不同的夹角
\[
 \cos\theta_+=\langle N_{aa},N_{dd}\rangle
         =\frac{D_{c_0 c_0}}{\sqrt{D_{aa}D_{dd}}},\qquad
 \cos\theta_-=\langle N_{ad},N_{da}\rangle
         =\frac{D_{c_0 c_0}}{D_{ad}}.
 \tag{RP9}
\]
两式分子相同是由于 \(R_i R_j^*=T^{(i+j)/2-1}\)。两角取 \([0,\pi/2)\)。由 RP5 的正性
\[
 0\le\theta_-\le\theta_+,\qquad
 \sqrt{r_J}=\cos\theta_+/\cos\theta_-,\qquad
 \begin{cases}
 (\theta_+-\theta_-)_{\rm 起}=0,\\
 (\theta_-)_{\rm 终}=0,\quad
 (\theta_+)_{\rm 终}=\arccos(e^{-J^{\rm lat}}).
 \end{cases}
 \tag{RP10}
\]
起端两角通常不为零。终端 \(C\) 与 \(T\) 成比例，才有 \(D_{c_0 c_0}=D_{ad}\)。若把两只圆中的不同弱层间距都直接换成 \(c_0\)，就会丢掉 \(\theta_-\) 那一项。

两个单位向量夹角的速度绝对值至多各自二范速度之和。点积求导并从另一向量减去沿本向量的投影就给此式，夹角为零时用球面距离三角不等式，故角度绝对连续。令 \(\Phi_J=\theta_+-\theta_-\)，几乎处处有
\[
 \frac{\Delta_J}{2}
     =\tan\theta_+\,\theta_+'-\tan\theta_-\,\theta_-',\qquad
 |\Phi_J'|\le \|N_{aa}'\|_2+\|N_{dd}'\|_2+2\|N_{ad}'\|_2 .
 \tag{RP11}
\]
由 RP8 得到对 DX48 原始差的上端，分母为零时取商为零，
\[
 \boxed{\quad
 \int_I\left[(\Phi_J')^2+
       \frac{\Delta_J^2}{D_{aa}D_{dd}/D_{c_0c_0}^2-1}\right]d\lambda
                 \le C_6 V e_I .
 \quad}\tag{RP12}
\]
因 \(\tan^2\theta_+=D_{aa}D_{dd}/D_{c_0c_0}^2-1\)，两项分别得证。只在两角保有固定余量远离 \(\pi/2\) 的集合上，才能立刻将后一式改成未加权平方。没有假定中间窗的这种余量。一个不需要余量的精确有符号读数是
\[
 \boxed{\quad
 \arccos(e^{-J^{\rm lat}})=\int\Phi_J'\,d\lambda,\qquad
 \sum_I\int_I(\Phi_J')^2\,d\lambda \le C_7{\cal B}.
 \quad}\tag{RP13}
\]
例如固定最末一个倍区间，在 \(\tan\theta_+\le M\) 的部分，按一层的 \(V\) 除掉总读数，差的平方积分上端为 \(C M^2\beta^{-3/800}/V\)。一般地，旧的两份面积余量分别估再相减，得不到 RP12 这一阶。

### 2.3　原热秩差

令 \(W=U_0^*T^{k-a-1}U_0/\sqrt{Z_k}\)，则 \(W\succeq0\)，\(\|W\|_2=1\)，只用 \(2(k-a)=k\)。写 \(N=N_{aa}\)。由同一乘法顺序
\[
 \alpha=\langle N,W\rangle=\frac{L_k}{\sqrt{D_{aa} Z_k}},\qquad
 \gamma=\|W^{1/2}N W^{1/2}\|_2
       =\sqrt{\frac{D_{kk}}{D_{aa} Z_k}},\qquad
       0<\gamma\le\alpha\le1 .
 \tag{RP14}
\]
第二式平方为 \(\operatorname{Tr}(N W N W)\)，中间那张 \(W\) 不可从两侧约掉。于是 \(\gamma/\alpha=\sqrt{r_X}\)。在起端两数相等，终端 \(\alpha=1\)。正算子的平方根只用于范数。相应线性映射是二范压缩，故
\[
 \Phi_X=\alpha-\gamma,\qquad |\Phi_X'|\le 2\|N'\|_2,\qquad
 \gamma|\Delta_X|
 = 2|\gamma'-\sqrt{r_X}\alpha'|\le 4\|N'\|_2 .
 \tag{RP15}
\]
从而
\[
 \boxed{\quad
 1-(X^{\rm lat})^{-1/2}=\int\Phi_X'\,d\lambda,\qquad
 \int_I\big[(\Phi_X')^2+\gamma^2\Delta_X^2\big]d\lambda
       \le C_8 V e_I .
 \quad}\tag{RP16}
\]
这里的 \(\gamma\) 是本节的标量，和 DX13 的投影对角元无关。两种检验都可先取 \(\underline{\lim}_{\rm orig}\) 再看物理层。比如令
\[
 L_n^*=\underline{\lim}_{\rm orig}\int\!
   (\|N_{aa}'\|_2+\|N_{dd}'\|_2+2\|N_{ad}'\|_2)d\lambda .
\]
这些二范可以只用 RP8 的真实条件均值。由 RP10–11，
\[
 \limsup_n n(L_n^*)^2<45/128
 \quad\Longrightarrow\quad
 \limsup_n nJ_n<45/256
 \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .
 \tag{RP17}
\]
第一步用 \(-\log\cos v=v^2/2+O(v^4)\)，第二步沿 AC1–2 的同史上游。这里没有验证首项。RP4 控制到的只是 \(L_n^*\) 取下极限之前的 \(C\sqrt{\cal B}\)。热秩和曲率并用时，仍须 [第 107 轮 §7](../../2026-12-14/physical-mark107/README.md) 的同表换轴、奇标记、移动窗与指定相回传等输入，不能用本节取代。

## 3　复核 DX 的局部分部，补到任意近处四个分量

以下在第二段记 \(t=b/\beta\)。\(G_p=\sqrt{b_p}\operatorname{Im}U_p\)，标记面 \(b_p=b\)，其余 \(b_p=\beta\)。在一个局部盒把需要比较的面沿路搬到同一根，\(G_p\) 是三维实向量。用 DX6 的固定阶矩和 DX7 的 \(O(R^2/\sqrt b)\) 路差。任一薄带只遇到一层标记面，盒径永远为 \(\beta\) 的固定幂，远小于 \(k\)。

用 DX9–13 的加权外微分 \(d_1,d_2\) 和 \(\Delta_2=d_1d_1^*+d_2^*d_2\)，时间差为 \(\sqrt{r_s}(f_{s+1}-f_s)\)，其中 \(r_0=t\)，别处为一。为免和得分 \(H\) 混淆，记
\[
 K_0=I-\Delta_2/16,\quad
 L_R=\tfrac1{16}\sum_{\ell=0}^{R-1}K_0^\ell,\qquad
 P_t=\operatorname{proj}_{\overline{\operatorname{ran}d_1}},\quad
 A=d_1d_1^*L_R=P_t(I-K_0^R).
 \tag{RP18}
\]
算子作用在无限格，只将有界支撑列搬回原格。\(0\preceq A\preceq P_t\preceq I\)。设 \(S\) 限制到标记层三向电面。以下均不把三种颜色算进矩阵的行数。每空间点的迹用 \(\operatorname{tr}_0\) 表示。由 DX13
\[
 \begin{aligned}
 \operatorname{tr}_0(SP_tS^*)&=1+2\int_q u_t(q),&
 \operatorname{tr}_0((SP_tS^*)^2)&=1+2\int_q u_t(q)^2,\\
 u_t&=\frac{t p}{1-p+t p},&
 p&=1-\sqrt{\lambda_q/(\lambda_q+4)},\quad
 \lambda_q=2\sum_{j=1}^3(1-\cos q_j).
 \end{aligned}\tag{RP19}
\]
\(\int_q\) 取三维 Fourier 立方上的均匀概率。复核时，等权电面投影先积时间频率，空间梯度根一，两个横根 \(p\)。记所得压缩为 \(F\)。弱层把原像的这三个分量乘 \(\sqrt t\)，定义域时间边作逆缩放，压缩变成 \(tF[I-(1-t)F]^{-1}\)。第二迹是先压缩再平方。若用全空间 \(P_t^2=P_t\) 直接替它，会漏掉余下的横向涨落。

### 3.1　任意根的消去

在弱层附近允许目标面为磁面、普通电面或弱电面。DX9 中每只含时间的单位立方统一乘 \(\sqrt{\beta r_s}\)，两磁面系数成了 \(\sqrt{r_s}\)，无时间的立方乘 \(\sqrt\beta\)。这正好给 \(d_2 G\)，故在半径 \(M\) 盒中每个分量的固定阶范数为 \(O(M^2/\sqrt b)\)。电分量的 \(K_0\) 用 \(r_s^{-1/2}\) 共轭成随机步，磁分量已经是随机步，两个时间跳率分别为 \(r_{s-1}/16,r_s/16\)。每个空间正反一步概率都是 \(1/16\)。两种分量在任一起点都有
\[
 \|K_0^M e_f\|_1\le t^{-1/2},\quad
 (K_0^M)_{ff}\le C M^{-3/2},\quad
 \|\langle G,K_0^M e_f\rangle\|_2\le C t^{-1/2} M^{-1/4}.
 \tag{RP20}
\]
第二式只要求空间三坐标全回零，时间回原处时共轭相消。空间特征函数 \(1-\lambda_q/16\) 的 \(M\) 次幂积分为 \(O(M^{-3/2})\)。

末式按 DX8，选面内任一空间轴 \(j\)。同向面的末段沿 \(j\) 直运，垂直 \(j\) 的格点反射使虚部变号。对磁面也如此，因为它的另一根轴在切面内。具体可把同线各面的根取在同一条直线的靠近反射面一端，若换到另一端则正好用该条直线的一根边共轭，故直运点积不变。对同线距离 \(l\) 的点积均值 \(C_l\)，\((-C_{u+v+1})_{u,v\ge0}\) 在所用指标内半正定，给 \(C_{2i-1}\le0,\ 2C_{2i}\le-C_{2i-1}-C_{2i+1}\)。乘三角权，长度 \(l\) 的连续段平均平方至多 \(C/l\)。给出随机步的非 \(j\) 向跳动，余步对称单峰，每条 \(j\) 线的权可分解为居中连续段均匀律的正组合。按 DX8 用中心权和，空间单坐标回零为 \(O(M^{-1/2})\)，即得 RP20。这里应先做直运求和，再估和的平方。

### 3.2　局部四阶矩

设 \(M=\lfloor b^{2/13}\rfloor\)，几个面相距 \(O(M)\)，全部搬至同一根。下式对任意固定颜色分量成立，重复指标允许。记 \(\mathfrak g\) 为三份独立、每份协方差 \(P_t\) 的零均值高斯场。只用有限个坐标的联合律。对次数二或四的单项式 \(F\)，
\[
 \left|E F(G)-E F(\mathfrak g)\right|
       \le C t^{-1/2} b^{-1/26}.
 \tag{RP21}
\]
为核查近处的交叉项，对一个目标分量 \(G_e\) 作 DX11 的分解，\(w=d_1^* L_M e\)。令 \(f\) 为余下一或三个分量的乘积。空间边试方向除 \(\sqrt\beta\)，时间边试方向除 \(\sqrt{\beta r_s}\)。沿公共根运色。由 RP20、\(\Delta_2 L_M=I-K_0^M\)、\(\|w\|_1+\|d_2L_M e\|_1\le CM/\sqrt t\)，分部给
\[
 \left|E G_e f-\sum_g (d_1 w)_g E\,\partial_g f\right|
 \le C t^{-1/2}(M^{-1/4}+M^3/\sqrt b).
 \tag{RP22}
\]
求和中的 \(g\) 含颜色。作用微分中入射系数是面尺度除试边尺度，有向矩阵元正是 \(d_1\)。换路和面替单位的误差各至多 \(CM^2|w_i|/\sqrt b\) 的固定阶范数。方向散度及对 \(f\) 中搬运路求导，逐边再付 \(CM|w_i|/\sqrt b\) 乘固定阶矩。尤其当另一因子也在近处时，其虚部本身的导数必须保留，给出上式完整求和。每次可把目标根挪到所用面再统一改回，差由同一换路界控制。以 \(P_t e\) 代 \(d_1w\) 的每项误差由 \(0\preceq P_tK_0^M\preceq K_0^M\) 和 RP20 至多 \(C M^{-3/2}\)。先做二次，再做四次，得到所有 Wick 配对及 RP21。没有使用全格高斯近似。

令 \(f_b=E H/(mV)\)。用 \(bE-|G|^2/2=(bE)^2/(2b)\) 及 DX6，RP21 给
\[
 f_b=\tfrac32+3\int_q u_t+O(t^{-1/2}b^{-1/26}).
 \tag{RP23}
\]
低比值处另用 DX14 只在弱层三向电面作空间梯度分部。取 \(M=\lfloor\min(b^{2/13},t^{-2/5})\rfloor\)，空间旋度多出相邻两磁面的 \(O(\sqrt t)\) 项，故
\[
 f_b=\tfrac32+O(M^{-1/4}+M^3/\sqrt b+M\sqrt t)
     =\tfrac32+O(b^{-1/26}+t^{1/10}).
 \tag{RP24}
\]
三维梯度投影每点迹一。RP23、RP24 只用于积分的边界值和均值，后面不对其中的误差求导。


## 4　高比值段消去余下的横向涨落

取 \(t\ge\beta^{-1/32},\ R=\lfloor\beta^{1/400}\rfloor\)。在每张标记面 \(p\) 以其起点为根，取 RP18 的实列 \(w_{ip}=(d_1^*L_R)_{ip}\)，\(i\) 在全体边上。令 \(\sigma_i\) 为空间边的 \(\sqrt\beta\) 或时间键的 \(\sqrt{\beta r_s}\)。选择长度 \(O(R)\) 的局部坐标路，对色向量作伴随搬运 \({\cal P}_{i\leftarrow p}\)。用纯虚四元数左乘微分，定义
\[
 V_{ip}=\frac{w_{ip}}{2\sigma_i}{\cal P}_{i\leftarrow p}G_p,\qquad
 D_{ip}=\operatorname{div}_i V_{ip}-V_{ip}{\cal S},\qquad
 D_p=\sum_i D_{ip},\quad D_i=\sum_p D_{ip},\quad D_0=\sum_p D_p .
 \tag{RP25}
\]
这里 \({\cal S}\) 是真实总作用，\(V_{ip}{\cal S}\) 表示沿该方向微分。面指标和边指标分开使用。每一项严格满足
\(E[D_{ip}\mid\text{除 }i\text{ 外所有原边}]=0\)，因为 Haar 无边界。分部项也可按单边左不变基直接作三个方向导数。路径和运输规则只需事前固定。该构造只求有限格系数和方向导数。

由 DX6–7 和 RP22 的相同估计，
\[
 D_p=\tfrac12(3A_{pp}-G_p\cdot(AG)_p)
       +O_{L^2}\big(R^3t^{-1/2}/\sqrt b\big) .
 \tag{RP26}
\]
确实，作用微分把 \(w\) 变为 \(d_1w=A e_p\)。散度中三个颜色的 \(G_p\) 微分共给 \(3A_{pp}/2\)，搬运路导数或换路付至多 \(CR^2|w_{ip}|/\sqrt b\) 的二范，再用 \(\sum_i|w_{ip}|\le CR/\sqrt t\)。若要同时比较两个邻近 \(p,q\)，可用共同根，\(\|(A_{pf})_f\|_1\le C R^2\) 由四维支撑点数及行二范至多一。换到此共同根所增加的误差至多 \(CR^4/\sqrt b\)。

### 4.1　分部后再截断求和

\(D_p\) 与 \(D_q\) 或 \(H_q\) 相距大于 \(C R\) 时，相应协方差**精确为零**。把第一因子的每个 \(D_{ip}\) 先按边 \(i\) 条件化即可。此处从未断言两张远处原面的协方差为零。对其余每个 \(p\) 只有 \(O(R^3)\) 个 \(q\)。对这些对，使用 RP21、26，在每对费用
\[
 O\big(R^4 t^{-1/2}b^{-1/26}+R^6t^{-1/2}/\sqrt b\big)
\]
以内，可用高斯恒等式
\[
 \begin{aligned}
 E[D_pH_q]&\simeq-\tfrac32(P_t)_{pq}A_{pq},\\
 E[D_pD_q]&\simeq\tfrac34\big((P_t)_{pq}(A^2)_{pq}+A_{pq}^2\big).
 \end{aligned}\tag{RP27}
\]
这里 \(\simeq\) 含上式指定的绝对误差。第一项费用按两个 \(A\) 行的一范积计，第二项按 RP26、换根和另一行的一范计，\(R^4t^{-1/2}/\sqrt b=o(1)\)。高斯计算用 \(P_t A=A\)，因此 \(G_p\cdot(AG)_p\) 的三色均值为 \(3A_{pp}\)。缩并到 \(G_q\cdot(AG)_q\) 时，两个交叉配对给出 \(P_t\) 乘 \(A^2\) 的矩阵元及 \(A\) 的矩阵元平方。两个等式右边也在 \(C R\) 以外精确为零。分部必须在 RP26 近似前用于远对。

记 \([B_1]=S B_1 S^*\)。置 \(U=P_t K_0^R,\ W_2=P_t K_0^{2R}\)，则 \(A=P_t-U,\ A^2=P_t-2U+W_2\)。按层和每空间点求 RP27 的二次组合，得到
\[
 \begin{aligned}
 \frac{\operatorname{Var}(H+D_0)-\operatorname{Var}H}{mV}
 ={}&-\tfrac32\operatorname{tr}_0([P_t]^2)
 +\tfrac34\operatorname{tr}_0\big([P_t][W_2]+[U]^2\big)\\
 &+O(R^7t^{-1/2}b^{-1/26}).
 \end{aligned}\tag{RP28}
\]
逐项核查为 \(-3[P_t][A]+\tfrac34([P_t][A^2]+[A]^2)\) 的迹，关于 \(U\) 的一次项消光。只有紧支撑的 \(A,A^2\) 要搬回原格，化简后的无限迹在空间 Fourier 侧逐频率取三阶矩阵迹再积分。因 \(U^2=W_2,\ [U]^2\preceq[W_2],\ 0\preceq[P_t]\preceq I\)，两个余迹均至多 \(\operatorname{tr}_0[W_2]\le C R^{-3/2}\)，末步用 RP20。取上述 \(R,t\)，有
\[
 R^{-3/2}=O(\beta^{-3/800}),\qquad
 R^7t^{-1/2} b^{-1/26}
 \le \beta^{7/400+1/64-31/832}=O(\beta^{-3/800}).
\]
因此在每个参数点成立
\[
 \frac{\operatorname{Var}H}{mV}
  =\tfrac32+3\int_q u_t^2+
       \frac{\operatorname{Var}(H+D_0)}{mV}
                 +O(\beta^{-3/800}).
 \tag{RP29}
\]
余下的方差非负。由 DX1，\(\operatorname{Var}H/(mV)=f_b-f_b'\)。先在小段 \(I\) 积分，再代 RP23，利用
\(\partial_{\log b}u_t=u_t(1-u_t)\)，得到 RP4 第一行。若只逐点以共同的 \(f_b\) 近似去求导，便不能控制这里的余差。

## 5　低比值段与小耦合过渡

在 RP3 的低比值小段取
\[
 h_0=\left\lfloor\min(l^{1/38},\beta^{1/400})\right\rfloor.
\]
用 [DX23–26](../physical-defect159/README.md) 边长 \([h_0,2h_0]\) 的空间盒，每盒外圈不动。沿 DX15 的两端树路把角时间键规到一，记时间键为 \(h_u\)，两端片边为 \(X'_e,Y'_e\)。给定片和外圈后，\(z_u=\operatorname{Im}h_u\) 在边界给定。最小化
\(\tfrac12\sum_{e=(u,w)}|z_w-z_u+\operatorname{Im}(X'_e-Y'_e)|^2\)
得内点 \(z_u^*\)。令 \(q_u=\exp(z_u^*)\)。用三球速度
\({\cal V}_u=\tfrac12(q_u-(q_u\cdot h_u)h_u)\)，内点以外为零。此段取
\[
 D_i=-\operatorname{div}_i{\cal V}_i+{\cal V}_i{\cal S},\qquad
 D_0=\sum_i D_i,\qquad
 \operatorname{Var}(H+D_0)=\operatorname{Var}H+
 2 E{\cal V}H-E{\cal V}(\operatorname{div}{\cal V})+E{\cal V}^2 H.
 \tag{RP30}
\]
这里 \(D_0\) 与 DX26 的 \(D\) 反号，因本页用 \(H+D_0\)。速度只动各标记层时间键，所以 \({\cal V}{\cal S}={\cal V}H\)，给定其余边后每个 \(D_i\) 均值为零。末式把分部分别用于 \(H,D_0\) 即得。

复核 DX27–30 的误差如何随盒变动。对每个固定阶矩，片规边和盒内 \(h_u\) 离单位元的范数至多 \(C h_0^2/\sqrt b\)。Dirichlet 逆行一范至多 \(C h_0^{2+3/2}\)，从而 \(\|z^*_u\|_p\le C_p h_0^6/\sqrt b\)。速度及沿流再微分的主部依次为 \(-(z-z^*)/2,(z-z^*)/4\)，余量在各固定阶至多 \(C_p h_0^{12}/b\)。在 \(H=(b/2)\sum|X'_e h_w-h_uY'_e|^2\) 的一、二阶流导中，常数边不动，线性部分由 Dirichlet 正交性给出 \(-Q,Q\)，其中 \(Q=(b/2)\sum|\nabla(z-z^*)|^2\)。余项逐边期望至多 \(C h_0^{18}/\sqrt b\)。给定不动坐标后 \(q_u\) 固定，故
\(E{\cal V}H=E\operatorname{div}{\cal V}=-(3/2)\sum E(q_u\cdot h_u)\)，且
\(|E{\cal V}(\operatorname{div}{\cal V})|\le C mV h_0^{12}/b\)。内点比例 \(1-O(h_0^{-1})\)。代入 RP30 便有
\[
 \frac{\operatorname{Var}H}{mV}=\tfrac32+
  \frac{\operatorname{Var}(H+D_0)}{mV}
       +O(h_0^{-1}+h_0^{18}/\sqrt l).
 \tag{RP31}
\]
误差至多 \(C(l^{-1/38}+\beta^{-1/400})\)。以 RP24 和 \(f_b-f_b'\) 的积分给 RP4 第一行。这个复核只用二次分部恒等式，不把所有逐边误差相加后平方。

第一段取 \(D_0=0\)。由 DX15–18 两端片的磁矩、逐边比较和 \(s\) 的单调似然比，
\[
 \sup_s |E H|\le CmV(B/R_0+B R_0^2/\sqrt\beta)
               \le C mV\beta^{-1/12},\qquad
 \int_0^1\operatorname{Var} H\,ds=E_0H-E_1H\le C mV\beta^{-1/12}.
 \tag{RP32}
\]
\(E_0\) 处盒内自旋积分与片场无关，\(E_1\) 处正是弱层 Wilson 权。中间只比较 \(H\) 的正负部。未用盒自旋的相结构。

RP4 第二行现由条件收缩得到。对第三行，在第二段用 RP23、24 得到相同的主值，第一段用 RP32。两种几何的标记数相同，故 \(\sup_I|\Delta|\le C mV e_I\)。再用
\[
 \Delta'={\bf1}_{\lambda=\log b}\Delta
                -\operatorname{Var}_Q H+\operatorname{Var}_P H .
 \tag{RP33}
\]
指示符表示整段种类。RP29、31 中主值逐点相同，第一段直接用 RP32。余下两个方差的积分已各自上控，故 \(\int_I|\Delta'|\le C mV e_I\)。这也说明仅有两个均值的小误差时还缺什么，两个局部正方差的差必须能在积分中相抵。

## 6　只在原格切口附近作单边条件热浴

第二段把每个标记步两侧宽 \(C_9(\beta^{1/400}+1)\) 格的时间带内全部边列为可动边，常数足够包住 RP25 的支撑。也可仅动实际出现的边。定义 \(P_i\) 为给其余原边的真单边条件期望，令
\[
 {\cal L}=\sum_{i\ {\rm 可动}}(1-P_i),\qquad
 K_s=e^{-s{\cal L}},\qquad H_c=H-EH.
 \tag{RP34}
\]
这里 \(s\) 是每边独立速率一的连续时间条件热浴时长，计算每一条实际条件律仍用全部入射 Wilson 面。薄带外原边始终不动，可动边也没有先取任何盒内独立平衡。下式只对开始时处在真实平衡的协方差或等价二范陈述。

上面的 \(P_i D_i=0\) 给
\[
 |\langle D_0,g\rangle|^2\le
       \Big(\sum_i E D_i^2\Big)\langle g,{\cal L}g\rangle,\qquad
 \|K_s H_c\|_2^2\le
  2\operatorname{Var}(H+D_0)+\frac{1}{e s}\sum_i E D_i^2 .
 \tag{RP35}
\]
对第一式用 \(K_sg\) 及 \(\sup_{x\ge0}xe^{-2sx}=1/(2es)\)，再三角不等式即可。这里不需要全谱有隙。

高段 \(\|D_{ip}\|_2\le C|w_{ip}|\)，应用 DX6 及路径导数 \(O(R/\sqrt b)\)。给每个 \(i\) 至多 \(C R^3\) 个 \(p\)，且
\(\sum_i |w_{ip}|^2=\langle e_p,L_R A e_p\rangle\le R/16\)。低段的 \(\|D_i\|_2\le C h_0^6\)，因为速度四范至多 \(C h_0^6/\sqrt b\)，作用梯度四范至多 \(C\sqrt b\)，散度逐点有界。故
\[
 \sum_i E D_i^2\le C mV
   \begin{cases} R^4,&t\ge\beta^{-1/32},\\
                   h_0^{12},&t\le\beta^{-1/32}.
    \end{cases}
 \tag{RP36}
\]
取 \(s=\beta^{1/30}\)，第二项的最坏幂为 \(12/400-1/30=-1/300\)，即使乘 \(\log\beta\) 仍小于所需量阶。因此
\[
 \boxed{\quad
 \int_{\log B}^{\log\beta}\|K_{\beta^{1/30}}H_c\|_2^2\,d\lambda
 =\int_{\log B}^{\log\beta}
   \operatorname{Cov}(H(U_0),H(U_{2\beta^{1/30}}))\,d\lambda
 \le C_{10}m{\cal B}.
 \quad}\tag{RP37}
\]
等式中的 \(U_s\) 为真实平衡起步的热浴场，和 RP6 的核因子记号按所在式区分。原始 \(\operatorname{Var}H\) 的积分依 DX1、23–24 有 \((3/2)mV\log(\beta/B)+O(mV)\) 主量。RP37 只消去了这个试函数的主要平衡相关。核在带外有全套固定方向，故不以它证明整场混合，也不据此在 DX33 中使用独立乘积。


## 7　直接估计两个未截断的有符号积分

对每个 \(I\) 等分为 \(N_I\) 个子区间。在每个子区间 \(J\) 单独均匀选一个 \(\lambda_J\)，给定该值，从真实 \(Q,P\) 各独立抽一份完整平衡场，读
\[
 Y_J=(H+D_0)_Q-(H+D_0)_P,\qquad
 \widehat F=\sum_I\ \sum_{J\subset I}|J|\,Y_J .
 \tag{RP38}
\]
每个子区间的所有取样独立于其它子区间。两份闭合须使用**同一个** \(\lambda_J\)。给定该值，均值恰为 \(\Delta(\lambda_J)\)，故 \(E\widehat F=-\log r_{\rm 终}\)，不涉及网格积分偏差。由 RP4，给定参数的方差所付代价为每个 \(I\) 至多 \(C V e_I/N_I\)。随机参数本身的方差由
\(\operatorname{osc}_J\Delta\le\int_J|\Delta'|\) 上控。得到
\[
 \operatorname{Var}\widehat F
 \le C\sum_I\left[\frac{V e_I}{N_I}
                 +\left(\frac{V e_I}{N_I}\right)^2\right].
 \tag{RP39}
\]
只估局部读数的条件方差还不够。RP33 的主项抵消恰好控制第二项。\(m\) 只取二或四，已并入常数。

写 \(w=\sum_I\sqrt{e_I}\)，取 \(0<\varepsilon\le1\) 及足够大常数 \(C_{11}\)，
\[
 N_I=\left\lceil C_{11} V w\sqrt{e_I}/\varepsilon^2\right\rceil,\qquad
 \boxed{\quad \operatorname{Var}\widehat F\le\varepsilon^2,\qquad
      2\sum_I N_I\le C_{12}
          \big(V\beta^{-1/456}\varepsilon^{-2}+\log\beta\big).\quad}
 \tag{RP40}
\]
由 \(\sum e_I\le w^2\) 直接代入。若只要渐近均方根 \(o(\varepsilon)\)，可把未知的充分大常数换成 \(\log(2+\beta)\)，份数另乘此慢增因子。它仍比同一精度下的 \(V\) 阶少一个趋零比率。逐边分部的运算成本没有并入独立场数。

每个固定 \(n\ge1\) 先取 \(\varepsilon=1/n\) 并用该慢增版，曲率试验有
\[
 \lim_{\rm orig}E(\widehat F-2J_n)^2=0,\qquad
 \lim_{\rm orig}\Pr\{n|\widehat F-2J_n|\ge\delta\}=0
 \quad(\delta>0).
 \tag{RP41}
\]
热秩试验换 \(2J_n\) 为 \(\log X_n\)。故例如沿同一历史，若有常数 \(c<45/128\)，最终每个 \(n\) 的
\(\limsup_{\rm orig}\Pr\{n\widehat F\le c\}>0\)，则 \(2nJ_n\le c\)，足以沿 RP17 回传。这是未检验的条件。RP37 本身没有提供 RP38 所要求的独立平衡起点。

## 8　权重不可由抽象正矩阵直接丢掉

仅为检验 RP12、16 中的权重，设 \(k=4,a=2,d=64\)，两态
\[
 T=\operatorname{diag}(1,z),\qquad C(v)=\operatorname{diag}(2e^v z^3,1),
      \qquad z\downarrow0 .
 \tag{RP42}
\]
在 \(v=0\)，\(D_{ij}=4z^6+z^{i+j-2},\ L_4=3z^3\)。
\(N_{aa},N_{dd},N_{ad}\) 的速度均趋零，然而
\(\Delta_J=-(\log r_J)'\to-2\)，
\(\Delta_X=-(\log r_X)'=4/3-8/5=-4/15\)。
因为 \(\cos\theta_+\to0\) 且 \(\gamma\to0\)，RP12、16 没有矛盾。这只反查从正算子代数和几条单位向量的导数直接拿掉权重的推法。它没有原 Wilson 历史、真实局部分部或原两端点。RP4、RP39 的未加权结论另用那些局部输入。

## 9　正反路径可用有限次随机热浴和重抽

RP38 给对数的估计量。若要保持 [DX40–45](../physical-defect159/README.md) 的可逆提议和接受位，还可直接给出一条实际的跳跃过程。沿 \(P\) 反走两段，在共同的 \(h\) 坐标接到 \(Q\)，再正走两段。中点换元保 Haar。以下用 \(y\) 为沿此路的参数，每小段 \(dy=|d\lambda|\)。取 \(0<\eta<1/2\)。在每小段独立排 Poisson 时刻，按时刻的真实律作如下两种事件。

* 每段以速率 \(\omega_I\) 对整场独立平衡重抽。
* 第二段另以每根可动边各自速率 \(\nu_I\) 作 RP34 的真条件热浴。第一段不作这项。

各次事件间在本段原坐标中保持场不变。反路倒序，采用相同的时刻律。每一步均是当前律上的可逆核。整场独立重抽仍是本节的额外前提。

令 \(\pi_y\) 为归一场律，\(h_y=\sqrt{\pi_y}\)，\(\Pi_y\) 为投到常数的整场重抽。把以下非负算子搬到共同的 Haar 二范空间，记 \(M_{h_y}\) 为乘法。
\[
 {\cal G}_y=\omega_I(1-\Pi_y)+\nu_I{\cal L}_y,\qquad
 B_y=M_{h_y}{\cal G}_y M_{h_y}^{-1},\qquad
 v'_y=-B_yv_y,\quad v_{\rm 始}=h_{\rm 始}.
 \tag{RP43}
\]
第一段省去热浴项。中点按保测坐标搬运 \(v,h\)。设 \(F,R\) 为从各自平衡端点开始的正反联合路径律，含时刻与事件种类，反路按正路次序记录。则
\[
 {\cal A}(F,R)=\langle v_{\rm 末},h_{\rm 末}\rangle,\quad
 \int\langle v_y,B_yv_y\rangle dy
    =\tfrac12(1-\|v_{\rm 末}\|_2^2)
    \le\tfrac12(1-{\cal A}(F,R)^2).
 \tag{RP44}
\]
确实，条件于时刻和种类，每个事件核 \(K\) 的正反联合权取几何平均后得到 \(M_{h_y}K M_{h_y}^{-1}\)，从起点向终点迭乘再与 \(h_{\rm 末}\) 点乘。可由给定其余坐标的单边详细平衡直接核对，未动边上的确定核不需要有密度。见 [路径估计 §三](../../2026-12-03/seam-motion/PATH.md)。对时刻取平均，在长 \(dy\) 的小区间内零次、一次及至少两次事件分别贡献恒等减总速率、各核乘其速率、以及 \(O(dy^2)\) 的算子误差，故给 RP43。每个固定有限格总速率有限，所得微分方程只在证明中使用。第二式对范数平方求导。

在原加权空间写 \(g=v_y/h_y\)。利用 \(B_yh_y=0\)，
\[
 \begin{aligned}
 |(\langle v_y,h_y\rangle)'|
   &=\tfrac12|\langle g,H_c\rangle_{\pi_y}|\\
   &\le\tfrac12\langle v_y,B_yv_y\rangle^{1/2}
     \left[\frac{\operatorname{Var}(H+D_0)}{\omega_I}
              +\frac{\sum_i E D_i^2}{\nu_I}\right]^{1/2}.
 \end{aligned}
 \tag{RP45}
\]
沿 \(P\) 反走只改符号。第一项用整场投影，第二项用 RP35，第一段 \(D_i=0\) 直接略去。令 \(W_*\) 为方括号的全路积分。由 RP44 和 Cauchy
\[
 (1-{\cal A})^2\le(1-{\cal A}^2)W_*/8,\qquad
 1-{\cal A}\le W_*/4.
 \tag{RP46}
\]
取 \(w\) 如 RP40，\(C_{13}\) 足够大，
\[
 \begin{aligned}
 \omega_I&=C_{13}Vw\sqrt{e_I}/\eta^2,\qquad
 \nu_I=C_{13}V\beta^{3/100}\log(2+\beta)/\eta^2,\\
 \mathrm{TV}(F,R)&\le\eta,\qquad
 E N_{\rm 整场}\le C_{14}{\cal B}/\eta^2,\qquad
 E N_{\rm 热浴}\le C_{14}V^2\beta^{13/400}\log^2(2+\beta)/\eta^2 .
 \end{aligned}\tag{RP47}
\]
RP4、36 使 \(W_*\le C\eta^2/C_{13}\)。可动边数至多 \(C V\beta^{1/400}\)，给最后一项的总单边数。这条路减少独立平衡调用，但增加了显式的局部演化成本。若要求次数有事前硬上限，可只在两类总数各不超过其期望四倍向上取整的时刻表上抽样。此事件由时刻及种类决定，两向概率相同且至少一半。亲和损失至多放大两倍，预先相应增大常数。无须限制每一步实际场的大小。

在相邻事件间按场不动时的未归一密度比相乘，含首尾两段，得 \(U=r\,dR/dF\)，中点用同一化的 \(h\)。从平衡 \(P\) 端出发，取 \(\min(1,U)\) 接受，因 \(r\le1\)，
\[
 (1-\eta)r\le p_{\rm acc}\le r.
 \tag{RP48}
\]
若按 DX45 同时连乘 \(q\) 份，每份以 \(\eta/\sqrt q\) 排速率，乘积亲和度给相同相对误差，目标 \(r^q\)。独立平衡场总份数为 \(O(q^2{\cal B}/\eta^2+q)\)，热浴总数也按 RP47 乘相应因子。

逐起点的 DX43 版本只需把连续路两端截在 \(b=\beta-d_0/(6mV)\)，\(0<d_0<1/10\)。端外各留原坐标的一次极近改权。在极近窗**各独立重抽一次**，使给两端 \(x,y\) 后的中间正反路径因子正是上面截短路的 \(F,R\)。RP4 的积分上端对截短段仍成立。两端密度比仍在 \([e^{-d_0},e^{d_0}]\)。用 \(U/(1+U)\) 和反向倒数接受，DX42 的较小密度下界只需中间因子的重叠至少 \(1-\eta\)，两向拒绝率仍用条件 Jensen。再按 DX43 于前后各作一次极近独立提议和端点整场热浴扫及其逆序，所得两闭合可逆核逐起点含有 \(e^{-2d_0}(1-\eta)\) 份完整目标律。这里的极近窗离普通原端极近，这一前提仍重，RP37 没有自动保证它。

## 10　物理对照与复算

### 10.1　物理护栏

* **紧 \(U(1)\) 的 Maxwell 支和三色自由 Maxwell。** 在相应非零模存在时，长轴 \(x\) 的 \(\pm1\) 一对单横极化振子，\(E=2\pi/x,\ w=t_{\rm ph}E\)。由几何级数
  \[
    X_{\rm pair}=\coth^2(w/2),\qquad
    J_{\rm pair}=\log\frac{(1-e^{-33w/2})^2}
                      {(1-e^{-w})(1-e^{-32w})}.
  \]
  同比方盒 \(x=Y,\ t_{\rm ph}=Y/2\) 给 \(YE=2\pi,\ w=\pi\)，曲率约 \(0.04417544\)。固定 \(Y,Z,t_{\rm ph}\) 先伸长 \(x\)，则 \(YE\to0,\ X_{\rm pair}\sim4/w^2,\ J_{\rm pair}\to\log(33^2/128)\)。若保持 \(t_{\rm ph}=x/4\) 而横宽固定，则 \(YE\to0,\ w=\pi/2\)，曲率约 \(0.23304185\)。一色有两份横极化，三色有六份，独立因子 \(X\) 相乘、\(J\) 相加。零模、平坦角及通量要另计。两种极限顺序不交换，也未将三球散度系数用于紧圆。
* **四维 Banks–Zaks、热 \(\mathcal N=4\)。** 若在共形固定点、费米子时间反周期、零模处理相容时，同形放大的有限无量纲热谱有两个不同指数，严格对数凸性就允许固定正 \(J\)。局部更新使切口得分的大部分相关消去，与此完全相容。没有移用纯规范的相回传前提。
* **三维 Ising 解禁闭临界。** 固定 \(Z=Z_c\) 后其余三边同比放大若留下非平凡临界热谱，曲率可不趋零。固定 \(Y,Z_c\) 先伸长 \(x\) 所见的有限横宽隙，与临界三边增长和原问题四边增长分别检验。

### 10.2　复算入口

在项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-response160/check.py
~~~

仅 Python 3 和 NumPy。离线、确定性，不写文件。检查 16 组加权格复形截断及其高斯二次型，非交换四元数群两顶点三边的 28 个轨道、两种闭合和端片角度，81 个状态的单边热浴谱不等式，六状态表的 1296 条给定时刻路径和随机时刻亲和度。幂次用有理数。小群和矩阵的数值检查用于核对代数、符号和配对，不能代替连续群的极限证明或低温证书。


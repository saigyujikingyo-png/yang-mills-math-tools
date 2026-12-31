# 穿面配对给真实热窗里的非中心上端

2026-12-29。与[联合 Haar 判据](../physical-splitspin281/Haar.md)独立。本页直接估计整层左乘夹在两只 Gauss 正热窗间的矩阵元。第 5 节给一个真空例子，说明压低方向边差和物理能量后仍会有角信号。

## 1　几何与结论

沿 [SKT §1、3](../physical-socket261/README.md) 的四维各向同性基本表示 \(SU(2)\) Wilson 原史。将测谱方向称为时间。在三维空间片中选一固定空间轴为法向，在此轴的一个或若干平面上标出穿过平面的整层正键 \(a_{\ell i}\)，每层下端点 \(i\) 组成一个二维周期格，轴长 \(\asymp k\)。所有原键均按原作用积分。可把 SKT 中的 \(x\) 用作测谱方向、\(t\) 用作本页法向。所选层数可增长。先固定各 \(g_{\ell i}\in SU(2)\)，令
\[
 S_g q=(g_{\ell i} a_{\ell i},\text{余键}),\qquad
 (L_g f)(q)=f(S_g q),\qquad
 \theta_i=\arccos\Re g_i,\qquad b_i=\sin\theta_i .
\]
层标在求和中略去。\(q\) 是完整空间片。记 \(T\) 为首根归一的一步 Gauss 传递，\(\Pi=1_{[e^{-E/k},1]}(T)\)，\(m\) 是普通圆步数，\(K_m=\operatorname{Tr}T^m\)，
\(H=e^{mE/k}K_m\)。对保留原圆的单片分布 \(p_m\)，[WG2](../physical-spingate278/README.md) 给窗内单位列 \(|f|^2dq\le H p_m(dq)\)，\(dq\) 是积 Haar。只取真空可先在各有限格送 \(m\to\infty\)，此时 \(H=1\) 且 \(p_\infty=\psi^2dq\)。

对每层内正横边 \(ij\) 各算一次，定义
\[
 W(g)=\sum_{\ell,ij}
  \left[\beta|e^{\mathrm i\theta_i}-e^{\mathrm i\theta_j}|^2
        +\log(1+\beta b_i b_j)\right].
\]
有绝对常数 \(c,C>0\)，充分大 \(\beta\) 下
\[
 \boxed{\displaystyle
       \|\Pi L_g\Pi\|\le \min\{1,C\sqrt H\,e^{-c W(g)}\}.}       \tag{R1}
\]
不把该上端延伸到只夹一头的范数。各层整层共用中心号时 \(W=0\)。若一整层 \(A\) 根键都用同一 \(g\)，则
\[
 \|\Pi L_g\Pi\|\le C\sqrt H(1+\beta\sin^2\theta)^{-c A},\qquad
 \int\|\Pi L_g\Pi\|^2 dg\le CH(\beta A)^{-3/2} .               \tag{R2}
\]
积分式要求 \(A\) 充分大。用 \(dg\) 的径向密度 \((2/\pi)\sin^2\theta\)、\(\sin\theta\asymp\theta\) 于半区间和代换 \(r=\sqrt{\beta A}\theta\) 即得。可用 \((1+z/A)^A\) 随 \(A\) 增加的单调性给出可积主项。对含 \(s\) 层、逐层一只独立 Haar 元的表，也可直接将 R1 的指数按层积分，得到 \(CH\prod_\ell [C'(\beta A_\ell)^{-3/2}]\)，无需重复乘 \(H\)。式 R2 只述 Haar 均方，零角和中心翻转仍能有范数一。

## 2　匹配上的真实面矩

取每层若干两两无共同端点的横边构成匹配，允许跨层同时取，所有下端顶点仍互异。对所取边 \(r=(i,j)\) 记下端横键 \(V_r\)，上端横键 \(V'_r\)，穿面为
\[
 P_r=a_i V'_r a_j^{-1}V_r^{-1},\qquad
 P_r(S_g q)=g_i P_r(q)\widetilde g_j^{-1},\qquad
 \widetilde g_j=V_r g_j V_r^{-1}.                                 \tag{R3}
\]
不同层可以相邻，上端键可以在别处充当下端键。所有面均含法向轴，故对任意子集 \(J\)，由[逐轴减权 A1](../physical-allspin280/Local.md) 或 [DX6](../physical-defect159/README.md) 有
\[
 E\exp[(\beta/2)\sum_{r\in J}v(P_r)]\le 2^{3|J|/2},
 \qquad v(P)=1-\Re P.                                             \tag{R4}
\]
**给定这组匹配的所有 \(V_r\) 后 R4 仍成立。** 匹配键由互异端点的点规变换为独立 Haar，且不改变任何穿面实部。给定 \(V_r\) 后，用起点为 \(u_r\)，终点为 \(V_r^{-1}u_rV_r\) 的点规保持所有给定键，起点处 \(P_r\) 各自按 \(u_r\) 共轭。这说明给定 \(V\) 和全部实部，虚部按各自模长独立取球面对称分布。上述断言只需对原律作一次紧群平均，零虚部按零处理。此处没有给定全部下端场。

给 \(V\) 后对任意实向量 \(\xi_r\in\mathbb R^3\)，有
\[
 E\left[\exp(\sum_r\xi_r\cdot\Im P_r)\mid V\right]
                  \le \exp(C\sum_r|\xi_r|^2/\beta).               \tag{R5}
\]
证明如下。设 \(u_r=|\xi_r|^2/\beta\)，\(z_r=|\xi_r|\,|\Im P_r|\)。球面对称使条件指数矩至多为 \(\prod_r\cosh z_r\)。由 \(|\Im P|^2\le 2v(P)\) 与 \(z\le \beta v(P)/4+2u\)，
\[
 \cosh z_r-1\le z_r^2 e^{z_r}/2
   \le C u_r e^{2u_r} e^{\beta v(P_r)/2}.
\]
展开 \(\prod(1+(\cosh z_r-1))\)，对所选子集用 R4 后，所得乘积至多 \(\prod(1+C u_r e^{2u_r})\le e^{C'\sum u_r}\)。同样，对 \(0\le w_r\le 4\)，由 \(e^{(w_r/4)z}\le1+(w_r/4)(e^z-1)\) 展开，
\[
    E[e^{(\beta/8)\sum_r w_r v(P_r)}\mid V]\le e^{C\sum_r w_r}.    \tag{R6}
\]
面角实部之间没有独立性要求。

## 3　一只实标量分开源和像

记 \(h_r=g_i\widetilde g_j^{-1}\)，\(d_r=|1-h_r|\)，\(D_V=\sum d_r^2\)。用四元数实内积，定义
\[
       Z_g(q)=\sum_r\langle h_r-1,P_r(q)\rangle,
       \qquad E_g=\{q:Z_g(q)\ge0\}.
\]
给定 \(V\) 后，\(Z_g(q)\) 的实部贡献为 \(-\frac12\sum_r d_r^2\Re P_r\)。对 \(Z_g(S_g q)\)，把左右乘移到第一个因子，该因子为 \(1-g_i^{-1}\widetilde g_j\)，模长仍为 \(d_r\)，实部变为 \(+d_r^2/2\)。两种虚部贡献都适用 R5，系数平方和至多 \(D_V\)。由 R6 与指数 Markov，\(\sum d_r^2 v(P_r)>D_V/2\) 的条件概率至多 \(e^{-c\beta D_V}\)。在余集两种误判都需相应虚部单向偏差至少 \(D_V/4\)。用 R5 取指数参数 \(c'\beta\) 得
\[
       p_m(E_g\mid V)+p_m(S_g^{-1}E_g^c\mid V)
                       \le C e^{-c\beta D_V}.                    \tag{R7}
\]
\(D_V=0\) 只用常数上端。对匹配的独立 Haar 下端键再积分。单边因 \(\cos\) 夹角均匀于 \([-1,1]\)，精确积分为
\[
 \exp[-c\beta |e^{\mathrm i\theta_i}-e^{\mathrm i\theta_j}|^2]
 \frac{1-e^{-4c\beta b_i b_j}}{4c\beta b_i b_j}.                 \tag{R8}
\]
零点取极限一。对 \(a\ge0\)，\((1-e^{-a})/a\le(1+a/2)^{-1}\)，可由 \((1+a/2)e^{-a}\ge1-a/2\) 得到。故 R7 的无条件上端为 \(C e^{-c W_{\rm match}(g)}\)。

各层横边用有界种颜色分成匹配，贪心至多七种。取使 \(W_{\rm match}\) 最大的一色，平手固定破开，允许依已定的 \(g\) 选择。于是
\[
                 p_m(E_g)+p_m(S_g^{-1}E_g^c)\le C e^{-c W(g)} .
                                                                    \tag{R9}
\]
对窗内单位列计算 \(\int \bar f(q)u(S_g q)dq\)，按 **\(S_g q\in E_g\)** 与否分组。前组在 \(u\) 端换元得到 \(p_m(E_g)\)，后组在 \(f\) 端得到 \(p_m(S_g^{-1}E_g^c)\)。各组另一个端点只用积 Haar 下单位二范，故得 R1。

紧致 \(U(1)^3\) 上整层常平移使每个穿面原样不动。R8 的第二因子来自独立点规所给的相对转轴，阿贝尔群中没有此因子。整层常平移事实上是平坦通量对称，不能由本方法抹去。

## 4　由确定表到依赖下端的选择

沿 SKT6、7 的场景。\(c(q)\) 只读未改键，\(\Lambda_c(dg)\) 是次概率，取
\[
  (K u)(q)=\int u(S_g q)\,d\Lambda_{c(q)}(g),\qquad
  D(g)=\beta\sum_\ell\min_{z=\pm1}\sum_i
                 \arccos^2(z\cos\theta_{\ell i}).
\]
这包括任意只作用于一整层键的非负 Haar 二范收缩在两端 Gauss 投影后的表示，见 SKT6 的上端点规平均。该约化要求控制不读上端点规会改变的键，且多层时互不相邻。若直接提供上述左乘表，允许相邻层。把缺失质量补给墓地符号，\(g\) 在墓地不计任何事件。记隶属原圆的联合律及其积边缘为
\[
 P(dq,dg)=p_m(dq)\Lambda_{c(q)}(dg),\qquad
 Q=p_m\otimes\bar\Lambda,\qquad I=D_{\rm KL}(P\Vert Q)=I_{p_m}(c;g).
\]
这里 \(\Lambda\) 已补足。令 \(K_>\) 只保留 \(D>(\log k)/10\) 的实际操作。在 \(\beta\to\infty,\ \beta=O(\log k)\) 下，
\[
 \boxed{\displaystyle
 \|\Pi K_>\Pi\|\le C\sqrt H\,
   \min\left\{1,\sqrt{(I+\log 2)/\sqrt\beta}\right\}.}             \tag{R10}
\]
若 \(I=0\) 可直接改用 \(C\sqrt H\,e^{-c\sqrt\beta}\)。若只从 \(M\) 份预置的次概率表中按 \(c\) 选一份或作凸混合，也有 \(C\sqrt{HM}\,e^{-c\sqrt\beta}\) 上端。常数可依赖 \(\beta/\log k\) 的上界。

先核实几何事实
\[
            D(g)>(\log k)/10\quad\Longrightarrow\quad
            W(g)\ge c\sqrt\beta.                                 \tag{R11}
\]
写 \(s_i=\sqrt\beta b_i\)，则 \(\sum_{ij}|s_i-s_j|^2\le W\) 且 \(\sum_i\min(s_i^2,1)\le C W\)。后式每点取第一横向邻点 \(j\)，若 \(s_j<s_i/2\) 用平方差，否则用 \(\log(1+s_i s_j)\)。设 \(W<\sqrt\beta\)，则 \(r_i=(s_i-1)_+\) 的总支撑数至多 \(CW\)，故各层每行每列都有零。每个 \(r_i\) 分别不大于本行和本列的总变差。相乘再求和，并用每个方向至多 \(2|\mathrm{supp}\,r|\) 条边有非零差，得
\[
   \sum_i r_i^2\le
   \left(\sum_i|\partial_1 r_i|\right)
   \left(\sum_i|\partial_2 r_i|\right)\le C W^2 .
\]
故 \(\sum_i s_i^2\le C(W+W^2)\)。若 \(W<c_0\sqrt\beta\) 且 \(c_0\) 足够小，则每个 \(b_i<1/2\)。每层实部符号必一致，否则邻点异号使第一项至少为 \(3\beta\)。用各层共同号得 \(D\le C\sum s_i^2\le C(W+W^2)\)，取 \(c_0\) 再小即与前提冲突。

对两只事件
\[
 A_1=\{D>(\log k)/10,\ S_g q\notin E_g\},\qquad
 A_2=\{D>(\log k)/10,\ q\in E_g\}
\]
由 R9、11 知 \(Q(A_j)\le C e^{-c\sqrt\beta}\)。二元相对熵给 \(P(A_j)\log(1/Q(A_j))\le I+\log2\)。因 \(c(S_gq)=c(q)\)，\(dq\Lambda_{c(q)}(dg)\) 在 \((q,g)\mapsto(S_g q,g)\) 下不变，按 R9 后的直接分法对两头各作一次 Cauchy，得 \(\|\Pi K_>\Pi\|\le\sqrt H(\sqrt{P(A_1)}+\sqrt{P(A_2)})\)。有限菜单直接由每只预置表的 R9 求和。这里没有把 \(p_m\) 当作换元不变。也可绕开互信息，直接要求 \(H(P(A_1)+P(A_2))=o(1)\)。

**接原词。** 在 SKT §1 指定的形状、控制与时间带余量上，固定正热窗有 \(H=O(1)\)。假设 \(I=o(\sqrt\beta)\) 即可去掉大 \(D\) 部分。对剩余整份直接用 [SKT5、7–8](../physical-socket261/README.md)，其二阶面权比开核范数至多 \(\sqrt k\,\|B\|\)。于是同一对非负原词 \(G_++G_-\le1\)、中心翻转 \(\tau\) 满足
\[
 \|\Pi(K-V_{G_+}-V_{G_-}\tau)\Pi\|
       \le C_{\lambda,s} k^{-1/12}+\|\Pi K_>\Pi\| .                \tag{R12}
\]
不同形状使用 R10 时逐形状保留其 \(H,I\)，预置表则只需热迹上端。按 SKT 原有近首列分组的其余假设，在每个组上得到 \(A_C I+B_C\tau\)，系数非负、和至多一。此条无需另验独立上端试验 \(J\) 接近一。它不保证和为一，也没有给任意依整张下端选择连续 \(g\) 的控制证出信息预算。这里的 \(I\) 是**共同换元表**要求的控制信息，不能改成最后一位输出的信息量。

## 5　恰在临界角的真空读数

单层 \(A\) 根键都用同一左乘，设 \(F(h)=\langle\psi,L_h\psi\rangle\in[0,1]\)。由各下端点规，\(F\) 是类函数。平移整层时它不变。R2 与 [WG1](../physical-spingate278/README.md) 给
\[
  1-C\beta A d(h,1)^2\le F(h)\le C(1+\beta\sin^2\arg h)^{-c A}.
                                                                    \tag{R13}
\]
左式在原有限普通圆上只改所选空间片的这批键，对全概率用 WG1，再投影到该片。两单片密度的 Hellinger 平方送真空极限得 \(2-2F(h)\)。不需把单片边缘当作六钉条件律。右式在固定格先送真空极限。由 \(A\to\infty\) 知角度 \(o((\beta A)^{-1/2})\) 时 \(F\to1\)，\(\beta A\sin^2\arg h\to\infty\) 时 \(F\to0\)。整层中心翻转固定严格正首列，故近负号端相同。

对输入 \(g=\cos\theta+n\sin\theta\)，用一只独立球面轴 \(m\)，取
\[
 h(g,m)=[g,\exp(t m)],\qquad t=M/\sqrt{\beta A},\qquad
 B(g)=\int F(h(g,m))\,d\sigma(m).                                 \tag{R14}
\]
实际先按轴作随机酉操作，两端取严格真空列再平均。可在两端先加 Gauss 投影，矩阵元相同。若要概率读数，可用真空投影成功率 \(\int F(h(g,m))^2d\sigma(m)\)，下述两档同时成立。辅助轴在所报矩阵元外积掉。\(B\) 位置无关、轴向无关，故沿真键的同步边差恰为零。

由 \(|1-h|=2\sin\theta\sin t\,|n\times m|\)，选定足够大的常数 \(M\)，再取小常数 \(a>0\)。若 \(\sin\theta\le a/M\)，R13 给 \(B>9/10\)，也可让平方读数同样大。若 \(\sin\theta\ge 1/2\)，先去掉 \(|n\times m|<\epsilon\) 的小固定球帽，余下 \(\beta\sin^2\arg h\ge cM^2\epsilon^2/A\)。R13 右端的上极限至多 \(C e^{-c'M^2\epsilon^2}\)。依次选 \(\epsilon,M\) 后有 \(B<1/10\)。两个角集的 Haar 质量均为固定正数，故
\[
       D_{\rm syn}(B)=0,\qquad \liminf\operatorname{Var}_{dg} B>0 .
                                                                    \tag{R15}
\]
这是真正的零能两端。只需一层、每键上同一输入用两次。使用 \(U(1)^3\) 时 R14 的交换子恒等。R15 针对随机化后读出的低能矩阵元，未把它说成逐辅助轴给定的联合试验。它显示额外径向小量确有必要。这里仍没有物理质量隙结论。

## 6　连续选表时只算近似表的信息

R10 有一个容许失真的版本，避免确定连续选择的互信息动辄无穷。令
\[
     r_\beta=\sqrt{\beta\log(2+\beta)}.
\]
先将 R11 右端加强到 \(c r_\beta\)。只需把原证截断换成 \(u=\beta^{1/8}\)。若 \(W<c_0 r_\beta\)，\(\#\{s>u\}\le CW/\log(2+\beta)\)，这是沿第一邻边在 \(s_j<s_i/2\) 时用梯度项、其余用对数项所得。对 \((s-u)_+\) 应用同一逐行逐列界，另有 \(\sum\min(s_i,u)^2\le C u^2 W\)。于是
\[
   \sum_i s_i^2\le C(\beta^{1/4} W+ W^2/\log(2+\beta)).
\]
第一项在所述范围为 \(o(\beta)\)，第二项至多 \(C c_0^2\beta\)。与 R11 末段相同得到矛盾。故 R10 后的所有衰减指数和信息预算中的 \(\sqrt\beta\) 均可换成 \(r_\beta\)。

对实际换元 \(g\) 和近似表 \(h\) 用同一只核 \(\Lambda_c(dg,dh)\)，包含墓地符号。只在 \(D(g)>(\log k)/10\) 的部分要求近似。定义 \(\delta\) 为在原联合律下该部分中至少有一式不成立的质量
\[
       W(h)\ge c_* r_\beta,\qquad
       \beta\sum_i |g_i-h_i|^2\le \epsilon W(h) .                 \tag{R16}
\]
\(c_*>0\) 固定，\(\epsilon>0\) 取足够小的绝对常数。记 \(I'=I_{p_m}(c;h)\)，在小 \(D\) 部分可直接用固定的墓地符号作 \(h\)。则
\[
  \|\Pi K_>\Pi\|\le C_{c_*}\sqrt H
       \left(\sqrt\delta+\sqrt{(I'+\log2)/r_\beta}\right).        \tag{R17}
\]
近似只用来选判据，真实积分仍按 \(S_g\) 换元。

为证此式，匹配和检测量 \(Z_h,E_h\) 依 \(h\) 选取。给定固定 \(h\)，对 R7 中相应的 \(D_V(h)\)，由 R8、匹配选择与 Markov 得
\[
       p_m\{\beta D_V(h)<c_1 W(h)\}\le e^{-c_2 W(h)}
\]
其中 \(c_1>0\) 足够小。R7 的同一证明允许将 \(Z_h(S_h q)>0\) 的正确判决加强到 \(Z_h(S_h q)>D_V(h)/8\)，失败仍至多 \(C e^{-c W(h)}\)。另一方面按 R3 与匹配两端互异，
\[
  |Z_h(S_g q)-Z_h(S_h q)|
       \le \sqrt{D_V(h)}\left(2\sum_i |g_i-h_i|^2\right)^{1/2}.
\]
在 R16 和 \(\beta D_V(h)\ge c_1 W(h)\) 下，取 \(\epsilon<c_1/128\)，右边小于 \(D_V(h)/8\)。所以源端的失败可由仅看 \((q,h)\) 的两个小事件覆盖。目标端直接用 \(E_h\)。这些事件都带 \(W(h)\ge c_* r_\beta\) 的限制，在 \(p_m\otimes\bar\Lambda_h\) 下概率至多 \(C e^{-c c_*r_\beta}\)。因未改控制不变，带近似表的 Haar 换元仍保测，故 R10 的二元熵和两端 Cauchy 证明原样成立。漏掉的质量在源端付 \(\sqrt{H\delta}\)。这证明 R17。没有对任意连续选择断言存在符合条件的低信息近似。

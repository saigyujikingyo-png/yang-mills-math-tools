# 第 233 轮　整色热浴与原群扩散的双向比较

2026-12-27，式号 SWD。[有限复算](check.py) · [Lean 引理](Audit.lean) · [主稿 WLV](../physical-walls233/README.md) · [交换投影 DXT18](../physical-fibres233/README.md)

对同一份冻结资料、同一批活动私边，依次更新四色可把任一低热浴能量的函数送入低梯度能量的函数。反过来，每根边按速率一单独重抽的总能量也由原群梯度能量控制。两向常数均不随体积、冻结值或裸耦合增长。第二个方向的困难在于条件单边合力可以精确为零。下文把一根共面邻边留在积分中，利用两个单位三球上的混合二阶导数控制这个区域。

[NG3–13](../physical-reverse207/README.md) 已证明共面两边反向比较、整色热浴往返与扩散的算子比较。[NH40](../physical-ward208/README.md) 已将两边论证用于区间规变。本文给一份有显式常数的证明，直接构造每色只更新一次、保留外部反号及振幅的平滑函数，另处理含变号投影的预解式与同源谱质量。

## 1　有限格上的结论

沿 [WLV2](../physical-walls233/README.md) 取四维基本表示 \(SU(2)\) 普通 Wilson 圆，周期 \((t,x,y,z)=(4,4,8,32)k\)，正键为单位四元数，负键取逆，正面各一次 \(e^{-\beta(1-\Re U_p)}\)，实部为实半迹，\(\beta>0\)。单位三球用圆度量及概率 Haar。去程 \(0\le x\le2k\) 的 \(t=0,2k\) 两行空间边为 \(B\)，含四角 \(y,z\) 键，\(x\) 键从 \(0,\ldots,2k-1\) 起步。给 \(B\) 的实得值，两份完整私场条件独立。以下各式逐个 \(B\) 成立，再按 \(B\) 真边缘积分也成立。所有梯度只沿两份私键，所有范数都按同一真律 \(\mu\) 计算。

令 \(P_e\) 为只重抽正私键 \(e\) 的条件期望，按 [SC2](../physical-scales159/README.md) 在两份使用同一四色。四轴编号为 \(\mathbb F_2^2\)，\(M(a,b)=(b,a+b)\)，边 \((z,i)\) 颜色为 \(Mi+\sum_j(z_j\bmod 2)(i+j)\)。面轴 \(i,j\) 的对边相差 \(i+j\)，另两边相对前两边的差模 \(\langle i+j\rangle\) 等于 \(M(i+j)\ne0\bmod\langle i+j\rangle\)。故每面恰有四色。同色在给其余场后成积，整色重抽 \(P_c\) 为该色各 \(P_e\) 之积。用颜色编号 \(1,\ldots,4\)，定义
\[
 \begin{gathered}
 E(f)=\sum_c\|(I-P_c)f\|^2,\qquad E_1(f)=\sum_e\|(I-P_e)f\|^2,\qquad
 L_c=\sum_{e\in c}\nabla_e^*\nabla_e,\\
 H=\beta^{-1}\sum_c L_c,\qquad T_1=P_1,\quad T_j=e^{-L_j/[6(j-1)\beta]}\ (j=2,3,4),\qquad T=T_4T_3T_2T_1 .
 \end{gathered}                                                     \tag{SWD1}
\]
伴随相对于 \(\mu\)。梯度能量在一阶 Sobolev 域外取无穷。基本结论是
\[
 \boxed{\quad
 \|f-Tf\|^2\le E(f),\qquad
 \beta^{-1}\|\nabla Tf\|^2\le72 E(f),\qquad
 E(f)\le E_1(f)\le 4096\beta^{-1}\|\nabla f\|^2 .
 \quad}                                                            \tag{SWD2}
\]
本稿 \(D\) 专指自伴有界附加项，主稿 WLV21 的缩放微分在此写作 \(\beta^{-1/2}\nabla\)。给定任一 \(0\le D\le I\)，置 \(A=D+\sum_c(I-P_c)\)，\(G=D+H\)，\(R_s(J)=(I+sJ)^{-1}\)。特别可取 \(D=I-U_m^-\)，此时 \(A=5(I-\mathcal L_m)\) 用 WLV13 的归一。对任意 \(t\ge0\)，令 \(s=t/72\)，有算子序
\[
 \boxed{\quad
 R_{4096t}(G)\ \le\ R_t(A)\
       \le\frac1{1+s}I+\frac{s}{1+s}R_{1+s}(G) .
 \quad}                                                            \tag{SWD3}
\]
因而所有源可同时使用。右端首项允许扩散生成元有无界高频。把固定谱窗宽度送到零后，两边保留的源质量相等，详见 §6。这里用的是辅助更新时间。

## 2　按整色付费的平滑

先取任意预定有限列正自伴收缩 \(0\le K_j\le I\)，不要求核逐点非负。写 \(h_0=f,\ h_j=K_jh_{j-1}\)，
\[
 d_j^2=\|h_{j-1}\|^2-\|h_j\|^2,\qquad
 p_j=\langle f,(I-K_j)(I+K_j)^{-1}f\rangle .
\]
用 \((I-K_j)=[(I-K_j)/(I+K_j)]^{1/2}(I-K_j^2)^{1/2}\) 和 Cauchy，对每个前缀 \(r\) 有
\[
 \begin{split}
 \|h_r-f\|^2+\Delta_r
  &=2\Re\sum_{j\le r}\langle f,(I-K_j)h_{j-1}\rangle
    \le 2\sqrt{p\Delta_r},\\
 \|h_r-f\|^2+(\sqrt{\Delta_r}-\sqrt p)^2&\le p,\qquad
 \Delta_r=\sum_{j\le r}d_j^2,\quad p=\sum_{j\le r}p_j .
 \end{split}                                                       \tag{SWD4}
\]
故 \(\Delta_r\le4p\)。同一证明适用于任意子段，从该子段首端重新输入 \(f\)。投影时 \(p_j=\|(I-K_j)f\|^2\)，扩散 \(K_j=e^{-uJ}\) 时标量乘子为 \(\tanh(uJ/2)\le uJ/2\)。尤其 \(K_j=T_j\) 时 \(p_j\le\|(I-P_j)f\|^2\)，因为只依色外的函数被 \(T_j\) 固定。这给 SWD2 的距离界。

第一色直接用热浴，余下三色各取 \(t_0=[6(j-1)\beta]^{-1}\)。在第 \(j\ge2\) 色内令 \(v_a=e^{-aL_j}h_{j-1}\)，\(0\le a\le t_0\)。记 \(\nabla_i\) 为第 \(i\) 色全体私边的梯度。能量单减和耗散恒等式给
\[
 2\int_0^{t_0}\|\nabla_j v_a\|^2da=d_j^2,\qquad
 \|\nabla_j v_{t_0}\|\le d_j/\sqrt{2t_0}.                           \tag{SWD5}
\]
已处理的 \(i<j\) 色用各球上的正交不变标架。写作用为 \(S=-\log(d\mu/d{\rm Haar})\)，其加常数不影响微分。沿第 \(i\) 色求导与第 \(j\) 色的球 Laplace 交换，作用漂移给
\[
 \partial_a\nabla_i v_a=-L_j\nabla_i v_a-(\nabla_i\nabla_j S)\nabla_jv_a,
 \qquad \|\nabla_i v_{t_0}\|\le \|\nabla_i h_{j-1}\|+
                   6\beta\sqrt{t_0/2}\,d_j.                       \tag{SWD6}
\]
确实每张面只给一个指定异色邻边。沿两个不同位置各微分一次，左右乘及取逆保持四元数长度，实部的绝对值不超过两速度长度之积。故每张面对应块范数至多 \(\beta\)，行列的块范数和至多 \(6\beta\)，两份场之间无交叉块。对积分公式用分量收缩与 SWD5 即得。

第一色的重置梯度为零。令 \(g_i=\beta^{-1/2}\|\nabla_i Tf\|\)，从各自重置时刻向后累加，
\[
 \frac{g_i}{\sqrt3}\le \sqrt{i-1}\,d_i+\sum_{j>i}\frac{d_j}{\sqrt{j-1}},
 \qquad \sum_i g_i^2\le18\sum_{j=2}^4 d_j^2\le72E(f).             \tag{SWD7}
\]
前项拆成 \(i-1\) 个 \(d_i/\sqrt{i-1}\)，在 \(i=1\) 时省去。每行正好三项，平方用 Cauchy，再对四行求和，每个 \(j\ge2\) 的 \(d_j^2\) 在重置和后续影响中各计一份。若希望四色都作时长 \(1/\beta\) 的扩散，记算子为 \(T^{\rm eq}\)。同一证明给 \(\sqrt{2}g_i\le d_i+6\sum_{j>i}d_j\)，上三角矩阵平方元素和 \(4+6\cdot36=220\)，故 \(\beta^{-1}\|\nabla T^{\rm eq} f\|^2\le440 E(f)\)。两种方案都有 SWD2 的距离界。
光滑输入的证明对一般二范输入由稠密性和梯度闭性延拓。由同色条件成积，\(I-\prod_{e\in c}P_e\le\sum_{e\in c}(I-P_e)\)，这给 SWD2 第三个不等式。若一色有多根边，在条件积空间把各边均值零的单位向量相乘，整色方差为一，单边方差和等于根数。故 [FO12–13](../physical-fisher159/README.md) 中逐边收费的右端本身不够推出 SWD7。

**支撑及变号。** 以正键起点计 \(x\) 层，只变私键。每色热核在给其余场后是积核，单项只读本边和共面邻边。不读的更新可积分为一。耦合两输入在不受影响处的抽取，得
\[
 {\rm osc}_{x}(Tf)\le {\rm osc}_{[x-4,x+4]}(f)
              \le\sum_{d=-4}^4{\rm osc}_{x+d}(f).                 \tag{SWD8}
\]
这里取环距，振幅指这一批私键任意变动所得最大差。对有界可测函数取给定代表或本质振幅，\(T\) 仍保持绝对上界和均值。若 \(f\) 只读距 \(k,3k\) 两缝均大于 \(m+5\) 的私键及任意 \(B\)，并在 [DXT18](../physical-fibres233/README.md) 的换名下反号，则 \(U_m^-Tf=Tf\)。逐色删去无关步骤，留下的每个被更新私键及其邻域同属完整换名区或不换名区，同址异份同色且 \(B\) 共同。因此作用于这些输入时该色核与换名交换。四步后仍不读两处积去的内部。此处没有在任意输入上宣称整扫与变号投影交换。

## 3　一个辅助共面边与两个球

对每根正私键 \(e\)，取平行正键 \(j(e)\) 为沿 \(y\) 平移一格的同名键，若原键沿 \(y\) 则沿 \(z\) 平移一格。冻结集合在两种平移下都不变。这是私边置换，每一对恰共一张面。给两边以外的完整场后，把第二个四元数作一次由外部决定的正交变换，面乘积的实部成为内积，余下每根各有五张线性面。于是两边律在 \(S^3\times S^3\) 上为
\[
 d\nu=Z^{-1} e^{\beta F}du\,dv,\quad
 F=a\cdot u+b\cdot v+u\cdot v,\quad |a|,|b|\le5,\qquad w=|a+v| .
                                                                    \tag{SWD9}
\]
记 \(\mathcal D(f)=\int(|\nabla_u f|^2+|\nabla_v f|^2)d\nu\)。以下证明还允许任意 \(a\in\mathbb R^4\)，只须 \(|b|\le5\)。本节复核 [STAR (1)–(8)](../../2026-12-14/physical-holonomy108/STAR.md) 的单叶情形，以便在 §4 对截断函数只花一次全对方差。

### 3.1　单球

对单位三球上正比 \(e^{t z}\) 的倾斜，\(z\) 是一根坐标，\(t\ge0\)，写 \(Z(t)=\int e^{t z}\)，\(m(t)=Z'(t)/Z(t)\)。有
\[
 (4+t)^{-1}\le m(t)/t\le\min(1/4,1/t),\qquad
 m'(t)\le m(t)/t,\qquad
 (2+t/2)\operatorname{Var}g\le E|\nabla g|^2 .                    \tag{SWD10}
\]
零点按连续延拓。球坐标的密度为 \(2\sqrt{1-z^2}/\pi\)，展开得
\(Z(\sqrt q)=\sum_{n\ge0}(q/4)^n/[n!(n+1)!]\)。按各项归一化令指标为 \(N\)。则 \(\partial_q\log Z(\sqrt q)=\tfrac14 E(2+N)^{-1}\)，随 \(q\) 单减，因为导数的符号是递减函数与 \(N\) 的协方差符号。由 \(EN=tm(t)/2\) 和 Jensen 得下端，\(m(t)\le1\) 得另一上端。对 \(\log Z(|x|)\) 求 Hessian 可知坐标协方差的轴向及横向特征值分别为 \(m'(t)\) 和 \(m(t)/t\)。

为复核梯度项，令 \(z=\cos r\)。二球角阶 \(l\) 的径向负生成元为
\[
 D_l=\partial_r^2+(2\cot r-t\sin r)\partial_r-l(l+1)/\sin^2r .
\]
非零角阶只须下估 \(-D_1\)。零阶非常数本征函数求导后满足同一特征值的 \(-D_1+tz\) 方程。令 \(d=0,1\) 分别对应两项，取 \(g_0=\sin r\,e^{-t\phi(z)}\)，\(c=\phi'(z)=(1+d)/5-z/10\)。则
\[
 \frac{(-D_1+d\,tz)g_0}{g_0}
 =3+(1+d-5c)tz+t c'(1-z^2)+c(1-c)t^2(1-z^2)
 \ge 3+tz^2/2+(.09t^2-.1t)(1-z^2)\ge2+t/2 .
\]
末步用 \((.3t-1)^2\ge0\)。写试函数为 \(g_0\) 乘商并对径向权 \(e^{t\cos r}\sin^2r\) 分部，余项为商的导数平方乘 \(g_0^2\)。在每个非零角阶中端点至少一次消失，零阶的径向导数亦然，故无边界项。再取常数 \(c=(1+d)/5\)，同一商为 \(3+c(1-c)t^2(1-z^2)\ge3\)，故隙同时至少三。紧球上先取光滑本征函数再用谱展开。此处与 [WF17](../physical-forms162/README.md) 用同一球隙。

### 3.2　圆盘与弱合力的帽

取含 \(a,b\) 的任一二维线性平面，写 \(v=(z,\sqrt q\,\omega)\)，\(q=1-|z|^2,\ \omega\in S^1\)。Haar 为均匀圆盘与均匀角的积，逆度量给
\[
 |\nabla_v g|^2=\Gamma(g)+q^{-1}|\partial_\omega g|^2,\quad
 \Gamma(g)=\nabla_zg^\top(I-zz^\top)\nabla_zg .
\]
积分掉 \(u\) 后，\(\omega\) 仍均匀独立，圆盘密度 \(p(z)\propto e^{\beta b\cdot z} Z(\beta w)\)，\(w^2=1+|a|^2+2a\cdot z\)。由 SWD10 前的级数导数，\(p\) 对数凹。

对任意凸子域上的归一对数凹密度 \(p\)，有
\[
 \operatorname{Var}_{p}g\le2\pi^2 E_p\Gamma(g).                    \tag{SWD11}
\]
确实取独立 \(x,y\)，\(z_s=(1-s)x+sy\)。矩阵 \(I-z_sz_s^\top\) 至少为 \(s(1-s)(y-x)(y-x)^\top\)，两者之差为端点矩阵的凸组合。\(z_s\) 的密度至多为 \(s^{-2s}(1-s)^{-2(1-s)}p\le4p\)。为见此式，用 \(p(x)p(y)\le p(z_s)p(x)^s p(y)^{1-s}\)，在给定 \(z_s\) 的线性纤维上用 Hölder。对 \(x,y\) 两个函数的单独积分各给 \(s^{-2},(1-s)^{-2}\) 的换元因子。弦导数的绝对值至多 \(\sqrt{\Gamma(g)(z_s)}/\sqrt{s(1-s)}\)，用 \(ds/\sqrt{s(1-s)}\) 作 Cauchy，积分为 \(\pi\)，再对两点差平方均值取半即得。

令 \(W=\min(1,\max(w,4/\beta))\)，则 \(W^2\ge q\)。有
\[
 \operatorname{Var}_{p}g\le D_* E_p W^2\Gamma(g),\qquad
 D_*=6\pi^2\,32^2+8 .                                            \tag{SWD12}
\]
当 \(\beta\le128\)，直接用 \(W\ge1/32\)。否则记 \(\epsilon=1/32\)，先减去凸域 \(w\ge\epsilon\) 内均值，在此域使用 SWD11。若余下的帽非空，则 \(k_0=|a|\in(1-\epsilon,1+\epsilon)\)。取 \(a\) 为第一轴，横截线写作 \(z=(-l+s,y)\)，\(l=\sqrt{1-y^2}\)。凡碰帽的线有
\[
 w^2=(1-k_0)^2+2k_0(1-l+s),\qquad
 l>1-\epsilon^2/(2k_0),\quad 0<s<\epsilon^2\quad\text{在帽内}.
\]
在更长的 \(0<s<2\epsilon^2\) 段，\(q=s(2l-s)\ge s,\ w^2\le(1+4k_0)\epsilon^2\)，
\[
 \beta^{-1}\partial_s\log p=b_1+k_0 m(\beta w)/w
      \ge-5+k_0/(w+4/\beta)>0 .
\]
所以外环 \(\epsilon^2\le s\le2\epsilon^2\) 在凸域内，且密度至少与帽内一样大。取环内一点 \(t\)，由 \((sp)'\ge p\) 分部及 Cauchy，
\[
 \int_0^t |g(s)-g(t)|^2p(s)ds\le4\int_0^t s^2|g'(s)|^2p(s)ds .
\]
用两项平方和并按环内 \(t\) 均匀平均。帽内平方积分至多为环内平方积分的两倍加上 \(8\int_0^{2\epsilon^2}W^2\Gamma(g)p\,ds\)，因为 \(s^2\le q^2\le W^2 q\) 且 \(\Gamma(g)\ge q|\partial_sg|^2\)。这证 SWD12。

### 3.3　双球粗界

均匀角的 Poincaré 常数为一，由全方差、\(W^2\ge q\) 及 Jensen，SWD12 对 \(v\) 边缘同样成立，把 \(\Gamma\) 换为完整球梯度平方。令 \(\bar f(v)=E_\nu[f\mid v]\)。沿任一 \(v\) 的单位切向量 \(\xi\) 求导，除 \(E[\partial_\xi f\mid v]\) 外还有 \(\beta\operatorname{Cov}(f,u\cdot\xi\mid v)\)。由 SWD10，条件坐标协方差算子范数至多 \(1/(\beta W)\)，条件梯度隙至少 \(\max(2,\beta W/2)\)。先取单位方向上确界再平方，得到
\[
 \begin{split}
 |\nabla_v\bar f|^2&\le 2E[|\nabla_vf|^2\mid v]+4W^{-2}E[|\nabla_u f|^2\mid v],\\
 \operatorname{Var}_{\nu}f&\le(1/2+4D_*)\mathcal D(f)
                         \le 2^{18}\mathcal D(f).
 \end{split}                                                       \tag{SWD13}
\]
末步用 \(\pi^2<10\)。圆盘边缘的退化集为零测，可先在开盘沿截线分部，再取极限，球上光滑函数的角平均有界，所示加权导数可积。

## 4　弱合力区的一次截断

[NG5–7](../physical-reverse207/README.md) 用双球连通路径的多项式粗界、局部 Killing 场和多次截断。这里用 SWD13 的一致粗界，四个固定方向和一个衰减截断就够。即使 \(a\) 任意大，SWD12 只在帽非空时才用到 \(|a|\) 接近一。

令 \(\Pi_x=I-xx^\top\)。取四个环境坐标基 \(e_i\)，向量场和其对积 Haar 的散度为
\[
 Z_i=(\Pi_u e_i,\Pi_v e_i/9),\qquad d_i=-3(u_i+v_i/9).
\]
本节的 \(d_i\) 专指散度。对实光滑 \(h\)，展开平方后按积 Haar 分部，
\[
 \begin{split}
 E_\nu|Z_i h+d_i h/2+\beta(Z_i F)h|^2
  &=E_\nu|Z_i h+d_i h/2|^2-\beta E_\nu h^2 Z_i^2 F,\\
 \sum_i Z_i^2 F
 &=-3u\cdot(a+v)-\tfrac1{27}v\cdot(b+u)
              +\tfrac29\big(2+(u\cdot v)^2\big)\ \ge\ \tfrac29-3w .
 \end{split}                                                       \tag{SWD14}
\]
第一式的交叉项含 \(Z_i(h^2)+d_i h^2\)，正好为散度，转移微分后 \(\beta^2\) 项消去。第二式用 \(\sum_i(\Pi_xe_i\cdot\nabla_x)^2 x=-3x\)，这从 \(D(\Pi_x e_i)[p]=-p x_i-x p_i\) 逐分量可见。两次跨球求导贡献 \(2\operatorname{tr}(\Pi_u\Pi_v)/9\)。不能在前式中删掉 \(d_i/2\)。

记 \(q_0=e^{-10}\)，取
\[
 \chi=(e^{-210 w}-q_0)_+,\qquad h=\chi k,\qquad k=f-E_\nu f .
\]
这里 \(k\) 暂指双球中心化后的函数。截断为 Lipschitz，平方恒等式经一阶逼近仍成立。其支撑在 \(w\le1/21\)，故 SWD14 末式至少 \(5/63\)。又 \(|\nabla_v w|\le1\) 几乎处处。以四个分量的欧氏模记 \(|Z\chi|\)，有
\[
 |Z\chi|\le(70/3)(\chi+q_0),\qquad |d|/2\le5/3,\qquad
 |Z f|\le |\nabla_u f|+|\nabla_v f|/9 .
\]
用 SWD14、三角和 SWD13，得到
\[
 \left(\sqrt{5\beta/63}-25\right)\|\chi k\|_\nu
 \le\|\nabla_u f\|_\nu+\tfrac19\|\nabla_v f\|_\nu
                +\tfrac{70}3 q_0\cdot512\sqrt{\mathcal D(f)} .      \tag{SWD15}
\]

这一步有两种用法。只取一对时右端至多 \(2\sqrt{\mathcal D(f)}\)。对所有 \(e\) 先给各自的两边补集，令 \(k_e=f-E[f\mid\{e,j(e)\}^c]\)，再对补集及 \(e\) 一起取二范。右端三项分别至多
\(\|\nabla f\|,\ \|\nabla f\|/9,\ (70/3)q_0\cdot512\sqrt2\,\|\nabla f\|\)，因为 \(j\) 为置换。总系数仍小于二。这里 \(\sum_{n=0}^{14}10^n/n!>20000\)，且 \(\sqrt2<10/7\)，故总系数至多 \(442/225\)。这一合并避免把整条两边上端再乘二。

当 \(\beta\ge12288\)，\(\sqrt{5/63}\ge20/71,\ 25/\sqrt\beta\le7/31,\ 20/71-7/31>1/18\)。在 \(w\le1/630\) 上，
\(\chi\ge1-1/3+1/18-1/162-1/20000>7/10\)。
记 \(w_e\) 为给除 \(e\) 外全部场的六钉合力模，条件方差写作 \({\rm Var}_e\)。于是
\[
 \begin{split}
 \beta\sum_e E[{\bf1}_{w_e\le1/630}\,{\rm Var}_e f]
 &\le\beta\sum_e E[{\bf1}_{w_e\le1/630}|k_e|^2]
 \le(360/7)^2\|\nabla f\|^2,\\
 \beta\sum_e E[{\bf1}_{w_e>1/630}\,{\rm Var}_e f]
 &\le1260\|\nabla f\|^2 .
 \end{split}                                                       \tag{SWD16}
\]
弱区用 \(k_e\) 减去的量与弱区指示都只读 \(e\) 外部。强区用 SWD10，条件倾斜参数为 \(\beta w_e\)。合并系数为 \(191340/49<4096\)。当 \(\beta\le12288\) 直接用单球隙至少三。由此得 SWD2。只取一对时同样给
\[
 \boxed{\quad \beta E_\nu{\rm Var}(f\mid v)\le4096\mathcal D(f),
             \qquad a\in\mathbb R^4,\quad |b|\le5 .\quad}           \tag{SWD17}
\]
这项常数也覆盖 [NH40](../physical-ward208/README.md) 里 \(|a|\le11\) 的区间规变配边。若改变共同冻结资料后只有一般的配边图，SWD17 仍逐对成立，求和需重计重用次数。

**界限。** 只剩一根活动边时，六钉相消、球上取一坐标就有 \(\beta{\rm Var}f/\|\nabla f\|^2=\beta/3\)。对两球取 \(a=b=0\)，边缘 \(u\) 均匀，同一试量给全对方差的同一反例。故不能把 SWD17 左边改成 \(\beta{\rm Var}_\nu f\)。[第 109 轮 B24](../../2026-12-14/physical-bath109/AUDIT.md) 对真样本以高概率给全对的强化条件隙，用了裸斜率和例外概率。SWD17 在任意补集上只估一根的条件方差。与 [WF11–17](../physical-forms162/README.md) 的一形式下界也要分开，本文的输入为任意标量函数。SWD17 在光滑输入上证明，紧球的正光滑密度使光滑函数在一阶型域内稠密，条件投影在二范连续，故结论延拓到整个型域。

## 5　附加同一算子后的预解式

由 SWD2，即有 \(A\le4096G\)。为取反向，先将扩散生成元有界化。对任意 \(f\)，谱定理或配方给
\[
 \begin{split}
 \langle f,G(I+G)^{-1}f\rangle
 &=\inf_z\{\|f-z\|^2+\langle z,Gz\rangle\}\\
 &\le3\|f-Tf\|^2+18\Delta_4+2\langle f,Df\rangle\\
 &\le72E(f)+2\langle f,Df\rangle\le72\langle f,Af\rangle .
 \end{split}                                                       \tag{SWD18}
\]
下确界在型域内取，\(\langle z,Gz\rangle\) 在此表示相应的二次型，最小点 \(R_1(G)f\)。第二行取 \(z=Tf\)，用 SWD7 及 \(\|D^{1/2}Tf\|^2\le2\|D^{1/2}f\|^2+2\|Tf-f\|^2\)。第三行保留 SWD4 的联合余量，
\(3\|f-Tf\|^2+18\Delta_4\le6\sqrt{E(f)\Delta_4}+15\Delta_4\le72E(f)\)。
这里不要求 \(D\) 与任一色交换。

对正型加一后取逆可由
\(\langle y,R_t(J)y\rangle=\sup_z(2\Re\langle y,z\rangle-\|z\|^2-t\langle z,Jz\rangle)\)
核对方向。故
\[
 R_{4096t}(G)\le R_t(A)\le R_s(G(I+G)^{-1}),\qquad
 \frac1{1+s\,x/(1+x)}
    =\frac1{1+s}+\frac{s}{1+s}\frac1{1+(1+s)x},\quad s=t/72 .      \tag{SWD19}
\]
这就是 SWD3。对同一个附加项，令 \(A_1=D+\sum_e(I-P_e)\)。由 \(A\le A_1\le4096G\)，在 SWD3 中把中间项细分为 \(R_t(A_1)\le R_t(A)\) 仍然成立。也可逐格任取满足 \(A\le J\le A_1\) 的正生成元。若用 \(I-\mathcal L_m\) 代 \(A\)，两端的 \(t\) 先换为 \(t/5\)。上端首项一般不能去掉，因为 \(A\) 有界而 \(G\) 有无界高频。此式没有比较两算子的高次逆幂或给出指数的算子序。

## 6　同一源的质量与回文更新词

固定任意趋于无穷的尺度 \(b_k\)，源 \(y_k\) 在二范内一致有界。对 \(J=A,G\)，定义
\[
 M_\pm(J)=\inf_{a>0}\lim_{\!*}^{\,\pm}
       \langle y_k,{\bf1}_{[0,a/b_k)}(J)y_k\rangle .
\]
符号 \(+,-\) 分别取上、下极限，也可沿主稿星限的同一顺序。只需 \(b_k\) 在该顺序下趋于无穷。则
\[
 \boxed{\quad
 M_\pm(A)=M_\pm(G)
 =\inf_{u>0}\lim_{\!*}^{\,\pm}
       \langle y_k,R_{u b_k}(G)y_k\rangle
 =\inf_{u>0}\lim_{\!*}^{\,\pm}
       \langle y_k,e^{-u b_k G}y_k\rangle .
 \quad}                                                            \tag{SWD20}
\]
右两项改用 \(A\) 或 \(A_1\) 也成立，且 \(M_\pm(A_1)\) 相同。确实 \(x\ge0\)，取 \(\phi(x)=(1+x)^{-1}\) 或 \(e^{-x}\) 时，
\[
 \phi(ua){\bf1}_{[0,a/b_k)}(x)
 \le\phi(u b_k x)\le{\bf1}_{[0,a/b_k)}(x)+\phi(ua).
\]
下端先固定 \(u\) 再令 \(a\downarrow0\)，上端先固定 \(a\) 再令 \(u\to\infty\)。两预解式用 SWD3 比较，\(s/(1+s)\le1\)，\(R_{1+s}(G)\le R_s(G)\)，\(1/(1+s)\to0\)，两个固定时间倍率在取下确界后消去。这说明质量系数为一，未断言两个同宽固定窗口逐格相等。若剔除零原子，两边核相同，由 SWD2、18 即见，可先对源减去同一核投影。

在 WLV13 下两边都无零原子，取 \(b_k=k^2,\ y_k=1\)。若有 WLV1 的物理输入，同一质量下端传到 \(G\) 的每一个固定 \(a>0\) 的小窗。更直接地，取 WLV15 的 \(w_\cup\)，在读数走廊与两缝间留出 SWD8 的四步余量，则
\[
 U_m^-Tw_\cup=Tw_\cup,\quad
 \|Tw_\cup-H_\cup\|\le\|w_\cup-H_\cup\|+\sqrt{E(w_\cup)},\qquad
 \beta^{-1}\|\nabla Tw_\cup\|^2\le72E(w_\cup).                       \tag{SWD21}
\]
对 \(m/k\to\alpha<1\) 可在 WLV8 预取严格正的余量。最后一项乘 \(k^2\) 后在标记限中趋零，且每层振幅仍为 \(O(k^{-1})\)。结合 SWD2，平滑后每根私边各速率一的总费也有此量级。按 WLV14、16 的投影误差证明即可保留两份标记并集的给底下端。因近似函数精确满足反号，专对这组向量，乘在 \(I-U_m^-\) 前的系数还可随格增大，见 WLV22。SWD3 的任意源比较保留了 \(0\le D\le I\) 这个有界性假设。原格定理 SWD2–19 不使用 WLV3 的物理输入。

再取任意预定词 \(V=K_n\cdots K_1\) 及其回文 \(V^*V\)。对任一试量 \(z\)，令 \(p(z)\) 是 SWD4 的各项之和，则
\[
 \langle y,V^*Vy\rangle\ge
       2\Re\langle y,z\rangle-\|z\|^2-2\|y\|\sqrt{p(z)} .           \tag{SWD22}
\]
由 \(\|Vy\|^2\ge2\Re\langle y,V^*z\rangle-\|z\|^2\)，对反序的 \(V^*\) 用 SWD4 即得。任意子段也成立。可在各扩散段任意时刻切开，费用以该段时间乘生成元能量的一半上控。对 \(z=Tw_\cup\)，\(U_m^-\) 固定时不计费。若每根私边的重抽次数分别至多 \(Ck^2\)，并在每段 \(j\) 以任意私键子集 \(S_j\) 运行 \(e^{-s_j\sum_{e\in S_j}\nabla_e^*\nabla_e/\beta}\)，每根边各自的总时长 \(\sum_{j:e\in S_j}s_j\) 至多 \(Ck^2\)，由 SWD21、2 得 \(p(z)\le Ck^2(E_1(z)+\|\nabla z\|^2/(2\beta))=o_{\rm v}(1)\)。这里的词只计这些热浴、扩散与免费步，趋零按给底后的量再积 \(B\) 理解。在给定公共底上取 \(y=1\) 再积分，\(2E z-E z^2\) 与 \(E H_\cup\) 之差趋零。不含回文的路径极大界见 [WLV19–20](../physical-walls233/README.md)。把轨道另外条件化为首尾同一点会改动边缘，SWD22 未给这类桥的估计。以上必要条件没有给出原物理转移的上端或共同质量隙。

## 7　复算与适用范围

从项目根运行以下命令。脚本只用 Python、NumPy、SciPy 和预编译的 Lean 4.32.0 库，不联网，不写文件。省略末尾的选项可只跑数值和有理核查。

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-sweep233/check.py --lean
~~~

2026-12-27 实跑通过。最大浮点等式残差或不等式正超出量为 \(8.6\cdot10^{-14}\) 以内。

* 在 \(k=1,2\) 的实际几何合计核对 417,792 张基本面和单份中 245,760 根私键的配边，包含两行端角。另用一个两份有限环上的有理数更新检验七个带余量的反号输入，取消余量后五个位置失去反号。
* 用有理数直接检查 5,120 个非对易收缩前缀、1,331 组整色三项平方、1,271 个预解式修正和 27 个严格开窗。对 256 组有理球坐标逐向量场微分两次，其中 96 组在弱区，另查截断与系数的分数不等式。
* 三球半圆权与独立 Bessel 比核对单球矩，两个径向算子共查 15,360 处。两球取共轴外力，分别积分两个轴向坐标和余角的相对余弦，七组分部恒等式最大残差 \(2.6\cdot10^{-14}\) 以内。故意删去散度半项时最小残差大于 \(0.027\)。
* 用六份五位正表构造含整色投影、变号投影和变速更新的非对易有限矩阵。八档时刻逐表检查 SWD19 的三重次序和高频修正，另检验 1,200 个回文前缀。有限生成元在这里按单槽方差加权，供核对算子代数。连续梯度估计仍以正文为准。
* [Audit.lean](Audit.lean) 的 42 条有限引理按警告为错编译，通过逐名公理核查，依赖限于 propext、Classical.choice、Quot.sound 的子集。包括前缀配方、四行平方、球面标量余量、截断常数和预解式修正。未形式化球面积分、条件微分、谱演算或物理限序。没有使用生产格样本。

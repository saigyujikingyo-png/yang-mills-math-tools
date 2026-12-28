# 第 141 轮 P2　原矩形中墙的两项热迹与一对五面力

2026-12-16。沿用[第 140 轮 CL1–30](../physical-collar140/README.md) 的峰支与真 Wilson 作用。本页的 WL 编号只在这里使用。证明的是**条件性的排除检验**，仍缺沿四维物理列的反向估计。

* 只取普通单位圆上一只固定位置的 \(h\times2h\times8\times32\) 矩形，\(h=K L^{-1/3}\)。预报中墙后，以低分事件作一次插入，再将同一事件作一次时间镜像双插入。两项期望记为 \(A,B\)。若 \(LA\to\infty\)，则 \(\delta\le 1-A^2/B+o(1)\)。单次成功率可以趋零。只按上下横边界预报时，两项都可在**同一个周长 \(2h\) 的普通短圆**上测，见 WL10a–d。两个版本都没有长圆计数，也不需逐号认出坏行。
* 两种可代入的原场检验都允许只在稀少边界上通过。其一将真后验分为两份**半矩形平方律**的几何平均，只需一侧的往返迹和两侧的亲和度。其二用条件互信息的上界，只要给一对远端片后，上界低于 \((1/4-\epsilon)L\) 的条件概率远大于 \(1/L\)，就排除正错位。后一条也有不用远端片的普通均值版。
* 对同一份条件互信息，一条有限格公式只读两根不共面的原边的**五面力条件交叉协方差**。两根处于真实揭示前序上，无须把侧墙拉到人工插值场。另一项上界只读一根边在一次随机时长热浴前后的交乘。它用非负时间权，时长为间隔格步数平方量级，保留 \(d^{-3}\) 的目标幂，**不付截谱的对数损失**。在开头至 \(\beta^\gamma\) 格步可用真实磁面与开放盒把源强度归一到正确的三次幂。到物理宽度仍有很长一段未控。

## 1　前提、次序与单位置估计

取[同一原历史](../../2026-12-14/physical-mark107/README.md)，基本表示 \(SU(2)=S^3\)，积概率 Haar，作用 \(S=-\beta\sum_p \frac12\operatorname{ReTr}P_p\)。保留[普通 S1](../physical-spectra116/RECORDS.md)、完整 Gauss 热表、真实平移与中心标记、共同四体积减法以及 [P1–7、P14 前的加宽、P24–26、P38](../physical-wall120/README.md)、[GG1–2、GG11](../physical-grid130/README.md)、[SH1–6、SH49–50](../physical-shell139/README.md) 和 CL1 的全部上游。先固定每个有限物理前缀和所需整步布局，按照原提取加细并扩外盒，最后取物理层列。物理单位 \(u_n=2^n u_0\) 内含 \(k\) 步，固定前缀 \(\beta\asymp\log k\)。用有余量的相容偶步，计算始终在有限格进行。先后限中的 \(X\) 可与实际热比对齐到所需误差。

单位圆 \(\rho\) 的形状为 \((1,4,8,32)\)，普通热表 \(X=K_1^2/K_2\to\infty,\ L=\log X\)，\(X(K_1K_3/K_2^2-1)=O(1)\)。首指数 \(c\ge c_*>0\)，校准总迹 \(F(T_{\rm pk})=2X,\ T_{\rm pk}\asymp L\)。峰圆判别 \(D,C\) 的错位率为 \(\delta=\mu(D\ne C)\)。固定充分大的 \(K\)，使 CL1–30 的余量成立。

取时间 \(0\) 到 \(h\)、空间 \(x\in[-h,h]\) 的矩形，另两向绕满。整步时间宽及半个空间宽均为 \(d=hk\)，有取整时用实际长度。沿用 CL3，\(q\) 为上下两片的水平边，\(Y=(l,r)\) 为左右竖墙，\(v\) 为中墙。竖墙含时间边与另两轴的横边，交线已给部分不重计。定义
\[
 K_l(v)=B_q^<(l,v),\qquad J_r(v)=B_q^>(v,r),\qquad
 B_q(l,r)=\int K_lJ_r\,dv,\qquad
 \pi(v\mid q,Y)=K_l(v)J_r(v)/B_q(l,r).                         \tag{WL1}
\]
共同墙内的面权各半。原最近邻作用使 \(\pi\) 是给定这四边以后中墙的真条件律。加给下述远端片时仍然如此。

令 \(W\) 取以下任一种实际空间片记录。

1. 时间 \(1/2\) 的一张片。
2. 两张镜面片，时间为 \(h/2-1/4,\ h/2+1/4\)，按圆取值。

对任意只由 \(q,W\) 预置的概率密度 \(\nu(v)\)，固定 \(0<\kappa<1/4\)，置
\[
 H_\nu=1_{\{\log(\pi(v\mid q,Y)/\nu(v))\le\kappa L\}},\qquad
 b(W)=\rho(H_\nu=1\mid W).
\]
密度为零处用正无穷。对每个固定 \(M\ge3\)，有
\[
 \boxed{\quad
 \delta\le \rho_W\{b(W)\le C_\kappa M/L\}
                  + C_\kappa/M^2+o_M(1).
 \quad}                                                         \tag{WL2}
\]
位置与预报规则可依前缀。允许 \(b(W)\) 换成若干规则中最佳的条件成功率，证明中的误差对预报一致。要求可测，例如可数族。若 \(L b(W)\) 依概率趋于无穷，则先对固定 \(M\) 取列再送 \(M\to\infty\) 就得 \(\delta\to0\)。

### 1.1　由一排平均到一个位置

只在证明中用 [W1、W21](../physical-wide119/README.md) 的标签 \(U\)，在 \([1/2,3/4]\) 读。按 [C5–6](../physical-label118/CIRCLE.md) 取第一轮的投影到真实全零动量方向，删去的有界能窗秩 \(O(1)\)，单片等质量切分在平移商上作。于是 [CX45](../physical-cone126/TWO_PLANES.md) 的单片读号 \(\widehat J\) 对**全部格点空间平移**严格不变。用 \(W\) 的第一张片取 \(J=\widehat J\)，按 W21 与 W1 的时间移动有
\[
                  \rho\{J\ne U\}\le C L^{-4/3}.                 \tag{WL3}
\]
只要求带号 \(U\) 本身保留 CL 所用的严格半移。这里不对增长的平移群逐元收错率。

用 CL2 的同一排 \(m\asymp L^{1/3}\) 只矩形。在各位置 \(j\) 用与目标规则同样的空间平移，连 \(W\) 也按同一坐标系读。记 \(p_u=\rho(U=u)\)，\(P_u=\rho(\cdot\mid U=u)\)。取固定小的 \(\omega>0\)，使 \(\kappa+\omega<1/4\)。以 \((P_u)(v_j\mid q_j)\) 为预报，门槛 \((\kappa+\omega)L\)，记在 \(P_u\) 下的成功率 \(a_{u,j}\)，\(\bar a_u=m^{-1}\sum_j a_{u,j}\)。[CL10a、CL16–17、§5.4 第一步](../physical-collar140/README.md) 给
\[
 \sum_{u:\,\bar a_u\le CM/L}p_u
                  \ge\delta-C_\kappa/M^2-o_M(1).                 \tag{WL4}
\]
具体地在 CL10a 取截断 \(\lceil 2 M^2\rceil\)，余号有 \(e_u\le M^2 L^{-4/3}\)，由 CL16 先得 \(\sum_j a_{u,j}\le C M L^{-2/3}\)。这里使用该文**给号**的真边缘预报版本。

记第 \(j\) 处的全部矩形记录为 \(Z_j\)。两种 \(W\) 都是 CL27 远处时间记录的投影，故由单位圆的 CL29，
\[
 \mathbb E_{U,W}\,t_j(U,W)\le C X^{-\xi},\qquad
 t_j(u,w)={\rm TV}\big(\rho(Z_j\mid u,w),(P_u)_{Z_j}\big).
\]
在 \((P_u)_{Z_j}\) 下，给 \(q_j\)，任一按 \(q_j,w\) 预定的密度除以该号的真边缘密度，均值至多一。故对 \(b_j(W)\) 有
\[
 b_j(W)\le a_{J,j}+X^{-\omega}+e_j(W),\qquad
 e_j(W)=\rho(U\ne J\mid W)+\mathbb E[t_j(U,W)\mid W].            \tag{WL5}
\]
先在给 \(u,w\) 的律下比较一次，再去掉 \(U\)。因右端不含规则，在同一份 \(W\) 下求最优也成立。需要时可先对有限规则取最大，再单调取限。

由空间平移，\((J,b_j(W))\) 与 \((J,b(W))\) 同律。正部的凸性给
\[
 \mathbb E(b(W)-\bar a_J)_+
 \le \frac1m\sum_j\mathbb E(b(W)-a_{J,j})_+
 =   \frac1m\sum_j\mathbb E(b_j(W)-a_{J,j})_+
 \le C L^{-4/3}+C X^{-\xi'} .                                   \tag{WL6}
\]
因此在 \(1/L\) 处只丢 \(o(1)\) 概率。用 WL3 把 WL4 换给 \(J\) 即证 WL2。若只按半移不变取单片号，不能直接使用 WL6 的等号。

### 1.2　用同一普通圆的两项热迹

取第二种 \(W\)。更一般地，取实数值有界读数 \(0\le f\le1\)，只用含该矩形的半圆及两端 \(W\)，允许把私币预先取平均。设
\[
       \rho(f\mid W)\le c_0 b(W)+o(1/L)                           \tag{WL7}
\]
有确定的 \(c_0<\infty\) 和一致余项。可直接取 \(f=H_\nu\)。令 \(f^\theta\) 在相反半圆作时间反射，反向时间键取逆。设 \(A=\rho f,\ B=\rho(f f^\theta)\)。给两端原片后两桥独立，镜回后同律，故**在有限格恰有**
\[
 B=\mathbb E[\rho(f\mid W)^2],\qquad B-A^2=\operatorname{Var}(\rho(f\mid W)).
                                                                    \tag{WL8}
\]
令 \(S_t\) 为同一校准的时间核，\(V_f\) 为在这条长 \(1/2\) 半桥上乘 \(f\) 的原核。则
\[
 A=\frac{{\rm Tr}\, V_f S_{1/2}}{F(1)},\qquad
 B=\frac{{\rm Tr}\, V_f V_f^*}{F(1)},\qquad F(1)={\rm Tr}\, S_1 .
                                                                    \tag{WL9}
\]
若 \(f\) 只读这只矩形，则 \(V_f=S_g R_f S_g,\  g=1/4-h/2\)，其中 \(R_f\) 是在宽 \(h\) 的带上插入 \(f\) 的真核。读 \(W\) 时保留整个 \(V_f\)。迹在原端片积 Haar 空间上取。未插入的 \(S_t\) 在 Gauss 空间外为零，故分母就是原 Gauss 迹。若读数没有端点规变不变性，不能在两份插入间额外夹一个 Gauss 投影。两式用同一标量减法，未用旋转后的短周长 S1。

在 WL2 的小值集上用 WL7，在补集作 Cauchy，得到
\[
 \big(A-C_{\kappa,c_0}M/L-o(1/L)\big)_+^2
 \le \big(1-\delta+C_\kappa/M^2+o_M(1)\big)B .
\]
特别，
\[
 \boxed{\quad LA\longrightarrow\infty
              \quad\Longrightarrow\quad
             \delta\le 1-A^2/B+o(1).\quad}                      \tag{WL10}
\]
这里 \(B\ge A^2\)，只需先对固定 \(M\) 除以 \(B\) 再送 \(M\to\infty\)。因此两项插入满足 \(B/A^2\to1\) 就够。只想证一个严格的错位上端时，可直接保留该比值。若 \(f\) 是事件，镜像副本用另一半的实际场，额外私币相互独立。直接把同一个事件平方会给错分母。

条件均值的低尾也可以只用一组真实的重复样本检测。在给同一 \(W\) 后独立取 \(n=\lceil L\rceil\) 份半桥，给每份以 \(f\) 为概率独立计一。若计数依概率趋于无穷，便有 \(L\rho(f\mid W)\to\infty\) 依概率，因在有界均值集上用 Markov 即可。反向由条件方差不超过均值得到。此法需要重复的精确半桥，WL9 只要两项期望。

### 1.3　两项都只用一张短圆

这里预报 \(\nu\) 只读 \(q\)，可事先用短圆的积分做表。用 [CL8](../physical-collar140/README.md) 的普通圆 \(\rho_\circ\)，时间周长 \(2h\)，半桥的完整端片为 \(Z,T\)。在短圆按相同规则算 \(H_\nu\)。先证有只读 \(T\) 的集合 \(D_M\)，使
\[
 \rho_\circ(D_M)\ge\delta-C_\kappa/M^2-o_M(1),\qquad
 \rho_\circ(1_{D_M}H_\nu)\le C_\kappa M/L+o_M(1/L).             \tag{WL10a}
\]
上端对所有这种预报一致。取 \(D_M=\{J(T)\in\Lambda_M\}\)，\(\Lambda_M\) 为 WL4 左边的号集。按 CL8，从短圆换到单位圆只付负幂。在单位圆，由 \(J(T)\) 的全平移不变性，左边第二项可按同排各位置平均。只把事件 \(D_M\) 中的 \(J(T)\) 换成 \(U\)，费用为 \(O(L^{-4/3})\)。在每个 \(P_u\) 下，给 \(q_j\) 后按 WL5 的密度比比较，成功率至多 \(a_{u,j}+X^{-\omega}\)。取平均即得。第一项直接由 WL4、WL3 在 \(T\) 处的版本及 CL8 给出。此证没有假设给整张近端 \(T\) 后仍有 GG11 的空间乘积近似。

取 \(0\le f\le1\) 只读正半桥和两端，设 \(\rho_\circ(f(1-H_\nu))\le\alpha A_\circ+o(1/L)\)，\(0\le\alpha\le1\)。置
\[
 A_\circ=\rho_\circ f=\frac{{\rm Tr}\,R_f S_h}{F(2h)},\qquad
 B_\circ=\rho_\circ(f f^\theta)=\frac{{\rm Tr}\,R_f R_f^*}{F(2h)}.
                                                                  \tag{WL10b}
\]
镜面就是 \(Z,T\)，故 \(B_\circ=E_{\rho_\circ}[\rho_\circ(f\mid Z,T)^2]\)。对 \(1_{D_M^c}\rho_\circ(f\mid Z,T)\) 作 Cauchy，WL10a 给
\[
       LA_\circ\to\infty\quad\Longrightarrow\quad
       \boxed{\ \delta\le 1-(1-\alpha)^2 A_\circ^2/B_\circ+o(1).\ } \tag{WL10c}
\]
可取 \(f=H_\nu,\ \alpha=0\)。在 \(\rho_\circ(f(1-H_\nu))=o(1/L)\) 时还有另一测法。对 \(\mathcal S=T\) 或 \((Z,T)\)，因 \(D_M\) 已由 \(\mathcal S\) 确定，在 \(D_M\) 上用 Markov，令 \(M=z^{1/3}\)，固定 \(z\ge27\) 得
\[
 \delta\le \rho_\circ\{\rho_\circ(f\mid\mathcal S)\le z/L\}
                       +C_\kappa z^{-2/3}+o_z(1).                \tag{WL10d}
\]
例如只需一张短圆端片下的条件成功率乘 \(L\) 依概率趋于无穷。整张 \(T\) 在这里用于测成功率。给完整 \(T\) 自选预报，通常会破坏 WL10a 证明中的密度比比较。

WL10b 的 \(B_\circ\) 可能大于单位圆 WL9 的 \(B\)。同一局部读数在单位圆给 \(Z,T\) 后的半桥律与短圆相同。再给远镜面 \(W\) 不改变半桥，故由 Jensen 及 CL8 有 \(B\le B_\circ+O(X^{-\xi})\)。若 \(f\) 只读 \(q\) 且为指示，则 \(B_\circ=A_\circ\)，稀少的这种事件需改用 WL10d 的单片版、WL9 的远镜面版或别的读数。

## 2　两份半桥平方律与一侧的往返迹

给 \(c_0'=(q,W)\)，本节简记为 \(c'\)。实际 \(Y=(l,r)\) 的联合边缘可以有任意相关，后面没有把它换成两墙的积律。给 \(c'\) 选正函数 \(w(v)\)，要求所用积分有限，例如有限格上取有正上下界的函数。定义
\[
 \alpha_l(v)=\frac{K_l(v)^2w(v)}{\int K_l^2 w},\qquad
 \eta_r(v)=\frac{J_r(v)^2/w(v)}{\int J_r^2/w},\qquad
 O(l,r)=\int\sqrt{\alpha_l\eta_r}\,dv.
\]
于是
\[
 0<O\le1,\qquad
 O=\frac{B_q(l,r)}
        {(\int K_l^2 w\int J_r^2/w)^{1/2}},\qquad
 \pi=\sqrt{\alpha_l\eta_r}/O .                                   \tag{WL11}
\]
\(w\) 可吸收中墙上任意单侧归一因子，譬如用预置墙 \(l_0,r_0\) 取 \(w=J_{r_0}/K_{l_0}\)。这一步没有要求固定横边界的横向核正自伴。两平方积分各为一侧半矩形和同一半矩形的反向副本，共用中墙及原钉值。

### 2.1　只在一侧付信息费

对由 \(c'\) 预置的密度 \(\nu\) 和 \(1<p\le\infty\)，置
\[
 M_p(l)=\|\alpha_l/\nu\|_{L^p(\nu)},\qquad
      \vartheta=1-1/p.
\]
若 \(\alpha_l\) 不对 \(\nu\) 绝对连续则费用取无穷。对任意 \(a>0\)，给 \(c',Y\) 有
\[
 \pi\{\log(\pi/\nu)>a\}
 \le \min\!\left(1,\,
       \left[e^{-\vartheta a}M_p(l)/O^2\right]^{1/(2-\vartheta)}\right).
                                                                    \tag{WL12}
\]
事实上设左边事件为 \(E\)，概率为 \(z\)。则
\[
 O^2 z^2\le\alpha_l(E)\eta_r(E)\le M_p(l)\nu(E)^\vartheta
             \le M_p(l)(e^{-a}z)^\vartheta .
\]
这也允许在 \(E\) 上附加 \(\alpha_l/\nu\le m\)，此时取 \(\vartheta=1,\ M_p=m\)。因而对任意固定 \(0<\eta<\kappa<1/4\)，可在 WL7 中取
\[
 \begin{split}
 f_1&=1_{\{\,\log M_p(l)-2\log O\le(\vartheta\kappa-\eta)L\,\}},\\
 f_2&=1_{\{\,\log(\alpha_l(v)/\nu(v))-2\log O\le(\kappa-\eta)L\,\}} .
 \end{split}                                                       \tag{WL13}
\]
第一项不读实际中墙。第二项在真中墙只读一侧密度比。分别丢 \(X^{-\eta/(2-\vartheta)}\)、\(X^{-\eta}\)。也可交换侧向，两侧先各自选好规则再取并，每份失误单独计。若 \(w,\nu\) 只由 \(q\) 预先选定，这两项都能用 WL9 的短带插入。对 \(f_2\) 不能把实际抽到的 \(v\) 换成 \(\alpha_l\) 下的样本。

### 2.2　只用一项正迹和一次重合测试

给 \(c'\)，用实际左墙边缘 \(m(dl)=\rho(dl\mid c')\)，取 \(\nu=\int\alpha_l m(dl)\)。从 \(l\) 依 \(\alpha_l\) 生成一面墙，再按此实验的后验返回左墙。这个辅助试验的条件平均记作 \(T:L^2(\nu)\to L^2(m)\)，则
\[
       \mathcal R={\rm Tr}\, TT^*
             =\int m(dl)\int\frac{\alpha_l(v)^2}{\nu(v)}\,dv
             =E_m M_2(l)^2.                                      \tag{WL14}
\]
有限格正有界权时核是 Hilbert–Schmidt，式中允许外延至无穷。取固定 \(s,t\ge0,\ 4s+t<\kappa\)。令
\[
       f_3=1_{\{\mathcal R\le X^t,\ O(l,r)\ge X^{-s}\}} .
\]
由 WL12 在给 \(c'\) 下积分，用 \(E_m M_2^{2/3}\le\mathcal R^{1/3}\)，
\[
              \rho(f_3(1-H_\nu)\mid c')\le X^{-(\kappa-4s-t)/3}.  \tag{WL15}
\]
故 \(f_3\) 也满足 WL7。对只想使用短带插入的一种变体，可以事先取任一只看 \(q\) 的左壁抽样律 \(m^0\)，用它预制 \(\nu\)，按 WL13 对**真实** \(l\) 测 \(M_2(l)\)。若改按 \(m^0\) 平均作 WL14，就需要另证真实左墙相对 \(m^0\) 的支配。也可直接在 WL14 读给 \(q,W\) 的实际左墙。

### 2.3　只有一个半矩形的谱尾

为允许某些 \(M_2(l)\) 很大，另看振幅算子
\[
 \mathcal C=\int |\sqrt{\alpha_l}\rangle\langle\sqrt{\alpha_l}|\,m(dl)
              \quad\text{在 }L^2(dv),\qquad {\rm Tr}\,\mathcal C=1 .
\]
取任一秩 \(j\ge1\) 的正交投影 \(P\)，正交基 \(\phi_i\)，用 \(\nu=\sum_{i=1}^j|\phi_i|^2/j\)。令 \(\tau={\rm Tr}((1-P)\mathcal C)\)。在 WL12 的高分集 \(E\) 上有
\[
 O\,\pi(E)\le\|1_E\sqrt{\alpha_l}\|_2
       \le\sqrt{j e^{-a}}+\|(1-P)\sqrt{\alpha_l}\|_2 .
\]
由此若 \(s,t,r\ge0,\ 2s+t<\kappa,\ r>2s\)，可取
\[
          f_4=1_{\{j\le X^t,\ \tau\le X^{-r},\ O\ge X^{-s}\}},
 \qquad
 \rho(f_4(1-H_\nu)\mid c')\le X^{s+(t-\kappa)/2}+X^{s-r/2}.        \tag{WL16}
\]
投影可取前 \(j\) 个特征方向。可测性也可用一组可数稠密有限维子空间依次选到任意小的误差。与 [DE18a–c](../physical-decode137/README.md) 一样，可用有限次幂矩控制尾部，这里的算子只涉及**一个开放半矩形**和左墙边缘。外侧两墙可能高度相关，未把实际 \(Y\) 的联合平方根作低秩假设。

WL11–16 也可全部在 \(\rho_\circ\) 上以 \(c'=q\) 重新定义。此时 \(m\) 是短圆给 \(q\) 的左边缘。由 WL13、WL15、WL16，四个 \(f_i\) 都满足 \(\rho_\circ(f_i(1-H_\nu))=o(1/L)\)，各用其对应预报，故都可取 WL10c 中的 \(\alpha=0\) 及 WL10d。以 \(f_3\) 为例，除预制左墙往返迹表，只读短圆按原场取到的同一只矩形的上下横边界及左右墙，镜像的两对侧墙共用上下横边界。无须抽中墙或者另算整片条件重合率。

### 2.4　两侧各看真边缘时只付一次重合

固定 \(c'\)。写 \(\nu=\rho(v\mid c')\)，\(p_l=\rho(v\mid c',l),\ p_r=\rho(v\mid c',r)\)。后两份按**真实的另一侧条件律**积分。令
\[
 A_*=\sqrt{\frac{p_l(v)}{\nu(v)}\frac{p_r(v)}{\nu(v)}},\quad
 B_*=\sqrt{\frac{\alpha_l(v)}{p_l(v)}
                       \frac{\eta_r(v)}{p_r(v)}},\quad
 \mathcal R_l^*=E_{c'}\frac{p_l(v)}{\nu(v)},\quad
 \mathcal R_r^*=E_{c'}\frac{p_r(v)}{\nu(v)} .
\]
这里 \(E_{c'}\) 含实际抽到的 \(v\)。\(\mathcal R_l^*\) 是 \(l\to v\to l'\) 按两次真实条件边缘重抽的往返迹，右侧同理。由 WL11 及两次 Cauchy，
\[
 \frac{\pi}{\nu}=\frac{A_* B_*}{O},\qquad
 E_{c'}B_*\le1,\qquad E_{c'} A_*\le
                          (\mathcal R_l^*\mathcal R_r^*)^{1/2}.   \tag{WL16a}
\]
因为在给 \(l\) 后 \(E(\alpha_l/p_l)=1\)，给 \(r\) 后 \(E(\eta_r/p_r)=1\)。特别，取 \(s,t\ge0,\ s+t<\kappa\)，有
\[
 \begin{split}
 f_5&=1_{\{(\mathcal R_l^*\mathcal R_r^*)^{1/2}\le X^t,\ O\ge X^{-s}\}},\\
 \rho(f_5(1-H_\nu)\mid c')&\le X^{-(\kappa-s-t)/2}.
 \end{split}                                                      \tag{WL16b}
\]
确实只需对 \(\sqrt{A_*B_*}\) 再用 Cauchy。若愿读实际中墙，可以只检查 \(A_*/O\le X^{\kappa-\eta}\)，误报质量至多 \(X^{-\eta}\)。与 WL15 相比，WL16b 付的是 \(s+t\)，但换用两次真往返。这里不能把两份真边缘换成分开采的平方律。

对 \(\rho_\circ\) 给 \(q\) 的表，若 \(E_{\rho_\circ}\mathcal R_l^*\le X^t\)，空间反射给右侧同一均值上端。先对 \(c'\) 也平均再用 WL16a，WL16b 的无条件误报上端便对 \(f=1_{\{O\ge X^{-s}\}}\) 成立。故一项按 \(q\) 平均的真往返迹，加 WL10b 对重合事件的两项原热迹，就是一个不读实际中墙的充分检验。反射没有给出每个固定 \(q\) 的左右迹相等。

取对数还有一个精确式，所有信息及期望都在固定 \(c'\) 下，
\[
 \begin{split}
 \mathcal I(c')={}&\tfrac12[I(v:l)+I(v:r)]+E_{c'}[-\log O]\\
 &-\tfrac12 E_{c'}[D_{\rm KL}(p_l\Vert\alpha_l)+D_{\rm KL}(p_r\Vert\eta_r)] .
 \end{split}                                                      \tag{WL16c}
\]
例如在 \(c'=q\) 时，WL18 与空间反射给 \(E I(v:l)+E[-\log O]\ge(\delta/4-o(1))L\)，普通单位圆和普通短圆都适用。可依 \(q\) 选 \(w\) 压低上端，余下非负差额由最后一行准确给出。

### 2.5　为什么两项都要保留

取 \(m_1m_2\) 个中墙值 \((i,j)\)，等分为 \(m_1\) 组。右墙指出具体的 \((i,j)\)，左墙只指出 \(i\)，两者完全相容且中墙值均匀。令 \(\eta_r\) 为该点质量，\(\alpha_l\) 为该组上的均匀律。取 \(w=1,\ K_l=\sqrt{\alpha_l},\ J_r=\sqrt{\eta_r}\)。WL11 给 \(O=m_2^{-1/2}\)，WL14 给 \(\mathcal R=m_1\)，\(\nu\) 均匀，而真后验的每次分数恰为
\[
           \log(m_1m_2)=\log M_\infty(l)-2\log O .
\]
令 \(m_1=1\) 或 \(m_2=1\)，可分别只留下第二项或第一项。WL13 中点态的系数不能只凭正乘积分解改善。此例还满足 \(p_l=\alpha_l,\ p_r=\eta_r,\ \mathcal R_l^*=m_1,\ \mathcal R_r^*=m_1m_2\)，故 \(\log\sqrt{\mathcal R_l^*\mathcal R_r^*}-\log O=\log(m_1m_2)\)，WL16c 的扣除项为零。先在有限表上给每个密度及墙联合掺入任意小的均匀质量，以上值在原支撑上任意逼近。这个例子没有使用 Wilson 权，亦不表示 WL15 的二阶矩指数已经最优。

## 3　把门槛交给真条件熵的上界

仍用 \(c'=(q,W)\)。给定一次 \(c'\) 的条件律记作 \(\rho_{c'}\)，定义
\[
       \mathcal I(c')=I_{\rho_{c'}}(v:Y).
\]
它是对接下来两侧墙及中墙求平均的数。取 \(\nu=\rho(v\mid c')\)，WL1 保证分数的条件均值正好为 \(\mathcal I(c')\)。其负部条件均值至多一，由分数的指数负尾即得。对固定 \(0<b<\kappa<1/4\) 和任一可测的上界 \(\mathcal G(c')\ge\mathcal I(c')\)，在 \(\mathcal G\le bL\) 处，
\[
         \rho(H_\nu=1\mid c')\ge 1-b/\kappa-1/(\kappa L).
\]
故 \(f=1_{\{\mathcal G(c')\le bL\}}\) 满足 WL7，且
\[
 \boxed{\quad
 \delta\le
 \rho_W\{\rho(\mathcal G(q,W)\le bL\mid W)\le C_b M/L\}
                    +C_b/M^2+o_M(1).\quad}                       \tag{WL17}
\]
这里 \(\kappa\) 可固定取 \((b+1/4)/2\)。不要求 \(\mathcal G\) 在其余横边界上可积到 \(o(L)\)。不能只验证 \(\rho\{\mathcal G\le bL\}\gg1/L\)。若低费用只出现在固定比例的一批远片上，余下远片可能完全不见低分，WL10 中的 \(B\) 正是为此保留的。

取 \(c'=q\) 也可作下文全部有限格计算。此时用 [CL18](../physical-collar140/README.md) 得
\[
      (\delta/4-o(1))L\le E_\rho \mathcal I(q)
                            \le E_\rho \mathcal G(q).             \tag{WL18}
\]
它是一个无需远端记录的充分方向。给 \(W\) 时同样可用 CL30。这里没有把给 \(q\) 的上界用作给 \(q,W\) 的逐个上界。

在 \(\rho_\circ\) 上也可取 \(c'=q\) 重新计算 \(\mathcal I_\circ(q)\)。对短圆给 \(q\) 的真实边缘预报，WL10a 及分数负尾给 \(E_{\rho_\circ}\mathcal I_\circ(q)\ge(\delta/4-o(1))L\)。具体地先在 \(D_M\) 上扣除低分概率，余下分数至少 \(\kappa L\)，再在整圆扣负部的一，最后送 \(M\to\infty\)、\(\kappa\uparrow1/4\)。这里没有通过 TV 转移无界的熵。以下 WL19–36 在这个短圆上也适用，仍取 \(c'=q\)，逐色扫描的时间坐标按短圆取模。WL37 的证明保留在单位圆上。

## 4　给前序后的两根真边

以下有限格公式对 \(c'=q\) 或 \(c'=(q,W)\) 都成立。它们继承 [PF2、PF7–8](../physical-force132/README.md) 的直线估计和球面修正、[PS2–4](../physical-screen131/POISSON.md) 的精度微分。新用法是让中墙和侧墙**各自**有一份真前序和精度，最后只保留同一个后验下的交叉协方差。所有 \(E_{c'}\) 均包含规定的独立高斯和优先顺序。

记 \(N_y=8k,\ N_z=32k\)。先取中墙全部时间边 \(A_0\)，两侧墙全部时间边 \(A_1\)。其余的 \(y,z\) 向横边依时间递增、层内按固定次序揭示，中墙的索引集为 \(\mathcal E\)，侧墙为 \(\mathcal F\)，
\[
 m_E=2(d-1)N_yN_z,\qquad m_F=2m_E,\qquad
 e_d=32(1+6\beta)^2\left(\frac{6\beta}{1+6\beta}\right)^{d-1}.
\]
在 \(c'\) 给定后，时间线的部分积通过内部点规变独立 Haar，只有全程有序积可能收费。给定其它原边后，一根直线上的边不共面，PF2 的卷积 \(\chi^2\) 上端为 \(e_d\)，对更少的资料以 Jensen 退回。侧墙与中墙的时间线不接触，\(W\) 也没有触及这些内部顶点。故逐 \(c'\) 有
\[
 \begin{split}
  I_{c'}(A_0:Y)&\le N_yN_z e_d,\\
  I_{c'}(v\setminus A_0:A_1\mid A_0)&\le 2N_yN_z e_d .
 \end{split}                                                       \tag{WL19}
\]
这里 \(I_{c'}=I_{\rho_{c'}}\)，集合差指留下的原边表。PF2 在只给 \(c'\) 和给 \(c'\) 再加对墙资料两种情形都能去掉同一组部分积。无需给同一时间线的部分积后再卷积。相容先后限下，\(k^a e_d\to0\) 对每个固定 \(a\) 成立。

### 4.1　归一的五面力

根 \(i\) 对应边值 \(X_i\in S^3\)，用退到前一时间层再回到终点的三边旁路 \(r_i\)，它已在相应前序和时间边内，首层用 \(q\)。其余五条同向旁路记为 \(s_{i,p}\)。取 \(c_\beta=\beta^{-1/2}\)，\(u_i\) 独立均匀于 \((0,1)\)，\(a_i=\sqrt{u_i},\ b_i=\sqrt{1-u_i}\)，\(G_i\) 为独立标准四维高斯。定义
\[
 \begin{split}
 Z_i&=a_i X_i+b_i c_\beta G_i,\quad
 w_i=a_i Z_i+b_i^2 r_i,\qquad
 D_i=b_i(X_i-r_i)/c_\beta-a_iG_i,\\
 F_{5,i}&=\beta\Pi_{X_i^\perp}\sum_{p\ne0}s_{i,p},\qquad
 R_i=c_\beta\left[F_{5,i}-3X_i+(X_i\cdot D_i)D_i
                                 +\tfrac12|D_i|^2 w_i\right].
 \end{split}                                                       \tag{WL20}
\]
这里 \(X_i=w_i+b_i c_\beta D_i\)。PF7 中的随机符号可固定为正，高斯通道与下列导数只用正分支。根据 [FI93](../physical-field129/README.md) 的原圆面价矩，\(\beta\ge1\) 时每个固定有限阶的 \(E|R_i|^p\) 在未筛的普通圆上一致有界。没有对异常 \(c'\) 逐一假设这些界。

令 \(H\) 给出前序、根的 \(u_i,Z_i\)，另可给不读该根的原边值及其它根的独立噪声观测。固定 \(H\) 后，根的条件作用只多出 \(-a_i Z_i\cdot X_i/(b_i^2 c_\beta^2)\)，重抽根后由 \(G_i=(Z_i-a_iX_i)/(b_i c_\beta)\) 重构噪声。用 \(F_i=F_{5,i}+\beta\Pi_{X_i^\perp}r_i\)，逐点恒等式为
\[
 b_i^2 c_\beta R_i
  =X_i-\tfrac12(3-|w_i|^2)w_i+b_i^2 c_\beta^2(F_i-3X_i)
                                     +\Pi_{X_i^\perp}a_i Z_i .
\]
最后两项之和乘任一不读根的原边函数，给 \(H\) 的期望为零。由球面 \(\Delta X_i=-3X_i\) 和根的一次分部积分即得。两根 \(e,f\) 不共面时，固定观测以后 \(R_f\) 不读 \(X_e\)，反向也成立。因此
\[
 \operatorname{Cov}(X_e,X_f\mid H)
       = b_e^2 b_f^2 c_\beta^2\operatorname{Cov}(R_e,R_f\mid H).
                                                                    \tag{WL21}
\]
这里保留全部 \(4\times4\) 分量。不能在两次分部之间把一侧力换成整场重新拟合的函数。

### 4.2　消去两个无穷精度端点

对中墙边 \(e\)、侧墙边 \(f\)，设
\[
 C_{ef}=(c',A_0,A_1,X_{\mathcal E,<e},X_{\mathcal F,<f}),\qquad
 H_{ef}=(C_{ef},u_e,Z_e,u_f,Z_f).
\]
每个 \(e,f\) 之间在 \(x\) 方向至少 \(d\ge3\) 步。双链式、WL19 及 WL21 给出
\[
 \boxed{\quad
  0\le \mathcal I(c')-\tfrac12\sum_{e,f}
       E_{c'}\|\operatorname{Cov}(R_e,R_f\mid H_{ef})\|_{\rm HS}^2
                   \le 3N_yN_z e_d .\quad}                       \tag{WL22}
\]
它只用普通场上的后验。每个协方差平方可用四份独立同表后验场算。对副本 \(a=1,2,3,4\) 令 \(\Delta_i^{ab}=R_i^{(a)}-R_i^{(b)}\)。给 \(H_{ef}\) 后
\[
 \|\operatorname{Cov}(R_e,R_f\mid H_{ef})\|_{\rm HS}^2
      =\tfrac14 E[(\Delta_e^{12}\cdot\Delta_e^{34})
                       (\Delta_f^{12}\cdot\Delta_f^{34})\mid H_{ef}].
                                                                    \tag{WL23}
\]
实际普通首场正是一份后验根。其余三份需给同一个 \(H_{ef}\) 独立抽取，不能直接以有限步未证混合的链代替。WL23 单样可为负。

证明 WL22 时，先在 \(C_{ef}\) 的固定值上考虑任意两有界输入 \(X,Z\)。用两个独立观测 \(Y_\lambda=\sqrt\lambda X+G,\ B_\mu=\sqrt\mu Z+G'\)。有
\[
  2\partial_\mu\partial_\lambda I(Y_\lambda:B_\mu)
       =E\|\operatorname{Cov}(X,Z\mid Y_\lambda,B_\mu)\|_{\rm HS}^2 .
\]
由 PS §1.1，先对 \(\lambda\) 求导，右边在对 \(\mu\) 微分以前是
\(E|E[X\mid Y_\lambda,B_\mu]|^2-E|E[X\mid Y_\lambda]|^2\)。
固定 \(Y_\lambda\)，记 \(B_\mu\) 密度为 \(p\)，\(m=E[X\mid Y_\lambda,B_\mu]\)，\(n=E[Z\mid Y_\lambda,B_\mu]\)，\(D=E[X Z^\top\mid Y_\lambda,B_\mu]\)，均作观测点的函数。高斯密度直接微分给
\[
  2\sqrt\mu\,\partial_\mu p=-\operatorname{div}(pn),\quad
  2\sqrt\mu\,\partial_\mu(pm)=-\operatorname{div}(pD),\quad
  \nabla m=\sqrt\mu(D-mn^\top).
\]
对 \(\int |pm|^2/p\) 求导并分部即得上式。在任一紧的正精度窗，上述操作由有界输入和高斯尾支配。两个零端信息均为零，无穷端由数据处理和缩放观测的弱收敛、KL 下半连续夹住。混合导数非负，逐窗穷尽即可。

回到 \(X_e,X_f\)，取 \(\lambda_i=u_i/(c_\beta^2(1-u_i))\)。两份 \(d\lambda_i=du_i/(c_\beta^2 b_i^4)\) 与 WL21 平方的系数精确抵消。按
\[
 I_{c'}(v:Y)=I_{c'}(A_0:Y)+I_{c'}(v\setminus A_0:A_1\mid A_0)
                   +\sum_{e,f}I(X_e:X_f\mid C_{ef};c')
\]
求和即证。最后一项表示在固定 \(c'\) 下对其余前序平均的条件信息。

### 4.3　物理门槛与横向尾

在 \(\mathcal E\) 上均匀选一根，记
\[
 \mathcal D(c')=\frac{d^3}{m_E}\sum_e\sum_f
       E_{c'}\|\operatorname{Cov}(R_e,R_f\mid H_{ef})\|_{\rm HS}^2 .
\]
由 WL22，
\[
 \mathcal I(c')\le 3N_yN_z e_d+
            \frac{(d-1)N_yN_z}{d^3}\mathcal D(c'),\qquad
            \frac{(d-1)N_yN_z}{d^3}
                      =(256+o(1))h^{-2}.                         \tag{WL24}
\]
故任意固定 \(0<\eta<1/1024\)，事件
\[
                  \mathcal D(q,W)\le \eta\, K^3/h                \tag{WL25}
\]
可用 WL17 或 WL9–10。因 \(h^3L=K^3\)，上端为 \((256\eta+o(1))L\)。在不读 \(W\) 的普通均值版得到
\[
       h\,E_\rho\mathcal D(q)\ge (\delta-o(1))K^3/1024 .          \tag{WL26}
\]
这里 WL24–26 先固定 \(K\)。若沿无界的固定 \(K\) 有 \(h E\mathcal D(q)=o(K^3)\) 的对应上极限，就排除持续正错位。即使 \(E\mathcal D(q)=O(1/h)\) 也足够，只要常数可取为与这些 \(K\) 无关的同一数。不能让 \(K\) 随加细步数任意增长。

一个可按尺度检验的版本如下。以 \(e,f\) 起点在 \(y,z\) 两周期的最大圆距为 \(D_\perp\)，用原步计。第零环取 \(D_\perp<d\)，第 \(j\ge1\) 环取 \(2^{j-1}d\le D_\perp<2^j d\)。令 \(U_j(c')\) 为该环所有 \(e,f\) 的 WL22 协方差平方平均乘 \(d^6\)，空环取零。每根 \(e\) 在该环内的 \(f\) 数至多 \(C 4^j d^3\)，故
\[
                   \mathcal D(c')\le C\sum_{j\ge0}4^j U_j(c').
                                                                    \tag{WL27}
\]
环数只到 \(O(1+\log(1/h))\)。例如 \(E U_j(q)\le C\,2^{-2j}\) 且 \(C\) 统一，就给 \(\mathcal D\) 均值 \(O(1+\log(1/h))\)。更弱的 \(C2^{-j}\) 给 \(O(1/h)\)。两个 \(d^3\) 分别来自一根中墙边的总体比例和同一物理邻域内的侧边数。若先对全部远边粗取同一上确界，横向求和会额外损失 \(h^{-2}\)。这些速率尚未从四维群权证明。

## 5　只取一次随机时长的热浴交乘

WL23 用四份同表独立后验。如果只愿从一份普通原场出发，下面给另一项**上界**，用一根边的首尾交乘。与 [PF17](../physical-force132/README.md) 不同，更新允许跨过实际左右墙。与 [PS15–20](../physical-screen131/POISSON.md) 不同，不把 \(O(d^{-3})\) 的尾部用硬谱窗外的一致范数支付。证明用 [B3、B5](../../2026-12-14/physical-bath109/CHAIN.md) 的有限传播及 [PQ19](../physical-quant122/README.md) 的 Fejér 多项式。

### 5.1　一根边的真后验与支撑

只保留中墙前序，令
\[
 C_e=(c',A_0,X_{\mathcal E,<e}),\qquad H_e=(C_e,u_e,Z_e),\quad
 \mathbb E_e=\mathbb E[\,\cdot\mid H_e].
\]
在给 \(H_e\) 的真实后验空间，设
\[
       r=R_e-\mathbb E_e R_e,\qquad \Pi_Y f=\mathbb E_e[f\mid Y].
\]
这一节的 \(r\) 表中心化五面力，侧墙仍合记为 \(Y\)。由 PF8 或 WL21 以前的单次分部与精度一阶微分，
\[
 0\le \mathcal I(c')-\tfrac12\sum_{e\in\mathcal E}
                        E_{c'}\|\Pi_Y r\|_e^2\le N_yN_z e_d .     \tag{WL28}
\]
\(\|\cdot\|_e\) 是该后验的二范，向量按分量相加。这里没有提前给任何侧墙。

在该后验上构造两个正交投影或收缩 \(Q,P\)，其中 \(Q\) 为正交投影，\(0\preceq P\preceq I\)，都保常数。以下两种选择均可用。时钟的一步是文中规定的整次扫描。

* **逐色单边。** 取 \(Q=I,\ s=1\)。按方向和其余三个坐标之和的奇偶给原边分八色。同色两边不共面。每色把全部自由边按原作用和 WL20 的观测项重抽，投影为 \(E_j\)。按 \(1,\ldots,7,8,7,\ldots,1\) 扫描，所得 \(P\) 为某算子与其伴随的乘积。每扫一色，自由边支撑在 \(x\) 轴至多扩一格。也可以只更新一只预定盒内的边，例如在各轴离根起点不超过 \(2d\) 步的四维格盒内。盒外全部冻结，热浴仍取真实六面条件，允许盒壁贴合已有钉。若用全体积扫描，则所有周期取偶数。
* **交替重抽条带。** 沿 \(x\) 轴把原圆切成偶数段，每段宽在 \(s,2s\) 步之间，\(x=0\) 取偶号分点，紧邻两分点为 \(\pm s\)。只在 \(s\ll d\) 时用，故可相容选取。固定所有奇号分点的完整竖片，按 \(H_e\) 重抽其余自由边，投影为 \(R_o\)。偶号版本记为 \(R_a\)。取 \(Q=R_o,\ P=R_o R_a R_o\)。分点竖片保留所有横跨时间的切向边；\(x\) 向边分在开段中。给分点后各段由最近邻面作用精确分开。一重投影在 \(x\) 方向至多扩 \(2s\) 步，\(Q r\) 只再读 \(\pm s\) 的竖片，因根旁路均在中段闭包内。这种扫描需要精确的条带重抽。此处没有将单边扫描次数当成整段重抽次数。

两种布局分别置
\[
       m=\lfloor(d-2)/15\rfloor,\qquad
       m=\lfloor(d-1-s)/(6s)\rfloor .
\]
只用 \(m\ge1\) 的情形。对任一次数至多 \(m\) 的多项式 \(p\)，都有
\[
               \Pi_Y p(P)Q r=p(1)\Pi_Y r .                       \tag{WL29}
\]
每次局部更新时，给定该次冻结的资料，只有碰到当前读数支撑的自由块需要更新。其余块对该读数无影响。前一类块都不碰 \(Y\)，因为算入本次扩张后的最远距离仍严格小于 \(d\)。所以该次投影前后同任意 \(Y\) 函数的内积相等。同色远边或其它开段即使包括了 \(Y\) 也可从这一次对读数的作用中去掉。逐次应用到 \(P^j Q\) 即得 WL29。所有推理在给 \(H_e\) 后进行，给定的数值没有算进自由变量支撑。

### 5.2　把有限传播的多项式换成正时间的平均

设 \(a=m+1\)，
\[
    F_a(x)=\left(\frac{\sin(a\theta)}{a\sin\theta}\right)^2,
       \quad x=\cos^2\theta,\quad 0\le\theta\le\pi/2,\quad
    N=1+\lfloor(a^2-1)/4\rfloor,\qquad
    U_N(x)=\frac1N\sum_{j=0}^{N-1}x^j .
\]
\(F_a\) 在 1 处取一，次数为 \(m\)，并且
\[
                    0\le F_a(x)\le U_N(x),\qquad 0\le x\le1 .    \tag{WL30}
\]
令 \(z=1-x\)。若 \(a^2 z\le2\)，由 \(a\sin(\pi/(2a))\ge\sqrt2\) 得 \(a\theta\le\pi/2\)，于是
\[
 1-F_a=\frac4{a^2}\sum_{j=1}^{a-1}(a-j)\sin^2(j\theta)
   \ge\frac4{3\pi^2}(a^2-1)z
   \ge (N-1)z/2\ge 1-U_N .
\]
第一步下界用了正弦弦线和 \(\theta^2\ge z\)。若 \(a^2 z\ge2\)，则 \(F_a\le1/(a^2z)\)，而 \(x^N\le(1+Nz)^{-1}\)，故 \(U_N\ge(1+Nz)^{-1}\ge 1/(a^2z)\)，这里 \(N\le a^2/2\)。

由 WL29、正交投影收缩和谱定理，对任取的 \(\phi(H_e)\) 有
\[
 \boxed{\quad
 \|\Pi_Y r\|_e^2
  \le \|F_a(P)Qr\|_e^2
  \le \|U_N(P)Qr\|_e^2
  \le \|U_N(P)Q(R_e-\phi)\|_e^2 .
 \quad}                                                         \tag{WL31}
\]
最后一步只添加常数分量的平方。此处没有声称 \(U_N\) 仍有 WL29 的有限传播等式。在投影到 \(Y\) **以后**不能直接用谱序替换；先去掉投影，才在整范数上使用 WL30。

令 \(J_1,J_2\) 独立均匀于 \(0,\ldots,N-1\)。取一根均匀的中墙横边及一次精度 \(u_e\)。从实际原场和独立高斯算 \(H_e,S_0=R_e-\phi(H_e)\)。按
\[
                          Q\,P^{J_1+J_2} Q                        \tag{WL32}
\]
更新，算同一根的 \(S_1\)。那么
\[
 \begin{split}
 \mathcal D_{\rm bath}(c')&=d^3 E_{c'}(S_0\cdot S_1),\\
 \mathcal I(c')&\le N_yN_z e_d+
                   \frac{(d-1)N_yN_z}{d^3}\mathcal D_{\rm bath}(c').
 \end{split}                                                       \tag{WL33}
\]
确实交乘给 \(H_e\) 的均值就是 WL31 最后一项。选 \(\phi=0\) 也合法，更精确的预报只需求 \(H_e\) 函数，不可包含未给的侧墙。有限步单边版本不需生成独立后验根，初场就是平衡根。若 \(\phi\) 用预定的局部表，单边立方盒版还只需该表、立方盒及外一层原边。给定 \(c'\) 的均值仍需按对应的首场律积分。若试探表由数据选出，评估时须另取验证样本或给确定误差。

WL25、WL26 对 \(\mathcal D_{\rm bath}\) 同样成立。WL33 的指数门槛直接比较首尾均值与 \(K^3/(hd^3)\)，故未放大交乘虽有界矩，估计其极小正均值仍有精度费用。单项交乘可以为负。保留两只均匀时钟保证整项非负，平均时长 \(N-1\asymp(d/s)^2\)，最大时长 \(2N-2\)。

### 5.3　多尺度的尾部需要到哪一级

以下 \(g=Q(R_e-\phi)\)，
\[
   D_n(c')=\frac1{m_E}\sum_e E_{c'}\langle g,P^n g\rangle_e .
\]
它非负且随 \(n\) 不增。用 \(E D_n\) 代替 \(D_n(c')\) 时，以下线性上端仍然成立。由两只时钟之和的精确分布，
\[
 \mathcal D_{\rm bath}
 =\frac{d^3}{N^2}\sum_{n=0}^{2N-2}\min(n+1,2N-1-n)\,D_n
 \le C\!\!\sum_{\substack{j\ge0\\2^j\le 2N-1}}
      (2^j/N)^{1/2}\,
           \big[s^3\,2^{3j/2}D_{2^j-1}\big].                    \tag{WL34}
\]
最后按 \(2^j\le n+1<2^{j+1}\) 分组，使用 \(N\asymp(d/s)^2\)。方括号外系数总和有界。特别，若 \(s^3(1+n)^{3/2}E D_n\le C/h\) 一致，就有 \(h E\mathcal D_{\rm bath}(q)\le C'\)，与 WL26 合用并沿无界的固定 \(K\) 即可排除持续错位。若只在一批 \(q,W\) 上验证 WL34 右端 \(\le\eta K^3/h\)，仍可用 WL17。对物理尺度过大的各组费用可按真实系数求和，无须逐级取最大值。

取 \(\phi=\mathbb E_eR_e\)，\(D_n\) 由中心化源在 \(1-P\) 上、按根和 \(H_e\) 平均的正谱测度 \(\lambda\) 给出。于是
\[
 D_n=\int_0^1(1-z)^n\,d\lambda(z),\quad
 \int\frac{d\lambda(z)}{(1+Nz)^2}
  \le d^{-3}\mathcal D_{\rm bath}
  \le 4\int\frac{d\lambda(z)}{(1+Nz)^2}.                          \tag{WL35}
\]
这里用 \( (1+Nz)^{-1}\le U_N(1-z)\le\min(1,1/(Nz))\)。从而只要 \(s^3\lambda[0,z]\le B z^{3/2}\) 在 \(1/N\le z\le1\) 成立，就有 \(\mathcal D_{\rm bath}\le C B\)，对 \(0\le z<1/N\) 不加上端。证明是先计第一窗，再把 \([2^j/N,2^{j+1}/N]\) 以 \(2^{-2j}\) 加权，余下 \(2^{-j/2}\) 可和。它允许任何低于 \(1/N\) 的谱，合计只收第一窗。

还可在固定 \(p\ge1\) 整数下以 \(F_{1+\lfloor m/p\rfloor}^p\) 作 WL29 的多项式，取对应较小 \(N\)，用 \(2p\) 只均匀时钟。相应的 WL35 权可换成 \((1+Nz)^{-2p}\)，倍数至多 \(4^p\)。若 \(s^3 E D_0\le C\)，任取固定 \(\epsilon\in(0,2)\)，只计 \(n+1<(d/s)^{2-\epsilon}\) 的时长，放大后再对 \(c'\) 平均的总贡献至多
\[
                       C_p(d/s)^{3-2p\epsilon}.                   \tag{WL36}
\]
因为所有 \(2p\) 只钟都须小于这同一上端。取 \(2p\epsilon>3\)，这部分在每个物理前缀的加细中已消失。对剩余部分分二进组，可用每组概率 \(\le (2^{j+1}/N)^{2p}\) 乘该组首项 \(D_n\)；边界组从实际截点起算。可只检查接近扩散长度的多尺度尾，而不会把短时未知的精确幂次带到物理结果里。

### 5.4　短格步上的源强度有真实的三次幂

对逐色版 \(s=1\)，中心化或零试探有 \(E D_0\le C\)，由 WL20 即可。交替条带版取中心化源，固定 \(0<\gamma<1/20,\ 3\le s\le\beta^\gamma\)。给 \(H_e\) 后，\(Q r\) 只需两张 \(x=\pm s\) 的短竖墙 \(Y_s\) 及 \(H_e\)。确实两分点间的 \(x\) 段被 \(q\) 在时间零和 \(h\) 精确截断，根旁路在其中。按 WL28，
\[
 0\le I_{\rho_{c'}}(v:Y_s)-\tfrac12m_E D_0(c')\le N_yN_z e_d .
\]
此处直线仍长 \(d\) 而非 \(s\)。在原先后限中，对这整个短步范围有
\[
                c_1 s^{-3}\le E D_0\le C_1 s^{-3}.              \tag{WL37}
\]
说明如何使用 [FL1–4、FL49、FL62](../physical-local138/README.md) 和 [SH36–38](../physical-shell139/README.md)，以免把给两片 \(q\) 的矩形换成无边界的 \(x\) 转移。

* 上端把 \(v\) 视为 \(x=0\) 片上的 \(d\times N_y\times N_z\) 条带。按 SH §7.2 在这三个坐标用宽在 \(s,2s\) 间的单元扫闭图，横截面体积 \(V=dN_yN_z\)。离两时间端与周期切口超过 \(4s\) 的常规单元，FL2 小盒在 \(x\) 方向半径小于 \(s\)，\(q,W,Y_s\) 均在小盒外。先给小盒内的已读前序，再把其它前序、\(q,W,Y_s\) 一并作为外部资料，按 FL4、FL62，平均每单元至多 \(C\)。贴边例外仅 \(O(sk^2)\) 根，可用六钉密度对 Haar 的 \(O(\log(2+\beta))\) 单边 KL。故总量至多 \(CV/s^3+O(sk^2\log(2+\beta))\)，余项为 \(o(V/s^3)\)。小于 FL4 固定起点的有限个 \(s\) 用 WL20 的一致二矩。
* 下端取 \(x=s\) 竖墙内，时间及另两坐标各自中间一半的闭图 \(Z\)，体积 \(\asymp V\)。FL49 的矩形磁面检验与同片对应图给 \(I_\rho(v:Z)\ge c V/s^3\)。给 \(c'\) 增加的信息损失至多 \(I_\rho(c':Z)\)。对 \(Z\) 的闭图按 SH38 用 \(q_*=s\lfloor\beta^\eta\rfloor,\ 0<\eta<1/20-\gamma\) 宽的单元再扫。因 \(q,W\) 离 \(Z\) 至少常数倍 \(d\)，常规盒仍只把它们放在远处。首块按 Haar 粗付，得到
\[
 I_\rho(c':Z)\le C V/q_*^3+C q_*^3\log(2+\beta)=o(V/s^3).
\]
由 \(I(v:Z\mid c')\ge I(v:Z)-I(c':Z)\) 得下端。这里最后一个条件信息对 \(c'\) 求了平均。

每层固定 \(h>0\) 后才令 \(k\) 增大，故 \(s\le\beta^\gamma\ll d\)，前述余量对每一固定前缀都够。这个起点不提供 \(D_n\) 在 \(n\asymp (d/s)^2\) 处的上端。

## 6　两处反向障碍及物理对照

### 6.1　只测固定的扩散时长会漏掉什么

在周长 \(8d\) 的一维 Ising 圆上，\(d\) 取偶数，取 \(\rho_d=\tanh J_d=\exp(-(\log d)/d)\)。每一有限格的最近邻权都严格正。写 \(X_i\in\{\pm1\}\)，取 \(Y=X_d\)，只留偶点的条件平均为 \(R_a\)，只留奇点为 \(R_o\)，\(P=R_aR_oR_a\)。由二阶转移的两根，
\[
 c_j=E[X_0X_j]=\frac{\rho_d^j+\rho_d^{8d-j}}{1+\rho_d^{8d}},
       \qquad \|E[X_0\mid Y]\|^2=c_d^2\ge d^{-2}.
\]
单次取相邻另一色的条件均值为
\(\rho_d(X_{i-1}+X_{i+1})/(1+\rho_d^2)\)。因所有系数非负，对 \(n\ge1\)
\[
    0\le E[X_0P^n X_0]\le
           \left[\operatorname{sech}((\log d)/d)\right]^{2n}.
\]
任何固定 \(b>0\) 的 \(n\ge b d^2\) 都使右端比 \(d\) 的任意负幂小，投影平方却至少 \(d^{-2}\)。有限个固定正倍数的扩散时长因此不够控制 \(d^{-3}\) 门槛。WL32–36 在时长靠近零的部分保留了有权贡献。这里的 \(J_d\) 随 \(d\) 改变，例子只检验有限传播加投影谱能够推出什么。

### 6.2　插入的平均和平方各自起什么作用

在 WL8 允许的抽象两半独立模型上，若一批质量 \(p\) 的镜面取 \(b(W)=0\)，其余取 \(b(W)=L^{-1/2}\)，则 \(LA\to\infty\)，\(1-A^2/B=p\)。用趋零的正数 \(L^{-2}\) 代零，结论仍按极限成立。故仅凭条件独立和低尾质量，WL10 的系数无法改善。这个例子没有声称可实现 CL1 的峰列。即便在原圆上，WL9 的 \(R_f\) 也有真实插入，不能只从 \(F(1),F(2),F(3)\) 读出 \(B\)。

### 6.3　三组物理对照和限序

* **紧圆与三色 Maxwell。** 按[真紧圆对照](../../2026-12-14/physical-neutral106/CONTROLS.md)、[G §9](../physical-group120/README.md) 及 [T §8](../physical-torus135/README.md)，紧 \(U(1)\) Wilson 和三份独立副本取 \(B_0\log(1/a_{\rm lat}),\ B_0>8\)，固定物理盒先加细。平坦角使 \(X\to\infty\)，固定磁模使 \(K_2/\sqrt{K_1K_3}\) 与一有严格距离，普通 S1 失败。三色 Maxwell 取热时长 \(\varrho x\)，保留整数电磁通量。固定 \(Z\) 而 \(x=Y\to\infty\)，通量令 \(K_1\) 多 \((x/(\varrho Z))^3\) 的因子，三迹比的通量因子趋 \(64/27\)。若固定 \(Y,Z\) 只伸长 \(x\)，\(K_1\) 有有限极限。两者 \(xE_\gamma=2\pi\)，\(YE_\gamma\) 分别是 \(2\pi\) 和趋零。四边固定比例放大又是另一限序。WL11 的几何平均有一般概率意义，三球面力与 WL37 不可直接套到通量或紧角。
* **四维共形窗口。** 若固定形状同放大后前三归零热迹趋向同一张有限热表，含真空和正激发，则 \(X\) 有界，严格 Cauchy 给 \(K_1K_3>K_2^2\)。这不进入发散峰支。WL10 没有排除这种热表。
* **三维 Ising 热临界。** 固定临界短周长 \(Z_c\)，其它边放大时 \(Z_c/u_n\to0\)。[C39](../physical-cross118/README.md) 的三维铁磁盒先固定 \(s\ge6\) 和有限正耦合，再令 \(2s\times R\times R\) 的 \(R\to\infty\)，两片亲和度 \(\le e^{-c_{\beta,s}^2R^2/72}\)。这一面积费用在非临界正耦合也成立，常数不对 \(s\to\infty\) 一致。它与本节的一维变耦合例子各检验一个不同的限序。

**仍待证明。** 足够的输入包括 WL13 或 WL15 一项的 \(LA\to\infty,\ B/A^2\to1\)，WL17 下的 WL25 或 WL33 低费用概率，及普通均值版 WL26 的反向物理上端。WL37 控制热浴投影的起点，未给出 WL34 的长时交乘。这里没有验证上述四维反向条件、普通 S1、其它峰支的退出或四维正质量隙。没有改动原历史、冻结库和登记。

## 7　确定性复算

在项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-walls141/check.py
~~~


本次运行约两秒。计数及其含义如下。

* 36 个含非对称插入的有限转移检验 WL8–10d，另有 9 张位置平移表检验 WL6。7 张有相关外壁的正乘积表共 3,500 个 WL12 上端，其中 176 个严格小于一。840 个真联合原子另核 WL16a–c，64 组分块大小核 §2.5 的等式。
* 取 \(SU(2)\) 两个相邻的非交换 \(tx\) 面，给上下横边及左右时间边后积分中间时间边，56 处面向及 560 个 WL12 的球帽概率通过。指数归一用三球正幂级数，球帽沿一条轴用 48 点 Gauss–Legendre 积分，余下二球精确积分。
* 对 12 张相关二元表直接与双精度高斯公式比较，最大绝对差约 \(1.9\times10^{-16}\)。这里的精度是信道参数。取 \(x=\pm1\) 的观测 \(y=\lambda x+\sqrt\lambda G\)，先积掉 \(\lambda\) 后，密度因子是 \(e^{xy-|y|}\)。这是将高斯指数展开后对一维热核作 Laplace 积分，亦可由 \((1-\partial_y^2)e^{-|y|}=2\delta_0\) 核对。在正负半轴上用 \(t=e^{-2|y|}\) 代换，再作 48 乘 48 点求积。
* 10 组由同一四值变量关联的两根六旁路条件律，检验 WL20–23。固定旁路及带观测的指数向量后，两根各用真正的三球单边条件积分。横向六点对二次函数精确，极角用 48 点，共 23,040 个分部积分节点及 2,560 项四副本和。WL21 逐分量最大绝对差约 \(4.4\times10^{-17}\)。这里没有生成完整四维场。
* 4,608 张四维基本面验证颜色和单步传播，3,168 个有理数比较核对 WL30 及 WL35 用的标量界，24 组时钟核对短时概率。铁磁链作 102 次有理数传播等式和双壁投影比较。变耦合例中最后 \(d=32768\) 时 \(d^3c_d^2\) 约为 \(3.28\times10^4\)，同样放大的固定 \(d^2\) 时长交乘上端约 \(3.97\times10^{-34}\)。
* 对照只重算两个紧角磁模因子、六组伸长盒的 Maxwell 整数通量、有限激发热表的严格凸性及 12 条正耦合链的端点行列式。通量和逐方向保留 \(-300,\ldots,300\)。浮点数是复算记录，有限例子没有代替不等式证明或物理列上的一致估计。


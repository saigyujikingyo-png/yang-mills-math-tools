# 给号的真桥在缺一段空间时的信息上端

沿 [LR1–9](Runs.md) 原峰圆。对 \(i\in K\) 置 \(q_i=\kappa_i^2/\Theta\)。本页允许
\[
             \log_+(1/\Theta)=o(\log L),\qquad crs=o(\log L).
 \tag{LB1}
\]
特别包括 \(\liminf\Theta>0,\ crs=O(1)\)。取 \(I_*\sim q\)，给 \(I_*=i\) 后，抽一段长 \(rs\) 的全部原记录，律为
\[
 \nu_{i,r}(d\omega)=\rho_i^{-r}\,g_i(x_0)
       Q_i(d\omega_1)\cdots Q_i(d\omega_r)g_i(x_r),\qquad
 \nu_{i,0}(dx)=g_i^2dx .
\]
这是概率，分界片只积一次。任选一个空间方向，读其中宽 \(w<1\) 的闭带在此时间段内的全部原键，端墙也给，另两向可绕满。写所得信道为 \(C_i\)，输出为 \(V_1\)。则
\[
              I(I_*:V_1)=o(L),\qquad H(I_*\mid V_1)=L-o(L).
 \tag{LB2}
\]
只需对任意有限分箱一致证明，目标字母有限，取上确界可恢复全部记录。\(H(q)=L-o(L)\) 由 LR4 和 LB1 得到。

## 1　换轴后用原场信息作上端

写 \(\mathcal X\) 为全部原场，\(S[a,b]\) 为绕满时间和两根空间轴的闭带，沿余轴取 \([a,b]\)。\(S_w\) 表示指定的一条宽 \(w\) 的带。由同一四体积减法和 [A277.2](../physical-peakrelay277/README.md)，换轴真核 \(R_v\) 满足
\[
 Z(v)=\operatorname{Tr}R_v,\qquad
 \log Z(d)\le C_d(T+L),\quad Z(1)\ge1,\quad
 \log\|R_1\|\le\log Z(1)\le C(T+L)
 \tag{LB3}
\]
对固定 \(d>0\) 成立。确实换回时间方向，在空间 \((d,1,1)\) 用单位热迹和谱顶。限前的消失误差可吸收入常数。用下式时各项线性减法精确抵消。

取固定二幂 \(b\ge4\)，保留平移 \(j/b\) 生成的有限群 \(\mathcal G\)。设 \(\widehat P\) 为 \(\mu\) 给定一个 \(\mathcal G\) 不变事件，事件概率至少 \(1/3\)。给 \(\mathcal X\) 生成有限字母 \(W\)，其条件律在这些平移下不变。可用私有独立随机数。则对预定 \(\beta\in(w,1)\) 取足够大的固定 \(b\) 有
\[
       I_{\widehat P}(W:S_w)
       \le \beta I_{\widehat P}(W:\mathcal X)+C_{w,\beta}(T+L).
 \tag{LB4}
\]
右端直接用 \(I(W:\mathcal X)\)，不需为模拟记录另作编码。

证明。取连续四段 \(A,C,B,D\)，长度分别为 \(a,j,z,d\)，和为一且 \(d>0\)。\(C\) 可为一堵墙。给定整段 \(C\) 和端墙 \(x,y\)，在 \(\mu\) 下两臂先以真开路径积分，外端 \(u,v\) 以 \(R_d(u,v)\) 合拢。由正半定性可换上界 \(d_d(u)d_d(v)\)，其中 \(d_d(x)=\sqrt{R_d(x,x)}\)。归一后是一份条件积概率，支配系数为
\((R_a d_d)(x)(R_z d_d)(y)/R_{1-j}(x,y)\)。
取对数并按 \(C\) 用 Jensen，得
\[
 I_\mu(A:B\mid C)\le\log\frac{\langle d_d,R_{1-d}d_d\rangle}{Z(1)}
 \le\log\frac{\|R_1\|^{1-d} Z(d)}{Z(1)} .
\]
改成 \(\widehat P\) 时链式法则至多先加 \(\log2\) 再除事件概率。下文只用固定正余缝。令 \(f_j=I_{\widehat P}(W:S[0,j/b])\)，\(J=I_{\widehat P}(W:\mathcal X)\)。取 \(b\) 堵等距墙，由同一核对角上界，其联合律受对角积概率支配，系数至多 \(3 Z(1/b)^b/Z(1)\)。故总相关至多 \(O_b(T+L)\)，于是 \(b f_0\le J+O_b(T+L)\)。这里总相关指联合律到自身边缘之积的相对熵，逐坐标互信息和至多全体互信息加总相关。将长 \(j/b\) 的带平移 \(1/b\)，交集为 \(C\)。对 \(1\le j\le b-2\)，
\[
 2f_j-f_{j-1}-f_{j+1}
 =I_{\widehat P}(A:B\mid C)-I_{\widehat P}(A:B\mid C,W)
 \le C_b(T+L).
\]
用 \(f_{b-1}\le J\) 插值得 \(f_j\le(j+1)J/b+C_b(T+L)\)。网格可从原带左端起算，向外包入整分段即可。证明只用给 \(C\) 后的真开桥和两处数据处理，\(W\) 不必由场唯一确定。

## 2　间隔窗口的总相关

取 \(N=\lfloor\sqrt L\rfloor\) 个长度 \(v\) 的窗口，\(v/s\) 为整数且 \(cv=o(\log L)\)，窗口之间留 \(g=s\lceil6\log L/(cs)\rceil\)。总长 \(t=Nv+(N-1)g\) 在 LR2 内。每窗口任读一个至多 \(|I|+1\) 个值的字母 \(J_a\)。在 \(P\) 下
\[
                 \operatorname{TC}(J_1,\ldots,J_N)
                 \le NL\,L^{-1/2+o(1)} .
 \tag{LB5}
\]
给出裁剪步骤，避免对条件圆直接乘半群。置 \(\psi=(\sum_{\Pi}\xi_v^2)^{1/2}\)，逐点 \(B_g=\min(U_g,\psi\otimes\psi)\)。高部核模至多 \(\psi\otimes\psi\)。补部
\[
 U_g(1-\Pi)=e^{-cg}W_1(1-\Pi)+D_g,\qquad
 \|D_g\|_{\rm HS}\le Cg e^{-cg+g/T}
\]
由 \(|y^g-y|\le Cg e^{g/T}y|y-1|\) 于 \(y\le e^{1/T}\) 及 \(V=O(1)\) 得。因 \(|W_1(1-\Pi)|\le W_1+|W_1\Pi|\) 逐点成立，后一项 HS 范数至多 \(e^c\sqrt R\)，故
\[
 \|U_g-B_g\|\le C e^{-cg}(1+\sqrt R+g e^{g/T}) .
\]
在 LR2 的 \(\Gamma_t\) 上裁所有间隙，均为删去正质量。用收缩，合计损失至多 \(N\) 倍上式，远小于 \(\eta_L\)。裁后测度由逐段积测度支配，各窗口内端给 \(\psi\)，最外两端仍给 \(h\)，各质量至多 \(R\)。归一后到相应积概率的相对熵至多 \(N\log R+O(1)\)。投到字母并取自身边缘积只会降低。按总变差 \(O(\eta_L)\) 换回各边缘和联合的熵，即得 LB5。这里用的是 \(\log R=O(\log T)\)，未假设大间隙已经混合。

## 3　对固定空间平移作同步核对

本节可在原色点态不变时跳过。否则只增用 [#119 W2](../physical-wide119/README.md) 的固定有限平移版本，如 [#282 SL6](../physical-slab282/Setup.md)。有不变子空间中的投影 \(P_0\)，\(\|W_s-P_0\|_{\rm HS}\le C_b\)。由 \(P_i=f_i\otimes f_i\) 的短时估计或 LR1 的 \(\|(W_s-1)g_i\|\le\alpha_i\)，
\[
 \sum_I\|(1-P_0)g_i\|^2\le C_b .
\]
后一证明直接将 \(g_i-P_0g_i\) 分为 \(g_i-W_s g_i\) 和 \((W_s-P_0)g_i\)，用 LR1 的算子范数界。于是对 \(\tau\in\mathcal G\)，
\[
 b_i(\tau):=(g_i^2dx)^{\otimes2}
  \{a(\tau x,\tau y)\ne i\},\qquad \sum_I b_i(\tau)\le C_b .
 \tag{LB6}
\]
确实 \(b_i\) 是错色区域上 \(g_i\otimes g_i\) 平移后的 HS 平方范数。未移区域对应的范数至多 \(C d_i\)，平移改变至多 \(4\|(1-P_0)g_i\|\)。

在 \(\mu\) 下，限制整圈 \(G=i\) 的粗片密度可换成 \(\rho_i^n(g_i^2dx)^{\otimes n}/F(T)\)，对 \(I\) 求和的一范代价 \(O(n/\sqrt X)\)。逐因子换 \(Q_i\) 为 \(\rho_iG_i\)，每份误差取逐点模，与另一因子作 HS 配对，其余算子范数乘积至多 \((1+d_i)^n\)。由 LB6 对边求并，\(\mu(E\triangle\tau E)=O_b(n/\sqrt X)\)。令 \(\widehat E=\bigcap_{\tau\in\mathcal G}\tau E\)，\(\widehat P=\mu(\cdot\mid\widehat E)\)，距 \(P\) 的 TV 至多 \(O_b(n/\sqrt X)\)。故 LB5 对 \(\widehat P\) 仍成立。始终保留原 \(G\)，这个中间比较仅用于 LB4。

## 4　重复观测和倍增

固定任一整数 \(k\ge1\)。窗口内取 \(k\) 个观察段，每段 \(r\) 弧，前后和段间各留 \(p=4\) 弧。总弧数 \(l=kr+p(k+1)\)。窗口全报 \(i\in K\) 且每份平移也全报同一 \(i\) 时记 \(J_a=i\)，否则记星。正号时取 \(k\) 份实际带记录 \(V_a\)，星号时统一报缺。设 \(z_k=\min(1,\Theta u^l)\ge L^{-o(1)}\)。各窗口在 \(\widehat P\) 下的 \((J_a,V_a)\) 到下列概率表的 TV 为 \(o(z_k)\)，一致于分箱，
\[
 \Pr(J_a=i)=z_k q_i,\qquad
 \mathcal L(V_a\mid i)=C_i^{\otimes k}.
 \tag{LB7}
\]
先不查平移。用 LR2，把每个 \(Q_i^p\) 换成 \(\rho_i^pG_i\)。放开任意联合测试后其余核非负、校准后范数有界，各次误差按号合计至多 \(C_k\sum_K d_i^p\)。所得真质量首项 \(\kappa_i^2u^l\rho_i^l\)，内部即独立的 \(\nu_{i,r}\)。这也解释截断 \(z_k\) 只付 \(O_k(\eta_L)\)。再查平移。将窗口两侧先各增 \(p\) 条同色弧，按 LR5 损失 \(O(c z_k+\eta_L)\)。换掉新增两端后，原窗口为 \(\nu_{i,l}\)。每条弧的端点对律为 \(g_i(x)Q_i(x,y)g_i(y)/\rho_i\)，距 \(g_i^2\otimes g_i^2\) 的 TV 至多 \(C d_i\)。故平移失败再付至多
\[
 C_b u^l l\big(L^2/X+\Theta X^{-1/4}\big)+O_b(\eta_L)
\]
由 LR4、LB6。LB7 得证。这里只比较每一窗口边缘，未将 \(O(c z_k)\) 乘 \(N\) 作全体成功的保证。

设 \(v_k=I_q(I_*:V^{(k)})\)，上标指给号后独立的 \(k\) 份信道。给真实 \(J_1,\ldots,J_N\) 后，各自独立模拟 \(W_a\)，正号用 \(C_i^{\otimes k}\)，星号报缺。令 \(W=(W_a)_a\)。给整个场的条件律在 \(\mathcal G\) 下不变。在 \(\widehat P\) 下，
\[
 \begin{aligned}
 I(W:\mathcal X)&\le\sum_a I(W_a:J_a)
                   \le N(z_k v_k+o(z_k L)),\\
 \operatorname{TC}(W)&\le\operatorname{TC}((J_a)_a)=o(N z_k L),\\
 I(W_a:V_a)&=I(J_a:W_a)+I(J_a:V_a)-I(J_a:W_a,V_a)\\
            &=z_k(2v_k-v_{2k})+o(z_k L).
 \end{aligned}\tag{LB8}
\]
第一行用条件独立，第二行用逐坐标信道和 LB5，第三行用给 \(J_a\) 后模拟品与真观测独立。所有换律费用只比较有限目标 \(J_a\) 的熵或条件熵。确切地，TV 为 \(\gamma\) 时先给公共质量的指示位，费用至多 \(\gamma\log(|I|+1)+2h_2(\gamma)\)，与记录分箱数无关。星号位单独只付 \(\log 2\)。

整圈的 \(S_w\) 加 \(N\) 个星号位能还原所有 \(V_a\)，故
\[
 I(W:S_w)+N\log2\ge\sum_a I(W_a:V_a)-\operatorname{TC}(W).
\]
由 LB4 和 \((T+L)/(N z_k L)=o(1)\)，得
\[
                    v_{2k}\ge(2-\beta)v_k-o_k(L).
\]
取 \(k=1,2,\ldots,2^{d-1}\) 的二幂，先固定 \(d\)，用 \(v_{2^d}\le L+o(1)\)，随后送 \(d\to\infty\)，即证 LB2。无需许多次同色同时发生在同一段里。若 \(crs\) 达到正比例的 \(\log L\)，任意固定倍增深度下的 \(z_k\) 下界不再自动成立。

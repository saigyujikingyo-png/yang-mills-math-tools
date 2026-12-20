# 所有伙伴共用一次校准

2026-12-17，主控 SF1–15。沿用 [OR25–26](../physical-orbit173/DUAL.md) 的同一条单场流线及 [ZR70–74](../physical-zero173/FREQUENCY.md) 的正负振幅。下文所有步骤都在原格上，原算子不加入任何连续运动。

## 1　读一份，保留其余各份

\(8\mid L,\ V=L^4,\ M=V/256\)。取原 [RT1](../physical-return171/MATCH.md) 的 \(n=N+1\) 份，\(n\) 偶，每步均匀重新配对，用同一预定整色的 (29)。\(N=1\) 就是固定两份。令
\[
 {\cal B}=NM,\quad Y(U)=\beta S(U),\quad
 Jb=b(U)-b(Z_1),\qquad
 D_m^{[n]}(v)=\langle v,(1-T_n^m)v\rangle .                      \tag{SF1}
\]
\(Z_1,\ldots,Z_N\) 为另外 \(N\) 份。所有内积均从独立真根出发。\(m=m_A\)，
\(b=\sigma_A\) 为每个号取一位独立公平号的空间片读数，\(W=\sqrt m D P_1(1+mH_0)^{-1}b\)。取 [ZR4](../physical-zero173/CURRENT.md) 的流 \(X_t\)，相对雅可比 \(j_t\)，以及
\[
 a_x=\sum_{x(i)=x} f_i W_i,\qquad f_i=D_iY,\quad q=\sqrt m D_\rho^* W .
\]
\(x(i)\) 按正边起点归入周期网 \(4^4\) 胞。以下 \(t\in[0,1]\)，未标场的 \(a,q\) 在 \(X_t\) 处。选可随整线改变的整数 \(l\)，\(c_l=l\sqrt{\mathcal B}\)，\(|c_l|\le A_0{\cal B}\)。单场上的 \(p,J\) 满足
\[
 \sum_x p_x(t)=Y(X_t)-c_l,\qquad
 B(t)=\dot p(t)/\sqrt m=a(t)-\nabla^* J(t).
                                                               \tag{SF2}
\]
\(p\in H^1,\ J\in L^2\)，格差 \(\nabla\) 未缩放。\(B\) 与 \(\mathcal B\) 区分。给 \(P_s=e^{-sH_0}\) 固定足够小的 \(s>0\)，对 \(\varphi\in H^1_0(0,1;\mathbb R)\) 记
\[
 \begin{split}
 I(\varphi)&=\int_0^1 j_t(\varphi q-\dot\varphi)P_s b(X_t)\,dt,\\
 A_N(p,J,\varphi)&=\int_0^1 e^{C_3 |p|^2/N}
       \left(|\dot\varphi|^2+\varphi^2\{\nu_N(X_t)+|J|^2/N\}\right)\,dt .
 \end{split}                                                     \tag{SF3}
\]
\(\nu_N\ge1+|W|^2+|a|^2\) 的均值有绝对上端，用 [ZR50](../physical-zero173/MARK.md) 将 \(y\) 换成 \(\sqrt{\mathcal B}\vartheta(Y/\mathcal B)\)。在普通 S1 无界支下
\[
 \boxed{\quad D_m^{[n]}(Jb)\ \ge\
      c\, E_U\sup_{l,p,J,\varphi} \frac{|I(\varphi)|^2}{A_N(p,J,\varphi)}
                  -C e^{-c\mathcal B}.\quad}                     \tag{SF4}
\]
\(0/0=0\)。每对独立均匀色也可用下文指明的相同步骤。常数对 \(N\ge1\) 一致。这里的两项降费都在**原来的时间 \(m\)** 上，允许某个给定微元的流量在时间上很大。不能把 \(D_m^{[n]}\) 换成两份的读数再令 \(N\to\infty\)。

## 2　一次作用修正和完整一阶矩

令 \(E:\mathbb R^M\longrightarrow\mathbb R^{\mathcal B}\) 为
\[
 (Eb)_{r,x}=b_x/N,\quad |Eb|^2=|b|^2/N,\quad
 E(\mathbf 1_M/M)=\mathbf 1_{\mathcal B}/\mathcal B .
                                                               \tag{SF5}
\]
在互不相连的 \(N\) 张网上做 [ZR17–24](../physical-zero173/RESERVE.md)。每胞用 [RT8–9](../physical-return171/FLOW.md) 的两根时间边。以 \(\lambda=(r,x)\) 编号，\(L_\lambda Y_r=\psi_\lambda,\ d_\lambda=\operatorname{div}_\rho L_\lambda\)，只动这一对的第一根。条件于所有双边块以外，\(\psi_\lambda-1,d_\lambda\) 各自独立有界、中心。取
\[
 Q_Z=\sum_\lambda\psi_\lambda,\quad R=Q_Z^{-1}\sum_\lambda L_\lambda,\quad
 R_b=\sum b_\lambda L_\lambda+\sum(1-\psi_\lambda)b_\lambda R .
                                                               \tag{SF6}
\]
这一节 \(b\) 作位移下标时是确定的 \(\mathcal B\) 维向量。截断 \(\chi\) 是一次归一化的 \(Q_Z/\mathcal B\) 函数，非零处 \(Q_Z\ge 2\mathcal B/3\)，\(0\le\chi\le2\)。把 \(F\) 记为可交换的全部 \(L_\lambda\) 局部流。只解**一个**实数 \(\zeta\)
\[
 \Lambda_v Z=F_{v+\zeta\mathbf1}Z,\qquad
 \sum_\lambda\int_0^{v_\lambda+\zeta}
       \psi_\lambda(F_t^\lambda Z)\,dt=\sum v_\lambda .
\]
对小于固定 \(\alpha\sqrt{\mathcal B}\) 的二范位移，有 \(Q\ge\mathcal B/2\) 的富余及局部加法律。密度 \(\phi_v=(\Lambda_{-v})_\#(\chi\rho^N)/\rho^N\) 正是 ZR20 的比值与指数，\(\partial_b\phi_v=\operatorname{div}_{\rho^N}(\phi_v R_b)\)。ZR21 的指定字估计在 \(M\) 换成 \(\mathcal B\) 后原样成立，其证明只用给外部后的独立性和有界度数。缩放的同时参数为 \(\bar e=\mathbf1_{\mathcal B}/\sqrt{\mathcal B}\)。因此 \(v=Ep\) 时上端是 \(C\exp(C|p|^2/N)\)。把逐份常数直接连乘会给出随 \(N\) 指数增长的错误费用。

还需以下补充，\(\partial_0=\partial_{\bar e}\)。在任意预定的有限 \(u\ge2,j\ge0\) 下有
\[
 \sum_i \|D_{Z,i}\partial_0^j\phi_v\|_{L^u}^2
       \le C e^{C|v|^2}.                                         \tag{SF7}
\]
这里真对**全体**储备指标求和。设 \(\lambda\sim i\) 表示流及校准在 \(i\) 处有显式依赖的固定邻域，令
\(t_i=\sum_{\lambda\sim i}|v_\lambda|+(1+|v|)/\sqrt{\mathcal B}\)。
每个 \(\lambda\) 只在固定多个 \(t_i\) 里出现。写 \(\zeta=\zeta(\ell)\) 使第 \(\lambda\) 个积分的上端为 \(v_\lambda+\zeta(\ell)\)，总增量另加 \(\sqrt{\mathcal B}\ell\)，在零处求导。ZR23 的上端给
\[
 |\zeta(0)|\le C |v|/\sqrt{\mathcal B},\quad
 |\zeta^{(j)}|\le C_j\mathcal B^{-j/2}\quad(j\ge1).
\]
再次核对含一个 \(D_i\) 的隐导数。保持积分上限固定时，分子的这一导数的范数至多
\(C e^{C|v|}t_i\)，来自有限邻域乘其实际时长。除以 \(Q\)，得到
\(\|D_i\zeta(0)\|_u\le C e^{C|v|}t_i/\mathcal B\)。
含正阶 \(\ell\) 导数时用 ZR23 给的 \(C e^{C|v|}\mathcal B^{-1-j/2}\)。对指数内的 \(d_\lambda\) 积分同法，导数打上限时全和至多 \(C\mathcal B\)，故总的混合导数范数至多 \(C e^{C|v|}t_i\)。对 \(Q/\mathcal B,\chi\) 的显式导数额外有 \(\mathcal B^{-1}\)。其余因子用 ZR21–24 的指数矩与纯 \(\ell\) 导数矩。每个 \(i\) 付 \(C e^{C|v|^2}t_i\)，再平方求和及 \(\sum_i t_i^2\le C(1+|v|^2)\)，证毕。

## 3　从总作用到原两两交换

以下用相同字母 \(b\in\mathbb R^{\mathcal B}\) 表示给测量场后固定的速度。令 \(B_{r,x}\) 为 [RT24](../physical-return171/RETURN.md) 的局部单位作用速度，\(B^0=\mathcal B^{-1}\sum B_{r,x}\)，\(B_r^0=M^{-1}\sum_x B_{r,x}\)。缩短下标写 \(B_\lambda\)。置 \(d'_\lambda=(\psi_\lambda-1)b_\lambda\)。代数上
\[
 R_b-\sum b_\lambda B_\lambda=
 \sum b_\lambda (L_\lambda-\psi_\lambda B_\lambda)
 +\sum d'_\lambda(B_\lambda-B^0)
 -\sum d'_\lambda(R-B^0).
                                                              \tag{SF8}
\]
第二项用 \(s_r=\sum_x d'_{r,x}\) 分成份内差及份间差
\[
 \sum_{r,x}d'_{r,x}(B_{r,x}-B_r^0)
    +\frac1{NM}\sum_{r<l}(s_r-s_l)\sum_x (B_{r,x}-B_{l,x}) .
                                                              \tag{SF9}
\]
第三项直接用 [RT25](../physical-return171/RETURN.md)。\(N=1\) 时只留份内。

现将 SF8 乘 \(\phi_v\)，与试验 \(w\) 的导数配对。只对储备份求导。这类项按 RT27–28 用局部字和每对自身的一次总散度共同收费。下文称费用为
\(N\sum_a(E_a+E'_a)\)，因 RT1 中每对入选概率为 \(1/N\)。
在 \(N\ge3\) 时份内项均分给其余 \(N-1\) 名储备伙伴。对任意 \(b\) 有
\[
 \begin{array}{ll}
 \phi_v(R_b-\sum b_\lambda B_\lambda) &
             \text{费用}\ \le C e^{C|v|^2}|b|^2,\\
 \phi_v(R-B^0) &
             \text{费用}\ \le C e^{C|v|^2}/{\cal B}. 
 \end{array}                                                  \tag{SF10}
\]
给出全部求和细节。设 \(b_r=(b_{r,x})_x\)。
   
* 对 SF8 首项及 SF9 份内项，按 ZR26–28 在第 \(r\) 份的网用 \(K_*=\nabla(\nabla^*\nabla)^\dagger\)。固定 \(r\) 配给一名指定伙伴之前，末字费用至多 \(C e^{C|v|^2}|b_r|^2\)。对 RT28 所需的一次总导数，命中 \(\phi_v\) 的用 SF7。命中局部系数的只有固定邻域。命中 \(K_*d'_r\) 的按 \(i\) 导后逐行有
\[
 \|D_{Z,i}(K_*d'_r)_e\|_u^2\le
       C_u\sum_{x:(r,x)\sim i} |K_*(e,x)b_{r,x}|^2 .
\]
故对 \(i,e\) 合计仍只付 \(C_u|b_r|^2\)。总因子 \(N(N-1)/(N-1)^2\le2\)。
* SF9 份间项中，\(s_r\) 的固定高矩范数及其任意一条指定导数的范数至多 \(C|b_r|\)，由条件中心性及邻域界，一阶全指标平方和亦至多 \(C|b_r|^2\)。一对在除去显式因子 \(1/(NM)\) 后，\(M\) 个输出行共付 \(CM e^{C|v|^2}(|b_r|^2+|b_l|^2)\)。还原因子再乘 \(N\)，各对合计至多 \(C e^{C|v|^2}|b|^2/M\)。
* 由 RT25，\(\mathcal B/Q_Z\) 在支撑上有界，指定导数和一阶全指标均有固定矩上端。按 RT26，\((K_*\psi_r)_e\) 也满足相同结论。于是 \(R-B^0\) 的每对在除去显式因子后付 \(C M e^{C|v|^2}\)。份内项因子为 \(1/[\mathcal B(N-1)]\)，份间项为 \(1/(\mathcal B N)\)，故乘 \(N\) 再合计给 SF10 次行。对 \(\sum d'_\lambda\) 用全指标版本的 \(s_r\) 估计，其整体高矩范数至多 \(C|b|\)，一阶全指标平方和至多 \(C|b|^2\)，故 SF8 末项也满足要求。
   
任意指定高矩只用于有界系数与规定阶的光滑因子，局部小分母均按 RT29 先取足够大的固定邻域。上面每对的一次总散度用 OD7。按给定被测场的混合先开根再积分。\(N=1\) 直接用 ZR27 和 SH5，仅需末字。此段不是把 SF9 的 \(s_r\) 替换成各份平均，而是用真实两份交换支付其差。

## 4　代入有向流线

配合 [ZR53–69](../physical-zero173/LIFT.md) 使用。为避免把名义的 \(1/N\) 写成真实降费，逐项列出改变。令 \(\Pi_0\) 为去掉胞均值，\(r=E\Pi_0 p,\ z_l=(Y-c_l)/\sqrt{\mathcal B}\)，于是
\[
 Ep=r+z_l\bar e,\qquad |r|^2+z_l^2=|p|^2/N .
                                                               \tag{SF11}
\]
ZR57 中用 \(\varphi,\dot\varphi\) 替换 \(\xi,\xi'\)，用 \(r\) 替换零和位移，\(d_{l,x}\) **仍用** \((\Pi_0 B)_x\) 定义，配到 \(R_{E d_l}\)。这给 ZR58，因为 \(\dot r=\sqrt m E\Pi_0 B\)。积分中 \(R_{E d_l}\) 对试验的含义是把已算好的 \(d_{l,x}\) 乘相应方向，方向不打在它上面。沿线 \(\varphi\) 在两端为零。先用 \(P_s\) 作用于测量份，再取总作用偏移 \(Y-c_l\)。由加法律及 SF6，逐层 ZR59 的方向成为
\[
 V_l=\widehat A_l\cdot D_U-R_{E\widehat d_l}
               -\Big(\sum_x a_x(\widehat A_l)\Big) R .
\]
其余源项 \(G_l\) 与 ZR59 相同，阈值均用 \(\alpha_1\sqrt{\mathcal B}\)。故
\[
 V_l\left(Y+\sum_r Y_r\right)=0,\qquad
 \int \sum_l V_l w=m^{-1/2}\left\langle w,\sum_l G_l\right\rangle .
                                                               \tag{SF12}
\]
沿本节参数 \(r\) 表位移，在带副本下标时仍表份号。

写 \(\mathcal A=E_U A_N\)。ZR62 中源的二范平方及被测份上全部规定阶导数平方的上端为 \(C\mathcal A\)。除固定的指定储备字外，对**单个储备导数打密度**还可把所有储备指标的平方求和。核实如下。

* ZR29–52 用 \(y=\sqrt{\mathcal B}\vartheta(Y/\mathcal B)\) 代替原有的截断坐标。因 \(|DY|^2\le C Y\)，新 \(y\) 的梯度仍有绝对上端。二阶以上的全张量上端至多 \(C_j\sqrt{M/\mathcal B}\) 加上一阶槽的有限乘积。ZR32–34 的散度估计不变，ZR37 的未缩放格距及 \(L^2/m\) 不变。故 (SF3) 的 \(\nu_N\) 可按 ZR50–51 同常数取定。
* ZR61 的密度参数为 \(r+\ell\bar e\)，只在热流后取 \(\ell=z_l(U)\)。SF7 在 ZR63 的一维上确界前使用即可同时支付全体一阶储备导数。不含 \(D_Z\) 求和时逐个用 ZR21。若储备乘子只在给定输出行处有高矩界，先对该行、该导数用 Hölder，再用 SF7 的求和。\(z_l\) 的正阶导数只在 \(Y\le(A_0+1)\mathcal B\) 上用到。层合并用 \(\sum_l e^{-z_l^2}\le C\)。
* \(|\dot r|^2\le Cm(|a|^2+|J|^2)/N\)。故 \(\dot\theta\) 导数可由 SF3 支付，在支撑 \(|r|^2\ge c\mathcal B\) 吸收 \(m=e^{o(V)}\)。\(\tau_l\) 导数及去截断余项同理。所有乘子次序仍按 ZR69 后的选常顺序。源项与 \(Jb\) 配对的第二份空间读数给零，因全部储备位移只动时间边，且逐层 \(\int G_l=0\)。因此
\[
 \Big\|\sum_l G_l\Big\|^2\le C\mathcal A,\qquad
 \left|\Big\langle Jb,\sum_l G_l\Big\rangle-E_U I(\varphi)\right|
               \le C e^{-c\mathcal B}\sqrt{\mathcal A} .
                                                               \tag{SF13}
\]

以下暂去帽及层下标，\(a=a(A)\)。每层的方向精确分成
\[
 \begin{split}
 V_l={}&\frac1N\sum_{r,i} A_i(D_i-f_i B_{r,x(i)})
        +\frac1N\sum_{r,x}(a_x-d_x-\bar a) B_{r,x}\\
       &+ \left(\sum_x a_x\right)(B^0-R)
              -(R_{Ed}-\sum_{r,x} d_x B_{r,x}/N),
 \qquad \bar a=M^{-1}\sum_x a_x .
 \end{split}                                                    \tag{SF14}
\]
第一项按被测份与第 \(r\) 份指定配对，因子平方后 \(N\) 对再乘逆配对概率 \(N\) 恰抵消。末字用 ZR62 的指定阶，RT28 的一次散度再用全指标被测一阶导数及 SF7。第三项由 SF10 末行和 \(|\sum a_x|^2\le M\sum|a_x|^2\)，实际多余 \(1/N\)。末项给定 \(U\) 及积分参数时，由 SF10 首行付 \(C e^{C(|r|^2+z_l^2)}|B|^2/N\)，按 ZR67 取平方根再积分。这里先将 \(R_{Ed}\) 写作 ZR61 参数固定的线性混合，不能将 \(d\) 当作与储备场独立。

第二项的空间流 \(K_*(a-d)\) 仍按 ZR68 的原顺序。显式空间流部分用投影 \(K_*\nabla^*\) 和 SF7。换位子部分用 ZR52，同一输出行所有储备一阶导数一起装入 Hilbert 指标。局部速度的导数只击中固定个邻域。两部分所以都能按份内项均分给其余储备伙伴，每个有序对因子 \(1/[N(N-1)]\)，总平方因子 \(N\cdot N(N-1)/[N(N-1)]^2=1/(N-1)\le2/N\)。测量份上的导数**不**击中此空间流。\(N=1\) 即 ZR65。合计并用 [RT3](../physical-return171/MATCH.md)，
\[
 \left|E_U I(\varphi)\right|
        \le C\left(\sqrt{D_m^{[n]}(Jb)}+e^{-c\mathcal B}\right)
              \sqrt{\mathcal A}.                                \tag{SF15}
\]
最后按 [ZR73](../physical-zero173/FREQUENCY.md) 在每条线上用 \(I/A_N\) 缩放，零端置零，再用可数折线逼近与单调收敛，得到 SF4。若每对独立随机整色，对每个固定色先作相同配对估计，再平均即可。所证是单个实标量的结论，后文用公平符号**平均**取回整表。

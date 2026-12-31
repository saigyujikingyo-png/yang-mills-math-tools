# 固定普通长边的移位网格与截窗采样

2026-12-30。条件推导，沿 [#314 B2–B6](Angle.md) 和 [#313 N9–N13](../physical-plateau313/Angle.md) 的同史实表及限序。普通空间 \((T,y,z)\) 固定，热时间 \(x\)，三短边在预定正紧段，\(\log(2+h_n)\le C_* T\)。取充分晚层和充分大 \(T\)。保留全 Gauss 迹、真整数和整数重数，\(Z(T,x)=\sum_i e^{x\mu_i}\)，\(p_x(i)=e^{x\mu_i}/Z(T,x)\)，长边真整数为 \(k_i\)。下文各常数与 \(\delta\) 和有理缝的分母无关。

设
\[
 j=\lceil T/x\rceil,\quad 0\le\delta\le1,\quad q=j+\delta,\quad
 t=T/q,\quad \phi=-1/(2q),\quad u=w/q,
\]
\[
 U=t/(1-u),\qquad V=2T/(1+u),\qquad
 G_q(w)=D_\phi(U,V;y,z)/Z(T,x).
 \tag{1}
\]
当 \(w\) 变动时 \(q,\phi\) 固定。存在 \(\rho,C_0,C_1>0\)，在 \(|w|\le\rho T\) 的邻域上 \(G_q\) 全纯，且
\[
 |G_q(w)|\le C_0 e^{C_1|w|^2/T}.
 \tag{2}
\]
固定 \(A>C_1\) 及 \(0<d<\rho/4\)，\(L=\lfloor dT\rfloor\)。令
\[
 B_b(w)=\frac{\sin(2\pi b w)}{\pi w},\qquad B_b(0)=2b.
\]
存在 \(a>0\)，一致于 \(T^{-1/2}\le b\le1/4\)，有
\[
 \boxed{\quad
 \sum_{r=-L}^L G_q(r+\delta)e^{-A(r+\delta)^2/T} B_b(r+\delta)
   =G_q(0)+O(e^{-a b^2 T})
   =\frac{Z(T,t)}{Z(T,x)}+O(e^{-a b^2 T}).
 \quad}
 \tag{3}
\]
指数前没有 \(T\) 的幂或对数损失。这里不主张在 \(b=T^{-1/2}\) 误差趋零。

## 1　真实节点、热权方向和原点

采用斜坐标 \((u_1,v_1)=(\mathrm{time}+\xi,\xi-\mathrm{time})\)。把两周期 \((U,\phi V),(0,V)\) 送回普通坐标，得到
\[
 (s,h)=\left(\frac{U-\phi V}{2},\frac{U+\phi V}{2}\right)
       =\left(\frac{t}{1-u^2},\frac{tu}{1-u^2}\right),
 \qquad B=(-V/2,V/2).
\]
记 \(\theta=h/T=w/(q^2-w^2)\)。若 \(w=r+\delta,\ r\in\mathbb Z,\ |w|\le \rho T<q\)，则 \(m=q-w=j-r\) 是正整数，\(ms=V/2\)，\(m(s+h)=T\)，于是
\[
 B+m(s,h)=(0,T),\qquad UV/2=sT .
\]
这是行列式一的整换基。其面积随 \(w\) 改变，两种切法在本节点均按实际四体积 \(sTyz\) 共同减法。先对有理布局取相容整步、同奇偶层和斜口两步，再沿原历史加细及扩盒。对固定的有理 \(q\) 和节点，平面上的各长度均为 \(T\) 的有理倍数，实长度由同表连续性取得。

节点全部使用普通空间 \((T,y,z)\) 的同一组 \((\mu_i,k_i)\)。反射后精确有
\[
 \begin{split}
 G_q(w)
 &= \sum_i p_x(i)e^{(s-x)\mu_i}\cos(2\pi k_i\theta)\\
 &= \frac{Z(T,t)}{Z(T,x)}
       \sum_i p_t(i)e^{(s-t)\mu_i}\cos(2\pi k_i\theta),\\
 s-t&=\frac{Tw^2}{q(q^2-w^2)}\ge0,\qquad 0\le x-t\le 2x^2/T .
 \end{split}
 \tag{4}
\]
一般 \(s-x\) 没有固定符号。若 \(E_i=\max\mu-\mu_i\)，第二行振幅为 \(e^{(s-t)\max\mu}e^{-(s-t)E_i}\)。普通短时割线界 \(|\partial_x\log Z|\le CT\) 给 \(Z(T,t)/Z(T,x)\asymp1\)。由 \(\max\mu\le CT\) 有 \(p_x(i)\le C p_t(i)\)。反向逐根比较须控制负能端。

在 \(w=0\) 时两周期是 \((t,0),(-T,T)\)，沿长轴作时间读出短边 \(-q\) 周的实缝。[N12](../physical-plateau313/Angle.md) 用在 \(c=t,S=T\) 给
\[
 0\le\frac{Z(T,t)}{Z(T,x)}-G_q(0)
 \le C e^{-a_0 T}\operatorname{dist}(\delta,\mathbb Z)^2 .
 \tag{5}
\]
原点不必是节点。两端 \(\delta=0,1\) 均精确相等。

## 2　复盘估计

先取 \(q\) 有理。关键是 [#313 Disk §1.3](../physical-plateau313/Disk.md) 在代入保面积曲线之前已经给出了 \((U/t,V/(2T))\) 的联合复方盒。令
\[
 D_\ell(u)=D_\phi(t/(1-u),2T/(1+u);\ell,z).
\]
在固定小盘 \(|u|\le R\) 有 \(|D_\ell(u)|\le C_{n,T,\ell_*}e^{CT\ell}\) 对所有 \(\ell\ge\ell_*>0\) 成立，指数率与 \(\ell_*\) 无关。实径上 \(\ell=y,y/2,y/4\) 的上端均为 \(e^{CT}\)。实径沿旁观轴 \(\ell\) 有 [CH3](../physical-rootmarks308/Chirp.md) 的正整数谱。面积变化只改变各实点相应的公共减法。这里用联合方盒和旁观谱，未直接套用 N8 的保面积结论。

取 \(N=8\lceil T\rceil,\ \eta=y/N,\ M=C_2T\)，其中 \(C_2\) 大于上述指数率。按 [Disk §2](../physical-plateau313/Disk.md)，在固定缩盘可用 [#313 N1](../physical-plateau313/Operator.md) 的全纯收缩算子 \(P(u)\)。具体地，令 \(a_m=e^{-m\eta M}D_{m\eta}\)，辅助行列式为 \(\exp(-\sum_{m\ge1}a_m \lambda^m/m)\)。复盘上 \(\limsup_m\|a_m\|_\infty^{1/m}<1\)，故在单位圆内无零。实径由正迹有系数阶乘界，复盘有几何界，半盘调和测度插值在固定内盘给阶乘正幂界，满足 N1。实径上 \(P\ge0\)，且
\[
 \operatorname{Tr}P(u)^k=e^{-k\eta M}D_{k\eta}(u),\qquad k=N,N/2,N/4.
 \tag{6}
\]

**实径。** 实节点由 (4) 和普通割线给 \(D_y(u)\le Z(T,x)e^{C+CTu^2}\)。节点间距在 \(u\) 中恰为 \(1/q\)。任一较小实段内的非节点 \(v\)，若 \(D_y(v)\ge1/2\)，则由 [N4](../physical-plateau313/Operator.md) 对相邻两节点 \(u_\pm\) 有
\[
 \log D_y(u_\pm)\ge\log D_y(v)+\beta(v)(u_\pm-v)-CT(u_\pm-v)^2 .
\]
N4 的证明只需 \(N\asymp T\) 和半时上端，左右共用同一 \(\beta(v)\)。按重心为 \(v\) 加权，线性项消失，代入节点界付 \(O(T/q^2)\)。低于 \(1/2\) 时用 \(Z(T,x)\ge1\)。故整个实段有
\[
 0\le D_y(v)\le C Z(T,x)e^{CTv^2}.
 \tag{7}
\]
独立核对时也可在每个实 \(u\) 令 \(g=(1-u^2)^{-1/2}\)，在 B2 取 \(c=tg,\ S=Tg,\ \tau=\operatorname{arctanh}u\)。其形状就是 (1)，分母 \(Z(Tg,tg)\) 按两轴割线只改 \(e^{O(1+Tu^2)}\)。这个核对只用实 \(g\)。

**非实点。** 取有限秩正交投影 \(Q_l\uparrow I\)，令 \(P_l=Q_l P Q_l\)。实径上由 (6) 得 \(\|P_l\|_{N/4}\le C\)，复盘有 \(\|P_l\|_{\rm op}\le1\)。在统一内盘
\[
 \|P_l\|_{N/2}\le C.
 \tag{8}
\]
确实，在上半盘内点 \(u\) 处实径的调和测度为 \(\omega\)，缩盘使 \(\omega\ge1/2\)。取全纯函数 \(\Omega\) 的实部为该测度，\(\Omega(u)=\omega\)。设 \(p_0=N/4,\ p=p_0/\omega\)。任一单位 Schatten \(p'\) 范数对偶矩阵保持左右酉因子，把正奇异值 \(\gamma\) 换为 \(\gamma^{p'(1-\Omega/p_0)}\)，零值留零。所得全纯测试矩阵在 \(u\) 取原值，在直径、圆弧的边界范数分别为单位 \(S_{p_0'}\)、单位 \(S_1\)。对双线性迹配对用最大值原理即得 \(\|P_l(u)\|_p\le C\)，从 \(p\le N/2\) 得 (8)。两端点删去不影响有界函数估计，下半盘同理。

由 (8)，对固定层和 \(T\)，\(\operatorname{Tr}P_l^N\) 局部一致有界。实径由 \(S_N\) 逼近和 (6) 收敛，故正常族唯一性给全盘极限 \(e^{-yM}D_y\)。在 \(u=v+i\alpha\) 取 \(P_l(u)\) 的酉三角化基 \(f_i\)，对角为 \(r_i\)，记 \(d_i=\langle f_i,P_l(v)f_i\rangle\ge0\)。实径一阶导自伴，算子 Cauchy 界给
\[
 |r_i|^2\le d_i^2+C\alpha^2 .
\]
固定小 \(\varepsilon>0\)。取对角在 Schatten 范数中收缩，故 \(|r_i|<\varepsilon\) 的 \(N\) 次绝对幂总和至多 \((C\varepsilon)^{N/2}\)。先选 \(\varepsilon\) 使乘回 \(e^{yM}\) 后仍至多 \(e^{-T}\)。再缩盘使其余项 \(d_i\ge\varepsilon/2\)。由 Jensen，
\[
 \sum_{|r_i|\ge\varepsilon}|r_i|^N
 \le e^{C_\varepsilon N\alpha^2}\sum_i d_i^N
 \le e^{C_\varepsilon N\alpha^2}\operatorname{Tr}P(v)^N .
\]
令 \(l\to\infty\)，代入 (6)、(7) 及 \(u=w/q\)，即得 (2)。此处只在实径识别 N1 的谱。

**实缝。** 对任意实 \(q\in[j,j+1]\)，由有理 \(q_\nu\to q\) 取限。在固定 \(n,T\) 上，[#312 Tilt (5)](../physical-angleshift312/Tilt.md) 的斜口振幅在小复方盒上按真整数绝对一致可和，零整数补回 \(h_n\)。乘 \(e^{2\pi i l\phi}\) 仍如此，所以实轴上迹对形状与实缝联合连续。由 (2) 的有理情形及正常族唯一性得实 \(q\) 的全纯代表，必要时统一再缩盘。(4) 的右端亦连续，可用固定截面上的普通半时迹支配。由此 (4)、(5) 都延伸到实 \(q\)。过程中未复化角度。

## 3　一个留数核同时扣掉原点

令 \(H(\zeta)=G_q(\zeta)e^{-A\zeta^2/T}\)，
\[
 K_{\delta,b}(\zeta)=
 \frac{\sin(\pi(2b-1)\zeta+\pi\delta)}
      {\zeta\sin(\pi(\zeta-\delta))}
 =\frac{\sin(2\pi b\zeta)\cot(\pi(\zeta-\delta))-\cos(2\pi b\zeta)}{\zeta}.
\]
非零节点 \(r+\delta\) 的留数为 \(B_b(r+\delta)\)。原点不是节点时留数为 \(-1\)，原点是节点时留数为 \(2b-1\)，恰好合并 \(B_b(0)\) 与 \(-1\)。令
\[
 x_\pm=\delta\pm(L+1/2),\quad Y=\lambda bT,\qquad
 0<\lambda<\min\{\rho,\pi/(A+C_1)\}.
\]
取 \([x_-,x_+]+i[-Y,Y]\) 的逆时针边界 \(\Gamma\)，充分大 \(T\) 时全矩形在 (2) 盘内，围住原点及恰好 \(r=-L,\ldots,L\) 的节点。因此
\[
 \sum_{r=-L}^L H(r+\delta) B_b(r+\delta)-H(0)
     =\frac{1}{2\pi i}\int_\Gamma H(\zeta)K_{\delta,b}(\zeta)\,d\zeta .
 \tag{9}
\]
写 \(\zeta=X+iV'\)。在两竖边，分母的正弦模为 \(\cosh(\pi V')\)，在两横边至少为 \(\sinh(\pi Y)\)，其中 \(Y\ge\lambda\sqrt T\)。分子至多 \(e^{\pi(1-2b)|V'|}\)。故四边统一有
\[
 |H K|\le \frac{C}{|\zeta|}
 \exp\!\left(-\frac{(A-C_1)X^2}{T}
       +\frac{(A+C_1)(V')^2}{T}-2\pi b|V'|\right)
 \le\frac{C}{|\zeta|}e^{-(A-C_1)X^2/T-\pi b|V'|}.
\]
两横边 \(|\zeta|\ge Y\)，保留实向高斯积分，费用
\[
 C(\sqrt T/Y)e^{-\pi bY}\le C_\lambda e^{-\pi\lambda b^2T}.
\]
两竖边 \(|\zeta|\ge|x_\pm|\ge dT/2\)，费用至多 \(C_d(Y/T)e^{-(A-C_1)d^2T/4}\)。合并 (5)、(9) 得 (3)。横边上若丢掉高斯、将长度粗换成 \(O(T)\)，就会多付 \(1/b\)。

## 4　平均时的方向和端点

对 (3) 作 \(d\delta\) 平均时每格 \(w=r+\delta\) 从 \(r\) 到 \(r+1\)，全区间为 \([-L,L+1]\)，端点重叠集测度零。写 \(q(w)=j+\{w\}\)，则
\[
 \begin{split}
 &\int_{-L}^{L+1}e^{-Aw^2/T} B_b(w)G_{q(w)}(w)\,dw\\
 &\hspace{1em}=\int_0^1\frac{Z(T,T/(j+\delta))}{Z(T,x)}\,d\delta
       +O(e^{-a b^2T})\\
 &\hspace{1em}=\int_{T/(j+1)}^{T/j}\frac{T}{t^2}
                   \frac{Z(T,t)}{Z(T,x)}\,dt+O(e^{-a b^2T}).
 \end{split}
 \tag{10}
\]
若改为 \([-L,L]\)，只删去 \([L,L+1]\)，按 (2) 与 \(A>C_1\) 只损 \(O(e^{-cT})\)。在每格内
\[
 \frac{s}{T}=\frac12\left(\frac1{j-r}+\frac1{j+r+2\delta}\right),\quad
 \theta=\frac12\left(\frac1{j-r}-\frac1{j+r+2\delta}\right),\quad
 -s'/T=\theta'=\frac1{(j+r+2\delta)^2},
\]
撇号表示同时移动 \(q,w\) 的 \(\delta\) 导数。因此 \(\theta\) 从 \(r/(j^2-r^2)\) 增至 \((r+1)/[(j-r)(j+r+2)]\)，而 \(s\) 递减。相邻格的 \(\theta\) 区间一般不首尾相接。节点处按 (4) 逐根求和与积分可交换，固定 \(T\) 只需用短时段两端的普通迹作绝对支配。这里没有对单个 \(k\) 的有符号采样给出上界。

**反向检验。** 取全纯常数 \(G=1\)，\(b=T^{-1/2}\)。以 \(w/\sqrt T\) 作 Riemann 和，(3) 左端趋于
\[
 \int_{\mathbb R} e^{-A v^2}\frac{\sin(2\pi v)}{\pi v}\,dv
       =\operatorname{erf}(\pi/\sqrt A)<1 .
\]
末式将正弦商写成 \(\int_{-1}^1 e^{2\pi i \xi v}\,d\xi\) 即得。故仅用 (2) 不能要求最小带宽处余项为 \(o(1)\)。这是一项标量对照，不涉及原场反例。

**复算。** 在本目录运行 <code>python3 -IB gridbase.py</code>。只用 Python 标准库，无写入。[gridbase.py](gridbase.py) 核对了 2,000 组精确有理换基和端点，45 组有向围道的最大浮点残差约 \(3.19\cdot10^{-16}\)，80 组高斯检验约 \(2.23\cdot10^{-16}\)。有限复算不检验 Wilson 输入、无穷谱或物理极限。

# 两种斜率竞争时，完整二阶矩仍严格小于六次幂

沿 [主文](Tilt.md) 的 P2–P6。此处不要求下穿符号 (13)。取固定 \(m\) 的晚峰列，以 \(X\) 归一。沿子列取 [F2](Folds.md) 的局部极限
\[
 \frac{Z(T+v,1+u/T)}X\longrightarrow 1+e^{v/m}H(u),\qquad H(0)=1 .
\]
\(H\) 在全实线上正且对数凸。这里的 \(H\) 由无缝热迹唯一决定，无须按每份紧截面根选择斜率。再取子列使
\[
        U_T(u)=\frac{M(T,1+u/T)}{X T^6}\longrightarrow U(u).
\]
此极限存在于任意晚峰列的某子列，在实轴紧段局部一致，因为 C5 与普通割线给出局部一致上端。实 \(u\) 上 \(U_T\) 是正测度
\[
       \frac1{X T^6}\sum_i k_i^2 e^{\mu_i(T)}\,\delta_{\mu_i(T)/T}
\]
的双边 Laplace 变换。稍宽实段端点给两端尾的指数控制。故 \(U\) 仍是正测度的双边 Laplace 变换，包括零测度。

有下列不含未定常数的必要条件
\[
 \boxed{\qquad
    0\le \pi^2 U(u)\le
          \mathcal V_H(u):=H''(u)-H'(u)^2/H(u),\qquad u\in\mathbb R .
 \qquad}                                                         \tag{G1}
\]
特别地，若 \(\limsup E_{p_1}k^2/T^6>0\)，在达到正上极限的一条子列上，必有实数 \(r\) 和 \(c>0\) 使 \(\mathcal V_H(u)\ge c e^{ru}\) 对**全部**实 \(u\) 成立。取极限测度归一后的均值 \(r\)，应用 Jensen 即可。

## 1　证明

固定实 \(u\)，置 \(x=1+u/T\)。P2 保持此热时间成立。具体可在 U3 的幂和里把原热时间 \(l/N\) 换为 \(lx/N\)，普通总行的几何上端、各余类行的有限分母界以及 N1 同样成立，复制余类的权不变。半时 A1 用 \(x/2\)。若 \(U(u)>0\)，则 \(M(T,x)\ge1\) 对充分大的 \(T\) 成立。若 \(U(u)=0\)，G1 已由 \(H\) 对数凸得到。

在所有 \(Y=jx\) 的中心，\(j\) 为正整数，用 P3 的原换元 \(q=j+\delta,\ c=Y/\sqrt{q^2-\delta^2}\)。这时 \(s\to x\)，负端 \(t/\delta\to-2x,\ h/\delta\to-x/j\)，故
\[
 \frac{2\pi^2M(Y,x)}{j^4 Z(Y,x)}
 \le 2x^2 L_{xx}-\frac{2x^2}j L_{xY}+\frac{x^2}{2j^2} L_{YY}
       +\frac{x L_x+Y L_Y}{j^2}+D_Y+Ce^{-b_0T}.                 \tag{G2}
\]
系数相对 P3 只改中心长度和单位。固定每个有理 \(q,w\) 时，各周期的相对倍率有理，所用的 \(x\) 可按共同比例逼近。有理逼近取极限后才让 \(\delta\downarrow0\)。

选固定 \(B\ge1\) 和
\[
 Y_-=x\lfloor(T-\sqrt T)/x\rfloor,\qquad
 Y_+=x\lceil(T+B)/x\rceil .
\]
在 \(Y_-\) 仍有 \(M(Y_-,x)\le C_{m,u}T^6e^{aY_-}\)。P4 证明中无需精确 \(x=1\)。P5 的短边邻域增至 \(|x'-1|\le(4+|u|)/T\)，P6 的节点短边满足 \(s_r=1+O_u(1/T+r^2/T^2)\)，且 \(Y_--T=-\sqrt T+O(1)\)。全零谱来自同一普通空间，换读热时间不改变这些根的指数和标记。各项代入 G2 即得所述左端界。

在 \(Y_+\)，再取子列使 \(Y_+-T\to b\in[B,B+1]\)。用 B7 的 \(D_Y\le C/T\) 和 F2 的二阶收敛，将 G2 除以 \(T^2\)。其中除 \(2x^2L_{xx}\) 外的项全部趋零，\(j/T\to1\)，故
\[
 \limsup \frac{\pi^2 M(Y_+,x)}{XT^6}
 \le G(u,b)\partial_u^2\log G(u,b),\qquad
 G(u,b)=1+e^{b/m}H(u).
\]
P2 对 \(e^{-a(Y-T)}M(Y,x)/(XT^6)\) 同样成立。左端归一后有界，左权 \(O_B(T^{-1/2})\) 趋零，P2 的乘法误差趋一。因此
\[
 \pi^2 U(u)\le e^{-b/m}G(u,b)\partial_u^2\log G(u,b)
       =H''(u)-\frac{H'(u)^2}{H(u)+e^{-b/m}} .
\]
每个 \(B\) 的附加子列可以不同，因为 \(U(u),H(u),H'(u),H''(u)\) 早已固定。令 \(B\to\infty\) 即得 G1。

## 2　真实热迹上的判据

若一条峰列的每个极限 \(H\) 都具有
\[
       \inf_{u>0}\mathcal V_H(u)\mathcal V_H(-u)=0 ,
\]
则该峰列上 \(E_{p_1}k^2=o(T^6)\)。确实 \(U(0)^2\le U(u)U(-u)\)，而 \(Z(T,1)/X\to2\)。

特别是
\[
 H(u)=A_1e^{s_1u}+A_2e^{s_2u},\qquad
 A_1,A_2>0,\quad s_1<s_2
\]
时，\(\mathcal V_H(u)=A_1A_2(s_2-s_1)^2 e^{(s_1+s_2)u}/H(u)\)，两侧乘积按 \(e^{-(s_2-s_1)u}\) 下降。这个分支即使 \(V\asymp T^2\) 也不能达到六次幂。只一项时 \(\mathcal V_H\equiv0\)。

更一般地，若 \(H=\sum_{\ell=1}^d A_\ell e^{s_\ell u}\)，\(A_\ell>0,\ s_1<\cdots<s_d,\ d\ge2\)，则
\[
 \mathcal V_H(u)=
 \frac{\sum_{\ell<j}A_\ell A_j(s_j-s_\ell)^2e^{(s_\ell+s_j)u}}{H(u)} .
\]
对 \(u<0\) 和 \(u>0\) 分别由 \(C e^{s_2u}\)、\(C e^{s_{d-1}u}\) 上控。G1 强迫六次幂尺度上 \(k^2\) 加权的热指数 \(\mu/T\) 的极限测度支撑在 \([s_2,s_{d-1}]\)。当 \(d=3\) 只能集中在中间斜率。当 \(d=2\) 该区间为空。**这里要求无缝迹的极限确为所列有限指数和。** 仅知道有 \(d\) 份相互碰撞的首根未给出此表示，微扰矩阵的非对角耦合可能保留。

作为反查，\(H(u)=(e^{-u}+1+e^u)/3\) 给
\(\mathcal V_H(u)=(2\cosh u+4)/(3+6\cosh u)\ge1/3\)。
故 G1 自身不能排除三种斜率时 \(U\equiv1/(3\pi^2)\)。这个标量例子仅检验 G1 的信息量，未赋予真实周期或 Wilson 核。

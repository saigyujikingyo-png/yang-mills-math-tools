# 一次两尺度配对给出的支撑集不等式

沿用 [原指数核](../physical-idemaudit103/RESOLVENT.md) 的实线卷积和概率圆归一。记
\[
 q_s(y)=e^{-|y|/s}/(2s),\quad Q_s g=q_s*g,\quad U_s=Q_sg,\quad
 V_s=-s\partial_x U_s,\quad Sg(x)^2=\int_0^\infty V_s(x)^2\,ds/s,\quad
 \mathcal V=\|g-\bar g\|_2^2.
\]
尺度二重积分下文默认用 \(dx\,ds/s\)。对任意非负 \(g\in L^2(\mathbb T)\)，证明
\[
 \boxed{\quad \mathcal V\le 35000\int_G (Sg)^2
       \quad(g=0\ \text{a.e. on }G^c),\qquad
 \mathcal V\le 53000\int \min(g^2,(Sg)^2).\quad}                    \tag{W1}
\]
这是纸面上界，尚未得到 \(10^{-3}\) 的重叠下界。相对原推导，关键是把大权的估计只用于**两尺度差**。原核仍是最终所用的奇算子。以下只对非负输入证明。

## 1　一次配对

先取有界且非零的 \(g\)。有 \(U>0,\ |V|\le U,\ g=U+sV'\)，其中撇是空间导数，固定尺度时省略下标。逐频积分和周期分部积分给
\[
 \iint V^2=\mathcal V/2,\qquad
 M:=\iint (g/U)V^2=\iint\left(V^2-\frac{V^4}{3U^2}\right)
       \ge\mathcal V/3 .
\]
第二式用 \(sU'=-V\)，对有界输入 \(V\) 有绝对连续代表。置
\[
 \rho=1/16,\quad l=\rho s,\quad \gamma=1-\rho^2,\quad
 T_s=V_s-\rho V_l,\quad p=11/6,\quad H=\int_G(Sg)^2 .
\]
因为 \(q_s\ge\rho q_l\)，有
\(\iint(g/U_s)\rho^2 V_l^2\le\rho M\)。于是 Cauchy 和 Hölder 给
\[
 \frac34 M\le\iint(g/U_s)V_s T_s
   \le J^{1/2}M^{(2-p)/2}H^{(p-1)/2},
 \qquad J=\iint (g/U_s)^p T_s^2.                                    \tag{W2}
\]
这里第二个 Cauchy 因子平方是 \(\iint_G(g/U_s)^{2-p}V_s^2\)，指标 \(G\) 只限空间。关键是前一个 Cauchy 只付 \(\sqrt\rho\)，无须把高次权沿尺度轴递推。

下面证明 \(J\le455\,\mathcal V\)。若 \(\mathcal V>0\) 则 (W2) 给
\[
 \mathcal V/H\le \left[(16/9)\,455\cdot3^{11/6}\right]^{6/5}<35000 .
\]
一般 \(L^2\) 输入用 \(g\wedge n\) 及第一条等距式取限。对一般非负 \(f\)，取 \(G=\{Sf\le f\},\ g=f1_G,\ h=f-g\)。令 \(D=\int\min(f^2,(Sf)^2)\)。则
\[
 \|1_G Sg\|_2\le \|1_G Sf\|_2+\|h\|_2/\sqrt2\le\sqrt{3D/2},
 \qquad
 \sqrt{\mathcal V(f)}\le \big(\sqrt{52500}+1\big)\sqrt D.
\]
这就给出 (W1)。

## 2　一个二元凸函数

置 \(W_s=Q_s(g^p),\ Y_s=(U_s,W_s)\)。在凸域 \(u>0,\ w\ge u^p\) 取
\[
 B(u,w)=32w^{12/11}+6u w^{6/11}-18u^{1/6}w .
\]
有 \(B(u,u^p)=20u^2,\ B(u,w)\ge20u^2\)，且
\[
   D^2B[(h,k),(h,k)]\ge w u^{-p} h^2.                                \tag{W3}
\]
核对如下。写 \(z=u w^{-1/p}\in(0,1]\)。有
\[
 B_{uu}=\tfrac52 z^{-p},\quad
 p w^{1-1/p}B_{uw}=6-\tfrac{11}{2}z^{-5/6},\quad
 p^2w^{2-2/p} B_{ww}=32/3-5z.
\]
所以 \(B_{ww}>0\)，且 \(B_w(u,u^p)>0\) 直接由定义得出。对 (W3) 求 Schur 补，令 \(r=z^{1/6}\)，只须
\[
 P(r)=64-121r+234r^6-144r^{11}\ge0\quad(0\le r\le1).
\]
在 \([a,b]=[0,5/8],[5/8,1]\) 上分别展开
\((1+y)^{11}P((a+by)/(1+y))\)，全部系数大于 \(3/2\)，见 [有理数复算](check.py)。

从 \(Y=(u,w)\) 出发到 \(\widetilde Y=(\tilde u,\tilde w)\)，记 \(D_B(\widetilde Y,Y)\) 为相对 \(Y\) 的切平面余项。沿直线段二次积分，用 \(w_\theta\ge(1-\theta)w\)，得
\[
 D_B(\widetilde Y,Y)\ge d\frac{w}{u^{p-1}}
        \frac{(\tilde u-u)^2}{\tilde u+u},\qquad d=8/13.
\]
事实上写 \(a=\tilde u/u\)，换元 \(y=\theta/(1-\theta)\)，加权算术几何均值给
\[
 \int_0^1\frac{(1-\theta)^2\,d\theta}{(1-\theta+a\theta)^p}
 =\int_0^\infty\frac{dy}{(1+y)^{4-p}(1+ay)^p}
 \ge \frac{4}{3(4-p+pa)}\ge \frac d{1+a}.
\]

## 3　用两个对称中心移回输入

乘子给出
\[
 Y_s=(\rho^2I+\gamma Q_s)Y_l,\qquad
 T_s=\gamma(\operatorname{sgn}\,q_s)*U_l ,
\]
其中带符号核是 \(y\mapsto\operatorname{sgn}(y)q_s(y)\)。置
\(\Delta_s=(\rho^2I+\gamma Q_s)B(Y_l)-B(Y_s)\)。
此处 \(Y_s\) 是平均，故切平面的线性项消失，上一节给出
\[
 \int_{\mathbb R} q_s(z-y)
    \frac{(U_l(y)-U_s(z))^2}{U_l(y)+U_s(z)}\,dy
 \le \frac{U_s(z)^{p-1}}{d\gamma W_s(z)}\Delta_s(z).
\]
对任意 \(x,z\)，写 \(r=|x-z|/s,\ a=U_s(z)/U_s(x)\)。从 \(T_s(x)\) 的奇核中减去常数 \(U_s(z)\)，用带权 Cauchy。第一因子平方用 \(q_s(x-y)\le e^r q_s(z-y)\) 和上式，第二因子平方为 \(Q_sU_l(x)+U_s(z)\le U_s(x)/\gamma+U_s(z)\)。于是
\[
 d\, e^{-r}\phi(a)\frac{T_s(x)^2}{U_s(x)^p}\,W_s(z)
     \le\Delta_s(z),\qquad \phi(a)=\frac{a^{1-p}}{1+a}.              \tag{W4}
\]
这里用 \(1+\gamma a\le1+a\)。乘 \(q_s(x-z)g(x)^p\) 后按实线 \(x\) 积分，两边消去 \(W_s(z)>0\)。再对 \(z\) 作周期平均，将 \(x-z\) 固定并平移圆上的平均变量。由此左边的 \(g(x)^pT_s(x)^2/U_s(x)^p\) 所乘系数为
\[
 d\int_0^\infty e^{-2r}\frac{\phi(a_+)+\phi(a_-)}{2}\,dr,
 \qquad a_\pm=U_s(x\pm rs)/U_s(x).
\]
逐点有 \((a_++a_-)/2\le\cosh r\)，因为
\(q_s(y+rs)+q_s(y-rs)\le2\cosh(r)q_s(y)\)。故由 \(\phi\) 的凸性和单调递减性，上式至少为
\[
 d\int_0^\infty\frac{e^{-2r}}{\cosh r(1+\cosh r)}\,dr
 =d\int_0^1\frac{4t^3}{(1+t^2)(1+t)^2}\,dt
 =d(4\log2-1-\pi/2)>d/5.
\]
这里 \(t=e^{-r}\)，部分分式为 \(4/(1+t)-2/(1+t)^2-2/(1+t^2)\)。用 \(\log2>693/1000,\ \pi<22/7\) 即足。

最后 \(\int\Delta_s=\int B(Y_{\rho s})-\int B(Y_s)\)，因而
\[
 J\le\frac5d\iint\Delta_s
 =\frac5d\log(1/\rho)\left[20\|g\|_2^2-B(\bar g,\overline{g^p})\right]
 \le\frac5d\cdot\frac{14}5\cdot20\,\mathcal V
 =455\,\mathcal V.
\]
两端分别用逼近恒等和圆均值，有界输入下可用支配收敛。这完成了 (W2) 所需的估计。

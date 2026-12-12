# 两端同时保留时的有符号回归

## 1　四张原片

在普通 \(R=a+b+c+d\) 圆上，\(a\) 是相邻步，其余三段为正格长。取四片 \(x,x',y,v\)。写
\[
 p=K_a(x,x')K_b(x',y)K_c(y,v)K_d(v,x)/Z_R,\quad
 q=p(x',x,y,v),\quad
 m=(p+q)/2,\quad r=(p-q)/(p+q).
\]
\(A=(x,x',y)\)，\(B=(x,x',v)\)，\(\omega=p_B,\ \omega^\top=q_B,\ \lambda=\omega\wedge\omega^\top\) 均为真实边缘或两边缘取小。记 \(w=w(B)\) 为给定向量。令 \(U\) 为原 \(c\) 弧上与换位同向的向量读数。给 \(y,v\) 后该弧条件律两边相同，可先换成
\(u(y,v)=E[U\mid y,v]\)，不得在两个朝向重新选择源。写 \(f(x',v)=E_p[U\mid B]\)，则 \(E_q[U\mid B]=f(x,v)\)。目标为
\[
              D=\int w\cdot[f(x',v)-f(x,v)]\,d\lambda .
\]
令 \(\bar r=E_m[r\mid B]\)，
\[
              Y=\frac{2 w\cdot (u-E_m[u\mid B])}{1+|\bar r|}.
\]
条件于 \(B\) 的后验权为 \((1\pm\bar r)/2\)，因而
\[
 E_m[(r-\bar r)u\mid B]=\tfrac12(1-\bar r^2)[f(x',v)-f(x,v)],
 \qquad D=E_m rY.                                                    \tag{20}
\]
这里的分母在 \([1,2]\) 内，保证在接近完全可分辨的两条路径上仍可直接用。各空间行先内积，保留所有交叉。

## 2　只用两张三片差

设 \(\Lambda=(p-q)/(\log p-\log q)\)，相等处延拓为 \(p\)。该密度无须归一化。在 \(L^2(\Lambda)\) 将 \(Y\) 投影到 \(a_0(A)+b_0(B)\)。因为
\[
 \log(p/q)=\log\frac{K_b(x',y)}{K_b(x,y)}
                +\log\frac{K_d(v,x)}{K_d(v,x')},
\]
对数似然比恰落在这个加性空间。正交性给出
\[
  D=E_m r(a_0+b_0),\qquad
  |D|^2\le
   \left\{H^2(p_A,q_A)+H^2(p_B,q_B)\right\}
            E_m[|a_0|^2+|b_0|^2].                                    \tag{21}
\]
最后用 \(E_{m_A}|E_m[r\mid A]|^2\le H^2(p_A,q_A)\) 和同一 \(B\) 式作 Cauchy。\(p_A,p_B\) 正好是 [DRIFT](DRIFT.md) 的 \(l=c+d,d\) 三片，方向按同一 \(x,x'\) 读取。故当 \(b,d\) 有正缓冲且各自随相邻步连续扫过时，两串交换费用各由 (13) 控制。若某个 \(l\) 反复使用，必须按重数收取。

这是转移**费用**的恒等式。回归用 \(\Lambda\)，结算必须用 \(m\)。固定格有限紧群上的 Wilson 权连续且严格正，\(\Lambda,m\) 与四份 Haar 的密度均在正上下界之间。加性空间在 Haar 范数下闭合，在这两个等价范数下也闭合。两项的共同自由度为 \(c(x,x')\)。用 \(a_0+c,b_0-c\)，
\(c=E_m[b_0-a_0\mid x,x']/2\)，可最小化 (21) 中的成本。以上等价常数没有跨格上端。程序用删去一个冗余列的线性方程，不以不满秩列作逆。

若只做有限轮计算，取任意候选 \(a_0,b_0\)，令 \(R_0=Y-a_0-b_0\)，对 \(\Lambda\) 的两个边缘投影记作 \(P_A,P_B\)。误差精确为
\[
 \frac12\int\Lambda\Big[
    \log(K_b(x',y)/K_b(x,y))\,P_A R_0+
    \log(K_d(v,x)/K_d(v,x'))\,P_B R_0\Big].
\]
另一始终有效的绝对上端是
\(\sqrt{E_m R_0^2}\sqrt{E_m r^2}\)。在未证该误差足够小前，有限轮不保留 (21) 无余项的结论。

## 3　对接两臂

沿 [SHIFT (9)–(14)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/dual-innovation60/SHIFT.md)，取 \(B\) 为公共远片和交换的两近片，\(y\) 取近片与正带之间的固定分隔片。对远端移动时把环的方向反过来，\(v\) 为固定端。\(w=P_1-p_0\)，用该稿 (12) 的同格 \(L^2\) 控制，滑动一格的 \(f_1-F_0\) 可换成 \(f_1-f_0\)，与 \(w\) 配对的误差为 \(O_R(a^{3/2})\)。双端取小保证换位不增费用。

\(E_mY^2\le4E_m(w\cdot U)^2\)。为避免把不对称的误差从一种边缘搬到另一种，直接改用反对称的 \(w=p_1-p_0\)，其中 \(p_0,p_1\) 是同一负臂核比在两端的值。先在 \(\lambda\) 上用 \(O_R(a^{3/2})\) 换两因子。此时有精确恒等 \(E_m(w\cdot U)^2=E_p(w\cdot U)^2\)，所以
\[
 E_mY^2\le4E_{\omega}[(P_1-p_0)^*Q_1^+(P_1-p_0)]+O_R(a^{3/2}).          \tag{22}
\]
只需 (12) 在原端点的估计即可。右端可按 [LABEL (21)–(22)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/innovations60/LABEL.md) 望远镜求和。若在这一批 \(Y\) 上能证明加性项按 \(m\) 分开计费后的成本总和受 (22) 右端总和的常数倍控制，则同批 \(D\) 的绝对值和只需用 (13) 和该四点费用。这个附加上端仍待证明。

## 4　切向量和真正的障碍

给定一端 \(x\)，余下两片为 \(y,v\)。设切场得分为 \(a_1(y),b_1(v)\)，\(P,Q\) 分别为给 \(y,v\) 的正交投影，\(z=a_1-b_1\)。积分半群可得
\(Qa_1=\nabla_x\log K_{b+c}\)，\(Pb_1=\nabla_x\log K_{c+d}\)，这里省去第一段相邻交换，三段为 \(b,c,d\)。因此
\[
 \|a_1-Qa_1\|^2=\|z\|^2-\|Qz\|^2,\qquad
 \|z\|^2=\langle a_1,Pz\rangle-\langle b_1,Qz\rangle,\qquad
 (I-PQP)a_1=Pz-PQz .
\]
可在两端的共同常数上中心化。对 \(QY=0\) 的真实试词，若 \(w_0=(I-PQP)^\dagger PY\) 存在，则
\(\langle z,Y\rangle=\langle Pz,w_0\rangle-\langle Qz,Qw_0\rangle\)。
若用 \(w_N=\sum_{j<N}(PQP)^jPY\)，还须补
\(\langle a_1,(PQP)^N PY\rangle\)。这是一条单向量的逆费用。其有限交换版用 (20)–(21)，无需对核作导数。

两公平号 \(y,v\) 取 \(m=(1+\rho yv)/4\)，\(0<\rho<1\)，令
\(r=\ell(y-v)\)，\(0<\ell<1/2\)，\(p=m(1+r),q=m(1-r)\)。两律均严格正且共享相同交互项，对数比等于 \(\operatorname{artanh}(2\ell)(y-v)\)。这时
\[
 E_m r^2=2\ell^2(1-\rho),\qquad
 \|Pr\|^2+\|Qr\|^2=2\ell^2(1-\rho)^2 .
\]
\(Y=y-\rho v\) 满足 \(QY=0\)，本身加性。最小拆开成本与总平方的比值为 \((1+\rho^2)/(1-\rho^2)\)，可任意大。两张边缘的严格正性和条件中心化不足以统一这个比值。这只检验共享交互的两元投影，未实现同一个 Wilson 半群。

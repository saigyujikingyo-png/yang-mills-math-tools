# 大幅慢漂移、大幅有序往返及任意改号子区间

2026-12-17，TD85–101。沿 [TD74–84](MARK.md)、[ED76–90](../physical-drift175/LINES.md) 和 [ED139–150](../physical-drift175/STOP.md)。此处只有两份，无额外储备。作用以 \(\sqrt{B}=\sqrt V/16\) 为单位。两份上的配对参数不在原核中增加一步。

## 1　可在单份上读的结论

取公平符号表 \(\sigma_j\in\{-1,1\}\) 独立，\(b=\sigma_A\)。每条线 \(\gamma=(\sigma,X_0)\) 从原律独立于符号出发，用 [ZR2–5](../physical-zero173/CURRENT.md) 的
\[
 g=P_1(1+mH)^{-1}b,\quad W=\sqrt m Dg,\quad
 q=P_1 b-g,\quad
 \dot X_t=\sqrt m W(X_t),\quad j_t=\exp(-\int_0^t q(X_s)\,ds).
 \tag{TD85}
\]
\(m=m_A\)。有 \(|q|\le2,\ e^{-2}\le j_t\le e^2,\ E j_t F(X_t)=E F,\ \int_0^1 |W(X_t)|^2dt\le2\)。线参数 \(t\in[0,1]\) 与真实扩散时间及物理热长都不同。读 \(y(t)=Y(X_t)/\sqrt B,\ b(t)=b(X_t)\)。

对任意正长闭区间 \(I\subset[0,1]\)，将二者按仿射重参数化到单位区间，记 \(y_I,b_I\)。令
\[
 E_a(y_I)=\inf_{\substack{z\in H^1(0,1)\\\|z-y_I\|_\infty\le a}}
                         \int_0^1|\dot z|^2,\qquad
 B_I=\operatorname{var} b_I,\qquad
 R_a(I)=\frac{1+E_a(y_I)}{1+\operatorname{var} y_I}.
 \tag{TD86}
\]
方差均为单位区间的均匀方差。\(a>0,\ K\ge1\) 固定常数。\(h=e_A\)，取 [TD16](ENERGY.md) 的 \(G_h=\mathcal G(W_h)\)，**只要一张单份的表**。设
\[
 \Delta=(1+G_h)\mathcal L_m+X^{-1},\qquad
 \Delta_0=(1+L^2\beta^{-3/2})\mathcal L_m+X^{-1}.
 \tag{TD87}
\]
由 TD21 有 \(\Delta\le C\Delta_0\)。本页证明
\[
 \boxed{\begin{split}
 &E_\gamma\!\left[B_{[0,1]}{\bf1}_{R_a([0,1])\le K}\right]
                         \le C_{a,K}\Delta^{1/4},\\
 &E_\gamma\left|\bigcup_{I:\ B_I\ge\tau,\ R_a(I)\le K} I\right|
             \le C_{a,K}\tau^{-1/2}\Delta^{1/4},
                        \qquad 0<\tau\le1 .
 \end{split}}\tag{TD88}
\]
第二行允许先看整条线再选任意位置和长度。常数不依赖有多少次穿越与最大作用差。另一个整线版本将 \(1+\operatorname{var}y\) 改成 \((1+\operatorname{osc}y)^2\) 也成立。还有
\[
                   E_\gamma B_{[0,1]}\ge c>0 .\tag{TD89}
\]
因此只要 \(G_h\) 有界，任一左边有固定正下端都给出真 \(\Gamma_{m_A}\) 的固定下降。如果只给出 \(\Delta_0\to0\)，TD88 两项对所有固定参数都须消失。这里不需要 \(m_A=O(v_0)\) 或物理偏移 \(c\) 的上端。

## 2　两份各自选区间

先给每条线任选可测的互不交内点的至多可数个 \(I\)，其中 \(R_a(I)\le K\)，不必要求 \(B_I\ge\tau\)。区间长度写 \(s_I\)。保留的线段都要求 \(\sup y_I\le A_0\sqrt B/2\)，免去截断 \(y\) 的差异。排除整条线中有任意一次超限的概率至多 \(C e^{-cB}\)。确实由 ZR35 和力上确界
\[
         |\dot y|\le C m\sqrt\beta ,\qquad \log m=o(B).
 \tag{TD90}
\]
取间距逆数 \(1+C m\sqrt\beta\) 的网，在每个固定时刻用 \(j_t\) 的界及 SH34 的尾，再取并，取 \(A_0\) 足够大。

对每个保留区间可选可测的 \(z=z_I\) 满足
\[
 D_I=\operatorname{osc}z\ge1,\quad
 \|z-y_I\|_\infty\le a+3,\quad
 \|\dot z\|_2\le C_{a,K}D_I,\quad
 \|\dot z\|_\infty\le 1+C m\sqrt\beta .
 \tag{TD91}
\]
例如取等距网，网距小于 \(1/(2+2C m\sqrt\beta)\)。在网点处容许误差 \(a\) 的连续分段线性函数中最小化平方速度，再以最小二范破同分。可行解插值不增加 \(H^1\) 半范。全段误差至多 \(a+1\)。相邻最优值之差不超过原网值的最大相邻差。取相邻差达到最大正值的一个极大连续块。若它超过原相邻差上端，块左端可向上动或右端可向下动，否则左端已触上障碍且右端触下障碍，与块总差矛盾。在可动端，外侧差严格小于块差或处于自由边界，微动会严格减能。负差同理。若所得振幅小于一则改用 \(z(0)+t\)。其余用 \(\operatorname{var} y_I\le(\operatorname{osc} y_I)^2\) 得 TD91。这也证明前述振幅分母的版本。

对每段取
\[
 P_I(t)=\int_0^t(\overline b_I-b_I)\,dv,\quad
 Q_I(t)=\frac1{D_I}\int_0^t(\overline z_I-z_I)\,dv .
 \tag{TD92}
\]
两者端点为零，一阶导数及自身一致有界。且
\[
 \int(-\dot P_I)b_I=B_I,\qquad
 \int Q_I\dot z_I=\operatorname{var} z_I/D_I\ge c_{a,K}D_I .
 \tag{TD93}
\]
后式由 TD91 的二阶积分界，距极小点与极大点各有长度至少 \(c_{a,K}\) 的邻段分别处于上下四分之一高带，取两次独立均匀时间算方差。

两份独立的线各自作相同选择，取其中两段 \(I,J\)，局部时间 \(t,u\)。用 \(D_I\le D_J\) 的有序部分。写 \(z=z_I,\ z'=z_J\)，上标撇仅表示第二段。给 \(l\) 为 \(z(t)+z'(u)\) 最近的整数，同距取小，记相应层指示为 \(H_l\)。在时间方形上
\[
 \mathcal V=\dot z'(u)\partial_t-\dot z(t)\partial_u,\qquad
 \operatorname{div}\mathcal V=0,\quad
 \mathcal V(z+z')=0 .
 \tag{TD94}
\]
故对任意光滑双场测试 \(\varphi\)，在两段的轨道点读它，有
\[
 \begin{split}
 &\int H_l\,\frac{P_I Q_J}{D_J}\,\mathcal V\varphi\,dtdu
       =\int H_l S_{IJ}\varphi\,dtdu,\\
 & S_{IJ}=\frac{-\dot P_I Q_J\dot z'+P_I\dot Q_J\dot z}{D_J},
 \qquad
 \sum_l\int H_l S_{IJ} b_I(t)\,dtdu
       \ge c_{a,K} B_I .
 \end{split}\tag{TD95}
\]
先把 \(H_l\) 换成 \(z+z'\) 的有界光滑函数，再逐点逼近指定半开区间指示。最后一行第二项对 \(u\) 的积分为零，第一项用 TD93。

## 3　换回两个起点并核对二阶矩

TD95 乘 \(s_I s_J\,{\bf1}_{D_I\le D_J}\)，对所有选段求和并对两个原起点积分。先固定两套符号。将两段时间改回全线参数 \(v,w\)，记 \(j_v,j'_w\) 为两条线的雅可比，当前点为 \(X_1,X_2\)。把起点分别换成当前点，此后每个被积项中的原起点都取逆流 \(X_{-v}(X_1),X'_{-w}(X_2)\)。若 \(v,w\) 落在上述选段内，取
\[
 (\eta_{1,l},\eta_{2,l},q_l)=
 \int_{[0,1]^2}
 \frac{{\bf1}_{D_I\le D_J}H_l}{j_v j'_w}
 \left(\frac{s_I P_I Q_J\dot z'}{D_J},
       -\frac{s_J P_I Q_J\dot z}{D_J},S_{IJ}\right)\,dv\,dw.
 \tag{TD96}
\]
未入选时被积项为零，端点并列可任取。这里 \(t,u\) 为 \(v,w\) 对应的局部时间。先在起点积分再换元，故即使某些当前点在逆流上触及选段的端点，也只在乘积零集内发生。由 TD85、95 正有 TD81 的弱等式，因为 \(d\varphi/dt=s_I\sqrt m\,W_1\cdot D_1\varphi\)，第二份同理。这个顺序不需要微分区间选择或流线标记。

对每侧取单份包络
\[
 a_i(X)=C\int_0^1 {\bf1}_{v\in I}
          \frac{1+|\dot z_I(t)|/D_I}{j_v}\,dv .
 \tag{TD97}
\]
同样先逆流还原该侧起点。TD96 的第一项只需第二份包络，第二项因 \(D_I\le D_J\) 只需第一份包络，源项由两者之和支付。由 Jensen、换回起点及 TD91，
\[
 E a_i^2\le C E\sum_I s_I
              (1+\|\dot z_I\|_2^2/D_I^2)\le C_{a,K}.
 \tag{TD98}
\]
逐场上端由 TD91，层宽由 TD91 和 TD90 之后的筛线，层数至多 \(C\sqrt B\)。故 TD81 全部成立。

写单线的选段总量 \(L_\gamma=\sum_I s_I\) 和信号 \(B_\gamma=\sum_I s_I B_I\)。对符号和起点取平均，由 TD95 及两条线同律，
\[
 \begin{split}
 E_{\sigma,\sigma'}\sum_l\langle b_1,q_l\rangle
 &\ge c_{a,K}\,E\sum_{I,J}s_I s_J
                     {\bf1}_{D_I\le D_J}B_I\\
 &\ge \tfrac12 c_{a,K}(E B_\gamma)^2.
 \end{split}\tag{TD99}
\]
因为 \(B_J\le1\)，可先乘 \(B_J\) 再对换。若每个选段均有 \(B_I\ge\tau\)，直接给出 \(\tfrac12 c_{a,K}\tau (E L_\gamma)^2\)。两份各自先选段，排序只在乘积上读。

另一方面，TD82 的 \(b^\circ=b_1{\bf1}_{A(X_1)\ne A(X_2)}\) 有
\[
 \mathcal D_m(b^\circ)\le C\mathcal L_m,\quad
 E_\sigma p_b(1)=p_h(1)=O(X^{-1}),\qquad
 E_\sigma\mathcal G(W)=G_h .\tag{TD100}
\]
第一项对任意符号成立。若首末有序号对相同或均同号，\(b^\circ\) 不变，其余情况至少一个归一楔积变动量的平方不小于 \(cM^2\)，除以总对数仍有固定下端。后两项用独立公平符号消交叉。于是 TD82 的平均右边至多 \(C_{a,K}\sqrt\Delta\)。若直接估 \(b_1\) 的真实亏损，附加的同号概率会被 \(1+G_h\) 放大，故只在 TD82 移去热流时恢复这部分。

整段按条件选或弃即得 TD88 第一行。第二行可按 [ED139–146](../physical-drift175/STOP.md) 作区间选择。具体将长度限制为至少 \(1/n\)，方差对两端连续，\(E_a\) 对一致收敛下半连续，故可行端点对构成紧集。按最长优先取内点不交的区间，同长取最左，最多 \(n\) 个，三倍伸长覆盖该族并集。可测性也可先对有理端点用 \(a+1,2K,\tau/2\) 的放宽条件。原任一正长区间均能从外逼近，因原 \(z\) 在单位区间上仍可用且新读数一致趋近，方差连续。对可数族先取有限前缀再取极限。这样 TD99 后的加强给第二行，筛线损失由 \(X^{-1}\) 吸收。

最后，任取固定非负光滑 \(\xi\) 紧支撑于 \((0,1)\) 且积分一。令
\[
 I_\gamma=\int_0^1 j_t(\xi q(X_t)-\dot\xi)b(t)\,dt,
 \qquad E I_\gamma=Q_h\ge c,\quad
 |I_\gamma|^2\le C B_{[0,1]} .\tag{TD101}
\]
均值由 TD85 的换元及 TD19。积分系数为 \(-\partial_t(j_t\xi)\)，故可减去整线 \(b\) 的均值，再用 Cauchy。由此得 TD89。在以 \(I_\gamma^2\) 归一的律下，TD88 第一行还给 \(R_a([0,1])\to\infty\) 依概率，只需 \(\Delta\to0\)。同样适用于振幅分母，或 [ED79](../physical-drift175/LINES.md) 的固定短时平滑星号律。

**适用情形。** 若在正量改号区间上能在 \(a\sqrt B\) 的作用误差内用固定个前缀余弦模拟合，则 TD86 的比值有固定上端，因 \(\int|\dot z|^2\le (\pi k)^2\operatorname{var}z\) 且 \(\operatorname{var}z\le 2\operatorname{var}y+2a^2\)。幅度无论多大、两端相同或相反均可。此结论去掉了 ED81 中额外伙伴数的下限，代价是保留 \(G_h\) 或使用 \(\Delta_0\)。这里没有证明原 Wilson 线上这类区间的联合质量必有正下端。

# 斜切插值给剩余聚点谱的线性动量上端

沿用[动量矩 (W22)](MOMENTS.md)的上游。只要求 \(X_nJ_n=O(1), b_n\to0\)，允许二阶原子。对任意剩余聚点，空间 \((L,Y,Z)\) 上沿 \(L\) 轴的每根整数动量 \(m\) 满足
\[
 \boxed{\qquad |m|\le C\,L(1+E),
                   \qquad L\ge1,\quad Y,Z\in I\Subset(0,\infty).\qquad}
                                                                      \tag{W34}
\]
常数可依赖同一张实表及 \(I\)。特别在任一固定正紧空间盒上，非零标记能量有严格正下端，所以 \(|\mathbf m|_\infty\le C_I E\)。这没有给出欧氏光速常数，也没有把聚点表的结论用于任意有限 \(n\) 的全部高能根。

**做法。** 仍在[三个斜切点](README.md)的同一格基上工作。节点 \(l/q\) 取一小段整数 \(l\)。对空间边用正解析权积分，再把相位换成线性变量。所取 \(q\) 略小于目标能量乘长度的量级。[动量矩](MOMENTS.md)先把能窗中的频率压到远低于采样率 \(q\)，然后用同一斜缝沿时间的解析性。对邻近频率只在实轴取绝对值会损失所需符号，第 3 节给出正下端。

## 1　只在真实节点相等的两种读法

取某一根 \(E=E_i(L,Y,Z)\)，可设 \(m>0\)。令
\[
      P=L(1+E),\qquad q=\lceil P/\log P\rceil,\qquad
      \lambda=2\pi m/q,\qquad
      W(v)=\left(\frac v{(1+v)^2}\right)^{2048}.
\]
下文只需 \(P\) 充分大。记
\[
        w(z)=\frac{z}{1-z^2},\qquad
        \tau(w)=\frac{1+\sqrt{1+4w^2}}2 .
\]
取零点附近的解析支，则 \(\tau(w(z))=1/(1-z^2)\)，\(\tau(w(z))+w(z)=1/(1-z)\)。置
\[
 G_0(t;V)=G(t;V,Y,Z)-\sum_{m_i\ne0} e^{-tE_i(V,Y,Z)},
\]
仅除去长轴有非零标记的项。以 \(D^\phi\) 表示斜原迹减 \(h_n\) 后的聚点，与[动量矩 §1](MOMENTS.md)相同。用 \(dv/v\) 作积分测度，定义
\[
 \begin{split}
 A_q(z)={}&\int_0^\infty W(v)
       D^{-1/(2q)}\!\left(\frac{vL}{q}\frac{1-z}{1+z},\,2vL\right)\frac{dv}{v}\\
     &-\int_0^\infty W(v/(1-z))
       G_0\!\left(\frac{vL}{q(1-z^2)};\,vL\right)\frac{dv}{v}.
 \end{split}                                                       \tag{W35}
\]
有一个固定的复圆盘 \(|z|\le r_0\)，其内 \(A_q\) 全纯且 \(|A_q|\le C P^{16}\)。说明全长积分的上端。在 \(u=vL\)，时间 \(\asymp u/q\)、所用空间边 \(\asymp u\)，另外两根保持在 \(I\) 时，普通迹减法后的绝对值和非零标记热权均至多
\[
                     C q^8(1+u^8+u^{-8}).                         \tag{W36}
\]
取一个二进倍率与 \(\max(1,q/u)\) 同阶，使各边有统一正下端，按逐轴二次上端，费用至多 \(C[1+\log^+(q/u)+(u^2/q)^2\max(1,q/u)^8]\)。标记热权用 (T9)。斜普通上端由相邻 \(V/U\) 为整数的点内插。下端沿 \(U\) 用 \(U=V,2V\) 给出，前者是普通带缝读数有两侧界，后者只需普通上端。再用 (W24) 同样的中心差、三角比较和右半平面二阶导数的实部控制，得到固定相对复邻域内同样的 (W36)。\(G_0\) 的复上端直接用普通迹和非零标记和。所有角均固定，未复化扭角。对每个固定 \(q\) 可在实长度紧盒作共同提取，\(D^\phi\) 的实连续性也可由 [SECOND](../../2026-12-13/physical-shift87/SECOND.md) 的实支变化率和非零标记热权获得。沿时间的复延拓由正规族给出。因 \(|W(v/(1-z))|\le C W(v)\)，(W36) 足以积分并给所述界。

在 \(z=l/q\)，\(l\) 整数，\(|z|\le r_0\) 时，第一行是真实斜切的普通表示，时间 \(vL/(q+l)\)、空间边 \(vL(1-l/q)\)、角 \(-l/(q^2-l^2)\)。在此普通表示里将 \(v(1-z)\) 改记为 \(v\)，得到
\[
 A_q(z)=\int_0^\infty W(v/(1-z))
        \sum_{m_j\ne0}
           \exp\!\left[-a_j(v)\tau(w(z))-i\lambda_j w(z)\right]\frac{dv}{v},
 \quad
    a_j(v)=vL E_j(vL,Y,Z)/q,\quad \lambda_j=2\pi m_j/q .           \tag{W37}
\]
只在这些实节点使用 (W37)，右边的整份和不需要复化。积分时可直接使用各固定整数标记的谱测度，对有截止的积分用有界 Borel 函数即可。其可测性由实支比较和正时间的可和性得到。

在 (W37) 只保留
\[
             P^{-1/32}\le v\le P^{1/32},\qquad
                           a_j(v)\le128\log P .                    \tag{W38}
\]
按 (W36) 丢去的两端权至多 \(C P^{16-(2048-8)/32}\)。高能尾再留一半时间支付，至多 \(C P^{16-64}\)。故实节点上的总误差为 \(O(P^{-40})\)。保留的项按 \(W(v)\,dv/v\) 计的总数至多 \(C P^{144}\)，用 (W36) 的时间 \(vL/q\) 和 \(e^{a_j}\le P^{128}\) 即得。

所有保留的 \(|\lambda_j|\) 以及目标 \(\lambda\) 至多 \(P^{1/3}\)，于足够大 \(P\) 成立。确实沿标记把 \(vL\) 退回到 \(L\)，保留根的能量至多 \(C P^{1/16}P/L\)。在 \(L\) 上用 (W22) 的 \(b=24\) 阶对（即动量的 48 次幂），热时长取 \(1/(1+E')\)，得到 \(|m_j|\le C L^{1+1/24}(1+E')^{1+3/24}\)。代入 \(P/L\ge1\) 后上端不超过 \(C P^{(1+1/16)(1+3/24)}\)。除以 \(q\) 即得。另一方面，对 \(1\le v\le2\)，目标标记至少有一根满足 \(a_j(v)\le4\log P\)，由 \(E_j(vL)\le v E\) 得到。

## 2　有限网格的解析积分

反设 \(\lambda\ge C_*\log P\)，常数 \(C_*\ge128\) 将在最后选定。取充分小的固定 \(r>0\)，置 \(N=\lfloor rq\rfloor,\ R=(N+1/2)/q\)，故 \(R\) 与 \(r\) 同阶。使用实数
\[
 T=\Re\frac1q\sum_{|l|\le N} A_q(l/q)
    w'(l/q)\exp\!\left[-\lambda w(l/q)^2+i\lambda w(l/q)\right].
\]
有
\[
                             |T|\le C P^{16} e^{-c\lambda}.        \tag{W39}
\]
下面同时记录将 (W37) 单项换成积分的误差。对全纯 \(F(z)\)，在竖边 \(\Re z=\pm R\)、横边 \(\Im z=\pm r'\) 的小矩形上，以
\[
                              B(z)=\frac1{1-e^{-2\pi i q z}}
\]
乘 \(F\) 作围道积分。各内极点的留数是 \(F(l/q)/(2\pi i q)\)。将实轴积分写成下半矩形的另三边积分，按正向围道相减，得到
\[
  \left|\frac1q\sum_{|l|\le N}F(l/q)-\int_{-R}^R F(u)\,du\right|
   \le\int_{\partial {\rm rect}}
       |F(z)|\,|B(z)-\mathbf1_{\Im z<0}|\,|dz| .                   \tag{W40}
\]
横边上末因子至多 \(2 e^{-2\pi q r'}\)，竖边因 \(qR\in\mathbb Z+1/2\) 至多 \(e^{-2\pi q|\Im z|}\)。这项在竖边不能删掉，保留的某些频率可比 \(\lambda\) 大得多。

先取 \(F=A_q w'\exp(-\lambda w^2+i\lambda w)\)。令 \(r'\) 是比 \(r\) 小的固定常数，保证竖边 \(\Re(w^2)\ge c r^2\)，且 \(|\Im w|\le C |\Im z|\)。横边的指数损失 \(O(\lambda)=o(q)\)，竖边由上述末因子吸收 \(e^{C\lambda|\Im z|}\)。因此 (W40) 右边至多 \(C P^{16} e^{-c\lambda}\)。实积分向上移动固定的小高度 \(r'\)，横边有 \(\Im w\ge c r'\)，而 \(\Re(w^2)\ge-C (r')^2\)。在竖边仍有 \(\Re(w^2)>0,\ \Im w\ge0\)。这证明 (W39)。

再以 (W37) 的每个保留项代替 \(A_q\)，固定 \(v,j\)。同一估计用 \(|\lambda-\lambda_j|\le 2P^{1/3}=o(q)\)，得 (W40) 的误差至多 \(C W(v)e^{-c\lambda}\)。这里只将有限能窗中的单项用作解析积分的被积函数。按 (W38) 后的总数界，
\[
 T=\int_{(W38)}\sum_{m_j\ne0}
       I(v,a_j(v),\lambda-\lambda_j)\,\frac{dv}{v}
         +O(P^{-40}+P^{144}e^{-c\lambda}),
\]
\[
 I(v,a,\beta)=
  \Re\int_{-w(R)}^{w(R)}
       W(v(\tau(w)+w))\,\exp[-a\tau(w)-\lambda w^2+i\beta w]\,dw. \tag{W41}
\]
最后一式只在实轴作 \(z\mapsto w\) 换元。这里的带条件积分表示先限制 \(v\) 再逐点在 (W38) 的能窗内求和。

## 3　保号和远频估计

在 \(0\le a\le128\log P\le\lambda\) 上有
\[
 \begin{split}
 I(v,a,\beta)&\ge -C W(v)e^{-c\lambda}\qquad(\beta\in\mathbb R),\\
 I(v,a,0)&\ge c W(v)e^{-a}/\sqrt\lambda .
 \end{split}                                                       \tag{W42}
\]
把 \(r\) 取得充分小，在 \(|w|\le4r\) 内同时有
\[
   \Re\tau(w)>1/2,\quad 1\le\Re\tau''(w)\le3,\quad |\tau'''(w)|\le C,
   \qquad \left|\frac{W(v(\tau(w)+w))}{W(v)}-1\right|\le 1/4 .
\]
最后一条对全部 \(v>0\) 统一，因为令 \(d=\tau+w\) 后该比为
\([d/(1+(d-1)v/(1+v))^2]^{2048}\)。取 \(\delta>0\) 固定且小于 \(r/8\)。

若 \(|\beta|\ge\delta\lambda\)，把路径移到 \(\Im w=(\delta/4)\operatorname{sgn}\beta\)，水平段指数实部至多 \(-3\delta^2\lambda/16\)。两竖段因为 \(\beta\Im w\ge0\)、\((\Re w)^2-(\Im w)^2\ge c r^2\)，也是指数小量。

若 \(|\beta|<\delta\lambda\)，取唯一 \(|s|\le\delta/2\) 满足
\[
                    2\lambda s+\frac{2as}{\sqrt{1-4s^2}}=\beta .
\]
左边严格递增且为奇函数，故 \(s\beta\ge0\)。把路径移到 \(\Im w=s\)，两竖段仍至多 \(C W(v)e^{-c\lambda}\)。置
\[
                \Phi(w)=-a\tau(w)-\lambda w^2+i\beta w.
\]
则 \(\Phi(is)\) 为实数，\(\Phi'(is)=0\)，\(\Phi''(is)\) 也为实数。沿水平段，由上述二、三阶导数界和 \(a\le\lambda\)，
\[
 -\tfrac52\lambda u^2\le\Re[\Phi(u+is)-\Phi(is)]\le-\lambda u^2,
       \qquad |\Im\Phi(u+is)|\le C\lambda |u|^3 .
\]
在 \(|u|\le4/\sqrt\lambda\)，后者一致趋零。故该段被积式实部至少为 \(W(v)e^{\Re\Phi}/2\)。只取 \(|u|\le1/\sqrt\lambda\) 就有 \(e^{-5/2}W(v)e^{\Phi(is)}/\sqrt\lambda\) 的下端。其余 \(|u|>4/\sqrt\lambda\) 的积分模至多
\((5/4)\int_{|z|>4}e^{-z^2}\,dz\) 乘 \(W(v)e^{\Phi(is)}/\sqrt\lambda\)，比刚才的下端小。故整条水平段的实部非负。若 \(\beta=0\) 则 \(s=0,\ \Phi(0)=-a\)，给第二式。这就证明了 (W42)。

在 (W41) 的 \(1\le v\le2\) 上，目标标记总有至少一项 \(\lambda_j=\lambda,\ a_j(v)\le4\log P\)。因而
\[
         T\ge c P^{-4}/\sqrt\lambda
                         - C\left(P^{-40}+P^{144}e^{-c\lambda}\right).
\]
常数 \(c>0\) 只需先依固定圆盘、积分区间和权选择，与 \(C_*\) 无关。取 \(C_*\) 足够大，使 \(\lambda\ge C_*\log P\) 时两种指数误差均为 \(O(P^{-20})\)。由 \(\lambda\le P^{1/3}\)，这和 (W39) 矛盾。故 \(\lambda<C_*\log P\) 于充分大的 \(P\) 成立，代回 \(q\) 得 (W34)。有限 \(P\) 部分直接用 (W22)；若 \(L<1\) 但三根边都在正紧盒，可用保标记比较把该边移到 1 后再用 (W34)。

## 4　使用范围

对固定正紧空间盒，(W34) 和[非零标记间隙](../physical-mark107/README.md)使 \(G^\theta(t;S)-G(t;S)\) 的离散标记热和能延入
\(\sum_j|\Im\theta_j|<c_I\Re t\)，在内紧集绝对收敛。该结论也只用于聚点谱。给定 \(L\ge1\) 与固定正紧旁观盒，沿长轴的实际位移 \(\theta L\) 在 \(|\Im(\theta L)|<c_I\Re t\) 也可以使用同样的绝对收敛，代价含一份 \(e^{C|\Im(\theta L)|}\)。解析插值只在原平移标记已为整数、且各能级保留正整数重数后进行。


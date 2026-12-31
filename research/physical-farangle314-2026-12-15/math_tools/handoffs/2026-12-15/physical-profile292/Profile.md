# 真实两片从短弧到半周的互信息

在[首页](Identity.md)所列的主峰前件和限序下。取原峰圆 \(\mu=\mu_T\)，最初先用 [SR4–6](../physical-relay290/Time.md) 的细网筛选，
\[
 E=\{G_f=\bot\},\qquad P=\mu(\cdot\mid E),\quad P_+=\mu(\cdot\mid E^c).
\]
取 \(s=T/(2k)\in[1/2,1)\)，\(a=s/q,\ n=T/a,\ u=e^{-ca},\ \lambda=1-u\)。
主式可取任意足够大的固定二幂 \(q\)，也允许 \(q^3=o(L)\)。
所有事件仍用同一套对称两端色 \(h_i\)。原号 \(G=J_F\) 和细整号 \(G_f\) 错配 \(X^{-1+o(1)}\)。本文最后换回 \(G\) 时只换筛选，起段先验及整字仍按细网定义。

用 \(z_v\) 表示时刻 \(v\) 的完整原三维片。令 \(i_d=i_\mu(z_v:z_{v+d})\)，分子和两个边缘始终用这只**未筛选**峰圆的真律。时刻 \(v\) 任意预置，\(8a\le d\le T/2\)，时刻和间隔均为真整步，无须是 \(a\) 的整数倍。将从 \(v\) 至 \(v+d\) 这条弧向外包到最近整细弧，记包络长 \(ra\)。设 \(Y(v,d)\) 在包络上全同一个 \(i\in K\) 时为 \(i\)，否则为星。写
\[
 p_i=\langle h,g_i\rangle^2,\quad
 \ell_i=\min\{L,\log(1/p_i)\},\quad \ell_*=0,\qquad
 \mathcal H=\sum_{i\in K}p_i\ell_i .
\]
零质量按 \(\ell_i=L\) 计。这里 \(h\) 是 SR5 的正端权。

## 1　结论

\[
 \boxed{\quad E_P|i_d-\ell_{Y(v,d)}|=o(L),\qquad
 E_{P_+}|i_d-L|=O(1).\quad}                                      \tag{PI1}
\]
特别地，在两片各自读满四步、六步局部环的版本中，
\[
 \boxed{\begin{aligned}
 I_P(z_v:z_{v+d}) &= e^{-cd}\mathcal H+o(L),\\
 2I_\mu(z_v:z_{v+d})&=L+e^{-cd}\mathcal H+o(L).
 \end{aligned}}                                                     \tag{PI2}
\]
两式也可用完整片。任意 \(d/m\to\infty\) 时，空号支消失到 \(o(L)\)，整圆降至 \(L/2+o(L)\)。在 \(d/m\to\log 2\) 处，超过 \(L/2\) 的那部分在 \(L\) 尺度减半。若 \(\mathcal H=o(L)\)，这不是对小量的相对误差控制。在更远处有具体上端，
\[
 \boxed{\quad cd\ge16\log T\quad\Longrightarrow\quad
 I_P(z_v:z_{v+d})\le \log R+o(1),\qquad
 I_\mu(z_v:z_{v+d})=L/2+O(1+\log m),\quad}                           \tag{PI3}
\]
其中 \(R\le C m^2\) 为 [A277.11](../physical-peakrelay277/README.md) 的峰头秩。PI3 的 \(P\) 可取原空号。若 \(R=1\)，远处空号支的整片互信息本身趋零。

后两个等式中 \(e^{-cd}\) 可直接换为 \(e^{-d/m}\)，由 \(cm\to1\) 与 \(\sup_{r\ge0}r e^{-r/2}<\infty\)。任何固定正下端的时距都能先选固定 \(q\) 覆盖。误差对所述位置和时距按预置参数一致，可作任意确定的归一加权平均。未给依当次路径选择的位置作同时估计。

## 2　未截断比较和非空号

对 \(D_v(x)=W_v(x,x)\) 用正半定核的对角界。两片联合密度受相同边缘参考的积支配，
\[
 \rho(x,y)=\frac{W_d(x,y) W_{T-d}(x,y)}{F(T)}
  \le M r(x)r(y),\quad
 r=\frac{\sqrt{D_dD_{T-d}}}{\int\sqrt{D_dD_{T-d}}},\quad
 M\le\frac{F(d)F(T-d)}{F(T)}\le C X .
\]
末式由 B1、凸性、\(F(T)=2X+O(T)\) 和 \(q^3=o(L)\)。在 \(T\) 以内且不短于 \(a\) 的实际时长，\(F(t)\le C X\)。概率有正下端的筛选只增加常数。由 [AR16–17](../physical-relay290/Halving.md)，任一对应**本律**下的信息密度截入 \([0,L]\) 的平均绝对损失为 \(O(1)\)。用 \(P\) 或 \(P_+\) 读 \(i_d\) 也可按支配先截断。对任意记录 \(A,B\) 和任一筛选支 \(\lambda_0\le C\mu\)，还有
\[
 E_{\lambda_0}|i_{\lambda_0}(A:B)-i_\mu(A:B)|\le3(\log C+1).
                                                                    \tag{PI4}
\]
对 \(AB,A,B\) 三个对数比各用上端 \(\log C\) 和负部均值至多一即可。换分支不需微分熵的连续性。

在 \(P_+\) 下连同整号的两片表，一范误差 \(O_\infty\) 内为
\[
 \frac1{|K|}\sum_{i\in K}\delta_i\otimes\nu_i\otimes\nu_i,\qquad
 \nu_i=g_i^2\,dx .                                                  \tag{PI5}
\]
\(O_\infty\) 比每个固定 \(L\) 负幂小。将两片各用至多一整细弧包住。两道间隔的 \(Q_i^j\) 逐个换成 \(\rho_i^j G_i\)。误差按号在未归一表中是 \(O(d_i^j)\)，另一道间隔作 HS 配对，所见弧上保留完整原场后测试取模，算子范数至多 \(e^{ca}\)。归一后平均费用为 \(O_\infty\)，因为 \(\sup_K n d_i=O_\infty\)。主项权 \(\rho_i^n=1+O_\infty\)，单弧内任一时位按 [AR9](../physical-relay290/SameBridge.md) 换成 \(\nu_i\)，这一步用到真实正时核。

对任意先验 \(b_i\) 和 \(\nu_i\) 信道，单片后验熵至多
\(\log\|\sum\sqrt{b_i}g_i\|_2^2\le\log\|\sum G_i\|=O(1)\)，见 [#282 单片后验](../physical-slab282/Posterior.md)。
两份给号独立的表中有
\[
 i_\pi(x:y)=-\log b_I+\log\pi(I\mid x)+\log\pi(I\mid y)
                                      -\log\pi(I\mid x,y).
\]
后面三项绝对均值之和 \(O(1)\)。对两个相距 \(\varepsilon\) 的表 \(\pi,\rho\)，在它们的共同次测度 \(\zeta\) 上，任一边缘 \(D\) 满足
\(\int|\log(d\pi_D/d\rho_D)|\,d\zeta\le 2\varepsilon\)，其中 \(\varepsilon\) 取 TV 距离。用 \(\min(b,c)|\log(b/c)|\le|b-c|\) 即得。对联合和两个边缘分别用此式，余质量用 \(L\varepsilon\) 计。与 PI4 合用即得 PI1 非空支，实际误差是 \(O(1)\)，也适用于增长的 \(q\)。

## 3　短至中时距，直接用整段余核

先令 \(cd\le16\log T\)。包络两头各加四条细弧仍落在 [SR5](../physical-relay290/Time.md) 的允许跨度，因为 \(m_0\lambda\sim L^{1/12}\gg\log T\)。令 \(H_i=\{Y(v,d)=i\}, H=\bigcup H_i\)。在包络内侧，取从第一张片右方最近网点到第二张片左方最近网点的整细弧，弧数 \(k_0\ge 4\)，长 \(w=k_0a\)。用 \(H_i^-\) 表示它全同 \(i\) 的事件，\(H^-=\bigcup H_i^-\)。有 \(H_i\subset H_i^-\)，由 SR6，
\[
 P(H^-\setminus H)=O(\lambda+\eta)=o(1),\qquad
 \sum_i |P(H_i)-u^r p_i|=O(\eta).
\]

在 \(H\) 上，加的两端也全同号所损质量 \(O(\lambda+\eta)\)。用 SR5 先换为 \(hU(d\gamma)h\) 的正开窗，两端各一次 \(Q_i^4\) 换为首项，合计误差 \(O(\sum_K d_i^4)=O_\infty\)。所见弧给号后为 SR9 的内段律，系数 \((u\rho_i)^{r+8}p_i\)。包住两片的细弧之间仍有一整间隔，在其中再换首项并用 AR9，得到
\[
 \sum_i\left\|P(H_i,z_v\in dx,z_{v+d}\in dy)
                      -u^r p_i\nu_i(dx)\nu_i(dy)\right\|_1=o(1).
                                                                    \tag{PI6}
\]
若 \(P(H)\) 有正下端，归一后先验 \(b_i=p_i/\theta,\ \theta=\sum_K p_i\)，故 \([-\log b_i]_0^L\) 到 \(\ell_i\) 的差至多 \(|\log\theta|=O(1)\)。按 §2 的后验和截断比较，在 \(H\) 上得 PI1 的空号式。若 \(P(H)\to0\)，此部分直接付 \(L P(H)\) 及截断误差即可。

余下 \(H^{-,c}\) 的真开核是
\[
 D_w=W_w-\sum_{i\in K}Q_i^{k_0}\ge0\quad\text{逐点},\qquad
 \boxed{\ \|D_w\|_{\rm HS}^2
       \le F(2w)-\sum_K\operatorname{Tr}Q_i^{2k_0}
       \le X^{o(1)}.\ }                                          \tag{PI7}
\]
第一步只用逐点非负展开平方，无需 \(D_w\succeq0\)。对第二步，SR4、[CT1](../physical-relay290/Return.md) 给
\(\big||K|-X\big|+\big|\sum_K\rho_i^2-X\big|\le X^{o(1)}\)，额外删号至多 \(X^{o(1)}\) 个。切线界
\(\rho_i^{2k_0}\ge k_0\rho_i^2-(k_0-1)\)
处理可能增长的 \(k_0\le n=L^{O(1)}\)。短端由 B1，长端由 A277.10 和 \(e^{2cw}\le T^{32}\)，得 \(F(2w)\le X+X^{o(1)}\)。这是 [AR18](../physical-relay290/Halving.md) 从四弧到增长弧数的扩展。

在 SR5 的开窗中限制 \(H^{-,c}\)。两道内网点 \(x,y\) 的边缘为
\(\phi(x)e^{-cw}D_w(x,y)\psi(y)\)，其中两只非负端权的二范至多一。若质量 \(\alpha\) 有正下端，用归一化 \(\phi^2,\psi^2\) 的积作参考，密度平方积分至多 \(\alpha^{-2}e^{-2cw}\|D_w\|_{\rm HS}^2\)。Jensen 后互信息 \(o(L)\)。给 \(x,y\) 后两张所见片各由同侧独立产生，数据处理和截断换律如 [AR19](../physical-relay290/Halving.md)。若质量趋零仍直接丢弃。\(H^-\setminus H\) 的费用也为 \(o(L)\)。于是 PI1 成立，且
\[
 E_P \ell_{Y(v,d)}=u^r\mathcal H+o(L)=e^{-cd}\mathcal H+o(L).
\]

## 4　远距，先扣去非空号，再处理带符号的核

现令 \(cd\ge16\log T,\ b=T-d\ge d\)。使用峰头而非 SR5 的长窗。记
\[
 \Pi=\mathbf1_{\log y\ge c/2},\qquad R=\operatorname{rank}\Pi,\quad
 H_t=\Pi W_t,\quad B_t=(1-\Pi)W_t,\quad
 h_t=\operatorname{Tr}H_t .
\]
此节的 \(h_t,H_t\) 是谱量。\(R\le C m^2,\ h_T=X+O(T^2\sqrt X)\)。
使用 [A277.16 证明首段](../physical-peakrelay277/README.md) 的
\(S=\sum_{i\in I_0} f_i\otimes f_i\)，取**未额外删号**的 \(I_0\)。有
\[
 \|S\|_{\rm op}\le C,\quad S(x,y)\ge0,\quad
 \|S-W_{1/4}\|_{\rm HS}\le C,\qquad
 \sum_{i\ne j}\langle f_i,f_j\rangle^2=O(\sqrt X).
\]
末式由展开 \(\|S\|_{\rm HS}^2-|I_0|\) 得到。这里只用 B277.4、B3 对核和列算子的结论，无须窄能窗消混叠。对 \(1\le t\le T\)，
\[
 \Delta_t:=\|B_t-S\|_{\rm HS}\le C(T+m)e^{ct/2},\qquad
 \|H_t\|_{\rm HS}\le\sqrt R e^{ct}.                                \tag{PI8}
\]
在 \(-1\le\log y<c/2\)，用 \(|y^t-y^{1/4}|\le Ct e^{ct/2}|\log y|\) 和固定紧时长的谱二阶矩。在 \(\log y<-1\) 直接用短端尾和。\(W_{1/4}\) 被去掉的峰头只付 \(O(\sqrt R)\)。与 P277.4 的区别是把截断位置提到 \(c/2\)，保留较小的峰头秩。

写 \(\odot\) 表示核逐点乘法。先在两张片的底上用一范数，
\[
 \begin{aligned}
 \|B_d\odot B_b-S\odot S\|_1
     &\le C\sqrt X(\Delta_d+\Delta_b)+\Delta_d\Delta_b,\\
 \|B_d\odot H_b\|_1
     &\le \Delta_d\sqrt R e^{cb}+\|S\|_{\rm op}h_b .
 \end{aligned}                                                     \tag{PI9}
\]
第二行将 \(S\) 与 \(|H_b|\) 配对，利用
\(|H_b(x,y)|\le\sum_{j\in\Pi}y_j^b|\xi_j(x)||\xi_j(y)|\)
和 \(S\) 的逐点正性。另一个交叉项交换 \(d,b\)。这一步若把 \(S\) 放入 HS 范数会多付 \(\sqrt X\)。除以 \(F(T)\) 后，三项合计至多 \(C T^2 e^{-cd/2}=O(T^{-6})\)，用 \(e^{cT}\le F(T)\le C X\) 及 \(b\ge d\)。

另一方面，PI5 换成 \(I_0,f_i^2\) 版本的代价为 \(O_\infty\)。删号差至多 \(X^{o(1)}\) 个，且
\(\|G_i-f_i\otimes f_i\|_{\rm HS}\le C d_i\)，
故 \(\|g_i^2-f_i^2\|_1\le C d_i\)，用非负首向量。\(S\odot S\) 的非对角项一范和为 \(O(\sqrt X)\)。于是未归一非空子律除以全圆质量后满足
\[
 \left\|\mu(E^c,z_v\in dx,z_{v+d}\in dy)
            -\frac{S\odot S}{F(T)}\,dx\,dy\right\|_1=O_\infty .
\]
这也适用于原 \(G\) 的筛选。由两片真密度和 PI9 相减，
\[
 \boxed{\quad
 \left\|P_{v,v+d}-\frac{H_d\odot H_b}{h_T}\,dx\,dy\right\|_1
      =O(T^{-6}) .
 \quad}                                                           \tag{PI10}
\]
可先按 \(F(T)\mu(E)\) 归一，再用 \(h_T/(F(T)\mu(E))=1+O(T^2/\sqrt X)+O_\infty\)。归一化的误差要乘带符号核的一范数，下式给它至多 \(R=O(m^2)\)，所以仍可吸收。这里没有把峰头核当概率转移。

令 \(\sigma=H_d\odot H_b/h_T\)。按 PI4 之前的对角估计，
\[
 |\sigma|\le M_0 r_0\otimes r_0,\qquad
 M_0=\frac{h_d h_b}{h_T}
     =\left(\sum_{j\in\Pi}\omega_j^{d/T}\right)
      \left(\sum_{j\in\Pi}\omega_j^{1-d/T}\right)\le R,\quad
 \omega_j=y_j^T/h_T.
\]
\(r_0\) 为 \(\sqrt{H_d(x,x)H_b(x,x)}\) 归一后的密度。末步用同序两列的切比雪夫和不等式。把真密度 \(p\) 拆成 \(p\wedge (M_0 r_0\otimes r_0)\) 及余量，余量质量 \(\varepsilon\le C T^{-6}\)。给拆分位，在第一份用刚才的积支配，余量仍用 §2 的 \(C X\) 支配。故
\[
 I_P(z_v:z_{v+d})
 \le h_2(\varepsilon)+(1-\varepsilon)\log\frac{M_0}{1-\varepsilon}
                       +\varepsilon\log\frac{C X}{\varepsilon}
 \le\log M_0+o(1).                                                 \tag{PI11}
\]
零项按连续值计。这里的 \(h_2\) 是二元熵。PI3 对空号的上端因此可换为较小的 \(\log M_0+o(1)\)。由 PI4 和信息密度负部上端，\(E_P|i_d|=O(1+\log m)\)。又 \(Y(v,d)\ne *\) 强制其起首至少 \(\lfloor 8\log T/(ca)\rfloor\) 条细弧全同，按 SR6 概率为 \(o(1)\)。故远距也有 PI1。

综合 PI1、PI4、两支概率 \(1/2+X^{-1+o(1)}\) 得 PI2–3。改用局部环，只在未筛选真律的两片信息密度付平均绝对误差 \(\log8+1\)，理由同 [AR13 末段](../physical-relay290/Halving.md)。再用支配和 PI4 换到任一支。对 PI3 的空号上端，直接对 \(P\) 作数据处理，不付常数。原 \(G\) 和细网的互换对真密度用先截断、最后用本律尾界。在 PI10 直接用错配的一范误差，所以 PI11 的 \(o(1)\) 保留。

## 5　同一样本上的整圈曲线

以 \(i_{j,d}=i_\mu(z_{ja}^\circ:z_{ja+d}^\circ)\)，\(\bar i_d=n^{-1}\sum_j i_{j,d}\)。上圈为单片四、六步环。取 [SR27](../physical-relay290/Clock.md) 的起段整字 \(J\)，固定最短段 \(4(k'+1),\ k'\ge1\)，只在细网 \(P\) 下定义 \(P(J)\)。有
\[
 \boxed{\quad E_P\left|\frac{\bar i_d}{L}
              -e^{-cd}\frac{-\log P(J)}{L^2}\right|=o(1).\quad}       \tag{PI12}
\]
在完全未筛选的峰圆上可免读隐号和另一周期。固定 \(d_0=3/32\)，选 \(q\) 使 \(8a\le d_0\)。则
\[
 \boxed{\quad E_\mu\left|
   \bar i_d-e^{-cd}\bar i_{d_0}-(1-e^{-cd})i_{0,T/2}\right|=o(L).\quad} \tag{PI13}
\]
最后一项**只用一对对径片**。它除以 \(L\) 后在 \(L^1(\mu)\) 内逼近非空号指示。近圈的平均项仍需按原细网平均，不能用某一个起点的驻留代替。

证明 PI12。写 \(Z_{j,l}=\ell_i/L\) 当 \(H_{j,l}(i)\) 发生，否则为零，\(l\ge4\)。在 \(cd\le16\log T\) 时取 \(r=\lceil d/a\rceil\)。SR7 的同一块内预测可加强为
\[
 E_P\left| E_P\big(Z_{j,r}-u^{r-4}Z_{j,4}\mid
               Y_{\mathrm{block~start}},\ldots,Y_j\big)\right|
     \le C(\eta+O_\infty).                                        \tag{PI14}
\]
将条件期望与任一模至多一的既往测试配对。给当前四弧全同 \(i\) 后，测试只用此前原场及 \(i\)。两项均按 SR5 开窗，右端换 \(Q_i^r,Q_i^4\) 为首项，按号平方余量至多 \(\sum d_i^4\)。左权由 \(U_v h\) 与 \(g_i\) 的内积支配，右权为 \(\langle h,g_i\rangle\)，两个向量的平方和由 SR4 有界。首项误差至多 \(C\sup_K n d_i=O_\infty\)。此处 \(r/m_0=O(\log T/L^{1/12})=o(1)\)，故整段均在 SR5 的长度内。

把 \(n\) 个起点分成长 \(m_0\) 的块，末块不足整块可直接扣 \(m_0/n=o(1)\)。每块再按模 \(r\) 的余数分组。\(Z_{j,r}\) 可由 \(Y_j,\ldots,Y_{j+r-4}\) 确定，故沿每组减去 PI14 的预测后得到依次正交的鞅差。每块按组求二范，再作三角不等式，总误差除 \(n\) 后为
\(O(\sqrt{r/m_0}+\eta+m_0/n)+o(1)\)。因此
\[
 E_P\left|\frac1n\sum_j Z_{j,r}
       -e^{-cd}\frac1n\sum_j Z_{j,4}\right|=o(1).
\]
由 PI1 以及 SR27 证明中四弧权的平均式即得 PI12。远距用 PI3 和 \(E_P[-\log P(J)]/L^2=O(1)\)。PI13 由两支分别应用 PI1、PI3、PI12 并用 \(c d_0\to0\) 得到，仍可用完整片。此结论没有把空号支上的自信息替换为逐样本常数。

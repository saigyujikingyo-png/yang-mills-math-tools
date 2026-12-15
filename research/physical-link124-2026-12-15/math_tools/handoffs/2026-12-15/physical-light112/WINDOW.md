# 固定质量窗在每一个宽于平方根的纵区间内都可读

本页仍固定 \(G,x,Y,Z\)，采用 [L6](MEASURE.md)、[全旁观行 LA1–LA5](../physical-lightaudit112/README.md) 和 [两纵长 RA1](../physical-rateaudit112/README.md) 的条件。设
\[
 u_m=2\pi m/S,\quad v_i(z)=\frac S{2z}(E_i(z)-2\pi m_i/z),\quad
 J\to\infty,\quad J=o(\sqrt S),\quad p_S\to p>0.
\]
\(J\) 在本页为区间的缩短倍数。对每一根短区间的质量读数，旁观整数的两分量固定不动。结论为
\[
 \boxed{\quad
 \frac J{S^2}\sum_{m_i>0,\ h_i=h}
        \delta_{(J(u_{m_i}-p_S),\,a_i(x))}
       \ \rightharpoonup\ 2p\,dz\,d\omega_h(a),\qquad
                    a_i(x)=E_i(x)^2-P_i(x)^2 .
 \quad}                                                            \tag{L19}
\]
在伸长到 \(X=\sqrt S\) 后另可允许 \(J=O(\sqrt S)\)，见末节。弱极限对紧支撑测试成立，且 \(h=0\) 时包含全部正分母。对任意固定 \(B>0\)，同区间 \(|J(u_m-p_S)|\le1\) 内还有
\[
 \frac J{S}\sum_m\sum_h\left|
   S^{-1}\sum_{i:(m,h)}e^{-Bv_i(x)}
                 -4\pi u_m\int e^{-Ba/(4u_m)}d\Omega_{h,m}(a)
                     \right|\longrightarrow0 .                    \tag{L20}
\]
其中 \(\Omega\) 按 (LA4)。不假设无严格初值。它在原主线的作用是给出质量测度非空的下端。

## 1　同面积读数的复差值估计

只用无旁观平移的普通值，先不指定 \(h\)。记 \(G(W;t)=G(W;t,Y,Z)\)，\(0<t\le X\)，\(\sigma=\Re W>0\)。当 \(t,\sigma,\sigma t/X\) 均有固定正下端时，有
\[
 |G(W;t)-G(Wt/X;X)|
    \ \lesssim\ \frac{|W|^2}{t^2}
             +\frac{|W|X^4}{\sigma^3 t^2}.                        \tag{L21}
\]
当上述正下端降为 \(0<c\le1\) 时，常数至多乘 \(C c^{-C}\)。事实上将所有长度乘二进数至短边至少为一，按 [#108 二进层移](../../2026-12-14/physical-cusp108/README.md) 只改变聚点和一个共同常数。新旁观边至多 \(O(c^{-1})\)，[RA4](../physical-rateaudit112/README.md) 所用的伸缩、普通三角比较和逐轴二次上端均只损失固定幂。

证明以 [#108 实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md) 为起点。记 \(D(W)\) 为左侧未取模的差除以 \(W\)，则
\[
 D(W)=\lambda(W-X)+\int_0^\infty(e^{-Xv}-e^{-Wv})N(v)\,dv,
              \qquad\lambda\ge0,\quad N\ge0 .
\]
原实轴两边在 \(\Re W>0\) 全纯。积分在零端用 \(\int_0^1 v N(v)\,dv<\infty\)，无穷端由任意更小实时间与 \(X\) 的实差支付。对 \(y>0\)，只要 \(y,yt/X\) 仍有相应正下端，用 RA4 分别扣除面积 \(yt\) 的同一方形得
\[
   |D(y)|\lesssim y/t^2+X^4/(y^3t^2).
\]
两份实项同号。由 \(y=2X\) 得
\[
 \lambda+\int_0^{1/X} v N(v)\,dv\lesssim t^{-2}.
\]
若 \(\sigma\le 2X\)，则在 \(v\ge1/X\) 上，用 \(e^{-Xv}+e^{-\sigma v}\le C(e^{-\sigma v/4}-e^{-Xv})\)，费用至多 \(C|D(\sigma/4)|\)。在 \(v<1/X\) 先作实差 \(D(\sigma)\)，再用 \(e^{-\sigma v}|1-e^{-i(\Im W)v}|\le |W|v\)。若 \(\sigma>2X\)，则在 \(v\ge1/X\) 直接用 \(C(e^{-Xv}-e^{-2Xv})\)，其余也用 \(|W|v\) 的界。乘回 \(|W|\) 得 (L21)。该证明利用每条弦的正号，避免把两份未相消的零原子分别上控。

## 2　把起点改为 \(\sqrt S\)

设 \(X=\sqrt S\)。先在 \(X\) 做两参数反演，随后由 RA1 估计与原 \(x\) 的差。令 \(p_i'=2\pi m_i/X\)，此处纵整数暂遍历正、零、负。假设 \(A=1\)，取 \(r=2/S+\rho e^{i\phi}\)，其中 \(y\in\mathbb R,\ L=\sqrt{1+y^2},\ \phi=\arctan y,\ \rho>0\)。考虑
\[
 \mathcal J(y,r)=
  S^{-2}\Big[
 G^{\theta}(\tau;X)-G(\tau X/Z_0;Z_0)\Big],\qquad Z_0=S^{1/3},\qquad
  \tau=\frac{Sr}{2X},\quad X\theta=-i\big(\tau-(1-iy)X/S\big).
                                                                    \tag{L22}
\]
只有纵向缝。第二项不带纵角，反演时单独处理。第一项的正纵整数读数是
\(e^{-(1-iy)u_m-r v_i(X)}\)。
两项同在绝对收敛域，\(\Re\tau>|\Re(\tau-(1-iy)X/S)|\)。定义
\[
  t^2=(1-iy)(r-(1-iy)/S)=L(\rho+L/S),\quad
  s^2=1+\rho S/L,\quad
  \zeta=s e^{i\phi},\quad
  \gamma=(\zeta+\zeta^{-1})/2,\quad \ell=(\zeta-\zeta^{-1})/2.
\]
即 \(t\gamma=\tau,\ t\ell=\tau-(1-iy)X/S\)。按 [N8](../physical-thin111/ROTATION.md) 在零有理中心的旋转和半平面延拓，原第一项等于
\(G^{-i\ell X/t}(W;t)\)，\(W=\gamma X\)。于是只需上控
\[
 [G^{-i\ell X/t}(W;t)-G(W;t)]+[G(W;t)-G(Wt/Z_0;Z_0)] .
\]
需保留末项的面积 \(Wt=\tau X\)。第一括号按正谱，第二括号按 (L21)。

取 \(1\le L\le C\sqrt S,\ S^{-1/10}\le\rho\le S^{1/10}\)，常数允许乘 \(P(\rho)=C(1+\rho+\rho^{-1})^C\)。在此段对充分大的 \(S\) 有 \(t\le Z_0\le X\)，
\[
 t\asymp\sqrt{\rho L},\quad s\asymp\sqrt{\rho S/L},\quad
 |W|\lesssim\sqrt\rho S/\sqrt L,\quad
 \sigma=\Re W=\gamma_s U,\quad U=X/L,\quad
 \sigma\asymp\sqrt\rho S/L^{3/2},
\]
其中 \(\gamma_s=(s+s^{-1})/2\)，\(\sigma t/X\gtrsim \rho,\ U\gtrsim1\)。
(L21) 以 \(Z_0\) 代那里的 \(X\)，除以 \(S^2\) 给 \(P(\rho)[L^{-2}+L^3/S^{8/3}]\)。若一开始就减 \(G(\tau;X)\)，第二项会放大为 \(L^3/S^2\)。

第一括号由正纵热权 \(B_s(U,t)\) 的常数倍上控，因 \(\Re\ell=(s-s^{-1})/(2L)\)。若 \(U\ge t\)，按 (K7) 同缩时间和空间到纵长一，得 \(O(P(\rho)s^2)\)。当 \(t<1\) 时直接用 [A6](../physical-coneaudit110/SHELL.md) 降时间到 \(t\) 或同时用二进层移回到单位尺度，所需费用为 \(P(\rho)\)。若 \(t>U\)，则
\[
                 B_s(U,t)\lesssim s^2(1+t^2/U^2).                \tag{L23}
\]
这是先同缩到时间为一个固定正常数，纵长 \(z\asymp t/U\ge1\)。在 \(z\ge2\) 上以时间一、纵长 \(z\) 用 (K58)，两普通项时间纵长的面积均为 \(\gamma_s z\)。由 RA4，减去共同方形后差为 \(O(s^2z^2)\)，两份非零纵频修正也至多此量。逆向 \(B_s(z,1)\) 按时间单调及 (K60) 为 \(O(s^2)\)。在 \(z\) 的其余紧段用 (K60) 即可。缩放到实时间一若 \(U<1\)，可改取比 \(U\) 小的固定正常数，全部常数允许依赖固定 \(C\)。因此
\[
 \boxed{\quad|\mathcal J(y,r)|
 \le P(\rho)\,[L^{-2}+L^3/S^{8/3}+1/(SL)+L^2/S^2].\quad}             \tag{L24}
\]

## 3　反演前先移对数核

取 \(b>0,\ n\ge1\) 均固定，核 \(k_n(q)=\sqrt{n/\pi}e^{-n q^2}\)。定义
\[
   G_{S,b}(y)=\int_\mathbb R k_n(q)\mathcal J(y,2/S+b e^q)\,dq .
\]
按 [N44](../physical-thin111/ENDPOINT.md) 移至 \(q+i\phi\)，核的模至多 \(e^{n\pi^2/4}k_n(q)\)。逐点在有限 \(S,y\) 上作，移路内 \(\Re r\ge2/S\)，纵向实际虚移模在锥内，离边界至少 \(1/\sqrt S\)。第一项非零动量部分可用普通热和在时间 \(1/\sqrt S\) 的多项式上端。零频共同减法以及第二项按普通迹在实部处的二阶导数模上端，沿竖线积分两次即可。所用实时间的倒数和空间长度均有 \(S\) 的多项式上端，正向时间增长至多付二次，故两竖端消失，且 \(\rho=b e^q\) 在 §2 截断段外的总费用小于 \(O_{a,n,b}(S^{-a})\) 对每个固定 \(a\) 成立。由 (L24) 得每个固定 \(K<\infty\)
\[
   \lim_{D\to\infty}\limsup_{S\to\infty}
        \int_{D<|y|\le K\sqrt S}|G_{S,b}(y)|\,dy=0.                 \tag{L25}
\]
确实后三项的全段费用依次为 \(O(S^{-2/3}), O(\log S/S), O(S^{-1/2})\)。核权上的任意固定幂均可积。

回到实 \(r\)，在 \(y\) 的固定紧段上，(L6) 和 [LA5](../physical-lightaudit112/README.md) 给
\[
 G_{S,b}(y)\ \longrightarrow\
 \int_0^\infty e^{-(1-iy)u} 2u
          \int d\omega(a)\int k_n(q)e^{-b e^q a/(4u)}\,dq\,du .
                                                                    \tag{L26}
\]
这里须解释两处角独立项。固定 \(\rho>0\) 时 \(\tau\asymp_\rho\sqrt S\)，原时间的逆向与普通非零纵频部分由 [RA4](../physical-rateaudit112/README.md) 为 \(O_\rho(1)\)。两份普通值之差按同面积比较为 \(O_\rho(1+S^{2/3})\)，除以 \(S^2\) 即消失。对所有 \(\rho\ge1/S^{1/10}\)，上述上端另乘 \(P(\rho)\) 仍成立，由 §1 所述下端放宽和时间非增性即可。正纵部分按弦比较到纵长 \(S\)，指数至少 \(\min(1,\rho/2)E_i(S)\)，用 K42 及普通三角比较在此时间上给 \(S^2P(\rho)\) 上端。故在固定紧段可用对数高斯作支配。在含频率的反演中，这些非正纵向项可直接按全段长度乘上述实参数上端，总费仍为 \(o(1)\)。

给定 Schwartz 测试 \(\psi\)，其变换
\(\widehat\psi(y)=\int e^{-iy z}\psi(z)\,dz\) 有紧支撑。令
\(w_{S,b}(v)=\int k_n(q)e^{-(2/S+b e^q)v}\,dq\)。
对 \(1\ll J\le C_*\sqrt S\)，由 Fourier 反演，
\[
 \begin{split}
 \frac J{S^2}\sum_{m_i>0}
    e^{-u_i}w_{S,b}(v_i(X))\psi(J(u_i-p_S))
 &=\frac1{2\pi}\int\widehat\psi(y/J)e^{-iyp_S}G_{S,b}(y)\,dy+o(1)\\
 &\longrightarrow
 2p e^{-p}\int\psi(z)\,dz\int d\omega(a)\int k_n(q)e^{-b e^q a/(4p)}\,dq .
 \end{split}                                                       \tag{L27}
\]
最后用 (L25)、紧段支配和 (L26) 反演，(L26) 右侧在 \(u=p\) 连续，因 \(\omega\) 的指数可积性。可积的 Fourier 上端也可按 (L24) 取极限直接得到。

## 4　从全体的有号平均恢复每个旁观行

在 \(X=\sqrt S\) 上，纵向实正 \(u_m\) 和任意 \(a>0\)，有
\[
  \frac1S\sum_{i:(m,h)} e^{-u_m-a v_i(X)}
           \le C P(a)e^{-u_m/2-c\min(1,a)|k_h|},\qquad
                    P(a)=C(1+a+a^{-1})^C .                        \tag{L28}
\]
给出一个不要求使用长轴收敛速度的证明。把每一项配到纵长 \(S\)，
\(v_i(S)=(E_i(S)-u_m)/2\le v_i(X)\)。
留出 \(u_m/2\) 和 \(c\min(1,a)E_i(S)\)，其余再上控为时间 \(c\min(1,a)\) 上普通热权，用 (N31) 即得。指数给可求和的旁观尾，可再乘任何固定幂后用 \(P(a)\) 支付。同样的界对 \(x\le X\) 成立。对预测测度 \(\Omega_{h,m}\)，由 (LA4) 有非负共同上端
\(\Omega_{h,m}\le\sum_{r\mid h}r^{-3}S_r\omega^{\rm prim}_{h/r}\)。
对全部 \(h\) 相加后在 \([0,R]\) 上至多为 \(\zeta(3)\omega([0,R])\)，这里使用 \(\omega_g^{\rm prim}\le\omega_g\)。由 (L7) 在 \(t=(1+R)^{-1/2}\) 取 \(u\asymp1/t\) 和 \(d(t)=O(t^{-6})\) 得到 \(O((1+R)^2)\)，支撑还给 \(a\ge|k_h|^2\)。所以预测式也有短时间多项式上端。

(L28) 使 (L27) 对任意固定实紧支撑连续 \(\psi\) 成立。具体可先用有紧支撑变换的 Schwartz 核作近似恒等卷积，单位 \(z\) 段至多含 \(C(S/J+1)\) 个纵整数，故原式左侧的正权在每个单位段上有统一上端，足够支付卷积尾。用实数 \(n\to\infty\) 中的整数列使 \(k_n\) 逼近单位点，(L28) 在半参数 \(a\) 上控制导数和尾，去掉 \(2/S\) 也只付 \(O(1/S)\)。还可取 \(\psi=\mathbf1_{[-1,1]}\)，因端点没有极限质量。于是 (L27) 在左边只取该区间和 \(e^{-Bv_i(X)}\) 时仍成立，右边相应只余 \(e^{-Ba/(4p)}\)。

同区间内，(L12) 第一式的伸长证明对 \(X=\sqrt S\) 也适用，先用 \(S/b'\ge X\) 后送 \(b'\to\infty\)，且由 (LA1) 也对 \(h=0\) 适用。故真实单点热和超出 \(L_m(B)\) 的正偏差在整个区间按 \(J/S\) 归一后趋零。先取有限个 \(h\)，再由 (L28) 去旁观尾即可。另一方面 (LA4) 的每个 \(r\mid m\) 在该区间仍有 \(1/r\) 的相对密度，窗长 \(S/J\to\infty\)。上述共同上端允许截去分母及质量的尾。故预测式的有号平均恰与 (L27) 的结果相同。两者的总绝对差趋零，即在 \(X\) 处证明了 (L20)。在 (L20) 取任意固定的中心偏移和固定倍率的区间，或在该区间中另乘一个有界连续函数，也有同样的绝对误差结论。

## 5　返回固定纵长

由 [RA1](../physical-rateaudit112/README.md)，\(x\le X=\sqrt S\) 时两端热和按 \(J/S^2\) 归一，取差的总绝对值至多
\[
                         C J(S^{-1/2}x^{-5/2}+S^{-1}).              \tag{L29}
\]
故对固定 \(x\) 和 \(J=o(\sqrt S)\) 得 (L20)。若 \(x=x_S\to\infty,\ x\le\sqrt S\)，则可取 \(J=O(\sqrt S)\)。由各行的有号平均也可直接恢复 (L19)。先在 \(v\) 上乘一个固定正热权，针对 \(e^{-v}\) 用多项式逼近，半时间界处理尾，取掉权后在紧段上用 \(a=4u v+4(x/S)^2v^2\) 即得。可对任意左端和右端均为连续点的质量窗作同样的逐行绝对平均比较，方法同 (L13)。\(\omega_h\) 的原子点仍须保留开闭端点差。

本页最后一步尚不能对固定 \(x\) 直接取 \(J\) 与 \(\sqrt S\) 同阶。(L29) 在该档只是常数。该问题不同于贴一条精确纵整数，后者需处理 \(J\) 与 \(S\) 同阶。

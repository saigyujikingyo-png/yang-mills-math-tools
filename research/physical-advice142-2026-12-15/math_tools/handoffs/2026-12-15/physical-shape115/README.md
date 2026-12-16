# 第 115 轮　用有理谱窗传回长轴估计

沿用 [#108 (1)、(2)、(7)、(10)、(13)](../../2026-12-14/physical-cusp108/README.md)、[实倍率 (67)–(68)](../../2026-12-14/physical-cusp108/REAL.md)、[#110 K7、K42、K49](../physical-cone110/README.md)、[#114 C34–C35](../physical-cusp114/README.md) 和 [X1–X6](../physical-extend114/README.md) 的同一张带标记剩余表 \(G\)。原群、原历史、全部 Gauss 谱、正整数重数、联合平移和共同四体积减法均保留。先固定有限物理前缀按原次序加细、扩盒，再在 \(u_n=2^n u_0,\ X_nJ_n=O(1),\ b_n\to0\) 下取完剩余聚点。本文的 \(T,X,y\) 形状极限均在这以后。第 1 节用实现这张表的列证明**固定端点**的全纯比较，不把随物理层漂移的盒带进极限。不另加无严格初值条件。

## 结论

记 \(M(t;x,y,Z)\) 为全体非零三维标记热和，\(H_\rho(T)=M(\rho T;T,T,Z)\)，并写
\[
 \begin{gathered}
 m_G(Z)=\inf_{x,y>0,\,\mathbf m_i\ne0}E_i(x,y,Z),\qquad
 d_G(t;y,Z)=A_G(t,y,Z)-t^2 B_G(y,Z),\\
 b_Z(t)=B_G(t,Z)-t^2 C_G(Z),\qquad L_G(T,Z)=T^4 b_Z(T).
 \end{gathered}
\]
\(b_Z\) 与原物理层首指数 \(b_n\) 分开。用 [S15](../physical-scale113/README.md) 的正测度 \(\nu_Z\)，空支撑下确界记为 \(+\infty\)。

* **固定一张表和 \(Z>0\)。** 有
\[
 \boxed{\begin{aligned}
 m_G(Z)=0
  &\iff \limsup_{T\to\infty} L_G(T,Z)>0\\
  &\iff \limsup_{a\downarrow0}\nu_Z[0,a]/\sqrt a>0\\
  &\iff \inf\operatorname{supp}\nu_Z=0 .
 \end{aligned}}                                                    \tag{Y1}
\]
特别，若 \(A_G\equiv0\)，则 \(m_G(Z)>0\)。若实际全族的每张表都满足 \(\nu_1[0,a]=o_G(\sqrt a)\)，则由 [X34、§4.2](../physical-extend114/README.md) 和 K7 得到全族 \(E_i(x,y,Z)\ge c/Z\) 的下端，限于非零标记。
* **增长幂与共同有界。** 取固定一张表和 \(Z\)，或取同一运行的任意非空聚点子族及任意 \(1\le Z\le2\) 的配对。两处上确界总取同一组选项。记 \(H(T)=\sup H_{1/2}(T),\ L(T)=\sup L_G(T,Z)\)。则
\[
 \boxed{\begin{gathered}
 \limsup_{T\to\infty}\frac{\log(1+H(T))}{\log T}
   =\limsup_{T\to\infty}\frac{\log(1+L(T))}{\log T},\\
 \sup_{T\ge1}H(T)<\infty\quad\Longleftrightarrow\quad
 \sup_{T\ge1}L(T)<\infty .
 \end{gathered}}                                                    \tag{Y2}
\]
后一条件等价于全族一致的 \(\nu_Z[0,a]=O(\sqrt a)\) 于小 \(a>0\)。由 X3，\(H_{1/2}\) 可以换成任一固定 \(0<\rho<1\)。
* **两次平均的加强。** X8 第一次取共同尺度幂 \(p\ge0\)，只要保有归一的非零标记热和及下文的紧盒条件，第二次的长轴幂必为 \(\ell=2\)。对 \(p>0\) 或 \(p=0\) 且热和无界的情形均适用。关键是第 1–2 节把 (67) 中的**正能弦**与二阶零点原子分开。正能弦在一根长轴上至多给一次增长。原先 X14、X17 只迫使 \(1+2p\le\ell\le2\)。

* **低能计数与二次幂的形变。** Y27 给正紧空间盒中每个二倍低能窗的统一有限计数，包含全零标记上的正根。Y32 用两个独立形变方向加强 V1，Y34 将其上端推到漂移整数。Y37 证明若方盒热和共同有界，则所有 \(m_G(Z)=0\) 的配对都须满足 \(\nu_Z[0,a]\asymp\sqrt a\)。

本文没有在 \(A_G\ne0\) 时排除 \(0<p<1/2,\ \ell=2\)，没有证明真实运行中的共同有界或硬隙。Y1–Y2 把这些问题归到双长轴质量平方测度。Y27–Y31 仍允许零点积聚，也不证明指定相的正质量间隙。

## 1　低能端随空间长度的比较

### 1.1　有理窗的陈述

固定另两根空间长度，暂不写出。令 \(x>0\) 为变化的空间边，\(E_i(x)>0\) 为 [#108 (7)](../../2026-12-14/physical-cusp108/README.md) 的**全部正能量**。对 \(r>1\)，用 (67) 的共同配对，弦为
\[
 (E_i(rx)/r,E_i(x)),\qquad
 N_{r,x}(v)=\sum_i{\bf1}_{E_i(rx)/r<v<E_i(x)} .
\]
这允许任意多根趋零。固定 \(m=8\) 和足够大的整数 \(K\)，置
\[
 F(w)=\int_0^w z^{m-1}(1+z)^{-m-K}\,dz,\quad
 F_\infty=\int_0^\infty z^{m-1}(1+z)^{-m-K}\,dz .
\]
这是仅在 \(-1\) 有极点的有理函数。把 \(z^{m-1}\) 按 \(1+z\) 展开即见。对 \(a>0\) 取
\[
 \begin{split}
 P_a(x;r)
 &=\sum_i\left[F\left(\frac{E_i(x)}{ax}\right)
       - F\left(\frac{E_i(rx)}{arx}\right)\right]\\
 &=\int_0^\infty (ax)^{-1}F'(v/(ax))\, N_{r,x}(v)\,dv .
 \end{split}
\]
有只依赖 \(K\) 的有限 \(C_K,\alpha_K>0\)，使
\[
 \boxed{\qquad 0\le P_a(x;r)\le
 C_K(X/x)^{\alpha_K} P_a(X;r) \qquad(X\ge x>0).\qquad}           \tag{Y3}
\]
该定理同时比较所有能量，不假设某条全纯单值能量分支存在。\(F\) 在原点消去至八阶。特别不能把 Y3 直接应用于 (67) 的末斜率。以下详细说明为什么零点附近无限秩和谱根碰撞不妨碍此式。

### 1.2　固定步长的复根和一致计数

以 \(G_n=Z_n-h_n\) 表示原列。时间步长 \(0<\eta\le1\)，先固定。记 \(z\) 为复化的 \(x\)。在每个固定 \(\Re z>0\) 内紧集 \(J\)，对所有足够大的 \(n\) 及整数 \(j\ge1\) 有
\[
            |G_n(j\eta;z)|\le C_J\eta^{-B} D_J^j .               \tag{Y4}
\]
可取一个绝对整数 \(B\)，下文只要求 \(K>2B+10\)。门槛 \(n_0\) 可依赖 \(J,\eta\) 和两旁观长度。以下每次使用 (Y4) 都先固定这些量。

具体地，在实紧 \(x\) 段上 \(G(\lambda\eta;x)\) 对有限个固定 \(\lambda>0\) 有 \(O_J(\eta^{-B})\) 的上端。由 #108 §2 的逐轴二次上端把 \(\eta\) 二进移到紧段，另三根边至多各付 \(C_J\eta^{-2}\)，层移常数为 \(O(1+|\log\eta|)\)。例如 \(B=10\) 足够。在实紧段稍外侧固定实点取限并用凸性，\(G_n\) 在这些时间的同类上端对大 \(n\) 也成立。实时间 \(\eta\) 上的一、二阶导数分别再付 \(C/\eta,C/\eta^2\)。一阶用割线，二阶用中心差和 \(2(\cosh u-1)\ge u^2\)。向 \(j\eta\) 积分时，首指数上界趋零，故二阶导数至多放大 \(e^{j\eta}\)。先得到实 \(x\) 上的 Y4。再用换轴，固定实时间 \(j\eta\)，沿 \(z\) 的复二阶导数由实部处的实二阶导数控制，后者用稍宽实紧段的中心差。沿竖线积分两次即得 Y4。

在 \(\Re z>\tau>0\) 上，按 [#85 R1–R4](../../2026-12-12/physical-thermal85/ROOTS.md) 对 \(Z_n(j\eta;z)\) 作行列式。用 \(\lambda\) 表示对应**未作线性修正**的非零倒根。若 R1 的两轴无限密度项为 \(c_n\)，先乘 \(e^{-j\eta c_n z}\) 用 R4，再把根乘回 \(e^{\eta c_n z}\)。这里 \(0\le c_n\le a_n(x_0)/x_0\to0\)，可固定任意 \(x_0>0\)。修正后的首指数上端可取 \(M_n\to0\)，由 \(a_n(\tau)\to0\) 和 R1 的减性。于是
\[
 \left|e^{-\eta(M_n+c_nz)}\lambda\right|\le1,\qquad
 \left|\arg(1-e^{-\eta(M_n+c_n z)}\lambda)\right|
                     \le |\arg(z-\tau)| .                       \tag{Y5}
\]
需要时稍增 \(M_n\) 使括号不为零。因而在任一紧集内，先 \(n\to\infty\) 再 \(\tau\downarrow0\)，任意收敛的 \(z,\lambda\) 的极限满足 \(|\lambda|\le1\)，且在 \(\lambda\ne1\) 时 \(|\arg(1-\lambda)|\le|\arg z|\)。行列式的倒根只由原幂和确定，对不同的 \(\tau\) 相容。

尚需对 \(\lambda\) 同时在零与一两端作一致计数。取 \(J\) 为
\(\{z:|\arg z|\le\pi/100,\ |z|>0\}\) 内任一紧集。对大 \(n\) 有
\[
 \#\{\lambda:|\lambda(1-\lambda)|\ge u\}
       \le C_J\eta^{-2B} u^{-4},\qquad
 \sum_\lambda |\lambda(1-\lambda)|^6\le C_J\eta^{-2B}.            \tag{Y6}
\]
这里 \(\lambda\) 在每个复 \(z\) 处按重数计，常数与 \(n,\eta\) 无关。

为证 Y6，以 \(\lambda^2(1-\lambda)^2\) 作新倒根。相应行列式 \(D_*(w,z)=\sum d_j(z)w^j\) 在 \(w\) 上整。事实上把 \(1-ws^2(1-s)^2\) 分成四个常数项为一的一次因子，把各系数送入原行列式后相乘，根与重数恰合。乘积对各次因子的置换不变，或在实 \(z\) 用幂和再作全纯唯一延拓。第 \(k\) 次幂和是
\[
       \sum_{j=0}^{2k}(-1)^j {2k\choose j}G_n((2k+j)\eta;z),
\]
其中 \(h_n\) 恰消掉。由 Y4 其模至多 \(C_J \eta^{-B}D_1^k\)。在半径 \(c_J\eta^B\) 上估指数生成式并用 Cauchy 界得 \(|d_j|\le(C'_J\eta^{-B})^j\)，实轴上新倒根非负，多得因子 \(1/j!\)。按 R3 的半矩形调和测度，在所述窄扇形中可统一保留 \((j!)^{-1/2}\)。例如实部为 \(s\) 的点取底边 \([s/2,3s/2]\)、高 \(s\) 的矩形，R3 的正弦屏障在该点至少为
\(\sinh(\pi(1-\tan(\pi/100)))/\sinh\pi>1/2\)。矩形均落在加宽后的同一内紧集。故
\(\log\max_{|w|\le R}|D_*|\le C(1+R^2\eta^{-2B})\)，这由 Cauchy–Schwarz 对系数和直接得到。以 \(2/u^2\) 为半径用 Jensen 公式，计入 \(1/u^2\) 内全部零点。由 Y5 的紧集界，\(|\lambda|\le2\) 对大 \(n\) 成立，吸收常数并按 \(u\) 分段即得 Y6。

### 1.3　消去高能端而不改变低能端的虚部

取 \(\theta=\pi/[16(m+K)]\)。若 \(0\le\arg z\le\theta,\ |\arg(1-\lambda)|\le\arg z\)，则
\[
             \Im F\left(\frac{1-\lambda}{\eta a z}\right)\le0 .
\]
因为自变量的辐角在 \([-2\theta,0]\)，从其实部沿竖线积分时 \(F'\) 的辐角绝对值小于 \(\pi/2\)。自变量为零时直接成立。

令 \(Q(\lambda,z)\) 是
\[
      \frac{F((1-\lambda)/(\eta a z))-F_\infty}{(1-\lambda)^m}
\]
在 \(\lambda=0\) 的 \(m-1\) 次 Taylor 多项式，置
\[
 U(\lambda,z)=F((1-\lambda)/(\eta a z))-F_\infty
                                    -(1-\lambda)^m Q(\lambda,z).
\]
对固定 \(a,J\) 和充分小的 \(\eta\)，由 \(F(w)-F_\infty=O(|w|^{-K})\) 在 \(|\lambda|\le3/4\) 估计，得到
\[
 \begin{array}{ll}
 Q\text{ 的各系数}=O_{J,a}(\eta^K),&
 |U|\le C_{J,a}\eta^K|\lambda|^m\quad (|\lambda|\le1/2),\\
 U=-F_\infty+O_{J,a,\eta}(|1-\lambda|^m)&(\lambda\to1).
 \end{array}                                                       \tag{Y7}
\]
对每个大 \(n\)，令 \(V_{n,\eta}(z)=\sum_\lambda U(\lambda,z)\)。在固定窄扇形紧集的内邻域它全纯且在实轴上实。唯一可能的极点要求 \(\lambda=1+\eta a z\)，与大 \(n\) 时的 Y5 不容。远离零的根群可用轮廓积分连同重数一起相加。小根尾用 Y6–Y7 按模分段，局部一致趋零。此处 \(n\) 固定时 \(\lambda=1\) 附近只有有限多根，其常数和可很大。

在上半扇形 \(0\le\arg z\le\theta\) 的任一紧段有
\[
 \limsup_{n\to\infty}\sup_z \Im V_{n,\eta}(z)
                              \le C_{J,a}\eta^{K-2B}.              \tag{Y8}
\]
确实 \(|\lambda|\le1/2\) 用 Y7 第一行及 Y6。其余根上修正多项式的总费用仍至多 \(C_{J,a}\eta^{K-2B}\)，因为 \(|\lambda|>1/2\) 且 \(m=8\)。对于未修正的虚部，先限于 \(|1-\lambda|\ge\epsilon\)。根数一致有界，Y5 的紧集极限和本节首式使正部总和的上极限为零。剩余根对虚部的总贡献绝对值至多
\(C_{J,a,\eta}\epsilon^{m-6}\eta^{-2B}\)。先固定 \(\eta\) 再送 \(\epsilon\downarrow0\)。这里没有用 \(h_nM_n^m\to0\) 一类额外条件。

### 1.4　实轴导数的两端比较

记 \(u=-\Im V_{n,\eta}\)，它关于实轴奇对称。在以实点 \(s>0\) 为中心、半径 \(R=s\sin(\theta)/2\) 的圆盘上用 Poisson 公式。对 \(|h|\le1/2\)，
\[
 \partial_{\Im z}u(s+hR)=
 \frac{2}{\pi R}\int_0^\pi
 \frac{(1-h^2)\sin\phi}{(1-2h\cos\phi+h^2)^2}
                      u(s+R e^{i\phi})\,d\phi .
\]
除 \(\sin\phi\) 外的核在两正常数之间。在所用圆盘并的固定上半紧段上，由 Y8 令 \(u\ge-\delta_{n,\eta}\)，其中
\(\limsup_n\delta_{n,\eta}\le C_{J,a}\eta^{K-2B}\)，可取非负。由 \(\partial_{\Im z} u=-\partial_{\Re z}\Re V_{n,\eta}\)，若 \(|s'-s|\le R/2\)，则
\[
 -sV'_{n,\eta}(s)\le C\,[-s'V'_{n,\eta}(s')]+C_K\delta_{n,\eta}.
\]
沿实轴从 \(w\) 到 \(wX/x\) 连接 \(O_K(1+\log(X/x))\) 步，然后在 \(x\le w\le rx\) 按 \(dw/w\) 积分。全部端点、倍率、\(a\) 固定。得
\[
 V_{n,\eta}(x)-V_{n,\eta}(rx)
 \le C_K(X/x)^{\alpha_K}
       [V_{n,\eta}(X)-V_{n,\eta}(rX)]
                 +C_{K,X/x,r}\delta_{n,\eta}.                    \tag{Y9}
\]

先固定 \(\eta\) 送 \(n\to\infty\)。记 \(E=w_{ni}-a_n\)，在固定合格的低窗 \(E<e_0\) 上把 \(U(e^{-\eta E},x)\) 加回 \(F_\infty\)，另按 [#108 (68)](../../2026-12-14/physical-cusp108/REAL.md) 记下该窗的相对计数。两端差中的 \(h_n\) 消失。小能量的余项为 \(O_{\eta,a,x}(|E|^m)\)，靠零尾由固定实时间的二阶和支付，负能量部分也如此。大能量尾按 Y7 和固定短时二阶和支付。离零的有界窗按带重数的谱收敛。故只剩正极限谱及低窗计数常数。

再送 \(\eta\downarrow0\)。\(U(e^{-\eta E},x)\to F(E/(ax))-F_\infty\)。在 \(E\le1\) 附近加回常数后的绝对值一致为 \(O_{a,x}(E^m)\)。对 \(E\ge1\)，在 \(\eta E\le\log2\) 用 \(1-e^{-\eta E}\gtrsim\eta E\) 及 Y7，在另一段用 \(\eta^K e^{-m\eta E}\)，都有 \(O_{a,x}(E^{-K})\) 上端。正谱的 \([1,R]\) 计数至多 \(C_x R^B\)，由 #108 的实三点二阶差在时间 \(1/R\) 上分二进段即可。因此该极限可逐项作。相对计数常数恰好补回两端低窗指示函数之差，用 [ZA3–ZA4](../physical-zeroaudit113/README.md) 对总行的编号或 (67) 的覆盖计数即得 \(P_a(x;r)\)。不能对每个端点直接求和无穷多个 \(F_\infty\)。在 Y9 作以上两次极限就证明了 Y3。

## 2　同面积差中的正能弦在零点消失到任意幂

### 2.1　共同尺度的平均

以下 \(1\le Z\le2\)。一张表的其他固定 \(Z\) 可先作固定二进层移。取 \(p\) 为 Y2 左边的上增长幂，\(0\le p<1/2\) 由 X6。略去 \((G,Z)\) 标记，写 \(h(T)=H_{1/2}(T)\)。用 [X8](../physical-extend114/README.md) 的第一次正权
\[
 [f]_j=\frac1{D_j}\int_1^\infty f_{G_j,Z_j}(T)
    T^{-p} e^{-\epsilon_j|\log(T/R_j)|}\,\frac{dT}T,\qquad
 D_j=\int_1^\infty h_{G_j,Z_j}(T) T^{-p}
           e^{-\epsilon_j|\log(T/R_j)|}\,\frac{dT}T .
\]
总在同一张表上比较所有形状。用到
\[
 [h]_j=1,\quad R_j\to\infty,\quad
 \epsilon_j\downarrow0,\quad R_j^{-\epsilon_j}/D_j\to0 .           \tag{Y10}
\]
若 \([|f|]_j\) 有界且固定正紧段的 \(f\) 一致有界，则固定 \(u>0\) 有 \([f(uT)]_j=u^p[f(T)]_j+o(1)\)。换元时权的额外倍率在 \(e^{\pm\epsilon_j|\log u|}\) 内，移动的固定下端由 Y10 支付。正紧段一致有界以下均可由 K7、X3 和紧形状上端取得。

* \(p>0\) 时取 X8 的峰值列。可令 \(D_j\gtrsim R_j^{-\epsilon_j/4}/(1+\log R_j)\) 且 \(R_j^{\epsilon_j/2}/(1+\log R_j)\to\infty\)。所需峰宽由 \(H_{1/4}(T)\lesssim T^2\) 和 K7 的逐轴比较得到。
* \(p=0\) 且 \(H\) 无界时，固定 \(\epsilon_j\downarrow0\)，取近纪录 \(R_j\) 及同一对 \(G_j,Z_j\)，使 \(h(R_j)\ge \frac12\sup_{1\le T\le R_j}H(T)\) 且 \(\epsilon_j h(R_j)\to\infty\)。由 X3，\(H_{1/4}(R_j)\le C h(R_j/4)\le 2C h(R_j)\)。截到 \(R_j E_i\le C'\) 即留一半，K7 在固定相对宽度保住正比例。故 \(D_j\gtrsim h(R_j)\)，特别 \([1]_j\to0\)。
* 一张固定表上 \(p=0,\ m_G(Z)=0\) 时，X4 给 \(h(T)\ge c>0\)，故 \(D_j\ge c/\epsilon_j\)。任取 \(\epsilon_j\downarrow0,\ R_j\to\infty\) 即可，\([1]_j\) 一致有界。

还须处理变短的热时间。对 \(0<u\le1\) 一致有
\[
                    [h(uT)]_j\le C u^{-B_1} .                    \tag{Y11}
\]
在 \(uT\ge1\) 的部分，换元代价至多 \(u^{p-\epsilon_j}\)。在 \(1\le T<1/u\) 的部分，用 \(h(uT)\le C(uT)^{-B_0}\)。后一界由 #108 的三点估计和二进层移将三根短边移至紧段，只余 \(Z/(uT)\) 的二次费用。权在这段至多 \(R_j^{-\epsilon_j}T^{\epsilon_j}\)。取例如 \(B_1=12\) 足够，忽略有限个初段。这里用的是热和的多项式上端，未对只在固定形状收敛的谱在增长形状作代换。

### 2.2　弦的两个实轴估计

固定 \(y>0\) 和 \(x_0>0\)，考虑 \(x\ge x_0\)。所有尺度先在实表中同乘 \(T\)，第四根 \(Z\) 固定。写 \(s\) 为换轴前的时间，以下
\[
 \begin{aligned}
 D_{r,T}(s,x;y)
   &=\frac{G(Ts;Tx,Ty,Z)-G(Ts/r;rTx,Ty,Z)}s,\\
 a_T(x,y)&=T^2 d_G(Tx;Ty,Z),\\
 N_{r,T,x}(v)&=\sum_i
  {\bf1}_{T E_i(rTx,Ty,Z)/r<v<T E_i(Tx,Ty,Z)} .
 \end{aligned}
\]
按 (67)，
\[
 D_{r,T}(s,x;y)=
 [a_T(x,y)-r^{-2}a_T(rx,y)](s-rx)
       +\int_0^\infty(e^{-rx v}-e^{-s v}) N_{r,T,x}(v)\,dv .       \tag{Y12}
\]
\(T^2 B_G(Ty,Z)\) 相关项在方括号中抵消。方括号非负，弦积分与 \(s-rx\) 同号。下文只用 \(r=2\)，固定 \(r>1\) 同理。为简洁写 \(N_x=N_{r,T,x}\)。取 \(0<s<rx\)，有
\[
 s\int_0^\infty (e^{-sv}-e^{-rxv})N_x(v)\,dv
 \le\mathcal D(Ts/r,rTx;Ty,Z)
 \le 2 M(Ts/r;rTx,Ty,Z).                                         \tag{Y13}
\]
第一步用普通同面积方形值最小，第二步用 C17。

有常数 \(c,c_0>0\)，依赖固定的 \(x_0,y,r\) 和运行，使
\[
 \begin{split}
 \left[\int_0^{c_0} v N_x(v)\,dv\right]_j
                         &\lesssim e^{-c x},\\
 \left[\int_{c_0}^\infty v^{-K-1} N_x(v)\,dv\right]_j
                         &\lesssim_K (1+x)^2 .                    \tag{Y14}
 \end{split}
\]
在 Y13 取 \(s=rx/2\)。此时非零标记的缩放能量 \(TE_i\ge c_*/\max(y,2)\)，由 C35 且 \(T\ge1\)。留下固定小热时间 \(\sigma\le\min(x_0/4,y,1)\) 用 X3 和 Y11，右边平均至多 \(C(1+x)^2 e^{-c' x}\)。在 \(v\le c_0\)，左侧核至少为 \(s^2 v e^{-rx c_0}\)，小取 \(c_0\) 即得第一式。第二式取 \(s\) 在足够短的固定正段及其全部二进短缩上，使 \(s\le rx_0/2,\ s/r\le y,\ s/r\le1\)。当 \(v\ge c_0\)，核中 \(1-e^{-(rx-s)v}\) 有共同正下端。故
\[
 \left[\int_{c_0}^\infty e^{-s v} N_x(v)\,dv\right]_j
     \lesssim (1+x)^2 s^{-5-B_1}
\]
由 X3 和 Y11。分二进段即得 Y14 第二式，取 \(K> B_1+6\)。这些估计没有使用全零标记的总热和。

### 2.3　回到较短边

对变元 \(T E_i(Tx,Ty,Z)\) 应用 Y3，记相应的窗为 \(P_{a,T}(x;r)\)。这只须把 Y3 的两长度同乘 \(T\)，参数 \(a\) 换成 \(a/T^2\)。在 Y14 的低段用核的上端 \(C v/(aX)^2\)，高段用 \(C_K(aX)^K v^{-K-1}\)。于是对 \(0<b\le1,\ a=b/x,\ X\ge x\) 有
\[
 \begin{split}
 \left[\int_b^{2b}N_x(v)\,dv\right]_j
 &\lesssim_K b [P_{a,T}(x;r)]_j\\
 &\lesssim_K b (X/x)^{\alpha_K}
      \left[(bX/x)^{-2}e^{-cX}+(bX/x)^K(1+X)^2\right].
 \end{split}
\]
给定任意 \(N>0\)，先取 \(K>N+5\) 兼顾以上门槛。取
\(X=x+C_N(1+\log(1/b))\)，使指数项足够小。\(X/x\) 至多为对数的固定倍数，能被任一余下的正幂吸收。故
\[
 \boxed{\quad
      \left[\int_b^{2b}N_x(v)\,dv\right]_j
          \lesssim_N (1+x)^2 b^N
     \quad(x\ge x_0,\ 0<b\le1).\quad}                            \tag{Y15}
\]
这条证明也适用于单一形状尺度 \(T\) 不平均，只要把 Y11 的常数换成相应的固定上端。由 Y15 分二进段，再在大 \(v\) 用 Y14 第二式，得对每个 \(N>0\)
\[
 \left[\int_0^\infty e^{-rxv}N_x(v)\,dv\right]_j
                 \lesssim_N (1+x)^{-N}.                          \tag{Y16}
\]
例如 \(v\le1\) 时取 Y15 中的幂比 \(N+2\) 大，按 \(xv\) 小于一或大于一分别求和。高段的指数足以支付 \(v^{K+1}\)。Y15–Y16 只读正能弦，允许零处有无限多根。

## 3　第二次平均只剩一次或二次幂

### 3.1　判别二次项

由 #108 (10) 和 X3 有
\[
 \begin{split}
 a_T(x,y)&=\lim_{X\to\infty} X^{-2}M(Tx;TX,Ty,Z)\\
          &\lesssim_{x,y} h(T\min(x,y)).
 \end{split}                                                       \tag{Y17}
\]
这里第一行里的 \(X\) 只在每个固定 \(T\) 的实表上取限。下文不将此极限与 \([\,]_j\) 交换。用 #108 (13) 还知 \(x^2 a_T(x,y)\) 沿 \(x\) 非增。由 \(A_G\) 对称，
\[
 a_T(x,y)-a_T(y,x)
             = y^2 T^4 b_Z(Tx)-x^2 T^4 b_Z(Ty).                  \tag{Y18}
\]
[S15](../physical-scale113/README.md) 或 [V8](../physical-cone114/README.md) 使 \(b_Z\ge0\) 非增，所以 \(3L_G(T,Z)\le a_T(1,2)\lesssim h(T)\)。这是 Y2 两个方向中容易的一边。

取第一次平均的极限子列，令
\[
  a(x,y)=\lim_j [a_T(x,y)]_j,\qquad
  L_*=\lim_j [L_G(T,Z)]_j .
\]
Y17–Y18 先在所需可数形状上用即可。由 Y10，
\[
 \begin{split}
 a(rx,ry)&=r^{p-2}a(x,y),\\
 a(x,y)-a(y,x)&=L_* (y^2 x^{p-4}-x^2 y^{p-4}).
 \end{split}                                                       \tag{Y19}
\]
若 \(L_*=0\)，则 \(a\) 对称。\(x^2a(x,y)\) 和 \(y^2a(x,y)\) 分别沿相应轴非增，故同时伸长 \(r>1\) 时 \(a(rx,ry)\le r^{-4}a(x,y)\)，与第一式合看即 \(a=0\)。这个推导也说明对每对固定 \(x,y\)，只要 \([L_G]_j\to0\)，则 \([a_T(x,y)]_j\to0\)，无须额外假设形状一致收敛。

### 3.2　若二次项消失，长轴只有一次增长

用 X8 第一次提取的记号 \(\mathcal M(t;x,y)\) 与 \(\Delta(t,X;y)\)。令 \(n(X)=\mathcal M(1/2;X,1)\)，所以 \(n(1)=1\)。若 \(L_*=0\)，则对每个固定 \(t,y>0\)
\[
             0\le \Delta(t,X;y)\lesssim_{t,y} X\qquad (X\ge t).
                                                                    \tag{Y20}
\]
确实置 \(x_i=2^i t,\ s_i=X/2^i\)。只要 \(s_i\ge4x_i\)，就在 Y12 取 \(r=2\) 作一步。同面积差的减少量正是 \(s_iD_{2,T}(s_i,x_i;y)\)。对每个固定 \(X\)，仅有有限步。送 \(j\to\infty\) 后 Y19 使各步方括号的贡献为零，Y16 使正能弦的总费用至多
\(C\sum_i s_i(1+x_i)^{-2}\le C'X\)。末端 \(1\le s_i/x_i<4\)，C17 用 \(2M(Tx_i;Ts_i,Ty,Z)\) 支付。按 Y14 第一式证明中的 C35、短时 X3 和 Y11，其平均至多 \(C(1+x_i)^2e^{-c x_i}\)。这证得 Y20。X1 第一行从 Y20 给 \(n(X)\lesssim X\)。

还有与 \(L_*\) 无关的一次下端 \(n(X)\gtrsim X\) 于 \(X\ge2\)。用 [X29 证明](../physical-extend114/README.md) 中的正弦，保留纵整数非零的部分。具体地，在方盒 \(M(T/2;T,T,Z)\) 中，由轴对称后第一整数非零者占至少一半，扣除纯第三整数的热和再算。后者的第一次平均趋零，由 K42、半时间 X3 和 Y10 得到。在 Y12 取 \(x=1/2,\ y=1,\ r=2,\ s=2\)。所保留的每条弦在 \(sD_{r,T}\) 中贡献 \(f(w)-f(B)\)，其中 \(f(w)=2e^{-w}-e^{-2w}\)，\(w=T E_i(T,T,Z)/2\ge\pi,\ B=T E_i(T/2,T,Z)\)。[K52](../physical-cone110/EXCESS.md) 给 \(B-w\ge3\pi\)。因而贡献至少为 \(c e^{-w}\)。\(D_{r,T}(s,x;y)\) 随 \(s\) 非减，换成 \(s=X\) 后有
\[
     2M(T/2;TX,T,Z)\ge \mathcal D(T/2,TX;T,Z)
                  \ge X D_{2,T}(2,1/2;1) .
\]
于是 \(cX\le n(X)\le CX\)，即 \(\ell=1\)。

若 \(L_*>0\)，Y19 给 \(a(1,2)>0\)。在 Y12 固定 \(x=1,\ y=2,\ r=2\)，由 \(x^2 a\) 非增，方括号极限至少 \(15 a(1,2)/16\)。于是对 \(s\ge4\)，\(2\mathcal M(1;s,2)\ge\Delta(1,s;2)\gtrsim s^2\)。第一次齐次性给 \(n(s/2)\gtrsim s^2\)，另一个方向由 X1 得 \(n(X)\lesssim X^2\)。综上
\[
       \ell=1\ \text{或}\ 2,\qquad
       \ell=1\quad\Longleftrightarrow\quad L_*=0.                  \tag{Y21}
\]
这一步若只用 X1 二次上端，或只知对每个固定 \(T\) 有原子极限 Y17，都无法消除随首次平均尺度漂移的中间幂。

## 4　一次幂也不可能

### 4.1　核对 X8–X14 的适用范围

反设 \(L_*=0\)。第一次平均按 Y10 取。对 \(\Delta\)、含两角的非零热和及缩放能量的计数测度，按 [X8–X9](../physical-extend114/README.md) 提取。短时上端来自 X3、Y11，角和形状等度连续性由 K42、K7 及半时间热和得到。纯第三整数的质量消失。上述归一第一次平均已经不要求 \(p>0\)。第二次平均在第一次极限函数上取 \(X\) 为变量，\(n(X)\asymp X\)，可直接按 \(X^{-1}dX/X\) 在对数长段上归一。固定 \(t,y\) 上 \(\mathcal M(t;X,y)=O_{t,y}(X)\) 由一次 X1 把 \(y\) 配回 \(t\) 及第一次齐次性取得。故第二次平均的两端平移误差为 \(o(1)\)。

重列 X9–X12 中所需的事实，记 \(\langle\cdot\rangle\) 为第二次极限，\(R=\sqrt{t^2+s^2}\)。
\[
 \begin{split}
 \langle\mathcal M^{(s/X,\beta)}(t;X,y)\rangle
          &=(t/R)d_\beta(R,y),\qquad d=d_0,\quad d(1/2,1)=1,\\
 d_\beta(rt,ry)&=r^{p-1}d_\beta(t,y),\qquad
 |d_\beta(t,y)|\le d(t,y)\lesssim y^{p-1} e^{-c t/y}\quad(t\ge y),\\
 J^\beta(t,y)&=B\, t y^{p-2}+d_\beta(t,y),\qquad B>0 .
 \end{split}                                                       \tag{Y22}
\]
在 \(ty\) 固定时，\(J^\beta\) 作为 \(\tau=\beta+i t/y\) 的函数模不变。这里 \(B\) 是 X11 的系数，与 §1 的多项式幂无关。

X9 中 \(X\) 足够大时，第一角最短原始周期不超过 \(C\log X\) 的角集长 \(O((\log X)^2/X)\)。其余角上先用 [T1](../physical-stress113/README.md) 比较转出的空间缝，再用 C35，误差为任意指定负幂，取 \(C\) 足够大即可。故按 \(X^{-1}\) 归一后，第一角平均处的全零频率差消失。再用第二角平均杀掉第一整数为零的非零平面标记。保留 \(s\) 和 \(\beta\) 时换成 \(R,tX/R\) 两边并保留余缝，第二次换元留下 \(t/R\)。X11 的三个同体积方形差之和为零，故
\[
      (ty)^{-1}(d(t,y)-d(y,t))=B(t^{p-3}-y^{p-3}).
\]
求幂形式只需 \(p-3\ne0\)。C35 和正性给 \(B\ge0\)。若为零，\(d\) 对称，\(t d(t,y)\) 沿 \(t\) 非增由 K7 与第二次换元给出。两轴同时伸长则 \(r^{p-1}\le r^{-2}\)，矛盾。保留第二角的同一换轴就是 Y22 的模不变式。这些步骤没有用 X6 中反设 \(p\ge1/2\)。

最后固定 \(s,v\) 并送 \(y\to\infty\)，X12 给锥支撑正测度的变换
\[
                    B t(t^2+s^2+v^2)^{-(3-p)/2}.
\]
对 \(q>0\) 的二维动量模长，热权密度乘 \(e^{tq}\) 非增。按 X13 的高斯积分，令 \(z=q e^w/(2t)\) 后以 \(w\sqrt{qt}\) 为变量，所得量与 \(t^{p/2}\) 同阶。故 \(p\le0\)。以下只剩 \(p=0,\ \ell=1\)。这一点不能用 \(p>0\) 才能作的峰值抽取来排除。

### 4.2　一次能量卷积

以下 \(d_\beta\) 的第 \(k\) 个 Fourier 系数写作 \(\widehat d_k\)，以免与 \(d=d_0\) 混用。对每个 \(k\in\mathbb Z\)，有非负测度 \(\rho_k\) 支撑在 \([(2\pi k)^2,\infty)\)，使
\[
 \boxed{\qquad
 \widehat d_k(t,y)=\int_{\mathbb R}\!\int e^{-t\sqrt{q^2+a/y^2}}\,
                                          d\rho_k(a)\,dq .
 \qquad}                                                          \tag{Y23}
\]
给出证明。先取 \(y=1\)。Y22 在第二整数 \(k\) 上给一份 \((E,q)\) 的正测度 \(\mu\)，支撑在 \(E\ge\sqrt{q^2+(2\pi k)^2}\)，变换为 \((t/R)\widehat d_k(R,1)\)。这份测度来自正时间紧窗的两次提取，按固定 \(k\) 投影和提取相容，因为 K42 和半时间热和一致控制任意固定形状的第二角尾。

沿能量与 \({\bf1}_{[0,\infty)}(u)\,du\) 卷积一次，所得 \(\Lambda\) 的变换为 \(\widehat d_k(R,1)/R\)。把 \(s\) 沿虚轴延到 \(|\Im s|<t\)，锥支撑保证绝对收敛，故真实的双 Laplace 变换只依赖 \(t^2-(\Im s)^2\)。变换唯一性给 \(\Lambda\) 在正向 Lorentz 变换下不变。可在任一锥内实点乘热权，再延至其整条虚平面，用有限测度的 Fourier 唯一性。卷积使每个固定 \(q\) 的图 \(E=f(q)\) 质量为零，故光锥边界无质量。

在 \(a=E^2-q^2>0,\ q=\sqrt a\sinh u\) 坐标上，Lorentz 变换是 \(u\) 平移，故 \(\Lambda=d\kappa(a)\,du/2\)，常数归入 \(\kappa\)。也就是 \(dq\,d\kappa(a)/(2E)\)。相反由卷积定义，沿 \(q\) 分解后其能量密度为 \(\mu_q([0,E])\)。这里 \(\mu\) 对零 Lebesgue 测度的 \(q\) 集无质量，因为 \(\Lambda\) 有该性质且卷积核非负。因此
\(d\kappa(a)=W(a)\,da,\ W(a)=\mu_q([0,\sqrt{q^2+a}])\) 对几乎处处 \(q,a\) 成立。取非减右连续版本并在负轴延零，得到 \(d\rho_k=dW\)，包含 \(a=0\) 的可能跳跃。把能量累积量微分即为 Y23 在 \(y=1\) 的公式。一般 \(y\) 用 \(d_\beta(t,y)=y^{-1}d_\beta(t/y,1)\) 及对 \(q\) 换元。这里保留了曲线上的质量，没有把卷积后的无边界质量误用于原测度。

### 4.3　模不变性迫使零行含有光锥质量

用一次幂模型
\[
 \mathcal E(t,y,\beta)=B(ty)^{-1/2}\left[
  v^{3/2}+\sum_{\substack{d\ge1,\ b\in\mathbb Z\\(d,b)=1}}
                       \frac{v^{3/2}}{|d\tau-b|^3}\right],
 \qquad v=t/y .
\]
模不变性由原始整数对重排得到。除去首项 \(B t y^{-2}\)，第 \(k\) 个 Fourier 系数为
\[
  B t\sum_{d\ge1}\frac{c_d(k)}{d^3}
     \int_{\mathbb R}\frac{e^{-2\pi i k w/y}}{(t^2+w^2)^{3/2}}\,dw
   = C_k \int_{\mathbb R} e^{-t\sqrt{q^2+(2\pi k/y)^2}}\,dq,
 \qquad C_k=\frac{B\,\sigma_{-2}(k)}{\zeta(3)}>0 .                 \tag{Y24}
\]
其中 \(c_d(k)\) 为 Ramanujan 和，\(\sigma_{-2}(0)=\zeta(2)\)。首式将 \(w=y(\beta-b/d)\) 展平，次式用 X13 下的高斯积分，或直接先按 \((t^2+w^2)^{-3/2}\) 的 Gamma 积分作 Fourier 变换。算术和用 \(c_d(k)=\sum_{j\mid(d,k)}j\mu(d/j)\) 即得，在 \(k=0\) 仍绝对可和。

写 \(D=\mathcal E-J\)。有简单的一致界
\[
              |D(t,y,\beta)|\le C(ty)^{-1/2}.                    \tag{Y25}
\]
确实 \((ty)^{1/2}D\) 只依赖 \(\tau\)。换到最短周期为第一列、剪切约至半圈的基，所得虚部至少 \(\sqrt3/2\)。在该域中首项相消，Y22 的余项有界，模型余项对每个 \(d\) 取最大项加积分，求和后为 \(O(v^{-1/2})\) 于 \(v\ge1\)。内紧段直接用局部上端。这个证明也适用于 X18 临界点下的模型差，只须换齐次幂。

固定 \(t\) 送 \(y\to\infty\)。Y25 使每个 Fourier 系数之差趋零。Y23 的核单调趋于 \(e^{-t|q|}\)，与 Y24 比较得
\(\rho_k([0,\infty))=C_k\)。再用 Y23 的支撑下端，立刻知道模型每个 Fourier 系数均不小于实表相应系数。于是对于固定面积和 \(0<v\le1\)
\[
 |D(\beta+i v)|\le D(i v)=D(i/v)
                  \le C(ty)^{-1/2}v^{1/2}.
\]
最后一步在 \(i/v\) 处只保留实表首项。用模群底行 \((n,1)\) 将任一点送到虚部趋零即知 \(D=0\)。Y24 在 \(k=0\) 去掉首项后为 \(2C_0/t>0\)，与 Y22 对 \(\widehat d_0\) 的指数上端矛盾。

这证明在 Y10 的各类提取中 \(L_*\ne0\)，因而 \(\ell=2\)。排除一次幂时无须把平均极限再当作整数谱使用。

## 5　回到实际表的量词

若 \(p>0\) 而 Y2 右端的上增长幂严格较小，取 \(q<p\) 使 \(L(T)\lesssim T^q\)。用 Y10 第一类权，
\[
      [L_G]_j\lesssim R_j^{-\epsilon_j}/
                    [(p-q-\epsilon_j)D_j]\longrightarrow0 ,
\]
违反 §4。\(p=0\) 时 \(L\le C H\) 已给幂相同。若 \(H\) 无界而 \(L\) 有界，幂相同后只能是 \(p=0\)，用 Y10 第二类权 \([1]_j\to0\) 又矛盾。若在一张表上 \(m_G(Z)=0,\ L_G(T,Z)\to0\)，则 Y2 知 \(p=0\)。Y10 第三类权在固定紧段消失、总权有界，因此 \([L_G]_j\to0\)，同样不可能。这就给出 Y1 的第一条必要条件。对固定 \(0<\rho<1\)，X3 在 \(x=y=T\)、起始尺度 \(\rho T\) 时给 \(H_\rho(T)\lesssim_\rho h(\rho T)\)。反过来在起始尺度 \(T/2\) 用参数 \(\rho\) 得 \(h(T)\lesssim_\rho H_\rho(T/2)\) 于 \(\rho\ge1/2\)，更小的 \(\rho\) 用单调性。

余下等价可直接用 S15。置 \(\Phi(s)=(s^2+3s+3)e^{-s}\)，则
\[
      L_G(T,Z)=4\pi T\int_0^\infty \Phi(T\sqrt a)\,d\nu_Z(a).
                                                                    \tag{Y26}
\]
保留 \(a\le T^{-2}\) 给 \(L_G(T,Z)\ge4\pi\Phi(1) T\nu_Z[0,T^{-2}]\)。反向在 \(a\le a_0\) 按 \(T\sqrt a\) 的单位段求和，若 \(\nu_Z[0,a]\le C\sqrt a\)，则每段上端为 \(4\pi C(j+1)\Phi(j)\)，可和。大 \(a\) 端用 \(L_G(1,Z)\) 支付指数尾。全族一致时该值由 Y17–Y18 和紧形状界控制。小量版先令 \(C\) 任意小。特别支撑触零是 \(m_G(Z)=0\) 的必要条件。

反过来，若 \(m_G(Z)>0\)，在普通热时间 \(t\ge t_0>0\) 用全部非零标记的共同下端，先除以第一长轴平方再送其至无穷，由 #108 (10) 得
\[
         d_G(t;y,Z)\le e^{-m_G(Z)(t-t_0)} d_G(t_0;y,Z).
\]
再除以 \(y^2\) 送 \(y\to\infty\)，得同一条 \(b_Z\) 的上端。Y26 保留任意 \(\sqrt a<m_G(Z)\) 的紧窗即知该处无质量，故 \(\inf\operatorname{supp}\nu_Z\ge m_G(Z)^2>0\)。空行时直接有 \(\nu_Z=0\)。Y1–Y2 证毕。

**整族的推论。** 若每张表在 \(Z=1\) 上均有 \(m_G(1)>0\)，K7 给 \(m_G(Z)\ge m_G(1)/2\) 于 \(1\le Z\le2\)。X4 及 [#114 §4.2 的反例列提取](../physical-extend114/README.md) 随即给同一运行上 \(c/Z\) 的共同下端。譬如 \(X_n b_n^2\to0\) 由 #108 (5) 使每张表 \(A_G=0\)，从而满足本推论。未验证真实历史的这一额外小量。

## 6　所有正紧空间盒的低能计数，每个二倍窗只有有界多根

Y15 给另一个不需要第一次平均的结论。令 \(I\) 为任意固定正紧空间盒。在同一运行的全部聚点上，
\[
 \boxed{\quad
    \sup_{G,\ S\in I,\ 0<e\le1}
      \#\{i:e\le E_i(S)\le 2e\}<\infty .
 \quad}                                                          \tag{Y27}
\]
这里计 [#108 (7)](../../2026-12-14/physical-cusp108/README.md) 的**全部正极限根**，全零标记也在内，二阶零点原子 \(2A_G\) 不计。由此在 \(I\) 上对任意 \(\beta>0\)
\[
 \sum_{0<E_i(S)\le1} E_i(S)^\beta\lesssim_{I,\beta}1,\qquad
 0\le G_{tt}(t;S)-2A_G(S)\lesssim_I t^{-2}\quad(t\ge1).           \tag{Y28}
\]
这把 [#108 (27)](../../2026-12-14/physical-cusp108/MELLIN.md) 的正根一阶和上端扩到二阶原子未必为零的情形。注意此时普通迹仍可有二次项。

证明先在 Y11–Y16 中把平均改成恒取 \(T=1\)。固定正紧的旁观边与形变起点时，Y11 所需的上端对全族一致。Y14 的 C35 指数也一致，只须将 \(\max(y,2)\) 中的 \(2\) 换为相应紧段上端。因此 Y15 在这些固定形状上对同一运行的全部表一致。取 \(r=2\) 并让 \(E'\) 为一根空间边加倍后同一配对的能量。K7 的总行版本给 \(E/4\le E'/2\le E\)。对 \(0<E\le1\)，整条弦在 \([E/4,E]\) 内。Y15 在两个二倍窗上相加，得任意 \(N>0\) 的
\[
                       0\le E-E'/2\lesssim_{I,N} E^N .           \tag{Y29}
\]
该估计是逐副本的，因为每条实际弦对覆盖至少贡献一。这里用的是普通总行的同一倍率配对，并未按一个会随形状漂移的阈值重新选择根。

把三个空间轴依次加倍，再把时间单位也加倍。由 [#108 §2 的整数层移](../../2026-12-14/physical-cusp108/README.md)，在新聚点的原形状 \(S\) 上正根正好为 \(2E_i(2S)\)，因为三阶导数消去层移常数。每一步先取所需的有限层移，不必在原 \(n\) 上作随 \(n\) 增长的迭代。用 Y29 的 \(N=2\) 三次，若当前能量 \(E\le e_0\)，下一层对应能量 \(E^+\) 满足
\[
                     16E(1-CE)\le E^+\le16E                    \tag{Y30}
\]
其中 \(C\) 只依赖加宽后的 \(I\) 和运行。取 \(e_0\) 足够小。给 \(2e\le e_0\)，令 \(k\) 为满足 \(16^k 2e\le e_0\) 的最大整数。每根的历次上端为 \(16^j2e\)，故 \(j<k\) 时各损失 \(CE_j\) 之和不超过 \(C e_0/15<1/2\)。整批根经一一对应传至同一新表的 \([e_0/64,e_0]\) 中。紧形状的固定时间二阶和一致有界，给这批根共同的数目上端。\(2e>e_0\) 直接用该二阶和。Y27 得证。按能量二进分段，低窗求几何级数，\(tE_i\ge1\) 的段再用指数核，即得 Y28。

进而存在实数 \(\lambda_G(S)=\lim_{t\to\infty}(G_t(t;S)-2A_G(S)t)\)，在所述紧盒上统一有界，且
\[
 G(t;S)= A_G(S)t^2+\lambda_G(S)t+O_I(1+\log t),\qquad
 G_t(t;S)=2A_G(S)t+\lambda_G(S)+O_I(1/t).
                                                                    \tag{Y31}
\]
由 Y28 积分即可。二倍窗共同计数上端并未证明只有有限个这样的窗有根。

## 7　剩余二次幂的不同方向比较

### 7.1　V1 在齐次极限中的加强

现用 §3 已留下的 \(0\le p<1/2,\ \ell=2\)。沿 Y10 取 X9–X11 的两次极限。X18 的一次动量测度论证只用 \(\ell=2\)、正性与锥支撑，故不变。记相应测度为 \(\omega_k(y)\)，设
\[
 K=(2\pi k)^2,\quad P=2\pi k/y,\quad
 W_k(u)=\omega_k(1)[0,K+u],\quad
 \eta=\frac{1-p}{2},\quad
 \chi=\frac{1-2p}{2(1-p)}.
\]
此处 \(K\) 与第 1 节的核阶数分开。齐次性和 X18 核唯一性给
\(\omega_k(y)[0,P^2+\delta]=y^p W_k(y^2\delta)\)。
于是
\[
 \boxed{\qquad \frac{(u+K)^\chi}{u^\eta}\,W_k(u)
         \quad\text{沿 }u>0\text{ 非减}.\qquad}                   \tag{Y32}
\]
仅代入 [V1](../physical-cone114/README.md) 所得的 \(\chi\) 是 \(1-2p\)，在当前范围严格较大。较小的 \(\chi\) 给相邻两窗更紧的下端。

证明保留 V2 中的两个独立方向。由 X18 的闭窗密度 \(2E\,\omega_k(y)[0,P^2+\delta]\) 及 X17 撤缝、固定第二整数的比较，V2 仍成立。只在 \(u=y^2\delta>0\) 处 \(W=W_k\) 可微且为正时运算，置 \(a=u W'(u)/W(u)\)。取 V3 之前的方向参数
\(v_2=s_+/q,\ n_2=s_-/q\)，第一分量均正。先对 V2 在形变参数零点取右差商，再乘 \(q^2\) 送纵动量 \(q\to\infty\)。由 V3 的三条极限，
\[
 0\le P^2+\delta-P(s_++s_-)+(p+2a)s_+s_-
    +\frac a{2\delta}\big(\delta+(s_+-P)^2\big)
                       \big(\delta+(s_--P)^2\big).
\]
以 \(w=P/\sqrt\delta,\ b_\pm=(s_\pm-P)/\sqrt\delta,\ U=b_++b_-,\ V=1+b_+b_-\) 改写并除以 \(\delta\)，右端恰为
\[
       2\eta+2(a-\eta)w(w+U)+\tfrac a2(U^2+V^2)+pV .             \tag{Y33}
\]
当 \(a>0\) 时，无约束最小点 \(U=-2(a-\eta)w/a,\ V=-p/a\) 总可由实 \(b_\pm\) 取到，因为 \(U^2-4(V-1)>0\)。所以
\[
        a\ge\frac{p^2+4\eta^2 w^2}{4\eta(1+w^2)}
                =\eta-\chi\,\frac{u}{u+K}.
\]
\(a=0\) 时，若 \(p>0\) 取 \(V\to-\infty,\ U=0\)，若 \(p=0,\ w\ne0\) 取 \(V=0,\ wU\to+\infty\)，均矛盾。余下 \(p=w=0\) 恰满足此界。\(dW\) 的奇异部分非负，乘正光滑因子后依然如此。在 \(W=0\) 处所需的绝对连续部分不等式也成立。由分布导数的乘积法则及右连续性即得 Y32。

### 7.2　对所有漂移整数控制向上的偏差

写 \(s=3-p/2\)，令 \(B>0\) 为本次 X11 的首项系数。即
\(J^\beta(t,y)=B t^2 y^{p-4}+d_\beta(t,y)\)。定义
\[
 \kappa=\frac{B}{4\pi\Gamma(2\eta+1)(2\eta+1)(2\eta+3)},\qquad
 C_k=2\pi\kappa\,\frac{\sigma_{1-2s}(k)}{\zeta(2s)} .
\]
则大 \(u\) 时的偏差上界可以对全部 \(k\) 一起取，还可同时控制大整数行在任意小的相对窗中的正偏差。
\[
 \boxed{\quad
  \lim_{R\to\infty}\ 
   \sup_{\substack{k\in\mathbb Z,\ u>0\\ |k|+\sqrt u\ge R}}
       \left(\frac{W_k(u)}{u^\eta}-C_k\right)_+=0 .
 \quad}                                                          \tag{Y34}
\]
若在所有有限 \(k,u>0\) 都有 \(W_k(u)\le C_k u^\eta\)，则与零行空窗矛盾。因此只要 Y10 的归一极限存在，必有一对有限参数使**严格反向**不等式成立。Y32 的松量 \(\chi>0\) 还允许这种上冲。

证明取实模型
\[
 \mathcal E(t,y,\beta)=B(ty)^{(p-2)/2}\!
 \left[v^s+\sum_{\substack{d\ge1,\ b\in\mathbb Z\\(d,b)=1}}
                          v^s |d\tau-b|^{-2s}\right],
 \quad v=t/y,\quad\tau=\beta+i v .
\]
同 Y25，首项相消后
\(\sup_\beta|\mathcal E-J|\lesssim(ty)^{(p-2)/2}\)。用 [V10 §4.2](../physical-cone114/README.md) 的展平积分，将 \(b_Z(t)\) 换为 \(B t^{p-4}\)。Y26 的 Gamma 积分给对应的累积量 \(\kappa a^\eta\)。故去掉首项后的模型第 \(k\) 个系数为
\[
             y C_k\int_0^\infty g(t,K/y^2+a)\,d(a^\eta),
\]
其中 \(g\) 是 X18 的正核。真实系数去掉首项后是 \(\int g(t,b)\,d\omega_k(y)(b)\)。

若 \(u\to\infty,\ |k|/\sqrt u\) 有界，取 \(y=\sqrt u\)。沿任意子列再取 \(K/y^2,\ C_k\) 各自收敛。两系数之差除以 \(y\) 对每个固定 \(t>0\) 趋零。\(g(t,\cdot)\) 在有限窗正下端、半时间给远尾、[V5 §2.3](../physical-cone114/README.md) 的测度唯一性给局部弱收敛。将 \(b\) 减去 \(K/y^2\) 后，模型累积量在每个正端点都连续。取端点一，得到
\[
             W_k(u)/u^\eta-C_k\longrightarrow0 .                  \tag{Y35}
\]
若 \(|k|\to\infty,\ u/K\to0\)，在 Y32 用较大的窗 \(u'=\epsilon K\)。由 Y35，正偏差上极限至多 \(\sup_k C_k[(1+\epsilon)^\chi-1]\)，再送 \(\epsilon\downarrow0\)。任意反例列必有上述两类子列之一，故 Y34 成立。第二类只有单侧上端。

最后若每个有限窗都被模型上控，由累积量序及核递减，每个 Fourier 系数也都被上控。按 Y25 后的模变换，固定面积上的差绝对值至多模型在 \(i/v\) 的余项，即 \(O_{ty}(v^{s-1})\) 于 \(v\downarrow0\)。于是两表相同。模型零行去掉首项后为正的幂律函数，违反 X10 的指数上端。这里在 \(p=1/2\) 时恰有 \(\chi=0\)，Y32 和 Y35 即能补齐所有窗的上端。对 \(p<1/2\) 直接忽略 \(\chi\) 会丢失关键因子。

## 8　幂为零时，触零的测度不能在某些尺度任意稀薄

对 Y2 所选的同一族，置
\[
 \beta_*=\sup\{\beta\ge0:\ \sup_{G,Z}\nu_Z[0,a]=O(a^\beta)
                                      \text{ 于 }a\downarrow0\}.
\]
由 Y26 和 Y2，逐个 \(\beta\) 作 §5 的单位段求和，即得
\[
                        p=\max(0,1-2\beta_*).                    \tag{Y36}
\]
这里 \(\beta_*=\infty\) 时右端取零。更强的是，如果 \(p=0\)，则在族内所有 \(m_G(Z)=0\) 的配对上，任意 \(\epsilon>0\) 有共同常数使
\[
 \boxed{\quad
 L_G(T,Z)\gtrsim_\epsilon T^{-\epsilon}\quad(T\gg_\epsilon1),\qquad
 a^{1/2+\epsilon}\lesssim_\epsilon \nu_Z[0,a]
                  \lesssim_\epsilon a^{1/2-\epsilon}\quad(0<a\ll_\epsilon1).
 \quad}                                                          \tag{Y37}
\]
若 Y2 中的共同有界成立，则 Y37 可取 \(\epsilon=0\)，即这些触零的测度在每个充分小的窗都与 \(\sqrt a\) 同阶。

先证明第一式。由 [V8](../physical-cone114/README.md)，\(T^{-1/2}L_G(T,Z)\) 非增。反设某 \(\epsilon>0\) 沿触零配对和 \(T_j\to\infty\) 有 \(L_G(T_j,Z_j)\le T_j^{-\epsilon}\)。在 \([T_j,T_j^{1+\epsilon}]\) 上有 \(L_G\le T_j^{-\epsilon/2}\)。对 Y10 取 \(p=0,\ R_j=T_j^{1+\epsilon/2}\) 并把权的参数记为 \(\gamma_j\downarrow0\)。由 X4，\(D_j\ge c/\gamma_j\)。故固定紧段消失、总权一致有界。可使上述区间外 \(L_G\) 的加权贡献也趋零。具体地，先定 \(\gamma_j\)，取
\(\delta_j=\gamma_j\epsilon/(8(1+\epsilon))\)，用 \(L(T)\le C_{\delta_j} T^{\delta_j}\)。在区间左侧和右侧的积分乘上 \(\gamma_j\) 后依次至多为
\[
 C_{\delta_j} T_j^{\delta_j-\gamma_j\epsilon/2},\qquad
 2 C_{\delta_j} T_j^{(1+\epsilon)\delta_j-\gamma_j\epsilon/2}.
\]
沿反例列取 \(T_j\) 充分大即可。这给 \([L_G]_j\to0\)，与 §§3–4 矛盾。

若共同有界，反设 \(L_G(T_j,Z_j)\to0\)。取 \(r_j\to\infty\) 足够慢使 \(r_j^{1/2}L_G(T_j,Z_j)\to0\)。刚才的论证改在 \([T_j,r_j T_j]\)，取 \(R_j=T_j\sqrt{r_j},\ \gamma_j=(\log r_j)^{-1/2}\)。区间外两端用共同有界，只付 \(O(e^{-\gamma_j\log r_j/2})\)。同一矛盾给 \(L_G(T,Z)\gtrsim1\)。

最后由 Y26 给出测度上端。为取下端，在积分中把 \(T\sqrt a\) 大于 \(D\) 的部分按半时间支付，费用至多 \(C e^{-D/2} L_G(T/2,Z)\)。共同有界时取固定大 \(D\) 即得 \(\nu_Z[0,(D/T)^2]\gtrsim 1/T\)。幂为零时在 \(T>e\) 取 \(D=(\log T)^2\)，利用第一式和 \(L(T/2)=O_\epsilon(T^\epsilon)\)，得到 \(\nu_Z[0,(D/T)^2]\gtrsim_\epsilon T^{-1-\epsilon}\)。端点 \((D/T)^2\) 最终连续严格递减至零，用少量幂吸收对数即得 Y37。

## 9　反向样本，保留 T1、T2 和单轴硬隙仍可有任意小的正增长幂

本节只检验逐根几何不等式。取任意 \(0<\sigma<1/2\)。在任一平面格基 \(B\) 上，对每个平面整数 \(m\ne0\) 和 \(j=1,2,\ldots\) 放一个单位重数的根，第三整数为零。写
\[
 \begin{split}
 P&=2\pi B^{-\mathsf T}m,\qquad
 g(B)=\left(\sum_{v\in\mathbb Z^2\setminus\{0\}}|Bv|^{-4}\right)^{1/2},\\
 E^2&=|P|^2+\Delta,\qquad
 \Delta=g(B)+\frac{j^{2/\sigma}}{(\det B)^2}.
 \end{split}                                                       \tag{Y38}
\]
旋转与整数换基保持能量和相应标记。各固定空间的正时间热和有限。对矩形 \(B=\operatorname{diag}(X,Y)\)，\(g(B)\ge\max(X^{-2},Y^{-2})\)，故 C34–C35 的能量、质量平方下端都满足，可取 \(c_*=1\)。第三长度在本样本中任意固定。

对任一秩一形变，按 #113 的记法，
\[
       \mathsf T=-\frac{PP^{\mathsf T}+\Delta D}{E},\qquad
                              0\preceq D\preceq I .
\]
确实 \(g\) 的贡献按 \(|Bv|^{-4}\) 的归一权平均 \(Bv\) 方向的正交投影，面积项贡献单位阵。紧基集上导数求和由 \(\sum|v|^{-4}\) 支配。对任一单位 \(n\) 写 \(u=E-P\cdot n\)。由于 \(|Dn-n/2|\le1/2\)，
\[
 \left|P-\frac{\Delta}{u}Dn\right|
 \le \left|P-\frac{\Delta}{2u}n\right|+\frac{\Delta}{2u}=E .
\]
最后一步平方核对，\(2uE\ge\Delta\)。这正给 \(|\mathsf T n+P|\le E-P\cdot n\)。换 \(n\) 为 \(-n\) 得 T2 另一号。沿 #113 §3 的竖线或半圆测地线积分便有全部有限 T1。具体地，固定第一列，单位双曲速度时 \(\dot B B^{-1}=a n^{\mathsf T}\)，法向 \(n\) 不变，\(|a|=1\)，\(\dot P\cdot n=-a\cdot P\)，故 \(|(\log(E\pm P\cdot n))'|\le1\)。

在方盒 \(B=T I\) 上，
\[
        T E=\sqrt{|2\pi m|^2+g(I)+(j/T^\sigma)^{2/\sigma}}.
\]
保留一个 \(m\) 和 \(1\le j\le T^\sigma\) 给下端，反向用两项分离后的指数和，故 \(H_\rho(T)\asymp_\rho T^\sigma\)。更一般地，对共同尺度取第一次平均，\(j/T^\sigma\) 的和变为积分。在 \(B=T\operatorname{diag}(X,1)\) 中再把积分变量除以 \(X^\sigma\)，纵向整数按 \(m_1/X\) 求和，而 \(1\le g(\operatorname{diag}(X,1))\le g(I)\) 于 \(X\ge1\)。所以 \(n(X)\asymp X^{1+\sigma}\)。积分换元与 Riemann 和都可用指数尾支配。

这给 \(p=\sigma,\ \ell=1+\sigma\)，违反 X7 的 \(p\le(\ell-1)/2\)，也不满足 Y21。因此 Y38 不能具备整套换轴与原迹接口。它检验了仅加强逐根张量再沿实方向积分这一条路线的限制，不能作为真实剩余表的反例。

## 10　上游核对、失效点与复算

* X8 的峰宽用半时间尾和 K7，第一次三根长度同时改变时单项指数至多付三个相对倍率。第二次的 \(n(X)\) 下端 \(X^p\) 在 \(p=0\) 时不能单独推出正上增长幂。§3.2 改用 (67) 的有号积分与 K52 获得一次下端。X19–X23 的推理与这里相容。X20 的损失系数为 \((\rho-1/q)(1-q^{-n})/(q-1)\)，\(n\) 先固定。X23 的最后一段须另用近方形差，不把 \(R_{11}<s\) 的项再送进 C16。
* T1 复化后半圆的 \(q(\xi)\) 是实系数的 \(\xi,\xi^{-1}\) 组合，在虚轴的实部为零。变为一般平面秩一方向时，先在原始周期法向用有限形变，再按连续性逼近。T2 只给形变张量的逐方向约束。它本身不能说明同时拉长两根空间边时 \(T E_i(T,T,Z)\) 非减。
* V2 投影到固定第二整数时，短列先转正，第一动量区间长度乘 \(1/g\)。与 \(g^2\) 归一合并，正好余 \(g\)。V1 沿 \(Y(u)=c\sqrt u/(u+K)^2\) 的方向要随 \(u\) 改变。Y32 在可微点优化的是窗累积量的差商。奇异部分另按右连续单调函数处理，不能直接对碰撞谱或原子求导。
* Y3 不能把各自有序的能量当成全半平面单值全纯函数。Y7 两端的修正分别控制 \(\lambda=0,1\)。若直接用 \(F((1-\lambda)/(\eta a z))\)，在高能端每个根都会留下几乎相同的常数。若只用平方阶去消 \(\lambda=1\)，二阶原子就可能进入公式。Y3 证明中 \(n\to\infty\) 比 \(\eta\downarrow0\) 早，Y16 的幂 \(K\) 也先固定。
* Y2 没有给每个 \(T\) 上 \(H(T)\le C L(T)\) 的点态比较。Y34 的正偏差极限不能代替所有有限窗的正偏差都等于零。Y27 只计正极限根。

从项目根执行以下命令。程序只用标准库和内置样本，读取本文及链接位置，不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-shape115/check.py
~~~

有限核对共 21,807 项通过，包括有理原函数与两端消项、复根角度、行列式系数、圆盘导数、弦归一、层移误差、Ramanujan 和、Y24 核、Y33 的精确极值、X23 尾段、T1、V3 的几何和 Y38 的张量样本。数值求积和浮点比较的最大归一误差约 \(3.16\times10^{-12}\)。复算不能认证真实 Wilson 历史、行列式延拓、无穷谱收敛或原费用假设。











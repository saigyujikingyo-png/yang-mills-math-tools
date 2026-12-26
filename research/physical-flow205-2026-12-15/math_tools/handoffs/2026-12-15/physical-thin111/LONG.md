# 任意长空间的单点热和，及每个短区间内的例外整数

这条加强有两部分。上端只需 K42、K49、K52、B2 和 W65 的接口。质量极限再加无严格初值和 J2–J5，最后的密度结论用 (N4)。所有增长仍在固定形状并取完剩余表以后。

## 1　先消去大面积但与角度无关的一项

取 \(X\ge x_{\min}>0\)，旁观边 \(Y,Z\) 保持正紧，\(t>0\) 足够小。置
\[
 A=tX,\qquad
 r=r(\alpha)=
 \min_{(d,a)\in\mathbb Z^2\setminus\{0\}}
                 \sqrt{d^2t^2+X^2(d\alpha-a)^2}.
\]
一维抽屉原理给 \(t\le r\le C\sqrt A\)，取 \(1\le d\le\lceil\sqrt{X/t}\rceil\) 即可。因 \(t/X\) 统一小，最短向量可选 \(d>0\)，并有 \((a,d)=1\)。记 \(u=A/r\)，故 \(u\ge c r\)。对 \(b\ge t\) 有
\[
                |\{\alpha:r\le b\}|\lesssim b^2/A.
 \tag{N27}
\]
每个 \(d\le b/t\) 只须 \(\|d\alpha\|\le b/X\)，并集给出此界。

令 \(r_*>0\) 不超过 (N6) 的 \(v_*\) 和一，取 \(a_*>0\) 使 \(r\ge r_*\) 蕴含 \(A\ge a_*\)。减去与三角均无关的实数
\[
             C^\circ(A)=\mathbf1_{A\ge a_*}
                         G(\sqrt A;\sqrt A,Y,Z).
\]
这一步在已经扣过共同 \(h_n\) 的剩余表上进行。新减项只用于估计非零 Fourier 系数。写
\[
       \mathcal H(\alpha,\beta)
                =G^{(\alpha,\beta)}(t;X,Y,Z)-C^\circ(A).
\]
则有
\[
 \boxed{\quad
 \int_{\mathbb T^2}|\mathcal H(\alpha,\beta)|\,d\beta
       \lesssim
       \begin{cases}
          A^2 r^{-6}+r^{-4}, & r\le r_*,\\
          A^2 r^{-4},        & r>r_* .
       \end{cases}
       \quad} \tag{N28}
\]

先在有理 \(\beta\) 用 (N8) 证明的实换基，转动最短向量，空间纵长 \(r\) 且倾斜 \(d\beta\)，时间 \(u\)，保留两道余缝。若 \(r\le r_*\)，去时间缝的代价是 \(O(r^{-4})\)。事实上 \(u\ge c r\)，非平凡角色热权在时间 \(c r\) 由 W46 和两短边同阶的普通矩形上端控制。纯实纵位移先取有理比例，再用 K17 的连续性。余下普通读数 \(F_{d\beta}(r;u)\) 对 \(\beta\) 的绝对积分由 (N6) 至多为
\[
 C\big[u^2 r^{-4}+r^2u^{-6}\big]
             \lesssim A^2r^{-6}+r^{-4}.
\]
\(|C^\circ(A)|\lesssim A^2\) 也可吸收。原角读数及余下普通表对 \(\beta\) 连续，故得第一行。

若 \(r\ge r_*\)，要保留相同面积的主项。对任意 \(\tau,\ell\ge c' r_*\)，固定有理空间倾斜和任意有理时间缝，去时间缝的代价至多
\[
                         C[1+(\ell/\tau)^2].
 \tag{N29}
\]
此处纵空间长为 \(\ell\)，两旁观边仍在原紧段。按 [W65 及 W63 的证明](../../2026-12-14/physical-winding108/TILT.md)，保留该时间缝的有限群角色，将 \(\tau,\ell\) 同除以 \(\min(\tau,\ell)/(c' r_*)\)，热权只增不减。若新纵长为 \(c' r_*\)，时间可再降至 \(c' r_*\)，用 W46 和紧形状界。若新时间为 \(c' r_*\)，由 W46、去缝及逐轴二次上端，至多付新纵长平方的常数倍。实纵位移仍以 K17 取极限。这里每次只伸缩纵边，空间斜缝的格基比例保持不变。

将 (N29) 用于转动后的时间缝，再把空间倾斜以时间 \(r\)、纵长 \(u\) 重读为时间缝并去掉，代价合计
\(O(1+(u/r)^2+(r/u)^2)=O((u/r)^2)\)。
现在只剩普通矩形 \(G(r;u,Y,Z)\)。令 \(\tau=\min(r,u),\ \ell=\max(r,u)\)，加实纵位移 \(\Delta=\sqrt{A-\tau^2}\)，将 \((\tau,\Delta)\) 转到空间轴。K49 给新空间长 \(\sqrt A\)，新时间 \(\ell\tau/\sqrt A=\sqrt A\)，伴随真实时间缝。加缝与去掉最终方形上的缝再用两次 (N29)，至多付 \(O((u/r)^2)\)。于是得 (N28) 第二行。这一步直接匹配了任意实面积，未取两长边的联合极限。

由 (N27) 对两段分别按 \(r\) 分档，对 \(L\ge1\) 有
\[
 \boxed{\quad
 \int_{r\ge Lt}\int_{\mathbb T^2}|\mathcal H|\,d\beta\,d\alpha
   \lesssim A(Lt)^{-4}+A^{-1}(Lt)^{-2}+A
   \lesssim X t^{-3}(L^{-2}+t^4).
 \quad} \tag{N30}
\]
第二项的比值是 \(X^{-2}L^{-2}\)。特别所有 \(X\ge x_{\min}\)、任意 \(m\ne0,h\) 上
\[
             \sum_{(m_i,h_i)=(m,h)} e^{-tE_i(X)}
                         \lesssim X t^{-3}.
 \tag{N31}
\]
若漏减 \(C^\circ\)，在 \(r>r_*\) 段只能从普通矩形粗界得到 \(O(A^2)\)，当 \(X\gg t^{-5}\) 时这项已超过 (N31) 所需的量级。

## 2　任意长空间上的 J3

设 \(M\to\infty,\ X\ge x_{\min},\ m>0,\ 2\pi m/(XM)\to p'>0,\ k_h/M\to\kappa\)。沿 [J2–J4](../../2026-12-14/physical-drift109/JOINT.md) 的质量及共同整除事件提取。以下仍用该提取的 \(\Omega_{\rm joint}\)。有
\[
 \boxed{\quad
 \frac{1}{(2\pi)^3 XYZ\,M^3}
       \sum_{(m_i,h_i)=(m,h)}\delta_{E_i(X)/M}
 \longrightarrow
 2\int[\,\mathbf1_{e\ge r_q}\,de+r_q\delta_{r_q}(de)\,]
                      d\Omega_{\rm joint}(q),\qquad
 r_q=\sqrt{(p')^2+|\kappa|^2+q}.
 \quad} \tag{N32}
\]
局部及任意固定正热因子下均成立。体积只有一次方。\(X\) 可以任意快地伸长。

只需证 \(X\to\infty\)。取紧盒中的固定 \(x_0>0\)，令 \(m_0\equiv m\) 模 \({\rm lcm}(1,\ldots,j_M)\)，且 \(2\pi m_0/(x_0 M)\to p'\)。取 \(j_M\) 充分缓慢趋于无穷使模数为 \(o(M)\)，便能在所需余类中就近选取。两组联合整数对每个固定模数最终有完全相同的余数。

比较两组在 \(t=b/M,\ b>0\) 的热和，分别除以 \(XM^3,x_0M^3\)。由 (N30)，在各自角轴只需取固定有限个 \(a/d\) 附近的固定盒
\[
          \alpha=a/d+y/(XM),\qquad |y|\le Y_0
\]
和另一空间上的相应盒。确实 \(r<Lt\) 需要 \(d\le L,\ |y|\le Lb/d\)。先固定 \(L,Y_0\) 足够大，后令它们增大。把每个角盒的读数除以 \(X^2M^4\) 后，余下积分为 \(dy\) 并乘相位 \(e(-ma/d)\exp[-i(2\pi m/(XM))y]\)。\(C^\circ(A)\) 只付 \(O_b(M^{-6})\)。

在该固定盒内无须重新选最短向量。直接用 \(d e_0-a e_1\) 转到空间，得
\[
          v=d\sqrt{b^2+y^2}/M,\qquad
          U=\frac{Xb}{d\sqrt{b^2+y^2}}.
\]
去时间缝按 (N28) 第一段付 \(O_{d,b,Y_0}(M^4)\)，除以 \(X^2M^4\) 后趋零。对紧空间 \(x_0\) 端，时间 \(U_0\) 在固定正紧段，费用由 (N9) 第一段的 W65 两旁观边收缩证明降为 \(O_{d,b,Y_0,x_0}(M^2)\)。这里只需时间实正，实余缝的具体比例无关。普通项的两角 Fourier 系数为
\[
              \mathbf1_{d\mid h}F_{h/d}^{\,\wedge}(v;U).
\]
用 B3 比较 \(U\) 和 \(U_0\)，因 \(U/X=U_0/x_0\)，归一化后两项之差为 \(O_{d,b,Y_0,x_0}(M^{-1/2})\)。用 B2 得每个盒内的统一上端。相位差趋零，故两组归一热和之差趋零。现在对 \(x_0\) 端用 J3，半时间控制远尾和 Laplace 唯一性即得 (N32)。所选正纵动量把 \(E<1\) 自动排除。

## 3　从大空间配回原空间

回到原紧空间 \(x\)。固定 \(c_0T\le P\le c_1T,\ |k_h|\le HM\)。对所有 \(T\ge M\ge M_0\)，有
\[
 \boxed{\quad
  \#\{i:(m_i,h_i)=(m,h),\ 0\le Q_i\le bM^2\}
                         \lesssim_{I,b,c_0,c_1,H} TM^2 .
 \quad} \tag{N33}
\]
此式无需无严格初值。取 \(X=(T/M)x\)，按 [K52](../physical-cone110/EXCESS.md) 保持联合整数和序号。原根满足
\[
 E-P\le (b+H^2)M^2/(2c_0T),\qquad
 E(X)-P(X)\le (X/x)(E-P),\quad P(X)\le c_1 M .
\]
故配对后 \(E(X)=O(M)\)，用 (N31) 于 \(t=1/M\) 即得 \(O(XM^3)=O(TM^2)\)。

加无严格初值，取 \(M\to\infty,\ R=T/M\to\infty\) 的任意子列，提取 \(S,\ p_T=P/T\to p>0,\ k_h/M\to\kappa\) 和 (N2) 的质量及共同整除事件。则对任意 \(B>0,\ b\ge0\)，有尖锐的单侧上极限
\[
 \begin{split}
 \limsup \frac{1}{TM^2}\sum_{(m_i,h_i)=(m,h)} e^{-BD_i}
   &\le 2(2\pi)^3 Vp\int e^{-B(|\kappa|^2+q)/(2p)}d\Omega_{\rm joint}(q),\\
 \limsup \frac{1}{TM^2}\#\{i:(m_i,h_i)=(m,h),\ Q_i\le bM^2\}
   &\le 2(2\pi)^3 Vp\,\Omega_{\rm joint}([0,b]).
 \end{split} \tag{N34}
\]
这里 \(D_i=T(E_i-P_i)/M^2\) 如 (N5)。固定 \(L\ge1\)，取 \(X=Rx/L\)，先送 \(R\to\infty\)，此时 \(X/x\ge1\)。K52 逐根给
\[
              D_i\ge L(E_i(X)/M-L p_T).
\]
用 (N32)，第一行左端至多
\[
 \frac{2(2\pi)^3V}{L}
       \int \left(r_{q,L}+\frac1{BL}\right)
                   e^{-BL(r_{q,L}-Lp)}d\Omega_{\rm joint}(q),\qquad
 r_{q,L}=\sqrt{L^2p^2+|\kappa|^2+q}.
\]
令 \(z=|\kappa|^2+q\)，则 \(L(r_{q,L}-Lp)=z/(\sqrt{p^2+z/L^2}+p)\gtrsim_p\min(z,\sqrt z)\)。由 J4 可送 \(L\to\infty\)，得到第一行。对于第二行，原窗有 \(D_i\le (b+|k_h/M|^2)/(2p_T)\)，所以新能量阈值趋于
\(Lp+(b+|\kappa|^2)/(2Lp)\)。用 J5 形式的 (N32) 闭窗，质量平方阈值为 \(b+[(b+|\kappa|^2)/(2Lp)]^2\)。由上连续性送 \(L\to\infty\) 得第二行。

## 4　短区间内只有零密度的例外

在 [N3](README.md) 的每个允许区间 \(\mathcal I=\{m:|2\pi m/x-P_0|\le W\}\) 内，存在一致 \(c,\delta>0\)，当 \(M\to\infty,\ T\ge M\) 时
\[
 \boxed{\quad
 \#\left\{m\in\mathcal I:
 \#\{i:(m_i,h_i)=(m,h),\ \delta M^2\le Q_i\le M^2\}
                       <cTM^2\right\}=o(W).
 \quad} \tag{N35}
\]
单个纵整数的上端一律用 (N33)。这比在区间内仅有总数下端更强。仍允许稀疏的例外纵整数。

先证 \(R\to\infty,\ W/T\to0\)。按 N4 的提取，令 \(p=\lim P_0/T,\ \kappa=\lim k_h/M\)，并固定其 \(\omega_{\rm prim}\)。对每个 \(m\in\mathcal I\)，定义
\[
 \begin{split}
 H_m(B)&=(TM^2)^{-1}\!\!\sum_{(m_i,h_i)=(m,h)}e^{-BD_i},\\
 L_m(B)&=2(2\pi)^3 V p\int e^{-B(|\kappa|^2+q)/(2p)}
             d\!\left(\sum_{l\mid(m,h)}l^{-3}S_l\omega_{\rm prim}\right)(q).
 \end{split}
\]
这里 \(L_m\) 用当次整数的实际共同除数，\(V\) 取极限体积。任意固定 \(B>0\) 有
\[
 \sup_{m\in\mathcal I}(H_m(B)-L_m(B))_+\to0,\qquad
        \frac1{|\mathcal I|}\sum_{m\in\mathcal I}|H_m(B)-L_m(B)|\to0 .
 \tag{N36}
\]
第一式若失败，选一个违反的 \(m\) 再使每个固定整除事件稳定。J4 的 \(\sum_l O_B(l^{-5})\) 尾界及 (N34) 即给矛盾。

第二式只需验证两边的平均极限相同。对 \(L_m\)，每个固定 \(l\mid h\) 另乘 \(l\mid m\) 的密度 \(1/l\)，绝对尾仍由 J4 控制。故平均极限是将其括号内测度换成 \(\Omega^{(1)}\)。对 \(H_m\) 用 [N4](WINDOWS.md)，在 \(-1\le z\le1\) 积分，\(D\) 无穷端由第一式在 \(B/2\) 的上端统一消去。因 \(|\mathcal I|=xW/\pi+O(1)\)，纵积分及恢复因子合计为 \(2\pi/x\)，正好也给同一结果。于是正部一致小而有号平均趋零，得绝对平均趋零。

若 (N35) 对充分小的固定 \(c,\delta\) 失败，有正比例的坏整数。按 (N36) 及对角取列，可选坏整数 \(m_j\) 使每个正整数 \(B\) 的 \(H_{m_j}(B)-L_{m_j}(B)\to0\)。再取所有整除事件稳定的子列。乘 \(e^{-D}\) 后对 \(e^{-D}\) 的多项式使用这些极限，得到 (N2) 的局部弱极限，因 \(Q/M^2=2(P/T)D+D^2/R^2-|k_h/M|^2\)。由 [开窗下端](WINDOWS.md) 得矛盾。若 \(W/T\) 不趋零，把区间等分成半宽在 \(TM^{-2/3}\) 与 \(2TM^{-2/3}\) 之间的小段，中心可在稍大的固定紧段内。若原例外有正比例，则某个小段也有正比例，仍矛盾。\(R\) 有界的子列上由 J3–J5 已无坏整数。这样 (N35) 对所有允许参数一致。

在原物理层，(N33) 和 (N35) 也只可先固定全部窗口，再按 [N26](WINDOWS.md) 留质量端点余量。具体地，对任意 \(\eta>0\)，取 \(M\ge M_0(\eta)\)，则在各个已固定的区间上，对所有充分大层号，违反放宽窗下端的整数至多 \(\eta W\) 个。若否，在有限整数集合中选出同一批违反者再取聚点，与 (N35) 矛盾。该下端允许 \(M_0\) 依赖 \(\eta\)，并未在固定 \(M\) 上声称坏整数比例趋零。

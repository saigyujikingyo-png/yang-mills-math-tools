# 固定旁观动量后，长轴上每一个整数动量的极限

采用[长轴谱 (D16)–(D17)](THRESHOLD.md)。设 \(h\in\mathbb Z^2\setminus\{0\}\) 是固定的**非零**旁观动量，\(d=\gcd(|h_1|,|h_2|)>0\)。对应的非负质量测度记为 \(\omega_h\)。用[单点补篇](POINT.md)的 \(S_b\) 表示 \(a\mapsto b^2a\) 的推前，\(\mu_{\rm M}\) 表示 Möbius 函数。则以下测度都是非负的
\[
 \begin{split}
    \omega_h^{\rm prim}&=\sum_{b\mid d}
                \frac{\mu_{\rm M}(b)}{b^4} S_b\omega_{h/b},\\
    \omega_h&=\sum_{b\mid d} b^{-4}S_b\omega^{\rm prim}_{h/b},\\
    \Omega_{h,m}&=\sum_{b\mid d}\frac{c_b(m)}{b^4}S_b\omega_{h/b}
                =\sum_{r\mid(d,m)} r^{-3} S_r\omega^{\rm prim}_{h/r},
       \qquad c_b(m)=\sum_{r\mid(b,m)}r\,\mu_{\rm M}(b/r).
 \end{split}                                                       \tag{D32}
\]
在 \(p_m=2\pi m/L,\ K_{m,h}(t;L)=\sum_{i:(m_{i,1},h_i)=(m,h)}e^{-tE_i}\) 的记号下，
\[
        \boxed{\displaystyle
          \frac{K_{m,h}(t;L)}{2\pi L}
                  = f_{\Omega_{h,m}}(p_m,t)+o(1)
                           \qquad(L\to\infty),}                   \tag{D33}
\]
对全部整数 \(m\) 及任一正紧时间段一致，其中
\(f_\omega(p,t)=2\int(r_a(p)+1/t)e^{-t r_a(p)}d\omega(a)\)。
等价地，若 \(m\bmod d\) 固定且 \(p_m\to p\)，单格点谱以 \(2\pi L\) 除过后，弱极限是 (D27) 换入 \(\Omega_{h,m}\) 的表达式。这里不需另给无严格初值。

## 1　把长轴的余类和还原到单个格点

对固定 \(h\ne0\)，用[整数绕数 (W8)–(W9)](../physical-winding108/README.md)。给定 \(R\ge1\)，选素数 \(RL<q\le16RL\)，记
\[
 B(m)=\sum_{k\equiv m\ (q),\,g\equiv h\ (q)}K_{k,g}(t;L).
\]
在 \(t\) 固定正紧段上，原输入和换轴后的两份标记热权均为 \(O_R(L^2)\)。按 (W9) 各个非零分子的输出旁观余类互不相交，故 \(0\le K_{m,h}\le B(m)\le C_R L\)。单项上端可固定 \(R=1\)。又在 \(L=1\) 由[固定盒动量界 (W34)](../physical-winding108/CONE.md) 有 \(E_i(1)\ge c|m_i|\)。沿 \(1\to L\) 的保标记比较给 \(E_i(L)\ge c |m_i|/L\)。拿一半时间付此下端，得
\[
                         K_{m,h}(t;L)\le C L e^{-c'|m|/L}.       \tag{D34}
\]
因而在 \(|m|\le D L,\ R>2D+2\) 时
\[
      0\le (B(m)-K_{m,h})/L
                     \le C e^{-c''R}+o_R(1)\quad(L\to\infty).
\]
多出的 \(g\ne h\) 由[旁观二阶矩 (W22)](../physical-winding108/MOMENTS.md)支付，因 \(|g|_\infty\ge q-|h|_\infty\)，总权至多 \(C L^2/q^2\)。若 \(g=h\)，则 \(k=m+lq,\ l\ne0\)，用 (D34) 求和。这里的 \(o_R(1)\) 表示在固定 \(R\) 后送 \(L\to\infty\)。

若 \(m-m'=d\ell\)，取 \(v\in\mathbb Z^2,\ v\cdot h=d\)。在 (W9) 中各个输出余类上 \(ad\equiv v\cdot g\bmod q\)，所以
\[
     |B(m)-B(m')|/L\le \frac{2\pi|\ell||v|_1}{q^2L}
        \sum_{(k,g)\ne(0,0)} |g|_\infty K_{k,g}(L/q;qt)
                   \le C_{R,h}|\ell|/L .
\]
最后一步用 (W22) 与 Cauchy 不等式。故每个 \(m\bmod d\) 上的 \(K_{m,h}/(2\pi L)\) 按变量 \(p_m\) 具有局部一致收敛子列。可先给 \(B/(2\pi L)\) 的节点作线性插值，在每个固定整数 \(R,D\) 取共同子列，再送 \(R\to\infty\) 消去多计。沿时间变化用 (D34) 的稍短时间估计导数，(D34) 也控制实动量远尾。记 \(0\le r<d\) 各余类的连续极限为 \(f_{h,r}(p,t)\)。

## 2　真实分母在局部极限上留下全部频率

固定 \(b\mid d,\ (k,b)=1,\ s>0\)。选
\[
  q=L/(bs)+O_b(1),\quad kq\equiv-1\bmod b,\quad a=(kq+1)/b .
\]
此处 \(q\) 无需素数。\(a/q=k/b+1/(bq)\)，逆元是 \(b\bmod q\)。在 (W8) 中输出的旁观余类为 \(a h\equiv h/b\bmod q\)。输入输出均只保留指定精确旁观标记，误差 \(O_{b,t,s,h}(1)\) 用 (W22) 即够。除以 \(L^2\)，得到
\[
 \begin{split}
 \frac1d\sum_{r<d}e^{2\pi i k r/b}
            \int e^{isp} f_{h,r}(p,t)\,dp
   &=\left(\frac{t}{bs}\right)^2
                        \int e^{-bs E+ibt p}\,d\mu_{h/b}\\
   &=\frac1{b^2}\int e^{-bt E+ibs p}\,d\mu_{h/b}.                 \tag{D35}
 \end{split}
\]
左端节点间距 \(2\pi d/L\)。右端新时间 \(L/q\to bs\)，新空间 \(qt\) 和旧空间的比例趋于 \(t/(bs)\)，实际位移恰为 \(bt\)。末步用[径向关系 (D19)](THRESHOLD.md)。取 \(b=1\) 时令 \(k=0,a=1\)，同一推导成立。

将 \(k\) 在所有单位余类上相加，系数成为实数 \(c_b(r)\)。故也可由复共轭和连续性将等式延至所有实 \(s\)。若需单个 \(k\) 的负频率，把 \(s\) 换为 \(|s|\)，用 \(-k\) 再取共轭，右端在 \(p\) 上为偶即可。由 Fourier 唯一性和 \(f_{\omega_{h/b}}(p/b,bt)=b^{-1}f_{S_b\omega_{h/b}}(p,t)\)，(D35) 等价于
\[
              \frac1d\sum_{r<d}e^{2\pi i kr/b} f_{h,r}(p,t)
                           =b^{-4} f_{S_b\omega_{h/b}}(p,t).
\]
其中有一个 \(1/b\) 来自 Fourier 反演的频率换元。对 \(d\) 元循环群反演即得 (D33)，由唯一性不再需要取子列。

## 3　质量测度本身的符号

对每个余类，任意目标实 \(p\) 都可用 \(m\equiv r\bmod d\) 的 \(p_m\to p\) 逼近。(D34) 在各正时间的上端给有限窗紧性，故 (D33) 的热和对应的能量测度为正。取 \(r=1\bmod d\)，此时 \(\Omega_{h,m}=\omega_h^{\rm prim}\)。用[单点补篇 §2](POINT.md)的测试 \(\phi(E^2-p^2)/(2p)\) 再送 \(p\to+\infty\)，便有 \(\omega_h^{\rm prim}\ge0\)。有限 Möbius 反演给 (D32) 的第二行，第三行由 \(c_b(m)\) 的除数和展开。因而所有 \(\Omega_{h,m}\) 均为正测度。

若 \(\omega_h^{\rm prim}\ne0\)，则对任何固定 \(k\ge1\)，旁观动量 \(kh\)、纵动量取 \(k\) 的整数倍时，(D33) 的极限至少含 \(k^{-3} S_k\omega_h^{\rm prim}\) 所给出的整份曲线和连续能量部分。此式保留了原绕数的幂，但只给出除过长轴长度后的测度。把其中的系数直接当作整数重数会误用[第 108 轮 (W16)](../physical-winding108/README.md)。

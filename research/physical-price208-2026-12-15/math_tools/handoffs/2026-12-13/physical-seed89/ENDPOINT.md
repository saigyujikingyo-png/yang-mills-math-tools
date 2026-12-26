# 临界系数 \(3/4\) 也足够

承接[截断变化率 (83)–(88)](CLIPPED.md)。在同一张第二层实表上写
\[
 u=u_0e^x,\quad b(x)=u^4P(\infty,u,u,u),\quad
 I(x)=\int_0^x b(v)\,dv,\quad
 K(x)=\mathscr Z(u;u^3),\quad F(x)=\log K(x)+b(x).
\]
本页的压力充分条件不需预设 \(K(x)\) 的上端。
\[
    \boxed{\quad b(x)=O(1/x),\qquad
       \int_{x_0}^\infty \big(b(x)-3/(4x)\big)_+\,dx<\infty
          \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .\quad} \tag{89}
\]
这里 \(x_0>0\) 任意固定。特别地，充分大的 \(u\) 上只需
\[
           P(\infty,u,u,u)\le
                    \frac{3}{4 u^4\log(u/u_0)} .
\]
这是对原运行的真实动力学要求，目前未验证。
证明的要点是临界时每个固定对数区间只容纳有界数目的活跃热根，
而压力变化率若处处用足预算，这些根的极限必须具有连续密度。

## 一、若无隙，临界热秩只能线性增长

反设没有共同正隙。由 (83)、(84)、(89)，有
\[
 I(x)=\tfrac34\log x+O(1),\quad c x\le K(x)\le C x,\qquad
       \int_{x_0}^\infty |x b(x)-3/4|\,\frac{dx}{x}<\infty .
\]
最后一式因压力超出的正部已可积，差的原函数又有下界。
故 \(I(x)-\tfrac34\log x\) 实际收敛。

令
\[
 w_i=uE_i(u,u,u),\quad J=K M=\sum_i w_i e^{-w_i},
 \quad W_\delta=\sum_i e^{-(w_i-\delta)_+}.
\]
以下同时使用两个随 \(x\) 改动的截点
\(\delta=x^{-1/5},\ \eta=x^{-1/8}\)。
对 \(\rho=\delta,\eta\)，(86) 取 \(\alpha=\rho\)，
在 \(w_i>\rho\) 上仍有 \(-w_i'\le(2+C\rho)w_i\)。
可选固定的 \(C_0\) 使几乎处处有
\[
 D_\rho=(2+C_0\rho)J-W_\rho'
  \ \ge\ 2\sum_{w_i\le\rho}w_i e^{-w_i}
           +\sum_{w_i>\rho}e^{-w_i}|w_i'+2w_i|\ \ge0 .           \tag{90}
\]
逐项核对即可。对 \(d_i=w_i'+2w_i\ge-C\rho w_i\)，
右段热根给的差除以 \(e^{-w_i}\) 为
\((2+C_0\rho-2e^\rho)w_i+e^\rho d_i-e^\rho\rho'\)，
选 \(C_0\) 充分大就至少为 \(|d_i|\)。
在等值集合上截断函数几乎处处导数为零。
沿正紧区间，(R2) 两向和 \(g\) 的割线界给
\(|w_i'|\le C_{\rm loc}(1+w_i)\)，即由半时间的迹控制求导。
这也保证下文各截断和的局部绝对连续性。

由 \(K\le W_\rho\le e^\rho K\)，(79)、(90) 给
\[
     (2\log W_\rho+F)'=4b+O(\rho M)-2D_\rho/W_\rho .
\]
\(\int_1^\infty \rho M<\infty\) 由 (87) 后的分部积分。
又 \(2\log W_\rho+F-4I\) 有下界，所以
\[
      \int_1^\infty (D_\delta+D_\eta)\frac{dx}{x}<\infty,\qquad
                  K(x)/x\longrightarrow A\in(0,\infty).           \tag{91}
\]
这里及以下从 1 开始的费用只计充分大的 \(x\)，
有界区间可另选有限常数。第二式因为 \(3\log K-4I\)
与已收敛的 \(2\log W_\rho+F-4I\) 相差 \(o(1)\)。

## 二、选取平移区间并确定热能总量

有 \(\int_1^X J(x)\,dx/x=O(\log X)\)。
可选 \(x_n\to\infty\)，使在 \(x=x_n+t\) 的每个固定有界 \(t\) 区间上
\[
 D_\delta+D_\eta+|x b(x)-3/4|\to0\quad\text{于 }L^1,\qquad
                       \int J(x_n+t)\,dt=O_{\rm loc}(1).          \tag{92}
\]
例如对每个固定整数 \(n\)，在 \(2n+2\le x\le X\) 上按 \(dx/x\) 取平均。
前一组费用在 \(t\in[-n,n]\) 上的积分，其平均随 \(X\to\infty\) 趋零。
而 \(\int_{-n}^n e^{-|t|} J(x+t)\,dt\) 的平均有与 \(n\) 无关的固定上端，
因为 \(x+t\) 与 \(x\) 相差至多一半。
可使第一组积分小于 \(1/n\)，同时第二组不超过两倍统一上端。

在这些平移区间，\(W_\delta-K\to0\) 于 \(L^1_{\rm loc}\)。
事实上 \(w_i\le\eta\) 的差由常数倍
\(\sum_{w_i\le\eta}w_i e^{-w_i}\) 支付，使用 \(D_\eta\)。
其余由 \(C(\delta/\eta)J\) 支付。由 (91)、(92) 及 \(b=O(1/x)\)，
\[
 e^F-W_\delta\longrightarrow 3A/4,\qquad b e^F\longrightarrow3A/4
                                  \quad\text{于 }L^1_{\rm loc}.
\]
沿实变量 \(t\) 求分布导数，
\[
        (e^F-W_\delta)'=4b e^F-(4e^b+2+C_0\delta)J+D_\delta .
\]
左边趋零，故非负测度 \(J(x_n+t)\,dt\) 局部弱收敛到 \((A/2)\,dt\)。

## 三、保留每个热根的传输方向

考虑局部有限测度
\[
       d\mathcal M_n(t,w)=dt\sum_i w_i(x_n+t)e^{-w_i(x_n+t)}
                                            \delta_{w_i(x_n+t)}(dw).
\]
空间取 \(\mathbb R\times[0,\infty)\)，可取局部弱极限 \(\mathcal M\)。
先说明没有质量跑到 \(w=\infty\)。取光滑非减 \(h_L\)，
在 \([0,L]\) 为零，\([2L,\infty)\) 为一，且 \(0\le h_L'\le C/L\)，\(L>1\)。
令 \(G_L=\sum e^{-w_i}h_L(w_i)\le J/L\)。由 (90)
\[
        G_L'\ge2\sum_{w_i\ge2L} w_i e^{-w_i}
                          - C J/L-C D_\delta .
\]
这是将 \(w_i'\) 写成 \(-2w_i+d_i\) 后直接求导。
乘固定非负光滑紧支撑时间测试函数并分部积分，先送 \(n\to\infty\)，
再送 \(L\to\infty\)，得所需紧性。因此 \(\mathcal M\)
的时间边缘确为 \((A/2)\,dt\)。

对任意直到 \(w=0\) 光滑的紧支撑测试函数 \(f(t,w)\)，有
\[
       \int\left[\partial_t f-2w\partial_w f+(2w-2)f\right]
                                      d\mathcal M(t,w)=0 .        \tag{93}
\]
为包括零端，先在 \(\mathcal M_n\) 的测试中乘
\(\chi(w/\delta)\)，其中 \(\chi\) 在 \([0,1]\) 为零，在
\([2,\infty)\) 为一，光滑且取值于 \([0,1]\)。
对每一项 \(w_i e^{-w_i} f(t,w_i)\chi(w_i/\delta)\)
沿 \(t\) 求导积分。把 \(w_i'\) 换成 \(-2w_i\) 的误差至多
\(C_f\int D_\delta\)，因为求导后 \(w\chi'(w/\delta)/\delta\)
有界，且非零项均在 \(w>\delta\)。
截点自身的导数及 \(-2w\partial_w\) 落在 \(\chi\) 上的费用
由常数倍 \(\int_{w\le2\delta}d\mathcal M_n\) 支付，
也包括删去的测试区间。对充分大的 \(n\) 有 \(2\delta<\eta\)，
故 (90)、(92) 使这些费用都趋零，得到 (93)。

## 四、极限的连续密度与整数重数相冲突

令 \(z=w e^{2t}\)，在 (93) 用
\(f(t,w)=e^{2t+w}h(t,z)\)。沿 \(\partial_t-2w\partial_w\)
对指数因子求导恰好消掉 \(2w-2\)。
所以 \(e^{2t+w}d\mathcal M\) 在 \((t,z)\) 中等于 \(dt\,d\lambda(z)\)，
其中 \(\lambda\) 为某一局部有限正测度。
确实，对每个紧支撑 \(z\) 测试，时间分布导数为零，必为常数。
时间边缘已知，故 \(s=e^{-2t}\) 时
\[
                    s\int_0^\infty e^{-s z}\,d\lambda(z)=A/2 .
\]
先对几乎处处 \(s>0\) 成立，再由单调性与连续性推广到全部正数。
用 \(e^{-z}\) 加权后的幂矩唯一性，\(\lambda=(A/2)\,dz\)。

另一方面，能在 \(|t|\le1/10\) 碰到 \(1\le z\le2\)
的真实编号数有不依赖 \(n\) 的上端。
沿有序热支，用 (R2) 双向及 \(g\) 的割线费用，取 \(\tau=u/2\) 得
\(|w_i'|\le Cw_i+C b(x-\log2)\)。
所以每个这样的编号在整个 \([-1/5,1/5]\) 都处于
某一固定的 \(0<c\le w_i\le C'\) 内，先取 \(n\) 充分大即可。
每项对该时间段的 \(\int J\) 有固定正贡献，故由 (92) 得到编号数上端。
这些编号的 \(z_i(t)=e^{2t}w_i(x_n+t)\) 在该段的总变差分别至多
\[
           e^{2/5+C'}\int_{-1/5}^{1/5}D_\delta(x_n+t)\,dt=o(1).
\]
取子列后，该开矩形上的极限只可能支撑在有限多条 \(z=\text{常数}\)
的直线上。与 \(A>0\) 的连续密度矛盾。这证明了 (89)。

本证明不要求某个有限盒的真空单重。
若把真实整数重数改成任意正实权重，最后的编号数上端就会失去依据。

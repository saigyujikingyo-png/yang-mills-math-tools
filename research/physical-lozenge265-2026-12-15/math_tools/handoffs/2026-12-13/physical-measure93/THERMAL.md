# 四次根核的正时间反演

沿用 [POTENTIAL](POTENTIAL.md) 中的 \(a=jL,\ b=pL,\ F,\delta,\omega,\ D\)。
本页证明对充分大的 \(L\)
\[
     D(T^{-3})=\int_a^\infty e^{-T E(u)}\Phi(u)\,du,\qquad
     E(u)=\alpha u^{4/3},\quad \alpha=\frac3{4^{4/3}b^{1/3}},
     \quad\Phi(u)\ge c e^u/\sqrt u\quad (u>a).                     \tag{H1}
\]
上端可取 \(C e^u\) 于 \(u\ge a+1\)，在下端另有可积的平方根奇点。
\(E(a)=3j^{4/3}L/(4^{4/3}p^{1/3})\) 是严格谱下端。
这里对所有 \(T>0\) 同时反演。只检验有限阶的导数符号不足以代替 (H1)。

## 1　先不作解析修正

对任意 \(A\ge a\)，记 \(G_A(Y)\) 为 \(e^{-A z^{1/4}}/z\) 的拉普拉斯反演，
自变量 \(Y>0\)。有显式式子
\[
  G_A(Y)=\frac1\pi\int_0^\pi e^{-A^{4/3}Y^{-1/3}R(v)}\,dv,\qquad
  R(v)=\frac{\sin(3v/4)\,\sin(v/4)^{1/3}}{\sin(v)^{4/3}}.          \tag{H2}
\]
直接从竖线反演即可核对。把上半条竖线改到 \(z=r e^{iv}\)，其中
\(r^{3/4}=A\sin(v/4)/(Y\sin v)\)，下半条取共轭。此时
\(Yz-A z^{1/4}\) 虚部为零，实部为 (H2) 的负指数。
\(dz/z=d\log r+i\,dv\)，上下合并只留后一项。
换路前的竖线可取在新路最右点以右。半径 \(r(v)\) 单增至无穷，
大圆衔接弧上 \(\Re z\) 有固定上端，且 \(\Re z^{1/4}\ge |z|^{1/4}/\sqrt 2\)。
这也直接保证原竖线绝对可积。换路未越过原点。

令 \(U(v)=(R(v)/R(0))^{3/4}\)，其中 \(R(0)=3/4^{4/3}\)。
两个正弦比的对数导数均为正，因为 \(t\cot t\) 在 \(0<t<\pi\) 上递减。
所以 \(U\) 从 1 严格增加到无穷，内部导数严格为正。
在两端 \(U(v)=1+3v^2/32+O(v^4)\)，
\(U(v)\sim C/(\pi-v)\)，相应求导展开也成立。
记 \(dv/\pi\) 在 \(U\) 下的像密度为 \(W\)，则
\[
       \int_1^\infty W(s)\,ds=1,\quad
       W(s)\asymp(s-1)^{-1/2}\quad(1<s\le2),\quad
       W(s)=O(s^{-2})\quad(s\ge2).
\]
用同一 \(E(u)\) 作变量，(H2) 给
\[
                G_A(bT^{-3})
                    =\int_A^\infty e^{-T E(u)} w_A(u)\,du,\qquad
                w_A(u)=A^{-1}W(u/A)\,{\bf1}_{u>A}.               \tag{H3}
\]

令 \(D_A(y)\) 为 \(e^{A(1-z^{1/4})}/(z-1)\) 在 \(Y=by\) 处的反演。
因 \(G_A(0+)=0\)，有
\[
 D_A(T^{-3})=e^A\int_0^{b T^{-3}}e^{b T^{-3}-s}\,dG_A(s).
\]
把左边记为 \(f_A(T)\)，直接取导得
\[
              -f_A'(T)=3bT^{-4} f_A(T)
                         -e^A\frac{d}{dT}G_A(bT^{-3}).            \tag{H4}
\]
这里 \(f_A(\infty)=0\)。下文只需正核积分，无须分别估计负自变量的振荡 Wright 级数。

## 2　指数前因子的正方程

寻找 \(f_A(T)=\int_A^\infty e^{-T E(u)}\Phi_A(u)\,du\)。
用 \(T^{-4}=\int_0^\infty e^{-Tv}v^3\,dv/6\) 代入 (H4)，得到
\[
 \begin{split}
 \Phi_A(u)&= e^A w_A(u)+\int_A^u K(u,v)\Phi_A(v)\,dv,\\
 K(u,v)&=\frac b2\frac{E'(u)}{E(u)}(E(u)-E(v))^3
        =\frac9{128u}(u^{4/3}-v^{4/3})^3.                        \tag{H5}
 \end{split}
\]
以下直接解这个 Volterra 方程，再取拉普拉斯变换验证 (H4)。
置 \(k(x)=x^3/6\)。若 \(t=v/u\in[0,1)\)，则
\[
    \sqrt t\ \le\ \frac{K(u,v)}{k(u-v)}
       =\left[\frac{3(1-t^{4/3})}{4(1-t)}\right]^3\ \le1 .        \tag{H6}
\]
中括号为 \(s^{1/3}\) 在 \([t,1]\) 上的平均，取两点
\(s,1+t-s\) 的几何平均即可得下端。

对 (H5) 从正首项逐次代入。第 \(n\) 次核的上端为
\(k^{*n}(u-v)=(u-v)^{4n-1}/(4n-1)!\)，下端多一个相消后留下的 \(\sqrt{v/u}\)。
故级数在有界区间可积，且
\[
       \sum_{n\ge1}k^{*n}(x)=\frac{\sinh x-\sin x}2\le C e^x,
                \qquad \frac{\sinh x-\sin x}2\ge c e^x\quad(x\ge1).
\]
特别地，对 \(A\ge a\ge4\) 有统一估计
\[
  c e^u/\sqrt u \ \le\ \Phi_A(u)
          \ \le\ e^Aw_A(u)+C e^u\quad (u>A).                      \tag{H7}
\]
在 \(A<u\le A+2\) 用正首项作下界，在 \(u>A+2\) 对核和只积
\(A<v<A+1\) 并用 \(w_A(v)\ge c/\sqrt{A(v-A)}\) 即可。
这些估计允许任意 \(T>0\) 和任意固定阶数的求导。
因此正解的拉普拉斯变换满足 (H4) 及同一无穷端条件。
齐次解为 \(C e^{bT^{-3}}\)，在无穷端为零只能取 \(C=0\)，故确为所需 \(f_A\)。

## 3　允许右半平面上的有符号小修正

取 \(\omega<\omega_0<1\)。由 (P2) 的整条竖线估计，
\[
     F(w)=1+\int_0^\infty e^{-s w}h(s)\,ds\quad(\Re w>\omega_0),
          \qquad |h(s)|\le C e^{-\delta L} e^{\omega_0 s}.        \tag{H8}
\]
具体地 \(h(s)\) 用 \(\Re w=\omega_0\) 上
\(e^{sw}(F(w)-1)\) 的向上积分除以 \(2\pi i\) 定义。先对 \(s>0\) 绝对取模即得估计，
代回并交换积分后由右半平面 Cauchy 公式得等式。实对称性给 \(h\) 为实数。

暂不除以 \(F(1)\)。对 (P1) 乘开 (H8)，待反演量为
\[
      D_a(y)+\int_0^\infty e^{-s} h(s)D_{a+s}(y)\,ds .             \tag{H9}
\]
在空间拉普拉斯参数 \(z>1\) 处用各 \(D_A\ge0\) 和 (H8) 即得绝对换序。
在固定正 \(y\) 的有界段也可直接用 (H2) 和
\(D_A(y)\le e^{A+by}G_A(by)\)，指数 \(A^{4/3}\) 足以支付。
因此由拉普拉斯唯一性 (H9) 等于 \(F(1)D(y)\)。
再代 (H7)，把 \(\Phi_A\) 在 \(u<A\) 处补零。
(H9) 在 \(y=T^{-3}\) 的热密度为 \(\Phi_a(u)+\Psi(u)\)，
\[
       \Psi(u)=\int_0^{u-a}e^{-s} h(s)\Phi_{a+s}(u)\,ds.
\]
上述交换也对热谱成立，可先用 \(|h|\) 和正谱作 Tonelli 换序。
同一核 (H5) 给
\[
     \Psi(u)=R_1(u)+\int_a^u K(u,v)\Psi(v)\,dv,\qquad
     |R_1(u)|\le C e^{-\delta L}e^u e^{-(1-\omega_0)(u-a)} .       \tag{H10}
\]
因为首项为 \(R_1(u)=e^a\int_0^{u-a} h(s)w_{a+s}(u)\,ds\)，而
\(\int_a^u w_A(u)\,dA=\int_1^{u/a}W(r)\,dr/r\le1\)。
只用上端核和会得到 \(O(e^{-\delta L}e^u)\)，与 (H7) 比仍多 \(\sqrt u\)，不能直接在无界热谱上断言正性。

## 4　在所有热能量上控制相对误差

令 \(Y(u)=|\Psi(u)|/\Phi_a(u)\)，
\[
     d\Pi_u(v)={\bf1}_{a<v<u}\,
            K(u,v)\Phi_a(v)\,dv/\Phi_a(u).
\]
这是总质量 \(1-e^aw_a(u)/\Phi_a(u)\) 的次概率。
由 (H7)、(H10)
\[
       Y(u)\le C e^{-\delta L}\sqrt u\,e^{-(1-\omega_0)(u-a)}
                           +\int Y(v)\,d\Pi_u(v).                \tag{H11}
\]
在各单位区间 \(I_n=(a+n,a+n+1]\)，\(n\ge0\) 上有
\[
                \Pi_u(I_n)\le1-c/\sqrt{a+n+1}\qquad (u\in I_n). \tag{H12}
\]
对 \(n=0,1\) 用 (H7) 的上端和 \(w_a(u)\ge c/\sqrt a\) 给首项份额下端。
对 \(n\ge2\) 在 \([u-2,u-1]\) 积分，整段在本区间以前。
其上 \(K\ge c\)，\(\Phi_a(v)\ge c e^u/\sqrt u\)，而 \(\Phi_a(u)\le C e^u\)，得 (H12)。

取 \(Y\) 在各区间的上确界，局部有限性由 (H7)、(H10) 和上核和保证。
若前 \(n\) 段上界为 \(Y_*\)，第 \(n\) 段的上确界超过 \(Y_*\)，
则 (H11) 中的积分至多为 \(Y_*\) 加本次增量乘 (H12) 右边。
首段用 \(Y_*=0\)。移项知每次增量至多
\[
         C e^{-\delta L}(a+n+1)e^{-(1-\omega_0)n}.
\]
求和得到 \(\sup_{u>a}Y(u)\le C(a+1)e^{-\delta L}=o(1)\)。
最后除以 \(F(1)=1+O(e^{-\delta L})\)，(H1) 得证。


# 单位叉积算子每个方向的动能下端

取
\[
 h=-\tfrac12\Delta_{\mathbb R^9}+\tfrac12\sum_{j<k}|x_j\times x_k|^2,
 \qquad K_i=-\tfrac12\Delta_{x_i},\qquad
 P_E=\mathbf1_{\{E\}}(h).
\]
下列不等式在全部本征空间成立，不需要旋转不可约性或无重谱。
\[
 \boxed{\qquad E\ge6\quad\Longrightarrow\quad
             P_E K_iP_E\succeq\tfrac{23}{25}P_E
                         \qquad(i=1,2,3).\qquad}                    \tag{D1}
\]
在颜色单态空间上，[第 72 轮谱序](../small-numeric72/README.md) 给
\(E_0<4.11671973489,\ E_1>6.0144991505\)。真空由正性唯一，旋转对称及伸缩给真空每一轴的动能为 \(2E_0/9<183/200\)。因此对每个激发本征空间，
\[
   P_E\left(K_i-\tfrac{2E_0}{9}I\right)P_E
                  \succeq\tfrac1{200} P_E .                         \tag{D2}
\]
换用李括号 \(\lambda x\times y\) 的度量，取 \(x_i=\lambda^{-1/3} y_i\) 便将 \(h,K_i\) 同时乘 \(\lambda^{2/3}\)。基本 \(SU(2)\) 的单位虚四元数有 \(\lambda=2\)。

## 1　只在另两列作加权伸缩

固定 \(i\)，以 \(z=x_i,\ Y=(x_j,x_k)\in\mathbb R^6\) 写
\[
 r=|Y|,\quad w=4|x_j\times x_k|^2/r^4\in[0,1],\quad
 W=r^4w/8,\quad V=\tfrac12(|z\times x_j|^2+|z\times x_k|^2).
\]
用同一个 \(h\) 的任意单位本征态 \(\psi\)，以尖括号表示期望。单独伸缩 \(z\) 得
\(\langle K_i\rangle=\langle V\rangle\)，记共同值为 \(q\)。

给定下文明确选取的实函数 \(f(r)\)，记
\(\chi=f+r f'\)，\(\Delta_r=\partial_r^2+5r^{-1}\partial_r\)。向量场 \(f(r)Y\) 的径向导数为 \(\chi\)，切向导数为 \(f\)，散度为 \(5f+\chi\)。
在本征态上取相应对称一阶算子的交换子，分部积分即得
\[
 \int\left(\chi|\nabla_Y\psi|^2+
              \tfrac{f-\chi}{r^2}|\nabla_{S^5}\psi|^2\right)
       -\tfrac14\langle\Delta_r(5f+\chi)\rangle
              =\langle f(4W+2V)\rangle .
\]
对本征方程另乘 \(\chi\bar\psi\) 取实部，
\[
 E\langle\chi\rangle
   =\tfrac12\int\chi|\nabla_Y\psi|^2-\tfrac14\langle\Delta_r\chi\rangle
               +\langle\chi(K_i+V+W)\rangle .
\]
两式消去径向动能。置
\[
 \tau=1/E,\quad a=1/2,\quad b=25/23-a,\quad
 A=a-\tau\chi,\qquad B=b-\tau(f+\chi).
\]
由于 \(K_i\) 只作用于 \(z\)，得到
\[
 \begin{split}
 (a+b)q={}&\left\langle
 \chi-\tfrac{\tau}{8}\Delta_r(5f-\chi)-\tau(2f+\chi)W
                        +A K_i+B V\right\rangle\\
       &+\frac{\tau}2\int\frac{f-\chi}{r^2}|\nabla_{S^5}\psi|^2 .
 \end{split}                                                        \tag{D3}
\]
下文 \(f\) 在半轴上光滑，至多线性增长，\(r=0\) 处上式至多有 \(O(r^{-1})\) 的系数奇性。本征态的任意多项式矩与导数足以作截断。可用 [第 72 轮伸缩和预解的正则性](../spatial-shape72/REDUCE.md)，或者由 \(h\succeq\sqrt2 |x|\) 及带多项式权的本征方程逐次得到。后一型界来自对每列固定另两列的振子下界并取合适的动能分配，见下段。原点附近可先令 \(f\) 的非恒定部分在 \(r<\varepsilon\) 消失，过渡带三次导数为 \(O(\varepsilon^{-2})\)。以六维球壳体积估计，全部附加项趋零。

## 2　法向振子与角向平方

给定 \(Y\)，记 \(3\times2\) 矩阵 \((x_j,x_k)\) 的奇异值为 \(\sigma_1,\sigma_2\)。法向 \(z\) 上的 \(V\) 是半个二次型，频率为 \(r,\sigma_1,\sigma_2\)。若 \(A,B\ge0\)，一维振子平方完成给
\[
   A K_i+B V\succeq r\sqrt{AB}\,H(w),\qquad
 H(w)=\tfrac12(1+\sqrt{1+\sqrt w}).
\]
即使某一频率为零，此下界仍成立。取 \(A=1,\ B=1/2\) 再对三轴相加给
\(h\succeq\sum_i\sqrt{|x_j|^2+|x_k|^2}/\sqrt2\)。
因 \(\sqrt{|x_j|^2+|x_k|^2}\ge (|x_j|^2+|x_k|^2)/|x|\)，相加得前述线性下端。

令
\[
       h_1=1207/1000,\qquad d_*=118/1000 .
\]
有 \(H(w)\ge (1-w)+h_1w+d_*w(1-w)\)。事实上 \(H'''>0\) 于 \(0<w\le1\)。在 \(\varepsilon,1,1\) 作二次 Hermite 插值，其余项符号由 \((w-\varepsilon)(w-1)^2\) 给出。取 \(\varepsilon\downarrow0\) 后，二次项的两个系数分别是 \(H(1)=(1+\sqrt2)/2>h_1\) 和 \(H(1)-1-H'(1)=(\sqrt2-1)/2-1/(8\sqrt2)>d_*\)。

另一方面，令 \(U=|x_j\times x_k|^2\)。有
\(\Delta_Y U=4r^2,\ |\nabla_Y U|^2=4r^2 U\)，从而在 \(S^5\) 上
\[
           \Delta_S w=16(1-2w),\qquad
               |\nabla_S w|^2=16w(1-w).
\]
对 \(r,z\) 固定，展开
\(\|\nabla_S\psi+\gamma\psi\nabla_S w\|^2\ge0\)，可用任意 \(\gamma=\gamma(r)\)。若 \(f'\le0\)，(D3) 最后一项的下界是在期望内加上
\(T[\gamma(1-2w)-\gamma^2 w(1-w)]\)，其中
\(T=8\tau(f-\chi)/r^2=-8\tau f'/r\ge0\)。

写 \(g=\sqrt{AB}\)，并置
\[
 \begin{split}
 e_0&=\chi-\tau\,\Delta_r(5f-\chi)/8 +r g-1,\\
 e_1&=\chi-\tau\,\Delta_r(5f-\chi)/8 +h_1r g-1
                                 -\tau(2f+\chi)r^4/8,\\
 S&=\sqrt{d_*\,T\,r g}.
 \end{split}                                                        \tag{D4}
\]
若对所有 \(r>0\) 有
\[
    f'\le0,\quad A,B>0,\quad
    e_0+e_1\ge0,\quad e_0+S\ge0,\quad e_1+S\ge0 ,                     \tag{D5}
\]
则 \((a+b)q\ge1\)。确实，(D3) 减去一后被积的下端为
\[
 (1-w)(e_0+T\gamma)+w(e_1-T\gamma)
                 +w(1-w)(d_*r g-T\gamma^2).
\]
若两端均非负，取 \(\gamma=0\)。若 \(e_0<0\) 取 \(\gamma=-e_0/T\)，若 \(e_1<0\) 取 \(\gamma=e_1/T\)。此时由 (D5) 必有 \(T>0\)，且三项均非负。平方完成只在角变量作，故无需对 \(\gamma\) 微分。

## 3　只验两个能量端点

对每个 \(r>0\)，\(A,B,T\) 是 \(\tau\) 的仿射函数。几何平均在非负象限上凹且对两个变量单调，故 \(g\) 和 \(S\) 对 \(\tau\) 都凹。于是 (D5) 只需在 \(\tau=0,1/6\) 验证。
令 \(t=r/(1+r),\ z_*=1-t\)，本节简记 \(z=z_*\)，与前述法向列区分。取
\[
 f(r)=\frac{1012-188t-1392t^2+7879t^3-27584t^4+42250t^5-24331t^6}{1000}
                        -\frac r{50}.
                                                                    \tag{D6}
\]
以下全是单变量多项式。撇号作用于 \(t\)，定义
\[
 F=zf,\quad P=zF'+F,\quad C=F+tP,\quad
 D=15P+tz(2t-3)P'-t^2z^2P'' .
\]
则 \(\partial_r f=P,\ \chi=C/z\)，
\(\Delta_r(5f-\chi)=15(\partial_r f)/r-3\partial_r^2 f-r\partial_r^3 f=zD/t\)。

在 \(\tau=0\)，只须
\[
       U=C+t\sqrt{ab}-z\ge0,\qquad -P\ge0 .
\]
因为此时 \(e_1\ge e_0\) 且 \(S=0\)。在 \(\tau=1/6\)，置
\[
 \begin{split}
  A_*&=az-C/6,\qquad B_*=bz-(C+F)/6,\qquad G=\sqrt{A_*B_*},\\
  X&=tz(C-z)-z^3D/48,\qquad
  Y=z^3 X-t^5(2F+C)/48,\qquad J=\sqrt{-8d_* P G z/6}.
 \end{split}
\]
这里 \(G=z g\)。把 \(e_0+S,\ e_1+S,\ e_0+e_1\) 分别乘 \(t z^2,\ t z^5,\ t z^5\)，得到三份须证非负的式子
\[
 \begin{split}
 &X+t^2G+t z J,\\
 &Y+h_1 t^2 z^3 G+t z^4 J,\\
 &z^3X+Y+(1+h_1)t^2 z^3 G .
 \end{split}                                                        \tag{D7}
\]
这些公式也给出只涉及整数和开方下界的有限证书。

## 4　有理证书

[direction.py](direction.py) 从 (D6) 的整数直接构造上述多项式。在每个二分子区间上用 Bernstein 系数的最小值作下端。若 \(p(t)=\sum_{k=0}^n c_k t^k\)，在 \([0,1]\) 上的第 \(j\) 个系数是
\(\sum_{k\le j}\binom jk c_k/\binom nk\)，由二项式展开得到。反复将相邻系数取半和，所得三角阵的两条外边分别给出左右半区间的 Bernstein 系数。这一分割规则由同一个二项式展开或逐层仿射插值可证。

脚本先验 \(-P,A_*,B_*,U\) 下端严格为正。以这些下端和 \(z\) 的下端计算 \(G,J\) 的下端。每次正平方根向下取到 \(10^{-18}\) 的格，用整数平方根实现。对 (D7) 的 \(X,Y,z^3X+Y\) 分别使用未拆开的多项式下端，其余均为非负因子。若还不能证明正性就二分。重放共 366 个终止子区间，最大深度 12，全部测试的缩放后最小下端大于 \(8.79\cdot10^{-8}\)。两能量端点的验证均为有理判断。

于是 (D5) 在 \(0\le \tau\le1/6\) 成立，(D3) 给
\(q\ge1/(a+b)=23/25\)。证明对本征空间内每个单位向量同时适用，故得 (D1) 的算子不等式。

# 指数积分可直接保留当前热秩

沿用[单立方核查](CUBE.md)及[原实区间 (19)](../physical-bulk108/RATIO.md)的上游条件。固定 \(u=u_0e^x,\ x\ge0\)，空间 \(u^3\)，热时间单位 \(u/2\)。本篇不要求 \(Q\) 有界，不使用绕数或 \(b_n\to0\)。记
\[
 X=K_1^2/K_2,\quad h=\log X,\quad
 \delta=1-K_{3/2}^2/(K_1K_2),\qquad D=K_1K_3/K_2^2-1.
\]

**条件定理。** 若无严格初值，存在一个与区间无关的常数 \(C\)，对 \(0\le a<b\) 有
\[
 \boxed{\quad
  \int_a^b\frac{dx}{X(x)}
   \le C\left[\frac{1+h(a)}{X(a)}+\frac{1+h(b)}{X(b)}
                          +\int_a^b\delta(x)\,dx\right]. \quad} \tag{I1}
\]
因此任取连续正的非增权 \(w\) 和 \(V=\delta\) 或 \(D\)，都有
\[
 \boxed{\quad
      \int_0^\infty \frac{w(x)}{X(x)}
          \exp\!\left(-\int_0^x w(z)V(z)\,dz\right)dx<\infty .
       \quad} \tag{I2}
\]
这加强[原作用 (13)](../physical-bulk108/ACTION.md)。可在每个终点直接积分有符号作用差，免去历史最大值。例如固定 \(\theta>0\) 时，若集合
\[
    \left\{x\ge1:\ \log X(x)+\theta\int_0^x\delta
                                      \le \log x+C_0\right\}
\]
对 \(dx/x\) 有无穷测度，已足以给严格初值和经[原相接口](../physical-roofaudit100/BRIDGE.md)的共同正隙。此处保留 (I1) 的两端费用。[只付左端的变式 (J1)](INTERVAL.md)使用略长时长读取左端。

## 1　把任意段下界用于可变权

写 \(g(x)=\log(1+X\delta)\)。[可变时长 (19)](../physical-bulk108/RATIO.md)取固定比例 \(1/2\)，再用[同谱比较 (A3)–(A6)](../physical-prefixaudit107/README.md)，给所有子段
\[
                y-x\le C_0\big[1+h(x)+\int_x^y g\big].
\]
也可只用[立方 (1)](../physical-bulk108/CUBE.md)。若此式失败，在反例区间舍去首段 \(\log 2\)，取任意固定相位的二进网格，第一个网格点的长度比起点介于 2 和 4。由[伸长 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md)三次，网格首点的 \(\log X\) 至多是起点的固定倍数。各相位分别用 (1)，将费用除以段长后下极限严格正，对相位用 Fatou 即矛盾。

在固定 \([a,b]\) 上置
\[
 D_0(x)=x-C_0\int_a^x g,\qquad
 U(x)=\max_{x\le y\le b}D_0(y)-D_0(x).
\]
则 \(0\le U(x)\le C_0(1+h(x))\)，且 \(D_0+U\) 非增。对任意非负绝对连续 \(f\)，有 \(\int f\,dD_0\le-\int f\,dU\)。分部积分，用 \(U(b)=0\)，得
\[
         \int_a^b f\le C_0\left[\int_a^b fg+
           (1+h(a))f(a)+\int_a^b (1+h)(f')_+\right]. \tag{I3}
\]
这里 \(U\) 仅是证明中有限段上的辅助函数，最终读数中无最大值。

## 2　用四次多项式平滑计数

取 \(\omega_i=u E_i/2,\ k=K_1/K_2,\ y_i=k e^{-\omega_i}\)，有
\[
 \sum_i y_i=\sum_i y_i^2=X,\qquad
 \sum_i y_i(1-\sqrt{y_i})^2=2X(1-\sqrt{1-\delta})\le2X\delta .
\]
由[立方换轴熵 (41)、(45)](../physical-thermalflow106/RECORD.md)，几乎处处
\[
 h'\le6h,\qquad (\log y_i)'\le h'/2+6h-5\log y_i .
\]
两式只涉及原实表的有序谱。尤其第二式先消去全部实支共享的漂移。定义
\[
 F(y)=
 \begin{cases}
  6y^2-8y^3+3y^4,&0\le y\le1,\\
  1,&y\ge1,
 \end{cases}
 \qquad S=\sum_iF(y_i),\qquad T=\max(S,X/2),\qquad z=\log T .
\]
这是[热秩权函数 (30)–(31)](../physical-thermalflow106/STAR.md)的一种多项式选择。\(F'(y)=12y(1-y)^2\) 于 \(y\le1\)，且
\[
 F(y)-(2y-y^2)=
 \begin{cases}
 y(1-y)^2(3y-2),&0\le y\le1,\\
 (1-y)^2,&y\ge1 .
 \end{cases}
\]
绝对值至多 \(8y(1-\sqrt y)^2\)。故 \(|S-X|\le16X\delta\)。又 \(F(k)=1,\ 0\le F(y)\le 3y\)，所以
\[
                  1\le T,\qquad X/2\le T\le3X.
\]
在每个固定实紧段，逐项微分由[原谱速度 (28)](../physical-thermalflow106/STAR.md)和较短正时间控制。具体地，\(d=\log k\) 局部绝对连续且导数局部本质有界，有序根的 \(|\omega_i'|\le C_I(1+\omega_i)\)，故逐项绝对导数之和局部可积，上端为 \(C_I\sum y_i(1+\omega_i)\)。取有限和后通过积分即可。

在 \(S\) 这一分支，利用 \(y|\log y|\le1\) 于 \(0<y\le1\)，有
\[
   S'\le12\sum_{y_i<1}y_i^2(1-y_i)^2(9h+5|\log y_i|)
                   \le C(1+h)X\delta .
\]
在 \(X/2>S\) 时 \(\delta\ge1/32\)，故 \(h'\le6h\) 也给同一量级的上端。等值集两导数几乎处处相同。于是
\[
                  (z')_+\le C(1+h)\delta. \tag{I4}
\]
没有给 \(h'\) 的负部强定上界。四次多项式的导数在 1 二阶消失且在零点消失，后一个消失因子支付了高能根的 \(|\log y|\)。

## 3　支付权重的正变差

在 (I3) 取 \(f=T^{-1}=e^{-z}\)。因 \(g\le X\delta\)，有 \(fg\le2\delta\)。而 \(1+h\asymp1+z\)，故
\[
 \begin{split}
 \int_a^b (1+h)(f')_+
  &\le C \int_a^b (1+z)e^{-z}(-z')_+\\
  &\le C(2+z(b))e^{-z(b)}
                   +C\int_a^b(1+z)e^{-z}(z')_+\\
  &\le C'\frac{1+h(b)}{X(b)}+C'\int_a^b\delta .
 \end{split}
\]
第二行用原函数 \((2+z)e^{-z}\)，第三行用 (I4) 及 \(\sup_{h\ge0}(1+h)^2e^{-h}<\infty\)。这就证明 (I1)。

因为 \((1+h)e^{-h}\le1\)，在任意子段有 \(\int 1/X\le C(1+\int\delta)\)。对 \(V=\delta,D\)，均有 \(V\ge\delta\)，后者由
\(\delta=\operatorname{Var}_{y/X}\sqrt y\le\mathbb E_{y/X}(1-\sqrt y)^2\le D\) 得到。令 \(A(x)=\int_0^x wV\)，对非增权 \(w e^{-A}\) 分部积分，即得
\[
   \int_0^Y\frac{w e^{-A}}{X}
       \le C\left[w(0)+\int_0^Y w e^{-A}V\right]\le C(w(0)+1).
\]
故 (I2) 成立。更一般地，若 \(w\ge0\) 连续且局部有界变差，则右侧再付 \(C\int_0^Y e^{-A}d w_+\) 即可，其中 \(d w_+\) 是 \(dw\) 的正变差。确实正权函数的每个上水平集按区间分解，在每段使用 (I1) 并按层积分，区间起点的总费用至多为该权的起点值及正变差之和。也可直接把 (I3) 的 \(D_0\) 换成 \(\int_0^x(1/X-CV)\)，此时 \(U\le C\)。

## 4　原面作用读法和范围

在 [ACTION (15)](../physical-bulk108/ACTION.md) 的同一格上，用 \(t=2\)，\(V_{\rm raw}\) 可取 \(D_{\rm raw}\) 或 \(\delta_{\rm raw}\)。对每个固定 \(x\)，
\[
 B_0(x)=\lim_{\rm orig}\int_0^x(wV_{\rm raw}-2C_{2,\rm raw})
                =\int_0^x wV+h(x)-h(0).
\]
故 (I2) 等价于 \(\int_0^\infty w e^{-B_0}<\infty\)。不用对 \(x\) 之前的原函数取上确界。取 \(t=3/2\) 时把 \(2C_2\) 换成 \(3C_{3/2}\)，原函数相应改用 \(H_{3/2}\ge h\)，仍有相同的有限性要求。这里只在固定紧段上取原函数的一致极限。

**带符号的平方误差。** 在[局部作用 (8)–(13)](../physical-masslower105/LOCAL.md)的同一格上，取 \(0\le\eta<1,\ v=w/(1-\eta)\)，定义
\[
 {\cal A}_0(x)=\underline{\lim}_{\rm orig}
        \int_0^x v\left[\|R_2-\Psi/v\|^2-\eta D_{\rm raw}\right]dz .
\]
不取正部。展开被积式，所得恰为 \(w D_{\rm raw}-2C_{2,\rm raw}+\|\Psi\|^2/v\)。所以 \(\mathcal A_0(x)\ge B_0(x)\) 在 \(V=D\) 时成立，负项的积分有有限极限。由 (I2) 得
\[
                    \int_0^\infty w e^{-\mathcal A_0}<\infty . \tag{I5}
\]
这样可保留不同尺度上平方误差与基准费用的相消。另取 \(R_{3/2}\) 时有 \(\|R_{3/2}\|^2=\delta_{\rm raw}/(1-\delta_{\rm raw})\)。把方括号改成
\(\|R_{3/2}-3\Psi/(2v)\|^2-\eta\|R_{3/2}\|^2\)，展开后线性项为 \(-3C_{3/2,\rm raw}\)，第一项 \(w\|R_{3/2}\|^2\ge w\delta_{\rm raw}\)，仍有 (I5)。

若 \(X,\delta\) 均为严格正的常数，则 (I2) 的积分至多 \(1/(X\delta)\)，所以仅知一次作用差为零仍不够。未在原运行上得到所需发散。

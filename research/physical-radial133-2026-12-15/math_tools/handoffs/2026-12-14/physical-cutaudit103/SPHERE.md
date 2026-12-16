# 任意外场下单位三球的尖锐单边常数

以下推导只用球面对称和一元微积分。用单位四元数的**弦距**，不能把它换成球面测地距离。令 \(\mu\) 是 \(S^3\) 的概率面积，\(d\mu_h=e^{h\cdot x}d\mu/Z(h)\)。对一切 \(h\in\mathbb R^4\)、单位 \(a\) 和弦距 1-Lipschitz 实函数 \(f\)，有
\[
 \boxed{\quad |\operatorname{Cov}_{\mu_h}(f,a\cdot X)|\le1/4.\quad}       \tag{A1}
\]
在 \(h=0,f(x)=a\cdot x\) 取等。沿外场线段积分，可得
\(\left|E_{\mu_h} f-E_{\mu_{h'}} f\right|\le |h-h'|/4\)。
结论用在 [UPPER](UPPER.md) 的条件期望迭代，不需要假设最优耦合可微。

## 1　径向带符号积分

写 \(T=a\cdot X\)。先证在 \(0\le R\le4/3\) 时
\[
 E_\mu [\{T+R(T^2-1/4)\} f(X)]
                      \le 1/4+R^2/128.                           \tag{A2}
\]
负 \(R\) 用 \(X\mapsto-X,\ f\mapsto-f(-X)\)，绝对值另用 \(-f\)。
记 \(g(t)=t+R(t^2-1/4)\)，\(T\) 的密度为 \(w(t)=2\sqrt{1-t^2}/\pi\)。
上尾积分恰为
\[
 F(t)=\int_t^1 g(v)w(v)dv
      ={2\over3\pi}(1-t^2)^{3/2}(1+\alpha t),\qquad
                             \alpha=3R/4.
\]
它从零先增后减至零，因 \(g\) 在开区间仅有一个变号点。
对 \(0<z<\max F\)，取两根 \(u<t,\ F(u)=F(t)=z\)。
以相同的 \(n\in S^2\subset a^\perp\) 对应
\(x_v=va+\sqrt{1-v^2}\,n\)。在两个单调段分别换元，(A2) 左侧是
\(\int_0^{\max F}E_n[f(x_t)-f(x_u)]\,dz\)。同样
\(\int(t-u)dz=E[Tg(T)]=1/4\)。

写 \(\arcsin t=\delta+\eta,\ \arcsin u=\delta-\eta\)。由等尾关系，
\(\cos(\delta-\eta)\ge\cos(\delta+\eta)\)，所以 \(\delta\ge0,\eta>0\)。
现证 \(\tan\delta\le R/4\)。若 \(\delta=0\) 已足。否则令
\(y=\tan\delta,\ v=y^2\tan^2\eta\in(0,1)\)。将
\[
 \cos^3(\delta+\eta)(1+\alpha\sin(\delta+\eta))
 =\cos^3(\delta-\eta)(1+\alpha\sin(\delta-\eta))
\]
展开，并约去正因子，得到
\[
 \alpha={(3+v)\sqrt{(1+y^2)(y^2+v)}
                     \over 1-3y^2+(3-y^2)v}.                       \tag{A3}
\]
分母为正，故 \(y^2<1\)。固定 \(y\)，右侧在分母为正的区间内关于 \(v\) 的导数符号由
\[
              3(1-v)^2-y^2(v^2+6v+25)
\]
给出，可直接作对数微分。这个多项式递减，所以最小值只能在两端取到或逼近。
右端 \(v=1\) 的值为 \((1+y^2)/(1-y^2)>1\)。若左端分母趋零，该端为正无穷，与 \(\alpha\le1\) 不相容。因此 \(y^2<1/3\)，且
\(\alpha\ge 3y\sqrt{1+y^2}/(1-3y^2)\ge3y\)。
从而
\[
 |x_t-x_u|=(t-u)/\cos\delta
        \le (t-u)(1+R^2/32).
\]
按 \(z\) 积分得 (A2)。

## 2　常数项和一次项一起付

取 \(X,Y\) 独立为 \(\mu\)，\(S=X+Y,\ D=X-Y\)，并令
\[
 b_1={1\over50},\quad b_2={59\over10000},\qquad
 H_\parallel=a\cdot H,\quad H_\perp=H-H_\parallel a .
\]
当 \(|H|\le4/5\) 时，
\[
 E[(a\cdot D) f(X)(1+H\cdot S)]
            \le 1/4+b_1 H_\parallel^2+b_2|H_\perp|^2 .            \tag{A4}
\]
先对 \(Y\) 积分，左侧化为
\[
 E_\mu f(X)\{T(1+H_\perp\cdot X)+H_\parallel(T^2-1/4)\}.
\]
写 \(b=|H_\perp|\)。从 \(T\) 的系数拆下 \(b+H_\perp\cdot X\ge0\)。这部分在垂直于 \(a\) 的超平面的反射下不变，用
\(|f(X)-f(X-2Ta)|\le2|T|\)，只须付 \(E T^2(b+H_\perp\cdot X)=b/4\)。
余项用 (A2)，因
\[
 H_\parallel^2\le 16/25-b^2\le(16/9)(1-b)^2.
\]
得总上端 \(1/4+H_\parallel^2/[128(1-b)]\)。
在 \(b\le3/5\) 时后一系数不超过 \(b_1\)。
余下两个区间 \([l,u]=[3/5,7/10],[7/10,4/5]\) 各自满足
\[
 \left({1\over128(1-u)}-b_1\right)(16/25-l^2)<b_2 l^2 .
\]
这就证明 (A4)。

## 3　余下的正权

给 \(S\) 后，\(D\) 在 \(S^\perp\) 上半径 \(\sqrt{4-|S|^2}\) 的球面均匀。
记 \(n=S/|S|\)。将 \(D\) 沿 \(a\) 在 \(S^\perp\) 上投影的单位方向 \(v\) 作镜像，
则 \(a\cdot D\) 变号，\(X=(S+D)/2\) 的移动弦长恰为 \(|v\cdot D|\)。
投影为零时贡献为零。由三维球面的二阶矩，
\[
 E[(a\cdot D)f(X)\mid S]\le
       B(S)={4-|S|^2\over6}\sqrt{1-(a\cdot n)^2}.                 \tag{A5}
\]
这个估计可乘任意依赖 \(S\) 的非负权。它单独用于常数项会损失精度。

写 \(r=|h|\)，\(h_\parallel,h_\perp\) 按上节定义。方向 \(n\) 均匀，独立于
\(U=|S|^2/4=(1+X\cdot Y)/2\)，后者密度正比于 \(\sqrt{U(1-U)}\)。
因此乘 \((h\cdot S)^{2k}\) 归一后，径向因子 \((4-|S|^2)/6\) 的均值为 \(1/(3+k)\)。
在 \(k\ge2\) 时仅用它小于 \(1/4\)。在 \(k=0\) 时 \(E B=8/(9\pi)\)。
在 \(k=1\) 时 \(E(h\cdot S)^2/2=r^2/4\)，
\[
 E[B(S)(h\cdot S)^2/2]
     ={1\over4}\left({8\over15\pi} h_\parallel^2
                  +{32\over45\pi}|h_\perp|^2\right).
\]
例如方向平均的两个加权比值是
\(4E[T^2\sqrt{1-T^2}],\ (4/3)E[(1-T^2)^{3/2}]\)，再乘径向系数 \(1/4\)。
奇数次对 \(B\) 的积分为零。以 \(D_0=8/(9\pi)-1/4<33/1000\)，利用
\(\pi>3141/1000\) 验两个余量，即有
\[
 E[B e^{h\cdot S}]
 \le {Z(h)^2\over4}+D_0-b_1h_\parallel^2-b_2|h_\perp|^2.           \tag{A6}
\]

取 \(x=\max(1,5r/4),\ H=h/x,\ c=xe^{1-x}\)。指数函数的切线给
\(e^{h\cdot S}\ge c(1+H\cdot S)\)。用 (A4) 计切线，用 (A5) 计非负差，用 (A6) 相加，得到
\[
 \begin{split}
 Z(h)^2\operatorname{Cov}_{\mu_h}(f,a\cdot X)
   &=E[(a\cdot D) f(X)e^{h\cdot S}]\\
   &\le Z(h)^2/4+(1-c)D_0
          -(1-c/x^2)(b_1 h_\parallel^2+b_2|h_\perp|^2).
 \end{split}
\]
若 \(x=1\)，余项全消。若 \(x>1\)，用
\[
 1-xe^{1-x}\le (x^2-1)/9,\qquad
 (33/1000)/9 < (16/25)b_2 .
\]
第一式可从 1 起比较导数。令 \(u=x-1\ge0\)，用
\(e^u\ge1+u+u^2/2\)，只需
\[
 u^3+3u^2-5u+2=(u-2/3)^2(u+13/3)+u/3+2/27\ge0 .
\]
因 \(r^2=(16/25)x^2\)，余项仍非正。对 \(-f\) 同算即得 (A1)。
这里的最优性只指单边外场到弦距 Lipschitz 期望的常数，不能据此断言多边传播的最优临界点。

# 有限格上，任意两带位移只付一次远片换序的两倍

这是本次单次换序路线的最直接结果。沿用
[THREE](../physical-speed94/THREE.md) 的两带移动和公平位，
但交换两片的位置改成同一圆的**另一种放法**。
全页前三节只用正时间核的逐点非负性、对称性和真实桥。
不要求短圆费用上端，也不要求邻热时或谱导数。

## 1　看哪三张片

令 \(l>0,\ \delta>0,\ 2l+\delta\le R\) 均为真实格长。
比较同一原圆的两种完整带布局，带内可以保留所有原路径，空臂为
\[
                 (b,d+\delta)\quad\text{和}\quad (b+\delta,d),
          \qquad b,d\ge l,\qquad b+d+\delta+w_1+w_2=R .
\]
两种带内概率记为 \(\mu,\mu'\)。
对任意两律记
\[
       T(\mu,\mu')=\tfrac12\int\frac{(\mu-\mu')^2}{\mu+\mu'} .
\]
在同一 \(R\) 圆上读 \(0,l,R-l-\delta\)，后两张片交换，
所得两种三片律记为 \(\omega,\omega^\top\)。
按 [ONE (84)](../physical-speed94/ONE.md) 的单次记法，设
\[
        T_{\rm far}=T(\omega,\omega^\top)=T(l,R-2l-\delta).
\]
则有
\[
 \boxed{\qquad T(\mu,\mu')\le 2\,T_{\rm far}.\qquad}                 \tag{Z1}
\]
若 \(2l+\delta=R\)，两片重合且只允许 \(w_1=w_2=0\)，两种布局相同。
以下取 \(2l+\delta<R\)。物理上最简单的固定间隔例为
\(l=R/4,\ \delta=1\)。保留 \(0\)，只交换 \(R/4,3R/4-1\)。

(97) 交换的是 \(l,l+\delta\)，(Z1) 交换的是 \(l,R-l-\delta\)。
两种放法的单对边缘一样，三片联合律不同，不能直接把常数二移到 (97)。
当 \(l+\delta=R/2\)，两种放法重合。
此时 (Z1) 覆盖 [QUARTERS (109)](../physical-speed94/QUARTERS.md)
并允许剩余带宽为奇数格步。
用 [FLIP](FLIP.md) 的对称记法时，只需把这里的 \(l\) 换为 \(l-\tau\)，
把这里的 \(\delta\) 换为 \(2\tau\)。

先把多余的空段 \(b-l,d-l\) 并入两条带，带在两种布局下各增相同的实际空白。
投影回原带是同一忘却映射，公平位的后验平方均值在该操作下只会减小。
故只需证 \(b=d=l,\ w_1+w_2=R-2l-\delta\)。
此后 \(w_1,w_2\) 都指扩大的带宽。

## 2　一个关于正随机变量的平方估计

在实 Hilbert 空间 \(L^2(0,\infty)\) 取
\(F_x(t)=\sqrt2\,x e^{-tx}\)，\(x>0\)。
直接积分得
\[
   \langle F_x,F_y\rangle=h(x,y)=\frac{2xy}{x+y},
       \qquad \|F_x-F_y\|^2=q(x,y)=\frac{(x-y)^2}{x+y}.
\]
对任意正随机变量 \(X\)，设
\(\mu_X=\mathbb E X<\infty,\ m_X=\mathbb E F_X\)，
\(v_X=\mathbb E\|F_X-m_X\|^2\)，\(b_X=m_X-F_{\mu_X}\)。
则
\[
       \|b_X\|^2\le v_X,\qquad
       \langle b_X,b_Y\rangle\ge0\quad(\mu_X=\mu_Y).                 \tag{Z2}
\]
第一式因为 \(q(x,y)\) 关于 \(y\) 凸，
\(\mathbb E q(X,\mu_X)\le\mathbb E q(X,X')=2v_X\)，
左边也是 \(v_X+\|b_X\|^2\)。\(X'\) 为独立同分布副本。

核对第二式，令共同均值为 \(u>0\)。
计算 \(m_X,m_Y\) 的内积时可取两份独立变量。
设 \(g(x)=h(x,u)-\mathbb E_Y h(x,Y)\)，则
\[
 g(x)=2\mathbb E_Y\frac{(Y-u)^2 x^2}{(x+u)^2(x+Y)},\qquad
                \langle b_X,b_Y\rangle=g(u)-\mathbb E_X g(X).
\]
因 \(x^2/(x+u)^2\le x/(4u)\)，对每个 \(y>0\)，
\[
    \mathbb E_X\frac{X^2}{(X+u)^2(X+y)}
        \le\frac1{4u}\mathbb E_X\frac{X}{X+y}
        \le\frac1{4(u+y)} .
\]
最后一步用凹性，右端恰为 \(X=u\) 时的值。得到 (Z2)。
只用第一式也有一个常数三的版本，第二式把它降至二。

## 3　同一对端点下把一座桥反向

记
\[
       a(x,y)=K_l(x,y),\qquad
       r(x,y)=K_{l+\delta}(x,y)/K_l(x,y),\qquad
       Z=\operatorname{Tr}K_R .
\]
Wilson 原格核严格为正。取对称的有限测度
\[
     d\lambda(z,u)=Z^{-1}K_{l+w_1}(z,u)K_{l+w_2}(z,u)\,dz\,du .
\]
其总质量无需等于一，整个证明中始终保留同一 \(Z\)。
给定 \(z,u\)，在第 \(i\) 座从 \(z\) 到 \(u\)、长 \(l+w_i\) 的真实桥上，
记第一段 \(l\) 的末端片为 \(x_i\)。
取正变量 \(X_i=r(z,x_i)\)，给定端点的密度和均值为
\[
    \frac{a(z,x_i)K_{w_i}(x_i,u)}{K_{l+w_i}(z,u)}\,dx_i,
      \qquad
    c_i(z,u)=\mathbb E[X_i\mid z,u]
             =\frac{K_{l+w_i+\delta}(z,u)}{K_{l+w_i}(z,u)} .
\]
若 \(w_i=0\)，末端片直接为 \(u\)。这个均值在 \(z,u\) 交换下完全对称。
给定 \(z,u\) 后两座桥独立。用 \(m_i(z,u),v_i(z,u)\)
记第 2 节关于 \(X_i\) 的 Hilbert 均值与方差。
上标 \({}^{\top}\) 表示将 \(z,u\) 对换。

先考虑两座桥都从 \(z\) 出发。
在第二座的第一段把 \(a\) 乘 \(X_2\)，或在第一座的第一段乘 \(X_1\)，
得到的正好是三片的两个交换布局，中间额外保留了 \(u\)。
由于两份密度比只看 \(z,x_1,x_2\)，删掉 \(u\) 不改 \(T\)。
若第二座桥改从 \(u\) 出发、终止于 \(z\)，则两段 \(l\) 被两条带隔开，
同一替换恰好给出整带移动的两种布局。
两条带的内部在给定端点后都有共同的桥律，保留或删去都不改 \(T\)。
逐项写出四核可检查这一区别。两种基础路径权分别为
\[
 \frac{a(z,x_1)K_{w_1}(x_1,u)\,a(z,x_2)K_{w_2}(x_2,u)}Z,
 \qquad
 \frac{a(z,x_1)K_{w_1}(x_1,u)\,a(u,x_2)K_{w_2}(x_2,z)}Z .
\]
在各自权下把两正变量代入 \(q(X_1,X_2)/2\)。
由条件独立与 Hilbert 距离展开，精确得到
\[
 \begin{split}
  2T_{\rm far}&=\int[v_1+v_2+\|m_1-m_2\|^2]\,d\lambda,\\
  2T(\mu,\mu')&=\int[v_1+v_2^\top+\|m_1-m_2^\top\|^2]\,d\lambda .
 \end{split}                                                         \tag{Z3}
\]
\(\lambda\) 对称，令 \(m_i^-=(m_i-m_i^\top)/2\)。
两行相减的结果是
\[
            2T(\mu,\mu')-2T_{\rm far}
                         =4\int\langle m_1^-,m_2^-\rangle\,d\lambda .
\]
因 \(c_i=c_i^\top\)，在每一对端点上
\(m_i-m_i^\top=b_{X_i}-b_{X_i^\top}\)。
(Z2) 的非负内积和平方界给
\[
       \int\|m_i^-\|^2 d\lambda
                    \le\tfrac14\int(v_i+v_i^\top)d\lambda
                    =\tfrac12\int v_i d\lambda .
\]
故差的绝对值至多
\(2\sqrt{\int v_1d\lambda\int v_2d\lambda}
   \le\int(v_1+v_2)d\lambda\le2T_{\rm far}\)。
这证明 (Z1)。所有交换都在实际整步上。
没有把两端条件独立扩大成同一原场中各个空间读数独立。

## 4　相等短臂时还有反向比较

当 \(b=d=l\) 且转移具有算子正性，精确有
\[
     T_{\rm far}\ \le\ T(\mu,\mu')\ \le\ 2 T_{\rm far}.
\]
令 \(m=w_1+w_2\)，对每个 \(t>0\) 定义实对称核
\(M_t(x,y)=a(x,y)F_{r(x,y)}(t)\)。
把 \(q(x,y)=x+y-2h(x,y)\) 代入第 3 节可得
\[
   T(\mu,\mu')=1-\frac1Z\int_0^\infty
              \operatorname{Tr}(M_tK_{w_1}M_tK_{w_2})\,dt .
\]
在正谱基底取一步本征值 \(\lambda_i\ge0\)。
对每对指标，把 \(\lambda_i^{w_1/a}\lambda_j^{w_2/a}\)
与对换指标的同项平均，结果至多
\((\lambda_i^{m/a}+\lambda_j^{m/a})/2\)，由加权算术几何平均即得。
这里指数中的 \(a\) 为格距，零次幂统一为一。
乘上对称的 \(|(M_t)_{ij}|^2\) 求和，迹不超过宽度分配 \(0,m\)
时的迹。后者给出 \(T_{\rm far}\)，故得左边。
同一成对比较还说明，两条带宽最接近时 \(T(\mu,\mu')\) 最大。
该反向关系对先添加空白、最后又忘掉的短读数没有自动保证。

## 5　固定物理步的低窗后果

沿 [完整带移动 §2](../physical-speed94/BANDS.md) 的有界低窗见证，
若某指定支撑相在 \((0,g)\) 有正谱，
取固定物理 \(\delta=1\)，则有
\[
 \boxed{\qquad
    T(l,R-2l-1)\ \ge\ c_g e^{-2gl},\qquad
                    3\le l\le R/2-C_g .\qquad}                    \tag{Z4}
\]
可用全部对齐的 \(l\)。
确实对 \(Q_x=\int e^{-x\omega}\,d\eta\) 用二阶差，
\[
        Q_l-2Q_{l+1}+Q_{l+2}\ge c e^{-g_1 l},\qquad 0<g_1<g .
\]
故空弧 \(l\) 两侧的原布局或在同一带多留一单位空白的布局，
有一处相应乘积读数均值差至少 \(c'e^{-g_1l}\)。
选 \(C_g\) 足够大保证两空臂均有 \(l\) 的余量。
对模至多一的读数 \(U\) 有
\(|\mathbb E_\mu U-\mathbb E_{\mu'}U|^2\le4 T(\mu,\mu')\)。
代入 (Z1) 即得 (Z4)，在见证原输入后无需大于 \(\log R\) 才能吸收任何热迹费用。

因此只要在无界原盒列上选合法 \(l_R\to\infty\)，
对 (Z4) 的一次完整后验二矩有上端 \(\exp[-2b_0 l_R+o(l_R)]\)，
即有共同隙 \(\Delta_*\ge b_0\)。
取 \(l_R=R/4\) 时仍是 \(2\limsup \log(1/B_R)/R\) 的换算，
\(B_R\) 现为后两片在 \(R/4,3R/4-1\) 的交换读数上端。
要保留小 \(l\) 的三维体积系数，可用 [FLIP (X3)](FLIP.md)
的微小不对称测量。该系数对固定 \(\delta=1\) 和任意小 \(l\) 不可能同时成立，
因为 \(T\le1\)。
本文未获得任一实际 Wilson 族的统一指数上端。

## 6　剩余长弧恰为两步时，还可以直接付短换序

另有一个完全有限格的时长配比。若 \(R=2l+3\delta\)
且转移具有算子正性，则
\[
             T(l,2\delta)\le4 T(l,\delta),\qquad
                     T(\mu,\mu')\le8 T(l,\delta).                  \tag{Z5}
\]
第一式把本页的远片与 [THREE](../physical-speed94/THREE.md)
在同一 \(l,\delta\) 的近片直接比较。第二式仍允许
\(b,d\ge l\)，故两带总宽至多 \(2\delta\)。

固定第一张片 \(z\)，设 \(F=K_l(z,\cdot)\)，
\(P=K_\delta,\ G=PF,\ L=P^2 F,\ N=\langle F,P^3 F\rangle\)。
在给定 \(z\) 下，两种换序的未除 \(N\) 的 Hellinger 亲和度为
\[
    A_{\rm near}=\langle\sqrt{F L},P\sqrt{F L}\rangle,\qquad
    A_{\rm far}=\|P\sqrt{F G}\|_2^2 .
\]
令 \(D\) 为逐点乘 \(G/F\)。
按两变量交换后的算术几何平均有
\[
  A_{\rm near}\le\langle P\sqrt{F G},D^{-1/2}L\rangle
                      \le \sqrt{A_{\rm far}N}.
\]
首步把
\(\sqrt{F_xG_x}L_y\sqrt{F_y/G_y}\)
与对换 \(x,y\) 后的值作对称化。
次步用 \(P D^{-1}P\preceq P\)，因为
\[
       \langle h,(D-P)h\rangle
         =\tfrac12\int P(x,y)F_xF_y
                         |h(x)/F_x-h(y)/F_y|^2\,dx\,dy\ge0
\]
且 \(P\succeq0\)。故
\(\|D^{-1/2}L\|^2\le\langle G,P G\rangle=N\)。
除以 \(N\) 后按第一片的真实边缘 \(N\,dz/Z\) 积分并用 Jensen，
归一亲和度满足 \(a_{\rm far}\ge a_{\rm near}^2\)。
对任意两律，\(1-a\le T\le2(1-a)\)，得到 (Z5)。

## 7　两个常数的边界

在只使用第 2–3 节的正随机变量和对称端点抽象时，
常数二不能降低。取等概率的两个反向端点，
一个方向上两座桥的条件变量都是独立同分布的 \(X\)，均值一，
另一方向上两座桥的条件变量都恒为一。
令 \(X\) 取值 \(\varepsilon,\varepsilon^{-1}\)，概率分别为
\(1/(1+\varepsilon),\varepsilon/(1+\varepsilon)\)。
记 \(v=\operatorname{Var}(F_X)\) 为 Hilbert 方差，则 (Z3) 的比为
\[
           \frac{\mathbb E q(X,1)}{v}
          =\frac{2(1+\varepsilon^2)}{(1+\varepsilon)^2}\ \to\ 2 .
\]
这只检验条件方向反转的估计。它没有构造实现这些端点律的共同转移核。

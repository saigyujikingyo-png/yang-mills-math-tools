# 压力的临界系数有严格余量

沿用[上轮截断热根](../physical-seed89/CLIPPED.md)的实形状表，\(x=\log(u/u_0)\)，
\[
 b(x)=u^4 P(\infty,u,u,u),\quad I(x)=\int_0^x b(v)\,dv,\quad
 K(x)=\mathscr Z(u;u^3),\quad F(x)=b(x)+\log K(x).
\]
取同一裸体积减法的四轴对数配分 \(\mathcal F(l_1,l_2,l_3,l_4)=(\prod l_i)P(\mathbf l)\)，因此 \(\mathcal F(u,u,u,u)=F(x)\)。设
\[
  b(x)=O(1/x),\qquad
  \liminf_{X\to\infty}\frac{1}{\log X}
     \int_{1}^{X}\big[b(x)-3/(4x)\big]_+\,dx
                                      <10^{-550}.                 \tag{41}
\]
那么每个指定支撑相有共同正隙。特别允许充分大 \(u\) 上
\[
        u^4 P(\infty,u,u,u)\le(3/4+10^{-551})/\log(u/u_0).
\]
这提高了[临界上端 (89)](../physical-seed89/ENDPOINT.md)并允许沿稀疏尺度超过。常数刻意取小以便独立审计。**尚未为指定族证明 (41)。**

## 一、从平均预算选出一张实表的一个局部区间

反设缺少共同正隙。由前轮 (83)–(84)，\(K(x)\ge c x,\ I(x)\ge(3/4)\log x-O(1)\)。设
\[
 w_i(x)=u E_i(u,u,u),\quad M(x)=K(x)^{-1}\sum_i w_i e^{-w_i},
 \quad W_\rho=\sum_i e^{-(w_i-\rho)_+}.
\]
下标为有序普通热谱的真实整数重数。采用 \(\rho=x^{-1/5},\ \eta=x^{-1/8}\)。对 \(\theta=\rho,\eta\)，[上轮 (90)](../physical-seed89/ENDPOINT.md) 给
\[
 \begin{split}
 D_\theta&=(2+C_0\theta)KM-W_\theta'\\
 &\ge 2\sum_{w_i\le\theta} w_i e^{-w_i}
       +\sum_{w_i>\theta}e^{-w_i}|w_i'+2w_i|\ \ge0,\\
 F'&=4(b-M),\qquad
 (2\log W_\theta+F)'=4b-2D_\theta/W_\theta+O(\theta M).
 \end{split}                                                       \tag{42}
\]
绝对连续性均在正紧区间，下文的 \(x\) 都充分大。由 \(\int_1^X M\le I(X)+O(1)\) 和 \(b(x)=O(1/x)\)，\(\int \theta M<\infty\)。
沿 (41) 的一列，由 \(2\log W_\theta+F\ge3\log x-O(1)\) 给出
\[
 \begin{split}
 \int_1^X\big(|b-3/(4x)|+D_\rho/W_\rho+D_\eta/W_\eta\big)\,dx
                         &\le 6\cdot10^{-550}\log X+O(1),\\
 \int_1^X M\,dx &\le\log X+O(1).
 \end{split}
\]
在 \(D\) 未定义的小段可从任意固定大起点算。分别以 \(dA/A\) 取中心 \(A\to\infty\)。把各被积量在 \([A-4,A+4]\) 积分后乘 \(A\)，平均仅多长度 8。由 Markov 及 (41)，存在一列这样的 \(A\)，使在 \(|s|\le4\) 上
\[
  \int\left(\left|A b(A+s)-\tfrac34\right|
               +A\sum_{\theta=\rho,\eta} D_\theta/W_\theta\right)\,ds
         \le10^{-520},\qquad
                   A\int M(A+s)\,ds\le1000 .                      \tag{43}
\]
可先把中心截到 \([\log X,X-4]\)。以后所有 \(o(1)\) 都沿这列，见到固定常数再让 \(A\to\infty\)。

## 二、把热能量控制在局部分布意义下

设 \(U=u_0 e^A\)，
\[
       G_A(l)=A[\mathcal F(Ul_1,\ldots,Ul_4)-F(A)],\qquad
       N=A/K(A).
\]
注意 \(N\) 可以趋零。对 \(|s|\le4\)，(42)–(43) 给
\(\left|G_A(e^s\mathbf1)\right|\le5000\)，\(K(A+s)/K(A)=1+O(1/A)\)。第二式仅用 \(b=O(1/x)\)。

在 (42) 的 \(D_\rho\) 式中不能把截断前后相差 \(O(\rho)\) 直接乘 \(A\)。实际有
\[
  0\le \log(W_\rho/K)
   \le \frac{e^\rho}{2}\frac{D_\eta}{K}
                   +2(\rho/\eta)M .                              \tag{44}
\]
当 \(w\le\rho\) 用 \(1-e^{-w}\le e^\rho w e^{-w}\)；当 \(\rho<w\le\eta\) 同样可用 \(e^{-w}(e^\rho-1)\le e^\rho w e^{-w}\)，其余用 \(2\rho e^{-w}\)。这一步把极小能量和真正活动的根分开。

对任一实 \(C^1\) 紧支测试 \(\varphi\) 支撑于 \((-4,4)\)，记 \(\|\varphi\|_*=\|\varphi\|_\infty+\|\varphi'\|_\infty\)。把
\[
       F=\log W_\rho+b-\log(W_\rho/K)
\]
对 \(s\) 取导，代入 (42)，再用 (43) 和 (44)。常数 \(3/4\) 的分布导数为零，故
\[
 \left|\int \varphi(s)\,[A M(A+s)-1/2]\,ds\right|
                \le (10^{-516}+o(1))\|\varphi\|_* .               \tag{45}
\]
\(o(1)\) 与测试函数无关。明确地，
\(6M=4b+D_\rho/W_\rho-[b-\log(W_\rho/K)]'+O(\rho M)\)。式 (43) 控制各 \(L^1\) 项，乘 \(A\) 后最后一项仍趋零。

## 三、同一真实矩形的界

在 \(e^{-2}\le l_i\le e^2\) 上有
\[
          |G_A(l)|\le10^{14}.                                     \tag{46}
\]
由 (43)，分别可取 \(s_-\in[-4,-3]\), \(s_+\in[3,4]\) 使 \(A b(A+s_\pm)\le1\)。从较小立方体逐轴放大到目标，或从目标逐轴放大到大立方体。每次用该轴的真空斜率上控对数配分增量。该斜率等于其它三边的乘积乘以其中一轴已放开的压强，由逐轴不增，它至多用全部其余长度的下端计算压强。每次按该步增加的四体积计，逐步相加恰为末体积减初体积。上行比较的误差各不超过 \(A b(A+s_-)\exp(4(2-s_-))\) 和
\(A b(A+s_-)\exp(4(s_+-s_-))\)。第二项的粗上端 \(e^{32}<8\cdot10^{13}\)，加 5000 即够。
还可把 \(s_-\) 选在 \([-3,-5/2]\)，此时对三轴长在 \([e^{-1},e]\) 与热时 \(t\in[e^{-1},e]\) 的盒有
\[
     0\le A U B(U\mathbf x)
             =A U^4 \prod x_i\,P(\infty,U\mathbf x)
             \le e^{15}<10^7 .                                  \tag{47}
\]
这里 \(B\) 是按物理长度计的真空指数。即使原 \(\sup x b(x)\) 的常数很大，(46)–(47) 也不依赖它。

在 \([e^{-1},e]^4\) 内写 \(z_i=t U E_i(U\mathbf x)\)。减去 (47) 的首项，对 \(t/2,t\) 两时刻用 (46)，得到一致上端
\[
       N\sum_i e^{-z_i}(z_i+z_i^2+z_i^3)
                     \le10^{19},\qquad
       N\sum_{z_i>200} z_i^2 e^{-z_i}<10^{-19}.                  \tag{48}
\]
第一式由 \(N\sum(e^{-z_i/2}-e^{-z_i})\le10^{15}\) 及逐点比值至多 \(10^4\) 得出。第二式用 \(2\cdot200^2 e^{-100}10^{15}<10^{-19}\)。
令 \(m_A(s)=A M(A+s)\)，由 (48) 及 \(K(A+s)/K(A)\to1\) 有 \(|m_A(s)|\le10^{20}\) 对 \(|s|\le1\) 成立。用 (45) 在 \([0,s]\) 两端各 \(10^{-70}\) 宽度作光滑截断，误差至多 \(10^{-47}\)。再由 \(F'=4(b-M)\) 得
\[
       |G_A(e^s\mathbf1)-s|\le10^{-44}
                      \quad (0\le s\le 1/10).                   \tag{49}
\]
后面会将这条沿对角线的正变化率与四个单轴分别给出的曲率相比较。

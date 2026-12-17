# 只换相邻两片就够了

固定一条普通时间圆，所有出现的时间均为实际格长。
设 \(K_t\) 为原时间核，其乘法、对称、条目为正及算子半正定均沿同一 Hilbert 空间理解。
真空因子任意，只要每个 \(K_t\) 同乘 \(e^{ct}\)。
不需要解出真空态。沿用[第 94 轮的时间次序试验](../physical-speed94/ONE.md)，
给 \(l>0,\delta>0,\ 2l+2\delta\le R\)，读参考片 \(X_0\)，
用公平位决定另外两张片的报告次序。定义下列两种试验。

| 试验 | 另外两张片 | 亲和度 | 公平位的后验平方均值 |
| --- | --- | --- | --- |
| 近 | \(X_l,X_{l+\delta}\) | \(a_n\) | \(T_n=T(l,\delta)\) |
| 远 | \(X_l,X_{R-l-\delta}\) | \(a_f\) | \(T_f=T(l,R-2l-\delta)\) |

亲和度总在该行的正序律与反序律之间取。
给定参考片 \(z\) 后，两项分别取条件版本。
本页证明，有限格上逐个 \(z\) 和整体均有
\[
                a_f\ge a_n^2,\qquad
        T_f\le1-a_n^4\le1-(1-T_n)^4\le4T_n .                       \tag{1}
\]
第一个式子不需多一张热圆。在 \(2l+2\delta=R\) 两试验完全相同。
若 \(\delta\) 是固定物理长度，(1) 可删去[第 94 轮 (97)](../physical-speed94/THREE.md)
中的曲率与倾斜覆盖代价。

## 1　中间两片

给定 \(X_0=z\)。令 \(p(x)=K_l(z,x)\)，
\(A=K_\delta,\ B=K_{R-2l-2\delta},\ r=Ap,\ q=Br,\ Z_z=\langle r,Br\rangle\)。
按环序取
\[
        U=X_l,\quad V=X_{l+\delta},\quad W=X_{R-l-\delta}.
\]
三者联合律为 \(p(u)A(u,v)B(v,w)r(w)/Z_z\)，
以原片参考测度为底。若 \(B=I\) 就令 \(W=V\)。
所以 \(V,W\) 同分布 \(\mu=rq/Z_z\)，
给 \(V\) 后 \(U,W\) 条件独立，条件核依次为
\[
        D(v,u)=A(v,u)p(u)/r(v),\quad
        P(v,w)=B(v,w)r(w)/q(v).
\]
\(P\) 是 \(\mu\) 可逆 Markov 核，在 \(L^2(\mu)\) 上半正定，
因为 \(Z_z\langle f,Pf\rangle_\mu=\langle rf,B(rf)\rangle\)。
近与远分别比较 \((V,U),(W,U)\) 各自与转置的区别。两张表为
\[
        N(dv,du)=\mu(dv)D(v,du),\qquad F(dw,du)=\mu(dw)(PD)(w,du).
\]
此处固定以较晚一片作为第一变量，两种次序同时翻转不改变任何读数。
特别地，\(F(w,u)=r(w)(BA)(w,u)p(u)/Z_z\)，
其转置与原表的比恰为 \(p(w)r(u)/(r(w)p(u))\)。
此处用到了 \(AB=BA\)。省去这项可交换性时，需要另证比值能够分离。

## 2　正中段的一条倒数估计

对任一正的有界且离零有界的 \(h\)，写 \(x=h/(Ph)\)，则
\[
            \left(\int x\,d\mu\right)^2
                \le \langle x,Px\rangle_\mu
                \le \int x\,d\mu,\qquad \int h/(Ph)\,d\mu\le1 .     \tag{2}
\]
第一步将 \(x\) 减去均值，用常数的本征值一和正性。
第二步将 \(x_i x_j\) 上控为
\((x_i^2h_j/h_i+x_j^2h_i/h_j)/2\)，用可逆性积分。
此式对固定有限格上的严格正连续函数直接适用。允许零点时需先正则化。

## 3　亲和度比较

对任何 \(g>0\)，将 \(N(v,u)g(v)/g(u)\) 与交换后的同式取算术几何均值，
得 \(a_n\le E_N[g(v)/g(u)]\)。
远表存在精确极小值，\(h=\sqrt{p/r}\) 时
\[
         a_f=E_F[h(w)/h(u)]=\int N(dv,du)\,(Ph)(v)/h(u).
\]
在近表中用 \(g=\sqrt h\)，Cauchy 和 (2) 给
\[
   a_n^2 \le
    \left(\int N(dv,du)\sqrt{\frac{(Ph)(v)}{h(u)}}\,
                         \sqrt{\frac{h(v)}{(Ph)(v)}}\right)^2
       \le a_f\int\frac{h}{Ph}\,d\mu\le a_f .                       \tag{3}
\]
给 \(z\) 的共同边缘再用 Jensen。若正反票为 \(P_+,P_-\)，
则 \(T=\tfrac12\int(P_+-P_-)^2/(P_++P_-)\) 满足 \(1-a\le T\le1-a^2\)，
把公平混合下的条件偏差记为 \(s\)，便是
\(a=E\sqrt{1-s^2}\) 和 \(T=E s^2\)。这证明 (1)。

## 4　对原低窗的含义

[完整两带的有限格比较 (Z1)](../physical-poweraudit94/BRIDGE.md)
给每对移动 \(\delta\) 的合法两带
\[
     T_{\rm move}\le 2T_f\le 8T_n .                                \tag{4}
\]
两条空臂各自的短值都至少为 \(l\)，不要求一条超过半圆。
这覆盖只含单位位移的原带检验。特别是
[LOCAL (L2)、(L7)](../physical-poweraudit94/LOCAL.md) 给出如下推论。
在相同上游前提及限序下，给 \(C>0,\ l=C\log R+O(1)\)，
只交换 \(l,l+1\) 两处。取[第 94 轮 (111)](../physical-speed94/GATE.md)
指定的粗层，或者其后直到原格。若公平后验平方沿原先后提取的二重下极限为零，
则每个指定支撑相均有
\[
                   \Delta_\xi\ge3/(2C).                            \tag{5}
\]
确实，存在更低正窗时，远表有依赖该窗但不依赖原盒与细化的严格正下端。
故近表也有，原片到粗带用[逐栏读锥](../physical-speed94/COARSE.md)
支付 \(o(1)\)，因为三处中心最少隔开一整个物理单位。
这与前一轮[近带附页](../physical-orderaudit94/NEAR.md) 的 \(o(1/R)\) 要求相容，
现在可去掉额外的 \(R\)。若 \(\delta\) 随盒缩小，真实原片的结论仍可用，
粗版需**重新核查**后两栏的读锥是否分离。没有证明真实检验已趋零。

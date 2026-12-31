# 同一原圆的两端上界可逐步收紧

这一附页独立于配置传播。在 [HALF (64)](../physical-speed94/HALF.md) 的有限格条件下，
令 \(R>t>0\)，\(b=t/2\) 和 \((R-t)/2\) 均为真实格长。
沿用 \(\zeta=(x,z),\ U=(y,z)\) 和两端归一比
\(r(\zeta)=p(\zeta)/q(\zeta)\)，其边缘分别记 \(p,L\)。
这里 \(L=K_{R/2}^2/Z_R(R)\) 是对径边缘的逐点平方。
写 \(D_+=D(\nu_R\Vert\nu_t)\)。
定义
\[
  (\mathcal K g)(U)=\mathbb E_R\big[r(\zeta)
                       \mathbb E_R[g(U')\mid\zeta]\mid U\big] ,       \tag{B5}
\]
其中 \(U'\) 给定 \(\zeta\) 时按原条件律另取，与 \(U\) 条件独立。
给定 \(z\) 在同一只圆内可实现这两份条件平均。
以下结论都用真实条件期望，任意一次拟合没有自动的上端保证。

## 1　一步收紧

对任意严格正连续函数 \(g\)，或有限表上的任意正向量，有
\[
 \begin{split}
 D_+&\le \mathbb E_L\log\frac{\mathcal K g}{g}\\
 &\le \Phi(g)
     :=\log\mathbb E_p\!\left[r(\zeta)
             \mathbb E_R[g(U)\mid\zeta]^2\right]
                         -2\mathbb E_L\log g .                       \tag{B6}
 \end{split}
\]
令 \(m(U)=\mathbb E_R[r\mid U]\)，取 \(g=m^{-1/2}\)，得到
\[
 \boxed{\displaystyle
 D_+\le\mathbb E_L\log m+
    \log\!\left(1-\mathbb E_p\!\left[
                 r\,\operatorname{Var}_R(m(U)^{-1/2}\mid\zeta)
                                    \right]\right).}                \tag{B7}
\]
在条件方差为正的情形中严格改进 (64) 的上端。

证明中令 \(A=K_{(R-t)/2},\ P=A^2,\ V=K_{R/2}(\cdot,z)\)，
\(\gamma=Z_R(t)/Z_R(R)\)。由
\(X=K_b(\cdot,z),\ Y=K_{R-b}(\cdot,z),\ AX=V,\ AV=Y\)，
两次真实条件核分别为 \(A(y,x)X(x)/V(y)\) 与 \(A(x,y')V(y')/Y(x)\)。
故
\[
             \mathcal K g=\gamma V^{-1}P(Vg),\qquad
 \langle f,\mathcal K g\rangle_L
       =\mathbb E_p[r\,\mathbb E_R(f\mid\zeta)\mathbb E_R(g\mid\zeta)]
\]
对实函数成立。以 [CONTACT](../physical-speed94/CONTACT.md) 的平方恒等式，
在每个 \(z\) 上取正向量 \(Vg\)，得到
\(
 P\preceq\operatorname{diag}(P(Vg)/(Vg)).
\)
对算子对数取序并在 \(V\) 上积分，补上 \(\log\gamma\)，恰得 (B6) 第一行。
有零空间时先加 \(\epsilon I\)，\(V\) 不含相应零谱分量。
第二行是对 \(g\mathcal K g\) 用一次 Jensen。
对 \(g=m^{-1/2}\) 有
\(\mathbb E_p[r\,\mathbb E_R(g^2\mid\zeta)]=\mathbb E_L(mg^2)=1\)。
减去条件方差即为 (B7)。
若只能得到 \(r\) 的固定比例，该比例仍需按原两端律恢复。
可按 (66) 写 \(r=s\,\mathbb E_p(1/s)\)。

## 2　任意有限步保留上端

从 \(g_0=1\) 开始，反复作
\[
               w_j=g_j\mathcal K g_j,\qquad
               g_{j+1}=g_j/\sqrt{w_j}.
\]
每一步都满足
\[
    D_+\le\Phi(g_{j+1})
       \le \mathbb E_L\log\frac{\mathcal K g_j}{g_j}
       \le\Phi(g_j).                                                \tag{B8}
\]
确实，正对称联合权 \(dL(u)\mathcal K(u,dv)\)
乘 \(g_j(u)g_j(v)\) 的一端边缘为 \(w_j\,dL\)。
用 \(1/\sqrt{w_j(u)w_j(v)}\le(1/w_j(u)+1/w_j(v))/2\)
可知 \(\mathbb E_L w_{j+1}\le1\)。
将其代入定义即证 (B8)。
迭代本身可用共同未知正比例的核，因为 \(\Phi\) 对 \(g\) 的比例不敏感，
最后评价 (B6) 时才需要归一。

对有限表或紧原格上的连续严格正核，固定 \(z\) 时
\(\mathcal K\) 作用在 \(y\) 上的密度相对于同一基准测度有
\(0<c_1\le k_z(y,y')\le c_2<\infty\)，常数可依赖格。
在 \(u=\log g\) 上，更新是
\[
        T(u)=\tfrac12(u-\log\mathcal K e^u).
\]
对 \(h=u-v\)，沿 \(v+\theta h\) 积分可写
\(T(u)-T(v)=(h-\overline P h)/2\)。
\(\overline P\) 为 Markov 核，按 \(\theta\) 平均各行的
\(k_z(y,y')e^{v+\theta h}(y')\) 归一律而得。
在每个固定 \(z\) 上，这些行有质量至少 \(c_1/c_2\) 的共同部分，
因为可先对 \(e^{v+\theta h}(y')\) 自身归一后按 \(\theta\) 平均。
故
\[
 \operatorname{osc}_y(T(u)-T(v))
        \le (1-c_1/(2c_2))\operatorname{osc}_y(h),\qquad
 \|T(u)-T(v)\|_{\infty,y}\le\tfrac12\operatorname{osc}_y(h).
\]
逐步相减并取所有 \(z\) 的上端，有一致收敛到唯一正解
\(g_*\mathcal K g_*=1\)。
在此点两种 (B6) 上端相等且最小。
例如令 \(g=g_*e^h\)，使用
\(dL(u)\mathcal K(u,dv)g_*(u)g_*(v)\) 这一两边缘均为 \(L\) 的概率律，
对 \(e^{h(u)+h(v)}\) 用 Jensen 即得 \(\Phi(g)\ge\Phi(g_*)\)，
(B8) 的证明又给第一种上端同一最小值。

## 3　两边缘约束的相对熵

记 \(J=J_R(t)\)，
\(\Pi_0(du,dv)=e^{-J}dL(u)\mathcal K(u,dv)\)。
它是概率律，因为 \(\mathbb E_p r=e^J\)，且两个端点有相同的 \(z\)。
于是
\[
       \inf_{g>0}\Phi(g)=J-\inf_{\Pi:\ \Pi_1=\Pi_2=L}D(\Pi\Vert\Pi_0).
                                                                    \tag{B9}
\]
事实上上节的平衡律 \(\Pi_*\) 满足
\(\log(d\Pi_*/d\Pi_0)=J+\log g_*(u)+\log g_*(v)\)。
任意满足两项边缘约束且相对熵有限的 \(\Pi\)，积分后得到
\(D(\Pi\Vert\Pi_0)=D(\Pi\Vert\Pi_*)+J+2\mathbb E_L\log g_*\)。
取 \(\Pi=\Pi_*\) 即得 (B9)。
若只给第一项边缘约束，右边恢复 HALF 的
\(J-D(L\Vert(\Pi_0)_1)\)。这里显示了增加第二项约束的确切收益。

取两态 \(K_j(i,k)=(1+ik\,2^{-j})/2\)，\(i,k=\pm1,\ R=6,\ t=2\)。
\(\zeta\) 两状态相等或不同分别有 \(r=11/13,31/13\)，
\(U\) 的两种情形则有 \(m=43/39,127/91\)。
每组条件律都对两种 \(U\) 有正质量，故 (B7) 严格收紧。
复算脚本给出实数迭代检查。它没有提供随格统一的收敛次数，
也没有在真实 Wilson 长时端给出指数小的上界。

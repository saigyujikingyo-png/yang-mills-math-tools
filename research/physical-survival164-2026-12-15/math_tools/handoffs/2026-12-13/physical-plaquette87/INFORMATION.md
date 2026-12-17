# 任意有限组相对平移，两带与两片的互信息和最佳成功率

本页加强 [TWO (39)](../physical-shift87/TWO.md)。它只需原转移的逐点严格正、对称正半定性和平移等变。裸参数、格数都可任意。下文将用于支付 [HIERARCHY (67)](HIERARCHY.md) 中没有从实迹读出的有限标号。这里只证明一般的有限格比较。

设标签 \(J\) 按任意先验 \(\pi_j>0\) 取 \(M\) 个值。在共同周期 \(R\) 上取两条整带，近、远空隙为 \(0<b\le c\)，两带宽为 \(m,n\)，满足 \(b+c+m+n=R\)。第二带与其全部内部数据按标签整体平移。取平移 \(U_j\) 或其逆使近片密度呈下式。记
\[
 \begin{split}
 p_d^j(x,y)&=K_d(x,U_j y)K_{R-d}(U_j y,x)/Z,\\
 p^j(x,y,z,w)&=K_b(x,U_j y)K_m(y,z)K_c(w,U_j z)K_n(w,x)/Z .
 \end{split}
\]
核和 \(Z\) 见 TWO，积分均对原端片 Haar。整带的四张端片是标签的充分统计量，因为两条带内部只需按各自给定端片的原桥补齐。令 \(I_d,I_{\rm bands}\) 为标签与 \(p_d^j,p^j\) 观测间的互信息，以自然对数计。令 \(S_d,S_{\rm bands}\) 为相应的最优猜中率，包含先验概率。则
\[
 \boxed{\quad I_b\le I_{\rm bands}\le 2I_b,\qquad
 S_b\le S_{\rm bands}\le
             (M S_b^2)^{1/3}\quad\text{后式取均匀先验}.\quad}    \tag{71}
\]
不要求各平移组成子群，取值可以是一段相邻位移。第二个上端另有用途，尤其在允许隐藏固定多个标号时。

## 1　单段似然与后验

记 \(\bar K_d(x,y)=\sum_j\pi_j K_d(x,U_j y)\)，
\[
     l_d^j(x,y)=K_d(x,U_j y)/\bar K_d(x,y),\qquad
                    J_d=\sum_j\pi_j E_{p_d^j}\log l_d^j .
\]
\(\pi_j l_d^j\) 对标签求和等于一，所以可用作标签的一个预测分布。用真实后验到此分布的平均相对熵，得 \(J_d\le I_d\)。

对固定真标签 \(j\) 把第二片换回未移动坐标，\(1/l_d^j\) 变成各相对平移 \(U_iU_j^{-1}\) 的单段比按先验的平均。对 \(d<d'<R\)，在普通大圆上取时距 \(d,d'-d,R-d'\) 的三张片 \(X,Y,Z'\)。由卷积与等变性，对每个相对平移 \(V\) 有
\[
 E\left[\left.\frac{K_d(X,VY)}{K_d(X,Y)}\right|X,Z'\right]
           =\frac{K_{d'}(X,VZ')}{K_{d'}(X,Z')}.
\]
因此对同一 \(j\)，可以把 \(1/l_d^j\) 与 \(1/l_{d'}^j\) 耦合为原变量及其条件均值，两个边缘分别取真实 \(p_d^j,p_{d'}^j\)。由 \(-\log\) 的凸性有 \(J_{d'}\le J_d\)。

## 2　两条自由弧各自平均后的总质量不超过一

在 \(p^j\) 中将两条自由弧分别替换成 \(\bar K_b,\bar K_c\)，其余两项及分母 \(Z\) 保留，得一个共同的正测度 \(Q\)。则
\[
   0<F_*=\int dQ
     =\sum_{i,j}\pi_i\pi_j\,\operatorname{Tr}(T^{R/a}U_iU_j^{-1})/Z
      \le1,\qquad \frac{dP^j}{dQ}=l_b^j(x,y)l_c^j(w,z).
\]
迹内取相反约定等价。上端由正谱与酉平移即得。于是对标签的混合真律 \(P^\pi\)，
\[
    I_{\rm bands}+D_{\rm KL}(P^\pi\Vert Q/F_*)
       = J_b+J_c+\log F_*\le2J_b\le2 I_b .
\]
这里 \(p^j\) 在两对端片上的边缘分别恰为 \(p_b^j,p_c^j\)。读取近对即给另一方向。没有假设两条弧独立。

## 3　猜中率的单独证明

取均匀先验。令 \(P(dj,dw)=\pi_jP^j(dw)\) 为标签与带的联合律，\(w\) 在此代表所有观测数据。写 \(L=dP/d(\pi Q)=l_b^j l_c^j\)。由第 1 节的倒数条件均值耦合及 \(x\mapsto1/x\) 的凸性，\(E_P l_c^j\le E_P l_b^j\)。进而
\[
      E_P\sqrt L\le \sqrt{E_P l_c^j E_P l_b^j}
            \le\int\sum_j p_b^j\,\pi_j l_b^j
            \le\int\max_j p_b^j=M S_b .
\]
对任一猜中事件 \(A\)，每个数据点只猜一个标签，因此 \((\pi Q)(A)=F_*/M\)。Hölder 给
\[
   P(A)\le (E_P\sqrt L)^{2/3}[(\pi Q)(A)]^{1/3},
       \qquad S_{\rm bands}^3\le F_* M S_b^2\le M S_b^2 .
\]
特别地若 \(S_{\rm bands}\ge p>0\)，则
\[
                       S_b\ge p^{3/2}M^{-1/2}.                    \tag{72}
\]
这个反推适于排除有限个隐藏标签。

## 4　一个阶数区间与常数的边界

任意先验，令
\[
 \mathsf I_a(P)=\frac{a}{a-1}\log\int
       \Big(\sum_j\pi_j (p^j)^a\Big)^{1/a},\qquad a>1 .
\]
这是 Sibson 互信息，\(a=\infty\) 时取 \(\log\int\max_j p^j\)。对 \(0<t\le1\) 取 \(a=1+t/2,\ q=1/(1-t)\)，有
\[
    \mathsf I_a(P_{\rm bands})\le
                       2\mathsf I_q(P_b)+\log F_* .
\]
确实对任一概率密度 \(w\)，由 Hölder，
\(\mathsf I_a(P)\le(a-1)^{-1}\log\int\sum_j\pi_j(p^j)^a w^{1-a}\)。
取 \(w=dQ/F_*\) 后，括号内的积分是 \(F_*^{t/2} E_P L^{t/2}\)。如上一节，用 \(x^{-t}\) 的凸性及 Cauchy，
\[
 E_P L^{t/2}\le E_P (l_b^j)^t
      =\int\sum_j\pi_j p_b^j(l_b^j)^t
      \le\int\Big(\sum_j\pi_j (p_b^j)^q\Big)^{1/q}.
\]
最后一步在标签上用 Hölder 及 \(\sum\pi_j l_b^j=1\)。\(t=1\) 用最大值即可。

(71) 中 Shannon 互信息的因子 2 和 [AUDIT (A3)](AUDIT.md) 的 Hellinger 因子 2 在一般正转移中都不能减小。取二态 \(x,y=\pm1\)，转移概率 \(K(x,y)=(1+\lambda xy)/2,\ 0<\lambda<1\)，等先验选择是否翻转。两隙 \(b=c\) 固定，两带宽趋无穷。令 \(r=\lambda^b\)，此时每个空隙的端点乘积给一位平均为 \(\pm r\) 的读数，两个条件独立。若
\(\phi(r)=((1+r)\log(1+r)+(1-r)\log(1-r))/2\)，则 \(I_b\to\phi(r),\ I_{\rm bands}\to 2\phi(r)-\phi(r^2)\)。Hellinger 平方的比值趋于 \(1+\sqrt{1-r^2}\)。再送 \(r\downarrow0\)，两种比值都趋于 2。
